"""Generate RD datasets from the trained WGAN generators."""

import copy
import json
import os
import pickle
import sys
from pathlib import Path

import numpy as np  # version 1.26.4
import pandas as pd  # version 2.2.0
import torch  # version 2.2.0
import torch.nn as nn
import torch.nn.functional as F


# DataWrapper, Specifications and Generator are from ds-wgan by Jonas Metzger and Evan Munro,
# shortened to the parts used for generation, under the following license.
#
# MIT License
#
# Copyright (c) 2020 Jonas Metzger and Evan Munro
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.


class DataWrapper(object):
    def __init__(self, df, continuous_vars=[], categorical_vars=[], context_vars=[],
                 continuous_lower_bounds=dict(), continuous_upper_bounds=dict()):
        variables = dict(continuous=continuous_vars,
                         categorical=categorical_vars,
                         context=context_vars)
        self.variables = variables
        continuous, context = [torch.tensor(np.array(df[variables[_]])).to(torch.float)
                               for _ in ("continuous", "context")]
        self.means = [x.mean(0, keepdim=True) for x in (continuous, context)]
        self.stds = [x.std(0, keepdim=True) + 1e-5 for x in (continuous, context)]
        self.cat_dims = [df[v].nunique() for v in variables["categorical"]]
        self.cat_labels = [torch.tensor(pd.get_dummies(df[v]).columns.to_numpy()).to(torch.float)
                           for v in variables["categorical"]]
        self.cont_bounds = [[continuous_lower_bounds[v] if v in continuous_lower_bounds.keys() else -1e8
                             for v in variables["continuous"]],
                            [continuous_upper_bounds[v] if v in continuous_upper_bounds.keys() else 1e8
                             for v in variables["continuous"]]]
        self.cont_bounds = (torch.tensor(self.cont_bounds).to(torch.float) - self.means[0]) / self.stds[0]
        # first row of the generated variables, to infer their types during generation
        self.df0 = df[continuous_vars + categorical_vars].iloc[0:1].copy()

    def preprocess(self, df):
        x, context = [torch.tensor(np.array(df[self.variables[_]])).to(torch.float) for _ in ("continuous", "context")]
        x, context = [(x - m) / s for x, m, s in zip([x, context], self.means, self.stds)]
        if len(self.variables["categorical"]) > 0:
            categorical = torch.tensor(pd.get_dummies(df[self.variables["categorical"]],
                                                      columns=self.variables["categorical"]).to_numpy())
            x = torch.cat([x, categorical.to(torch.float)], -1)
        total = torch.cat([x, context], -1)
        if not torch.all(total == total):
            raise RuntimeError("It looks like there are NaNs your data, at least after preprocessing. "
                               "This is currently not supported!")
        return x, context

    def deprocess(self, x, context):
        continuous, categorical = x.split((self.means[0].size(-1), sum(self.cat_dims)), -1)
        continuous, context = [x * s + m for x, m, s in zip([continuous, context], self.means, self.stds)]
        if categorical.size(-1) > 0:
            categorical = torch.cat([l[torch.multinomial(p, 1)]
                                     for p, l in zip(categorical.split(self.cat_dims, -1), self.cat_labels)], -1)
        df = pd.DataFrame(dict(zip(
            self.variables["continuous"] + self.variables["categorical"] + self.variables["context"],
            torch.cat([continuous, categorical, context], -1).detach().t())))
        return df

    def apply_generator(self, generator, df):
        # replaces or inserts columns in df with data from generator wherever possible
        generator.to("cpu")
        updated = self.variables["continuous"] + self.variables["categorical"]
        df = df.drop(updated, axis=1, errors="ignore").reset_index(drop=True).copy()
        df = self.df0.sample(len(df), replace=True).reset_index(drop=True).join(df)
        original_columns = df.columns
        x, context = self.preprocess(df)
        x_hat = generator(context)
        df_hat = self.deprocess(x_hat, context)
        not_updated = [col for col in list(df_hat.columns) if col not in updated]
        df_hat = df_hat.drop(not_updated, axis=1).reset_index(drop=True)
        df = df.drop(updated, axis=1).reset_index(drop=True)
        return df_hat.join(df)[original_columns]


class Specifications(object):
    def __init__(self, data_wrapper,
                 optimizer=torch.optim.Adam,
                 critic_d_hidden=[128, 128, 128],
                 critic_dropout=0,
                 critic_steps=15,
                 critic_lr=1e-4,
                 critic_gp_factor=5,
                 generator_d_hidden=[128, 128, 128],
                 generator_dropout=0.1,
                 generator_lr=1e-4,
                 generator_d_noise="generator_d_output",
                 generator_optimizer="optimizer",
                 max_epochs=1000,
                 batch_size=32,
                 test_set_size=16,
                 load_checkpoint=None,
                 save_checkpoint=None,
                 save_every=100,
                 print_every=200,
                 device="cuda" if torch.cuda.is_available() else "cpu"):

        self.settings = locals()
        del self.settings["self"], self.settings["data_wrapper"]
        d_context = len(data_wrapper.variables["context"])
        d_cont = len(data_wrapper.variables["continuous"])
        d_x = d_cont + sum(data_wrapper.cat_dims)
        if generator_d_noise == "generator_d_output":
            self.settings.update(generator_d_noise=d_x)
        self.data = dict(d_context=d_context, d_x=d_x,
                         cat_dims=data_wrapper.cat_dims,
                         cont_bounds=data_wrapper.cont_bounds)


class Generator(nn.Module):
    def __init__(self, specifications):
        super().__init__()
        s, d = specifications.settings, specifications.data
        self.cont_bounds = d["cont_bounds"]
        self.cat_dims = d["cat_dims"]
        self.d_cont = self.cont_bounds.size(-1)
        self.d_cat = sum(d["cat_dims"])
        self.d_noise = s["generator_d_noise"]
        d_in = [self.d_noise + d["d_context"]] + s["generator_d_hidden"]
        d_out = s["generator_d_hidden"] + [self.d_cont + self.d_cat]
        self.layers = nn.ModuleList([nn.Linear(i, o) for i, o in zip(d_in, d_out)])
        self.dropout = nn.Dropout(s["generator_dropout"])

    def _transform(self, hidden):
        continuous, categorical = hidden.split([self.d_cont, self.d_cat], -1)
        if continuous.size(-1) > 0:  # apply bounds to continuous
            bounds = self.cont_bounds.to(hidden.device)
            continuous = torch.stack([continuous, bounds[0:1].expand_as(continuous)]).max(0).values
            continuous = torch.stack([continuous, bounds[1:2].expand_as(continuous)]).min(0).values
        if categorical.size(-1) > 0:  # renormalize categorical
            categorical = torch.cat([F.softmax(x, -1) for x in categorical.split(self.cat_dims, -1)], -1)
        return torch.cat([continuous, categorical], -1)

    def forward(self, context):
        noise = torch.randn(context.size(0), self.d_noise).to(context.device)
        x = torch.cat([noise, context], -1)
        for layer in self.layers[:-1]:
            x = self.dropout(F.relu(layer(x)))
        return self._transform(self.layers[-1](x))


class WGANConfig:
    def __init__(
        self,
        batch_size,
        g_lr,
        c_lr,
        critic_hidden=(128, 128, 128),
        generator_hidden=(128, 128, 128),
        noise=4,
        dropout=0.1,
        gp_factor=5,
        critic_steps=10,
        epochs=1001,
        print_every=200,
    ):
        self.batch_size = batch_size
        self.g_lr = g_lr
        self.c_lr = c_lr
        self.critic_hidden = critic_hidden
        self.generator_hidden = generator_hidden
        self.noise = noise
        self.dropout = dropout
        self.gp_factor = gp_factor
        self.critic_steps = critic_steps
        self.epochs = epochs
        self.print_every = print_every


# training settings of each WGAN; artifacts/<dataset>_training_metadata.json overrides them where it exists
DATASET_CONFIGS = {
    "Lee": WGANConfig(batch_size=256, g_lr=5e-5, c_lr=1e-4, epochs=2501, print_every=200),
    "senate": WGANConfig(batch_size=256, g_lr=5e-5, c_lr=1e-4, epochs=2001, print_every=200),
    "LudMill": WGANConfig(batch_size=256, g_lr=5e-5, c_lr=1e-4, epochs=2501, print_every=200),
    "Meyersson": WGANConfig(batch_size=128, g_lr=5e-5, c_lr=1e-4, gp_factor=6, epochs=2501, print_every=200),
    "JL_read": WGANConfig(batch_size=2048, g_lr=1e-5, c_lr=2e-5, critic_steps=15, epochs=1001, print_every=100),
    "JL_math": WGANConfig(batch_size=2048, g_lr=1e-4, c_lr=2e-4, epochs=1001, print_every=100),
    "Mats_read": WGANConfig(batch_size=2048, g_lr=2e-5, c_lr=5e-5, epochs=1001, print_every=100),
    "Mats_math": WGANConfig(batch_size=2048, g_lr=1e-4, c_lr=2e-4, epochs=1001, print_every=100),
    "Oreopoulos": WGANConfig(batch_size=2048, g_lr=4e-5, c_lr=8e-5, epochs=2501, print_every=200),
    "Akhtari_4th_grade": WGANConfig(batch_size=1024, g_lr=2e-5, c_lr=5e-5, epochs=3001, print_every=100),
    "Akhtari_8th_grade": WGANConfig(batch_size=128, g_lr=2e-5, c_lr=5e-5, noise=4, dropout=0.0, critic_steps=10,
                                    gp_factor=5, epochs=3001, print_every=100),
    "Akhtari_teacher": WGANConfig(batch_size=2048, g_lr=3e-5, c_lr=3e-5, critic_hidden=(256, 256, 256),
                                  generator_hidden=(256, 256, 256), noise=5, dropout=0.0, gp_factor=4,
                                  critic_steps=8, epochs=2501, print_every=100),
}


def config_from_training_metadata(root: Path, tag: str, fallback: WGANConfig) -> WGANConfig:
    path = root / "artifacts" / f"{tag}_training_metadata.json"
    cfg = copy.copy(fallback)
    if not path.exists():
        return cfg

    with path.open() as f:
        meta = json.load(f)

    if "batch_size" in meta:
        cfg.batch_size = int(meta["batch_size"])
    if "generator_lr" in meta:
        cfg.g_lr = float(meta["generator_lr"])
    if "critic_lr" in meta:
        cfg.c_lr = float(meta["critic_lr"])
    if "critic_steps" in meta:
        cfg.critic_steps = int(meta["critic_steps"])
    if "generator_dropout" in meta:
        cfg.dropout = float(meta["generator_dropout"])
    if "generator_noise" in meta:
        cfg.noise = int(meta["generator_noise"])
    if "critic_gp_factor" in meta:
        cfg.gp_factor = float(meta["critic_gp_factor"])
    if "generator_hidden" in meta:
        cfg.generator_hidden = tuple(int(x) for x in meta["generator_hidden"])
    if "critic_hidden" in meta:
        cfg.critic_hidden = tuple(int(x) for x in meta["critic_hidden"])
    if "epochs" in meta:
        cfg.epochs = int(meta["epochs"])
    return cfg


def install_numpy_pickle_compat() -> None:
    """Allow NumPy-2 pickles to load in older NumPy environments."""
    if "numpy._core" not in sys.modules:
        sys.modules["numpy._core"] = np.core
    for name in ("multiarray", "numeric", "umath", "fromnumeric"):
        old_name = "numpy.core.%s" % name
        new_name = "numpy._core.%s" % name
        if new_name not in sys.modules and old_name in sys.modules:
            sys.modules[new_name] = sys.modules[old_name]


class RandomizedECDF:
    """Randomized empirical CDF transform, read from artifacts/<dataset>_Fx.pkl or _Fy.pkl."""

    def __init__(self, path: Path):
        install_numpy_pickle_compat()
        with path.open("rb") as f:
            d = pickle.load(f)
        self.vals_ = d["vals"]
        self.cum_ = d["cum"]
        self.cum_left_ = d["cum_left"]
        self.clip_eps = d.get("clip_eps", 1e-12)
        self.map_ = dict(zip(self.vals_, zip(self.cum_left_, self.cum_)))
        self._std_norm = torch.distributions.Normal(torch.tensor(0.0, dtype=torch.float64),
                                                    torch.tensor(1.0, dtype=torch.float64))

    def _bounds_for_value(self, value, atol: float = 1e-10):
        if value in self.map_:
            return self.map_[value]

        idx = np.searchsorted(self.vals_, value)
        candidates = []
        if idx < len(self.vals_):
            candidates.append(idx)
        if idx > 0:
            candidates.append(idx - 1)
        if candidates:
            best = min(candidates, key=lambda j: abs(self.vals_[j] - value))
            if np.isclose(self.vals_[best], value, rtol=0.0, atol=atol):
                return self.cum_left_[best], self.cum_[best]

        raise KeyError(value)

    def transform(self, x: np.ndarray, rng) -> np.ndarray:
        x = np.asarray(x)
        lo_hi = np.array([self._bounds_for_value(xi) for xi in x], dtype=float)
        lo, hi = lo_hi[:, 0], lo_hi[:, 1]
        u = lo + (hi - lo) * rng.random(size=x.shape[0])
        u = np.clip(u, self.clip_eps, 1.0 - self.clip_eps)
        return self._std_norm.icdf(torch.from_numpy(u).to(torch.float64)).numpy()

    def inverse(self, z: np.ndarray) -> np.ndarray:
        u = self._std_norm.cdf(torch.as_tensor(z, dtype=torch.float64)).numpy()
        idx = np.clip(np.searchsorted(self.cum_, u, side="left"), 0, len(self.vals_) - 1)
        return self.vals_[idx]

    def cdf_left(self, t: float) -> float:
        idx = np.searchsorted(self.vals_, t, side="left")
        if idx == 0:
            return 0.0
        return self.cum_[idx - 1]


def set_all_seeds(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.use_deterministic_algorithms(True, warn_only=True)


def read_xy_dataset(root: Path, tag: str) -> pd.DataFrame:
    path = root.parent / "Datasets" / f"{tag}.csv"
    df = pd.read_csv(path)
    if not {"x", "y"}.issubset(df.columns):
        raise ValueError(f"{path.name} must contain x and y columns; found {list(df.columns)}")
    return df[["x", "y"]].copy()


def make_spec(dw, cfg: WGANConfig, device: torch.device):
    return Specifications(
        dw,
        batch_size=cfg.batch_size,
        max_epochs=cfg.epochs,
        critic_lr=cfg.c_lr,
        generator_lr=cfg.g_lr,
        generator_d_noise=cfg.noise,
        critic_d_hidden=list(cfg.critic_hidden),
        generator_d_hidden=list(cfg.generator_hidden),
        critic_gp_factor=cfg.gp_factor,
        generator_dropout=cfg.dropout,
        critic_steps=cfg.critic_steps,
        print_every=cfg.print_every,
        device=str(device),
    )


def load_generators(root: Path, tag: str, gen_va, gen_vb, device: torch.device) -> None:
    model_dir = root / "trained_models"
    gen_va.load_state_dict(torch.load(str(model_dir / f"Gva_{tag}.pth"), map_location=device))
    gen_vb.load_state_dict(torch.load(str(model_dir / f"Gvb_{tag}.pth"), map_location=device))
    for model in (gen_va, gen_vb):
        model.to(device)
        model.eval()


def build_generator_state(root: Path, tag: str, device: torch.device):
    cfg = config_from_training_metadata(root, tag, DATASET_CONFIGS[tag])
    df = read_xy_dataset(root, tag)

    fx = RandomizedECDF(root / "artifacts" / f"{tag}_Fx.pkl")
    fy = RandomizedECDF(root / "artifacts" / f"{tag}_Fy.pkl")

    rng_x = np.random.default_rng(0)
    rng_y = np.random.default_rng(1)
    u = fx.transform(df["x"].to_numpy(), rng=rng_x)
    v = fy.transform(df["y"].to_numpy(), rng=rng_y)
    df_uv = pd.DataFrame({"u": u, "v": v})

    c_prob = fx.cdf_left(0.0)
    c = torch.distributions.Normal(0, 1).icdf(torch.tensor(c_prob)).item()
    dfa = df_uv[df_uv["u"] >= c].copy()
    dfb = df_uv[df_uv["u"] < c].copy()

    lbound_v = {"v": -5.0}
    ubound_v = {"v": 5.0}
    dw_va = DataWrapper(
        dfa,
        ["v"],
        context_vars=["u"],
        continuous_lower_bounds=lbound_v,
        continuous_upper_bounds=ubound_v,
    )
    dw_vb = DataWrapper(
        dfb,
        ["v"],
        context_vars=["u"],
        continuous_lower_bounds=lbound_v,
        continuous_upper_bounds=ubound_v,
    )

    gen_va = Generator(make_spec(dw_va, cfg, device))
    gen_vb = Generator(make_spec(dw_vb, cfg, device))
    load_generators(root, tag, gen_va, gen_vb, device)

    return {
        "df": df,
        "fx": fx,
        "fy": fy,
        "c": c,
        "dw_va": dw_va,
        "dw_vb": dw_vb,
        "gen_va": gen_va,
        "gen_vb": gen_vb,
    }


def sample_uv(state: dict, n: int, seed: int) -> pd.DataFrame:
    set_all_seeds(seed)
    rng = np.random.default_rng(seed)
    u = rng.standard_normal(n, dtype=np.float32)
    df_u = pd.DataFrame({"u": u})

    va_in = df_u[df_u["u"] >= state["c"]].copy()
    vb_in = df_u[df_u["u"] < state["c"]].copy()
    out_parts = []

    with torch.no_grad():
        if len(va_in):
            tmp = state["dw_va"].apply_generator(state["gen_va"], va_in)
            out_parts.append(tmp[["u", "v"]])
        if len(vb_in):
            tmp = state["dw_vb"].apply_generator(state["gen_vb"], vb_in)
            out_parts.append(tmp[["u", "v"]])

    return pd.concat(out_parts, axis=0, ignore_index=True)


def uv_to_xy(state: dict, df_uv: pd.DataFrame) -> pd.DataFrame:
    x = state["fx"].inverse(df_uv["u"].to_numpy())
    y = state["fy"].inverse(df_uv["v"].to_numpy())
    return pd.DataFrame({"x": x, "y": y})


def write_parquet(df: pd.DataFrame, path: Path) -> None:
    tmp_path = path.with_name(path.name + ".tmp")
    df.to_parquet(str(tmp_path), index=False, compression="zstd")
    os.replace(tmp_path, path)
