#!/usr/bin/env python3
"""Write WGAN datasets df_<rep>.parquet for reps FIRST to LAST; rep r uses seed 1729 + r."""

import argparse
from pathlib import Path

import torch  # version 2.2.0
from wgan_fake_common import build_generator_state, sample_uv, uv_to_xy, write_parquet

parser = argparse.ArgumentParser()
parser.add_argument("dataset")
parser.add_argument("first", type=int)
parser.add_argument("last", type=int)
parser.add_argument("output_dir")
parser.add_argument("--root", required=True,
                    help="WGAN_experiments folder (artifacts/, trained_models/); datasets are read from ../Datasets/")
args = parser.parse_args()

torch.set_num_threads(1)
state = build_generator_state(Path(args.root).expanduser().resolve(), args.dataset, torch.device("cpu"))
output_dir = Path(args.output_dir)
output_dir.mkdir(parents=True, exist_ok=False)
for rep in range(args.first, args.last + 1):
    fake_xy = uv_to_xy(state, sample_uv(state, len(state["df"]), seed=1729 + rep))
    write_parquet(fake_xy, output_dir / f"df_{rep}.parquet")
