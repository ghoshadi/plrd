# Load definitions only. No simulation, package installation, or RNG draw occurs.
stress_loader_file <- sys.frame(1L)$ofile
if (is.null(stress_loader_file)) stop("Load the harness with source('.../load.R').")
STRESS_ROOT <- dirname(normalizePath(stress_loader_file, mustWork = TRUE))
STRESS_REPO <- normalizePath(file.path(STRESS_ROOT, "../.."), mustWork = TRUE)
stress_loader_env <- environment()
sys.source(file.path(STRESS_ROOT, "dgps/helpers.R"), envir = stress_loader_env)
for (stress_loader_path in sort(list.files(file.path(STRESS_ROOT, "dgps"),
                                          pattern = "\\.R$", full.names = TRUE))) {
  if (basename(stress_loader_path) != "helpers.R")
    sys.source(stress_loader_path, envir = stress_loader_env)
}
for (stress_loader_name in c("spec.R", "methods.R", "run.R"))
  sys.source(file.path(STRESS_ROOT, stress_loader_name), envir = stress_loader_env)
SPEC <- make_stress_spec()
rm(stress_loader_file, stress_loader_env, stress_loader_path, stress_loader_name)
