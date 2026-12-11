library(rdrobust) # version 4.1.3
library(RDHonest) # version 1.0.3
library(plrd) # version 0.0.2
library(nanoparquet)
library(parallel)

file.arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
here <- if (length(file.arg) > 0) dirname(normalizePath(file.arg)) else getwd()
source(file.path(here, "wgan_eval_helper.R"))
source(file.path(dirname(dirname(here)), "ploptrdd.R"))
source(file.path(dirname(dirname(here)), "replication_validation.R"))
truths <- read.csv(file.path(here, "ground_truths.csv"))
truth_of <- function(file) truths$truth[truths$dataset == file]

lost_rep <- function(file, i, e) {
  data.frame(dataset = file, rep = i, method = methods, estimate = NA_real_, lower = NA_real_, upper = NA_real_,
             diff.curv = NA, error = gsub("\n", " ", as.character(e)), cpu = NA_real_)
}

# fits all methods to reps of one dataset, read from df_<rep>.parquet in the batch folder
run_reps <- function(file, reps, batch, cores, lapply.fun = mclapply) {
  one_rep <- function(i) {
    cpu <- proc.time()
    d <- read_parquet(file.path(batch, paste0("df_", i, ".parquet")))
    r <- fit_methods(d, 1729 + i)
    data.frame(dataset = file, rep = i, r, cpu = sum((proc.time() - cpu)[c("user.self", "sys.self")]))
  }
  r <- lapply.fun(reps, one_rep, mc.cores = cores, mc.preschedule = FALSE)
  do.call(rbind, Map(function(x, i) if (is.data.frame(x)) x else lost_rep(file, i, x), r, reps))
}

# prints the reps per dataset and the main and ablation tables; complete is TRUE when every dataset has all reps
print_tables <- function(all, reps) {
  complete <- validate_replications(all, "dataset", datasets$file, reps, methods)
  results <- split(all, factor(all$dataset, intersect(datasets$file, all$dataset)))
  for (r in results) {
    got <- length(unique(r$rep))
    failed <- tapply(is.na(r$estimate), factor(r$method, methods), sum)
    failed <- failed[failed > 0]
    fails <- if (length(failed) > 0) paste0(", failed fits: ", paste(names(failed), failed, collapse = ", ")) else ""
    cat(sprintf("%s: %d of %d reps%s\n", r$dataset[1], got, reps, fails))
  }
  rows <- do.call(rbind, lapply(results, function(r) summary_row(r, truth_of(r$dataset[1]))))
  cols <- function(m) c("dataset", paste(rep(m, each = 3), c("coverage", "width", "rmse"), sep = "_"))
  main <- rows[c(cols(methods.main), "diff.curv")]
  ablation <- rows[cols(methods.ablation)]
  cat("\nMain table\n")
  print(main[-1], digits = 3)
  cat("\nAblation table\n")
  print(ablation[-1], digits = 3)
  list(main = main, ablation = ablation, complete = complete)
}

usage <- paste("Usage:",
               "  Rscript wgan_eval.R laptop",
               "  Rscript wgan_eval.R chunk <dataset> <first rep> <last rep> <batch folder> <output csv>",
               "  Rscript wgan_eval.R tables <run folder> <reps>", sep = "\n")
# laptop: 20 reps per dataset on this computer with a progress bar (R package pbmcapply), tables printed only;
# python3, or the Python in the PYTHON environment variable, needs torch, numpy, pandas and pyarrow
args <- commandArgs(TRUE)
n.args <- c(laptop = 1, chunk = 6, tables = 3)
if (length(args) == 0 || !args[1] %in% names(n.args) || length(args) != n.args[[args[1]]]) stop(usage, call. = FALSE)

if (args[1] == "chunk") {
  file <- args[2]
  reps <- as.integer(args[3]):as.integer(args[4])
  batch <- args[5]
  out <- args[6]
  cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", detectCores()))
  r <- run_reps(file, reps, batch, cores)
  write.csv(r, paste0(out, ".tmp"), row.names = FALSE)
  file.rename(paste0(out, ".tmp"), out)
  cpu <- mean(r$cpu[r$method == methods[1]], na.rm = TRUE)
  cat(sprintf("%s: reps %d-%d done, mean CPU %.1f s per rep\n", file, min(reps), max(reps), cpu))
  quit(status = 0)
}

if (args[1] == "laptop") {
  reps <- 1:20
  python <- Sys.getenv("PYTHON", "python3")
  cores <- if (.Platform$OS.type == "windows") 1L else min(4L, detectCores())
  progress <- function(...) pbmcapply::pbmclapply(..., ignore.interactive = TRUE)
  all <- do.call(rbind, lapply(seq_along(datasets$file), function(k) {
    file <- datasets$file[k]
    cat(sprintf("%s (dataset %d of %d)\n", file, k, nrow(datasets)))
    batch <- tempfile(paste0(file, "_"))
    gen <- c(file.path(here, "generate_wgan_batch.py"), file, 1, max(reps), batch, "--root", dirname(here))
    if (system2(python, shQuote(gen)) != 0) stop("WGAN data generation failed for ", file, call. = FALSE)
    r <- run_reps(file, reps, batch, cores, progress)
    unlink(batch, recursive = TRUE)
    r
  }))
  cat("\n")
  print_tables(all, length(reps))
  quit(status = 0)
}

run <- args[2]
reps <- as.integer(args[3])
files <- list.files(file.path(run, "output"), pattern = "_reps.*\\.csv$", full.names = TRUE)
if (length(files) == 0) {
  cat("No finished blocks of reps yet\n")
  quit(status = 1)
}
tab <- print_tables(do.call(rbind, lapply(files, read.csv)), reps)
if (tab$complete) {
  write.csv(tab$main, file.path(run, "wgan_table_main.csv"), row.names = FALSE)
  write.csv(tab$ablation, file.path(run, "wgan_table_ablation.csv"), row.names = FALSE)
} else quit(status = 1)
