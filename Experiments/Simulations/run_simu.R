library(rdrobust) # version 4.1.3
library(RDHonest) # version 1.0.3
library(plrd) # version 0.0.2
library(parallel)

file.arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
here <- if (length(file.arg) > 0) dirname(normalizePath(file.arg)) else getwd()
source(file.path(here, "simu_helper.R"))
source(file.path(dirname(here), "ploptrdd.R"))
source(file.path(dirname(here), "replication_validation.R"))

n <- 500
chunk <- 1000
cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", parallel::detectCores()))
methods.main <- c("conventional", "bias_corrected", "rdrobust", "RDHonest", "plrd")
methods.ablation <- c("alt_a", "alt_b", "alt_c", "alt_d", "plrd")
methods <- union(methods.main, methods.ablation)

one_rep <- function(i, k) {
  set.seed(i)
  d <- settings[[k + 1]]$draw(n)
  cpu <- proc.time()
  fit <- function(f) tryCatch(suppressMessages(f()), error = function(e) gsub("\n", " ", conditionMessage(e)))
  # alt (d) first: the random sample split of ploptrdd follows the data draw
  alt_d <- fit(function() {
    f <- ploptrdd(d$y, d$x, 0, verbose = FALSE)
    c(f$tau.hat, f$tau.hat - f$tau.plusminus, f$tau.hat + f$tau.plusminus, NA)
  })
  rd1 <- fit(function() rdrobust(d$y, d$x, c = 0))
  rd2 <- fit(function() rdrobust(d$y, d$x, c = 0, p = 2))
  ci <- function(rd, row) if (is.character(rd)) rd else c(rd$coef[row], rd$ci[row, ], NA)
  # conventional interval with the critical value of Armstrong and Kolesar (2020) at bias-sd ratio t
  inflated <- function(rd, t) {
    if (is.character(rd)) rd else c(rd$coef[1], rd$coef[1] + c(-1, 1) * CVb(t) * rd$se[1], NA)
  }
  res <- list(
    conventional = ci(rd1, 1),
    bias_corrected = ci(rd1, 2),
    rdrobust = ci(rd1, 3),
    RDHonest = fit(function() {
      h <- RDHonest(y ~ x, data = d)$coefficients
      c(h$estimate, h$conf.low, h$conf.high, NA)
    }),
    plrd = fit(function() {
      p <- plrd(d$y, d$x, threshold = 0)
      c(p$tau.hat, p$ci.lower, p$ci.upper, p$diff.curvatures)
    }),
    alt_a = inflated(rd1, 1/2),
    alt_b = inflated(rd2, 1/sqrt(6)),
    alt_c = fit(function() {
      p <- plrd(d$y, d$x, threshold = 0, diff.curvatures = TRUE)
      c(p$tau.hat, p$ci.lower, p$ci.upper, NA)
    }),
    alt_d = alt_d)[methods]
  m <- t(vapply(res, function(r) if (is.character(r)) rep(NA_real_, 4) else as.numeric(r), numeric(4)))
  data.frame(setting = k, rep = i, method = methods, estimate = m[, 1], lower = m[, 2], upper = m[, 3],
             diff.curv = as.logical(m[, 4]),
             error = vapply(res, function(r) if (is.character(r)) r else NA_character_, ""),
             cpu = sum((proc.time() - cpu)[c("user.self", "sys.self")]), row.names = NULL)
}

lost_rep <- function(i, k, e) {
  data.frame(setting = k, rep = i, method = methods, estimate = NA_real_, lower = NA_real_, upper = NA_real_,
             diff.curv = NA, error = gsub("\n", " ", as.character(e)), cpu = NA_real_)
}

run_setting <- function(k, reps, run = NULL) {
  do.call(rbind, lapply(seq(1, reps, by = chunk), function(a) {
    b <- min(a + chunk - 1, reps)
    file <- if (!is.null(run)) file.path(run, "output", sprintf("setting%d_reps%05d-%05d.csv", k, a, b))
    if (!is.null(file) && file.exists(file)) return(read.csv(file))
    r <- mclapply(a:b, one_rep, k = k, mc.cores = cores)
    r <- do.call(rbind, Map(function(x, i) if (is.data.frame(x)) x else lost_rep(i, k, x), r, a:b))
    if (!is.null(file)) {
      write.csv(r, paste0(file, ".tmp"), row.names = FALSE)
      file.rename(paste0(file, ".tmp"), file)
    }
    cpu <- mean(r$cpu[r$method == methods[1]], na.rm = TRUE)
    cat(sprintf("%s: reps %d-%d done, mean CPU %.1f s per rep\n", settings[[k + 1]]$name, a, b, cpu))
    r
  }))
}

metrics <- function(r, method) {
  truth <- settings[[r$setting[1] + 1]]$truth
  z <- r[r$method == method & !is.na(r$estimate), ]
  values <- c(mean(z$lower <= truth & truth <= z$upper), mean(z$upper - z$lower), sqrt(mean((z$estimate - truth)^2)))
  setNames(values, paste(method, c("coverage", "width", "rmse"), sep = "_"))
}

make_table <- function(results, methods) {
  data.frame(setting = vapply(results, function(r) settings[[r$setting[1] + 1]]$name, ""),
             t(vapply(results, function(r) unlist(lapply(methods, metrics, r = r)), numeric(3 * length(methods)))),
             row.names = NULL)
}

args <- commandArgs(TRUE)
tables.mode <- length(args) >= 1 && args[1] == "tables"
if (tables.mode) {
  run <- args[2]
  reps <- as.integer(args[3])
  files <- list.files(file.path(run, "output"), pattern = "^setting[0-4]_reps.*\\.csv$", full.names = TRUE)
  all <- do.call(rbind, lapply(files, read.csv))
  results <- split(all, all$setting)
} else {
  reps <- if (length(args) >= 1) as.integer(args[1]) else 100
  ks <- if (length(args) >= 2) as.integer(strsplit(args[2], ",")[[1]]) else 0:4
  run <- if (length(args) >= 3) args[3] else NULL
  if (!is.null(run)) dir.create(file.path(run, "output"), recursive = TRUE, showWarnings = FALSE)
  results <- lapply(ks, run_setting, reps = reps, run = run)
}

complete <- validate_replications(do.call(rbind, results), "setting",
                                  if (tables.mode) 0:4 else ks, reps, methods)
for (r in results) {
  got <- length(unique(r$rep))
  failed <- tapply(is.na(r$estimate), factor(r$method, methods), sum)
  failed <- failed[failed > 0]
  fails <- if (length(failed) > 0) paste0(", failed fits: ", paste(names(failed), failed, collapse = ", ")) else ""
  cat(sprintf("%s: %d of %d reps%s\n", settings[[r$setting[1] + 1]]$name, got, reps, fails))
}
main <- make_table(results, methods.main)
main$diff.curv <- vapply(results, function(r) mean(r$diff.curv[r$method == "plrd"], na.rm = TRUE), 0)
ablation <- make_table(results, methods.ablation)
cat("\nMain table\n")
print(main, digits = 3)
cat("\nAblation table\n")
print(ablation, digits = 3)

if (tables.mode) {
  if (!complete) quit(status = 1)
  write.csv(main, file.path(run, "simu_table_main.csv"), row.names = FALSE)
  write.csv(ablation, file.path(run, "simu_table_ablation.csv"), row.names = FALSE)
}
