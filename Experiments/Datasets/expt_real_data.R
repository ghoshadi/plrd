library(rdrobust) # version 4.1.3
library(RDHonest) # version 1.0.3
library(plrd) # version 0.0.2

file.arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
here <- if (length(file.arg) > 0) dirname(normalizePath(file.arg)) else getwd()

datasets <- data.frame(
  file = c("Lee", "senate", "LudMill", "Meyersson", "Mats_read", "Mats_math", "JL_read", "JL_math",
           "Oreopoulos", "Akhtari_4th_grade", "Akhtari_8th_grade", "Akhtari_teacher"),
  dataset = c("Lee (2008)", "Cattaneo et al. (2015)", "Ludwig and Miller (2007)", "Meyersson (2014)",
              "Matsudaira (2008) (reading)", "Matsudaira (2008) (math)",
              "Jacob and Lefgren (2004) (reading)", "Jacob and Lefgren (2004) (math)", "Oreopoulos (2006)",
              "Akhtari et al. (2022) (4th grade)", "Akhtari et al. (2022) (8th grade)",
              "Akhtari et al. (2022) (headmaster)"),
  sign = c(1, 1, 1, 1, -1, -1, -1, -1, 1, 1, 1, 1)) # -1 where treatment is below the cutoff

fit <- function(file, sign) {
  d <- read.csv(file.path(here, paste0(file, ".csv")))
  rd <- rdrobust(d$y, d$x, c = 0)$ci
  ci <- function(row) unname(rd[row, ])
  hon <- RDHonest(y ~ x, data = d)$coefficients
  pl <- plrd(d$y, d$x, threshold = 0)
  data.frame(conventional_estimate = sign * mean(ci("Conventional")),
             conventional_half_width = diff(ci("Conventional")) / 2,
             bias_corrected_estimate = sign * mean(ci("Bias-Corrected")),
             bias_corrected_half_width = diff(ci("Bias-Corrected")) / 2,
             rdrobust_estimate = sign * mean(ci("Robust")),
             rdrobust_half_width = diff(ci("Robust")) / 2,
             RDHonest_estimate = sign * hon$estimate,
             RDHonest_half_width = (hon$conf.high - hon$conf.low) / 2,
             plrd_estimate = sign * pl$tau.hat,
             plrd_half_width = pl$tau.plusminus,
             diff.curv = pl$diff.curvatures)
}

out <- data.frame(dataset = datasets$dataset, do.call(rbind, Map(fit, datasets$file, datasets$sign)), row.names = NULL)
write.csv(out, file.path(here, "expt_real_data.csv"), row.names = FALSE)
print(out, digits = 3)
