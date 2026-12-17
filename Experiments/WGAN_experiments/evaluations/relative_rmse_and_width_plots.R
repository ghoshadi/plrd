library(ggplot2) # version 4.0.3

file.arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
here <- if (length(file.arg) > 0) dirname(normalizePath(file.arg)) else getwd()
results <- read.csv(file.path(here, "wgan_table_main.csv"))

methods <- c(conventional = "Conventional", rdrobust = "rdrobust", RDHonest = "RDHonest", plrd = "PLRD")
colors <- c(Conventional = "#F2AD00", rdrobust = "#F98400", RDHonest = "#5BBCD6", PLRD = "#00A08A")

# each method's metric divided by the smallest one for the same dataset
ratio_data <- function(metric) {
  values <- as.matrix(results[paste0(names(methods), "_", metric)])
  data.frame(method = factor(rep(methods, each = nrow(values)), levels = methods),
             ratio = as.vector(values / apply(values, 1, min, na.rm = TRUE)))
}

ratio_boxplot <- function(data, ylab) {
  ggplot(data, aes(x = method, y = ratio, fill = method)) +
    geom_boxplot(width = 0.32, linewidth = 0.45, outlier.shape = 16, outlier.size = 1.7, outlier.alpha = 0.75) +
    geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.4) +
    scale_fill_manual(values = colors) +
    scale_x_discrete(expand = expansion(mult = c(0.14, 0.14))) +
    scale_y_continuous(breaks = seq(1, 2, by = 0.5)) +
    coord_cartesian(ylim = c(1, 2.15)) +
    labs(x = NULL, y = ylab) +
    theme_classic(base_size = 13) +
    theme(legend.position = "none",
          axis.text.x = element_text(size = 11),
          axis.text.y = element_text(size = 12),
          axis.title.y = element_text(size = 10.5),
          axis.line = element_line(linewidth = 0.45),
          axis.ticks = element_line(linewidth = 0.45),
          plot.margin = margin(t = 3.5, r = 5.5, b = 5.5, l = 5.5))
}

ggsave(file.path(here, "relative_rmse_boxplot.pdf"),
       ratio_boxplot(ratio_data("rmse"), "RMSE / min across methods"), width = 5.5, height = 2.4)
# y-axis title moved down 6 pt so that it fits
g <- ggplotGrob(ratio_boxplot(ratio_data("width"), "Avg width / min across methods"))
k <- which(g$layout$name == "ylab-l")
g$grobs[[k]]$children[[1]]$y <- g$grobs[[k]]$children[[1]]$y - unit(6, "pt")
ggsave(file.path(here, "relative_avg_width_boxplot.pdf"), g, width = 5.5, height = 2.4)
