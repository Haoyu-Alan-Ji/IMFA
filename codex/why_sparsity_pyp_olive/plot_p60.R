# Rscript --vanilla plot_p60.R <why_sparsity_pyp_olive directory>
args <- commandArgs(TRUE)
folder <- args[1]
energy <- read.csv(file.path(folder, "mechanism/results/energy_by_chain.csv"))
scores <- read.csv(file.path(folder, "native_draws/results/integrated_scores.csv"))
refits <- read.csv(file.path(folder, "native_draws/results/signal_refits.csv"))
keys <- c("3101/700", "3101/1700", "3102/700")
series <- function(z, column) {
  vapply(keys, function(key) {
    out <- z[paste(z$data_seed, z$fit_seed, sep = "/") == key, column]
    stopifnot(length(out) > 0, all(is.finite(out)))
    mean(out)
  }, numeric(1))
}
colors <- c("#006B69", "#A3440A", "#494899")
markers <- c(16, 17, 15)
png(file.path(folder, "p60_mechanism.png"), width = 1850, height = 850, res = 160)
layout(matrix(c(1, 2), 1, 2), widths = c(.91, 1.22))
par(mar = c(5, 5.6, 3.4, .9), mgp = c(3.15, .85, 0), las = 1,
    cex = 1.04, fg = "#27343F", col.axis = "#27343F", col.lab = "#27343F")
draw_series <- function(x, mat) {
  for (i in seq_along(keys)) {
    xx <- x + (i - 2) * .035
    lines(xx, mat[i, ], col = colors[i], lwd = 1.6)
    points(xx, mat[i, ], col = colors[i], pch = markers[i], cex = 1.15)
  }
}
x <- 1:2
y <- sapply(c("native", "rs"), function(m)
  100 * series(subset(energy, p == 60 & method == m), "weighted_noise_fraction"))
plot(x, c(.1, 50), type = "n", log = "y", axes = FALSE, xlim = c(.72, 2.28),
     xlab = "", ylab = "Nuisance share of factor energy (%)")
ticks <- c(.1, .3, 1, 3, 10, 30)
abline(h = ticks, col = "#e2e8e8")
axis(2, at = ticks, labels = ticks)
axis(1, at = x, labels = c("Native IMIFA", "RS-IMIFA"), tick = FALSE)
title("Fitted common covariance", adj = 0, cex.main = 1.15)
draw_series(x, y)
box(bty = "l")
x <- 1:4
test <- subset(scores, split == "test")
y <- sapply(c("full","pruned_U_loadings","signal"), function(m)
  series(subset(test, rule == m), "ARI"))
y <- cbind(y, series(subset(refits, split == "test" & Q == 5), "plugin_ARI"))
plot(range(x), c(-.02, 1), type = "n", axes = FALSE, xlim = c(.72, 4.30),
     xlab = "", ylab = "Independent test ARI")
abline(h = seq(0, 1, .2), col = "#e2e8e8")
axis(2, at = seq(0, 1, .2))
axis(1, at = x, labels = c("Full", "Prune noise\nloadings", "Score signal\nonly", "Refit on\nsignal only"), tick = FALSE, padj = .65, cex.axis = .87)
title("Native IMIFA, same factor cap (Q = 5)", adj = 0, cex.main = 1.15)
draw_series(x, y)
legend("topleft", keys, title = "Data/fit seed", pch = markers, col = colors,
       bty = "n", cex = .83, inset = .015)
box(bty = "l")
invisible(dev.off())