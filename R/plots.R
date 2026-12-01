
#' SMRF colour palette
#' @noRd
smrf_colors <- function() {
  c(navy = "#0B2E59", blue = "#1565C0", sky = "#42A5F5", ice = "#BBDEFB",
    mist = "#E3F2FD", gold = "#F9A825", grey = "#90A4AE")
}

#' Genome-wide feature importance plot
#' @param fit An [smrf()] fit, or its `importance` data.frame (needs `chr` and
#'   `pos` columns for a genome axis).
#' @param qtn Optional marker names to highlight (true QTNs).
#' @param measure "feature_importance" or "mdi".
#' @param main Title.
#' @return Invisibly, the plotted data.
#' @export
plot_importance <- function(fit, qtn = NULL, measure = "feature_importance",
                            main = "SMRF feature importance") {
  imp <- if (inherits(fit, "smrf")) fit$importance else fit
  col <- smrf_colors()
  if (is.null(imp$chr)) { imp$chr <- 1; imp$pos <- seq_len(nrow(imp)) }
  imp <- imp[order(imp$chr, imp$pos), ]
  chrs <- unique(imp$chr)
  # equal-width chromosome blocks, markers ordered within each block
  x <- numeric(nrow(imp)); mids <- numeric(length(chrs))
  for (k in seq_along(chrs)) {
    w <- which(imp$chr == chrs[k])
    r <- range(imp$pos[w]); span <- if (diff(r) > 0) diff(r) else 1
    x[w] <- (k - 1) + 0.05 + 0.9 * (imp$pos[w] - r[1]) / span
    mids[k] <- k - 0.5
  }
  v <- imp[[measure]]
  pc <- ifelse(match(imp$chr, chrs) %% 2 == 1, col[["blue"]], col[["sky"]])
  pc[v == 0] <- grDevices::adjustcolor(col[["grey"]], 0.35)
  op <- graphics::par(mar = c(4, 4.5, 2.5, 1), bg = "white"); on.exit(graphics::par(op))
  graphics::plot(x, v, pch = 19, cex = ifelse(v > 0, 0.9, 0.5), col = pc, xaxt = "n",
                 xlab = "Chromosome", ylab = if (measure == "mdi") "MDI" else "Feature importance",
                 main = main, col.main = col[["navy"]], bty = "n", xlim = c(0, length(chrs)),
                 ylim = c(0, max(v, 1e-9) * 1.12))
  graphics::axis(1, at = mids, labels = chrs, tick = FALSE)
  if (length(qtn)) {
    q <- which(imp$marker %in% qtn)
    graphics::abline(v = x[q], col = grDevices::adjustcolor(col[["gold"]], 0.6), lwd = 2, lty = 2)
    graphics::points(x[q], v[q], pch = 23, bg = col[["gold"]], col = col[["navy"]], cex = 1.6)
    graphics::legend("topright", legend = "true QTN", pch = 23, pt.bg = col[["gold"]],
                     col = col[["navy"]], bty = "n")
  }
  invisible(data.frame(imp, x = x))
}

#' Time per tree
#' @param x An [smrf()] fit, a forest, or a [tree_timing()] data.frame.
#' @param main Title.
#' @export
plot_tree_timing <- function(x, main = "Time to grow each tree") {
  tt <- if (inherits(x, "smrf")) x$timing else if (is.data.frame(x)) x else tree_timing(x)
  col <- smrf_colors()
  op <- graphics::par(mar = c(4, 4.5, 2.5, 1)); on.exit(graphics::par(op))
  graphics::barplot(tt$seconds, names.arg = tt$tree, col = col[["blue"]], border = NA,
                    xlab = "Tree", ylab = "Seconds", main = main, col.main = col[["navy"]])
  graphics::abline(h = mean(tt$seconds), col = col[["gold"]], lwd = 2, lty = 2)
}

#' Permutation null distribution
#' @param x A [smrf_permutation_test()] result.
#' @param main Title.
#' @export
plot_permutation <- function(x, main = "Permutation null distribution of T") {
  col <- smrf_colors()
  r <- range(c(x$T_perm, x$T_obs)); r <- r + c(-1, 1) * 0.05 * diff(r)
  op <- graphics::par(mar = c(4, 4.5, 2.5, 1)); on.exit(graphics::par(op))
  graphics::hist(x$T_perm, breaks = 25, col = col[["ice"]], border = "white", xlim = r,
                 main = main, col.main = col[["navy"]], xlab = "T = MSE_null - MSE_full")
  graphics::abline(v = x$T_obs, col = col[["navy"]], lwd = 3)
  graphics::legend("topleft", bty = "n", text.col = col[["navy"]],
                   legend = sprintf("T_obs = %.3g\np = %.3g", x$T_obs, x$p_value))
}

#' Draw the top of one tree
#' @param tree One tree.
#' @param markers Marker names for the split labels.
#' @param max_levels Levels to draw.
#' @param qtn Optional marker names highlighted in gold.
#' @export
plot_tree <- function(tree, markers = NULL, max_levels = 4, qtn = NULL) {
  col <- smrf_colors()
  nodes <- list()
  walk <- function(nd, depth, lo, hi, parent) {
    id <- length(nodes) + 1
    x <- (lo + hi) / 2
    leaf <- is.null(nd$feature_index) || depth >= max_levels
    lab <- if (is.null(nd$feature_index)) sprintf("%.2f\nn=%s", nd$prediction, nd$n %||% "")
           else if (depth >= max_levels) "..."
           else {
             m <- if (is.null(markers)) nd$feature_index else markers[nd$feature_index]
             sprintf("%s\n<= %.2f", m, nd$threshold)
           }
    is_q <- !is.null(nd$feature_index) && !is.null(markers) && markers[nd$feature_index] %in% qtn
    nodes[[id]] <<- list(x = x, y = -depth, parent = parent, lab = lab, leaf = leaf, q = is_q)
    if (!leaf) {
      walk(nd$left, depth + 1, lo, x, id)
      walk(nd$right, depth + 1, x, hi, id)
    }
  }
  walk(tree, 0, 0, 1, NA)
  op <- graphics::par(mar = c(0.5, 0.5, 0.5, 0.5)); on.exit(graphics::par(op))
  ys <- vapply(nodes, `[[`, 0, "y")
  graphics::plot(NA, xlim = c(-0.02, 1.02), ylim = c(min(ys) - 0.5, 0.5), axes = FALSE, ann = FALSE)
  for (nd in nodes) if (!is.na(nd$parent)) {
    p <- nodes[[nd$parent]]
    graphics::segments(p$x, p$y, nd$x, nd$y, col = col[["sky"]], lwd = 2)
  }
  cex <- if (max_levels >= 4) 0.65 else 0.85
  for (nd in nodes) {
    bg <- if (nd$q) col[["gold"]] else if (nd$leaf) col[["mist"]] else col[["blue"]]
    fg <- if (nd$leaf && !nd$q) col[["navy"]] else "white"
    hw <- graphics::strwidth(nd$lab, cex = cex) / 2 + 0.012
    hh <- graphics::strheight(nd$lab, cex = cex) / 2 + 0.12
    graphics::rect(nd$x - hw, nd$y - hh, nd$x + hw, nd$y + hh, col = bg, border = col[["navy"]], lwd = 1.2)
    graphics::text(nd$x, nd$y, nd$lab, cex = cex, col = fg, font = if (nd$leaf) 1 else 2)
  }
}

`%||%` <- function(a, b) if (is.null(a)) b else a

#' @export
plot.smrf <- function(x, qtn = NULL, ...) plot_importance(x, qtn = qtn, ...)
