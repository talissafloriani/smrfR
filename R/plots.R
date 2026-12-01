
#' SMRF colour palette
#' @noRd
smrf_colors <- function() {
  c(navy = "#0B1B3F", deep = "#13265C", blue = "#1F4FD8", sky = "#4F8DFF",
    cerulean = "#A5BCD6", ice = "#C9D8F0", mist = "#EAF1FB",
    wine = "#7A1426", wine_dark = "#4D0E12", rose = "#C2405A",
    cream = "#F5EFC6", kernel = "#F2C14E", grey = "#8FA3BF",
    gold = "#F2C14E")
}

# Light or dark plot styling shared by all plot functions
smrf_style <- function(dark = FALSE) {
  col <- smrf_colors()
  if (dark) {
    list(bg = col[["navy"]], fg = "#DCE6F7", sub = "#8FA3BF", a = col[["sky"]], b = col[["cerulean"]],
         hi = col[["rose"]], hi_edge = col[["cream"]], line = col[["rose"]], fill = col[["blue"]])
  } else {
    list(bg = "white", fg = col[["navy"]], sub = "#5B6B86", a = col[["blue"]], b = col[["sky"]],
         hi = col[["wine"]], hi_edge = col[["cream"]], line = col[["wine"]], fill = col[["blue"]])
  }
}

smrf_par <- function(st, mar = c(4, 4.5, 2.5, 1)) {
  graphics::par(mar = mar, bg = st$bg, fg = st$sub, col.axis = st$sub, col.lab = st$fg,
                col.main = st$fg, family = "sans", las = 1, tcl = -0.25, mgp = c(2.6, 0.6, 0))
}

#' Genome-wide feature importance plot
#' @param fit An [smrf()] fit, or its `importance` data.frame (needs `chr` and
#'   `pos` columns for a genome axis).
#' @param qtn Optional marker names to highlight (true QTNs).
#' @param measure "feature_importance" or "mdi".
#' @param main Title.
#' @param dark Dark background (navy) instead of white.
#' @return Invisibly, the plotted data.
#' @export
plot_importance <- function(fit, qtn = NULL, measure = "feature_importance",
                            main = "SMRF feature importance", dark = FALSE) {
  imp <- if (inherits(fit, "smrf")) fit$importance else fit
  st <- smrf_style(dark)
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
  odd <- match(imp$chr, chrs) %% 2 == 1
  pc <- ifelse(odd, st$a, st$b)
  pc[v == 0] <- grDevices::adjustcolor(st$sub, 0.3)
  op <- smrf_par(st); on.exit(graphics::par(op))
  ylim <- c(0, max(v, 1e-9) * 1.15)
  graphics::plot(NA, xlim = c(0, length(chrs)), ylim = ylim, xaxt = "n", bty = "n",
                 xlab = "Chromosome", ylab = if (measure == "mdi") "MDI" else "Feature importance",
                 main = main, font.main = 2)
  # alternating chromosome bands
  for (k in seq_along(chrs)) if (k %% 2 == 0)
    graphics::rect(k - 1, 0, k, ylim[2], col = grDevices::adjustcolor(st$b, if (dark) 0.07 else 0.08), border = NA)
  graphics::abline(h = pretty(ylim), col = grDevices::adjustcolor(st$sub, 0.15), lwd = 0.8)
  nz <- v > 0
  graphics::segments(x[nz], 0, x[nz], v[nz], col = grDevices::adjustcolor(pc[nz], 0.35), lwd = 1)
  graphics::points(x[nz], v[nz], pch = 19, cex = 1.9, col = grDevices::adjustcolor(pc[nz], 0.15))
  graphics::points(x, v, pch = 19, cex = ifelse(nz, 0.95, 0.45), col = pc)
  graphics::axis(1, at = mids, labels = chrs, tick = FALSE)
  if (length(qtn)) {
    q <- which(imp$marker %in% qtn)
    graphics::abline(v = x[q], col = grDevices::adjustcolor(st$hi, 0.55), lwd = 2, lty = 3)
    graphics::points(x[q], v[q], pch = 19, cex = 3.2, col = grDevices::adjustcolor(st$hi, 0.25))
    graphics::points(x[q], v[q], pch = 23, bg = st$hi, col = st$hi_edge, cex = 1.7, lwd = 1.5)
    graphics::legend("topright", legend = "true QTN", pch = 23, pt.bg = st$hi, col = st$hi_edge,
                     pt.cex = 1.4, bty = "n", text.col = st$fg)
  }
  invisible(data.frame(imp, x = x))
}

#' Time per tree
#' @param x An [smrf()] fit, a forest, or a [tree_timing()] data.frame.
#' @param main Title.
#' @param dark Dark background.
#' @export
plot_tree_timing <- function(x, main = "Time to grow each tree", dark = FALSE) {
  tt <- if (inherits(x, "smrf")) x$timing else if (is.data.frame(x)) x else tree_timing(x)
  st <- smrf_style(dark); col <- smrf_colors()
  op <- smrf_par(st); on.exit(graphics::par(op))
  ramp <- grDevices::colorRamp(c(st$b, st$a, col[["wine"]]))
  rel <- if (diff(range(tt$seconds)) > 0) (tt$seconds - min(tt$seconds)) / diff(range(tt$seconds)) else rep(0.3, nrow(tt))
  bc <- grDevices::rgb(ramp(rel), maxColorValue = 255)
  graphics::barplot(tt$seconds, names.arg = tt$tree, col = bc, border = NA, space = 0.25,
                    xlab = "Tree", ylab = "Seconds", main = main, font.main = 2)
  graphics::abline(h = mean(tt$seconds), col = st$line, lwd = 2, lty = 2)
  graphics::legend("topright", bty = "n", lty = 2, lwd = 2, col = st$line, text.col = st$fg,
                   legend = sprintf("mean %.3f s", mean(tt$seconds)))
}

#' Permutation null distribution
#' @param x A [smrf_permutation_test()] result.
#' @param main Title.
#' @param dark Dark background.
#' @export
plot_permutation <- function(x, main = "Permutation null distribution of T", dark = FALSE) {
  st <- smrf_style(dark); col <- smrf_colors()
  r <- range(c(x$T_perm, x$T_obs)); r <- r + c(-1, 1) * 0.05 * diff(r)
  op <- smrf_par(st); on.exit(graphics::par(op))
  h <- graphics::hist(x$T_perm, breaks = 25, plot = FALSE)
  graphics::plot(h, col = ifelse(h$mids >= x$T_obs, col[["rose"]], col[["cerulean"]]),
                 border = st$bg, xlim = r, main = main, font.main = 2,
                 xlab = "T = MSE_null - MSE_full")
  graphics::abline(v = x$T_obs, col = st$line, lwd = 3)
  graphics::legend("topleft", bty = "n", text.col = st$fg,
                   legend = sprintf("T_obs = %.3g\np = %.3g", x$T_obs, x$p_value))
}

#' Draw the top of one tree
#' @param tree One tree.
#' @param markers Marker names for the split labels.
#' @param max_levels Levels to draw.
#' @param qtn Optional marker names highlighted in wine.
#' @param dark Dark background.
#' @export
plot_tree <- function(tree, markers = NULL, max_levels = 4, qtn = NULL, dark = FALSE) {
  col <- smrf_colors(); st <- smrf_style(dark)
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
  op <- graphics::par(mar = c(0.5, 0.5, 0.5, 0.5), bg = st$bg); on.exit(graphics::par(op))
  ys <- vapply(nodes, `[[`, 0, "y")
  graphics::plot(NA, xlim = c(-0.02, 1.02), ylim = c(min(ys) - 0.5, 0.5), axes = FALSE, ann = FALSE)
  for (nd in nodes) if (!is.na(nd$parent)) {
    p <- nodes[[nd$parent]]
    graphics::segments(p$x, p$y, nd$x, nd$y, col = grDevices::adjustcolor(st$b, 0.8), lwd = 2.2)
  }
  cex <- if (max_levels >= 4) 0.65 else 0.85
  for (nd in nodes) {
    bg <- if (nd$q) col[["wine"]] else if (nd$leaf) col[["cream"]] else col[["blue"]]
    fg <- if (nd$leaf && !nd$q) col[["wine_dark"]] else "white"
    hw <- graphics::strwidth(nd$lab, cex = cex) / 2 + 0.012
    hh <- graphics::strheight(nd$lab, cex = cex) / 2 + 0.12
    graphics::rect(nd$x - hw, nd$y - hh, nd$x + hw, nd$y + hh, col = bg, border = if (dark) st$bg else col[["navy"]], lwd = 1.2)
    graphics::text(nd$x, nd$y, nd$lab, cex = cex, col = fg, font = if (nd$leaf) 1 else 2)
  }
}

`%||%` <- function(a, b) if (is.null(a)) b else a

#' @export
plot.smrf <- function(x, qtn = NULL, ...) plot_importance(x, qtn = qtn, ...)
