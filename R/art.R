# Vector artwork (DNA helix with kernel base pairs, a blue-corn cob) shared by the
# Shiny app and the vignette. All functions return SVG markup as a string.

.art <- new.env(parent = emptyenv())
.art$n <- 0L
# unique ids for gradients without touching the random number stream
svg_uid <- function() { .art$n <- .art$n + 1L; .art$n }

kernel_palette <- c(blue = "#2F5BE0", cobalt = "#1D3AA8", sky = "#5C8DFF",
                    cerulean = "#A5BCD6", cream = "#F5EFC6", wine = "#7A1426")

svg_gradients <- function(id) {
  stops <- function(c1, c2, c3) sprintf(
    '<stop offset="0" stop-color="%s"/><stop offset="0.55" stop-color="%s"/><stop offset="1" stop-color="%s"/>', c1, c2, c3)
  paste0(
    sprintf('<radialGradient id="%s-k-blue" cx="0.35" cy="0.3" r="0.8">%s</radialGradient>', id, stops("#9CBCFF", "#2F5BE0", "#13265C")),
    sprintf('<radialGradient id="%s-k-cobalt" cx="0.35" cy="0.3" r="0.8">%s</radialGradient>', id, stops("#6F8FE8", "#1D3AA8", "#0B1B3F")),
    sprintf('<radialGradient id="%s-k-sky" cx="0.35" cy="0.3" r="0.8">%s</radialGradient>', id, stops("#D3E1FF", "#5C8DFF", "#1D3AA8")),
    sprintf('<radialGradient id="%s-k-cerulean" cx="0.35" cy="0.3" r="0.8">%s</radialGradient>', id, stops("#FFFFFF", "#A5BCD6", "#5F7AA0")),
    sprintf('<radialGradient id="%s-k-cream" cx="0.35" cy="0.3" r="0.8">%s</radialGradient>', id, stops("#FFFDF0", "#F5EFC6", "#C9B57A")),
    sprintf('<radialGradient id="%s-k-wine" cx="0.35" cy="0.3" r="0.8">%s</radialGradient>', id, stops("#E0607A", "#7A1426", "#3A0A0E")),
    sprintf('<linearGradient id="%s-husk" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="#9BD37F"/><stop offset="1" stop-color="#2E6B2F"/></linearGradient>', id),
    sprintf('<radialGradient id="%s-glow" cx="0.5" cy="0.5" r="0.5"><stop offset="0" stop-color="#4F8DFF" stop-opacity="0.45"/><stop offset="1" stop-color="#4F8DFF" stop-opacity="0"/></radialGradient>', id))
}

#' DNA double helix whose base pairs are maize kernels
#' @noRd
helix_svg <- function(width = 600, height = 120, turns = 3, amp = NULL, strand_a = "#4F8DFF",
                      strand_b = "#C2405A", rungs = 12, opacity = 1, id = NULL) {
  if (is.null(id)) id <- paste0("hx", svg_uid())
  if (is.null(amp)) amp <- height * 0.34
  cy <- height / 2; lam <- width / turns
  xs <- seq(0, width, length.out = 400)
  ya <- cy + amp * sin(2 * pi * xs / lam); yb <- cy - amp * sin(2 * pi * xs / lam)
  front_a <- cos(2 * pi * xs / lam) > 0
  seg <- function(y, keep, col, w, op) {
    r <- rle(keep); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
    paste(vapply(which(r$values), function(k) {
      i <- starts[k]:ends[k]
      sprintf('<polyline points="%s" fill="none" stroke="%s" stroke-width="%g" stroke-linecap="round" opacity="%g"/>',
              paste(sprintf("%.1f,%.1f", xs[i], y[i]), collapse = " "), col, w, op)
    }, ""), collapse = "")
  }
  cols <- rep(c("cream", "sky", "wine", "cerulean", "blue", "cream"), length.out = rungs * turns)
  rx <- seq(lam / (2 * rungs), width, by = lam / rungs)
  rung <- paste(vapply(seq_along(rx), function(k) {
    x <- rx[k]; a <- cy + amp * sin(2 * pi * x / lam); b <- cy - amp * sin(2 * pi * x / lam)
    d <- abs(sin(2 * pi * x / lam))
    if (d < 0.12) return("")
    sprintf('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#A5BCD6" stroke-width="2" opacity="0.55"/>
             <ellipse cx="%.1f" cy="%.1f" rx="%.1f" ry="%.1f" fill="url(#%s-k-%s)"/>',
            x, a, x, b, x, (a + b) / 2, 4 + 2 * d, 5 + 3 * d, id, cols[k])
  }, ""), collapse = "")
  sprintf('<svg viewBox="0 0 %g %g" width="100%%" xmlns="http://www.w3.org/2000/svg" preserveAspectRatio="xMidYMid meet" style="opacity:%g"><defs>%s</defs>%s%s%s%s%s</svg>',
          width, height, opacity, svg_gradients(id),
          seg(ya, !front_a, strand_a, 5, 0.45), seg(yb, front_a, strand_b, 5, 0.45), rung,
          seg(ya, front_a, strand_a, 7, 1), seg(yb, !front_a, strand_b, 7, 1))
}

#' A blue-corn ear with a DNA helix running behind it
#'
#' Kernels sit in straight rows around a cylinder; each kernel gets a pillow
#' highlight and the whole ear a cylinder shade, so it reads as a real ear of
#' blue maize. A few kernels are wine (the "QTNs").
#' @noRd
cob_svg <- function(width = 420, height = 560, seed = 7, helix = TRUE) {
  id <- paste0("cob", svg_uid())
  # local stream so drawing never changes the user's random numbers
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv()) else NULL
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()))
  set.seed(seed)
  cx <- 210; top <- 70; bot <- 440; R <- 82
  n_rows <- 18; n_len <- 30
  h <- (bot - top) / n_len
  radius <- function(t) R * (0.5 + 0.5 * sqrt(pmin(1, t / 0.45))) * (1 - 0.06 * t) *
    sqrt(pmax(0, 1 - pmax(0, 1 - t / 0.2)^2)) *
    sqrt(pmax(0, 1 - pmax(0, (t - 0.95) / 0.06)^2))
  # blue maize kernel colours: slate, indigo, violet-blue, a few dark, wine and pale
  cols <- c("#2C3F92", "#24337A", "#3A55B4", "#1B2459", "#4A4C9E", "#5D77C4", "#141A40", "#7A1426", "#C9D3EA")
  prob <- c(.22, .2, .17, .12, .1, .08, .05, .035, .025)
  kern <- character(0)
  for (i in seq_len(n_len)) {
    t <- (i - 0.5) / n_len
    y <- top + t * (bot - top)
    r <- radius(t)
    if (r < 8) next
    k_h <- h * (if (t < 0.12) 0.7 + 2.5 * t else 1)
    for (j in seq_len(n_rows)) {
      th <- -pi + (j - 0.5 + (i %% 2) * 0.12) / n_rows * 2 * pi
      if (cos(th) <= 0.05) next
      a1 <- th - pi / n_rows * 0.9; a2 <- th + pi / n_rows * 0.9
      x1 <- cx + r * sin(a1); x2 <- cx + r * sin(a2)
      w <- x2 - x1
      if (w < 1.5) next
      colr <- sample(cols, 1, prob = prob)
      undeveloped <- t < 0.08 && stats::runif(1) < 0.5
      if (undeveloped) colr <- "#B8B08A"
      rr <- min(w, k_h) * 0.38
      kern <- c(kern, sprintf(
        '<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" rx="%.1f" fill="%s"/><rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" rx="%.1f" fill="url(#%s-pillow)"/>',
        x1 + 0.6, y - k_h / 2 + 0.6, w - 1.2, k_h - 1.2, rr, colr,
        x1 + 0.6, y - k_h / 2 + 0.6, w - 1.2, k_h - 1.2, rr, id))
    }
  }
  ts <- seq(0, 1, length.out = 80)
  ys <- top + ts * (bot - top); rs <- radius(ts) + 1
  outline <- paste0("M", paste(sprintf("%.1f,%.1f", c(cx + rs, rev(cx - rs)), c(ys, rev(ys))), collapse = " L"), " Z")

  leaf <- function(bx, by, tx, ty, bulge, fill, veins = 6, op = 1) {
    dx <- tx - bx; dy <- ty - by; L <- sqrt(dx^2 + dy^2); nx <- -dy / L; ny <- dx / L
    mx <- bx + dx * 0.5; my <- by + dy * 0.5
    edge <- sprintf('M%.1f %.1f Q%.1f %.1f %.1f %.1f Q%.1f %.1f %.1f %.1f Z', bx - nx * bulge * 0.3, by - ny * bulge * 0.3,
                    mx + nx * bulge, my + ny * bulge, tx, ty, mx - nx * bulge * 0.25, my - ny * bulge * 0.25,
                    bx + nx * bulge * 0.3, by + ny * bulge * 0.3)
    v <- vapply(seq(-0.15, 0.85, length.out = veins), function(f)
      sprintf('<path d="M%.1f %.1f Q%.1f %.1f %.1f %.1f" />', bx + nx * bulge * 0.25 * f, by + ny * bulge * 0.25 * f,
              mx + nx * bulge * f, my + ny * bulge * f, tx, ty), "")
    sprintf('<g opacity="%g"><path d="%s" fill="url(#%s-%s)" stroke="#3E5E2A" stroke-width="1"/><g stroke="#2F4A20" stroke-width="0.7" fill="none" opacity="0.35">%s</g></g>',
            op, edge, id, fill, paste(v, collapse = ""))
  }
  silk <- paste(vapply(seq_len(40), function(k) {
    ang <- stats::runif(1, -1.3, 1.3); len <- stats::runif(1, 60, 150)
    ex <- cx + sin(ang) * len; ey <- top - 25 + abs(sin(ang)) * len * 0.55
    sprintf('<path d="M%.1f %.1f Q%.1f %.1f %.1f %.1f" stroke="%s" stroke-width="%.1f" opacity="%.2f"/>',
            cx + stats::runif(1, -6, 6), top + 2, cx + sin(ang) * len * 0.3, top - 45 - stats::runif(1, 0, 35), ex, ey,
            sample(c("#D9B36A", "#B8864B", "#E8D3A0", "#8C5A33"), 1), stats::runif(1, 0.7, 1.5), stats::runif(1, 0.55, 0.9))
  }, ""), collapse = "")
  hx <- if (helix) sprintf('<g transform="translate(-70 170) rotate(-28 280 120)" opacity="0.85">%s</g>',
                           sub("<svg ", '<svg x="0" y="0" width="560" height="240" ', helix_svg(560, 240, turns = 2.5, id = paste0(id, "h")))) else ""
  defs <- paste0(svg_gradients(id),
    sprintf('<radialGradient id="%s-pillow" cx="0.36" cy="0.3" r="0.8"><stop offset="0" stop-color="#ffffff" stop-opacity="0.55"/><stop offset="0.28" stop-color="#ffffff" stop-opacity="0.1"/><stop offset="0.7" stop-color="#000000" stop-opacity="0.05"/><stop offset="1" stop-color="#000000" stop-opacity="0.5"/></radialGradient>', id),
    sprintf('<linearGradient id="%s-cyl" x1="0" x2="1" y1="0" y2="0"><stop offset="0" stop-color="#000" stop-opacity="0.75"/><stop offset="0.2" stop-color="#000" stop-opacity="0.2"/><stop offset="0.36" stop-color="#fff" stop-opacity="0.14"/><stop offset="0.5" stop-color="#fff" stop-opacity="0"/><stop offset="0.8" stop-color="#000" stop-opacity="0.35"/><stop offset="1" stop-color="#000" stop-opacity="0.8"/></linearGradient>', id),
    sprintf('<linearGradient id="%s-huskA" x1="0" y1="1" x2="0" y2="0"><stop offset="0" stop-color="#4F7A35"/><stop offset="0.55" stop-color="#8DB062"/><stop offset="1" stop-color="#D6D9A0"/></linearGradient>', id),
    sprintf('<linearGradient id="%s-huskB" x1="0" y1="1" x2="0" y2="0"><stop offset="0" stop-color="#3C6129"/><stop offset="0.6" stop-color="#6E9648"/><stop offset="1" stop-color="#B9C98A"/></linearGradient>', id),
    sprintf('<clipPath id="%s-clip"><path d="%s"/></clipPath>', id, outline))
  sprintf('<svg viewBox="0 0 %g %g" width="100%%" xmlns="http://www.w3.org/2000/svg"><defs>%s</defs>
    <ellipse cx="210" cy="270" rx="200" ry="250" fill="url(#%s-glow)"/>
    %s
    %s%s
    <g clip-path="url(#%s-clip)"><path d="%s" fill="#0C1030"/>%s<rect x="%g" y="%g" width="%g" height="%g" fill="url(#%s-cyl)"/></g>
    <g fill="none" stroke-linecap="round">%s</g>
    %s%s%s
    <path d="M200 492 C204 512 206 530 204 548 L218 548 C220 530 218 510 220 492 Z" fill="#6B7F3E" stroke="#3E5E2A" stroke-width="1"/>
  </svg>', width, height, defs, id, hx,
          leaf(205, 500, 118, 230, 80, "huskB", op = 0.95), leaf(215, 500, 304, 220, 80, "huskB", op = 0.95),
          id, outline, paste(kern, collapse = ""), cx - R - 4, top - 4, 2 * R + 8, bot - top + 8, id, silk,
          leaf(206, 505, 104, 380, 72, "huskA"), leaf(214, 505, 322, 370, 72, "huskA"),
          leaf(210, 508, 246, 392, 42, "huskA", veins = 5))
}
