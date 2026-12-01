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

#' A blue-corn cob with a DNA helix running behind it
#' @param qtn_rows Kernel positions painted wine (the "QTNs").
#' @noRd
cob_svg <- function(width = 420, height = 520, seed = 7, helix = TRUE) {
  id <- paste0("cob", svg_uid())
  # local stream so drawing never changes the user's random numbers
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv()) else NULL
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()))
  set.seed(seed)
  cx <- 210; top <- 70; bot <- 460; R <- 92
  rows <- 26; cols <- 12
  kern <- character(0)
  for (i in seq_len(rows)) {
    t <- (i - 0.5) / rows
    y <- top + t * (bot - top)
    r <- R * sqrt(1 - (1 - sin(pi * t))^2) * (1 - 0.22 * t)
    if (r < 10) next
    h <- (bot - top) / rows * 0.92
    for (j in seq_len(cols)) {
      th <- -pi / 2 + (j - 0.5 + (i %% 2) * 0.5) / cols * pi
      if (th > pi / 2) next
      x <- cx + r * sin(th); w <- max(2, r * pi / cols * cos(th) * 0.92)
      u <- stats::runif(1)
      colr <- if (u < 0.05) "wine" else if (u < 0.30) "cobalt" else if (u < 0.62) "blue" else if (u < 0.82) "sky" else if (u < 0.93) "cerulean" else "cream"
      shade <- 0.35 + 0.65 * cos(th)
      kern <- c(kern, sprintf('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" rx="%.1f" fill="url(#%s-k-%s)" opacity="%.2f"/>',
                              x - w / 2, y - h / 2, w, h, min(w, h) * 0.45, id, colr, shade))
    }
  }
  hx <- if (helix) sprintf('<g transform="translate(-70 150) rotate(-28 280 120)" opacity="0.95">%s</g>',
                           sub("<svg ", '<svg x="0" y="0" width="560" height="240" ', helix_svg(560, 240, turns = 2.5, id = paste0(id, "h")))) else ""
  sprintf('<svg viewBox="0 0 %g %g" width="100%%" xmlns="http://www.w3.org/2000/svg"><defs>%s</defs>
    <ellipse cx="210" cy="270" rx="200" ry="240" fill="url(#%s-glow)"/>
    %s
    <path d="M210 470 C150 420 92 330 120 210 C130 300 170 400 210 470 Z" fill="url(#%s-husk)" opacity="0.95"/>
    <path d="M210 470 C270 420 330 330 300 200 C290 300 250 400 210 470 Z" fill="url(#%s-husk)" opacity="0.9"/>
    <path d="M210 478 C160 470 110 430 80 360 C130 410 170 440 210 478 Z" fill="url(#%s-husk)" opacity="0.8"/>
    <ellipse cx="210" cy="265" rx="92" ry="196" fill="#0B1B3F" opacity="0.35"/>
    %s
    <path d="M210 476 C176 440 150 400 140 330 C168 380 196 420 222 452 Z" fill="url(#%s-husk)"/>
    <path d="M212 476 C246 446 276 410 292 346 C262 392 236 424 204 452 Z" fill="url(#%s-husk)" opacity="0.95"/>
    <ellipse cx="180" cy="200" rx="18" ry="110" fill="#ffffff" opacity="0.10"/>
    <g stroke="#F5EFC6" stroke-width="2" fill="none" opacity="0.85" stroke-linecap="round">
      <path d="M210 72 Q196 40 214 22 Q226 10 218 -4"/><path d="M212 72 Q228 44 246 40"/><path d="M206 74 Q186 52 180 30"/>
    </g>
    <path d="M210 478 C150 500 130 520 120 540 M210 478 C270 500 300 520 310 540" stroke="#2E6B2F" stroke-width="3" fill="none"/>
  </svg>', width, height, svg_gradients(id), id, hx, id, id, id, paste(kern, collapse = ""), id, id)
}
