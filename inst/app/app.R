# SMRF pilot app. Launch with smrfR::run_smrf_app()

library(shiny)
library(bslib)
library(smrfR)

zea_svg <- smrfR:::zea_svg
helix_svg <- smrfR:::helix_svg
bp <- function(mar = c(4, 4.5, 2.5, 1)) smrfR:::smrf_par(smrfR:::smrf_style(FALSE), mar)
source("messages.R", local = TRUE)

data("maize_example", package = "smrfR", envir = environment())
pal <- smrfR:::smrf_colors()

steps <- c("data", "pheno", "stage1", "trees", "importance", "perm")
step_icon <- c(data = "1", pheno = "2", stage1 = "3", trees = "4", importance = "5", perm = "6")

theme <- bs_theme(
  version = 5, primary = pal[["blue"]], secondary = pal[["wine"]], info = pal[["sky"]],
  danger = pal[["wine"]], bg = "#EEF3FB", fg = pal[["navy"]],
  base_font = font_collection("Plus Jakarta Sans", "Inter", "Segoe UI", "Helvetica Neue", "Arial", "sans-serif"),
  heading_font = font_collection("Fraunces", "Georgia", "serif"),
  "border-radius" = "1rem"
)

vb <- function(title, value, sub = NULL, tone = "blue") {
  value_box(title = title, value = value, p(sub), class = paste0("vb-", tone),
            theme = value_box_theme(bg = if (tone == "wine") pal[["wine"]] else pal[["blue"]], fg = "white"))
}

nav_buttons <- function(back = NULL, nxt = NULL) {
  div(class = "wizard-nav",
      if (!is.null(back)) actionButton(paste0("back_", back), "← Back", class = "btn-outline-primary"),
      if (!is.null(nxt)) actionButton(paste0("next_", nxt), "Next →", class = "btn-primary"))
}

ui <- page_sidebar(
  title = div(class = "app-hero",
    div(class = "hero-text",
      div(class = "hero-kicker", "Statistical-genomics Mixed Random Forest"),
      div(class = "app-title", HTML('smrf<span class="r">R</span>'), span(class = "subtitle", "pilot lab \u00b7 maize genomics"))),
    div(class = "hero-helix", HTML(helix_svg(620, 90, turns = 3.2, rungs = 10)))),
  theme = theme,
  fillable = FALSE,
  tags$head(
    tags$link(rel = "preconnect", href = "https://fonts.googleapis.com"),
    tags$link(rel = "stylesheet", href = "https://fonts.googleapis.com/css2?family=Fraunces:opsz,wght@9..144,600;9..144,700&family=Plus+Jakarta+Sans:wght@400;500;600;700&display=swap"),
    tags$link(rel = "stylesheet", href = "smrf.css")),
  sidebar = sidebar(
    width = 300, open = "always",
    div(class = "mascot-box", uiOutput("mascot"), uiOutput("bubble")),
    radioButtons("lang", NULL, c("Português" = "pt", "English" = "en"), inline = TRUE),
    uiOutput("stepper")
  ),
  navset_hidden(
    id = "wizard",
    # ------------------------------------------------------------------ 1 data
    nav_panel_hidden("data",
      card(card_header(uiOutput("h_data", inline = TRUE)),
        layout_columns(col_widths = c(5, 7),
          div(
            radioButtons("data_src", "Marker data",
                         c("Maize example (Ames panel, 300 lines x 2,000 SNPs)" = "maize",
                           "Upload my own .rds (list with X, y, K, optional map)" = "upload")),
            conditionalPanel("input.data_src == 'upload'",
              fileInput("data_file", NULL, accept = ".rds"),
              helpText("X: lines x SNPs coded +1/0/-1. y: phenotype. K: kinship (computed with VanRaden if missing). map: snp, chr, pos.")),
            uiOutput("data_info")
          ),
          div(layout_columns(col_widths = c(4, 4, 4),
                uiOutput("vb_n"), uiOutput("vb_p"), uiOutput("vb_chr")),
              layout_columns(col_widths = c(6, 6),
                plotOutput("plot_maf", height = 230), plotOutput("plot_K", height = 230)))
        ),
        nav_buttons(nxt = "data"))),
    # ------------------------------------------------------------------ 2 phenotype
    nav_panel_hidden("pheno",
      card(card_header(uiOutput("h_pheno", inline = TRUE)),
        layout_columns(col_widths = c(5, 7),
          div(
            radioButtons("pheno_src", "Phenotype",
                         c("Manuscript trait: strong additive, replicate 1 (2 QTNs)" = "paper",
                           "Simulate a new additive trait on these markers" = "sim")),
            conditionalPanel("input.pheno_src == 'sim'",
              checkboxInput("sim_paper_qtn", "Use the manuscript QTNs (S9_146152719, S5_191076624)", TRUE),
              conditionalPanel("!input.sim_paper_qtn",
                sliderInput("sim_nqtn", "Number of QTNs", 1, 10, 3, step = 1)),
              sliderInput("sim_h2", "Heritability explained by the QTNs", 0.05, 0.95, 0.5, step = 0.05),
              sliderInput("sim_poly", "Extra polygenic background (from K)", 0, 0.6, 0, step = 0.05),
              numericInput("sim_seed", "Seed", 2026, min = 1),
              actionButton("sim_go", "Simulate", class = "btn-primary")),
            br(), tableOutput("qtn_table")
          ),
          plotOutput("plot_y", height = 300)),
        nav_buttons("pheno", "pheno"))),
    # ------------------------------------------------------------------ 3 stage 1
    nav_panel_hidden("stage1",
      card(card_header(uiOutput("h_stage1", inline = TRUE)),
        p(class = "lead-sm", "Stage 1 fits an intercept-only linear mixed model with the kinship matrix and keeps the conditional residuals e = y - beta - g_hat. The forest is grown on e, so markers are ranked after relatedness is accounted for."),
        actionButton("s1_go", "Fit the mixed model", class = "btn-primary btn-lg"),
        br(), br(),
        layout_columns(col_widths = c(3, 3, 3, 3),
          uiOutput("vb_sg"), uiOutput("vb_se"), uiOutput("vb_h2"), uiOutput("vb_s1t")),
        layout_columns(col_widths = c(6, 6),
          plotOutput("plot_g", height = 280), plotOutput("plot_e", height = 280)),
        nav_buttons("stage1", "stage1"))),
    # ------------------------------------------------------------------ 4 trees
    nav_panel_hidden("trees",
      card(card_header(uiOutput("h_trees", inline = TRUE)),
        layout_columns(col_widths = c(4, 8),
          div(
            sliderInput("n_trees", "Number of trees", 5, 200, 50, step = 5),
            checkboxInput("full_depth", "Grow to full depth (no max_depth)", FALSE),
            conditionalPanel("!input.full_depth",
              sliderInput("max_depth", "max_depth", 2, 30, 10, step = 1)),
            selectInput("mtry", "SNPs tried per node (mtry)",
                        c("All SNPs (as published)" = "all", "sqrt(p)" = "sqrt", "p / 3" = "third")),
            radioButtons("engine", "Split search",
                         c("Fast (vectorised, same trees)" = "fast", "Original (published loops)" = "original")),
            numericInput("rf_seed", "Seed", 1, min = 1),
            div(actionButton("rf_go", "Grow the forest", class = "btn-primary btn-lg")),
            helpText("Manuscript settings: 50 trees, max_depth = 10, all SNPs.")
          ),
          div(
            layout_columns(col_widths = c(3, 3, 3, 3),
              uiOutput("vb_rft"), uiOutput("vb_tpt"), uiOutput("vb_depth"), uiOutput("vb_scale")),
            navset_card_underline(
              nav_panel("Time per tree", plotOutput("plot_timing", height = 280)),
              nav_panel("Look inside tree 1", div(class = "dark-plot", plotOutput("plot_tree", height = 360))),
              nav_panel("Engine benchmark",
                p("Grows the same 3 trees (max_depth 8) with both engines on 250 to 2,000 SNPs. Same seed, so the trees are identical; only the time changes."),
                actionButton("bench_go", "Run benchmark", class = "btn-outline-primary"),
                plotOutput("plot_bench", height = 260), tableOutput("bench_table")))
          )),
        nav_buttons("trees", "trees"))),
    # ------------------------------------------------------------------ 5 importance
    nav_panel_hidden("importance",
      card(card_header(uiOutput("h_imp", inline = TRUE)),
        layout_columns(col_widths = c(9, 3),
          radioButtons("imp_measure", NULL, c("Split-frequency FI (SMRF)" = "feature_importance",
                                               "Mean decrease in impurity" = "mdi"), inline = TRUE),
          selectInput("imp_chr", NULL, c("All chromosomes" = "all"))),
        div(class = "dark-plot", plotOutput("plot_imp", height = 360)),
        layout_columns(col_widths = c(7, 5),
          div(h6("Top 15 markers"), tableOutput("top_table")),
          div(h6("Where are the true QTNs?"), tableOutput("qtn_rank"))),
        nav_buttons("importance", "importance"))),
    # ------------------------------------------------------------------ 6 permutation
    nav_panel_hidden("perm",
      card(card_header(uiOutput("h_perm", inline = TRUE)),
        layout_columns(col_widths = c(4, 8),
          div(
            p("Is there any signal at all? Keep a fixed 70/30 train/test split, measure T = MSE_null - MSE_full on the test lines, then permute the residuals and refit B times."),
            radioButtons("perm_backend", "Forest used in the test",
                         c("ranger, as in the manuscript (R/07)" = "ranger", "SMRF trees (fast engine)" = "smrf")),
            sliderInput("B", "Permutations (B)", 10, 500, 100, step = 10),
            sliderInput("perm_trees", "Trees per forest", 5, 500, 100, step = 5),
            conditionalPanel("input.perm_backend == 'smrf'",
              sliderInput("perm_depth", "max_depth", 2, 15, 10, step = 1)),
            div(actionButton("perm_go", "Run the permutation test", class = "btn-primary btn-lg")),
            helpText("The manuscript used B = 1000 with ranger.")
          ),
          div(layout_columns(col_widths = c(4, 4, 4),
                uiOutput("vb_tobs"), uiOutput("vb_pval"), uiOutput("vb_permt")),
              plotOutput("plot_perm", height = 300))),
        nav_buttons("perm")))
  )
)

server <- function(input, output, session) {
  rv <- reactiveValues(mood = "happy", event = NULL, done = character(0),
                       stage1 = NULL, fit = NULL, perm = NULL, bench = NULL, qtn = NULL, y = NULL)
  L <- reactive(input$lang %||% "pt")
  msg <- function(key, ...) tr(L(), key, ...)
  say <- function(event, mood = "happy") { rv$event <- event; rv$mood <- mood }
  mark_done <- function(s) rv$done <- union(rv$done, s)
  clear_after <- function(s) {
    later <- steps[seq_along(steps) > match(s, steps)]
    rv$done <- setdiff(rv$done, later)
    if ("stage1" %in% later) rv$stage1 <- NULL
    if ("trees" %in% later) rv$fit <- NULL
    rv$perm <- NULL
  }

  # ---------------- data
  dat <- reactive({
    if (input$data_src == "maize") return(maize_example)
    req(input$data_file)
    d <- tryCatch(readRDS(input$data_file$datapath), error = function(e) NULL)
    validate(need(is.list(d) && !is.null(d$X), "The .rds must be a list with at least X."))
    d$X <- as.matrix(d$X)
    if (is.null(colnames(d$X))) colnames(d$X) <- paste0("snp", seq_len(ncol(d$X)))
    if (is.null(d$K)) d$K <- vanraden_kinship(d$X)
    if (is.null(d$map)) d$map <- data.frame(snp = colnames(d$X), chr = 1, pos = seq_len(ncol(d$X)))
    if (is.null(d$qtn)) d$qtn <- data.frame(snp = character(0), chr = integer(0), pos = numeric(0))
    d
  })
  observeEvent(dat(), { clear_after("data"); rv$y <- NULL })
  output$data_info <- renderUI({
    d <- dat()
    if (!is.null(d$info)) div(class = "info-note", d$info)
  })
  output$vb_n <- renderUI(vb("Lines", format(nrow(dat()$X), big.mark = ",")))
  output$vb_p <- renderUI(vb("SNPs", format(ncol(dat()$X), big.mark = ",")))
  output$vb_chr <- renderUI(vb("Chromosomes", length(unique(dat()$map$chr))))
  output$plot_maf <- renderPlot({
    op <- bp(); on.exit(par(op))
    hist(compute_maf(dat()$X), breaks = 25, col = pal[["blue"]], border = "white",
         main = "Minor allele frequency", xlab = "MAF")
  })
  output$plot_K <- renderPlot({
    K <- dat()$K; o <- stats::hclust(stats::as.dist(max(K) - K))$order
    op <- bp(c(1, 1, 2.5, 1)); on.exit(par(op))
    off <- K[upper.tri(K)]
    zl <- stats::quantile(off, c(0.01, 0.995))
    image(pmin(pmax(K[o, o], zl[1]), zl[2]), zlim = zl,
          col = grDevices::colorRampPalette(c("#FFFFFF", pal[["ice"]], pal[["sky"]], pal[["blue"]], pal[["wine"]]))(60),
          axes = FALSE, main = "Kinship (VanRaden, clustered)")
  })

  # ---------------- phenotype
  y_now <- reactive({
    if (input$pheno_src == "paper" || is.null(rv$y)) {
      d <- dat()
      validate(need(!is.null(d$y), "This data set has no phenotype; simulate one."))
      return(list(y = as.numeric(d$y), qtn = d$qtn$snp))
    }
    rv$y
  })
  observeEvent(input$sim_go, {
    d <- dat()
    q <- if (isTRUE(input$sim_paper_qtn) && nrow(d$qtn)) d$qtn$snp else NULL
    s <- simulate_additive_trait(d$X, n_qtn = input$sim_nqtn, qtn = q, h2 = input$sim_h2,
                                 K = d$K, h2_poly = input$sim_poly, seed = input$sim_seed)
    rv$y <- list(y = as.numeric(s$y), qtn = s$qtn$snp, table = s$qtn)
    clear_after("pheno")
    say("simulated", "party")
  })
  observeEvent(input$pheno_src, { clear_after("pheno") }, ignoreInit = TRUE)
  output$qtn_table <- renderTable({
    yq <- y_now()
    if (!is.null(yq$table)) return(yq$table[, c("snp", "effect", "maf")])
    d <- dat(); if (!nrow(d$qtn)) return(NULL)
    m <- d$map[match(d$qtn$snp, d$map$snp), ]
    data.frame(snp = d$qtn$snp, chr = m$chr, effect = d$qtn$effect %||% NA, maf = m$maf)
  }, digits = 3, caption = "True QTNs", caption.placement = "top")
  output$plot_y <- renderPlot({
    y <- y_now()$y
    op <- bp(); on.exit(par(op))
    hist(y, breaks = 30, col = pal[["blue"]], border = "white", main = "Phenotype", xlab = "y")
  })

  # ---------------- stage 1
  observeEvent(input$s1_go, {
    say("stage1_run", "thinking")
    withProgress(message = "Fitting the mixed model...", value = 0.3, {
      rv$stage1 <- smrf_stage1(y_now()$y, dat()$K)
    })
    clear_after("stage1"); mark_done("stage1")
    say(if (rv$stage1$h2 > 0.97) "stage1_high" else "stage1_done",
        if (rv$stage1$h2 > 0.97) "worried" else "party")
  })
  s1 <- reactive({ validate(need(rv$stage1, "Click 'Fit the mixed model' first.")); rv$stage1 })
  output$vb_sg <- renderUI(vb("sigma_g", if (is.null(rv$stage1)) "-" else sprintf("%.3f", rv$stage1$sigma_g)))
  output$vb_se <- renderUI(vb("sigma_e", if (is.null(rv$stage1)) "-" else sprintf("%.3f", rv$stage1$sigma_e)))
  output$vb_h2 <- renderUI(vb("h2 (Stage 1)", if (is.null(rv$stage1)) "-" else sprintf("%.2f", rv$stage1$h2)))
  output$vb_s1t <- renderUI(vb("Time", if (is.null(rv$stage1)) "-" else sprintf("%.2f s", rv$stage1$seconds), tone = "wine"))
  output$plot_g <- renderPlot({
    s <- s1(); op <- bp(); on.exit(par(op))
    plot(s$g_hat + s$beta_hat, s$y, pch = 19, col = adjustcolor(pal[["blue"]], 0.6),
         xlab = "beta + g_hat (relatedness)", ylab = "y", main = "Phenotype vs polygenic fit",
         bty = "n")
    abline(0, 1, col = pal[["wine"]], lwd = 2)
  })
  output$plot_e <- renderPlot({
    s <- s1(); op <- bp(); on.exit(par(op))
    hist(s$residuals, breaks = 30, col = pal[["wine"]], border = "white",
         main = "Residuals the forest will learn", xlab = "e")
  })

  # ---------------- trees
  mtry_val <- reactive({
    p <- ncol(dat()$X)
    switch(input$mtry, all = NULL, sqrt = max(1L, floor(sqrt(p))), third = max(1L, floor(p / 3)))
  })
  observeEvent(input$rf_go, {
    s <- s1()
    d <- dat()
    say("trees_run", "thinking")
    n <- input$n_trees
    withProgress(message = "Growing trees", value = 0, {
      set.seed(input$rf_seed)
      rv$fit <- smrf(d$X, y_now()$y, stage1 = s, n_trees = n,
                     max_depth = if (isTRUE(input$full_depth)) NULL else input$max_depth,
                     engine = input$engine, mtry = mtry_val(), map = d$map,
                     on_tree = function(i, tree, sec) {
                       incProgress(1 / n, detail = sprintf("tree %d of %d (%.2f s)", i, n, sec))
                     })
    })
    rv$perm <- NULL; rv$done <- setdiff(rv$done, "perm")
    mark_done("trees"); mark_done("importance")
    say("trees_done", "party")
  })
  fit <- reactive({ validate(need(rv$fit, "Grow the forest first (step 4).")); rv$fit })
  output$vb_rft <- renderUI(vb("Forest time", if (is.null(rv$fit)) "-" else sprintf("%.1f s", rv$fit$forest_seconds),
                               if (!is.null(rv$fit)) paste(rv$fit$engine, "engine")))
  output$vb_tpt <- renderUI(vb("Per tree", if (is.null(rv$fit)) "-" else sprintf("%.3f s", mean(rv$fit$timing$seconds))))
  output$vb_depth <- renderUI(vb("Mean depth", if (is.null(rv$fit)) "-" else sprintf("%.1f", mean(rv$fit$timing$depth)),
                                 if (!is.null(rv$fit)) sprintf("%.0f leaves", mean(rv$fit$timing$leaves))))
  output$vb_scale <- renderUI({
    if (is.null(rv$fit)) return(vb("100 replicates", "-", tone = "wine"))
    tot <- rv$fit$forest_seconds * 100
    vb("100 replicates", if (tot < 120) sprintf("%.0f s", tot) else sprintf("%.1f min", tot / 60),
       "same size, one core", tone = "wine")
  })
  output$plot_timing <- renderPlot(plot_tree_timing(fit()))
  output$plot_tree <- renderPlot({
    f <- fit()
    plot_tree(f$trees[[1]], markers = f$markers, max_levels = 3, qtn = y_now()$qtn, dark = TRUE)
  })
  observeEvent(input$bench_go, {
    s <- s1()
    say("bench_run", "thinking")
    sizes <- c(250, 500, 1000, 2000)
    sizes <- sizes[sizes <= ncol(dat()$X)]
    k <- 0
    withProgress(message = "Benchmarking engines", value = 0, {
      rv$bench <- benchmark_engines(dat()$X, s$residuals, n_snps = sizes, n_trees = 3, max_depth = 8,
                                    on_step = function(row) {
                                      k <<- k + 1
                                      incProgress(1 / (2 * length(sizes)),
                                                  detail = sprintf("%s, %d SNPs: %.2f s/tree", row$engine, row$n_snps, row$seconds_per_tree))
                                    })
    })
    say("bench_done", "party")
  })
  output$plot_bench <- renderPlot({
    req(rv$bench); b <- rv$bench
    op <- bp(); on.exit(par(op))
    o <- b[b$engine == "original", ]; f <- b[b$engine == "fast", ]
    plot(o$n_snps, o$seconds_per_tree, type = "b", pch = 19, lwd = 2, col = pal[["wine"]], log = "y",
         ylim = range(b$seconds_per_tree), xlab = "SNPs", ylab = "Seconds per tree (log)", bty = "n",
         main = "Original vs fast split search")
    lines(f$n_snps, f$seconds_per_tree, type = "b", pch = 19, lwd = 2, col = pal[["blue"]])
    legend("topleft", c("original", "fast"), col = c(pal[["wine"]], pal[["blue"]]), lwd = 2, pch = 19, bty = "n")
  })
  output$bench_table <- renderTable({
    req(rv$bench); b <- rv$bench
    w <- reshape(b[, c("engine", "n_snps", "seconds_per_tree")], idvar = "n_snps", timevar = "engine", direction = "wide")
    names(w) <- c("SNPs", "original (s/tree)", "fast (s/tree)")
    w$SNPs <- as.integer(w$SNPs)
    w$speedup <- sprintf("%.0fx", w[[2]] / w[[3]])
    w$`same trees` <- tapply(b$same_trees, b$n_snps, all)[as.character(w$SNPs)]
    w
  }, digits = 3)

  # ---------------- importance
  observe({
    chrs <- sort(unique(dat()$map$chr))
    updateSelectInput(session, "imp_chr", choices = c("All chromosomes" = "all", setNames(chrs, paste("Chr", chrs))))
  })
  imp_view <- reactive({
    imp <- fit()$importance
    if (input$imp_chr != "all") imp <- imp[imp$chr == input$imp_chr, ]
    imp
  })
  output$plot_imp <- renderPlot(plot_importance(imp_view(), qtn = y_now()$qtn, measure = input$imp_measure,
                                                main = if (input$imp_measure == "mdi") "Mean decrease in impurity" else "SMRF feature importance", dark = TRUE))
  qtn_info <- reactive({
    imp <- fit()$importance; q <- y_now()$qtn
    if (!length(q)) return(NULL)
    imp$rank <- rank(-imp[[input$imp_measure]], ties.method = "min")
    out <- lapply(q, function(s) {
      i <- match(s, imp$marker)
      same <- which(imp$chr == imp$chr[i])
      w <- same[abs(imp$pos[same] - imp$pos[i]) <= 250000]
      best <- w[which.min(imp$rank[w])]
      data.frame(QTN = s, `QTN rank` = imp$rank[i], `FI > 0` = imp$feature_importance[i] > 0,
                 `best SNP within 250 kb` = imp$marker[best], `its rank` = imp$rank[best],
                 check.names = FALSE)
    })
    do.call(rbind, out)
  })
  output$qtn_rank <- renderTable(qtn_info())
  output$top_table <- renderTable({
    imp <- fit()$importance; q <- y_now()$qtn
    top <- head(imp[order(-imp[[input$imp_measure]]), ], 15)
    near <- vapply(seq_len(nrow(top)), function(k) {
      qi <- match(q, imp$marker); qi <- qi[imp$chr[qi] == top$chr[k]]
      if (!length(qi)) return(NA_real_)
      min(abs(imp$pos[qi] - top$pos[k])) / 1000
    }, numeric(1))
    data.frame(marker = top$marker, chr = top$chr, FI = top$feature_importance, MDI = top$mdi,
               `kb to nearest QTN` = near, check.names = FALSE)
  }, digits = 3)
  observeEvent(input$wizard, {
    if (input$wizard == "importance" && !is.null(rv$fit)) {
      qi <- qtn_info()
      if (!is.null(qi) && nrow(qi)) say("imp_found", "party") else say("imp_view", "happy")
    }
  })

  # ---------------- permutation
  if (!requireNamespace("ranger", quietly = TRUE))
    updateRadioButtons(session, "perm_backend", choices = c("SMRF trees (fast engine)" = "smrf"), selected = "smrf")
  observeEvent(input$perm_backend, {
    updateSliderInput(session, "perm_trees", value = if (input$perm_backend == "ranger") 100 else 30)
  }, ignoreInit = TRUE)
  observeEvent(input$perm_go, {
    s <- s1()
    say("perm_run", "thinking")
    B <- input$B
    withProgress(message = "Permutations", value = 0, {
      rv$perm <- smrf_permutation_test(dat()$X, s, B = B, n_trees = input$perm_trees,
                                       max_depth = input$perm_depth, backend = input$perm_backend,
                                       on_perm = function(b, Tb) incProgress(1 / B, detail = sprintf("%d of %d", b, B)))
    })
    mark_done("perm")
    say(if (rv$perm$p_value <= 0.05) "perm_sig" else "perm_ns", if (rv$perm$p_value <= 0.05) "party" else "worried")
  })
  output$vb_tobs <- renderUI(vb("T observed", if (is.null(rv$perm)) "-" else sprintf("%.3g", rv$perm$T_obs)))
  output$vb_pval <- renderUI(vb(tone = "wine", "Empirical p", if (is.null(rv$perm)) "-" else sprintf("%.3g", rv$perm$p_value),
                             if (!is.null(rv$perm)) sprintf("minimum possible %.3g", 1 / (length(rv$perm$T_perm) + 1))))
  output$vb_permt <- renderUI(vb("Time", if (is.null(rv$perm)) "-" else sprintf("%.1f s", rv$perm$seconds),
                                 if (!is.null(rv$perm)) sprintf("B = 1000 would take ~%.1f min", rv$perm$seconds / length(rv$perm$T_perm) * 1000 / 60)))
  output$plot_perm <- renderPlot({ req(rv$perm); plot_permutation(rv$perm) })

  # ---------------- navigation
  go <- function(s) { nav_select("wizard", s); rv$event <- NULL; rv$mood <- "happy" }
  for (kk in seq_along(steps)) local({
    k <- kk
    s <- steps[k]
    observeEvent(input[[paste0("step_", s)]], go(s))
    if (k < length(steps)) observeEvent(input[[paste0("next_", s)]], {
      if (s %in% c("data", "pheno")) mark_done(s)
      go(steps[k + 1])
    })
    if (k > 1) observeEvent(input[[paste0("back_", s)]], go(steps[k - 1]))
  })
  current <- reactive(input$wizard %||% "data")

  output$stepper <- renderUI({
    cur <- current()
    tags$ol(class = "stepper", lapply(steps, function(s) {
      cls <- paste("step", if (s == cur) "active", if (s %in% rv$done) "done")
      tags$li(class = cls, actionLink(paste0("step_", s),
        tagList(span(class = "num", if (s %in% rv$done) "✓" else step_icon[[s]]),
                span(class = "lab", msg(paste0("step_", s))))))
    }))
  })
  for (s in c("data", "pheno", "stage1", "trees", "imp", "perm")) local({
    key <- s
    output[[paste0("h_", key)]] <- renderUI(msg(paste0("title_", key)))
  })
  output$mascot <- renderUI(HTML(zea_svg(rv$mood, size = 118)))
  output$bubble <- renderUI({
    ev <- rv$event
    txt <- if (is.null(ev)) msg(paste0("tip_", current())) else switch(ev,
      stage1_done = msg("stage1_done", sprintf("%.2f", rv$stage1$h2)),
      stage1_high = msg("stage1_high", sprintf("%.2f", rv$stage1$h2)),
      trees_done = msg("trees_done", length(rv$fit$trees), sprintf("%.1f", rv$fit$forest_seconds),
                       sprintf("%.3f", mean(rv$fit$timing$seconds))),
      imp_found = {
        qi <- qtn_info()
        msg("imp_found", qi$`best SNP within 250 kb`[which.min(qi$`its rank`)], min(qi$`its rank`))
      },
      perm_sig = msg("perm_sig", sprintf("%.3g", rv$perm$p_value)),
      perm_ns = msg("perm_ns", sprintf("%.3g", rv$perm$p_value)),
      msg(ev))
    div(class = paste("bubble", if (rv$mood == "thinking") "busy"), HTML(txt))
  })
}

`%||%` <- function(a, b) if (is.null(a)) b else a

shinyApp(ui, server)
