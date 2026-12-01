# Builds the small maize (Ames panel) example shipped with the package: data/maize_example.rda
#
# Source files (not in the repository, ~213 MB):
#   new_scenarios/scenario_strong_additive/Ames_panel.{bed,bim,fam}
#   new_scenarios/scenario_strong_additive/Simulated_Data_Rep1_Herit_0.99.txt
#   new_scenarios/scenario_strong_additive/Additive_Selected_QTNs.txt
#
# Usage (from smrfpkg/):  Rscript data-raw/make_maize_example.R <folder with the files above>
#
# The example keeps 300 lines and 2,000 SNPs: the two strong-additive QTNs, the 150 nearest
# polymorphic SNPs on each side of them (their LD neighbourhoods), and 1,398 background SNPs drawn at random
# from the other chromosomes' common SNPs. The kinship matrix is VanRaden on 20,000 random
# genome-wide SNPs of the same 300 lines, so Stage 1 sees realistic relatedness.

args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args)) args[1] else "."
f <- function(x) file.path(src, x)

n_ind <- 300; flank <- 150; n_k <- 20000
set.seed(2026)

bim <- read.table(f("Ames_panel.bim"), stringsAsFactors = FALSE,
                  col.names = c("chr", "snp", "cm", "pos", "a1", "a2"))
fam <- read.table(f("Ames_panel.fam"), stringsAsFactors = FALSE, comment.char = "")
ids <- fam[[2]]
n <- length(ids); p <- nrow(bim); bps <- ceiling(n / 4)

con <- file(f("Ames_panel.bed"), "rb")
magic <- readBin(con, "raw", 3)
stopifnot(identical(magic, as.raw(c(0x6c, 0x1b, 0x01))))  # SNP-major
raw <- readBin(con, "raw", bps * p); close(con)
dim(raw) <- c(bps, p)

# decode selected SNP columns to the repository coding: +1 hom a1, 0 het, -1 hom a2, NA missing
decode <- function(cols, rows) {
  lut <- c(1L, NA_integer_, 0L, -1L)  # plink 2-bit codes 00, 01, 10, 11
  out <- matrix(NA_integer_, length(rows), length(cols))
  byte <- (rows - 1) %/% 4 + 1; shift <- ((rows - 1) %% 4) * 2
  for (k in seq_along(cols)) {
    b <- as.integer(raw[byte, cols[k]])
    out[, k] <- lut[bitwAnd(bitwShiftR(b, shift), 3L) + 1L]
  }
  out
}

pheno <- read.table(f("Simulated_Data_Rep1_Herit_0.99.txt"), header = TRUE, comment.char = "",
                    stringsAsFactors = FALSE, check.names = FALSE)
names(pheno) <- c("id", "y")
qtn <- read.table(f("Additive_Selected_QTNs.txt"), header = TRUE, stringsAsFactors = FALSE)

rows <- sort(sample(match(pheno$id, ids), n_ind))

qtn_idx <- match(qtn$snp, bim$snp)
maf <- function(G) { p1 <- colMeans((G + 1) / 2, na.rm = TRUE); pmin(p1, 1 - p1) }
# some SNPs (no alleles in the .bim) are coded heterozygous in every line; skip those
usable <- function(G, min_maf) maf(G) >= min_maf & colMeans(G == 0, na.rm = TRUE) < 0.5
# QTN windows: the 150 nearest polymorphic SNPs (MAF >= 0.01 in the 300 lines) on each side
win <- sort(unlist(lapply(qtn_idx, function(i) {
  lo <- max(1, i - 1500):(i - 1); hi <- (i + 1):min(p, i + 1500)
  lo <- lo[bim$chr[lo] == bim$chr[i]]; hi <- hi[bim$chr[hi] == bim$chr[i]]
  lo <- lo[usable(decode(lo, rows), 0.01)]; hi <- hi[usable(decode(hi, rows), 0.01)]
  c(utils::tail(lo, flank), i, utils::head(hi, flank))
})))

# background: common SNPs (MAF >= 0.05 in the 300 lines, < 10% missing) away from the QTN chromosomes
pool <- setdiff(which(!bim$chr %in% bim$chr[qtn_idx]), win)
cand <- sort(sample(pool, 6000))
G <- decode(cand, rows)
ok <- usable(G, 0.05) & colMeans(is.na(G)) < 0.1
bg <- sort(sample(cand[ok], 2000 - length(win)))

cols <- sort(c(win, bg))
X <- decode(cols, rows)
dimnames(X) <- list(ids[rows], bim$snp[cols])

# kinship (VanRaden) from 20,000 random SNPs; missing genotypes set to the column mean
kc <- sort(sample(p, n_k))
Z <- decode(kc, rows) + 1  # 0/1/2
pf <- colMeans(Z, na.rm = TRUE) / 2
keep <- pf > 0 & pf < 1 & colMeans(Z == 1, na.rm = TRUE) < 0.5  # drop all-heterozygous columns
Z <- Z[, keep]; pf <- pf[keep]
for (j in seq_len(ncol(Z))) Z[is.na(Z[, j]), j] <- 2 * pf[j]
Zc <- sweep(Z, 2, 2 * pf)
K <- tcrossprod(Zc) / (2 * sum(pf * (1 - pf)))
dimnames(K) <- list(ids[rows], ids[rows])

map <- data.frame(snp = bim$snp[cols], chr = bim$chr[cols], pos = bim$pos[cols],
                  a1 = bim$a1[cols], a2 = bim$a2[cols], stringsAsFactors = FALSE)
map$maf <- round(maf(X), 4)

maize_example <- list(
  X = X,
  y = setNames(pheno$y[match(ids[rows], pheno$id)], ids[rows]),
  K = K,
  map = map,
  qtn = data.frame(snp = qtn$snp, chr = qtn$chr, pos = qtn$pos, maf_panel = qtn$maf,
                   effect = c(0.80, 0.64), stringsAsFactors = FALSE),
  info = paste0("Ames maize panel subset: ", n_ind, " lines x ", ncol(X), " SNPs. ",
                "Phenotype: strong additive scenario, replicate 1 (2 QTNs, h2 = 0.99). ",
                "K: VanRaden from ", sum(keep), " genome-wide SNPs.")
)
stopifnot(all(qtn$snp %in% colnames(X)), !anyNA(maize_example$y))
dir.create("data", showWarnings = FALSE)
save(maize_example, file = "data/maize_example.rda", compress = "xz")
cat(maize_example$info, "\n")
print(file.size("data/maize_example.rda"))
