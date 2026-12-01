# Input helpers and marker preprocessing.
# Same code as R/01_io_utils.R and R/02_preprocess.R in the manuscript code,
# plus a small PLINK .bed reader and a VanRaden kinship helper.

#' Normalise individual IDs
#'
#' Removes quotes and newlines, trims whitespace and replaces ":" with ".".
#' @param x Character vector of IDs.
#' @return Cleaned character vector.
#' @export
norm_ids <- function(x) {
  x <- as.character(x)
  x <- gsub('[\r\n"]', "", x)
  x <- trimws(x)
  gsub(":", ".", x)
}

#' Convert nucleotide / IUPAC calls to -1/0/+1 coding
#'
#' @param X_all_raw N x M character matrix of genotype calls.
#' @param snp_alleles_vec Length-M vector of allele pairs such as "A/G".
#' @return Integer matrix: +1 homozygous allele 1, -1 homozygous allele 2,
#'   0 heterozygous, NA missing.
#' @export
convert_nucleotides_to_alleles <- function(X_all_raw, snp_alleles_vec) {
  iupac_het <- list(R = c("A", "G"), Y = c("C", "T"), S = c("G", "C"),
                    W = c("A", "T"), K = c("G", "T"), M = c("A", "C"))
  stopifnot(length(snp_alleles_vec) == ncol(X_all_raw))
  X <- matrix(NA_integer_, nrow(X_all_raw), ncol(X_all_raw))
  for (j in seq_len(ncol(X_all_raw))) {
    alle <- strsplit(snp_alleles_vec[j], "[/|]")[[1]]
    if (length(alle) != 2) next
    a1 <- toupper(trimws(alle[1])); a2 <- toupper(trimws(alle[2]))
    colj <- toupper(X_all_raw[, j])
    colj[colj %in% c("", "N", NA)] <- NA
    xj <- rep(NA_integer_, length(colj))
    xj[colj == a1] <- 1L
    xj[colj == a2] <- -1L
    for (code in names(iupac_het)) {
      if (setequal(iupac_het[[code]], c(a1, a2))) xj[colj == code] <- 0L
    }
    X[, j] <- xj
  }
  X
}

#' Read a lower-triangular relationship matrix
#'
#' @param file_path File with the lower triangle (packed or one row per line).
#' @param ids Individual IDs used as row and column names.
#' @return Symmetric numeric matrix.
#' @export
read_lower_triangle_matrix_ids <- function(file_path, ids) {
  n <- length(ids)
  vals <- tryCatch(scan(file_path, what = numeric(), quiet = TRUE), error = function(e) numeric(0))
  mat <- matrix(0, n, n)
  if (length(vals) == n * (n + 1) / 2) {
    idx <- 1L
    for (i in seq_len(n)) {
      mat[i, 1:i] <- vals[idx:(idx + i - 1L)]
      idx <- idx + i
    }
  } else {
    raw_lines <- readLines(file_path, warn = FALSE)
    lines <- raw_lines[nzchar(trimws(raw_lines)) & !grepl("^\\s*(#|//)", raw_lines)]
    for (i in seq_len(n)) {
      nums <- scan(text = lines[i], what = numeric(), quiet = TRUE)
      if (length(nums) > i) nums <- nums[1:i]
      mat[i, seq_along(nums)] <- nums
    }
  }
  rownames(mat) <- colnames(mat) <- ids
  (mat + t(mat)) - diag(diag(mat))
}

#' Read selected SNPs from a PLINK .bed file
#'
#' A dependency-free reader for SNP-major PLINK 1 binary files.
#' @param prefix Path without extension (expects .bed, .bim and .fam).
#' @param snps Optional SNP names or column indices to read (default all).
#' @param ids Optional individual IDs (second .fam column) to keep.
#' @return List with `X` (individuals x SNPs, coded +1/0/-1/NA as in the
#'   rest of the package), `map` (from the .bim) and `fam`.
#' @export
read_plink_bed <- function(prefix, snps = NULL, ids = NULL) {
  bim <- utils::read.table(paste0(prefix, ".bim"), stringsAsFactors = FALSE,
                           col.names = c("chr", "snp", "cm", "pos", "a1", "a2"))
  fam <- utils::read.table(paste0(prefix, ".fam"), stringsAsFactors = FALSE, comment.char = "")
  n <- nrow(fam); p <- nrow(bim); bps <- ceiling(n / 4)
  cols <- if (is.null(snps)) seq_len(p) else if (is.character(snps)) match(snps, bim$snp) else snps
  if (anyNA(cols)) stop("Some requested SNPs are not in the .bim file")
  rows <- if (is.null(ids)) seq_len(n) else match(ids, fam[[2]])
  if (anyNA(rows)) stop("Some requested IDs are not in the .fam file")
  con <- file(paste0(prefix, ".bed"), "rb"); on.exit(close(con))
  if (!identical(readBin(con, "raw", 3), as.raw(c(0x6c, 0x1b, 0x01))))
    stop("Not a SNP-major PLINK .bed file")
  lut <- c(1L, NA_integer_, 0L, -1L)
  byte <- (rows - 1) %/% 4 + 1; shift <- ((rows - 1) %% 4) * 2
  X <- matrix(NA_integer_, length(rows), length(cols))
  ord <- order(cols)
  for (k in ord) {
    seek(con, 3 + (cols[k] - 1) * bps)
    b <- as.integer(readBin(con, "raw", bps))[byte]
    X[, k] <- lut[bitwAnd(bitwShiftR(b, shift), 3L) + 1L]
  }
  dimnames(X) <- list(fam[[2]][rows], bim$snp[cols])
  list(X = X, map = bim[cols, ], fam = fam[rows, ])
}

#' Clean a marker matrix for the forest
#'
#' Replaces non-finite values with 0, drops constant columns and centres the
#' remaining columns (as in the published SMRF code).
#' @param X Marker matrix.
#' @return Centred numeric matrix (constant columns removed).
#' @export
sanitize_X <- function(X) {
  X <- as.matrix(X)
  X[!is.finite(X)] <- 0
  zv <- apply(X, 2, function(v) stats::sd(v, na.rm = TRUE) == 0)
  if (any(zv)) X <- X[, !zv, drop = FALSE]
  X <- scale(X, center = TRUE, scale = FALSE)
  X[!is.finite(X)] <- 0
  X
}

#' Minor allele frequency
#'
#' @param X Matrix coded +1 (AA), 0 (AB), -1 (BB).
#' @return Numeric vector of MAFs.
#' @export
compute_maf <- function(X) {
  nAA <- colSums(X == 1L, na.rm = TRUE)
  nAB <- colSums(X == 0L, na.rm = TRUE)
  nBB <- colSums(X == -1L, na.rm = TRUE)
  n_called <- nAA + nAB + nBB
  p1 <- (2 * nAA + nAB) / (2 * pmax(n_called, 1L))
  maf <- pmin(p1, 1 - p1)
  maf[n_called == 0] <- NA_real_
  maf
}

#' VanRaden additive relationship matrix
#'
#' @param X Matrix coded +1/0/-1 (missing values are mean-imputed).
#' @return Individuals x individuals kinship matrix.
#' @export
vanraden_kinship <- function(X) {
  Z <- as.matrix(X) + 1
  pf <- colMeans(Z, na.rm = TRUE) / 2
  keep <- is.finite(pf) & pf > 0 & pf < 1
  Z <- Z[, keep, drop = FALSE]; pf <- pf[keep]
  for (j in which(colSums(is.na(Z)) > 0)) Z[is.na(Z[, j]), j] <- 2 * pf[j]
  Zc <- sweep(Z, 2, 2 * pf)
  K <- tcrossprod(Zc) / (2 * sum(pf * (1 - pf)))
  dimnames(K) <- list(rownames(X), rownames(X))
  K
}
