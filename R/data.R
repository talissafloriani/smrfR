#' Small maize (Ames panel) example
#'
#' A subset of the Ames maize diversity panel used in the SMRF manuscript,
#' small enough for pilot runs in seconds: 300 inbred lines and 2,000 SNPs.
#' The SNPs are the two QTNs of the strong-additive scenario
#' (S9_146152719 and S5_191076624), the 150 SNPs on each side of them, and
#' 1,398 common background SNPs (MAF >= 0.05) from the other chromosomes.
#'
#' @format A list with
#' \describe{
#'   \item{X}{300 x 2000 integer matrix coded +1/0/-1 (lines x SNPs).}
#'   \item{y}{Phenotype: strong-additive scenario, replicate 1 (2 QTNs with
#'     effects 0.80 and 0.64, h2 = 0.99), for the same 300 lines.}
#'   \item{K}{300 x 300 VanRaden kinship from ~20,000 genome-wide SNPs.}
#'   \item{map}{SNP map: snp, chr, pos, a1, a2, maf.}
#'   \item{qtn}{The two simulated QTNs.}
#'   \item{info}{One-line description.}
#' }
#' @source Built by `data-raw/make_maize_example.R` from `Ames_panel.bed/.bim/.fam`
#'   and `Simulated_Data_Rep1_Herit_0.99.txt` of the manuscript simulations.
"maize_example"
