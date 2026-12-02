#!/usr/bin/env Rscript
# tests/test_sv_report_snv_collapse.R
#
# Runs collapse_snv_annotations() from the setup chunk of bin/sv_report_index.qmd.
# FILTER_SNV writes one row per VEP CSQ entry and VEP --pick_allele_gene gives one
# entry per overlapping gene, so one variant can arrive as several rows (COLO829:
# TERT plus a symbol-less lncRNA, MYH11 plus NDE1). The report keeps one row per
# variant and lists the other genes in Other_genes. Run from the repository root
# in the report image:
#   docker run --rm --platform linux/amd64 -v "$PWD":/w -w /w \
#     ghcr.io/meshinchi-lab/sv_report_index:2026.11 \
#     Rscript tests/test_sv_report_snv_collapse.R

suppressPackageStartupMessages({ library(dplyr) })

qmd <- readLines("bin/sv_report_index.qmd")
fun_src <- function(name) {
  s <- grep(paste0("^", name, " <- function"), qmd)
  stopifnot(length(s) == 1)
  qmd[s:(s - 1 + which(qmd[s:length(qmd)] == "}")[1])]
}
env <- new.env(parent = globalenv())
eval(parse(text = fun_src("collapse_snv_annotations")), envir = env)

check <- function(ok, msg) {
  if (!isTRUE(ok)) stop("FAIL: ", msg, call. = FALSE)
  cat("ok -", msg, "\n")
}

row <- function(sample, chrom, pos, ref, alt, symbol, biotype, feature, csq, impact,
                tier, cand)
  tibble::tibble(SAMPLE = sample, CHROM = chrom, POS = pos, REF = ref, ALT = alt,
                 SYMBOL = symbol, BIOTYPE = biotype, Feature = feature,
                 Consequence = csq, IMPACT = impact, driver_tier = tier,
                 Candidate_genes = cand, second_hit = "")

snv <- dplyr::bind_rows(
  # TERT: symbol-less lncRNA row first (T2), the candidate TERT row second (T1)
  row("colo829", "chr5", "1295113", "G", "A", NA, "lncRNA", "ENST00000771252",
      "upstream_gene_variant", "MODIFIER", 2L, ""),
  row("colo829", "chr5", "1295113", "G", "A", "TERT", "protein_coding", "ENST00000310581",
      "upstream_gene_variant", "MODIFIER", 1L, "TERT"),
  # one row only: unchanged
  row("colo829", "chr7", "140753336", "A", "T", "BRAF", "protein_coding", "ENST00000646891",
      "missense_variant", "MODERATE", 1L, "BRAF"),
  # same tier, no candidate: the HIGH-impact gene wins over the lncRNA intron
  row("colo829", "chr2", "227289149", "G", "A", "MFF-DT", "lncRNA", "ENST00000439598",
      "intron_variant&non_coding_transcript_variant", "MODIFIER", 2L, ""),
  row("colo829", "chr2", "227289149", "G", "A", "COL4A3", "protein_coding", "ENST00000396578",
      "splice_acceptor_variant", "HIGH", 2L, ""),
  # same tier: the candidate gene wins even over a more severe non-candidate consequence
  row("colo829", "chr16", "100", "C", "T", "OTHER", "protein_coding", "ENST1",
      "stop_gained", "HIGH", 2L, ""),
  row("colo829", "chr16", "100", "C", "T", "CAND", "protein_coding", "ENST2",
      "intron_variant", "MODIFIER", 2L, "CAND"),
  # three genes, all MODIFIER protein_coding: first row kept, two listed
  row("colo829", "chr6", "31972346", "G", "A", "WHR1", "protein_coding", "ENST00000685781",
      "upstream_gene_variant", "MODIFIER", 2L, ""),
  row("colo829", "chr6", "31972346", "G", "A", "SKIC2", "protein_coding", "ENST00000375394",
      "downstream_gene_variant", "MODIFIER", 2L, ""),
  row("colo829", "chr6", "31972346", "G", "A", "DXO", "protein_coding", "ENST00000337523",
      "upstream_gene_variant", "MODIFIER", 2L, ""),
  # same site in another sample, and a different ALT in the same sample: kept apart
  row("S2", "chr5", "1295113", "G", "A", "TERT", "protein_coding", "ENST00000310581",
      "upstream_gene_variant", "MODIFIER", 1L, "TERT"),
  row("colo829", "chr5", "1295113", "G", "C", "TERT", "protein_coding", "ENST00000310581",
      "upstream_gene_variant", "MODIFIER", 1L, "TERT"),
  # intergenic: no symbol and no feature
  row("colo829", "chr21", "6116503", "C", "T", NA, NA, NA, "intergenic_variant", "MODIFIER", 3L, "")
)

out <- env$collapse_snv_annotations(snv)
pick <- function(chrom, pos, alt = NULL, sample = "colo829") {
  r <- out[out$SAMPLE == sample & out$CHROM == chrom & out$POS == pos, ]
  if (!is.null(alt)) r <- r[r$ALT == alt, ]
  r
}

check(nrow(out) == 8, "13 annotation rows collapse to 8 variants")
check(nrow(dplyr::distinct(out, SAMPLE, CHROM, POS, REF, ALT)) == nrow(out),
      "one row per SAMPLE + CHROM + POS + REF + ALT")
check(identical(names(out), c(names(snv), "Other_genes")),
      "input columns kept in order, Other_genes appended, no helper columns left")

tert <- pick("chr5", "1295113", "A")
check(nrow(tert) == 1 && tert$SYMBOL == "TERT" && tert$driver_tier == 1L &&
        tert$Candidate_genes == "TERT",
      "TERT: the T1 candidate row is kept, the symbol-less lncRNA row is dropped")
check(tert$Other_genes == "ENST00000771252:upstream_gene_variant",
      "TERT: a symbol-less entry is listed by its Feature ID")

check(pick("chr7", "140753336")$Other_genes == "", "single-row variant: Other_genes empty")

col4 <- pick("chr2", "227289149")
check(col4$SYMBOL == "COL4A3" &&
        col4$Other_genes == "MFF-DT:intron_variant&non_coding_transcript_variant",
      "same tier, no candidate: the HIGH-impact protein-coding gene is kept")

cand <- pick("chr16", "100")
check(cand$SYMBOL == "CAND" && cand$Other_genes == "OTHER:stop_gained",
      "same tier: the candidate-panel gene is kept over a more severe non-candidate one")

chr6 <- pick("chr6", "31972346")
check(chr6$SYMBOL == "WHR1" &&
        chr6$Other_genes == "SKIC2:downstream_gene_variant; DXO:upstream_gene_variant",
      "full tie: the first row is kept, the others listed in input order")

check(nrow(pick("chr5", "1295113", sample = "S2")) == 1 &&
        nrow(pick("chr5", "1295113", "C")) == 1,
      "another sample, or another ALT at the same site, stays a separate variant")

ig <- pick("chr21", "6116503")
check(nrow(ig) == 1 && is.na(ig$SYMBOL) && ig$Other_genes == "",
      "intergenic single row without symbol or feature is kept")

check(identical(paste(out$CHROM, out$POS, out$ALT, out$SAMPLE)[1:3],
                c("chr5 1295113 A colo829", "chr7 140753336 T colo829",
                  "chr2 227289149 A colo829")),
      "variants keep their first-seen input order")

empty <- env$collapse_snv_annotations(snv[0, ])
check(nrow(empty) == 0 && "Other_genes" %in% names(empty), "empty input: empty output with Other_genes")

cat("All collapse_snv_annotations checks passed\n")
