#!/usr/bin/env Rscript
# tests/test_sv_report_snv_tier.R
#
# Runs clnsig_is_plp() and assign_driver_tier_snv() from the setup chunk of
# bin/sv_report_index.qmd. ClinVar evidence for SNV Tier 2 is Pathogenic / Likely
# pathogenic (incl. the low-penetrance classes) only: a "pathogenic" substring
# match also took "Conflicting_classifications_of_pathogenicity" (COLO829 TERT
# promoter, a symbol-less lncRNA row tiered T2). Run from the repository root in
# the report image:
#   docker run --rm --platform linux/amd64 -v "$PWD":/w -w /w \
#     ghcr.io/meshinchi-lab/sv_report_index:2026.11 \
#     Rscript tests/test_sv_report_snv_tier.R

qmd <- readLines("bin/sv_report_index.qmd")
fun_src <- function(name) {
  s <- grep(paste0("^", name, " <- function"), qmd)
  stopifnot(length(s) == 1)
  qmd[s:(s - 1 + which(qmd[s:length(qmd)] == "}")[1])]
}
env <- new.env(parent = globalenv())
for (f in c("clnsig_is_plp", "assign_driver_tier_snv", "hgvs_short"))
  eval(parse(text = fun_src(f)), envir = env)
# hgvs_short needs the aa3_to_1 lookup: "aa3_to_1 <- c(" to its closing ")".
a <- grep("^aa3_to_1 <- c\\(", qmd); stopifnot(length(a) == 1)
eval(parse(text = qmd[a:(a - 1 + grep("\\)$", qmd[a:length(qmd)])[1])]), envir = env)

check <- function(ok, msg) {
  if (!isTRUE(ok)) stop("FAIL: ", msg, call. = FALSE)
  cat("ok -", msg, "\n")
}

# CLNSIG as FILTER_SNV's table writes it (a Python tuple string) and as raw INFO
clnsig <- c(
  "('Pathogenic',)",
  "('Likely_pathogenic',)",
  "('Pathogenic/Likely_pathogenic',)",
  "Pathogenic_low_penetrance",
  "Likely_pathogenic_low_penetrance",
  "('Pathogenic', 'risk_factor')",
  "Pathogenic|drug_response",
  "('Conflicting_classifications_of_pathogenicity',)",
  "Conflicting_interpretations_of_pathogenicity",
  "('Uncertain_significance',)",
  "('Benign/Likely_benign',)",
  "('Drug_response',)",
  "",
  NA
)
expected <- c(rep(TRUE, 7), rep(FALSE, 7))

check(identical(env$clnsig_is_plp(clnsig), expected),
      "clnsig_is_plp: P, LP, P/LP, low penetrance and P with a second label; not Conflicting, VUS, benign, drug response, empty, NA")

n <- length(clnsig)
tier <- env$assign_driver_tier_snv(
  onc = rep(NA_character_, n), clnsig = clnsig,
  candidate_genes = rep("", n),
  clairsto_vaf = rep(NA_character_, n), deepsomatic_vaf = rep("0.5", n))
check(identical(tier$driver_tier, ifelse(expected, 2L, 3L)),
      "non-candidate SNV: T2 for Pathogenic / Likely pathogenic, T3 for Conflicting and the rest")

cand <- env$assign_driver_tier_snv(
  onc = c("('Oncogenic',)", NA), clnsig = rep("('Conflicting_classifications_of_pathogenicity',)", 2),
  candidate_genes = c("TERT", "TERT"),
  clairsto_vaf = c(NA, NA), deepsomatic_vaf = c("0.97", "0.97"))
check(identical(cand$driver_tier, c(1L, 2L)),
      "candidate gene: T1 with ONC oncogenic, else T2 from the candidate panel, whatever CLNSIG says")

# hgvs_short: short protein change, else the cDNA change; zero rows must work (a cohort
# with no Tier 1 SNV builds its DISCO and lollipop tables from zero rows).
check(identical(env$hgvs_short(c("ENSP1.1:p.Val600Glu", NA, "NA"), c("ENST1:c.1799T>A", "ENST2:c.58+1G>C", NA)),
                c("V600E", "c.58+1G>C", NA)),
      "hgvs_short: protein change, else cDNA change, else NA")
check(identical(dplyr::coalesce(env$hgvs_short(character(0), character(0)), ""), character(0)),
      "hgvs_short: zero rows give character(0), which coalesce() accepts")

cat("All SNV tier checks passed\n")
