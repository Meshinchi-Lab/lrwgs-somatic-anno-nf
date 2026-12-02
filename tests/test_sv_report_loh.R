#!/usr/bin/env Rscript
# tests/test_sv_report_loh.R
#
# Runs the `loh-helpers` chunk of bin/sv_report_index.qmd (collapse_loh_cna,
# blank_unmatched_st19, second_hit_segments, second_hit_flag) with the CNA tier
# function of the setup chunk, in the order chunk cna-pass2-clean calls them, on a
# two-sample table:
#   S1 wakhan_3  GAIN chr21 2:1                                     -> one DUP row
#      wakhan_4  CNLOH chr21 2:0 as a DUP half + a DEL half (norm)  -> one LOH row
#      wakhan_7  LOSS chr10 1:0 (TCN 1)                             -> stays DEL (a loss)
#      wakhan_8  LOSS chr10 0:0 (TCN 0)                             -> stays DEL
#   S2 wakhan_4  GAIN chr21 2:1, same ID as S1's LOH                -> one DUP row
#      wakhan_9  CNLOH chr9 2:0, only the DUP half passed           -> one LOH row
# and checks that second_hit is set only for candidate-gene SNV / SV rows inside an
# LOH or loss segment of the SAME sample. Run from the repository root in the
# report image:
#   docker run --rm --platform linux/amd64 -v "$PWD":/w -w /w \
#     ghcr.io/meshinchi-lab/sv_report_index:2026.11 \
#     Rscript tests/test_sv_report_loh.R

suppressPackageStartupMessages({ library(dplyr); library(stringr) })

qmd   <- readLines("bin/sv_report_index.qmd")
start <- grep("^```\\{r loh-helpers\\}", qmd)
stopifnot(length(start) == 1)
end   <- start + which(qmd[(start + 1):length(qmd)] == "```")[1]

# Setup-chunk functions the helpers / the tier step need, from "<name> <- function"
# to the first closing brace at column 0.
fun_src <- function(name) {
  s <- grep(paste0("^", name, " <- function"), qmd)
  stopifnot(length(s) == 1)
  qmd[s:(s - 1 + which(qmd[s:length(qmd)] == "}")[1])]
}
env <- new.env(parent = globalenv())
for (f in c("normalize_chrom", "parse_st17_max_score", "assign_driver_tier_cna"))
  eval(parse(text = fun_src(f)), envir = env)
eval(parse(text = qmd[(start + 1):(end - 1)]), envir = env)

check <- function(ok, msg) {
  if (!isTRUE(ok)) stop("FAIL: ", msg, call. = FALSE)
  cat("ok -", msg, "\n")
}

# ── cna_is_loh ───────────────────────────────────────────────────────────────
check(identical(env$cna_is_loh(
        tcn = c("2.0", "2", "3", "1", "2", "0", "3", "2", NA),
        cn1 = c("2.0", "0", "3", "1", "1", "0", "2", NA,  NA),
        cn2 = c("0.0", "2", "0", "0", "1", "0", "1", "0", NA),
        wakhan_type = c("CNLOH", "", "CNLOH", "LOSS", "GAIN", "LOSS", "GAIN", "", "CNLOH")),
      c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE)),
      "cna_is_loh: 2:0, 0:2, 3:0 and a CNLOH label are LOH; 1:0 (TCN 1), 1:1, 0:0, 2:1, missing CN are not")

# ── CNA table: collapse, ST19 matching, tier ─────────────────────────────────
st19 <- function(amp, del, gain, loss, s_amp, s_del, s_gain, s_loss)
  tibble::tibble(`name_ST19_Alterations.CNV.Recurrent_AMP`   = amp,
                 `name_ST19_Alterations.CNV.Recurrent_DEL`   = del,
                 `name_ST19_Alterations.CNV.Recurrent_GAIN`  = gain,
                 `name_ST19_Alterations.CNV.Recurrent_LOSS`  = loss,
                 `score_ST19_Alterations.CNV.Recurrent_AMP`  = s_amp,
                 `score_ST19_Alterations.CNV.Recurrent_DEL`  = s_del,
                 `score_ST19_Alterations.CNV.Recurrent_GAIN` = s_gain,
                 `score_ST19_Alterations.CNV.Recurrent_LOSS` = s_loss)
cna <- dplyr::bind_cols(
  tibble::tibble(
    SAMPLE      = c("S1", "S1", "S1", "S1", "S1", "S2", "S2"),
    CHROM       = c("chr21", "chr21", "chr21", "chr10", "chr10", "chr21", "chr9"),
    POS         = c("31881348", "34700001", "34700001", "1000", "5001", "34700001", "0"),
    END         = c("34700000", "35100000", "35100000", "5000", "9000", "35100000", "22504484"),
    ID          = c("wakhan_3", "wakhan_4", "wakhan_4", "wakhan_7", "wakhan_8", "wakhan_4", "wakhan_9"),
    ALT         = c("<DUP>", "<DUP>", "<DEL>", "<DEL>", "<DEL>", "<DUP>", "<DUP>"),
    TCN         = c("3.0", "2.0", "2.0", "1.0", "0.0", "3.0", "2.0"),
    CN1         = c("2.0", "2.0", "2.0", "1.0", "0.0", "2.0", "2.0"),
    CN2         = c("1.0", "0.0", "0.0", "0.0", "0.0", "1.0", "0.0"),
    CNA_TYPE    = c("DUP", "DUP", "DEL", "DEL", "DEL", "DUP", "DUP"),
    WAKHAN_TYPE = c("GAIN", "CNLOH", "CNLOH", "LOSS", "LOSS", "GAIN", "CNLOH"),
    Candidate_genes = c("OLIG2", "RUNX1", "RUNX1", "PTEN", "", "RUNX1", "CDKN2A"),
    AnnotSV_ranking_score = c("0.9", "0.5", "0.99", "0.9", "0.9", "0.9", "0.9")),
  st19(amp  = c("ampG",  "ampL",  "ampL",  "", "", "ampG2", "ampC"),
       del  = c("delG",  "delL",  "delL",  "", "", "",      "delC"),
       gain = c("",      "",      "",      "", "", "",      ""),
       loss = c("",      "lossL", "lossL", "", "", "",      ""),
       s_amp  = c("5", "9", "9", "", "", "6", "7"),
       s_del  = c("3", "4", "4", "", "", "",  "2"),
       s_gain = c("",  "",  "",  "", "", "",  ""),
       s_loss = c("",  "2", "2", "", "", "",  "")))

out <- env$collapse_loh_cna(cna)
out <- env$blank_unmatched_st19(out)
out <- dplyr::bind_cols(out, env$assign_driver_tier_cna(
  out[["name_ST19_Alterations.CNV.Recurrent_AMP"]],  out[["name_ST19_Alterations.CNV.Recurrent_DEL"]],
  out[["name_ST19_Alterations.CNV.Recurrent_GAIN"]], out[["name_ST19_Alterations.CNV.Recurrent_LOSS"]],
  out[["score_ST19_Alterations.CNV.Recurrent_AMP"]], out[["score_ST19_Alterations.CNV.Recurrent_DEL"]],
  out[["score_ST19_Alterations.CNV.Recurrent_GAIN"]], out[["score_ST19_Alterations.CNV.Recurrent_LOSS"]],
  out$Candidate_genes, out$AnnotSV_ranking_score))
row <- function(s, id) out[out$SAMPLE == s & out$ID == id, ]

check(nrow(out) == 6, "7 CNA rows -> 6: the two halves of S1 wakhan_4 collapse to one")
r <- row("S1", "wakhan_4")
check(nrow(r) == 1 && r$CNA_TYPE == "LOH" && r$ALT == "<DUP>,<DEL>" && r$AnnotSV_ranking_score == "0.99",
      "S1 LOH: one row, CNA_TYPE LOH, ALT <DUP>,<DEL>, the DEL half's annotations kept")
check(r[["name_ST19_Alterations.CNV.Recurrent_AMP"]] == "" &&
      r[["name_ST19_Alterations.CNV.Recurrent_DEL"]] == "delL" &&
      r[["name_ST19_Alterations.CNV.Recurrent_LOSS"]] == "lossL" &&
      r[["score_ST19_Alterations.CNV.Recurrent_AMP"]] == "",
      "S1 LOH: loss-like ST19 matching (DEL/LOSS kept, AMP blanked)")
check(r$driver_tier == 1L && r$tier_score == 4,
      sprintf("S1 LOH: tiered on the collapsed row's DEL/LOSS entries (T%d, score %s; AMP 9 not used)",
              r$driver_tier, r$tier_score))
r <- row("S2", "wakhan_9")
check(nrow(r) == 1 && r$CNA_TYPE == "LOH" && r$ALT == "<DUP>" &&
      r[["name_ST19_Alterations.CNV.Recurrent_AMP"]] == "" &&
      r[["name_ST19_Alterations.CNV.Recurrent_DEL"]] == "delC",
      "S2 LOH with only the DUP half: one LOH row, loss-like ST19 matching")
r <- row("S1", "wakhan_3")
check(nrow(r) == 1 && r$CNA_TYPE == "DUP" && r$ALT == "<DUP>" &&
      r[["name_ST19_Alterations.CNV.Recurrent_AMP"]] == "ampG" &&
      r[["name_ST19_Alterations.CNV.Recurrent_DEL"]] == "" && r$tier_score == 5,
      "S1 gain: unchanged (DUP, gain-like ST19 matching)")
r <- row("S2", "wakhan_4")
check(nrow(r) == 1 && r$CNA_TYPE == "DUP" && r[["name_ST19_Alterations.CNV.Recurrent_AMP"]] == "ampG2",
      "S2 gain with the same ID as S1's LOH: unchanged")
check(all(out$CNA_TYPE[out$ID %in% c("wakhan_7", "wakhan_8")] == "DEL"),
      "1:0 at TCN 1 and 0:0 at TCN 0 stay DEL (losses, not LOH)")

# ── second_hit ───────────────────────────────────────────────────────────────
segs <- env$second_hit_segments(out)
loh1  <- "LOH chr21:34700001-35100000 (TCN 2, 2:0)"
loh2  <- "LOH chr9:0-22504484 (TCN 2, 2:0)"
loss1 <- "LOSS chr10:1000-5000 (TCN 1, 1:0)"
loss0 <- "LOSS chr10:5001-9000 (TCN 0, 0:0)"
check(setequal(segs$label, c(loh1, loh2, loss1, loss0)),
      "segments: the two LOH rows and the two TCN <= 1 rows; gains are not segments")

snv <- tibble::tibble(
  SAMPLE = c("S1", "S1", "S1", "S1", "S1", "S2", "S2"),
  CHROM  = c("chr21", "chr21", "chr21", "chr21", "chr10", "chr21", "chr9"),
  POS    = c("34859477", "34800000", "43104346", "33000000", "3000", "34859477", "21970000"),
  Candidate_genes = c("RUNX1", "", "U2AF1", "OLIG2", "PTEN", "RUNX1", "CDKN2A"))
want_snv <- c(loh1, "", "", "", loss1, "", loh2)
got <- env$second_hit_flag(snv, segs)
check(identical(got, want_snv),
      paste0("SNV second_hit: candidate rows inside LOH / loss of the same sample only (got: ",
             paste(sprintf("'%s'", got), collapse = ", "), ")"))

sv <- tibble::tibble(
  SAMPLE = c("S1", "S1", "S1", "S1", "S1", "S1", "S1", "S2"),
  CHROM  = c("chr21", "chr5", "chr21", "chr21", "chr21", "chr10", "chr10", "chr21"),
  POS    = c("34797509", "171274715", "34600000", "34600000", "33932155", "2000", "4500", "34797509"),
  END    = c("34797509", "171274715", "34750000", "34750000", "33947957", "2500", "8000", "34797509"),
  SVTYPE = c("BND", "BND", "DEL", "BND", "DEL", "DEL", "DEL", "BND"),
  Candidate_genes = c("RUNX1", "TLX3", "RUNX1", "RUNX1", "LINC00649", "", "PTEN", "RUNX1"))
want_sv <- c(loh1,              # BND breakend inside the LOH
             "",                # its mate on chr5
             loh1,              # DEL with only END inside the LOH
             "",                # BND with END inside but POS outside: POS only
             "",                # candidate DEL inside the gain
             "",                # non-candidate DEL inside the loss
             paste(loss1, loss0, sep = "; "),  # POS in one loss, END in the next
             "")                # same breakend in S2, where the segment is a gain
got <- env$second_hit_flag(sv, segs, use_end = TRUE)
check(identical(got, want_sv),
      paste0("SV second_hit: POS, or a non-BND END, inside LOH / loss of the same sample (got: ",
             paste(sprintf("'%s'", got), collapse = ", "), ")"))

check(identical(env$second_hit_flag(snv, env$second_hit_segments(NULL)), rep("", nrow(snv))) &&
      identical(env$second_hit_flag(sv, env$second_hit_segments(cna[0, ]), use_end = TRUE), rep("", nrow(sv))),
      "no CNA table (absent or empty): second_hit all empty")

# A copy-gained LOH (4:0) is a gain as well: it keeps AMP/GAIN matches next to DEL/LOSS.
st19 <- function(x) setNames(as.list(x), paste0("name_ST19_Alterations.CNV.Recurrent_", c("AMP", "DEL", "GAIN", "LOSS")))
gl <- env$blank_unmatched_st19(tibble::as_tibble(c(list(CNA_TYPE = c("LOH", "LOH"), WAKHAN_TYPE = "CNLOH", TCN = c("4.0", "2.0")),
                                                   st19(c("amp", "del", "gain", "loss")))))
check(identical(unname(unlist(gl[1, -(1:3)])), c("amp", "del", "gain", "loss")) &&
      identical(unname(unlist(gl[2, -(1:3)])), c("", "del", "", "loss")),
      "LOH 4:0 keeps AMP/GAIN and DEL/LOSS; LOH 2:0 keeps DEL/LOSS only")
cat("all checks passed\n")
