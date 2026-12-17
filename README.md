# WGS Nanopore Annotation

A Nextflow DSL2 pipeline for merging, annotating, filtering, and prioritizing **structural variants (SVs)**, **copy number alterations (CNAs)**, and **somatic single-nucleotide variants (SNVs)** from long-read Nanopore whole-genome sequencing (lrWGS). Developed for T-ALL cancer genomics at the Quintarelli and Locatelli laboratories at Ospedale Bambino Gesu.

## Overview

Input VCFs are produced upstream by two nf-core-style pipelines that this workflow consumes:

- **[KolmogorovLab/Lumos](https://github.com/KolmogorovLab/Lumos)** (run from the [Meshinchi-Lab/Lumos](https://github.com/Meshinchi-Lab/Lumos) fork) — long-read WGS SV calling (Severus), allele-specific copy number calling (Wakhan), and somatic SNV calling (DeepSomatic) from Nanopore BAMs. This cohort is **tumor-only** (no matched normal), and default parameters are based on this assumption. 
- **[epi2me-labs/wf-somatic-variation](https://github.com/epi2me-labs/wf-somatic-variation)** — Oxford Nanopore's somatic workflow, providing ClairS-TO SNV calls.

SAVANA structural variants are called within this pipeline, unless precomputed SAVANA VCFs are supplied in the samplesheet `savana_sv` column.


![](assets/pipeline_graphic.png)

---

## Subworkflows

A parallel flow is used for all three variant types (SV, CNA, SNV): (i) merge / consensus across per-caller VCFs, (ii) annotate with knowledge bases + prediction tools, (iii) vembrane filtering with driver tier prioritization, (iv) render into the cohort dashboard.

| Variant type | Merge / consensus | Annotate | Filter | Report |
|---|---|---|---|---|
| SV  | MERGE_SV + MINDA_ANNOTATIONS | ANNOTATIONS_SV  | FILTER_SV  | SV_REPORT_INDEX |
| CNA | Wakhan Only    | ANNOTATIONS_CNA | FILTER_CNA | SV_REPORT_INDEX |
| SNV | MERGE_SNV                    | ANNOTATIONS_SNV | FILTER_SNV | SV_REPORT_INDEX |

### MERGE_SV

Prepares and merges the per caller VCFs:

1. `BCFTOOLS_REHEADER` — standardize sample headers
2. `BCFTOOLS_VIEW` / `BCFTOOLS_SORT` / `BCFTOOLS_INDEX` — filter, sort, and index each caller VCF
3. Merge with **MINDA** — ensemble merging with CALLER-aware consensus


### MINDA_ANNOTATIONS

Cross-references the MINDA ensemble VCF with the original per-caller VCFs to produce two outputs used downstream:

- **Annotated Severus VCF** — carries `CALLER`, `SAVANA_ID`, `SAVANA_SVTYPE`, `SAVANA_POS`, `SAVANA_END`, `SAVANA_CHR2`, `SAVANA_POS2`, `SAVANA_MATEID` INFO fields annotated from the MINDA overlap, plus SAVANA's own `TUMOUR_READ_SUPPORT`, `TUMOUR_AF` and `CLASS` for consensus record so the SV tables and report show SAVANA's somatic quality metrics

- **SAVANA-only VCF** — calls present in SAVANA but absent from the MINDA ensemble (sorted and indexed)

The `CALLER` field values are:
| Value | Meaning |
|-------|---------|
| `MINDA` | Call supported by both Severus and SAVANA |
| `SEVERUS` | Severus only call |
| `SAVANA` | SAVANA only call (in the SAVANA-only VCF) |

### ANNOTATIONS_SV

1. **Concatenate** annotated Severus VCF + SAVANA only VCF (`BCFTOOLS_CONCAT`), only when `--add_savana_sv true`. With the default (`false`) only the annotated Severus VCF, tagged `MINDA` or `SEVERUS`, is carried forward, so SAVANA-only calls are not annotated, filtered or tiered (this keeps the KnotAnnotSV HTML small enough to open)
2. **Sort + index** the merged VCF
3. **AnnotSV** annotation — structural variant annotation with optional user-supplied BED files (FtIncludedInSV / SVincludedInFt / AnyOverlap overlap categories); see [User BED annotations](#user-bed-annotations) below. 
4. **BCFTOOLS_REHEADER_SAVANA_FMT** — restore the Severus/SAVANA FORMAT definitions AnnotSV drops, and put contig names back on the reference FASTA's, read from its `.fai` (`bcftools annotate --rename-chrs` + `bcftools reheader --fai`). 
5. **KnotAnnotSV** — interactive HTML (or `.xlsm`) report from the AnnotSV TSV output
6. **ENSEMBLVEP_VEP** (optional) — VEP annotation of the AnnotSV VCF with `--custom` gnomAD SV and ClinVar SV overlaps; requires either a local cache path (`--vep_cache`) or `include_cache = true` to auto-download.
  - reference VCFs pass through **SV_REFERENCE_FILTER_CHECK**:  VEP annotates against the PASS  subset

### FILTER_SV

Applies a clinical relevance filter to the annotated VCF using [vembrane](https://github.com/vembrane/vembrane), in two sequential passes (`subworkflows/local/filter_sv/main.nf`, `pass1_expr` and `pass2_clauses`). When VEP is not configured the gnomAD and ClinVar checks are omitted and vembrane filters on AnnotSV INFO fields only. "ST17 hit" below means a non-empty `name_ST17_*` field (user BED annotations).

**Pass 1**:

| Clause | Field | Criterion |
|--------|-------|-----------|
| Precision or support | `PRECISE`, `CALLER`, `name_ST17_*`, `ACMG_class` | `PRECISE` set, OR `CALLER` is `MINDA`/`SAVANA`, OR ST17 hit, OR ACMG class 3–5 |
| Not benign | `ACMG_class` | Not class 1 (benign) or 2 (likely benign); NA retained; waived for candidate-panel genes |
| gnomAD population frequency | `ANN["gnomAD_SV_AF"]` (VEP CSQ) | max overlapping AF < 10%; bypassed for interchromosomal BNDs and ST17 hits |

**Pass 2**:

| Clause | Field | Criterion |
|--------|-------|-----------|
| A. Consensus / uncertain ACMG | `CALLER`, `ACMG_class` | `CALLER == "MINDA"`, OR ACMG class 3, 4, 5 or NA/empty, OR candidate-panel gene |
| B. Clinical relevance | `name_ST17_*`, `P_gain_source`, `RE_gene`, `ClinVar_SV_CLNSIG` | ST17 hit, OR `P_gain_source` non-empty, OR `RE_gene` non-empty, OR ClinVar SV pathogenic |
| C. Rare in gnomAD | `ANN["gnomAD_SV_AF"]` | max overlapping AF < 1%; bypassed for interchromosomal BNDs and ST17 hits |
| D. Not in a VNTR | `INSIDE_VNTR` | not `TRUE` |
| E. Not in the ENCODE blacklist | `ENCODE_blacklist_left`, `ENCODE_blacklist_right` | both empty |
| F. Haplotype support | `FORMAT/hVAF` | hVAF of haplotype 1 or 2 > 0, OR ST17 hit |
| G. Read support | `INFO/MAPQ`, `FORMAT/DV` | MAPQ ≥ 20 AND DV ≥ 5, OR ST17 hit |


Additional per record refinements: 
 * Candidate-panel exemption: an SV whose `Gene_name` contains a gene of `--candidateGenesFile` is kept whatever its ACMG class (both passes). ACMG class 1–2 reflects germline population losses and gains, so it also removed somatic deletions occasionally. All other filters still apply.
 * hVAF haplotype imbalance filter
 * Tier-3 MINDA-only rescue (T3 records must have consensus support unless they overlap an custom user BED region). 
 * BND mate rescue: after each pass, `BCFTOOLS_RESCUE_BND` adds back a breakend that failed while its mate (`INFO/MATE_ID`) passed, so a translocation keeps both records

Output: bgzipped, tabix-indexed filtered VCF (`*.merged.annotated.filtered.pass2.vcf.gz`) plus a vembrane-derived TSV table.

### ANNOTATIONS_CNA

Similar workflow as ANNOTATIONS_SV for the Wakhan CNV VCF:

1. `BCFTOOLS_REHEADER` — standardize sample header 
2. `BCFTOOLS_RENAME_IDS` — standardize alteration CNA IDs to be compatible with AnnotSV 
3. `BCFTOOLS_ADD_CALLER_TAG` — tag every record with `INFO/CALLER=WAKHAN` 
4. `BCFTOOLS_SORT` + `BCFTOOLS_INDEX`
5. `ANNOTSV_ANNOTSV` — CNV annotation with the CNA user BED overlap
6. `BCFTOOLS_REHEADER_WAKHAN_FMT` — Fix header and dropped values from AnnotSV via `bcftools query` + `bcftools annotate` with an auditable TSV output, and put contig names back on the reference FASTA's as in ANNOTATIONS_SV. See module header for the full traceable / auditable fix.
7. `BCFTOOLS_CLEAN_ANNOTSV` — normalize `ACMG_class` and `AnnotSV_ranking_score` 
8. `KNOTANNOTSV` — interactive HTML + Excel reports, includes all reported variants

### FILTER_CNA

Two-pass vembrane filter on the AnnotSV annotated Wakhan VCF.

**Pass 1** — drop ACMG benign:
- Records with `ACMG_class in {1, 2}` removed; NA / absent ACMG retained 

**Pass 2** — prioritize: `(ACMG uncertain/pathogenic) AND (ST19 hit OR knotAnnotSV pathogenic evidence OR RE_gene) AND (TCN magnitude + CNQ confidence) AND (haplotype imbalance OR ST19 rescue)`:

| Clause | Field | Criterion |
|--------|-------|-----------|
| A. ACMG annotation | `ACMG_class` | ∈ {3, 4, 5, NA} — includes uncertain |
| B. Evidence in CNA or SV databases | ST19 BED, `P_gain_source`, `P_loss_source`, `RE_gene` | at least one non-empty |
| C. TCN + confidence | `FORMAT/TCN`, `FORMAT/CN1`, `FORMAT/CN2`, `FORMAT/CNQ1`, `FORMAT/CNQ2` | TCN ≤ 1 (loss), TCN ≥ 3 (gain), or LOH at any TCN (one haplotype CN 0, the other ≥ 1, e.g. copy-neutral 2:0); max(CNQ1, CNQ2) ≥ 0.7 |
| D. Haplotype imbalance | `FORMAT/CN1`, `FORMAT/CN2` | CN1 ≠ CN2 OR (CN1 == 0 AND CN2 == 0) — rescues unhaplotypable regions. ST19 hit bypasses the imbalance requirement |

Output: bgzipped, tabix-indexed filtered VCF (`*.cna.filtered.pass2.vcf.gz`) plus a vembrane-derived TSV table including the BPS (severus IDs) column for SV↔CNA cross-reference.


### MERGE_SNV

Ensemble of two long read somatic SNV / INDEL callers:

1. `BCFTOOLS_NORM` — per caller multi-allelic split + left-alignment + trim (ClairS-TO, DeepSomatic)
2. `BCFTOOLS_VIEW -f PASS` — PASS filter each caller
3. `BCFTOOLS_ISEC -n+2 -c none` — strict 2-of-2 intersection between ClairS-TO and DeepSomatic 
4. `RENAME_CALLER_FIELDS` — rename `FORMAT/AF` (ClairS-TO) and `FORMAT/VAF` (DeepSomatic) to distinguish per caller values
5. `VIEW_TO_INFO` — retain both callers' VAF/DP in the INFO tags
6. `BCFTOOLS_ANNOTATE_CROSS_CALLER` — Includes both callers' read support evidence
7. `BCFTOOLS_ADD_CALLER_TAG` — set `INFO/CALLER=CLAIRSTO,DEEPSOMATIC` to track which tool detected the SNV
8. `BCFTOOLS_SORT` + `BCFTOOLS_REHEADER` — sample column renamed to `meta.id` so cohort-level joins group by sample correctly
9. `QC_MERGE_SNV` — warning-only data quality check comparing the final consensus VCF against the bcftools isec

Rescues (`--rescue_snv`, default true): a single-caller PASS inside a candidate gene region is added (`INFO/RESCUED`). With `--snv_germline_rescue` (default true), DeepSomatic `GERMLINE` and ClairS-TO `NonSomatic` calls in candidate-gene coding exons (±2 bp) are included, FILTER set to PASS and the caller's label kept in `INFO/GERMLINE_RESCUE`.

Output: `*.consensus.snv.vcf.gz` + tabix — the input to ANNOTATIONS_SNV.

### ANNOTATIONS_SNV

Layered annotation of the consensus SNV VCF:

1. `BCFTOOLS_ANNOTATE_CLINVAR_SNV` —  ClinVar INFO fields (`CLNSIG`, `CLNDN`, `CLNREVSTAT`, `SCI`, `ONC`, etc.) from the normalized ClinVar VCF via `bcftools annotate -c INFO/...`. Uses `SETUPCLINVAR` output.
2. `BCFTOOLS_ANNOTATE_CIVIC_SNV` —  `INFO/VT` (CIViC Variant Name) and `INFO/CIVIC` from `SETUPCIVIC` output. 
3. `ENSEMBLVEP_VEP_SNV` — VEP consequence + IMPACT + gnomAD frequency (`--af_gnomade --af_gnomadg`) in `INFO/CSQ` field. Runs offline with `--pick_allele_gene`, `--hgvs` (HGVSc / HGVSp, using the reference FASTA) and `--sift b --polyphen b`, and COSMIC ID (ALT allele unreported) and dbSNP identifier. 
4. `BCFTOOLS_SORT_ANNOTATIONS_SNV` — sort + tabix index.

Output: fully annotated SNV VCF with ClinVar + CIViC + VEP annotations, feeds FILTER_SNV.

### FILTER_SNV

Vembrane filter over the fully annotated SNV VCF.


| Clause | Criterion |
|--------|-----------|
| A. ClinVar pathogenic | `CLNSIG` contains the label Pathogenic or Likely_pathogenic, also in combined values ("Pathogenic/Likely_pathogenic", "Pathogenic\|risk_factor"); "Conflicting…" does not count |
| B. SCI Tier I / II somatic clinical impact | 2024 ClinVar `SCI` is `Tier_I_-_Strong` or `Tier_II_-_Potential` (Tier III / IV excluded) |
| C. ClinVar oncogenic | `ONC` contains "Oncogenic" or "Likely_oncogenic" |
| D. Novel-variant path | HIGH/MODERATE IMPACT + `CLAIRSTO_VAF` or `DEEPSOMATIC_VAF` ≥ `params.snv_min_vaf` (default 0.05) + SIFT `deleterious` + PolyPhen `damaging` + `--candidateGenesFile` hit + exclude Benign / Likely_benign label in `CLNSIG` |

`ANN.gnomADg_AF < params.snv_gnomad_af_max` (default 0.001) applied, so a common ClinVar Pathogenic variant that is frequent in gnomAD is dropped as a soft PoN. The AIEOP-BFM T-ALL cohort runs (`pipeline_info/params_2026-12-*.json`) set `--snv_gnomad_af_max 0.01`; use that value to reproduce them.

Germline-labeled rescues (`INFO/GERMLINE_RESCUE`, from MERGE_SNV) pass only on B, C, or a loss-of-function consequence (frameshift, stop gained, splice acceptor/donor, start lost) with gnomAD exome and genome AF < `params.snv_germline_rescue_max_af` (default 0.0001) and ClinVar not benign; the report shows the caller's label in the `GERMLINE_RESCUE` column.

Output: bgzipped, tabix-indexed filtered VCF (`*.snv.filtered.vcf.gz`) plus a vembrane-derived TSV table with per-caller VAFs, ClinVar / CIViC fields, and VEP consequence + IMPACT + gnomAD AF.

### IGV_REPORTS

`IGV_REPORTS_SV` writes self-contained [igv-reports](https://github.com/igvteam/igv-reports) HTML pages for each sample's pass-2 SVs and SNVs. 

Split into small, medium and large SVs, with the sample's reads, the user BEDs and the gnomAD SV track embedded. By default the pages use igv-reports' hosted hg38 genome, which downloads the genome sequence and the RefSeq gene track from UCSC and IGV servers at run time; behind a proxy that intercepts TLS these downloads fail with `CERTIFICATE_VERIFY_FAILED`. With `--igv_offline true` the pages are built from `--fasta`, `--cytoband_ideo` and a local RefSeq table (`--igv_gene_track`, see [Additional public downloads](#additional-public-downloads)).

## SV_REPORT_INDEX (cohort-level)

Collects per-sample outputs across the cohort from  `FILTER_SV`, `FILTER_CNA`, and `FILTER_SNV` modules and renders a single `index.html` interactive dashboard cohort report using [Quarto](https://quarto.org) (R/`rocker:verse` container).

Inputs gathered across all samples:
- Optional sample metadata CSV (`--sample_metadata`)
- AnnotSV annotation TSVs
- KnotAnnotSV interactive HTML reports
- VEP summary HTML reports (when VEP is configured)
- IGV reports HTML outputs
- CNA LOH regions that overlap SVs and SNVs
- Jasmine SV cohort recurrence 

The rendered `index.html` provides a cohort-level view of all per-sample IGV, KnotAnnotSV, VEP, and IGV reports in one place, suitable for cohort-level genomic alteration (SV, CNA, SNV) review and filtering.

If `run_cohort_merge_sv` the same report, the SV page gains a **Cohort recurrent SVs (Jasmine merge)** card and the tiered SV table (and the published `cohort_sv_pass2.tsv`) record five recurrence columns joined by sample and record ID: `cohort_recurrent`, `n_any`, `n_tiered`, `cluster_span`, `cluster_id`.

The current SV report is developed for T-ALL and assumes `SVinFt_DEL` and `SVinFt_DUP` are generated from BEDs are the ST17 DEL/DUP references. SV_REPORT_INDEX merges the two columns into `name_ST17_DEL`/`name_ST17_DUP` and their scores before its ST17 cleaning step, so the type matching, the BND partner check, `ST17_hit` and the driver tier all see one set of matches.

Output: `results/sv_report/index.html`

### GENOMIC_VIZ — cohort circos and oncoprint

Runs when `run_genomic_viz` is set (default true). A `CIRCOS` process renders PNG + SVG for the cohort and per sample with [Circos](https://circos.ca) v0.69.9 (`biocontainers/circos:0.69.9`). Next, filtered TSV are converted into a **MAF** + copy-number table + gene list for **maftools**, and an oncoprint is generated with  `MAFTOOLS_ONCOPLOT` (Bioconductor 2.26.0) to create a gene × sample oncoprint with SNV classes from VEP consequence. 

`SV_*` classes and Amp/Del. Encodings: link color = `driver_tier`, thickness = cohort `n_any`, Tier-1 gene labels (SV breakpoint genes, copy-number candidate genes, SNV genes); oncoprint rows = candidate panel genes with a non-synonymous SNV, SV or copy-number alteration plus genes with such an alteration in ≥ 2 samples, limited by `oncoprint_top_genes` (default 40). 

Figures are included in the **Cohort figures** page: the cohort circos and oncoprint embedded with captions that state the encodings and counts, a thumbnail gallery of the per-sample circos, and every intermediate downloadable. The same files are also published under `genomic_viz/`. 

---

## Information

**Filtering strategy and driver tier scoring**

Every variant type (SV, CNA, SNV): (1) a PASS filter at the caller / vembrane step, (2) an evidence tier assignment based on empirical T-ALL recurrence + candidate-gene panel membership + curated pathogenicity, and (3) a per-tier tie-breaker `tier_score` used to rank rows inside each tier. 

Tier 1 variants are included in the interactive DISCO plot and lollipop plots. 

The `ACMG_class` used by the SV and CNA filters and tiers comes from AnnotSV, which applies the germline copy-number framework (Riggs et al. 2020). For how that relates to the somatic standard for these tumor-only calls (Mikhail et al. 2019), see [Guidelines for structural and copy-number variants](docs/acmg_sv_cnv_guidelines.md).

### Structural variants (SV) 

| Tier | Criterion | `tier_score` tie breaker |
|---|---|---|
| **T1** | Any SVTYPE matched `name_ST17_*` hit (empirical T-ALL SV recurrence BED). For DEL and DUP records these include the `SVINFT_ANNOTATE` matches. Partner chromosome is cross-validated against the ALT bracket notation within a 10 kb tolerance for interchromosomal BND types. | max integer score across the SVTYPE-matched `score_ST17_*` is an estimate for the number many T-ALL samples in the reference with this event. |
| **T2** | No T-ALL reference hit, but ≥ 1 gene from `Gene_name` / `Closest_left` / `Closest_right` overlaps the `--candidateGenesFile` panel. | count of overlapping candidate genes. |
| **T3** | Neither an T-ALL reference hit nor a candidate-gene overlap, but the record has pathogenic evidence (P_gain/P_loss/P_ins source, RE_gene, ACMG 3–5, ClinVar pathogenic). | `AnnotSV_ranking_score`. |

### Copy-number alterations (CNA)

| Tier | Criterion | `tier_score` tie breaker |
|---|---|---|
| **T1** | Any of the four SVTYPE matched `name_ST19_*` (empirical T-ALL CNA recurrence BED) hits. GAIN records match AMP + GAIN columns; LOSS records match DEL + LOSS columns. | max integer score across the four SVTYPE-matched `score_ST19_*` |
| **T2** | No T-ALL reference hit, but ≥ 1 gene from `Gene_name` / `Closest_left` / `Closest_right` overlaps the `--candidateGenesFile` panel.  | count of overlapping candidate genes. |
| **T3** | Passed the FILTER_CNA on other evidence (P_gain_source, ACMG 3–5, etc.). | `AnnotSV_ranking_score`. |

### Single-nucleotide variants (SNV)

| Tier | Criterion | `tier_score` tie breaker |
|---|---|---|
| **T1** | ClinVar oncogenicity `ONC` field contains "oncogenic" ("Oncogenic" + "Likely_oncogenic") **AND** `SYMBOL` is in the candidate-gene `--candidateGenesFile` panel. | max(`CLAIRSTO_VAF`, `DEEPSOMATIC_VAF`) reports the higher VAF somatic call. |
| **T2** | ClinVar `CLNSIG` is Pathogenic or Likely pathogenic ("Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic", "*_low_penetrance"; "Conflicting_classifications_of_pathogenicity" does not count) **OR** `SYMBOL` is in the candidate-gene panel. |  VAF max. |
| **T3** | Has some pathogenicity evidence (SIFT deleterious / PolyPhen damaging predictions). |  VAF max. |

VEP gives one consequence per gene a variant touches (`--pick_allele_gene`), and each is tiered separately. The SNV table and `cohort_snv.tsv` then keep one row per variant. That row is the gene entry with the best tier, then a candidate gene, then the most severe `IMPACT`. The variant's other genes are listed in `Other_genes` (for example `NDE1:intron_variant`). The per-gene rows remain in the FILTER_SNV TSVs.

### Custom References 

The `--candidateGenesFile` gene panel and the customized BED files used in the SV and CNA driver tiers are found in the `--outdir` under annotsv/setupuseranno so these can be used for further downstream investigations and comparisons. The BED files must be provided in the nextflow.config in `params.FtIncludedInSV`and `params.AnyOverlap` and `params.cna_FtIncludedInSV` in order to be included in the driver tier workflows, otherwise tiers based only on AnnotSV, and/or VEP annotations. 

---

## Requirements

- Nextflow 25.10.0 (pinned in `nextflow.config`)
- Docker, Singularity/Apptainer, or Conda
- Reference files (see [Reference data](#reference-data) below)

---

## Usage

### Samplesheet

The pipeline takes a CSV samplesheet. Each row is one sample with paths to aligned BAM/CRAM files and pre-called SV/CNV/SNV VCFs from the upstream data processing pipelines Lumos and wf-somatic-variation:

```csv
id,bam,severus_sv,savana_sv,wahkan_cnv,clairsto_snv,deepsomatic_snv
SAMPLE_1,/path/to/SAMPLE_1.haplotagged.bam,/path/to/SAMPLE_1.severus_somatic.vcf.gz,,/path/to/SAMPLE_1.wakhan_cna.vcf.gz,/path/to/SAMPLE_1.wf-somatic-snv.vcf.gz,/path/to/SAMPLE_1.deepsomatic.vcf.gz
```

`savana_sv` is optional. Leave it empty (as above), write `NA`, or omit the column to have the pipeline run SAVANA. To supply a precomputed call set, provide the SAVANA somatic VCF output, named `<sample>.classified.somatic.vcf` (as written by `savana to`). 

### Minimal run

```bash
nextflow run Meshinchi-Lab/lrwgs-somatic-anno-nf \
    -r main \
    -profile docker \
    --input samplesheet.csv \
    --outdir results
```

### Test run

`-profile test` runs a small COLO829 dataset (chr21) with synthetic T-ALL spike-ins that give Tier 1 and Tier 2 SV, CNA and SNV calls in the report. It comes as two Zenodo archives, one per test sample sheet. Both need the reference archive ([Zenodo archive](#zenodo-archive--recommended)) and a candidate-gene panel ([Candidate-gene panel](#candidate-gene-panel-oncokb)).

| Archive | Sample sheet | SAVANA |
|---|---|---|
| `tall_wgs_testdata.savana_precomputed.<date>.tar.gz` | `data/test_data/sample_sheet_withSavana.csv` (2 samples; the `-profile test` default) | read from the `savana_sv` column |
| `tall_wgs_testdata.savana_run.<date>.tar.gz` | `data/test_data/sample_sheet.csv` (1 sample) | run by the pipeline from the BAM |

```bash
# from the repository root, after extracting the reference archive
shasum -a 256 -c SHA256SUMS.testdata.*.txt

tar -xzf tall_wgs_testdata.savana_precomputed.<date>.tar.gz
nextflow run . -profile test,docker

tar -xzf tall_wgs_testdata.savana_run.<date>.tar.gz
nextflow run . -profile test,docker --input data/test_data/sample_sheet.csv
```

On Apple silicon add `emulate_amd64` to the profiles. Without the OncoKB panel, add `--candidateGenesFile data/reference/genomic_basis_tall/ST9.alterations_T-ALL_cancer_genes.txt`. With the OncoKB panel, the two-sample report has SV Tier 1/2/3 = 28/4/2, CNA Tier 1/2 = 4/6 and SNV Tier 1/2 = 10/8.

The test data are licensed CC BY-NC 4.0: the reads come from the Oxford Nanopore Technologies COLO829 open dataset (`colo829_2024.03`); see `data/test_data/DATA_LICENSE.md` in the archive. To rebuild the archives, run [`bin/make_test_data_archive.sh`](bin/make_test_data_archive.sh); the sample sheets must use repo-relative paths (`data/test_data/...`).

### Key parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--input` | `data/samplesheet.csv` | Path to samplesheet CSV |
| `--outdir` | `results/` | Output directory |
| `--genome` | `GRCh38` | Genome build |
| `--fasta` | `data/reference/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna` | Path to reference FASTA |
| `--contigs_file` | SAVANA `contigs.chr.hg38.txt` (GitHub URL) | Chromosome contig list for SAVANA |
| `--pon_1kg` | `1000g_hg38` | SAVANA panel-of-normals identifier |
| `--sv_merge_size` | `100` | Size threshold in base pairs for SV merging across Severus and SAVANA |
| `--annotsv_annotations` | `data/reference/AnnotSV` | Path to pre-built AnnotSV database (null = auto-download) |
| `--candidateGenesFile` | `data/reference/genomic_basis_tall/ST9.alterations_OncoKB_cancer_genes.txt` | Gene list for AnnotSV candidate gene annotation and used in the SV HTML Report for driver tier classification. A list of genes known to be altered in a specific cancer and/or pan-cancer associated genes. The default includes OncoKB genes and is not distributed; build it, or use the T-ALL list: see [Candidate-gene panel](#candidate-gene-panel-oncokb) |
| `--FtIncludedInSV` | `*{DEL,DUP,INS,INV}.bed` in `data/reference/custom/` | BED files for AnnotSV FtIncludedInSV user annotations |
| `--SVincludedInFt` | `[]` | BED files for AnnotSV SVincludedInFt user annotations |
| `--AnyOverlap` | `data/reference/custom/*BND.bed` | BED files for AnnotSV AnyOverlap user annotations |
| `--svinft_del_bed`, `--svinft_dup_bed` | `*_{DEL,DUP}.bed` in `data/reference/custom/` | Reference DEL and DUP BEDs for `SVINFT_ANNOTATE`; unset either one to skip the step |
| `--svinft_min_ref_coverage` | `0.5` | Fraction of a reference entry's length a DEL/DUP must cover to match it in `SVINFT_ANNOTATE`, in (0, 1] |
| `--sample_metadata` | `data/*_wgs_nanopore_wf_metadata.csv` | CSV with cohort-level sample metadata for the `SV_REPORT_INDEX` Quarto report |
| `--knot_config` | `./config_AnnotSV.yaml` | Custom KnotAnnotSV config YAML |
| `--vep_cache` | `data/vep` | Path to pre-built VEP cache (null = skips VEP unless `sv_vcf`/`sv_clinvar` set) |
| `--include_cache` | `false` | Auto-download VEP cache when `vep_cache` is null |
| `--sv_vcf` | `data/gnomad_sv_cnv/gnomad.v4.1.sv.sites.vcf.gz` | gnomAD SV VCF for VEP `--custom` annotation (must be bgzipped + tabix-indexed) |
| `--sv_clinvar` | `data/clinvar/nstd102.GRCh38.variant_call.vcf.gz` | ClinVar SV VCF for VEP `--custom` annotation (must be bgzipped + tabix-indexed) |
| `--sv_reference_filter_policy` | `filter` | What to do when `sv_vcf` / `sv_clinvar` contain non-PASS records: `filter` (annotate against the PASS-only subset), `fail` (abort), `warn` (report only, use as supplied). A per-file census is always written to `reference/sv_filter_check/` |
| `--species` | `homo_sapiens` | VEP species |
| `--cache_version` | `115` | VEP cache version |
| `--igv_offline` | `false` | Build the IGV reports from `--fasta` and local files only, with no downloads (see [IGV_REPORTS_SV](#igv_reports_sv)) |
| `--igv_gene_track` | `null` | Local RefSeq table (bgzipped, `.tbi` alongside) for the IGV reports' gene track; replaces the hosted track |

> **Note:** `sv_vcf` and `sv_clinvar` must be provided as bgzipped (`.vcf.gz`) files with a co-located tabix index (`.vcf.gz.tbi`). They are checked, and by default reduced to PASS records, before VEP sees them (`--sv_reference_filter_policy`); the raw files on disk are never modified.

---

## Reference data

Reference data comes from two places:

| Kind | Examples | How to get it |
|---|---|---|
| **Zenodo archive** | GRCh38 FASTA, gnomAD SV + CNV, ClinVar SV + SNV, EnsDb, CIViC, UCSC chain + cytoband, SAVANA contigs, and the project-specific user BEDs, the T-ALL gene list and `config_AnnotSV.yaml` (not the OncoKB panel: see [Candidate-gene panel](#candidate-gene-panel-oncokb)) | One download — see [Zenodo archive](#zenodo-archive--recommended) |
| **Auto-downloadable** | VEP cache, AnnotSV annotations | The pipeline fetches them (see below), or download manually if the network blocks it. Too large for the standard archive |

Every file, its expected path, and its source URL are listed in [`assets/reference_files_manifest.tsv`](assets/reference_files_manifest.tsv). All paths below are relative to the repository root and match the defaults in `nextflow.config`.

### Automatic downloads

Two references can be fetched by the pipeline itself:

- **AnnotSV annotations** — set `--annotsv_annotations null` and `ANNOTSV_INSTALLANNOTATIONS`
  downloads the bundle (~32 GB) from `www.lbgi.fr` and `ftp.ncbi.nih.gov`.
- **VEP cache** — set `--vep_cache null --include_cache true` and `ENSEMBLVEP_DOWNLOAD`
  fetches the cache (~24 GB) from `ftp.ensembl.org`. With `--include_cache false`,
  VEP instead runs `--offline` using only the `--custom` VCFs.

> **Firewalls and proxies.** Both downloads happen *inside the container*, so the
> host's proxy settings do not apply automatically. On a restricted network set
> `params.proxy_env_file` to an env-file containing `http_proxy`, `https_proxy`,
> `ftp_proxy` and `no_proxy`; it is threaded in as `--env-file` for every process
> that reaches the network (`ENSEMBLVEP_DOWNLOAD`, `ANNOTSV_INSTALLANNOTATIONS`,
> `ANNOTSV_SETUPUSERANNO`, `ANNOTSV_ANNOTSV`, `ENSEMBLVEP_VEP_SNV`, `IGVREPORTS`).


### VEP cache and AnnotSV — manual download

```bash
# ---- VEP cache (~24 GB) -> data/vep/ --------------------------------------
# Release 115 must match `params.cache_version`; bump both together.
mkdir -p data/vep && cd data/vep
wget https://ftp.ensembl.org/pub/release-115/variation/indexed_vep_cache/homo_sapiens_vep_115_GRCh38.tar.gz
tar xzf homo_sapiens_vep_115_GRCh38.tar.gz          # -> data/vep/homo_sapiens/115_GRCh38/
rm homo_sapiens_vep_115_GRCh38.tar.gz               # optional: the tarball duplicates ~24 GB
cd ../..
# then run with: --vep_cache data/vep

# ---- AnnotSV annotations (~32 GB) -> data/reference/AnnotSV ---------------
# Installs the tool and its human annotation bundle; the pipeline only needs
# the annotations directory ($ANNOTSV/share/AnnotSV).
git clone https://github.com/lgmgeo/AnnotSV.git && cd AnnotSV
make PREFIX=. install && make PREFIX=. install-human-annotation
cd ..
ln -s "$PWD/AnnotSV/share/AnnotSV" data/reference/AnnotSV
# then run with: --annotsv_annotations data/reference/AnnotSV
```

> `data/reference/AnnotSV` may be a **symlink**.

### Additional public downloads

Run from the repository root.

```bash
mkdir -p data/reference data/clinvar data/gnomad_sv_cnv

# ---- Genome FASTA: GRCh38 no-alt analysis set -----------------------------
wget -P data/reference https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz
gunzip data/reference/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz

# ---- gnomAD SV + CNV (release 4.1) ----------------------------------------
# To update: change "4.1" in the paths. An `aws s3 cp --no-sign-request
# s3://gnomad-public-us-east-1/release/4.1/...` equivalent exists for each file.
wget -P data/gnomad_sv_cnv https://gnomad-public-us-east-1.s3.amazonaws.com/release/4.1/genome_sv/gnomad.v4.1.sv.sites.vcf.gz
wget -P data/gnomad_sv_cnv https://gnomad-public-us-east-1.s3.amazonaws.com/release/4.1/genome_sv/gnomad.v4.1.sv.sites.vcf.gz.tbi
wget -P data/gnomad_sv_cnv https://gnomad-public-us-east-1.s3.amazonaws.com/release/4.1/exome_cnv/gnomad.v4.1.cnv.all.vcf.gz

# ---- ClinVar SV (dbVar nstd102) -------------------------------------------
wget -P data/clinvar https://ftp.ncbi.nlm.nih.gov/pub/dbVar/data/Homo_sapiens/by_study/vcf/nstd102.GRCh38.variant_call.vcf.gz
wget -P data/clinvar https://ftp.ncbi.nlm.nih.gov/pub/dbVar/data/Homo_sapiens/by_study/vcf/nstd102.GRCh38.variant_call.vcf.gz.tbi

# ---- ClinVar SNV ----------------------------------------------------------
# Dated release. To update: pick a newer date from the FTP listing and change
# `params.clinvar_snv_vcf` to match — the filename is the version.
wget -P data/clinvar https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar_20260627.vcf.gz
wget -P data/clinvar https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar_20260627.vcf.gz.tbi

# ---- CIViC SNV ------------------------------------------------------------
# CIViC publishes GRCh37 ONLY; PREPARE_REFERENCES lifts it to GRCh38 using the
# UCSC chain below. To update: pick a newer dated release from civicdb.org and
# change `params.civic_snv_vcf`.
wget -P data/reference https://civicdb.org/downloads/01-Jul-2026/01-Jul-2026-civic_accepted.vcf
bgzip data/reference/01-Jul-2026-civic_accepted.vcf
bcftools index -t data/reference/01-Jul-2026-civic_accepted.vcf.gz
wget -P data/reference https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz

# ---- UCSC cytoband ideogram (IGV reports) ---------------------------------
wget -O data/reference/cytoBandIdeo.hg38.txt.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBandIdeo.txt.gz

# ---- RefSeq gene track (IGV reports, --igv_gene_track) -------------------
# IGV's prebuilt hg38 RefSeq table, sorted and tabix-indexed: the same file the
# hosted-genome reports load, so offline reports (--igv_offline) keep their gene track.
wget -P data/reference https://s3.amazonaws.com/igv.org.genomes/hg38/refGene.sorted.txt.gz
wget -P data/reference https://s3.amazonaws.com/igv.org.genomes/hg38/refGene.sorted.txt.gz.tbi
# then run with: --igv_gene_track data/reference/refGene.sorted.txt.gz

# ---- SAVANA contig list ---------------------------------------------------
wget -P data/reference https://raw.githubusercontent.com/cortes-ciriano-lab/savana/refs/heads/main/example/contigs.chr.hg38.txt
```

`EnsDb.Hsapiens.v110.sqlite` (optional, `--ensembl_db`) is not a plain download. It can be generated with Bioconductor AnnotationHub (record `AH113665`) via `ensembldb`.

## Zenodo archive — recommended

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25044999.svg)](https://doi.org/10.5281/zenodo.25044999)

The zenodo archive can be found [here](https://doi.org/10.5281/zenodo.25044999). 

| Contents | |
|---|---|
| `data/reference/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna` | 2.9 GB |
| `data/gnomad_sv_cnv/` — gnomAD v4.1 SV + CNV (+ `.tbi`) | 1.6 GB |
| `data/clinvar/` — ClinVar SNV + dbVar nstd102 SV (+ `.tbi`) | 188 MB |
| `data/reference/EnsDb.Hsapiens.v110.sqlite` | 432 MB |
| `data/reference/` — CIViC release, UCSC chain (with its license README) + cytoband, IGV RefSeq gene track, SAVANA contigs | ~5 MB |
| `data/reference/genomic_basis_tall/` — custom user BED ST16/ST17/ST19 BEDs, ST9 T-ALL gene list (`ST9.alterations_T-ALL_cancer_genes.txt`) for driver tier annotations | 1.4 MB |
| `data/reference/HGNC_TCR_genes.tsv`, `config_AnnotSV.yaml` | 64 KB |

The genomic_basis_tall: are derived from published supplementary tables (Pölönen et al., *Nature* 632:1082, 2024) and from curated lists.

```bash
# download the archive from the Zenodo record, then, from the repository root:
shasum -a 256 -c SHA256SUMS.curated.*.txt
tar -xzf tall_wgs_refs.curated.<date>.tar.gz
```

### User BED annotations

User BED files supplied via `--FtIncludedInSV`, `--SVincludedInFt`, or `--AnyOverlap` are staged into the AnnotSV reference directory by the `ANNOTSV_SETUPUSERANNO` module before annotation runs. The use BED files are distributed with the Zenodo archive in the genomic_basis_tall directory, but details are listed below about the file format requirements. 

**BED file requirements:**

- Each file must include a tab-delimited header comment as the first line, beginning with `#chrom`:

  ```
  #chrom<TAB>chromStart<TAB>chromEnd<TAB>name<TAB>score<TAB>strand
  ```

- Column delimiters must be **tabs** (not spaces). AnnotSV uses the column names from this line as VCF INFO field names.
- The module appends the file basename (without `.bed`) to every column name after `#chrom`, producing unique INFO fields per file (e.g. `name_ST17_Alterations.SV.All_DEL`). The filter expression matches these fields with the `name_ST17_*` pattern.
- The module validates that all `header.tsv` files are non-empty and will exit with a descriptive error if a BED file is missing its header line or uses space delimiters.

**Reference DEL/DUP matches in the SVincludedInFt method (`SVINFT_ANNOTATE`).** AnnotSV FtIncludedInSV parameter, for example, will identify a 2.1 kb BCL11B-enhancer tandem duplication falls inside the 2.6 kb ST17 entries for the same event. 

After FILTER_SV, `SVINFT_ANNOTATE` uses an R script (`bin/svinft_annotate.R`, plyranges, in the `sv_report_index` image) on the filtered prioritized SVs to compare them again against the reference DEL and DUP BEDs given by `--svinft_del_bed` and `--svinft_dup_bed` (same format as the user BEDs above). Any reference SV that falls within a sample's SV of the same type, covered by at least `--svinft_min_ref_coverage` (default 0.5). The length of coordinates overlap prevents megabase length entries from matching small SV that fall within large events. The module generates two columns, `SVinFt_DEL` and `SVinFt_DUP`, indicating if the reference SV (SV) overlaps in the sample feature (FT) coordinates. The EnsDb (`--ensembl_db`) supplies chromosome names and lengths.

`SVINFT_ANNOTATE` step is skipped, with a warning, when either BED or the EnsDb is unset or not found. The augmented tables are published under `filter_sv/svinft/`. 


### Candidate-gene panel (OncoKB)

The default `--candidateGenesFile`, `data/reference/genomic_basis_tall/ST9.alterations_OncoKB_cancer_genes.txt`, joins the T-ALL genes of Supplementary Table 9 (Pölönen et al. 2024) with the [OncoKB](https://www.oncokb.org/cancer-genes) cancer gene list (symbols and aliases). OncoKB data are not redistributed, so this file is not in the Zenodo archive, and a run with the default panel stops at launch until it exists.  Build it from an OncoKB download (under OncoKB's terms of use) or run the pipeline with the T-ALL genes only, which the archive includes:

```bash
nextflow run . -profile docker --input samplesheet.csv \
    --candidateGenesFile data/reference/genomic_basis_tall/ST9.alterations_T-ALL_cancer_genes.txt
```

---


## Output structure

```
results/
├── merge_sv/
│   ├── bcftools/          # reheader, view, sort, index outputs
│   └── minda/             # MINDA ensemble VCF
├── minda_annotations/
│   ├── minda/             # extracted annotation tables
│   └── bcftools/          # annotated Severus VCF + SAVANA-only VCF
├── annotations_sv/
│   ├── merged_sv_caller/  # final merged+CALLER VCF (Severus + SAVANA-only)
│   ├── annotsv/           # AnnotSV TSV + VCF outputs
│   ├── knotannotsv/       # interactive HTML report
│   └── ensemblvep/        # VEP-annotated VCF (when enabled)
├── annotsv/
│   └── setupuseranno/     # pre-processed AnnotSV reference with user BED annotations
├── filter_sv/             # vembrane-filtered VCF (*.merged.annotated.filtered.pass2.vcf.gz + .tbi)
├── reference/
│   ├── sv_filter_check/   # FILTER census + verdict per SV reference VCF (gnomAD-SV, ClinVar-SV)
│   ├── civic/             # CIViC VCF lifted to GRCh38
│   └── rescue/            # SNV rescue BED
├── cohort/                # per-sample ID-prefixed + region-restricted pre-filter VCFs and record tables (cohort merge inputs)
├── jasmine/               # raw Jasmine merged VCF
├── cohort_merge_sv/       # cohort_sv.regions.bed, cohort.sv.merged.vcf.gz, cohort_sv_recurrent.tsv (+ .map.tsv)
├── genomic_viz/           # inputs/ (links, cna, labels, counts, cohort.maf, cohort.cn.tsv, oncoprint_genes.txt), circos/ (<set>.circos.png|svg), oncoplot/ (cohort.oncoprint.png|svg, onco_matrix.txt, summaries)
├── sv_report/viz/         # the same files re-published beside index.html for the Cohort figures page
├── sv_report/             # cohort-level Quarto HTML report (index.html) + cohort_{sv,cna}_pass2.tsv, cohort_snv.tsv;
│                          #   protein_paint_out/: DISCO HTMLs, sv_tier1_2.svfusion.txt and sv_tier1_2.genefusion.txt (Gene Fusion app input, Format 1)
└── pipeline_info/         # execution timeline, report, trace, DAG
```

---

## Credits

Authored by Jenny L. Smith.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).

## Citations

A list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.
