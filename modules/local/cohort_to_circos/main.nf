// modules/local/cohort_to_circos/main.nf
// Reshape the report's pass-1 cohort TSVs into Circos text tracks: one set for the
// cohort and one per sample. Columns are selected BY NAME (the real TSVs have ~100
// columns; the fixtures have 18) and awk does the relational work. No Python/R.
//
// Encodings (spec 6.1):
//   links   : one line per SV; INS skipped. A BND pair (SAMPLE + ID minus _1/_2) is drawn
//             once, from its _1 record, or from the _2 record when _1 is absent or cannot be
//             drawn (bad breakpoint, off-karyotype). The SV projection is read twice so the
//             record drawn, the link direction and the counts do not depend on row order.
//             Colour, z and the Tier-1 label gate use the pair's best (lowest) driver_tier over the mates present.
//             colour = tier<k>; thickness from n_any (1->2p, 2->4p, 3-4->6p, >=5->8p;
//             SV absent from the map, or no map -> 3p); z = 4 - tier so Tier 1 draws on top.
//             for a BND the larger n_any of its two mates is used (Jasmine clusters each
//             mate separately), so thickness does not depend on which mate is drawn.
//   cna     : tiles coloured gain|loss from WAKHAN_TYPE (GAIN/AMP, LOSS/DEL).
//   labels  : Tier-1 gene names -- SV breakend genes with gene_source == overlap
//             (fallback: first Gene_name_display token), CNA Candidate_genes at the
//             segment midpoint, SNV SYMBOL. Deduplicated per set on (gene, chr, 1 Mb bin).
//   contigs : chr prefix stripped, hs prefix added, only 1-22/X/Y kept.
//   tiers   : driver_tier outside 1..3 (e.g. NA) is drawn as tier 3.
//   rows with a non-numeric coordinate count as bad_breakpoint; rows with an empty SAMPLE
//   are skipped and reported on stderr.
//
// Limits: busybox awk keeps every output file open (3 per sample + 4); at ulimit -n 1024
// that is ~340 samples, failing loudly with "Too many open files". The tables are read as
// plain TSV (no quoting, see step 1); csvtk itself is no longer called, the image is unchanged.
process COHORT_TO_CIRCOS {
    tag "${meta.id}"
    label 'process_single'

    conda "bioconda::csvtk=0.22.0"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/csvtk:0.22.0--h9ee0642_1' :
        'quay.io/biocontainers/csvtk:0.22.0--h9ee0642_1' }"

    input:
    tuple val(meta), path(sv_tsv)
    path cna_tsv            // cohort_cna_pass2.tsv or []
    path snv_tsv            // cohort_snv.tsv or []
    path recurrence_map     // cohort_sv_recurrent.map.tsv or []

    output:
    tuple val(meta), path("*.links.txt"),  emit: links
    tuple val(meta), path("*.cna.txt"),    emit: cna
    tuple val(meta), path("*.labels.txt"), emit: labels
    tuple val(meta), path("counts.tsv"),   emit: counts
    tuple val("${task.process}"), val('csvtk'), eval("csvtk version | sed 's/csvtk v//'"),
          topic: versions, emit: versions_csvtk

    when:
    task.ext.when == null || task.ext.when

    script:
    def cna_in = cna_tsv        ? cna_tsv.toString()        : ''
    def snv_in = snv_tsv        ? snv_tsv.toString()        : ''
    def map_in = recurrence_map ? recurrence_map.toString() : ''
    """
    set -euo pipefail

    # ---- 1. Required columns: fail fast, naming every missing column -----------------
    # The tables are read with shell and awk, which take every character literally. The
    # columns read here (IDs, coordinates, genes, tiers) never hold a quote, tab or newline;
    # other columns may hold quotes (ClinVar CLNDN carries "See_Cases"): bare in tables from
    # reports before 2026-11-29, quoted by readr (quote = "needed") since. csvtk is not used:
    # it fails on a bare quote, and with -l merges the fields after one that starts with a
    # quote. Header names are matched with a here-string: no pipe into grep -q, so its early
    # exit cannot SIGPIPE a writer under pipefail.
    header_names() {
        local h=""
        IFS= read -r h < "\$1" || [ -n "\$h" ] || return 1
        tr '\\t' '\\n' <<< "\$h"
    }
    # The named columns of a TSV, in the order given, header row included.
    tsv_cut() {
        awk -F'\\t' -v OFS='\\t' -v want="\$1" '
            NR == 1 {
                n = split(want, w, ",")
                for (i = 1; i <= NF; i++) col[\$i] = i
                for (j = 1; j <= n; j++) if (!(w[j] in col)) { print "ERROR: " FILENAME " lacks column " w[j] > "/dev/stderr"; exit 1 }
            }
            { out = \$(col[w[1]]); for (j = 2; j <= n; j++) out = out OFS \$(col[w[j]]); print out }' "\$2"
    }
    require_cols() {
        f="\$1"; shift
        hdr="\$(header_names "\$f")" || { echo "ERROR: cannot read a header from \$f" >&2; exit 1; }
        missing=""
        for c in "\$@"; do
            grep -qxF -- "\$c" <<< "\$hdr" || missing="\$missing \$c"
        done
        if [ -n "\$missing" ]; then
            echo "ERROR: \$f lacks required column(s):\$missing" >&2
            exit 1
        fi
    }
    require_cols ${sv_tsv} SAMPLE ID CHROM POS END SVTYPE breakpoint driver_tier Gene_name_display gene_name_left gene_name_right gene_source_left gene_source_right
    [ -z "${cna_in}" ] || require_cols ${cna_in} SAMPLE CHROM POS END WAKHAN_TYPE driver_tier Candidate_genes
    [ -z "${snv_in}" ] || require_cols ${snv_in} SAMPLE CHROM POS SYMBOL driver_tier

    # ---- 2. Project to fixed column orders so awk can use positional fields -----------
    tsv_cut SAMPLE,ID,CHROM,POS,END,SVTYPE,breakpoint,driver_tier,Gene_name_display,gene_name_left,gene_name_right,gene_source_left,gene_source_right ${sv_tsv} > sv.proj.tsv
    if [ -n "${cna_in}" ]; then
        tsv_cut SAMPLE,CHROM,POS,END,WAKHAN_TYPE,driver_tier,Candidate_genes ${cna_in} > cna.proj.tsv
    else
        printf 'SAMPLE\\tCHROM\\tPOS\\tEND\\tWAKHAN_TYPE\\tdriver_tier\\tCandidate_genes\\n' > cna.proj.tsv
    fi
    if [ -n "${snv_in}" ]; then
        tsv_cut SAMPLE,CHROM,POS,SYMBOL,driver_tier ${snv_in} > snv.proj.tsv
    else
        printf 'SAMPLE\\tCHROM\\tPOS\\tSYMBOL\\tdriver_tier\\n' > snv.proj.tsv
    fi
    if [ -n "${map_in}" ]; then
        tsv_cut source_id,n_any ${map_in} > rec.proj.tsv
    else
        printf 'source_id\\tn_any\\n' > rec.proj.tsv
    fi

    # ---- 3. Sample set: every SAMPLE seen in any table gets a (possibly empty) file set ---
    # tr's class must equal awk's san() below, or a sample's files would be written under a
    # different name than the pre-created empty ones.
    awk -F'\\t' 'FNR>1 && \$1 != "" { print \$1 }' sv.proj.tsv cna.proj.tsv snv.proj.tsv | sort -u > samples.raw.txt
    tr -c 'A-Za-z0-9._\\n-' '_' < samples.raw.txt | sort -u > samples.txt
    if grep -qx cohort samples.txt; then
        echo "ERROR: a SAMPLE named 'cohort' collides with the cohort track set; rename the sample" >&2
        exit 1
    fi
    nraw=\$(wc -l < samples.raw.txt); nsan=\$(wc -l < samples.txt)
    [ "\$nraw" -eq "\$nsan" ] || echo "WARN: \$nraw distinct SAMPLE values collapsed to \$nsan sanitised set names" >&2
    for s in cohort \$(cat samples.txt); do
        : > "\${s}.links.txt"; : > "\${s}.cna.txt"; : > "\${s}.labels.txt"
    done

    # ---- 4. One awk call over the projections (the SV one is read twice) -------------
    awk -F'\\t' -v OFS='\\t' \\
        -v recf=rec.proj.tsv -v svf=sv.proj.tsv -v cnaf=cna.proj.tsv -v snvf=snv.proj.tsv '
        function san(s)  { gsub(/[^A-Za-z0-9._-]/, "_", s); return s }
        function norm(c) { sub(/^chr/, "", c); return c }
        function ok(c)   { return (c ~ /^([1-9]|1[0-9]|2[0-2]|X|Y)\$/) }
        function isnum(x){ return (x ~ /^[0-9]+\$/) }
        function thick(n){ if (n == "") return 3; n = n + 0; if (n <= 1) return 2; if (n == 2) return 4; if (n <= 4) return 6; return 8 }
        function tierof(t){ t = t + 0; if (t < 1 || t > 3) return 3; return t }
        # Breakpoints of an SV record into c1 p1 c2 p2. Returns "" when the record can be
        # drawn, "bad" for an unparseable or non-numeric breakpoint, "off" off-karyotype.
        function geom(st, bpt, chrom, pos, endp,    n, bp, a, b, t) {
            if (st == "BND") {
                n = split(bpt, bp, "|")
                if (n != 2) return "bad"
                split(bp[1], a, ":"); split(bp[2], b, ":")
                c1 = norm(a[1]); p1 = a[2]; c2 = norm(b[1]); p2 = b[2]
            } else {
                c1 = norm(chrom); p1 = pos; c2 = c1; p2 = endp
            }
            if (!isnum(p1) || !isnum(p2)) return "bad"
            p1 = p1 + 0; p2 = p2 + 0
            if (st != "BND" && p2 < p1) { t = p1; p1 = p2; p2 = t }
            if (!ok(c1) || !ok(c2)) return "off"
            return ""
        }
        function label(set, chr, pos, gene) {
            if (gene == "" || gene == "NA" || gene == ".") return
            k = set SUBSEP gene SUBSEP chr SUBSEP int(pos / 1000000)
            if (k in lseen) return
            lseen[k] = 1
            print "hs" chr, pos, pos, gene > (set ".labels.txt")
            nlab[set]++
        }
        function emit_labels(chr, pos, gene) { label("cohort", chr, pos, gene); label(ss, chr, pos, gene) }
        BEGIN { OFS = " " }

        # recurrence map: source_id -> n_any, plus the per-mate-pair maximum
        FILENAME == recf {
            if (FNR > 1) {
                nany[\$1] = \$2
                stem = \$1; sub(/_[12]\$/, "", stem)
                if (!(stem in nmax) || \$2 + 0 > nmax[stem]) nmax[stem] = \$2 + 0
            }
            next
        }

        # SV projection: 1 SAMPLE 2 ID 3 CHROM 4 POS 5 END 6 SVTYPE 7 breakpoint 8 tier
        #                9 Gene_name_display 10 gene_left 11 gene_right 12 src_left 13 src_right
        # Read twice: the first read records the BND pairs whose _1 record can be drawn, and each pair best tier.
        FILENAME == svf && FNR == 1 { svpass++; next }
        FILENAME == svf && svpass == 1 {
            if (\$1 == "" || \$2 !~ /_[12]\$/) next
            st = toupper(\$6); if (st == "TRA") st = "BND"
            if (st != "BND") next
            stem = \$2; sub(/_[12]\$/, "", stem); pk = san(\$1) SUBSEP stem
            pt = tierof(\$8); if (!(pk in ptier) || pt < ptier[pk]) ptier[pk] = pt
            if (\$2 ~ /_1\$/ && geom(st, \$7, \$3, \$4, \$5) == "") draw1[pk] = 1
            next
        }
        FILENAME == svf {
            if (\$1 == "") { nosample++; next }
            ss = san(\$1); sets[ss] = 1
            st = toupper(\$6); if (st == "TRA") st = "BND"      # same normalisation as COHORT_TO_MAF
            if (st == "INS") { skip_ins[ss]++; next }
            key = \$2; if (st == "BND") sub(/_[12]\$/, "", key); key = ss SUBSEP key
            if (st == "BND" && \$2 ~ /_2\$/ && (key in draw1)) { dup[ss]++; next }   # its _1 is drawn
            gs = geom(st, \$7, \$3, \$4, \$5)
            if (gs == "bad") { badbp[ss]++; next }
            if (gs == "off") { offkar[ss]++; next }
            if (key in seen) { dup[ss]++; next }
            seen[key] = 1
            tier = (st == "BND" && (key in ptier)) ? ptier[key] : tierof(\$8)
            rec = \$1 "_" \$2; stem = rec; if (st == "BND") sub(/_[12]\$/, "", stem)
            w = thick((st == "BND" && (stem in nmax)) ? nmax[stem] : ((rec in nany) ? nany[rec] : ""))
            line = sprintf("hs%s %d %d hs%s %d %d color=tier%d,thickness=%dp,z=%d", c1, p1, p1, c2, p2, p2, tier, w, 4 - tier)
            print line > "cohort.links.txt"; print line > (ss ".links.txt")
            nlinks["cohort"]++; nlinks[ss]++
            if (tier == 1) {
                got = 0
                if (\$12 == "overlap" && \$10 != "" && \$10 != "NA") { emit_labels(c1, p1, \$10); got = 1 }
                if (\$13 == "overlap" && \$11 != "" && \$11 != "NA") { emit_labels(c2, p2, \$11); got = 1 }
                if (!got) { split(\$9, g, ";"); gsub(/^ +| +\$/, "", g[1]); emit_labels(c1, p1, g[1]) }
            }
            next
        }

        # CNA projection: 1 SAMPLE 2 CHROM 3 POS 4 END 5 WAKHAN_TYPE 6 tier 7 Candidate_genes
        FILENAME == cnaf {
            if (FNR == 1) next
            if (\$1 == "") { nosample++; next }
            ss = san(\$1); sets[ss] = 1
            c = norm(\$2)
            if (!ok(c)) { offkar[ss]++; next }
            if (!isnum(\$3) || !isnum(\$4)) { badbp[ss]++; next }
            ty = toupper(\$5)
            if (ty == "GAIN" || ty == "AMP") col = "gain"
            else if (ty == "LOSS" || ty == "DEL") col = "loss"
            else { badcna[ss]++; next }
            s = \$3 + 0; e = \$4 + 0; if (e < s) { t = s; s = e; e = t }
            line = sprintf("hs%s %d %d color=%s", c, s, e, col)
            print line > "cohort.cna.txt"; print line > (ss ".cna.txt")
            ntiles["cohort"]++; ntiles[ss]++
            if (tierof(\$6) == 1 && \$7 != "" && \$7 != "NA") {
                mid = int((s + e) / 2)
                n = split(\$7, g, ";")
                for (i = 1; i <= n; i++) { gsub(/^ +| +\$/, "", g[i]); emit_labels(c, mid, g[i]) }
            }
            next
        }

        # SNV projection: 1 SAMPLE 2 CHROM 3 POS 4 SYMBOL 5 tier
        FILENAME == snvf {
            if (FNR == 1) next
            if (\$1 == "") { nosample++; next }
            ss = san(\$1); sets[ss] = 1
            if (tierof(\$5) != 1) next
            c = norm(\$2)
            if (!ok(c)) { offkar[ss]++; next }
            if (!isnum(\$3)) { badbp[ss]++; next }
            emit_labels(c, \$3 + 0, \$4)
            next
        }

        END {
            OFS = "\\t"
            print "set", "links", "tiles", "labels", "skipped_ins", "dup_mates", "off_karyotype", "bad_breakpoint", "unknown_cna_type" > "counts.tsv"
            for (s in sets) {
                tI += skip_ins[s]; tD += dup[s]; tO += offkar[s]; tB += badbp[s]; tC += badcna[s]
            }
            print "cohort", nlinks["cohort"] + 0, ntiles["cohort"] + 0, nlab["cohort"] + 0, tI + 0, tD + 0, tO + 0, tB + 0, tC + 0 > "counts.tsv"
            for (s in sets)
                print s, nlinks[s] + 0, ntiles[s] + 0, nlab[s] + 0, skip_ins[s] + 0, dup[s] + 0, offkar[s] + 0, badbp[s] + 0, badcna[s] + 0 > "counts.tsv"
            printf("INFO: cohort links=%d tiles=%d labels=%d; skipped INS=%d, duplicate mates=%d, off-karyotype=%d, bad breakpoint=%d, unknown CNA type=%d\\n",
                   nlinks["cohort"] + 0, ntiles["cohort"] + 0, nlab["cohort"] + 0, tI + 0, tD + 0, tO + 0, tB + 0, tC + 0) > "/dev/stderr"
            if (nosample > 0) printf("WARN: %d rows with an empty SAMPLE were skipped\\n", nosample) > "/dev/stderr"
        }' rec.proj.tsv sv.proj.tsv sv.proj.tsv cna.proj.tsv snv.proj.tsv

    rm -f sv.proj.tsv cna.proj.tsv snv.proj.tsv rec.proj.tsv samples.txt samples.raw.txt
    """

    stub:
    """
    for s in cohort stub; do : > "\${s}.links.txt"; : > "\${s}.cna.txt"; : > "\${s}.labels.txt"; done
    printf 'set\\tlinks\\ttiles\\tlabels\\tskipped_ins\\tdup_mates\\toff_karyotype\\tbad_breakpoint\\tunknown_cna_type\\ncohort\\t0\\t0\\t0\\t0\\t0\\t0\\t0\\t0\\nstub\\t0\\t0\\t0\\t0\\t0\\t0\\t0\\t0\\n' > counts.tsv
    """
}
