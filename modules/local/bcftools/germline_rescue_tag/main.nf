// modules/local/bcftools/germline_rescue_tag/main.nf
//
// Marks the germline-labelled calls rescued by MERGE_SNV: every record gets
// FILTER=PASS and INFO/GERMLINE_RESCUE=<label>, the caller and the FILTER value
// it replaced (e.g. "DEEPSOMATIC:GERMLINE", "CLAIRSTO:NonSomatic"), so FILTER_SNV
// can apply its stricter germline-rescue clause and the report can show the label.
//
// Inputs:
//   tuple val(meta), path(vcf), path(tbi)
//   val   label   — INFO/GERMLINE_RESCUE value written on every record
//
// Outputs:
//   tuple val(meta), path("*.vcf.gz"), path("*.vcf.gz.tbi")
//
// Same self-derived annotation-table pattern as BCFTOOLS_ADD_CALLER_TAG: a
// FILTER column in a bcftools annotate table REPLACES the record's FILTER.
//
process BCFTOOLS_GERMLINE_RESCUE_TAG {
    tag "${meta.id}"
    label 'process_low'

    conda "bioconda::bcftools=1.20"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bcftools:1.20--h8b25389_0' :
        'quay.io/biocontainers/bcftools:1.20--h8b25389_0' }"

    input:
    tuple val(meta), path(vcf), path(tbi)
    val   label

    output:
    tuple val(meta), path("${prefix}.vcf.gz"), path("${prefix}.vcf.gz.tbi"), emit: vcf
    tuple val("${task.process}"), val('bcftools'),
          eval("bcftools --version | head -1 | sed 's/bcftools //'"),
          emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}.germline_rescue"
    if ("${vcf}" == "${prefix}.vcf.gz") error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    """
    cat > germline_rescue.hdr <<EOF
##INFO=<ID=GERMLINE_RESCUE,Number=1,Type=String,Description="Germline-labelled call rescued in a candidate-gene coding exon; value is the caller and its original FILTER label">
EOF

    bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\tPASS\\t${label}\\n' ${vcf} \\
        | bgzip -c > annot.tsv.gz
    tabix -s1 -b2 -e2 annot.tsv.gz

    bcftools annotate \\
        --header-lines germline_rescue.hdr \\
        -a annot.tsv.gz \\
        -c CHROM,POS,REF,ALT,FILTER,INFO/GERMLINE_RESCUE \\
        ${vcf} \\
        -Oz -o ${prefix}.vcf.gz
    bcftools index -t ${prefix}.vcf.gz

    rm annot.tsv.gz annot.tsv.gz.tbi germline_rescue.hdr
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.germline_rescue"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
