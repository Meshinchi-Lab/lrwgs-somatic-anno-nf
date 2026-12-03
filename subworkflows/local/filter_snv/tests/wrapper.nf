// Test wrapper: the '.*:FILTER_SNV:...' selectors of conf/modules.config (annotation key,
// file prefixes) only match when FILTER_SNV is called from a named workflow.
include { FILTER_SNV } from '../main'

workflow FILTER_SNV_TEST {
    take:
    vcf
    tbi
    candidate_genes

    main:
    FILTER_SNV( vcf, tbi, candidate_genes )

    emit:
    tsv = FILTER_SNV.out.tsv
}
