// Test wrapper: the '.*:FILTER_SV:...' selectors of conf/modules.config (file prefixes,
// bgzip arguments) only match when FILTER_SV is called from a named workflow.
include { FILTER_SV } from '../main'

workflow FILTER_SV_TEST {
    take:
    vcf
    candidate_genes

    main:
    FILTER_SV( vcf, vcf, candidate_genes )

    emit:
    pass1 = FILTER_SV.out.tsv_pass1
    pass2 = FILTER_SV.out.tsv_pass2
}
