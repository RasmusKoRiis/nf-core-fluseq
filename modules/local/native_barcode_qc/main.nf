process NATIVE_BARCODE_QC {
    tag "$meta.id"
    label 'process_single'
    container 'docker.io/library/perl:5.40.2'

    input:
    tuple val(meta), path(fastq, stageAs: 'input.fastq.gz')
    val mode
    path kit
    path scanner

    output:
    path("${meta.id}_internal_barcode.csv"), emit: report
    tuple val(meta), path('retained.fastq.gz'), optional: true, emit: reads
    path 'versions.yml', emit: versions

    script:
    def sample = meta.id.replace("'", "'\\''")
    def barcode = (meta.barcode ?: '').replace("'", "'\\''")
    def filtered = mode == 'filter' ? '--filtered-fastq retained.fastq.gz' : ''
    """
    set -euo pipefail
    gzip -cd input.fastq.gz | perl "${scanner}" --kit "${kit}" \\
        --sample '${sample}' --barcode '${barcode}' --report '${sample}_internal_barcode.csv' ${filtered}
    echo "${task.process}:" > versions.yml
    perl -e 'printf "    perl: %vd\\n", \$^V' >> versions.yml
    """
}
