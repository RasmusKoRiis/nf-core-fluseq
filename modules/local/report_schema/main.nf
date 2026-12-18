process REPORT_SCHEMA {
    label 'process_single'
    container 'docker.io/rasmuskriis/blast_python_pandas@sha256:fd100d56162d663949f23a0c26bee52a6d4b0da66235ce0aa53407353185b66a'

    input:
    path source
    path adapter
    val mode

    output:
    path "v2/*.csv", emit: report

    script:
    """
    mkdir v2
    python "${adapter}" "${source}" "v2/${source}" --mode "${mode}"
    """
}
