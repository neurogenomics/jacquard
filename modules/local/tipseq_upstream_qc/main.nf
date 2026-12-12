process TIPSEQ_UPSTREAM_QC {
    tag "$run_id"
    label 'process_low'

    container 'ghcr.io/neurogenomics/carmack:sha-9a8e5c4'

    input:
    val run_id
    path samplesheet, stageAs: 'input_samplesheet.csv'
    path arm_gate, stageAs: 'arm_gate.tsv'
    path stage_files, stageAs: 'staged_files/*'
    path contracts_dir
    val code_version
    val commit_sha
    val pinned_revision
    val session_id
    val nf_version
    val solo_bam
    val min_mapq
    val reference_build

    output:
    path "delivery_manifest.json"              , emit: delivery_manifest
    path "QC_FLAGS.tsv"                        , emit: qc_flags
    path "*.execution_receipt.json"            , emit: execution_receipt
    path "*.molecule_histogram.tsv"            , optional: true, emit: molecule_histograms
    path "*.read_fate_ledger.tsv"              , optional: true, emit: read_fate_ledgers
    path "*.rrna_4bucket.tsv"                  , optional: true, emit: rrna_4bucket
    tuple val("${task.process}"), val('python'), eval('python3 --version | sed "s/^Python //"'), emit: versions_python, topic: versions
    tuple val("${task.process}"), val('pysam'), eval("python3 -c 'import pysam; print(pysam.__version__)'"), emit: versions_pysam, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def pinned_flag = pinned_revision ? '--pinned-revision' : ''
    def commit_arg = commit_sha ? "--commit-sha \"${commit_sha}\"" : ''
    def session_arg = session_id ? "--nextflow-session-id \"${session_id}\"" : ''
    def nf_ver_arg = nf_version ? "--nextflow-version \"${nf_version}\"" : ''
    def solo_bam_str = solo_bam ? 'true' : 'false'
    """
    mkdir -p upstream_qc_out

    tipseq_upstream_qc.py \\
        --run-dir staged_run \\
        --flat-inputs-dir staged_files \\
        --arm-gate "$arm_gate" \\
        --samplesheet "$samplesheet" \\
        --contracts-dir "$contracts_dir" \\
        --out-dir upstream_qc_out \\
        --run-id "$run_id" \\
        --code-version "$code_version" \\
        --solo-bam "$solo_bam_str" \\
        --min-mapq $min_mapq \\
        --reference-build "$reference_build" \\
        $pinned_flag \\
        $commit_arg \\
        $session_arg \\
        $nf_ver_arg \\
        $args

    mv upstream_qc_out/* .
    rmdir upstream_qc_out
    """

    stub:
    """
    echo '{"schema_version": "0.1.0"}' > delivery_manifest.json
    printf 'sample\\tmetric\\tvalue\\tthreshold\\trule\\n' > QC_FLAGS.tsv
    echo '{"schema_version": "0.1.0"}' > "${run_id}.execution_receipt.json"
    """
}
