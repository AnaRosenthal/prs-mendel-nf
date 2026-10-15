/*
    NEXTFLOW_RUN
    Runs another Nextflow pipeline as a child process on the same machine (daisy-chaining).
    Adapted from nf-cascade (https://github.com/mahesh-panchal/nf-cascade) and simplified
    for this project.

    Notes:
    - It is a native process (exec:), so it runs Groovy code, not a container.
    - Paths come in as plain strings (val), not as 'path'. With 'path', Nextflow would watch
      the folder, see that the child pipeline changes it, and invalidate the cache.
    - The child pipeline runs in a folder named after the sampleset and a hash of the samplesheet,
      so -resume works for the same input and never reuses the cache of a different one.
    - Arguments for the child pipeline (version, profile, parameters) go in ext.args.
*/

process NEXTFLOW_RUN {
    tag "${meta.id}"

    input:
    tuple val(meta), val(samplesheet)    // path of the samplesheet, as a string
    val pipeline                         // pipeline to run, e.g. 'pgscatalog/pgsc_calc'
    val cache_dir                        // base folder where the child pipeline runs

    output:
    tuple val(meta), path('results'), emit: results

    exec:
    def args = (task.ext.args ?: '').toString()

    // Folder where the child pipeline runs (it must not contain a nextflow.config).
    // The folder name includes a hash of the samplesheet content. The samplesheet holds the
    // path of the input VCF, so a new VCF gives a new folder and the child pipeline cannot
    // reuse genotypes converted from an older VCF (pgsc_calc caches them with storeDir,
    // keyed by file name only). The same VCF gives the same folder, so -resume still works.
    def sheet_bytes = file(samplesheet.toString()).text.getBytes('UTF-8')
    def sheet_hash  = java.util.UUID.nameUUIDFromBytes(sheet_bytes).toString().take(8)
    def child_dir   = file("${cache_dir}/${meta.id}_${sheet_hash}")
    child_dir.mkdirs()

    // Results of the child pipeline go to this task folder
    def results_dir = task.workDir.resolve('results')
    results_dir.mkdirs()

    // Environment of the child pipeline: NXF_* variables of the parent are not inherited
    // (e.g. NXF_WORK or NXF_OPTS would affect the child), except shared storage locations
    def nxf_passthrough = [
        'NXF_HOME', 'NXF_ASSETS', 'NXF_TEMP', 'NXF_PLUGINS_DIR', 'NXF_JAVA_HOME'
    ]
    def child_env = System.getenv()
        .findAll { name, _value -> !name.startsWith('NXF') || name in nxf_passthrough }
        .collect { name, value -> "${name}=${value}".toString() }

    def cmd = [ 'nextflow', 'run', pipeline ] +
        args.tokenize() +
        [ '-resume', '-ansi-log', 'false', '--input', samplesheet.toString(), '--outdir', results_dir.toString() ]

    // Save the exact command in the task folder, for reference and debugging
    file("${task.workDir}/nf-cmd.sh").text = cmd.join(' ')
    println "[NEXTFLOW_RUN] ${meta.id}: ${cmd.join(' ')}"

    // Run the child pipeline, show its output and wait for it to finish
    def process = cmd.execute(child_env, child_dir.toFile())
    process.waitForProcessOutput(System.out, System.err)
    def exit_code = process.exitValue()

    // Keep the log of the child pipeline next to the results
    def child_log = child_dir.resolve('.nextflow.log')
    if (child_log.exists()) {
        child_log.copyTo(task.workDir.resolve('child_pipeline.nextflow.log'))
    }

    if (exit_code != 0) {
        throw new IllegalStateException("The child pipeline ${pipeline} failed (exit code ${exit_code}). See the log in ${child_log}")
    }
}
