#!/usr/bin/env nextflow

/*
 * FastTarget - Nextflow Pipeline
 * ===============================
 * Drug target identification pipeline
 */

nextflow.enable.dsl = 2

// Print help message
def helpMessage() {
    log.info"""
    =========================================
    FastTarget - Nextflow Pipeline v${manifest.version}
    =========================================
    
    Usage:
    nextflow run main.nf --config_file config.yml [options]
    
    Required arguments:
      --config_file         FastTarget YAML configuration (the same file fasttarget.py reads)

    Optional arguments:
      --databases_path      Databases directory (default: ../databases)
      --output_path         Output directory (default: ../organism)
      --python              Python of the fasttarget environment (default: python)
      --job_cpus, --job_memory, --job_time, --job_gpus
                            What each job asks for (default CPUs: 'cpus' in the YAML)
      --max_jobs            Jobs at the same time (slurm profile: 50)
      --structures_loci_per_job, --colabfold_loci_per_job, --blast_sequences_per_chunk,
      --microbiome_genomes_per_job
                            How the work is split (see nextflow.config)

    Profiles:
      -profile slurm        Run on SLURM, 1-CPU steps on the Nextflow node; to stay on a
                            few nodes use nextflow/slurm_launch.sh with NODES
      --queue, --gpu_queue, --exclude_nodes, --gpu_exclude_nodes, --cluster_options
                            Cluster settings (see the README)
      -profile sge          Run on SGE
      -profile pbs          Run on PBS

    Example:
      NODES=node1,node2 sbatch -w node1 nextflow/slurm_launch.sh config.yml /path/to/output \\
          --job_cpus 4 --job_memory 16.GB

    """.stripIndent()
}

// Show help message
if (params.help) {
    helpMessage()
    exit 0
}

// Validate required parameters
if (!params.config_file) {
    log.error "ERROR: --config_file is required"
    exit 1
}

// A value that starts with -- must be given with '=' (--cluster_options='--account=lab'):
// otherwise Nextflow reads it as a flag and the parameter becomes true.
['queue', 'gpu_queue', 'cluster_options', 'gpu_cluster_options', 'exclude_nodes', 'gpu_exclude_nodes'].each { name ->
    if (params[name] instanceof Boolean) {
        log.error "ERROR: --${name} needs a value; when it starts with --, write --${name}='...'"
        exit 1
    }
}

// Import workflows
include { FASTTARGET } from './workflows/fasttarget.nf'

// Main workflow
workflow {
    // Parse config file
    config_file = file(params.config_file)
    
    if (!config_file.exists()) {
        error "Configuration file not found: ${params.config_file}"
    }
    
    // Run main FastTarget workflow
    FASTTARGET(
        config_file
    )
}

workflow.onComplete {
    log.info ""
    log.info "Pipeline completed at: $workflow.complete"
    log.info "Execution status: ${ workflow.success ? 'SUCCESS' : 'FAILED' }"
    log.info "Execution duration: $workflow.duration"
    log.info ""
}
