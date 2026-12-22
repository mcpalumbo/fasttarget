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
      --structures_loci_per_job, --blast_sequences_per_chunk, --microbiome_genomes_per_job
                            How the work is split (see nextflow.config)

    Profiles:
      -profile slurm        Run on SLURM (ColabFold jobs go to the GPU queue)
      -profile sge          Run on SGE
      -profile pbs          Run on PBS

    Example:
      nextflow run main.nf --config_file ../config.yml -profile slurm -resume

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
