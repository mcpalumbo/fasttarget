#!/usr/bin/env nextflow

/*
 * FastTarget steps
 * ================
 * Every process runs one step of the Python pipeline:
 *
 *     python fasttarget.py --step NAME [--item ITEM] [--after STATUS ...]
 *
 * The step is the same code main() runs in the standalone pipeline (see STEPS in
 * fasttarget.py), so the two cannot give different results. Nextflow only decides
 * what runs at the same time and with which resources: a step for each module,
 * one job per batch of genes for structures and pockets, GPU jobs for the genes
 * that need a ColabFold model, one job per shard of microbiome genomes and per
 * chunk of the proteome for BLAST. Inside a job the step works on several genes,
 * genomes or GPUs at once, with the CPUs and GPUs the job asked for.
 *
 * Each job writes, in its work directory:
 *   status_<step>_<hash>.json  the failures it recorded, and whether the steps
 *                              that depend on it must stop (passed as --after)
 *   NNN_NNN_NNN.pkl            its tables for the final merge
 *   <name>.txt                 the items it planned for the jobs that follow
 * Results themselves go to the output directory, as in the standalone pipeline.
 *
 * A step that fails records it and exits 0, so the steps that do not depend on
 * it still run; MERGE reports every failure and exits 1, as fasttarget.py does.
 */

def fasttargetCommand(step, item, after, cpus, gpus = 1) {
    def itemArg = item ? "--item '${item}'" : ''
    def afterArg = after ? "--after ${after instanceof List ? after.join(' ') : after}" : ''
    """
    ${params.python} '${params.fasttarget_dir}/fasttarget.py' \\
        --config_file '${file(params.config_file).toAbsolutePath()}' \\
        --databases_path '${file(params.databases_path).toAbsolutePath()}' \\
        --output_path '${file(params.output_path).toAbsolutePath()}' \\
        --run_dir '${params.run_dir ?: workflow.launchDir}' \\
        --tables_dir . \\
        --log_level ${params.log_level} \\
        --step ${step} ${itemArg} ${afterArg} \\
        --cpus ${cpus} \\
        --sequences_per_chunk ${params.blast_sequences_per_chunk} \\
        --genomes_per_shard ${params.microbiome_genomes_per_job} \\
        --gpus ${gpus}
    """
}

def stubStatus(step, item, index) {
    """
    echo '{"step": "${step}", "item": "${item ?: ''}", "order": -1, "failed": [], "blocking": null}' > status_${step}_${index}.json
    """
}

// A step that does the work, with --job_cpus CPUs (or the split job's own).
process STEP {
    tag { item ? "${step} ${item.length() > 40 ? item.take(37) + '...' : item}" : step }
    cpus { ncpus as int }

    input:
    tuple val(step), val(item), val(ncpus), path(after, stageAs: 'after/*')

    output:
    tuple val(step), val(item), path('status_*.json'), emit: status
    path '[0-9]*_*_*.pkl', arity: '0..*', emit: tables
    tuple val(step), val(item), path('status_*.json'), path('*.txt', arity: '0..*'), emit: items

    script:
    fasttargetCommand(step, item, after, task.cpus)

    stub:
    stubStatus(step, item, task.index)
}

// Steps that only plan, split, join or parse: 1 CPU. On a cluster they run on
// the node where Nextflow runs (label 'light'), so they take none of the jobs
// the cluster allows at the same time.
process STEP_LIGHT {
    label 'light'
    tag { item ? "${step} ${item.length() > 40 ? item.take(37) + '...' : item}" : step }
    cpus 1

    input:
    tuple val(step), val(item), val(ncpus), path(after, stageAs: 'after/*')

    output:
    tuple val(step), val(item), path('status_*.json'), emit: status
    path '[0-9]*_*_*.pkl', arity: '0..*', emit: tables
    tuple val(step), val(item), path('status_*.json'), path('*.txt', arity: '0..*'), emit: items

    script:
    fasttargetCommand(step, item, after, task.cpus)

    stub:
    stubStatus(step, item, task.index)
}

// ColabFold models for a batch of genes: the only step that needs a GPU. With
// several GPUs on the node it models that many genes at a time, one per GPU.
process STEP_GPU {
    tag { "${step} ${item}" }
    label 'gpu_process'
    cpus { ncpus as int }

    input:
    tuple val(step), val(item), val(ncpus), path(after, stageAs: 'after/*')

    output:
    tuple val(step), val(item), path('status_*.json'), emit: status
    path '[0-9]*_*_*.pkl', arity: '0..*', emit: tables
    tuple val(step), val(item), path('status_*.json'), path('*.txt', arity: '0..*'), emit: items

    script:
    fasttargetCommand(step, item, after, task.cpus, params.job_gpus)

    stub:
    stubStatus(step, item, task.index)
}

// Merge every table in the order the standalone pipeline collects them, write
// the results directory and report the failed steps (exit 1 when there are any).
process MERGE {
    tag 'merge'
    label 'light'
    errorStrategy 'terminate'
    cache false

    input:
    path(results, stageAs: 'tables/*')

    output:
    path('merge.log'), emit: log

    script:
    """
    set -o pipefail
    ${params.python} '${params.fasttarget_dir}/fasttarget.py' \\
        --config_file '${file(params.config_file).toAbsolutePath()}' \\
        --databases_path '${file(params.databases_path).toAbsolutePath()}' \\
        --output_path '${file(params.output_path).toAbsolutePath()}' \\
        --run_dir '${params.run_dir ?: workflow.launchDir}' \\
        --log_level ${params.log_level} \\
        --step merge --tables_dir tables 2>&1 | tee merge.log
    """

    stub:
    """
    touch merge.log
    """
}
