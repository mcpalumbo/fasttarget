#!/usr/bin/env nextflow

/*
========================================================================================
    FastTarget Nextflow Workflow
========================================================================================
    Runs the steps of fasttarget.py as separate jobs (see modules/steps.nf).

    Which modules run, and with which options, is decided by each step from the
    validated configuration, exactly as in the standalone pipeline: every step is
    launched, and the step of a disabled module returns at once with no table.
    This workflow only says what may run at the same time:

      genome ─┬─ metabolism (4 steps), chembl, bindingdb, psortb, metadata
              ├─ structures: prepare ─ per batch of genes: download/chains/check
              │      ├─ genes needing a new model: GPU ColabFold job ─ pockets ─┐
              │      └─ the other genes: ColabFold summary and pockets ────────┴ finish
              │                                          └─ alphafill, foldseek
              ├─ core: download and cohort ─ roary, panaroo, corecruncher
              ├─ human, DEG: split proteome ─ one BLAST job per chunk ─ join ─ parse
              └─ microbiome: plan ─ one DIAMOND job per shard ─ one step per catalogue
      every table ─ merge

    Jobs that do the work ask for --job_cpus (default: 'cpus' in the YAML) and
    use them inside the job: several genes, genomes or BLAST threads at a time,
    and one ColabFold gene per GPU (--job_gpus). The steps that only plan,
    split, join or parse take 1 CPU (label 'light').
----------------------------------------------------------------------------------------
*/

nextflow.enable.dsl = 2

include {
    STEP_LIGHT as GENOME;
    STEP_LIGHT as LIGHT;
    STEP as INDEPENDENT;
    STEP as STRUCTURES_PREPARE;
    STEP as STRUCTURES_LOCUS;
    STEP_GPU as COLABFOLD_GPU;
    STEP as POCKETS;
    STEP as COLABFOLD_POCKETS;
    STEP as STRUCTURES_FINISH;
    STEP as AFTER_STRUCTURES;
    STEP as CORE_PREPARE;
    STEP as CORE_PROGRAM;
    STEP_LIGHT as BLAST_SPLIT;
    STEP as BLAST_CHUNK;
    STEP_LIGHT as BLAST_JOIN;
    STEP_LIGHT as BLAST_PARSE;
    STEP_LIGHT as MICROBIOME_PLAN;
    STEP as MICROBIOME_SHARD;
    STEP as MICROBIOME;
    MERGE
} from '../modules/steps'

// [step, item, cpus] for each tuple, plus the list of status files emitted by `after`.
def withAfter(steps, after) {
    steps.combine(after.map { files -> [files] })
}

// The status files of a process, as one list (empty when it never ran).
def statuses(process_status) {
    process_status.map { step, item, status -> status }.collect().ifEmpty([])
}

// Lines of the planned-items file `name` written by each task, with the task's status.
def planned(items, name) {
    items.map { step, item, status, txt ->
        def list = txt instanceof List ? txt : [txt]
        def found = list.find { it.name == "${name}.txt" }
        [item, status, found ? found.readLines().findAll { it.trim() } : []]
    }
}

workflow FASTTARGET {
    take:
    config_file

    main:
    def cfg = new org.yaml.snakeyaml.Yaml().load(config_file.text)
    // The run's CPUs, as fasttarget.py uses them: config 'cpus', or every core.
    int run_cpus = (cfg.cpus instanceof Integer) ? cfg.cpus : Runtime.runtime.availableProcessors()
    // What a job that does the work asks for.
    int job_cpus = (params.job_cpus ?: run_cpus) as int
    int blast_cpus = (params.blast_cpus ?: job_cpus) as int
    int shard_cpus = (params.microbiome_shard_cpus ?: job_cpus) as int
    int colabfold_cpus = (params.colabfold_cpus ?: job_cpus) as int
    int light = 1

    log.info """
    ================================================================================
    F A S T T A R G E T   P I P E L I N E
    ================================================================================
    Configuration   : ${config_file}
    Output path     : ${file(params.output_path).toAbsolutePath()}
    Databases path  : ${file(params.databases_path).toAbsolutePath()}
    CPUs per job    : ${job_cpus}
    GPUs per job    : ${params.job_gpus}
    Genes per job   : ${params.structures_loci_per_job} (ColabFold: ${params.colabfold_loci_per_job})
    BLAST chunk     : ${params.blast_sequences_per_chunk} proteins
    Microbiome shard: ${params.microbiome_genomes_per_job} genomes
    ================================================================================
    """.stripIndent()

    // ---------------------------------------------------------------- genome
    GENOME(Channel.of(['genome', null, light, []]))
    genome_done = statuses(GENOME.out.status)

    // ----------------------------------------- steps that need only the genome
    LIGHT(withAfter(Channel.of(
        ['metabolism_ptools', null, light],
        ['metabolism_sbml', null, light],
        ['metabolism_annotation', null, light],
        ['metadata', null, light]
    ), genome_done))
    INDEPENDENT(withAfter(Channel.of(
        ['metabolism_eggnog', null, job_cpus],
        ['chembl', null, job_cpus],
        ['bindingdb', null, job_cpus],
        ['psortb', null, job_cpus]
    ), genome_done))

    // ------------------------------------------------------------ structures
    STRUCTURES_PREPARE(withAfter(Channel.of(['structures_prepare', null, job_cpus]), genome_done))
    prepare_done = statuses(STRUCTURES_PREPARE.out.status)

    // Download, chains and reference check, several genes at a time in each job.
    // Each job then says which of its genes need a new ColabFold model.
    locus_batches = planned(STRUCTURES_PREPARE.out.items, 'items')
        .flatMap { item, status, loci -> loci }
        .buffer(size: params.structures_loci_per_job, remainder: true)
        .map { loci -> ['structures_locus', loci.join(','), job_cpus] }
    STRUCTURES_LOCUS(withAfter(locus_batches, prepare_done))

    // Genes that need a new model, gathered into GPU jobs, then their pockets.
    COLABFOLD_GPU(planned(STRUCTURES_LOCUS.out.items, 'gpu')
        .flatMap { item, status, loci -> loci.collect { locus -> [locus, status] } }
        .buffer(size: params.colabfold_loci_per_job, remainder: true)
        .map { pairs -> ['structures_colabfold', pairs.collect { it[0] }.join(','), colabfold_cpus,
                         pairs.collect { it[1] }.unique()] })
    POCKETS(COLABFOLD_GPU.out.status
        .map { step, item, status -> ['structures_pockets', item, job_cpus, [status]] })

    // The other genes need no GPU: ColabFold summary and pockets in the same job.
    COLABFOLD_POCKETS(planned(STRUCTURES_LOCUS.out.items, 'cpu')
        .filter { item, status, loci -> loci }
        .map { item, status, loci -> ['structures_colabfold_pockets', loci.join(','), job_cpus, [status]] })

    STRUCTURES_FINISH(withAfter(Channel.of(['structures', null, job_cpus]),
        STRUCTURES_PREPARE.out.status
            .mix(STRUCTURES_LOCUS.out.status, POCKETS.out.status, COLABFOLD_POCKETS.out.status)
            .map { step, item, status -> status }.collect()))
    structures_done = statuses(STRUCTURES_FINISH.out.status)

    // AlphaFill reuses the UniProt mapping and pockets of the structures step,
    // Foldseek searches its reference structures.
    AFTER_STRUCTURES(withAfter(Channel.of(
        ['alphafill', null, job_cpus],
        ['foldseek', null, job_cpus]
    ), structures_done))

    // ------------------------------------------------------------ core genome
    CORE_PREPARE(withAfter(Channel.of(['core_prepare', null, job_cpus]), genome_done))
    CORE_PROGRAM(withAfter(Channel.of(
        ['roary', null, job_cpus],
        ['panaroo', null, job_cpus],
        ['corecruncher', null, job_cpus]
    ), statuses(CORE_PREPARE.out.status)))

    // ------------------------------------------- human and DEG BLAST, by chunk
    BLAST_SPLIT(withAfter(Channel.of(['blast_split', 'human', light], ['blast_split', 'deg', light]), genome_done))
    BLAST_CHUNK(planned(BLAST_SPLIT.out.items, 'items')
        .flatMap { target, status, chunks -> chunks.collect { chunk -> ['blast_chunk', chunk, blast_cpus, [status]] } })

    // Join each target once all its chunks (none, when the search already exists) are done.
    chunks_by_target = BLAST_CHUNK.out.status
        .map { step, item, status -> [item.tokenize(':')[0], status] }
        .groupTuple()
    BLAST_JOIN(BLAST_SPLIT.out.status
        .map { step, target, status -> [target, status] }
        .join(chunks_by_target, remainder: true)
        .map { target, split_status, chunk_statuses ->
            ['blast_join', target, light, [split_status] + (chunk_statuses ?: [])] })
    BLAST_PARSE(BLAST_JOIN.out.status.map { step, target, status ->
        [target == 'human' ? 'human_offtarget' : 'deg', null, light, [status]] })

    // ------------------------------------------- microbiome DIAMOND, by shard
    MICROBIOME_PLAN(withAfter(Channel.of(['microbiome_plan', null, light]), genome_done))
    MICROBIOME_SHARD(planned(MICROBIOME_PLAN.out.items, 'items')
        .flatMap { item, status, shards ->
            shards.collect { shard -> ['microbiome_shard', shard, shard_cpus, [status]] } })

    shards_by_catalogue = MICROBIOME_SHARD.out.status
        .map { step, item, status -> [item.tokenize(':')[0], status] }
        .groupTuple()
    MICROBIOME(planned(MICROBIOME_PLAN.out.items, 'catalogues')
        .flatMap { item, status, catalogues -> catalogues.collect { index -> [index, status] } }
        .join(shards_by_catalogue, remainder: true)
        .filter { index, plan_status, shard_statuses -> plan_status != null }
        .map { index, plan_status, shard_statuses ->
            ['microbiome', index, job_cpus, [plan_status] + (shard_statuses ?: [])] })

    // ------------------------------------------------------------------ merge
    every_step = [
        GENOME, LIGHT, INDEPENDENT, STRUCTURES_PREPARE, STRUCTURES_LOCUS, COLABFOLD_GPU,
        POCKETS, COLABFOLD_POCKETS, STRUCTURES_FINISH, AFTER_STRUCTURES, CORE_PREPARE, CORE_PROGRAM,
        BLAST_SPLIT, BLAST_CHUNK, BLAST_JOIN, BLAST_PARSE, MICROBIOME_PLAN, MICROBIOME_SHARD, MICROBIOME
    ]
    every_result = Channel.empty()
    every_step.each { process ->
        every_result = every_result
            .mix(process.out.status.map { step, item, status -> status })
            .mix(process.out.tables.flatten())
    }
    MERGE(every_result.collect())

    emit:
    merge_log = MERGE.out.log
}
