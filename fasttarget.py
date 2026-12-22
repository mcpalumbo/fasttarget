import os
import configuration
import pandas as pd
import argparse
import multiprocessing
from ftscripts import files, programs, structures, pathways, offtargets, genome, essentiality, metadata, alphafill, functional_annotations, foldseek_pocket_alignment, eggnog
from datetime import datetime
import logging
import sys
from ftscripts.logger import setup_logging
from ftscripts import logger as logger_module
import shutil

# Steps that failed during the current run.
#
# Sub-steps of a module are independent (off-target runs human, microbiome and
# Foldseek searches separately), so a failure must not abort the siblings that
# could still succeed. Instead each failure is recorded here, the run finishes
# everything it can, and the process exits non-zero at the end. Without this the
# pipeline wrote a partial table and exited 0, which is indistinguishable from
# a clean run.
_failed_steps = []


def reset_failed_steps():
    """
    Clear the recorded failures. Called at the start of each run.
    """
    _failed_steps.clear()


def failed_steps():
    """
    Names of the steps that failed during the current run.

    :return: List of step names, in the order they failed.
    """
    return list(_failed_steps)


def record_failure(step, error):
    """
    Record a failed step, log the traceback and warn on stdout.

    :param step: Human-readable name of the step that failed.
    :param error: The exception that was raised.
    """
    _failed_steps.append(step)
    if sys.exc_info()[0] is not None:
        logging.exception(f'Error in {step}: {error}')
    else:
        # Called outside an except block: there is no traceback to attach.
        logging.error(f'Error in {step}: {error}')
    print(f'ERROR: {step} failed - {error}')


def print_stylized(title, width=80):
    """
    Print a stylized title to the console.
    """
    dash_line = '-' * width
    asterisk_line = '*' * width
    print(dash_line)
    print(f'{title.center(width)}')
    print(asterisk_line)

def prepare_genome_files(config, output_path):
    """
    Prepare genome files and organism subfolders.
    :param config: Configuration object.
    :param output_path: Path to the output directory.
    """

    # Organism data
    print_stylized('GENOME')

    organism_name = config.organism['name']
    tax_id = config.organism['tax_id']
    strain_taxid = config.organism['strain_taxid']
    gbk_file = config.organism['gbk_file']
    
    print(f'Organism name: {organism_name}')
    print(f'Species Tax ID: {tax_id}')
    print(f'Strain Tax ID: {strain_taxid}')
    print(f'Genome file: {gbk_file}')

    # Create organism subfolders
    files.create_organism_subfolders(output_path, organism_name)
    logging.info(f'Organism subfolders created in {output_path}/{organism_name}')

    # Checksums of unchanged files are reused across runs (files.sha256_file).
    files.enable_hash_cache(os.path.join(output_path, organism_name, '.sha256_cache.json'))

    # Create organism genome files (gbk, gff3 and fasta)
    files_dir = os.path.join(output_path, organism_name, 'genome')
    if not os.path.exists(files_dir):
        os.makedirs(files_dir, exist_ok=True)
        logging.info(f'Genome directory created in {files_dir}')
        
    genome.ref_genome_files(gbk_file, files_dir, organism_name, container_engine=config.container_engine)

    logging.info(f'Genome files created in {output_path}/{organism_name}')

def metabolism_ptools_step(config, output_path):
    """Pathway Tools metabolism: centrality, edges and the three chokepoint tables."""
    organism_name = config.organism['name']
    if not config.metabolism_pathwaytools:
        logging.info('Metabolic analysis with Pathway Tools files not enabled')
        return []
    try:
        print_stylized('Metabolic analysis - Pathway Tools')
        print('Using Pathway Tools output files')

        logging.info('Starting metabolic analysis')

        sbml_file =  config.metabolism_pathwaytools['sbml_file']
        chokepoint_file = config.metabolism_pathwaytools['chokepoint_file']
        smarttable_file = config.metabolism_pathwaytools['smarttable_file']
        curated_ubiquitous_file = config.metabolism_pathwaytools.get('curated_ubiquitous_file', None)

        # Handle empty string or None for curated_ubiquitous_file
        if curated_ubiquitous_file == "" or curated_ubiquitous_file is None:
            curated_ubiquitous_file = None

        logging.info(f'SBML file: {sbml_file}')
        logging.info(f'Chokepoint file: {chokepoint_file}')
        logging.info(f'Smarttable file: {smarttable_file}')
        if curated_ubiquitous_file:
            logging.info(f'Curated ubiquitous file: {curated_ubiquitous_file}')
        else:
            logging.info('Curated ubiquitous file: Not provided (will use auto-generated)')

        # Parse metabolic files, make network and calculate centrality
        df_centrality, df_edges, producing_df, consuming_df, both_df = pathways.run_metabolism_ptools (output_path, organism_name, sbml_file, chokepoint_file, smarttable_file, curated_ubiquitous_file, network_settings=config.metabolism_pathwaytools.get('network_metrics'))
        logging.info('Metabolic analysis finished')
        return [df_centrality, df_edges, producing_df, consuming_df, both_df]
    except Exception as e:
        record_failure('metabolic analysis (Pathway Tools)', e)
        return []


def metabolism_sbml_step(config, output_path):
    """MetaGraphTools metabolism from an SBML model: centrality, degree and chokepoints."""
    organism_name = config.organism['name']
    if not config.metabolism_sbml:
        logging.info('Metabolic analysis with SBML file not enabled')
        return []
    try:
        print_stylized('Metabolic analysis - Custom SBML file')
        print('Using SBML file and MetaGraphTools')

        logging.info('Starting metabolic analysis')

        sbml_file =  config.metabolism_sbml['sbml_file']
        filter_file = config.metabolism_sbml.get('filter_file', None)

        # Handle empty string or None for filter_file
        if filter_file == "" or filter_file is None:
            filter_file = None

        logging.info(f'SBML file: {sbml_file}')
        if filter_file:
            logging.info(f'Filter file: {filter_file}')
        else:
            logging.info('Filter file: Not provided (will use default frequency filter)')

        # Parse metabolic files, make network and calculate centrality
        mgt_bc_df, mgt_degree_df, mgt_consumption_df, mgt_production_df = pathways.run_metabolism_sbml (output_path, organism_name, sbml_file, filter_file, container_engine=config.container_engine, network_settings=config.metabolism_sbml.get('network_metrics'))
        logging.info('Metabolic analysis from SBML with MetaGraphTools finished')
        return [mgt_bc_df, mgt_degree_df, mgt_consumption_df, mgt_production_df]
    except Exception as e:
        record_failure('metabolic analysis (SBML)', e)
        return []


def metabolism_annotation_step(config, output_path):
    """KEGG and GO annotation of the genes."""
    if not getattr(config, 'metabolism_annotation', False):
        return []
    try:
        annotation = config.metabolism_annotation
        sbml_file = annotation.get('sbml_file')
        if not sbml_file:
            for section in (config.metabolism_sbml, config.metabolism_pathwaytools):
                if section:
                    sbml_file = section.get('sbml_file')
                    break
        table = functional_annotations.annotate(
            output_path, config.organism['name'], config.organism['strain_taxid'],
            sbml_file=sbml_file, organism_code=annotation.get('kegg_organism'),
            include_slim=annotation.get('go_slim', True),
        )
        return [table]
    except Exception as error:
        record_failure('metabolic functional annotation (KEGG/GO)', error)
        return []


def metabolism_eggnog_step(config, output_path):
    """COG, KEGG and Pfam annotations from an eggNOG-mapper run."""
    if not getattr(config, 'metabolism_eggnog', False):
        return []
    try:
        settings = config.metabolism_eggnog
        logging.info(f"eggNOG-mapper annotations: {settings['annotations_file']}")
        return [eggnog.annotate(
            output_path, config.organism['name'], settings['annotations_file'],
            min_confidence=settings.get('min_confidence', 'medium'))]
    except Exception as error:
        record_failure('eggNOG-mapper annotation (COG/KEGG/Pfam)', error)
        return []


def metabolic_module(config, output_path):
    """
    Run metabolic analysis based on configuration.
    :param config: Configuration object.
    :param output_path: Path to the output directory.
    :return: List of resulting DataFrames.
    """
    return [*metabolism_ptools_step(config, output_path),
            *metabolism_sbml_step(config, output_path),
            *metabolism_annotation_step(config, output_path),
            *metabolism_eggnog_step(config, output_path)]


def structure_options(config):
    """
    The structure-stage options a configuration selects.

    Shared by structure_module (one call to structures.pipeline_structures) and
    the per-locus Nextflow steps (structures.structure_settings), so both run the
    stage with the same options.
    """
    pocket_full_mode = config.structures.get('pocket_full_mode', False) if config.structures else False
    amber_option = gpu_option = colabfold_all_models_option = False
    if config.colabfold:
        amber_option = config.colabfold.get('amber', False)
        gpu_option = config.colabfold.get('gpu', False)
        colabfold_all_models_option = config.colabfold.get('colabfold_run_all', False)
    uniparc_fallback_option = bool(config.structures.get('uniparc_fallback', False)) if config.structures else False
    return dict(resolution_cutoff=3.5,
                coverage_cutoff=40.0,
                container_engine=config.container_engine,
                full_mode=pocket_full_mode,
                amber_option=amber_option,
                gpu_option=gpu_option,
                colabfold=config.colabfold,
                colabfold_all_models=colabfold_all_models_option,
                uniparc_fallback=uniparc_fallback_option)


def structure_settings(config, cpus):
    """structures.structure_settings for this configuration."""
    return structures.structure_settings(config.organism['tax_id'], config.organism['strain_taxid'],
                                         cpus=cpus, **structure_options(config))


def structure_module(config, databases_path, output_path, cpus):
    """
    Run structure analysis based on configuration.
    :param config: Configuration object.
    :param databases_path: Path to the databases directory.
    :param output_path: Path to the output directory.
    :param cpus: Number of CPUs to use.
    :return: List of resulting DataFrames.
    """

    organism_name = config.organism['name']
    tax_id = config.organism['tax_id']
    strain_taxid = config.organism['strain_taxid']

    if not config.structures:
        logging.info('Structures analysis not enabled')
        return []
    try:
        print_stylized('STRUCTURES')
        logging.info('Starting structures analysis')
        logging.info(f'Species Tax ID: {tax_id}')
        logging.info(f'Strain Tax ID: {strain_taxid}')
        options = structure_options(config)
        for name in ('full_mode', 'amber_option', 'gpu_option', 'colabfold_all_models', 'uniparc_fallback'):
            logging.info(f'Structure option {name}: {options[name]}')

        # Run complete structure pipeline: UniProt mapping, structure download, and pocket detection
        df_structures = structures.pipeline_structures(output_path, organism_name, tax_id, strain_taxid,
                                                       cpus=cpus, **options)
        logging.info('Structures analysis finished')
        return [df_structures]
    except Exception as e:
        record_failure('structures analysis', e)
        return []


def prepare_alphafill_mapping(config, output_path, cpus):
    """Reuse the structure mapping or build only the UniProt mapping stages."""
    organism_name = config.organism['name']
    tax_id = config.organism['tax_id']
    strain_taxid = config.organism['strain_taxid']
    loci = list(dict.fromkeys(metadata.ref_gbk_locus(output_path, organism_name)))
    if not loci:
        raise ValueError('AlphaFill requires genome CDS features with locus_tag and translation')
    uniprot_dir = os.path.join(output_path, organism_name, 'structures', 'uniprot_files')
    mapping_path = os.path.join(uniprot_dir, f'uniprot_{organism_name}_id_mapping.json')
    if files.file_check(mapping_path):
        logging.info('AlphaFill reusing UniProt mapping: %s', mapping_path)
        mapping = files.json_to_dict(mapping_path)
    else:
        logging.info('Preparing UniProt mapping for AlphaFill without pocket analysis')
        structures.download_species_uniprot_data(output_path, organism_name, tax_id)
        species_file = os.path.join(uniprot_dir, f'uniprot_specie_taxid_{tax_id}_data.tsv')
        structures.parse_uniprot_species_data(species_file, tax_id, strain_taxid)
        structures.cluster_uniprot_specie(output_path, organism_name, tax_id)
        structures.create_uniprot_blast_db(output_path, organism_name, tax_id, strain_taxid)
        structures.uniprot_proteome_blast(output_path, organism_name, tax_id, strain_taxid, cpus=cpus)
        uniparc_fallback_option = bool(config.structures.get('uniparc_fallback', False)) if config.structures else False
        mapping = structures.uniprot_proteome_mapping(output_path, organism_name, tax_id, strain_taxid, uniparc_fallback=uniparc_fallback_option)
    if not isinstance(mapping, dict):
        raise ValueError(f'Invalid UniProt mapping for AlphaFill: {mapping_path}')
    genome_mapping = {gene: mapping.get(gene) for gene in loci}
    for gene, values in genome_mapping.items():
        if values is None:
            continue
        values = values if isinstance(values, list) else [values]
        if any(value is not None and not isinstance(value, str) for value in values):
            raise ValueError(f'Invalid UniProt accession value in mapping for {gene}')
    return genome_mapping


def alphafill_module(config, output_path, cpus):
    """Return only the one-row-per-locus summary for the final FastTarget table."""
    options = getattr(config, 'alphafill', False)
    if not options:
        logging.info('AlphaFill analysis not enabled')
        return []
    logging.info('Starting AlphaFill ligand annotation')
    mapping = prepare_alphafill_mapping(config, output_path, cpus)
    summary = alphafill.run_alphafill(output_path, config.organism['name'], mapping, options)
    if summary['gene'].duplicated().any():
        raise ValueError('AlphaFill summary must have exactly one row per locus_tag')
    logging.info('AlphaFill finished for %s loci; details in ligands/alphafill', len(summary))
    tables = [summary]
    settings = alphafill.validate_options(options)
    structures_dir = os.path.join(output_path, config.organism['name'], 'structures')
    if settings['pocket_overlap'] and os.path.isdir(structures_dir):
        # Optional add-on: a failure here must not discard the AlphaFill summary.
        try:
            from ftscripts import pocket_overlap
            tables.append(pocket_overlap.run_pocket_overlap(
                output_path, config.organism['name'],
                contact_cutoff=settings['pocket_contact_cutoff'],
                min_overlap=settings['pocket_min_overlap'],
                min_mapping_identity=settings['pocket_min_mapping_identity'],
                exclude_ions=settings['pocket_exclude_ions'],
                min_contact_residues=settings['pocket_min_contact_residues'],
                exclude_artifacts=settings['pocket_exclude_artifacts'],
                exclude_prosthetic=settings['pocket_exclude_prosthetic']))
        except Exception as error:
            record_failure('AlphaFill pocket overlap', error)
    return tables


def alphafill_step(config, output_path, cpus):
    """AlphaFill ligands transplanted onto the AlphaFold models, and their pocket overlap."""
    if not getattr(config, 'ligands', False):
        return []
    print_stylized('LIGANDS')
    try:
        return alphafill_module(config, output_path, cpus)
    except Exception as error:
        if getattr(config, 'alphafill', False) and config.alphafill.get('strict_errors', False):
            raise
        record_failure('AlphaFill ligand analysis', error)
        return []


def ligand_source_step(config, source, output_path, cpus, databases_path=None):
    """
    Known ligands of one source (chembl or bindingdb), one summary row per locus.

    A failure still yields a summary, with status 'error' for every locus, unless
    the source asks for strict_errors, which stops the run.
    """
    options = getattr(config, source, False) if getattr(config, 'ligands', False) else False
    if not options:
        return []
    from pathlib import Path
    import json
    from ftscripts import chembl, bindingdb
    from ftscripts.ligand_inputs import resolve_database, local_path, validate_options
    runner = {'chembl': chembl.run_chembl, 'bindingdb': bindingdb.run_bindingdb}[source]
    databases_path = Path(databases_path or Path(__file__).resolve().parent / 'databases')
    organism = config.organism['name']
    base = Path(output_path) / organism
    destination = base / 'ligands' / source
    try:
        settings = validate_options(source, options)
        database = resolve_database(source, settings.pop('database'), databases_path)
        settings.pop('enabled', None)
        settings.pop('strict_errors')
        taxonomy = local_path(config.ligands.get('taxonomy_dir') or 'ncbi_taxonomy', databases_path)
        logging.info('Starting %s with local database %s', source, database)
        result = runner(database, config.organism['tax_id'], destination,
                        proteins_fasta=base / 'genome' / f'{organism}.faa',
                        taxonomy_dir=taxonomy, threads=cpus, **settings)
        summary = result['summary']
        genes = list(dict.fromkeys(metadata.ref_gbk_locus(output_path, organism)))
        expected = ['gene', f'{source}_status', f'{source}_target_count',
                    f'{source}_compounds', f'{source}_compound_count']
        if list(summary.columns) != expected or summary['gene'].duplicated().any() or set(summary['gene']) != set(genes):
            raise ValueError(f'{source} summary must contain exactly one row per reference locus and the five summary columns')
        destination.mkdir(parents=True, exist_ok=True)
        (destination / 'pipeline_status.json').write_text(json.dumps({'status': 'completed'}) + '\n')
        return [summary]
    except Exception as error:
        record_failure(f'{source} ligand analysis', error)
        destination.mkdir(parents=True, exist_ok=True)
        (destination / 'pipeline_status.json').write_text(json.dumps({'status': 'failed', 'error': str(error)}) + '\n')
        genes = list(dict.fromkeys(metadata.ref_gbk_locus(output_path, organism)))
        summary = pd.DataFrame({'gene': genes, f'{source}_status': 'error',
                                f'{source}_target_count': pd.NA, f'{source}_compounds': pd.NA,
                                f'{source}_compound_count': pd.NA})
        for extension, separator in (('tsv', '\t'), ('csv', ',')):
            summary.to_csv(destination / f'{source}_summary.{extension}', sep=separator, index=False)
        if options.get('strict_errors', False):
            raise
        return [summary]


def ligands_module(config, output_path, cpus, databases_path=None):
    """Run independent ligand sources and retain one summary row per locus."""
    if not getattr(config, 'ligands', False):
        return []
    return [*alphafill_step(config, output_path, cpus),
            *ligand_source_step(config, 'chembl', output_path, cpus, databases_path),
            *ligand_source_step(config, 'bindingdb', output_path, cpus, databases_path)]


def core_prepare_step(config, output_path, cpus):
    """
    Download the genomes and select the cohort the core-genome programs compare.

    :return: The output path the programs run on, or None when the core analysis
        is disabled or this step failed (recorded as 'core analysis').
    """
    if not config.core:
        logging.info('Core analysis not enabled')
        return None
    organism_name = config.organism['name']
    tax_id = config.organism['tax_id']
    try:
        print_stylized('CORE ANALYSIS')

        logging.info('Starting core analysis')

        # Read accession list if provided. A named file that cannot be read, or
        # that holds no accession, stops the core analysis: downloading by tax_id
        # instead would compute the core genome from a different set of genomes
        # and turn host filtering back on, with only a line in the log to say so.
        accession_list = None
        accession_file = config.core.get('accession_file')
        if accession_file is not None and str(accession_file).strip() not in ('', 'null'):
            if not os.path.isfile(accession_file):
                raise FileNotFoundError(
                    f'core.accession_file not found: {accession_file}. Remove the option '
                    f'to download genomes by tax_id instead.')
            print(f'Reading accession list from: {accession_file}')
            with open(accession_file, 'r') as f:
                accession_list = [line.strip() for line in f if line.strip() and not line.startswith('#')]
            if not accession_list:
                raise ValueError(
                    f'core.accession_file has no accessions: {accession_file}. Remove the '
                    f'option to download genomes by tax_id instead.')
            print(f'Found {len(accession_list)} accessions to download')
            logging.info(f'Using accession list with {len(accession_list)} genomes')

        # Download complete NCBI genomes from organism tax id or accession list
        if accession_list:
            print('----- 1. Downloading specific genomes from accession list -----')
        else:
            print('----- 1. Downloading tax_id genomes from NCBI -----')
        genome.core_download_genomes_ncbi(output_path, organism_name, tax_id, accession_list=accession_list)
        genome.core_download_missing_accessions(output_path, organism_name, tax_id, accession_list=accession_list)
        logging.info('Genomes downloaded')
        genome.conservation_annotation_report(
            os.path.join(output_path, organism_name, 'conservation', f'{organism_name}_dataset', 'ncbi_dataset', 'data'),
            os.path.join(output_path, organism_name, 'conservation', 'annotation_provenance.tsv'))

        # Keep genomes with human as host. Check presence of .gff and .faa files for each strain
        print('----- 1. Selecting genomes -----')
        # If accession_list was provided, don't filter by host; otherwise filter for human host
        filter_by_host = accession_list is None or len(accession_list) == 0
        from ftscripts import dereplication
        output_path = dereplication.prepare(output_path, organism_name, config.core, cpus,
                                            filter_by_host, config.container_engine)
        logging.info('Genomes filtered')
        print('----- 1. Finished -----')
        return output_path
    except Exception as e:
        record_failure('core analysis', e)
        return None


CORE_PROGRAMS = ('roary', 'panaroo', 'corecruncher')


def core_program_step(config, program, output_path, cpus):
    """Run one core-genome program on the selected cohort and parse its table."""
    if not config.core or not config.core.get(program):
        logging.info(f'{program} not enabled')
        return []
    organism_name = config.organism['name']
    min_identity = config.core['min_identity']
    min_core_freq = config.core['min_core_freq']
    label = {'roary': 'Roary', 'panaroo': 'Panaroo', 'corecruncher': 'CoreCruncher'}[program]
    try:
        print(f'----- 2. Running {label} -----')
        logging.info(f'Starting {label} analysis')
        if program == 'panaroo':
            genome.core_genome_programs(output_path, organism_name, min_core_freq, min_identity, cpus,
                                        program_list=['panaroo'], container_engine=config.container_engine,
                                        panaroo_mode=config.core.get('panaroo_mode', 'strict'))
        else:
            genome.core_genome_programs(output_path, organism_name, min_core_freq, min_identity, cpus,
                                        program_list=[program], container_engine=config.container_engine)
        print(f'----- 2. Parsing {label} results -----')
        if program == 'roary':
            table = genome.roary_output(output_path, organism_name, core_threshold=min_core_freq/100)
        elif program == 'panaroo':
            table = genome.panaroo_output(output_path, organism_name, core_threshold=min_core_freq/100)
        else:
            table = genome.corecruncher_output(output_path, organism_name, core_threshold=min_core_freq,
                                               identity=min_identity, cpus=cpus)
        logging.info(f'{label} analysis finished')
        print('----- 2. Finished -----')
        return [table]
    except Exception as e:
        record_failure(f'{label} analysis', e)
        return []


def conservation_module(config, databases_path, output_path, cpus):
    """
    Run conservation analysis based on configuration.
    :param config: Configuration object.
    :param databases_path: Path to the databases directory.
    :param output_path: Path to the output directory.
    :param cpus: Number of CPUs to use.
    :return: List of resulting DataFrames.
    """
    selected = core_prepare_step(config, output_path, cpus)
    if selected is None:
        return []
    tables = []
    for program in CORE_PROGRAMS:
        tables.extend(core_program_step(config, program, selected, cpus))
    return tables


def human_offtarget_step(config, databases_path, output_path, cpus):
    """BLASTP against the human proteome, then its per-gene table."""
    if not config.offtarget or not config.offtarget['human']:
        logging.info('Human offtarget analysis not enabled')
        return []
    organism_name = config.organism['name']
    try:
        print_stylized('HUMAN OFFTARGET')

        human_blast_output = offtargets.human_offtarget_blast_output(output_path, organism_name)

        if not files.step_completed(human_blast_output):
            # Run blastp search
            print('-----  Blastp search -----')
            offtargets.human_offtarget_blast(databases_path, output_path, organism_name, cpus)
            logging.info('Human offtarget blast search finished')
        else:
            logging.info('Blast with human already done')
            print('Blast output file found')
            print(human_blast_output)

        # Parse results
        df_human = offtargets.human_offtarget_parse(output_path, organism_name)
        logging.info('Human offtarget analysis finished')
        print('----- Finished -----')
        return [df_human]
    except Exception as e:
        record_failure('human offtarget analysis', e)
        return []


def microbiome_catalogue_name(catalogue):
    return catalogue.get('name') if isinstance(catalogue, dict) else catalogue


def microbiome_catalogue_step(config, databases_path, output_path, cpus, index):
    """
    DIAMOND search of one microbiome catalogue, its per-gene tables and, for the
    human gut, the Silva core and prevalence panels.

    Each catalogue on its own: the searches do not depend on each other, so a
    failed one must not skip the catalogues after it.
    """
    organism_name = config.organism['name']
    catalogue = config.offtarget["microbiome_catalogues"][index]
    tables = []
    try:
        catalogue_name = catalogue['name']
        identity_filter = float(catalogue['identity_filter'])
        coverage_filter = float(catalogue['coverage_filter'])
        threads_per_genome = config.offtarget.get('microbiome_threads_per_genome', 4)
        print(f"----- {catalogue_name}: DIAMOND search -----")
        offtargets.microbiome_offtarget_blast_species(
            databases_path,
            output_path,
            organism_name,
            catalogue_name,
            identity_filter,
            coverage_filter,
            cpus,
            threads_per_genome,
        )
        logging.info(
            "%s microbiome search finished with identity=%s and coverage=%s",
            catalogue_name,
            identity_filter,
            coverage_filter,
        )
        result_tables = offtargets.microbiome_species_parse(
            databases_path,
            output_path,
            organism_name,
            catalogue_name,
            identity_filter,
            coverage_filter,
            export_taxonomy_details=True,
        )
        tables.extend(result_tables)
        if catalogue_name == "human-gut":
            try:
                tables.append(offtargets.microbiome_silva_core_parse(
                    databases_path, output_path, organism_name,
                ))
            except Exception as error:
                record_failure('Silva core annotation', error)
            try:
                tables.append(offtargets.microbiome_silva_prevalence_parse(
                    databases_path, output_path, organism_name,
                ))
            except Exception as error:
                record_failure('Silva prevalence annotation', error)
    except Exception as error:
        record_failure(f'{microbiome_catalogue_name(catalogue)} microbiome offtarget analysis', error)
    return tables


def microbiome_offtarget_step(config, databases_path, output_path, cpus):
    """Every configured microbiome catalogue, in order."""
    if not config.offtarget or not config.offtarget['microbiome']:
        logging.info('Microbiome offtarget analysis not enabled')
        return []
    tables = []
    try:
        print_stylized('MICROBIOME OFFTARGET')
        for index in range(len(config.offtarget["microbiome_catalogues"])):
            tables.extend(microbiome_catalogue_step(config, databases_path, output_path, cpus, index))
        logging.info('Microbiome offtarget analysis finished')
        print('----- Finished -----')
    except Exception as e:
        record_failure('microbiome offtarget analysis', e)
    return tables


def foldseek_offtarget_step(config, databases_path, output_path, cpus):
    """Foldseek search of the reference structures (and ColabFold models) against human structures."""
    if not (config.offtarget and config.structures and config.offtarget['foldseek_human']):
        logging.info('Foldseek human offtarget analysis not enabled')
        return []
    organism_name = config.organism['name']
    tables = []
    try:
        # config.structures only says structures were requested, not that
        # they were produced. Searching an empty or partial structure set
        # yields output that looks successful while silently covering
        # fewer genes, so require real reference structures first.
        reference_structures = structures.get_all_reference_structures(
            output_path, organism_name, path_mode=True
        )
        available = {
            locus_tag: path for locus_tag, path in (reference_structures or {}).items() if path
        }
        total_loci = len(reference_structures or {})

        if not available:
            skipped = (
                'Foldseek human offtarget skipped: the structures module left no '
                'reference structures to search.'
            )
            record_failure(
                'Foldseek human offtarget analysis (no reference structures)',
                RuntimeError(skipped),
            )
            return []
        if len(available) < total_loci:
            # Partial coverage is legitimate (a gene may have no structure at
            # all), but it must be visible rather than inferred from counts.
            # print only: stdout is captured into the log, so a paired
            # logging call would record the same line twice and echo it to
            # the terminal a second time.
            print(
                f'WARNING: Foldseek will cover {len(available)} of {total_loci} genes; '
                f'{total_loci - len(available)} have no reference structure.'
            )

        print_stylized('FOLDSEEK HUMAN OFFTARGET')

        # Run foldseek against human structures
        foldseek_mapping = offtargets.run_foldseek_human_structures (databases_path, output_path, organism_name, container_engine=config.container_engine)
        logging.info('Foldseek human offtarget search finished')

        # Parse results
        results_foldseek_dict = offtargets.foldseek_human_parser (output_path, organism_name, foldseek_mapping)
        mapped_dict_foldseek = offtargets.merge_foldseek_data (output_path, organism_name)
        final_foldseek_df = offtargets.final_foldseek_structure_table (output_path, organism_name, mapped_dict_foldseek)
        tables.append(final_foldseek_df)

        if config.colabfold and config.colabfold.get('colabfold_run_all', False):
            foldseek_colab_mapping = offtargets.run_foldseek_human_colabfold_structures(
                databases_path,
                output_path,
                organism_name,
                container_engine=config.container_engine
            )
            logging.info('Foldseek human offtarget search for ColabFold structures finished')

            results_foldseek_colab_dict = offtargets.foldseek_human_colabfold_parser(
                output_path,
                organism_name,
                foldseek_colab_mapping
            )
            mapped_dict_foldseek_colab = offtargets.merge_foldseek_colabfold_data(
                output_path,
                organism_name
            )
            final_foldseek_colab_df = offtargets.final_foldseek_colabfold_structure_table(
                output_path,
                organism_name,
                mapped_dict_foldseek_colab
            )
            tables.append(final_foldseek_colab_df)

        # Compare pocket residues after all enabled Foldseek searches
        # have written their residue-level alignments.
        try:
            organism_dir = os.path.join(output_path, organism_name)
            foldseek_pocket_alignment.screen_to_tsv(
                organism_dir,
                os.path.join(databases_path, 'human_structures'),
                os.path.join(organism_dir, 'offtarget', 'pocket_human_alignment.tsv'),
            )
        except Exception as error:
            record_failure('Foldseek pocket-human alignment screen', error)

        logging.info('Foldseek human offtarget analysis finished')
        print('----- Finished -----')
    except Exception as e:
        record_failure('Foldseek human offtarget analysis', e)
    return tables


def offtarget_module(config, databases_path, output_path, cpus):
    """
    Run offtarget analysis based on configuration.
    :param config: Configuration object.
    :param databases_path: Path to the databases directory.
    :param output_path: Path to the output directory.
    :param cpus: Number of CPUs to use.
    :return: List of resulting DataFrames.
    """
    if not config.offtarget:
        logging.info('Offtarget analysis not enabled')
        return []
    tables = []
    try:
        tables.extend(human_offtarget_step(config, databases_path, output_path, cpus))
        tables.extend(microbiome_offtarget_step(config, databases_path, output_path, cpus))
        tables.extend(foldseek_offtarget_step(config, databases_path, output_path, cpus))
    except Exception as e:
        record_failure('offtarget analysis', e)
    return tables


def essentiality_module(config, databases_path, output_path, cpus):
    """
    Run essentiality analysis based on configuration.
    :param config: Configuration object.
    :param databases_path: Path to the databases directory.
    :param output_path: Path to the output directory.
    :param cpus: Number of CPUs to use.
    :return: List of resulting DataFrames.
    """

    module_tables = []
    organism_name = config.organism['name']

    # Run ESSENTIALITY
    if config.deg:
        essentiality_path = os.path.join(output_path, organism_name, 'essentiality')
        try:
            print_stylized('ESSENTIALITY')

            deg_blast_output = os.path.join(essentiality_path, 'deg_blast.tsv')
            
            if not files.step_completed(deg_blast_output):
                # Run blastp search
                print('----- Blastp search -----')
                essentiality.essential_deg_blast(databases_path, output_path, organism_name, cpus)
                logging.info('DEG blast search finished')
            else:
                logging.info('Blast with DEG already done')
                print('Blast output file found')
                print(deg_blast_output)      

            # Parse results
            deg_identity_filter = config.deg['deg_identity_filter']
            deg_coverage_filter = config.deg['deg_coverage_filter']
            logging.info(f'DEG identity filter: {deg_identity_filter}')
            logging.info(f'DEG coverage filter: {deg_coverage_filter}')
            df_deg = essentiality.deg_parse(output_path, organism_name, deg_identity_filter, deg_coverage_filter)
            module_tables.append(df_deg)
            logging.info('DEG analysis finished')
            print('----- Finished -----')

        except Exception as e:
            record_failure('essentiality analysis', e)
    else:
        logging.info('Essentiality analysis not enabled')
    
    return module_tables

def localization_module(config, output_path):
    """
    Run localization analysis based on configuration.
    :param config: Configuration object.
    :param output_path: Path to the output directory.
    :return: List of resulting DataFrames.
    """

    module_tables = []
    organism_name = config.organism['name']
    # Run LOCALIZATION
    if config.psortb:
        try:
            print_stylized('LOCALIZATION')

            gram_type = config.psortb['gram_type']
            logging.info(f'Gram type: {gram_type}')
            
            #Run psortb
            print('----- Running psort -----')
            df_psort = genome.localization_prediction(output_path, organism_name, gram_type, container_engine=config.container_engine)
            module_tables.append(df_psort)
            logging.info('Psortb analysis finished')
            print('----- Finished -----')
        except Exception as e:
            record_failure('localization analysis', e)
    else:
        logging.info('Localization analysis not enabled')
    
    return module_tables

def metadata_loading(config, output_path):
    """
    Load metadata tables based on configuration.
    :param config: Configuration object.
    :param output_path: Path to the output directory.
    :return: List of resulting DataFrames.
    """

    module_tables = []
    organism_name = config.organism['name']

    # Load METADATA
    if config.metadata:
        try:
            print_stylized('METADATA')
            for table in config.metadata['meta_tables']:
                # Each table on its own: one badly formatted table must not drop the others.
                try:
                    print(f'----- Loading metadata table: {table} -----')
                    shutil.copy(table, os.path.join(output_path, organism_name, 'metadata'))
                    with open(table, 'r') as file:
                        first_line = file.readline()
                        if '\t' in first_line:
                            sep = '\t'
                        elif ',' in first_line:
                            sep = ','
                        elif ';' in first_line:
                            sep = ';'
                        else:
                            raise ValueError('Invalid file format. Only CSV and TSV metadata files are supported.')

                    df_meta = pd.read_csv(table, header=0, sep=sep)
                    module_tables.append(df_meta)
                    logging.info(f'Metadata table {table} loaded')
                    print('----- Finished -----')
                except Exception as e:
                    record_failure(f'metadata table {table}', e)
        except Exception as e:
            record_failure('metadata analysis', e)
    else:
        logging.info('Metadata analysis not enabled')
    
    return module_tables

def _readable_compound_codes(df):
    """
    Write the sodium CCD code NA as Na in the AlphaFill compound lists.

    NA is the Chemical Component Dictionary code for sodium, but pandas and R read a
    cell holding only "NA" as a missing value, so a protein whose only ligand is
    sodium looked like it had none (tables_for_TP, which re-reads the table, lost
    it). Only whole ';'-separated tokens are changed.
    """
    for column in df.columns:
        # No dtype guard: pandas 3 gives string columns a str dtype rather than object,
        # and the check below already skips anything that is not a string.
        if column.startswith('alphafill_') and column.endswith('_compounds'):
            df[column] = df[column].map(
                lambda value: ';'.join('Na' if token == 'NA' else token for token in value.split(';'))
                if isinstance(value, str) else value)
    return df


def _check_results_table(results, reference_genes):
    """
    Verify the contract of the merged table before it is written.

    One row per annotated gene is what every consumer assumes, the per-column
    Target Pathogen tables included. Checking it here turns a silent corruption
    into a named failure, and costs one comparison.

    :param results: Merged results table.
    :param reference_genes: Gene list from the annotation, or empty when absent.
    """
    if not reference_genes:
        return

    duplicated = sorted(results.loc[results['gene'].duplicated(), 'gene'].unique())
    if duplicated:
        record_failure(
            'results table integrity (duplicated genes)',
            ValueError(f'{len(duplicated)} gene(s) appear more than once, e.g. {duplicated[:5]}'),
        )

    missing = [gene for gene in reference_genes if gene not in set(results['gene'])]
    if missing:
        record_failure(
            'results table integrity (missing genes)',
            ValueError(f'{len(missing)} annotated gene(s) are absent, e.g. {missing[:5]}'),
        )

    collided = [name for name in results.columns if name.endswith(('_x', '_y'))]
    if collided:
        record_failure(
            'results table integrity (renamed columns)',
            ValueError(f'{collided} were renamed by a join, so their meaning is unclear'),
        )


def _consistent_module_tables(tables):
    """
    Make module tables safe to left-join: one row per gene, no column reused.

    Every join in the merge is a left join on 'gene', so a module table carrying
    a gene twice multiplies that gene's rows and the output stops having one row
    per gene. A column name already supplied by an earlier table is worse than a
    conflict: pandas renames both to <name>_x and <name>_y, so neither matches
    the name the module documented and no error is raised.

    Both are module defects rather than user error, so they are reported as
    failed steps, which makes the run exit non-zero, and the offending data is
    dropped so the table keeps its contract.

    :param tables: Module tables, without the reference anchor.
    :return: The tables with duplicate genes and reused columns removed.
    """
    checked = []
    claimed = {}

    for position, table in enumerate(tables):
        if table is None or 'gene' not in getattr(table, 'columns', []):
            checked.append(table)
            continue

        table = table.copy()

        duplicated = table['gene'].duplicated(keep=False)
        if duplicated.any():
            repeated = sorted(table.loc[duplicated, 'gene'].unique())
            columns = [name for name in table.columns if name != 'gene']
            record_failure(
                f'results merge (module table {position + 1} with columns {columns} '
                f'repeats {len(repeated)} gene(s))',
                ValueError(
                    f'{len(repeated)} gene(s) appear more than once, e.g. {repeated[:5]}; '
                    f'keeping the first row of each'
                ),
            )
            table = table.drop_duplicates(subset='gene', keep='first')

        reused = [name for name in table.columns if name != 'gene' and name in claimed]
        if reused:
            record_failure(
                f'results merge (column(s) {reused} supplied twice)',
                ValueError(
                    f'{reused} already came from an earlier module table; dropping the '
                    f'later copy so the column keeps its documented meaning'
                ),
            )
            table = table.drop(columns=reused)

        for name in table.columns:
            if name != 'gene':
                claimed[name] = position
        checked.append(table)

    return checked


def merge_final_tables(config, output_path, tables):
    """
    Merge final result tables and save to output.
    :param config: Configuration object.
    :param output_path: Path to the output directory.
    :param tables: List of DataFrames to merge.
    :return: Combined DataFrame with results.
    """

    organism_name = config.organism['name']

    tables = [table for table in tables if table is not None]

    # Anchor every merge on the reference gene list from the annotation.
    #
    # Without the anchor the gene set of the output is whichever module's table
    # comes first, and because every join below is a left join, a gene that module
    # dropped disappears from every other module's columns too. The annotated CDS
    # set is the only correct anchor: it is the user's own gene list, so the output
    # always has exactly one row per gene.
    reference_genes = list(dict.fromkeys(metadata.ref_gbk_locus(output_path, organism_name)))

    if reference_genes:
        for table in tables:
            if 'gene' not in getattr(table, 'columns', []):
                continue
            unknown = set(table['gene']) - set(reference_genes)
            if unknown:
                # Not fatal, but it means a module emitted genes the annotation
                # does not contain; those rows are dropped by the join below.
                logging.warning(
                    f'{len(unknown)} gene(s) in a module table are absent from the '
                    f'reference annotation and will be dropped, e.g. '
                    f'{sorted(unknown)[:5]}'
                )
        tables = [pd.DataFrame({'gene': reference_genes}), *tables]
        tables = [tables[0], *_consistent_module_tables(tables[1:])]
    else:
        logging.error(
            'No reference genes found in the annotation; falling back to merging on '
            'the first module table, whose gene set may be incomplete.'
        )

    # Merge dfs
    print_stylized('RESULTS')
    current_date = datetime.now().strftime('%Y-%m-%d-%H-%M')
    results_path = os.path.join(output_path, organism_name, f'{organism_name}_results_{current_date}')
    results_table_path = os.path.join(results_path, f'{organism_name}_results_table.tsv')

    if not os.path.exists(results_path):
        os.makedirs(results_path, exist_ok=True)
        logging.info(f'Results directory created in {results_path}')
    

    # The anchor is not a result: a run where every module failed must not look
    # like a successful run that produced a gene list.
    module_table_count = len(tables) - (1 if reference_genes else 0)

    if module_table_count == 0:
        logging.error('----- Error: No module produced a results table. -----')
        print('ERROR: no module produced a results table; nothing to merge.')
        results = None
    elif len(tables) > 1:
        combined_df = tables[0]
        for df in tables[1:]:
            if df is not None:
                combined_df = pd.merge(combined_df, df, on='gene', how='left')
        
        # Add gene_name and product information
        combined_df = metadata.add_gene_product_info(combined_df, output_path, organism_name)

        _check_results_table(combined_df, reference_genes)

        combined_df = _readable_compound_codes(combined_df)
        combined_df.to_csv(results_table_path, sep='\t', index=False)
        
        print(f'Final FastTarget results saved in {results_table_path}.')
        logging.info(f'Final FastTarget results saved.')
        
        results = combined_df

        # Create metadata tables for Target Pathogen
        print('\n')
        print('Creating metadata tables for Target Pathogen')
        metadata.tables_for_TP(organism_name, results_path)
        logging.info('Tables for Target Pathogen created')

    elif len(tables) == 1:
        tables[0] = _readable_compound_codes(metadata.add_gene_product_info(tables[0], output_path, organism_name))
        tables[0].to_csv(results_table_path, sep='\t', index=False)
        print(f'Final FastTarget results saved in {results_table_path}.')
        logging.info(f'Final FastTarget results saved.')
        results = tables[0]

        # Create metadata tables for Target Pathogen
        print('\n')
        print('Creating metadata tables for Target Pathogen')
        metadata.tables_for_TP(organism_name, results_path)
        logging.info('Tables for Target Pathogen created')
    else:
        logging.error('----- Error: No final DataFrame data. -----')
        results = None
    
    return results

def summarize_column(name, values):
    """
    One line describing what a results column contains.

    :param name: Column name.
    :param values: Column as a pandas Series.
    :return: Summary string, or None for a column not worth reporting.
    """
    present = values.dropna()
    if present.empty:
        return f'{name}: no values'

    as_text = present.astype(str).str.lower()
    if as_text.isin(['true', 'false']).all():
        return f'{name}: {int(as_text.eq("true").sum())} of {len(values)} genes'

    numeric = pd.to_numeric(present, errors='coerce').dropna()
    if len(numeric) == len(present) and not numeric.empty:
        non_zero = int((numeric != 0).sum())
        # Non-zero, not "with a value": a measured zero is a value. Saying "with a
        # value" here reads as "the rest are blank", which for a column of real zeros
        # (no off-target hits, no core species) is the opposite of what it means.
        return (
            f'{name}: {non_zero} of {len(values)} genes with a non-zero value, '
            f'min {numeric.min():g}, median {numeric.median():g}, max {numeric.max():g}'
        )

    distinct = present.nunique()
    longest = int(present.astype(str).str.len().max())
    # Value counts are only readable for short labels. Some columns hold
    # semicolon-separated species lists hundreds of characters long, which would
    # take over the summary.
    if distinct <= 6 and longest <= 30:
        counts = present.value_counts()
        rendered = ', '.join(
            f'{value if str(value).strip() else "(blank)"} {count}'
            for value, count in counts.items()
        )
        return f'{name}: {rendered}'
    return f'{name}: {len(present)} of {len(values)} genes, {distinct} distinct values'


def print_run_summary(config, results):
    """
    Report what the run produced, in one block at the end of the log.

    The per-module lines of a run are hundreds of lines apart, so whether a
    module ran, was skipped or failed, and what it found, could only be
    established by reading the whole log. This reads the merged results table, so
    it reports what actually reached the output rather than what each step
    believed it had done.

    :param config: Configuration object.
    :param results: Merged results table, or None when there is none.
    """

    # The step names come from the record_failure() call sites, so they are matched
    # explicitly. Deriving them from the module label does not work: the step for
    # 'metabolism (Pathway Tools)' is named 'metabolic analysis (Pathway Tools)',
    # which does not contain the word the label would supply.
    modules = [
        ('metabolism (Pathway Tools)', bool(config.metabolism_pathwaytools),
         ('metabolic analysis (pathway tools)', 'metabolic module')),
        ('metabolism (SBML)', bool(config.metabolism_sbml),
         ('metabolic analysis (sbml)',)),
        ('structures', bool(config.structures),
         ('structures analysis', 'structure module')),
        ('ligands', bool(config.ligands and config.ligands.get('enabled')),
         ('ligand analysis', 'ligands module', 'alphafill')),
        ('core genome', bool(config.core),
         ('core analysis', 'roary analysis', 'panaroo analysis', 'corecruncher analysis', 'conservation module')),
        ('offtarget', bool(config.offtarget),
         ('offtarget', 'foldseek', 'silva', 'microbiome')),
        ('essentiality (DEG)', bool(config.deg),
         ('essentiality',)),
        ('localization (PSORTb)', bool(config.psortb),
         ('localization',)),
        ('metadata', bool(config.metadata),
         ('metadata',)),
    ]

    errors = failed_steps()

    print('')
    print('=' * 80)
    print('RUN SUMMARY'.center(80))
    print('=' * 80)
    print(f'Organism: {config.organism["name"]} '
          f'(species taxid {config.organism["tax_id"]}, strain taxid {config.organism["strain_taxid"]})')

    log_path = logger_module.log_file_path()
    if log_path:
        print(f'Log file: {log_path}')

    print('')
    print('Modules:')
    matched_steps = set()
    for label, enabled, keywords in modules:
        if not enabled:
            status = 'not enabled'
        else:
            failed = [
                step for step in errors
                if any(keyword in step.lower() for keyword in keywords)
            ]
            matched_steps.update(failed)
            if failed:
                status = 'FAILED: ' + '; '.join(failed)
            else:
                status = 'ok'
        print(f'  {label:<28} {status}')

    # A failure whose name matches no module must still be reported, rather than
    # being counted only in the total below.
    unmatched = [step for step in errors if step not in matched_steps]
    for step in unmatched:
        print(f'  {"(other)":<28} FAILED: {step}')

    if results is None:
        print('')
        print('No results table was produced.')
    else:
        print('')
        print(f'Results: {len(results)} genes, {len(results.columns)} columns')
        skip = {'gene', 'gene_name', 'product'}
        for name in results.columns:
            if name in skip:
                continue
            line = summarize_column(name, results[name])
            if line:
                print(f'  {line}')

    if errors:
        print('')
        print(f'Failed steps ({len(errors)}):')
        for step in errors:
            print(f'  - {step}')

    print('=' * 80)


def main(config, databases_path, output_path):
    """
    Main function to run FastTarget.
    
    :param config: Configuration object.
    :param databases_path: Path to the databases directory.
    :param output_path: Path to the output directory.

    :return: DataFrame with the results.
    """
    results = None

    # Prepare genome files
    prepare_genome_files(config, output_path)
    
    # Number of CPUS
    if isinstance(config.cpus, int):
        cpus = config.cpus
    else:
        cpus = multiprocessing.cpu_count()

    logging.info(f'CPUS: {cpus}')

    tables = []

    reset_failed_steps()

    # Run metabolic module
    try:
        logging.info('Starting metabolic module')
        metabolic_tables = metabolic_module(config, output_path)
        if metabolic_tables:
            tables.extend(metabolic_tables)
            logging.info(f'Metabolic module completed - {len(metabolic_tables)} table(s) generated')
        else:
            logging.info('Metabolic module completed - no tables generated')
    except Exception as e:
        record_failure('metabolic module', e)

    # Run structure module
    try:
        logging.info('Starting structure module')
        structure_tables = structure_module(config, databases_path, output_path, cpus)
        if structure_tables:
            tables.extend(structure_tables)
            logging.info(f'Structure module completed - {len(structure_tables)} table(s) generated')
        else:
            logging.info('Structure module completed - no tables generated')
    except Exception as e:
        record_failure('structure module', e)

    # Ligands can run on its own, or reuse the mapping made by structures.
    try:
        ligand_tables = ligands_module(config, output_path, cpus, databases_path=databases_path)
        tables.extend(ligand_tables)
    except Exception as e:
        if any(getattr(config, source, False) and getattr(config, source).get('strict_errors', False)
               for source in ('alphafill', 'chembl', 'bindingdb')):
            raise
        record_failure('ligands module', e)

    # Run conservation module
    try:
        logging.info('Starting conservation module')
        conservation_tables = conservation_module(config, databases_path, output_path, cpus)
        if conservation_tables:
            tables.extend(conservation_tables)
            logging.info(f'Conservation module completed - {len(conservation_tables)} table(s) generated')
        else:
            logging.info('Conservation module completed - no tables generated')
    except Exception as e:
        record_failure('conservation module', e)

    # Run offtarget module
    try:
        logging.info('Starting offtarget module')
        offtarget_tables = offtarget_module(config, databases_path, output_path, cpus)
        if offtarget_tables:
            tables.extend(offtarget_tables)
            logging.info(f'Offtarget module completed - {len(offtarget_tables)} table(s) generated')
        else:
            logging.info('Offtarget module completed - no tables generated')
    except Exception as e:
        record_failure('offtarget module', e)

    # Run essentiality module
    try:
        logging.info('Starting essentiality module')
        essentiality_tables = essentiality_module(config, databases_path, output_path, cpus)
        if essentiality_tables:
            tables.extend(essentiality_tables)
            logging.info(f'Essentiality module completed - {len(essentiality_tables)} table(s) generated')
        else:
            logging.info('Essentiality module completed - no tables generated')
    except Exception as e:
        record_failure('essentiality module', e)

    # Run localization module
    try:
        logging.info('Starting localization module')
        localization_tables = localization_module(config, output_path)
        if localization_tables:
            tables.extend(localization_tables)
            logging.info(f'Localization module completed - {len(localization_tables)} table(s) generated')
        else:
            logging.info('Localization module completed - no tables generated')
    except Exception as e:
        record_failure('localization module', e)

    # Load metadata
    try:
        logging.info('Starting metadata loading')
        metadata_tables = metadata_loading(config, output_path)
        if metadata_tables:
            tables.extend(metadata_tables)
            logging.info(f'Metadata loading completed - {len(metadata_tables)} table(s) loaded')
        else:
            logging.info('Metadata loading completed - no tables loaded')
    except Exception as e:
        record_failure('metadata loading', e)

    # Merge final tables
    return finish_run(config, output_path, tables, failed_steps())


# ---------------------------------------------------------------------------
# Steps: the units the Nextflow pipeline schedules on its own
#
# main() runs every module in one process, one after another. The Nextflow
# pipeline runs the same work as separate jobs, so independent steps run at the
# same time and the slow ones are split: one job per batch of genes for
# structures and pockets, one per GPU model for ColabFold, one per shard of
# microbiome genomes and one per chunk of the proteome for BLAST. Every job calls
# `fasttarget.py --step NAME`, which runs the functions main() runs, so the two
# entry points cannot drift apart.
#
# A step writes its tables (pickled, so the merge sees exactly the DataFrames
# main() would have merged) and a status file with the failures it recorded. The
# merge step reads them all and finishes the run as main() does.

STEP_ORDER = [
    'metabolism_ptools', 'metabolism_sbml', 'metabolism_annotation', 'metabolism_eggnog',
    'structures', 'alphafill', 'chembl', 'bindingdb',
    'roary', 'panaroo', 'corecruncher',
    'human_offtarget', 'microbiome', 'foldseek',
    'deg', 'psortb', 'metadata',
]
"""Order of the tables in the final merge: the order main() collects them in."""

BLAST_TARGETS = {
    # target: (failure name, output path, search function)
    'human': ('human offtarget analysis', offtargets.human_offtarget_blast_output,
              offtargets.human_offtarget_blast),
    'deg': ('essentiality analysis', essentiality.deg_blast_output, essentiality.essential_deg_blast),
}


class StepContext:
    """What every step needs: the validated configuration, the paths and its CPUs."""

    def __init__(self, config, databases_path, output_path, cpus, sequences_per_chunk=500,
                 genomes_per_shard=250, gpus=1):
        self.config = config
        self.databases_path = databases_path
        self.output_path = output_path
        self.cpus = cpus
        self.sequences_per_chunk = sequences_per_chunk
        self.genomes_per_shard = genomes_per_shard
        self.gpus = max(1, int(gpus or 1))
        self.organism = config.organism['name']


class StepResult:
    """Tables for the merge, items for the jobs that follow, and whether later steps must stop."""

    def __init__(self, tables=None, items=None, blocking_failure=None):
        self.tables = tables or []
        self.items = items or {}
        self.blocking_failure = blocking_failure


def _loci(item):
    return [locus for locus in (item or '').split(',') if locus]


def _blocking(name, function):
    """Run a step whose failure must stop the steps that depend on it, recording it as name."""
    before = len(_failed_steps)
    try:
        result = function()
    except Exception as error:
        record_failure(name, error)
        result = StepResult()
    if len(_failed_steps) > before:
        result.blocking_failure = name
    return result


def _structures_prepare(ctx, item):
    if not ctx.config.structures:
        return StepResult(items={'items': []})
    def run():
        print_stylized('STRUCTURES')
        settings = structure_settings(ctx.config, ctx.cpus)
        return StepResult(items={'items': structures.structures_prepare(ctx.output_path, ctx.organism, settings)})
    return _blocking('structures analysis', run)


def _in_parallel(function, loci, workers):
    """
    Apply function to every gene, with up to `workers` genes at a time.

    A job that gets a whole node works on many genes at once instead of one after
    another: downloads wait on the network and each pocket search runs its own
    container. Every gene has its own folder, so the genes do not share files.

    :return: The results, in the order of loci.
    """
    from concurrent.futures import ThreadPoolExecutor
    workers = max(1, min(int(workers), len(loci)))
    if workers == 1:
        return [function(locus) for locus in loci]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(function, loci))


def _structures_locus(ctx, item):
    """
    Download, chains and reference check for a batch of genes, then which of them
    need a new ColabFold model (gpu.txt) and which can go on to pockets (cpu.txt).
    """
    def run():
        settings = structure_settings(ctx.config, ctx.cpus)
        loci = _loci(item)
        strain_map = structures.structures_strain_mapping(ctx.output_path, ctx.organism, settings)
        changed = _in_parallel(
            lambda locus: structures.structures_locus(ctx.output_path, ctx.organism, locus, settings, strain_map),
            loci, ctx.cpus)
        print(f'Reference re-selected for {sum(changed)} genes')
        pending = [locus for locus in loci
                   if structures.colabfold_pending(ctx.output_path, ctx.organism, locus, settings)]
        return StepResult(items={'gpu': pending, 'cpu': [locus for locus in loci if locus not in pending]})
    return _blocking('structures analysis', run)


def _colabfold_loci(ctx, loci, settings):
    """
    ColabFold for each gene, one gene per GPU of the job at a time.

    With ctx.gpus GPUs, that many workers each take the next gene and run it on
    their own device (programs.use_gpu).
    """
    if not settings['colabfold'] or not loci:
        return
    import queue
    import threading
    mapping = structures.structures_uniprot_mapping(ctx.output_path, ctx.organism)
    todo = queue.Queue()
    for locus in loci:
        todo.put(locus)
    devices = list(range(ctx.gpus)) if ctx.gpus > 1 else [None]
    errors = []

    def worker(device):
        with programs.use_gpu(device):
            while True:
                try:
                    locus = todo.get_nowait()
                except queue.Empty:
                    return
                try:
                    structures.structures_colabfold_locus(ctx.output_path, ctx.organism, locus, settings, mapping)
                except Exception as error:
                    errors.append(error)

    threads = [threading.Thread(target=worker, args=(device,)) for device in devices[:len(loci)]]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    if errors:
        raise errors[0]


def _structures_colabfold(ctx, item):
    """New ColabFold models for a batch of genes: the GPU job."""
    def run():
        _colabfold_loci(ctx, _loci(item), structure_settings(ctx.config, ctx.cpus))
        return StepResult()
    return _blocking('structures analysis', run)


def _pockets_loci(ctx, loci, settings):
    """FPocket and P2Rank for each gene, several genes at a time with 2 P2Rank threads each."""
    workers = max(1, ctx.cpus // 2)
    threads = max(1, ctx.cpus // max(1, min(workers, len(loci) or 1)))
    _in_parallel(lambda locus: structures.structures_pockets_locus(
        ctx.output_path, ctx.organism, locus, settings, threads), loci, workers)


def _structures_pockets(ctx, item):
    """Pockets for genes whose ColabFold models are done."""
    def run():
        _pockets_loci(ctx, _loci(item), structure_settings(ctx.config, ctx.cpus))
        return StepResult()
    return _blocking('structures analysis', run)


def _structures_colabfold_pockets(ctx, item):
    """
    For genes that need no new model: the ColabFold step (it records an existing
    model in the summary, when there is one), then pockets, in one job.
    """
    def run():
        settings = structure_settings(ctx.config, ctx.cpus)
        loci = _loci(item)
        if settings['colabfold']:
            mapping = structures.structures_uniprot_mapping(ctx.output_path, ctx.organism)
            _in_parallel(lambda locus: structures.structures_colabfold_locus(
                ctx.output_path, ctx.organism, locus, settings, mapping), loci, ctx.cpus)
        _pockets_loci(ctx, loci, settings)
        return StepResult()
    return _blocking('structures analysis', run)


def _structures(ctx, item):
    if not ctx.config.structures:
        return StepResult()
    try:
        settings = structure_settings(ctx.config, ctx.cpus)
        return StepResult([structures.structures_finish(ctx.output_path, ctx.organism, settings)])
    except Exception as error:
        record_failure('structures analysis', error)
        return StepResult()


def _core_prepare(ctx, item):
    # core_prepare_step records its own failure as 'core analysis'; _blocking turns
    # it into a stop for the programs that would compare the missing cohort.
    return _blocking('core analysis', lambda: (core_prepare_step(ctx.config, ctx.output_path, ctx.cpus),
                                               StepResult())[1])


def _blast_target(item):
    target = (item or '').split(':', 1)[0]
    if target not in BLAST_TARGETS:
        raise ValueError(f'Unknown BLAST target {target!r}; expected one of {sorted(BLAST_TARGETS)}')
    return target


def _blast_enabled(ctx, target):
    if target == 'human':
        return bool(ctx.config.offtarget and ctx.config.offtarget['human'])
    return bool(ctx.config.deg)


def _blast_chunk_dir(ctx, target):
    name, output_of, _ = BLAST_TARGETS[target]
    return os.path.join(os.path.dirname(output_of(ctx.output_path, ctx.organism)), f'{target}_blast_chunks')


def _blast_split(ctx, item):
    """Split the proteome into chunks for a BLAST target, unless its search already finished."""
    target = _blast_target(item)
    name, output_of, _ = BLAST_TARGETS[target]
    def run():
        output = output_of(ctx.output_path, ctx.organism)
        if not _blast_enabled(ctx, target):
            return StepResult(items={'items': []})
        if files.step_completed(output):
            print(f'BLAST output found, not searched again: {output}')
            return StepResult(items={'items': []})
        os.makedirs(os.path.dirname(output), exist_ok=True)
        proteome = os.path.join(ctx.output_path, ctx.organism, 'genome', f'{ctx.organism}.faa')
        chunks = programs.split_fasta(proteome, _blast_chunk_dir(ctx, target), ctx.sequences_per_chunk)
        print(f'{target}: {len(chunks)} BLAST chunk(s) of at most {ctx.sequences_per_chunk} proteins')
        return StepResult(items={'items': [f'{target}:{chunk}' for chunk in chunks]})
    return _blocking(name, run)


def _blast_chunk(ctx, item):
    target = _blast_target(item)
    name, _, search = BLAST_TARGETS[target]
    chunk = item.split(':', 1)[1]
    def run():
        output = os.path.splitext(chunk)[0] + '.tsv'
        if not files.step_completed(output):
            search(ctx.databases_path, ctx.output_path, ctx.organism, ctx.cpus, query=chunk, output=output)
        return StepResult()
    return _blocking(name, run)


def _blast_join(ctx, item):
    target = _blast_target(item)
    name, output_of, _ = BLAST_TARGETS[target]
    def run():
        output = output_of(ctx.output_path, ctx.organism)
        if not _blast_enabled(ctx, target):
            return StepResult()
        chunk_dir = _blast_chunk_dir(ctx, target)
        chunks = sorted(entry for entry in os.listdir(chunk_dir)
                        if entry.startswith('chunk_') and entry.endswith('.faa')) if os.path.isdir(chunk_dir) else []
        if not chunks:
            if not files.step_completed(output):
                raise RuntimeError(f'No BLAST chunks and no finished output for {target}: {output}')
            return StepResult()
        programs.join_blast_chunks([os.path.join(chunk_dir, os.path.splitext(chunk)[0] + '.tsv')
                                    for chunk in chunks], output)
        shutil.rmtree(chunk_dir)
        return StepResult()
    return _blocking(name, run)


def _catalogue(ctx, index):
    catalogue = ctx.config.offtarget['microbiome_catalogues'][int(index)]
    return (catalogue['name'], float(catalogue['identity_filter']), float(catalogue['coverage_filter']),
            f'{microbiome_catalogue_name(catalogue)} microbiome offtarget analysis')


def _microbiome_plan(ctx, item):
    """
    One item per shard of a catalogue's genomes still to search (none when consolidated).

    Without an item, plans every configured catalogue and also lists their
    indexes (catalogues.txt), so the pipeline runs one microbiome step for each.
    """
    if item is None:
        if not ctx.config.offtarget or not ctx.config.offtarget['microbiome']:
            return StepResult(items={'items': [], 'catalogues': []})
        indexes = list(range(len(ctx.config.offtarget['microbiome_catalogues'])))
        planned = [_microbiome_plan(ctx, str(index)) for index in indexes]
        # A catalogue that cannot be planned is left out (its failure is recorded),
        # without stopping the others: they do not depend on each other.
        return StepResult(items={'items': [shard for plan in planned for shard in plan.items.get('items', [])],
                                 'catalogues': [str(index) for index, plan in zip(indexes, planned)
                                                if not plan.blocking_failure]})
    index = int(item)
    def run():
        name, identity, coverage, _ = _catalogue(ctx, index)
        shards = offtargets.microbiome_search_shard_count(ctx.databases_path, ctx.output_path, ctx.organism,
                                                          name, identity, coverage, ctx.genomes_per_shard)
        print(f'{name}: {shards} search shard(s) of at most {ctx.genomes_per_shard} genomes')
        return StepResult(items={'items': [f'{index}:{shard}:{shards}' for shard in range(shards)]})
    return _blocking(_catalogue_failure(ctx, index), run)


def _catalogue_failure(ctx, index):
    try:
        return _catalogue(ctx, index)[3]
    except Exception:
        return 'microbiome offtarget analysis'


def _microbiome_shard(ctx, item):
    index, shard, shards = (int(part) for part in item.split(':'))
    def run():
        name, identity, coverage, _ = _catalogue(ctx, index)
        offtargets.microbiome_search_shard(
            ctx.databases_path, ctx.output_path, ctx.organism, name, identity, coverage, shard, shards,
            ctx.cpus, ctx.config.offtarget.get('microbiome_threads_per_genome', 4))
        return StepResult()
    return _blocking(_catalogue_failure(ctx, index), run)


def _microbiome(ctx, item):
    if not ctx.config.offtarget or not ctx.config.offtarget['microbiome']:
        return StepResult()
    index = int(item)
    if index == 0:
        print_stylized('MICROBIOME OFFTARGET')
    return StepResult(microbiome_catalogue_step(ctx.config, ctx.databases_path, ctx.output_path, ctx.cpus, index))


STEPS = {
    'genome': lambda ctx, item: (prepare_genome_files(ctx.config, ctx.output_path), StepResult())[1],
    'metabolism_ptools': lambda ctx, item: StepResult(metabolism_ptools_step(ctx.config, ctx.output_path)),
    'metabolism_sbml': lambda ctx, item: StepResult(metabolism_sbml_step(ctx.config, ctx.output_path)),
    'metabolism_annotation': lambda ctx, item: StepResult(metabolism_annotation_step(ctx.config, ctx.output_path)),
    'metabolism_eggnog': lambda ctx, item: StepResult(metabolism_eggnog_step(ctx.config, ctx.output_path)),
    'structures_prepare': _structures_prepare,
    'structures_locus': _structures_locus,
    'structures_colabfold': _structures_colabfold,
    'structures_pockets': _structures_pockets,
    'structures_colabfold_pockets': _structures_colabfold_pockets,
    'structures': _structures,
    'alphafill': lambda ctx, item: StepResult(alphafill_step(ctx.config, ctx.output_path, ctx.cpus)),
    'chembl': lambda ctx, item: StepResult(ligand_source_step(ctx.config, 'chembl', ctx.output_path, ctx.cpus, ctx.databases_path)),
    'bindingdb': lambda ctx, item: StepResult(ligand_source_step(ctx.config, 'bindingdb', ctx.output_path, ctx.cpus, ctx.databases_path)),
    'core_prepare': _core_prepare,
    'roary': lambda ctx, item: StepResult(core_program_step(ctx.config, 'roary', ctx.output_path, ctx.cpus)),
    'panaroo': lambda ctx, item: StepResult(core_program_step(ctx.config, 'panaroo', ctx.output_path, ctx.cpus)),
    'corecruncher': lambda ctx, item: StepResult(core_program_step(ctx.config, 'corecruncher', ctx.output_path, ctx.cpus)),
    'blast_split': _blast_split,
    'blast_chunk': _blast_chunk,
    'blast_join': _blast_join,
    'human_offtarget': lambda ctx, item: StepResult(human_offtarget_step(ctx.config, ctx.databases_path, ctx.output_path, ctx.cpus)),
    'microbiome_plan': _microbiome_plan,
    'microbiome_shard': _microbiome_shard,
    'microbiome': _microbiome,
    'foldseek': lambda ctx, item: StepResult(foldseek_offtarget_step(ctx.config, ctx.databases_path, ctx.output_path, ctx.cpus)),
    'deg': lambda ctx, item: StepResult(essentiality_module(ctx.config, ctx.databases_path, ctx.output_path, ctx.cpus)),
    'psortb': lambda ctx, item: StepResult(localization_module(ctx.config, ctx.output_path)),
    'metadata': lambda ctx, item: StepResult(metadata_loading(ctx.config, ctx.output_path)),
}


def _status_name(step, item):
    import hashlib
    digest = hashlib.sha1((item or '').encode()).hexdigest()[:12]
    return f'status_{step}_{digest}.json'


def run_step(ctx, step, item=None, after=(), tables_dir='.'):
    """
    Run one step and write what the jobs after it need into tables_dir.

    Written files: status_<step>_<item hash>.json (step, item, failures, whether
    later steps must stop); <order>_<item>_<n>.pkl for each table; <name>.txt with
    one item per line for each list of items the step plans.

    :param after: Status files of the steps this one depends on. When any of them
        failed in a way that stops its dependants (the structures could not be
        mapped, the core cohort could not be selected, a BLAST chunk failed), this
        step does nothing and passes that on.
    :return: The StepResult.
    """
    import json
    reset_failed_steps()
    blocked = None
    for path in after:
        with open(path) as handle:
            upstream = json.load(handle)
        if upstream.get('blocking'):
            blocked = upstream.get('blocking')
            break
    if blocked:
        print(f'Skipping {step}: {blocked} failed earlier.')
        result = StepResult(blocking_failure=blocked)
    else:
        if step not in STEPS:
            raise ValueError(f'Unknown step {step!r}; expected one of {sorted(STEPS)}')
        result = STEPS[step](ctx, item)

    os.makedirs(tables_dir, exist_ok=True)
    if step in STEP_ORDER:
        order = STEP_ORDER.index(step)
        sub = int(item) if step == 'microbiome' else 0
        for number, table in enumerate(result.tables):
            if table is not None:
                table.to_pickle(os.path.join(tables_dir, f'{order:03d}_{sub:03d}_{number:03d}.pkl'))
    for name, values in result.items.items():
        with open(os.path.join(tables_dir, f'{name}.txt'), 'w') as handle:
            handle.writelines(f'{value}\n' for value in values)
    status = {'step': step, 'item': item, 'order': STEP_ORDER.index(step) if step in STEP_ORDER else -1,
              'failed': [] if blocked else failed_steps(), 'blocking': result.blocking_failure}
    with open(os.path.join(tables_dir, _status_name(step, item)), 'w') as handle:
        json.dump(status, handle, indent=2)
    return result


def merge_step(config, output_path, tables_dir='.'):
    """
    Finish a run whose steps ran as separate jobs: merge their tables in the
    order main() collects them and report every failure they recorded.

    :return: (results DataFrame or None, list of failed steps).
    """
    import glob
    import json
    tables = [pd.read_pickle(path) for path in sorted(glob.glob(os.path.join(tables_dir, '[0-9]*_*_*.pkl')))]
    statuses = []
    for path in glob.glob(os.path.join(tables_dir, 'status_*.json')):
        with open(path) as handle:
            statuses.append(json.load(handle))
    statuses.sort(key=lambda status: (status.get('order', -1), str(status.get('item'))))
    failures = list(dict.fromkeys(name for status in statuses for name in status.get('failed', [])))
    return finish_run(config, output_path, tables, failures), failures


def finish_run(config, output_path, tables, failures):
    """Merge the tables, print the summary and the failed steps. Shared by main() and merge_step()."""
    logging.info(f'Total tables collected: {len(tables)}')

    results = merge_final_tables(config, output_path, tables)

    print_run_summary(config, results)

    if failures:
        # The tables above are still written, but the run is not a success: say so
        # loudly here and let the caller exit non-zero.
        logging.error(f'Steps with errors ({len(failures)}): {", ".join(failures)}')
        print('------------------------------------- FINISHED WITH ERRORS ----------------------')
        for step in failures:
            print(f'  FAILED: {step}')
        print(f'Results are incomplete: {len(failures)} step(s) failed. See the log for tracebacks.')
    else:
        print('------------------------------------- FINISHED ----------------------------------------')

    return results


def cli(argv=None):
    """
    Command line: the whole run, or one step of it with --step.

    :return: Exit status: 1 when a step failed, 0 otherwise.
    """
    base_path = os.path.dirname(os.path.abspath(__file__))

    databases_default_path = os.path.join(base_path, 'databases')
    output_default_path = os.path.join(base_path, 'organism')

    parser = argparse.ArgumentParser(description='FastTarget script')
    parser.add_argument('--config_file', type=str, default='config.yml', help='Path to the configuration file')
    parser.add_argument('--databases_path', type=str, default=databases_default_path, help='Path to the databases directory')
    parser.add_argument('--output_path', type=str, default=output_default_path, help='Path to the output directory')
    parser.add_argument('--log_level', type=str, default='INFO',
                        choices=['DEBUG', 'INFO', 'WARNING', 'ERROR'],
                        help='Detail recorded in the log. DEBUG adds every command '
                             'run and its output, which is large but complete.')
    steps = parser.add_argument_group(
        'single step', 'Used by the Nextflow pipeline, which runs each step as its own job.')
    steps.add_argument('--step', choices=sorted([*STEPS, 'merge']),
                       help='Run only this step (see STEPS in fasttarget.py), or merge the steps run before.')
    steps.add_argument('--item', default=None,
                       help='What the step works on: comma-separated locus tags, a catalogue index, '
                            'a BLAST target or chunk, a microbiome shard.')
    steps.add_argument('--after', nargs='*', default=[],
                       help='Status files of the steps this one depends on.')
    steps.add_argument('--cpus', type=int, default=None,
                       help='CPUs for this step; defaults to cpus in the configuration.')
    steps.add_argument('--run_dir', default=None,
                       help='Directory the configuration paths are relative to (where the run was launched).')
    steps.add_argument('--tables_dir', default='.',
                       help='Where the step writes its tables and status, or the merge reads them.')
    steps.add_argument('--sequences_per_chunk', type=int, default=500,
                       help='Proteins per BLAST chunk (blast_split).')
    steps.add_argument('--genomes_per_shard', type=int, default=250,
                       help='Microbiome genomes per search shard (microbiome_plan).')
    steps.add_argument('--gpus', type=int, default=1,
                       help='GPUs of the job: ColabFold models that many genes at a time, one per GPU.')

    args = parser.parse_args(argv)

    # Resolved before moving to run_dir: the step's files go to the job directory.
    tables_dir = os.path.abspath(args.tables_dir)
    config_file = os.path.abspath(args.config_file)
    after = [os.path.abspath(path) for path in args.after]
    if args.run_dir:
        os.chdir(args.run_dir)

    # Configure logging here rather than on import, so importing this module or
    # anything in ftscripts does not create a log file or take over the process
    # streams. Done before the config is read, so validation errors are logged.
    setup_logging(level=getattr(logging, args.log_level))

    config = configuration.get_config(config_file)

    if args.step is None:
        main(config, args.databases_path, args.output_path)
        # Exit non-zero when any step failed, so wrappers and CI can tell a partial
        # run from a clean one. Outputs produced by the steps that did succeed are
        # already written at this point.
        return 1 if failed_steps() else 0

    if args.step == 'merge':
        _, failures = merge_step(config, args.output_path, tables_dir)
        return 1 if failures else 0

    cpus = args.cpus or (config.cpus if isinstance(config.cpus, int) else multiprocessing.cpu_count())
    organism_dir = os.path.join(args.output_path, config.organism['name'])
    if args.step != 'genome' and os.path.isdir(organism_dir):
        files.enable_hash_cache(os.path.join(organism_dir, '.sha256_cache.json'))
    ctx = StepContext(config, args.databases_path, args.output_path, cpus,
                      sequences_per_chunk=args.sequences_per_chunk, genomes_per_shard=args.genomes_per_shard,
                      gpus=args.gpus)
    # A step reports its failures in its status file and exits 0, so the steps
    # that do not depend on it still run, as in main(); the merge exits 1.
    run_step(ctx, args.step, args.item, after, tables_dir)
    return 0


if __name__ == "__main__":
    sys.exit(cli())
