import os
import configuration
import pandas as pd
import argparse
import multiprocessing
from ftscripts import files, structures, pathways, offtargets, genome, essentiality, metadata, alphafill, functional_annotations, foldseek_pocket_alignment, eggnog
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

def metabolic_module(config, output_path):
    """
    Run metabolic analysis based on configuration.
    :param config: Configuration object.
    :param output_path: Path to the output directory.
    :return: List of resulting DataFrames.
    """

    organism_name = config.organism['name']
    module_tables = []

    # Run METABOLIC ANALYSIS
    if config.metabolism_pathwaytools:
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
            module_tables.append(df_centrality)
            module_tables.append(df_edges)
            module_tables.append(producing_df)
            module_tables.append(consuming_df)
            module_tables.append(both_df)

            logging.info('Metabolic analysis finished')

        except Exception as e:
            record_failure('metabolic analysis (Pathway Tools)', e)
    else:
        logging.info('Metabolic analysis with Pathway Tools files not enabled')
    

    if config.metabolism_sbml:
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

            module_tables.append(mgt_bc_df)
            module_tables.append(mgt_degree_df)
            module_tables.append(mgt_consumption_df)
            module_tables.append(mgt_production_df)

            logging.info('Metabolic analysis from SBML with MetaGraphTools finished')

        except Exception as e:
            record_failure('metabolic analysis (SBML)', e)
    else:
        logging.info('Metabolic analysis with SBML file not enabled')
    
    if getattr(config, 'metabolism_annotation', False):
        try:
            annotation = config.metabolism_annotation
            sbml_file = annotation.get('sbml_file')
            if not sbml_file:
                for section in (config.metabolism_sbml, config.metabolism_pathwaytools):
                    if section:
                        sbml_file = section.get('sbml_file')
                        break
            table = functional_annotations.annotate(
                output_path, organism_name, config.organism['strain_taxid'],
                sbml_file=sbml_file, organism_code=annotation.get('kegg_organism'),
                include_slim=annotation.get('go_slim', True),
            )
            module_tables.append(table)
        except Exception as error:
            record_failure('metabolic functional annotation (KEGG/GO)', error)

    if getattr(config, 'metabolism_eggnog', False):
        try:
            settings = config.metabolism_eggnog
            logging.info(f"eggNOG-mapper annotations: {settings['annotations_file']}")
            module_tables.append(eggnog.annotate(
                output_path, organism_name, settings['annotations_file'],
                min_confidence=settings.get('min_confidence', 'medium')))
        except Exception as error:
            record_failure('eggNOG-mapper annotation (COG/KEGG/Pfam)', error)

    return module_tables
    
def structure_module(config, databases_path, output_path, cpus):
    """
    Run structure analysis based on configuration.
    :param config: Configuration object.
    :param databases_path: Path to the databases directory.
    :param output_path: Path to the output directory.
    :param cpus: Number of CPUs to use.
    :return: List of resulting DataFrames.
    """

    module_tables = []
    
    # Run STRUCTURES
    organism_name = config.organism['name']
    tax_id = config.organism['tax_id']
    strain_taxid = config.organism['strain_taxid']

    if config.structures:
        try:
            print_stylized('STRUCTURES')
            logging.info('Starting structures analysis')

            logging.info(f'Species Tax ID: {tax_id}')
            logging.info(f'Strain Tax ID: {strain_taxid}')

            pocket_full_mode = config.structures.get('pocket_full_mode', False)
            logging.info(f'Pocket full mode: {pocket_full_mode}')

            #Colabfold options
            amber_option = False
            gpu_option = False
            colabfold_all_models_option = False
            if config.colabfold:
                amber_option = config.colabfold.get('amber', False)
                gpu_option = config.colabfold.get('gpu', False)
                colabfold_all_models_option = config.colabfold.get('colabfold_run_all', False)
            logging.info(f'ColabFold Amber option: {amber_option}')
            logging.info(f'ColabFold GPU option: {gpu_option}')
            logging.info(f'ColabFold Run All Models option: {colabfold_all_models_option}')

            uniparc_fallback_option = bool(config.structures.get('uniparc_fallback', False)) if config.structures else False
            logging.info(f'UniParc exact-identity fallback option: {uniparc_fallback_option}')


            # Run complete structure pipeline: UniProt mapping, structure download, and pocket detection
            df_structures = structures.pipeline_structures(output_path, 
                                                            organism_name, 
                                                            tax_id, 
                                                            strain_taxid, 
                                                            cpus=cpus,
                                                            resolution_cutoff=3.5, 
                                                            coverage_cutoff=40.0,
                                                            container_engine=config.container_engine, 
                                                            full_mode=pocket_full_mode, 
                                                            amber_option=amber_option, 
                                                            gpu_option=gpu_option,
                                                            colabfold=config.colabfold,
                                                            colabfold_all_models=colabfold_all_models_option,
                                                            uniparc_fallback=uniparc_fallback_option)
            logging.info('Structures analysis finished')
            module_tables.append(df_structures)

        except Exception as e:
            record_failure('structures analysis', e)
    else:
        logging.info('Structures analysis not enabled')
    
    return module_tables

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


def ligands_module(config, output_path, cpus, databases_path=None):
    """Run independent ligand sources and retain one summary row per locus."""
    if not getattr(config, 'ligands', False):
        return []
    from pathlib import Path
    import json
    from ftscripts import chembl, bindingdb
    from ftscripts.ligand_inputs import resolve_database, local_path, validate_options
    print_stylized('LIGANDS')
    try:
        tables = alphafill_module(config, output_path, cpus)
    except Exception as error:
        if getattr(config, 'alphafill', False) and config.alphafill.get('strict_errors', False):
            raise
        record_failure('AlphaFill ligand analysis', error)
        tables = []
    databases_path = Path(databases_path or Path(__file__).resolve().parent / 'databases')
    organism = config.organism['name']
    base = Path(output_path) / organism
    for source, runner in (('chembl', chembl.run_chembl), ('bindingdb', bindingdb.run_bindingdb)):
        options = getattr(config, source, False)
        if not options:
            continue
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
            tables.append(summary)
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
            tables.append(summary)
    return tables


def conservation_module(config, databases_path, output_path, cpus):
    """
    Run conservation analysis based on configuration.
    :param config: Configuration object.
    :param databases_path: Path to the databases directory.
    :param output_path: Path to the output directory.
    :param cpus: Number of CPUs to use.
    :return: List of resulting DataFrames.
    """

    module_tables = []
    
    # Run CORE ANALYSIS
    organism_name = config.organism['name']
    tax_id = config.organism['tax_id']

    if config.core:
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

            min_identity = config.core['min_identity']
            min_core_freq = config.core['min_core_freq']

            if config.core['roary']:
                try:
                    #Run roary
                    print('----- 2. Running Roary -----')
                    logging.info('Starting Roary analysis')
                    genome.core_genome_programs(output_path, organism_name, min_core_freq, min_identity, cpus, program_list=['roary'], container_engine=config.container_engine)
                    # Parse output
                    print('----- 2. Parsing Roary results -----')
                    df_roary = genome.roary_output(output_path, organism_name, core_threshold=min_core_freq/100)
                    module_tables.append(df_roary)
                    logging.info('Roary analysis finished')
                    print('----- 2. Finished -----')
                except Exception as e:
                    record_failure('Roary analysis', e)
            else:
                logging.info('Roary not enabled')

            if config.core.get('panaroo'):
                try:
                    print('----- 2. Running Panaroo -----')
                    logging.info('Starting Panaroo analysis')
                    genome.core_genome_programs(output_path, organism_name, min_core_freq, min_identity, cpus,
                                                program_list=['panaroo'], container_engine=config.container_engine,
                                                panaroo_mode=config.core.get('panaroo_mode', 'strict'))
                    print('----- 2. Parsing Panaroo results -----')
                    df_panaroo = genome.panaroo_output(output_path, organism_name, core_threshold=min_core_freq/100)
                    module_tables.append(df_panaroo)
                    logging.info('Panaroo analysis finished')
                    print('----- 2. Finished -----')
                except Exception as e:
                    record_failure('Panaroo analysis', e)
            else:
                logging.info('Panaroo not enabled')

            if config.core['corecruncher']:
                try:
                    # Run CoreCruncher
                    print('----- 2. Running CoreCruncher -----')
                    logging.info('Starting CoreCruncher analysis')
                    genome.core_genome_programs(output_path, organism_name, min_core_freq, min_identity, cpus, program_list=['corecruncher'], container_engine=config.container_engine)
                    # Parse output
                    print('----- 2. Parsing CoreCruncher results -----')
                    df_cc = genome.corecruncher_output(output_path, organism_name, core_threshold=min_core_freq,
                                                      identity=min_identity, cpus=cpus)
                    module_tables.append(df_cc)
                    logging.info('CoreCruncher analysis finished')
                    print('----- 2. Finished -----')
                except Exception as e:
                    record_failure('CoreCruncher analysis', e)
            else:
                logging.info('CoreCruncher not enabled')
        except Exception as e:
            record_failure('core analysis', e)
    else:
        logging.info('Core analysis not enabled')
    
    return module_tables

def offtarget_module(config, databases_path, output_path, cpus):
    """
    Run offtarget analysis based on configuration.
    :param config: Configuration object.
    :param databases_path: Path to the databases directory.
    :param output_path: Path to the output directory.
    :param cpus: Number of CPUs to use.
    :return: List of resulting DataFrames.
    """

    module_tables = []
    organism_name = config.organism['name']
    
    # Run OFFTARGETS
    if config.offtarget:
        try:
            offtarget_path = os.path.join(output_path, organism_name, 'offtarget')

            if config.offtarget['human']:
                try:
                    print_stylized('HUMAN OFFTARGET')

                    human_blast_output = os.path.join(offtarget_path, 'human_offtarget_blast.tsv')
                    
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
                    module_tables.append(df_human)
                    logging.info('Human offtarget analysis finished')
                    print('----- Finished -----')
                except Exception as e:
                    record_failure('human offtarget analysis', e)
            else:
                logging.info('Human offtarget analysis not enabled')

            if config.offtarget['microbiome']:
                try:

                    print_stylized('MICROBIOME OFFTARGET')

                    threads_per_genome = config.offtarget.get(
                        'microbiome_threads_per_genome',
                        4,
                    )
                    for catalogue in config.offtarget["microbiome_catalogues"]:
                        # Each catalogue on its own: the searches do not depend on each other,
                        # so a failed one must not skip the catalogues after it.
                        try:
                            catalogue_name = catalogue['name']
                            identity_filter = float(catalogue['identity_filter'])
                            coverage_filter = float(catalogue['coverage_filter'])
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
                            module_tables.extend(result_tables)
                            if catalogue_name == "human-gut":
                                try:
                                    module_tables.append(offtargets.microbiome_silva_core_parse(
                                        databases_path, output_path, organism_name,
                                    ))
                                except Exception as error:
                                    record_failure('Silva core annotation', error)
                                try:
                                    module_tables.append(offtargets.microbiome_silva_prevalence_parse(
                                        databases_path, output_path, organism_name,
                                    ))
                                except Exception as error:
                                    record_failure('Silva prevalence annotation', error)
                        except Exception as error:
                            name = catalogue.get('name') if isinstance(catalogue, dict) else catalogue
                            record_failure(f'{name} microbiome offtarget analysis', error)
                    logging.info('Microbiome offtarget analysis finished')
                    print('----- Finished -----')
                            
                except Exception as e:
                    record_failure('microbiome offtarget analysis', e)
            else:
                logging.info('Microbiome offtarget analysis not enabled')
            
            available = {}

            if config.structures and config.offtarget['foldseek_human']:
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
                elif len(available) < total_loci:
                    # Partial coverage is legitimate (a gene may have no structure at
                    # all), but it must be visible rather than inferred from counts.
                    # print only: stdout is captured into the log, so a paired
                    # logging call would record the same line twice and echo it to
                    # the terminal a second time.
                    print(
                        f'WARNING: Foldseek will cover {len(available)} of {total_loci} genes; '
                        f'{total_loci - len(available)} have no reference structure.'
                    )

            if (config.structures and config.offtarget['foldseek_human']
                    and available):
                try:
                    print_stylized('FOLDSEEK HUMAN OFFTARGET')
                   
                    # Run foldseek against human structures
                    foldseek_mapping = offtargets.run_foldseek_human_structures (databases_path, output_path, organism_name, container_engine=config.container_engine)
                    logging.info('Foldseek human offtarget search finished')
                    
                    # Parse results
                    results_foldseek_dict = offtargets.foldseek_human_parser (output_path, organism_name, foldseek_mapping)
                    mapped_dict_foldseek = offtargets.merge_foldseek_data (output_path, organism_name)
                    final_foldseek_df = offtargets.final_foldseek_structure_table (output_path, organism_name, mapped_dict_foldseek)
                    module_tables.append(final_foldseek_df)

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
                        module_tables.append(final_foldseek_colab_df)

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
            else:
                logging.info('Foldseek human offtarget analysis not enabled')           

        except Exception as e:
            record_failure('offtarget analysis', e)
    else:
        logging.info('Offtarget analysis not enabled')
    
    return module_tables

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
    logging.info(f'Total tables collected: {len(tables)}')

    results = merge_final_tables(config, output_path, tables)


    print_run_summary(config, results)

    errors = failed_steps()
    if errors:
        # The tables above are still written, but the run is not a success: say so
        # loudly here and let the caller exit non-zero.
        logging.error(f'Steps with errors ({len(errors)}): {", ".join(errors)}')
        print('------------------------------------- FINISHED WITH ERRORS ----------------------')
        for step in errors:
            print(f'  FAILED: {step}')
        print(f'Results are incomplete: {len(errors)} step(s) failed. See the log for tracebacks.')
    else:
        print('------------------------------------- FINISHED ----------------------------------------')

    return results

if __name__ == "__main__":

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

    args = parser.parse_args()

    # Configure logging here rather than on import, so importing this module or
    # anything in ftscripts does not create a log file or take over the process
    # streams. Done before the config is read, so validation errors are logged.
    setup_logging(level=getattr(logging, args.log_level))

    config = configuration.get_config(args.config_file)


    main(config, args.databases_path, args.output_path)

    # Exit non-zero when any step failed, so wrappers and CI can tell a partial
    # run from a clean one. Outputs produced by the steps that did succeed are
    # already written at this point.
    if failed_steps():
        sys.exit(1)
