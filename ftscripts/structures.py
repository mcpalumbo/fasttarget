import os
import sys
import urllib.request
from tqdm import tqdm
import pandas as pd
import re
import csv
import tempfile
from Bio import SeqIO
import multiprocessing
from pathlib import Path
from collections import defaultdict
from Bio.PDB import PDBParser, PDBIO, Select
from ftscripts import programs, files, metadata
import databases
import glob
import shutil
import logging
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
import requests
import xml.etree.ElementTree as ET
import time
from functools import wraps  
from urllib3.exceptions import SSLError
from requests.exceptions import (
    SSLError as RequestsSSLError, 
    ConnectionError, 
    Timeout
)
from datetime import datetime


## ------------------- UNIPROT PROTEOME FUNCTIONS ------------------- ##

def parse_pdb_refs(pdb_string):
    """
    Parse PDB references from metadata string
    E.g., "1ABC;2DEF;3GHI" -> ["1ABC", "2DEF", "3GHI"]
    """
    if pd.isna(pdb_string) or pdb_string == "":
        return []
    else:
        return [pdb.strip() for pdb in str(pdb_string).split(';') if pdb.strip()]

def count_fasta_sequences(fasta_file):
    """
    Count the number of sequences in a FASTA file.
    
    :param fasta_file: Path to FASTA file.
    :return: Number of sequences in the file, or 0 if file doesn't exist or is invalid.
    """
    if not os.path.exists(fasta_file):
        return 0
    
    try:
        count = 0
        with open(fasta_file, 'r') as f:
            for record in SeqIO.parse(f, 'fasta'):
                count += 1
        return count
    except Exception as e:
        logging.warning(f"Could not count sequences in {fasta_file}: {e}")
        return 0

@databases.retry_with_backoff(max_retries=10, initial_delay=2, backoff_factor=2, max_delay=80)
def fetch_uniprot_xml(uniprot_id):
    """
    Fetch UniProt XML data with automatic retry on network/SSL errors.
    
    Uses the retry_with_backoff decorator from databases module for robust
    error handling with exponential backoff.
    
    :param uniprot_id: UniProt accession ID.
    :return: XML content as bytes.
    :raises: requests.exceptions.RequestException if all retries fail.
    """
    uniprot_url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}?format=xml"
    
    # Add User-Agent header to identify the tool
    headers = {
        'User-Agent': 'FastTarget/1.0',
        'Accept': 'application/xml'
    }
    
    response = requests.get(uniprot_url, headers=headers, timeout=30)
    response.raise_for_status()  # Raise exception for bad status codes
    
    return response.content

@databases.retry_with_backoff(max_retries=10, initial_delay=2, backoff_factor=2, max_delay=80)
def fetch_uniprot_batch_xml(uniprot_ids):
    """
    Fetch UniProt XML data for MULTIPLE UniProt IDs in a single batch request.
    
    Uses UniProt's batch endpoint: /uniprotkb/accessions?accessions=ID1,ID2,ID3
    Returns a single XML document containing multiple <entry> elements.
    
    :param uniprot_ids: List of UniProt accession IDs (max 500 recommended).
    :return: XML content as bytes containing all entries.
    :raises: requests.exceptions.RequestException if all retries fail.
    """
    if not uniprot_ids:
        return b'<?xml version="1.0" encoding="UTF-8"?><uniprot xmlns="http://uniprot.org/uniprot"></uniprot>'
    
    # Join IDs with commas (UniProt batch endpoint format)
    ids_string = ",".join(uniprot_ids)
    uniprot_url = f"https://rest.uniprot.org/uniprotkb/accessions?accessions={ids_string}&format=xml"
    
    headers = {
        'User-Agent': 'FastTarget/1.0',
        'Accept': 'application/xml'
    }
    
    logging.info(f"Fetching batch of {len(uniprot_ids)} UniProt entries...")
    response = requests.get(uniprot_url, headers=headers, timeout=60)
    response.raise_for_status()
    
    return response.content

def parse_uniprot_entry_xml(entry_element):
    """
    Parse a single UniProt <entry> XML element into annotation dictionary.
    
    Extracted from uniprot_protein_annotations() to allow reuse for both
    single and batch queries.
    
    :param entry_element: ElementTree Element representing a single <entry>.
    :return: Dictionary with annotations {uniprot_id: {annotation_data}}, or None if parsing fails.
    """
    try:
        namespaces = {'up': 'http://uniprot.org/uniprot'}
        
        # Extract accession number
        accession_elem = entry_element.find('up:accession', namespaces)
        if accession_elem is None:
            logging.warning("No accession found in entry")
            return None
        
        accession = accession_elem.text
        version = entry_element.attrib.get('version')
        dataset = entry_element.attrib.get('dataset')
        
        result = {accession: {'Version': version, 'Dataset': dataset}}
        
        # Extract protein names
        recommended_name = entry_element.findall('up:protein/up:recommendedName/up:fullName', namespaces)
        submitted_name = entry_element.findall('up:protein/up:submittedName/up:fullName', namespaces)
        
        if recommended_name:
            result[accession]['Protein_name'] = recommended_name[0].text
        elif submitted_name:
            result[accession]['Protein_name'] = submitted_name[0].text
        else:
            result[accession]['Protein_name'] = None
        
        # Extract gene names (locus tags)
        ordered_locus = entry_element.findall('up:gene/up:name[@type="ordered locus"]', namespaces)
        if ordered_locus:
            result[accession]['Locus_tag'] = [gene_name.text for gene_name in ordered_locus]
        else:
            result[accession]['Locus_tag'] = None
        
        # Extract EC number
        catalytic_activity_comment = entry_element.find('.//up:comment[@type="catalytic activity"]', namespaces)
        if catalytic_activity_comment is not None:
            reaction = catalytic_activity_comment.find('up:reaction', namespaces)
            if reaction is not None:
                ec_reference = reaction.find('up:dbReference[@type="EC"]', namespaces)
                result[accession]['EC_number'] = ec_reference.get('id') if ec_reference is not None else None
            else:
                result[accession]['EC_number'] = None
        else:
            result[accession]['EC_number'] = None
        
        # Extract RefSeq IDs
        refseq = entry_element.findall('.//up:dbReference[@type="RefSeq"]', namespaces)
        result[accession]['Refseq_ProtID'] = None
        if refseq:
            refseq_ids = []
            for refseq_id in refseq:
                id_refseq = refseq_id.get('id')
                if id_refseq:
                    refseq_ids.append(id_refseq)
            # Deduplicated in a fixed order: set iteration depends on the hash
            # seed, so the same entry would give a different Refseq_ProtID order
            # on every run.
            refseq_ids = sorted(set(refseq_ids))
            if refseq_ids:
                result[accession]['Refseq_ProtID'] = refseq_ids if len(refseq_ids) > 1 else refseq_ids[0]
            else:
                result[accession]['Refseq_ProtID'] = None 

        # Extract AlphaFold IDs
        alphafold = entry_element.findall('.//up:dbReference[@type="AlphaFoldDB"]', namespaces)
        # First id in document order, same as the single-entry parser. Skipping the
        # references with no id keeps the two from disagreeing on the same entry.
        alphafold_ids = [element.get('id') for element in alphafold if element.get('id')]
        result[accession]['AlphaFoldDB'] = alphafold_ids[0] if alphafold_ids else None
        
        # Extract PDB references
        pdb_references = entry_element.findall('.//up:dbReference[@type="PDB"]', namespaces)
        if pdb_references:
            pdb_list = []
            for pdb_ref in pdb_references:
                pdb_id = pdb_ref.get('id')
                properties = pdb_ref.findall('up:property', namespaces)
                pdb_info = {"ID": pdb_id}
                for prop in properties:
                    pdb_info[prop.get('type')] = prop.get('value')
                pdb_list.append(pdb_info)
            result[accession]['PDB_id'] = pdb_list
        else:
            result[accession]['PDB_id'] = None
        
        # Extract sequence
        sequence_element = entry_element.find('up:sequence', namespaces)
        result[accession]['Sequence'] = sequence_element.text if sequence_element is not None else None
        
        return result
        
    except Exception as e:
        logging.exception(f"Failed to parse UniProt entry: {e}")
        return None

def uniprot_protein_annotations(uniprot_id):
    """
    Return a dictionary with annotations for a UniProt ID: Dataset, Protein name, Refseq ID, Sequence, 
    Version, EC, Locus_tag and PDB/Alphafold IDs. 

    :param uniprot_id: UniProt ID.
    :return: Dictionary with annotations for the UniProt ID, or None if failed.
    """
    
    try:
        # Use retry-enabled fetch function
        uniprot_xml = fetch_uniprot_xml(uniprot_id)
        
        root = ET.fromstring(uniprot_xml)
        namespaces = {'up': 'http://uniprot.org/uniprot'}

        # Extract accession number
        accession = root.find('up:entry/up:accession', namespaces).text
        version = root.find('up:entry', namespaces).attrib['version']
        dataset = root.find('up:entry', namespaces).attrib['dataset']

        if accession != uniprot_id:
            logging.warning(f"Accession mismatch: requested {uniprot_id}, got {accession}")
            return None

        result = {accession: {'Version': version, 'Dataset': dataset}}

        # Extract protein names
        recommended_name = root.findall('up:entry/up:protein/up:recommendedName/up:fullName', namespaces)
        submitted_name = root.findall('up:entry/up:protein/up:submittedName/up:fullName', namespaces)

        if recommended_name:
            result[accession]['Protein_name'] = [protein_name.text for protein_name in recommended_name][0]
        elif submitted_name:
            result[accession]['Protein_name'] = [protein_name.text for protein_name in submitted_name][0]
        else:
            result[accession]['Protein_name'] = None

        # Extract gene names
        ordered_locus = root.findall('up:entry/up:gene/up:name[@type="ordered locus"]', namespaces)
        if ordered_locus:
            result[accession]['Locus_tag'] = [gene_name.text for gene_name in ordered_locus]
        else:
            result[accession]['Locus_tag'] = None

        # Find the catalytic activity comment
        catalytic_activity_comment = root.find('.//up:comment[@type="catalytic activity"]', namespaces)
        if catalytic_activity_comment is not None:
            reaction = catalytic_activity_comment.find('up:reaction', namespaces)
            if reaction is not None:
                ec_reference = reaction.find('up:dbReference[@type="EC"]', namespaces)
                if ec_reference is not None:
                    result[accession]['EC_number'] = ec_reference.get('id')
                else:
                    result[accession]['EC_number'] = None
            else:
                result[accession]['EC_number'] = None
        else:
            result[accession]['EC_number'] = None

        # Find Refseq references
        refseq = root.findall('.//up:dbReference[@type="RefSeq"]', namespaces)
        if refseq:
            refseq_ids = []
            for refseq_id in refseq:
                id_refseq = refseq_id.get('id')
                if id_refseq:
                    refseq_ids.append(id_refseq)
            # Deduplicated in a fixed order: set iteration depends on the hash
            # seed, so the same entry would give a different Refseq_ProtID order
            # on every run.
            refseq_ids = sorted(set(refseq_ids))
            if refseq_ids:
                result[accession]['Refseq_ProtID'] = refseq_ids if len(refseq_ids) > 1 else refseq_ids[0]
            else:
                result[accession]['Refseq_ProtID'] = None
        else:
            result[accession]['Refseq_ProtID'] = None

        # One id, the first in document order, as the batch parser gives it: a list
        # here reaches structure_id, and the model's file name is built from that.
        alphafold = root.findall('.//up:dbReference[@type="AlphaFoldDB"]', namespaces)
        alphafold_ids = [element.get('id') for element in alphafold if element.get('id')]
        result[accession]['AlphaFoldDB'] = alphafold_ids[0] if alphafold_ids else None

        # Find PDB references
        pdb_references = root.findall('.//up:dbReference[@type="PDB"]', namespaces)
        if pdb_references:
            pdb_list = []
            for pdb_ref in pdb_references:
                pdb_id = pdb_ref.get('id')
                properties = pdb_ref.findall('up:property', namespaces)
                pdb_info = {"ID": pdb_id}
                for prop in properties:
                    prop_type = prop.get('type')
                    prop_value = prop.get('value')
                    pdb_info[prop_type] = prop_value
                pdb_list.append(pdb_info)
            result[accession]['PDB_id'] = pdb_list
        else:
            result[accession]['PDB_id'] = None

        # Extract sequence
        sequence_element = root.find('up:entry/up:sequence', namespaces)
        if sequence_element is not None:
            sequence = sequence_element.text
            result[accession]['Sequence'] = sequence
        else:
            result[accession]['Sequence'] = None
            
        return result
        
    except Exception as e:
        logging.exception(f"Failed to fetch annotations for {uniprot_id} after all retries: {e}")
        return None

def uniprot_protein_annotations_batch(uniprot_ids, batch_size=500):
    """
    Return a dictionary with annotations for MULTIPLE UniProt IDs using batch queries.
    
    Fetches data from UniProt REST API in batches (default 500 IDs per request).
    Returns combined annotations for all requested IDs.
    
    :param uniprot_ids: List of UniProt accession IDs.
    :param batch_size: Number of IDs to fetch per request (default 500, max ~1000).
    :return: Dictionary with annotations {uniprot_id: {annotation_data}} or empty dict if failed.
    """
    if not uniprot_ids:
        return {}
    
    all_annotations = {}
    total_batches = (len(uniprot_ids) + batch_size - 1) // batch_size
    
    logging.info(f"Fetching annotations for {len(uniprot_ids)} UniProt IDs in {total_batches} batch(es)...")
    
    for i in range(0, len(uniprot_ids), batch_size):
        batch = uniprot_ids[i:i + batch_size]
        batch_num = (i // batch_size) + 1
        
        logging.info(f"Processing batch {batch_num}/{total_batches} ({len(batch)} entries)...")
        
        try:
            # Fetch batch XML
            batch_xml = fetch_uniprot_batch_xml(batch)
            
            # Parse batch XML
            root = ET.fromstring(batch_xml)
            namespaces = {'up': 'http://uniprot.org/uniprot'}
            
            # Find all entry elements in batch response
            entries = root.findall('up:entry', namespaces)
            logging.info(f"  Found {len(entries)} entries in batch response")
            
            # Parse each entry
            for entry in entries:
                entry_result = parse_uniprot_entry_xml(entry)
                if entry_result:
                    all_annotations.update(entry_result)
            
            # Log batch progress
            logging.info(f"  ✓ Batch {batch_num} complete: {len(all_annotations)}/{len(uniprot_ids)} total annotations retrieved")
            
            # Small delay between batches to be respectful to API
            if i + batch_size < len(uniprot_ids):
                time.sleep(2)
                
        except Exception as e:
            logging.exception(f"Failed to process batch {batch_num}: {e}")
            continue
    
    # Summary
    success_rate = (len(all_annotations) / len(uniprot_ids)) * 100 if uniprot_ids else 0
    logging.info(f"Batch fetch complete: {len(all_annotations)}/{len(uniprot_ids)} annotations retrieved ({success_rate:.1f}%)")
    
    # Log missing IDs
    missing_ids = set(uniprot_ids) - set(all_annotations.keys())
    if missing_ids:
        logging.warning(f"Missing annotations for {len(missing_ids)} IDs: {list(missing_ids)[:10]}{'...' if len(missing_ids) > 10 else ''}")
    
    return all_annotations

def download_species_uniprot_data(output_path, organism_name, specie_taxid):
    """
    Download all UniProt data for a taxonomic ID (species-level)
    Including sequences, strain information and structure availability
    
    :param output_path: Directory to save the data
    :param organism_name: Name of organism.
    :param specie_taxid: Species Taxonomy ID (e.g. 287 for P. aeruginosa)

    """
    structure_dir = os.path.join(output_path, organism_name, 'structures')
    output_path = os.path.join(structure_dir, 'uniprot_files')

    os.makedirs(output_path, exist_ok=True)
       
    # Download data from Uniprot, including strain and structure information
    uniptot_url = f"https://rest.uniprot.org/uniprotkb/stream?format=tsv&query=taxonomy_id:{specie_taxid}&fields=accession,id,reviewed,annotation_score,protein_name,organism_name,organism_id,length,xref_pdb,xref_alphafolddb,sequence"
    uniptot_file = os.path.join(output_path, f"uniprot_specie_taxid_{specie_taxid}_data.tsv")
    
    if not files.file_check(uniptot_file):
        print(f"Downloading metadata for Tax ID {specie_taxid}...")
        databases.download_with_progress(uniptot_url, uniptot_file)
    else:
        print(f"UniProt data for Tax ID {specie_taxid} already exists at {uniptot_file}. Skipping download.")

def parse_uniprot_species_data(uniptot_file, specie_taxid, strain_taxid):
    """
    Parse downloaded UniProt data into FASTA files for:
    1) Strain-specific proteins
    2) Proteins with PDB structures for the species
    3) Rest of species proteins (no PDB, not strain)

    :param uniptot_file: Path to the downloaded UniProt TSV file with species data
    :param specie_taxid: Species Taxonomy ID (e.g. 287 for P. aeruginosa)
    :param strain_taxid: Strain Taxonomy ID (e.g. 208964 for PAO1)
    """

    if files.file_check(uniptot_file) is False:
        print(f"Error: File {uniptot_file} does not exist or is empty.")
        raise FileNotFoundError(f'{uniptot_file} not found.')
    else:
        # Parse UniProt species data
        # Keep Entry and PDB columns as string to prevent scientific notation
        uniprot_df = pd.read_csv(uniptot_file, sep='\t', dtype={'Entry': str, 'PDB': str})

        # 1) Obtain strain specific data
        strain_df = uniprot_df[uniprot_df['Organism (ID)'] == strain_taxid]

        fasta_file = os.path.join(
            os.path.dirname(uniptot_file),
            f"uniprot_strain_taxid_{strain_taxid}.faa")
        with open(fasta_file, 'w') as fasta_out:
            for _, row in strain_df.iterrows():
                fasta_out.write(f">{row['Entry']}\n{row['Sequence']}\n")
        print(f"UniProt strain-specific FASTA file created: {fasta_file}")
        # 2) Obtain proteins with PDB structure data
        structure_df = uniprot_df[(uniprot_df['PDB'].notna())] 
        fasta_file_struct = os.path.join(
            os.path.dirname(uniptot_file),
            f"uniprot_PDB_structures_specie_taxid_{specie_taxid}.faa")
        with open(fasta_file_struct, 'w') as fasta_out:
            for _, row in structure_df.iterrows():
                fasta_out.write(f">{row['Entry']}\n{row['Sequence']}\n")
        print(f"UniProt PDB structure FASTA file created: {fasta_file_struct}")
        # 3) Obtain the rest of UniProt proteins for the species
        rest_mask = (~uniprot_df['Entry'].isin(strain_df['Entry']) &
                        ~uniprot_df['Entry'].isin(structure_df['Entry']))
        rest_df = uniprot_df[rest_mask]
        # Order rest_df by reviewed status
        rest_df = rest_df.sort_values(
            by=['Reviewed', 'Annotation'],
            ascending=[True, False])

        fasta_file_species_rest = os.path.join(
            os.path.dirname(uniptot_file),
            f"uniprot_species_taxid_{specie_taxid}_rest.faa")
        with open(fasta_file_species_rest, 'w') as fasta_out:
            for _, row in rest_df.iterrows():
                fasta_out.write(f">{row['Entry']}\n{row['Sequence']}\n")
        print(f"Uniprot species REST FASTA file created: {fasta_file_species_rest}")

def cluster_uniprot_specie(output_path, organism_name, specie_taxid):
    """
    Cluster uniprot proteins at 100% identity and a minimum alignment coverage of 90% using CD-HIT.
    This function uses the `run_cd_hit` function from the `programs` module.
    Clustered sequences are saved in a new .faa file.

    :param output_path: Directory of the oraganism output.
    :param organism_name: Name of organism.
    :param specie_taxid: Species Taxonomy ID.

    """
    uniprot_dir = os.path.join(output_path, organism_name, 'structures', 'uniprot_files')
    uniprot_species_rest_faa = os.path.join(uniprot_dir, f"uniprot_species_taxid_{specie_taxid}_rest.faa")
    output_cdhit_file = uniprot_species_rest_faa.replace('.faa', '_cdhit100.faa')

    if not files.file_check(output_cdhit_file):
        try:
            programs.run_cd_hit(
                input_fasta= uniprot_species_rest_faa,
                output_fasta= output_cdhit_file,
                identity= 1.0,
                aln_coverage_short= 0.9,
                aln_coverage_long= 0.9,
                use_global_seq_identity= True,
                accurate_mode= True,
                cpus= multiprocessing.cpu_count()
            )
        except Exception as e:
            logging.exception(f"Failed to run CD-HIT on file {uniprot_species_rest_faa}: {e}")
    else:
        print(f'Clustered uniprot species-level rest proteome already exists: {output_cdhit_file}')

def create_uniprot_blast_db (output_path, organism_name, specie_taxid, strain_taxid):
    
    """
    Runs NCBI makeblastdb against uniprot proteome. Do this for:
    1) Strain-specific proteome
    2) PDB structure proteome (specie-level)
    3) Rest of proteome (specie-level, clustered with CD-HIT)

    This function uses the `run_makeblastdb` function from the `programs` module.
    Database is saved in the structures directory.

    :param output_path: Directory of the oraganism output.
    :param organism_name: Name of organism.
    :param proteome_id: Uniprot proteome ID.
    """

    uniprot_dir = os.path.join(output_path, organism_name, 'structures', 'uniprot_files')

    # For strain-specific database
    uniprot_strain_faa = os.path.join(uniprot_dir, f"uniprot_strain_taxid_{strain_taxid}.faa")
    uniprot_strain_index_path = os.path.join(uniprot_dir, f'uniprot_strain_taxid_{strain_taxid}')
    
    blast_output_strain_path= os.path.join(uniprot_dir, f'uniprot_strain_taxid_{strain_taxid}_blast.tsv')

    # Check if strain-specific faa file exists and has sequences
    strain_seq_count = count_fasta_sequences(uniprot_strain_faa)
    strain_faa_exists = strain_seq_count > 0
    
    #Index
    if strain_faa_exists and not files.step_completed(blast_output_strain_path):
        print(f'Indexing uniprot strain-specific proteome for taxid {strain_taxid} ({strain_seq_count} sequences)')
    
        try:
            programs.run_makeblastdb(
            input= uniprot_strain_faa,
            output= uniprot_strain_index_path,
            title= f'uniprot_strain_taxid_{strain_taxid}',
            dbtype= 'prot'
            )
            print(f'Index built for strain uniprot proteome: uniprot_strain_taxid_{strain_taxid}')
        except Exception as e:
            logging.exception(f"Failed to run makeblastdb to file {uniprot_strain_faa}: {e}")
    elif strain_faa_exists:
        print(f'Index already exists for strain uniprot proteome: uniprot_strain_taxid_{strain_taxid}')
    else:
        print(f'WARNING: No strain-specific proteins found for taxid {strain_taxid} (file has {strain_seq_count} sequences). Skipping strain database creation and will use species-level data only.')

    # For PDB structure database
    uniprot_pdb_faa = os.path.join(uniprot_dir, f"uniprot_PDB_structures_specie_taxid_{specie_taxid}.faa")
    uniprot_pdb_index_path = os.path.join(uniprot_dir, f'uniprot_PDB_structures_specie_taxid_{specie_taxid}')
    
    blast_output_pdb_path= os.path.join(uniprot_dir, f'uniprot_PDB_structures_specie_taxid_{specie_taxid}_blast.tsv')

    #Index
    if not files.step_completed(blast_output_pdb_path):
        print(f'Indexing uniprot PDB structure proteome for taxid {specie_taxid}')
    
        try:
            programs.run_makeblastdb(
            input= uniprot_pdb_faa,
            output= uniprot_pdb_index_path,
            title= f'uniprot_PDB_structures_specie_taxid_{specie_taxid}',
            dbtype= 'prot'
            )
            print(f'Index built for PDB uniprot proteome: uniprot_PDB_structures_specie_taxid_{specie_taxid}')
        except Exception as e:
            logging.exception(f"Failed to run makeblastdb to file {uniprot_pdb_faa}: {e}")
    else:
        print(f'Index already exists for PDB uniprot proteome: uniprot_PDB_structures_specie_taxid_{specie_taxid}')
    
    # For rest of uniprot protein (specie-level)
    uniprot_species_rest_faa = os.path.join(uniprot_dir, f"uniprot_species_taxid_{specie_taxid}_rest_cdhit100.faa")
    uniprot_species_rest_index_path = os.path.join(uniprot_dir, f'uniprot_species_taxid_{specie_taxid}_rest_cdhit100')

    blast_output_species_rest_path= os.path.join(uniprot_dir, f'uniprot_species_taxid_{specie_taxid}_rest_cdhit100_blast.tsv')

    #Index
    if not files.step_completed(blast_output_species_rest_path):
        print(f'Indexing uniprot species-level rest proteome for taxid {specie_taxid}')

        try:
            programs.run_makeblastdb(
            input= uniprot_species_rest_faa,
            output= uniprot_species_rest_index_path,
            title= f'uniprot_species_taxid_{specie_taxid}_rest_cdhit100',
            dbtype= 'prot'
            )
            print(f'Index finished for species-level rest uniprot proteome: uniprot_species_taxid_{specie_taxid}_rest_cdhit100')
        except Exception as e:
            logging.exception(f"Failed to run makeblastdb to file {uniprot_species_rest_faa}: {e}")
    else:
        print(f'Index already exists for species-level rest uniprot proteome: uniprot_species_taxid_{specie_taxid}_rest_cdhit100')   

def uniprot_proteome_blast (output_path, organism_name, specie_taxid, strain_taxid, cpus=multiprocessing.cpu_count()):
    """
    Runs NCBI Blastp against uniprot proteome databases. Do this for:
    1) Strain-specific proteome
    2) PDB structure proteome (specie-level)
    3) Rest of proteome (specie-level, clustered with CD-HIT)
    This function uses the `run_blastp` function from the `programs` module. 
    Results are saved in a .tsv file in the structures/uniprot_files directory, with separate files for each database.

    :param output_path: Directory of the oraganism output.
    :param organism_name: Name of organism.
    :param specie_taxid: Species Taxonomy ID.
    :param strain_taxid: Strain Taxonomy ID.
    :param cpus: Number of threads (CPUs) to use in blast search.
    """

    uniprot_dir = os.path.join(output_path, organism_name, 'structures', 'uniprot_files')

    # Query: proteins from the organism genome
    organism_prot_seq_path = os.path.join(output_path, organism_name, 'genome', f'{organism_name}.faa')

    # For strain-specific database
    uniprot_strain_faa = os.path.join(uniprot_dir, f"uniprot_strain_taxid_{strain_taxid}.faa")
    uniprot_strain_index_path = os.path.join(uniprot_dir, f'uniprot_strain_taxid_{strain_taxid}')
    blast_output_strain_path= os.path.join(uniprot_dir, f'uniprot_strain_taxid_{strain_taxid}_blast.tsv')
    
    # Check if strain-specific faa file exists and has sequences
    strain_seq_count = count_fasta_sequences(uniprot_strain_faa)
    strain_faa_exists = strain_seq_count > 0
    
    if strain_faa_exists and not files.step_completed(blast_output_strain_path):
        print(f'Running blastp for {organism_name} and uniprot strain-specific proteome taxid {strain_taxid} ({strain_seq_count} sequences)')

        try:
            programs.run_blastp(
                blastdb= uniprot_strain_index_path,
                query= organism_prot_seq_path,
                output=blast_output_strain_path,
                evalue= '1e-5',
                outfmt= '6 std qcovhsp qcovs qlen slen',
                max_target_seqs = '5',
                cpus=cpus
            )
            print(f'Blastp finished for uniprot strain-specific proteome taxid {strain_taxid}')
            print(f'Blastp results saved in {blast_output_strain_path}.')

        except Exception as e:
            logging.exception(f"Failed to run blastp to file {uniprot_strain_index_path}: {e}")
    elif strain_faa_exists:
        print(f'Blastp results in {blast_output_strain_path}.')
    else:
        print(f'WARNING: No strain-specific proteins found for taxid {strain_taxid} (file has {strain_seq_count} sequences). Skipping strain BLAST and will use species-level data only.')
   
    # For PDB structure database
    uniprot_pdb_index_path = os.path.join(uniprot_dir, f'uniprot_PDB_structures_specie_taxid_{specie_taxid}')
    blast_output_pdb_path= os.path.join(uniprot_dir, f'uniprot_PDB_structures_specie_taxid_{specie_taxid}_blast.tsv')

    if not files.step_completed(blast_output_pdb_path):
        print(f'Runing blastp for {organism_name} and uniprot PDB structure proteome for taxid {specie_taxid}')

        try:
            programs.run_blastp(
                blastdb= uniprot_pdb_index_path,
                query= organism_prot_seq_path,
                output=blast_output_pdb_path,
                evalue= '1e-5',
                outfmt= '6 std qcovhsp qcovs qlen slen',
                max_target_seqs = '5',
                cpus=cpus
            )
            print(f'Blastp finished for uniprot PDB structure proteome for taxid {specie_taxid}')
            print(f'Blastp results saved in {blast_output_pdb_path}.')

        except Exception as e:
            logging.exception(f"Failed to run blastp to file {uniprot_pdb_index_path}: {e}")
    else:
        print(f'Blastp results in {blast_output_pdb_path}.')

    # For rest of uniprot protein (specie-level)
    uniprot_species_rest_index_path = os.path.join(uniprot_dir, f'uniprot_species_taxid_{specie_taxid}_rest_cdhit100')
    blast_output_species_rest_path= os.path.join(uniprot_dir, f'uniprot_species_taxid_{specie_taxid}_rest_cdhit100_blast.tsv')


    if not files.step_completed(blast_output_species_rest_path):
        print(f'Runing blastp for {organism_name} and uniprot Specie structure proteome for taxid {specie_taxid}')

        try:
            programs.run_blastp(
                blastdb= uniprot_species_rest_index_path,
                query= organism_prot_seq_path,
                output=blast_output_species_rest_path,
                evalue= '1e-5',
                outfmt= '6 std qcovhsp qcovs qlen slen',
                max_target_seqs = '5',
                cpus=cpus
            )
            print(f'Blastp finished for uniprot Specie structure proteome for taxid {specie_taxid}')
            print(f'Blastp results saved in {blast_output_species_rest_path}.')

        except Exception as e:
            logging.exception(f"Failed to run blastp to file {uniprot_species_rest_index_path}: {e}")
    else:
        print(f'Blastp results in {blast_output_species_rest_path}.')

def parse_best_result_blast (file, identity_cutoff=95, coverage_cutoff=90, subject_cov_cutoff=90, all_hits=False):
    """
    Parse blast output and return best hit per query based on identity and coverage.

    :param file: Path to blast output file.
    :param identity_cutoff: Minimum percentage identity to consider a hit. Default is 95.
    :param coverage_cutoff: Minimum query coverage to consider a hit. Default is 90.
    :param subject_cov_cutoff: Minimum subject coverage to consider a hit. Default is 90.
    :param all_hits: If True, return all hits that meet the criteria. If False, return only the best hit. Default is False.
    :return: Dictionary with query id as key and best subject id as value.
    """

    print(f'Reading blastp results for {file}.')

    # Check if file exists and has content
    if not os.path.exists(file) or os.path.getsize(file) == 0:
        print(f'WARNING: BLAST output file {file} is empty or does not exist. Returning empty results.')
        return {}

    try:
        blast_output_df = files.read_blast_output(file, len=True)
    except Exception as e:
        print(f'WARNING: Could not parse BLAST output file {file}: {e}. Returning empty results.')
        return {}
    
    # Check if dataframe is empty
    if blast_output_df.empty:
        print(f'WARNING: BLAST output file {file} contains no results. Returning empty results.')
        return {}

    blast_output_df['scov'] = (blast_output_df['length'] / blast_output_df['slen']) * 100
    # Apply filters
    blast_output_filtered_df = blast_output_df[(blast_output_df['pident'] >= identity_cutoff) & 
                                                (blast_output_df['qcovs'] >= coverage_cutoff) & 
                                                (blast_output_df['scov'] >= subject_cov_cutoff)]

    best_hits = {}

    for qseqid, group in blast_output_filtered_df.groupby('qseqid'):

        # Find the maximum identity value in the group
        max_identity = group['pident'].max()
        # Filter rows that have the maximum identity
        best_identity = group[group['pident'] == max_identity]

        # Find the maximum coverage value in the group
        max_coverage = best_identity['qcovs'].max()
        # Filter rows that have the maximum coverage
        best_results = best_identity[best_identity['qcovs'] == max_coverage]

        if all_hits:
            best_hits[qseqid] = best_results['sseqid'].tolist()
        else:
            best_hits[qseqid] = best_results['sseqid'].iloc[0]

    return best_hits

## ------------------- UNIPARC EXACT-IDENTITY FALLBACK ------------------- ##
#
# UniProtKB prunes redundant proteomes, so under-studied organisms lose entries
# (deletion reason: "Not part of a reference proteome"). The BLAST tiers above
# then find nothing, even when AlphaFold DB still serves a model of the exact
# same sequence under the withdrawn accession.
#
# This fallback recovers those cases without weakening the identity requirement:
# UniParc is keyed on the sequence itself (CRC64 checksum), so a hit is the same
# protein by definition, not a homolog and not a domain match. The AFDB model is
# accepted only when its sequence is byte-identical to the query.
#
# It runs after tiers 1-3 so that a BLAST hit against a PDB-bearing entry always
# wins: a near-identical experimental structure is worth more than an exact
# predicted one.

UNIPARC_SEARCH_URL = 'https://rest.uniprot.org/uniparc/search'
UNIPARC_ENTRY_URL = 'https://rest.uniprot.org/uniparc/{upi}.json'
ALPHAFOLD_PREDICTION_URL = 'https://alphafold.ebi.ac.uk/api/prediction/{accession}'

# Used only to build a download URL when the prediction API cannot be reached.
# The API is authoritative; this just keeps behaviour no worse than before.
ALPHAFOLD_FALLBACK_MODEL_VERSION = 6


def normalize_protein_sequence(sequence):
    """
    Normalize a protein sequence for exact comparison against UniParc/AFDB.

    Only whitespace and a trailing stop codon are removed; every residue is kept,
    because the whole point of this route is byte-level identity.

    :param sequence: Protein sequence.
    :return: Normalized sequence string.
    """
    return ''.join(str(sequence).split()).upper().rstrip('*')


def protein_sequence_checksum(sequence):
    """
    CRC64 checksum of a protein sequence, in the variant UniParc indexes on.

    This is the SWISS-PROT reflected CRC64 (polynomial 0xd800000000000000),
    not CRC64-ISO; Biopython implements exactly this one.

    :param sequence: Protein sequence.
    :return: Uppercase 16-character hexadecimal checksum.
    """
    from Bio.SeqUtils.CheckSum import crc64

    return crc64(normalize_protein_sequence(sequence)).replace('CRC-', '')


def _rest_get_json(url, params=None, timeout=30, retries=3, backoff=1):
    """
    GET a JSON document, retrying transient network failures.

    :param url: URL to request.
    :param params: Optional query parameters.
    :param timeout: Per-request timeout in seconds.
    :param retries: Number of attempts before giving up.
    :param backoff: Base seconds for linear backoff between attempts.
    :return: Parsed JSON, or None when the resource is absent or unusable.
    """
    for attempt in range(1, retries + 1):
        try:
            response = requests.get(
                url,
                params=params,
                timeout=timeout,
                headers={'Accept': 'application/json'},
            )
            # 404: no such model/entry. 400/410: identifier the API will not serve
            # (e.g. a UniParc UPI passed to AlphaFold DB). Neither is retryable.
            if response.status_code in (400, 404, 410):
                return None
            response.raise_for_status()
            return response.json()
        except (
            RequestsSSLError,
            SSLError,
            ConnectionError,
            Timeout,
            requests.HTTPError,
            ValueError,
        ) as exc:
            if attempt == retries:
                logging.warning(f'Giving up on {url} after {retries} attempts: {exc}')
                return None
            time.sleep(backoff * attempt)
    return None


def uniparc_entry_by_checksum(checksum, timeout=30, retries=3):
    """
    Resolve a sequence checksum to its UniParc entry, cross-references included.

    :param checksum: CRC64 checksum from protein_sequence_checksum.
    :param timeout: Per-request timeout in seconds.
    :param retries: Number of attempts per request.
    :return: UniParc entry dict, or None when the sequence is not in UniParc.
    """
    hits = _rest_get_json(
        UNIPARC_SEARCH_URL,
        params={'query': f'checksum:{checksum}', 'format': 'json'},
        timeout=timeout,
        retries=retries,
    )
    results = (hits or {}).get('results') or []
    if not results:
        return None

    upi = results[0].get('uniParcId')
    if not upi:
        return None

    # Search hits carry no cross-references; the entry endpoint is the one that
    # reports organism and 'active' per xref, which strain ranking needs.
    entry = _rest_get_json(
        UNIPARC_ENTRY_URL.format(upi=upi), timeout=timeout, retries=retries
    )
    if entry and entry.get('uniParcCrossReferences'):
        return entry
    return results[0]


def rank_uniparc_uniprot_xrefs(entry, specie_taxid, strain_taxid):
    """
    UniProtKB cross-references of a UniParc entry, ranked by taxonomic closeness.

    Tier 4 is the user's strain, tier 5 the species, tier 6 any other organism
    carrying the identical sequence. Active entries outrank inactive ones within
    a tier. Note that a UniParc entry lists whichever source records exist, so
    the user's strain is not always present even when the sequence matches.

    :param entry: UniParc entry dict.
    :param specie_taxid: Species-level NCBI Taxonomy ID.
    :param strain_taxid: Strain-level NCBI Taxonomy ID.
    :return: List of candidate dicts, best first.
    """
    ranked = []

    for xref in entry.get('uniParcCrossReferences') or []:
        if not str(xref.get('database', '')).startswith('UniProtKB'):
            continue
        accession = xref.get('id')
        if not accession:
            continue

        taxid = str((xref.get('organism') or {}).get('taxonId', ''))
        if taxid == str(strain_taxid):
            tier = 4
        elif taxid == str(specie_taxid):
            tier = 5
        else:
            tier = 6

        ranked.append(
            {
                'accession': accession,
                'taxid': taxid,
                'tier': tier,
                'active': bool(xref.get('active')),
                'database': xref.get('database'),
            }
        )

    ranked.sort(key=lambda c: (c['tier'], not c['active'], c['accession']))
    return ranked


def alphafold_model_file_url(accession, file_format='pdb', timeout=30, retries=3):
    """
    Current download URL for an AlphaFold model file.

    AlphaFold DB bumps the model version on every rebuild (v6 as of late 2025),
    so the filename cannot be hardcoded. The prediction API reports the current
    URL directly.

    :param accession: UniProt accession.
    :param file_format: Either 'pdb' or 'cif'.
    :param timeout: Per-request timeout in seconds.
    :param retries: Number of attempts per request.
    :return: URL string, or None when the API has no model or cannot be reached.
    """
    model = alphafold_model_for_accession(accession, timeout=timeout, retries=retries)
    if not model:
        return None

    url = model.get('cif_url' if file_format == 'cif' else 'pdb_url')
    if url:
        return url

    version = model.get('version')
    if version:
        return (
            f'https://alphafold.ebi.ac.uk/files/'
            f'AF-{accession}-F1-model_v{version}.{file_format}'
        )
    return None


def alphafold_model_for_accession(accession, timeout=30, retries=3):
    """
    AlphaFold DB model metadata for a UniProt accession.

    AFDB is keyed on UniProtKB accessions and rejects UniParc UPIs, so the
    accession is the only usable key. It keeps serving withdrawn accessions
    until the next rebuild drops them.

    :param accession: UniProt accession.
    :param timeout: Per-request timeout in seconds.
    :param retries: Number of attempts per request.
    :return: Dict with model metadata, or None when no model exists.
    """
    payload = _rest_get_json(
        ALPHAFOLD_PREDICTION_URL.format(accession=accession),
        timeout=timeout,
        retries=retries,
    )
    if not isinstance(payload, list) or not payload:
        return None

    model = payload[0]
    return {
        'sequence': model.get('uniprotSequence'),
        'plddt': model.get('globalMetricValue'),
        'version': model.get('latestVersion'),
        'cif_url': model.get('cifUrl'),
        'pdb_url': model.get('pdbUrl'),
    }


def uniparc_mapping_for_sequence(sequence, specie_taxid, strain_taxid, timeout=30, retries=3):
    """
    Map one protein sequence to a UniProt accession with an identical AFDB model.

    The AFDB model is verified residue-by-residue against the query, because a
    model is built for one sequence version: if the entry's sequence changed
    after the model was made, the model is of a different protein.

    :param sequence: Protein sequence of the user's gene.
    :param specie_taxid: Species-level NCBI Taxonomy ID.
    :param strain_taxid: Strain-level NCBI Taxonomy ID.
    :param timeout: Per-request timeout in seconds.
    :param retries: Number of attempts per request.
    :return: Dict describing the accepted mapping, or None.
    """
    query_seq = normalize_protein_sequence(sequence)
    if not query_seq:
        return None

    checksum = protein_sequence_checksum(query_seq)
    entry = uniparc_entry_by_checksum(checksum, timeout=timeout, retries=retries)
    if not entry:
        return None

    candidates = rank_uniparc_uniprot_xrefs(entry, specie_taxid, strain_taxid)

    for candidate in candidates:
        model = alphafold_model_for_accession(
            candidate['accession'], timeout=timeout, retries=retries
        )
        if not model:
            continue
        if normalize_protein_sequence(model.get('sequence') or '') != query_seq:
            logging.info(
                f"AlphaFold model for {candidate['accession']} does not match the query "
                f'sequence exactly; rejected.'
            )
            continue

        return {
            'uniprot_id': candidate['accession'],
            'uniparc_id': entry.get('uniParcId'),
            'checksum': checksum,
            'tier': candidate['tier'],
            'taxid': candidate['taxid'],
            'active': candidate['active'],
            'alphafold_version': model.get('version'),
            'plddt': model.get('plddt'),
            'sequence': query_seq,
        }

    return None


def uniparc_fallback_mapping(output_path, organism_name, specie_taxid, strain_taxid,
                             unmapped_loci, timeout=30, retries=3):
    """
    Run the UniParc exact-identity fallback for genes left unmapped by BLAST.

    :param output_path: Directory of the organism output.
    :param organism_name: Name of organism.
    :param specie_taxid: Species-level NCBI Taxonomy ID.
    :param strain_taxid: Strain-level NCBI Taxonomy ID.
    :param unmapped_loci: Locus tags with no UniProt ID from tiers 1-3.
    :param timeout: Per-request timeout in seconds.
    :param retries: Number of attempts per request.
    :return: Dict with locus_tag as key and mapping detail dict as value.
    """
    if not unmapped_loci:
        return {}

    proteome_path = os.path.join(
        output_path, organism_name, 'genome', f'{organism_name}.faa'
    )
    if not files.file_check(proteome_path):
        logging.warning(
            f'UniParc fallback skipped: proteome FASTA not found at {proteome_path}.'
        )
        print(f'WARNING: UniParc fallback skipped, {proteome_path} not found.')
        return {}

    wanted = set(unmapped_loci)
    sequences = {
        record.id: str(record.seq)
        for record in SeqIO.parse(proteome_path, 'fasta')
        if record.id in wanted
    }

    recovered = {}

    print(f'Running UniParc exact-identity fallback for {len(wanted)} unmapped genes...')

    for locus_tag in tqdm(sorted(wanted), desc='UniParc fallback'):
        sequence = sequences.get(locus_tag)
        if not sequence:
            logging.warning(f'No sequence found for {locus_tag} in {proteome_path}.')
            continue

        try:
            result = uniparc_mapping_for_sequence(
                sequence, specie_taxid, strain_taxid, timeout=timeout, retries=retries
            )
        except Exception as exc:
            # A fallback tier must never take down a mapping that already succeeded.
            logging.warning(f'UniParc fallback failed for {locus_tag}: {exc}')
            continue

        if result:
            recovered[locus_tag] = result
            print(
                f"  {locus_tag} -> {result['uniprot_id']} "
                f"(UniParc {result['uniparc_id']}, tier {result['tier']}, "
                f"taxid {result['taxid']}, plDDT {result['plddt']})"
            )

    uniprot_dir = os.path.join(output_path, organism_name, 'structures', 'uniprot_files')
    files.dict_to_json(
        uniprot_dir, f'uniparc_{organism_name}_fallback.json', recovered
    )

    logging.info(
        f'UniParc fallback recovered {len(recovered)} of {len(wanted)} unmapped genes.'
    )
    print(f'UniParc fallback recovered {len(recovered)} of {len(wanted)} unmapped genes.')

    return recovered


def uniparc_fallback_annotations(output_path, organism_name):
    """
    Build synthetic UniProt annotation records for UniParc-recovered accessions.

    UniProtKB serves a withdrawn accession as an empty document, so the normal
    annotation fetch returns nothing and the gene would be reported as having no
    structure. The sequence is known exactly (it is the user's own, verified
    identical to the model), which is all the structure summary needs.

    :param output_path: Directory of the organism output.
    :param organism_name: Name of organism.
    :return: Dict with UniProt accession as key and annotation dict as value.
    """
    fallback_path = os.path.join(
        output_path,
        organism_name,
        'structures',
        'uniprot_files',
        f'uniparc_{organism_name}_fallback.json',
    )

    if not files.file_check(fallback_path):
        return {}

    fallback = files.json_to_dict(fallback_path)
    annotations = {}

    for locus_tag, detail in fallback.items():
        accession = detail.get('uniprot_id')
        sequence = detail.get('sequence')
        if not accession or not sequence:
            continue

        annotations[accession] = {
            'Version': None,
            'Dataset': 'UniParc fallback',
            'Protein_name': None,
            'Locus_tag': locus_tag,
            'EC_number': None,
            'Refseq_ProtID': None,
            'AlphaFoldDB': accession,
            'PDB_id': None,
            'Sequence': sequence,
            'UniParc_id': detail.get('uniparc_id'),
            'UniParc_tier': detail.get('tier'),
            'UniParc_taxid': detail.get('taxid'),
            'UniProt_active': detail.get('active'),
            'AlphaFold_version': detail.get('alphafold_version'),
            'AlphaFold_plddt': detail.get('plddt'),
        }

    return annotations


def uniprot_proteome_mapping (output_path, organism_name, specie_taxid, strain_taxid, uniparc_fallback=False):

    """
    Map locus_tags to uniprot ids using blastp results for specie specific proteome.
    Follows this priorrity to asign uniprot ids:
    1) Look for proteins that have an structures in PDB (specie-level)
    2) Map proteins to strain-specific uniprot proteome
    3) Map proteins to rest of specie-level uniprot proteome (cross-strain search)
    4) UniParc exact-identity fallback, strain-level  (only if uniparc_fallback)
    5) UniParc exact-identity fallback, species-level (only if uniparc_fallback)

    Tiers 1-3 run first so a BLAST hit on a PDB-bearing entry always wins; the
    UniParc tiers only ever fill genes those tiers left unmapped.

    :param output_path: Directory of the oraganism output.
    :param organism_name: Name of organism.
    :param strain_taxid: Strain Taxonomy ID.
    :param uniparc_fallback: Resolve genes left unmapped by BLAST through UniParc,
        accepting only AlphaFold models of a byte-identical sequence (default False).
    :return: Dictionary with locus_tag as key and list of uniprot ids as values.

    """
    structure_dir = os.path.join(output_path, organism_name, 'structures')
    uniprot_dir = os.path.join(structure_dir, 'uniprot_files')
    
    # Blastp search result files
    # PDB
    blast_output_pdb_path= os.path.join(uniprot_dir, f'uniprot_PDB_structures_specie_taxid_{specie_taxid}_blast.tsv')
    # Strain specific 
    blast_output_strain_path= os.path.join(uniprot_dir, f'uniprot_strain_taxid_{strain_taxid}_blast.tsv')
    # Rest of Uniprot 
    blast_output_species_rest_path= os.path.join(uniprot_dir, f'uniprot_species_taxid_{specie_taxid}_rest_cdhit100_blast.tsv')

    # File with mapping IDs 
    proteome_ids_file = os.path.join(uniprot_dir, f'uniprot_{organism_name}_id_mapping.json')

    if not files.file_check(proteome_ids_file):
           
        # 1) Map with IDs with PDB structures
        if files.file_check(blast_output_pdb_path):
            parse_pdb = parse_best_result_blast (blast_output_pdb_path, 
                                    identity_cutoff=95, 
                                    coverage_cutoff=90,
                                    subject_cov_cutoff=90,
                                    all_hits=True)
        else:
            parse_pdb = {}
            logging.warning(f'No PDB BLAST results found. Continuing with strain/species-level data only.')
            print(f'WARNING: No PDB BLAST results found. Continuing with strain/species-level data only.')
        
        # 2) Map with IDs within the strain
        if files.file_check(blast_output_strain_path):
            parse_strain = parse_best_result_blast (blast_output_strain_path, 
                                    identity_cutoff=95, 
                                    coverage_cutoff=90,
                                    subject_cov_cutoff=90, 
                                    all_hits=False)
            logging.info(f'Mapped {len(parse_strain)} genes to strain-specific UniProt IDs')
            print(f'Mapped {len(parse_strain)} genes to strain-specific UniProt IDs')
        else:
            parse_strain = {}
            logging.warning(f'No strain-specific BLAST results found. Continuing with species-level data only.')
            print(f'WARNING: No strain-specific BLAST results found. Continuing with species-level data only.')
     
        # 3) Map with IDs within the specie
        # An empty output file is a valid result, not a failure: BLAST ran and found
        # no hits (e.g. every protein already matched the strain or PDB databases).
        # Only a genuinely absent file means the search never ran.
        if os.path.exists(blast_output_species_rest_path):
            parse_rest = parse_best_result_blast (blast_output_species_rest_path,
                                    identity_cutoff=95,
                                    coverage_cutoff=90,
                                    subject_cov_cutoff=90,
                                    all_hits=False)
            if not parse_rest:
                logging.warning('No species-level REST BLAST hits passed the thresholds. Continuing with PDB/strain mappings.')
                print('WARNING: No species-level REST BLAST hits passed the thresholds. Continuing with PDB/strain mappings.')
        else:
            logging.error(f'No species-level REST BLAST results found. Cannot proceed with mapping.')
            raise FileNotFoundError(f'{blast_output_species_rest_path} not found.')

        # Merge mapping results

        map_results = {}

        all_locus_tags = set(metadata.ref_gbk_locus(output_path, organism_name))
        for locus_tag in all_locus_tags:
            if locus_tag in parse_pdb:
                map_results[locus_tag] = parse_pdb[locus_tag]
            elif locus_tag in parse_strain:
                map_results[locus_tag] = parse_strain[locus_tag]
            elif locus_tag in parse_rest:
                map_results[locus_tag] = parse_rest[locus_tag]
            else:
                map_results[locus_tag] = None
                print(f'No UniProt ID found for {locus_tag}')

        # 4-5) UniParc exact-identity fallback for whatever BLAST could not map
        if uniparc_fallback:
            unmapped_loci = [lt for lt, value in map_results.items() if not value]
            if unmapped_loci:
                recovered = uniparc_fallback_mapping(
                    output_path, organism_name, specie_taxid, strain_taxid, unmapped_loci
                )
                for locus_tag, detail in recovered.items():
                    map_results[locus_tag] = detail['uniprot_id']
            else:
                logging.info('UniParc fallback not needed: BLAST mapped every gene.')
                print('UniParc fallback not needed: BLAST mapped every gene.')

        files.dict_to_json(uniprot_dir, f'uniprot_{organism_name}_id_mapping.json', map_results)
    else:
        map_results = files.json_to_dict(proteome_ids_file)
        print(f'IDs file in {proteome_ids_file}.')
    
    return map_results

def strain_accession_mapping(output_path, organism_name, strain_taxid):
    """
    Map locus_tags to their strain-proteome UniProt accession (tier 2 alone).

    The main mapping gives PDB-bearing species entries priority over the strain
    entry and keeps only those. When none of their PDB structures passes the
    reference cutoffs, the reference falls back to AlphaFold, and without this
    mapping that model would come from another strain even when the strain's own
    accession has one. create_summary_structure_table uses this mapping to prefer
    the strain model in that case. Same BLAST file and thresholds as tier 2.

    :param output_path: Directory of the organism output.
    :param organism_name: Name of organism.
    :param strain_taxid: Strain Taxonomy ID.
    :return: Dictionary locus_tag -> strain UniProt accession (empty if unavailable).
    """
    uniprot_dir = os.path.join(output_path, organism_name, 'structures', 'uniprot_files')
    blast_output_strain_path = os.path.join(uniprot_dir, f'uniprot_strain_taxid_{strain_taxid}_blast.tsv')
    if not files.file_check(blast_output_strain_path):
        return {}
    return parse_best_result_blast(blast_output_strain_path,
                                   identity_cutoff=95,
                                   coverage_cutoff=90,
                                   subject_cov_cutoff=90,
                                   all_hits=False)

def parse_resolution(res_str):
    """
    Converts resolution string to float (in Angstroms).
    """
    if not res_str:
        return None
    try:
        return float(str(res_str).split()[0])
    except Exception:
        return None

def parse_chain_string(chains_str):
    """
    Converts chain string from UniProt into list of (chain_id, start, end) tuples.
    
    Handles multiple formats from UniProt PDB chain annotations:
    - Single chain: "A=1-139" → [('A', 1, 139)]
    - Homooligomer (identical chains): "A/B/C=1-139" → [('A', 1, 139)]  # Only first chain
    - Fragmented protein (different subunits): "A=24-193, B=217-762" → [('A', 24, 193), ('B', 217, 762)]  # ALL chains
        Examples: Different chains: Uniprot ID Q9Y251 and PDB ID 5E9C. Same chain: Uniprot ID Q9Y265 and PDB ID 6K0R. 
    - Mixed format: "A/B=27-512, C/P=528-536" → [('A', 27, 512), ('C', 528, 536)]  # First from each group
    - Chain without range: "A" → [('A', None, None)]
    
    Strategy:
    - For chains separated by "/" (e.g., "A/B/C"): These are identical copies, select FIRST only
    - For chains separated by "," (e.g., "A=..., B=..."): These are different subunits, keep ALL
    
    :param chains_str: Chain string from UniProt (e.g., "A/B=1-100, C=101-200")
    :return: List of (chain_id, start, end) tuples representing unique functional chains.
    """

    def range_len(start, end):
        if start is None or end is None:
            return 0
        return max(0, end - start + 1)

    def overlap_len(a_start, a_end, b_start, b_end):
        if a_start is None or a_end is None or b_start is None or b_end is None:
            return 0
        return max(0, min(a_end, b_end) - max(a_start, b_start) + 1)

    def has_significant_overlap(frags, overlap_threshold=0.3):
        for i in range(len(frags)):
            for j in range(i + 1, len(frags)):
                _, a_start, a_end = frags[i]
                _, b_start, b_end = frags[j]
                ov = overlap_len(a_start, a_end, b_start, b_end)
                if ov <= 0:
                    continue
                len_a = range_len(a_start, a_end)
                len_b = range_len(b_start, b_end)
                denom = min(len_a, len_b) if min(len_a, len_b) > 0 else 0
                if denom and (ov / denom) >= overlap_threshold:
                    return True
        return False

    def pick_longest_fragment(frags):
        best = None
        best_len = -1
        for frag in frags:
            _, start, end = frag
            length = range_len(start, end)
            if length > best_len:
                best_len = length
                best = frag
        return [best] if best else frags


    if not chains_str:
        return []

    result = []
    
    # Split by comma first to handle different subunits 
    subunits = [s.strip() for s in str(chains_str).split(',')]
    
    for subunit in subunits:
        if not subunit:
            continue
            
        # Check if there's an equals sign (chain=range format)
        if '=' in subunit:
            chain_part, range_part = subunit.split('=', 1)
            chain_part = chain_part.strip()
            range_part = range_part.strip()
            
            # Handle multiple chains with same range (A/B/C=1-139)
            # These are identical - select FIRST chain only
            if '/' in chain_part:
                chains = [c.strip() for c in chain_part.split('/')]
                chain_id = chains[0]  # Select first chain from homooligomer
                print(f"    Homooligomer detected: '{chain_part}' → selecting chain {chain_id}")
            else:
                chain_id = chain_part
            
            # Parse range
            if '-' in range_part:
                try:
                    start_str, end_str = range_part.split('-', 1)
                    start = int(start_str.strip())
                    end = int(end_str.strip())
                except ValueError:
                    print(f"    Warning: Could not parse range '{range_part}', using None")
                    start = end = None
            else:
                # Single position
                try:
                    start = int(range_part.strip())
                    end = start  # Single residue
                except ValueError:
                    print(f"    Warning: Could not parse position '{range_part}', using None")
                    start = end = None
        else:
            # No range specified, just chain ID (may have slashes)
            if '/' in subunit:
                chains = [c.strip() for c in subunit.split('/')]
                chain_id = chains[0]
                print(f"    Multiple chains without range: '{subunit}' → selecting chain {chain_id}")
            else:
                chain_id = subunit.strip()
            start = end = None
        
        result.append((chain_id, start, end))
    
    if len(result) > 1 and has_significant_overlap(result, overlap_threshold=0.5):
        result = pick_longest_fragment(result)

    return result

def compute_coverage(start, end, seq_len):
    """
    Calculates coverage percentage given start, end, and sequence length.
    coverage = (end - start + 1) / seq_len * 100
    """
    if start is None or end is None or seq_len <= 0:
        return None
    covered = max(0, end - start + 1)
    return (covered / seq_len) * 100.0

def collect_structures_for_uniprot(uniprot_id, uni_info, resolution_cutoff = 3.5, coverage_cutoff = 40.0):
    """
    Given a Uniprot ID and its info dict from Uniprot,
    collects all structure entries (PDB and AlphaFold) and returns
    a list of dicts with structure information.
    
    If protein is fragmented in multiple chains, stores ALL chain IDs
    in the 'chain' field as a semicolon-separated string.
    
    :param uniprot_id: Uniprot accession ID.
    :param uni_info: Dict with Uniprot info.
    :param resolution_cutoff: Resolution (Å) above which AlphaFold is also added alongside PDB.
    :param coverage_cutoff: Minimum coverage (%) to consider a structure valid.
    :return: List of dicts with structure information.
    """

    if resolution_cutoff is None:
        logging.warning("  [WARNING] No resolution cutoff provided, using default of 3.5 Å.")
        resolution_cutoff = 3.5
    if coverage_cutoff is None:
        logging.warning("  [WARNING] No coverage cutoff provided, using default of 40%.")
        coverage_cutoff = 40.0

    seq = uni_info.get("Sequence", "")
    seq_len = len(seq)

    rows = []

    # --- PDBs ---
    pdb_entries = uni_info.get("PDB_id")
    good_pdb = 0  # Track if any PDB passes cutoffs

    if pdb_entries:

        best_by_id = {}

        for entry in pdb_entries:
            if not isinstance(entry, dict):
                continue
            pdb_id = entry.get("ID")
            if not pdb_id:
                continue

            existing = best_by_id.get(pdb_id, {})

            merged = dict(existing)
            merged.update({k: v for k, v in entry.items() if v is not None})
            best_by_id[pdb_id] = merged

        for pdb_id, entry in best_by_id.items():
            has_good_resolution_pdb = False
            has_good_coverage_pdb = False

            method = entry.get("method")
            resolution_str = entry.get("resolution")
            chains_str = entry.get("chains")

            resolution = parse_resolution(resolution_str)
            chain_info_list = parse_chain_string(chains_str)

            # Calculate correct coverage for fragmented proteins or single chains
            if chain_info_list:
                if len(chain_info_list) > 1:
                    
                    start = end = None  # Not a single continuous range

                    # Multiple different subunits
                    chain_ids = []
                    chain_lens = []
                    chain_starts = []
                    chain_ends = []
                    for chain_id, ch_start, ch_end in chain_info_list:
                        chain_starts.append(ch_start)
                        chain_ends.append(ch_end)
                        chain_ids.append(chain_id)
                        chain_lens.append((ch_end - ch_start + 1) if ch_start is not None and ch_end is not None else 0)
                    
                    coverage = sum(chain_lens) / seq_len * 100.0 if seq_len > 0 else None
                    if coverage > 100.0:
                        coverage = 100.0
                    start = min([s for s in chain_starts if s is not None], default=None)
                    end = max([e for e in chain_ends if e is not None], default=None)

                    # Repeated chain ids removed, in a fixed order: these are
                    # joined into the chain column of the summary table, and set
                    # iteration follows the hash seed, so the same entry would come
                    # out 'A;B;C' on one run and 'C;A;B' on the next.
                    chain_ids = sorted(set(chain_ids))
                    if chain_ids and len(chain_ids) > 1:
                        chain_id_str = ';'.join(chain_ids)
                    else:
                        chain_id_str = chain_ids[0]
                    
                    print(f"Protein fragmented detected for {pdb_id}: chains {chain_id_str}")

                else:
                    # Single chain or homooligomer
                    chain_id_str = chain_info_list[0][0]
                    start, end = chain_info_list[0][1], chain_info_list[0][2]
                    coverage = compute_coverage(start, end, seq_len)
            else:
                chain_id_str = None
                start = end = None
                coverage = None

            # Check if this PDB passes cutoffs (with the correct coverage)
            if resolution is not None and resolution <= resolution_cutoff:
                has_good_resolution_pdb = True
            
            if coverage is not None and coverage >= coverage_cutoff:
                has_good_coverage_pdb = True

            if has_good_resolution_pdb and has_good_coverage_pdb:
                good_pdb += 1            

            rows.append({
                "uniprot_id": uniprot_id,
                "structure_type": "PDB",
                "structure_id": pdb_id,
                "method": method,
                "resolution": resolution,
                "chain": chain_id_str,  # Can be "A;B;C" for fragmented proteins
                "residue_range": f"{start}-{end}" if start is not None and end is not None else None,
                "coverage": coverage,
                "sequence_length": seq_len,
                "is_reference": False,
            })

        # Add AlphaFold only if NO PDB passed the resolution/coverage cutoff
        if good_pdb == 0:
            af_id = uni_info.get("AlphaFoldDB")
            if not af_id:
                print(f"  [INFO] No AlphaFoldDB ID in UniProt for {uniprot_id}, will attempt direct AlphaFold download")
                af_id = uniprot_id  # Use UniProt ID as structure ID for fallback

            rows.append({
                "uniprot_id": uniprot_id,
                "structure_type": "AlphaFold",
                "structure_id": af_id,
                "method": "AlphaFold",
                "resolution": None,
                "chain": "A",
                "residue_range": f"1-{seq_len}" if seq_len > 0 else None,
                "coverage": 100.0 if seq_len > 0 else None,
                "sequence_length": seq_len,
                "is_reference": False,
            })
    else:
        # --- AlphaFold ---
        af_id = uni_info.get("AlphaFoldDB")
        if af_id:
            rows.append({
                "uniprot_id": uniprot_id,
                "structure_type": "AlphaFold",
                "structure_id": af_id,
                "method": "AlphaFold",
                "resolution": None,
                "chain": "A",
                "residue_range": f"1-{seq_len}" if seq_len > 0 else None,
                "coverage": 100.0 if seq_len > 0 else None,
                "sequence_length": seq_len,
                "is_reference": False,
            })
        else:
            # No AlphaFoldDB ID in UniProt, but we can still try to download from AlphaFold
            # using the UniProt ID directly (fallback mechanism)
            print(f"  [INFO] No AlphaFoldDB ID in UniProt for {uniprot_id}, will attempt direct AlphaFold download")
            rows.append({
                "uniprot_id": uniprot_id,
                "structure_type": "AlphaFold",
                "structure_id": uniprot_id,  # Use UniProt ID as structure ID for fallback
                "method": "AlphaFold",
                "resolution": None,
                "chain": "A",
                "residue_range": f"1-{seq_len}" if seq_len > 0 else None,
                "coverage": 100.0 if seq_len > 0 else None,
                "sequence_length": seq_len,
                "is_reference": False,
            })

    return rows

def _alphafold_fallback(structs, alphafold_idx, preferred_uniprot=None):
    """Return the AlphaFold index to use, preferring the given accession's model."""
    if preferred_uniprot:
        for i in alphafold_idx:
            if structs[i].get("uniprot_id") == preferred_uniprot:
                return i
    return alphafold_idx[0]

def select_reference_structure(structs, resolution_cutoff=3.5, coverage_cutoff=40.0, preferred_uniprot=None):
    """
    Given a list of structure dicts (from collect_structures_for_uniprot),
    selects the best structure to use as reference according to new criteria:
    
    Reference structure have BOTH:
      - Resolution <= resolution_cutoff (default 3.5Å)
      - Coverage >= coverage_cutoff (default 40%)

    Both limits are inclusive, so a structure at exactly 3.5 Å and exactly 40%
    coverage qualifies. The text here used to say '<' and '>', which did not
    match passes_cutoffs below; the behaviour is what selects structures today,
    so the description was the part that was wrong.
    
    Selection priority from PDB structures that pass both cutoffs.
    Always X-ray has priority over EM:
      1) X-ray or EM with res <= 2Å → pick highest coverage (tie-break by lowest resolution)
      2) X-ray or EM with res 2-2.5Å → pick highest coverage (tie-break by lowest resolution)
      3) X-ray or EM with res 2.5-3.5Å → prefer coverage > 70%, then pick best resolution
    
    If no PDB passes cutoffs:
      4) Use AlphaFold if available, the preferred_uniprot model first
      5) If no AlphaFold in dict, use UniProt ID as fallback

    :param structs: List of structure dicts.
    :param resolution_cutoff: Maximum resolution (Å) to consider (default 3.5).
    :param coverage_cutoff: Minimum coverage (%) to consider (default 40).
    :param preferred_uniprot: Accession whose AlphaFold model wins the AlphaFold
        fallback (the strain's own entry); PDB selection is unaffected.
    :return: Index of selected structure, or None.
    """
    if not structs:
        return None

    def method_class(s):
        """
        Classify method into 'xray', 'em', 'alphafold', or 'other'.
        """
        m = (s.get("method") or "").lower()
        if "x-ray" in m or "xray" in m or "x-ray diffraction" in m:
            return "xray"
        if "em" in m or "electron microscopy" in m:
            return "em"
        if "alphafold" in m:
            return "alphafold"
        return "other"

    # Separate structures by type
    pdb_xray_idx = []
    pdb_em_idx = []
    alphafold_idx = []

    for i, s in enumerate(structs):
        mclass = method_class(s)
        stype = s.get("structure_type")
        if stype == "PDB":
            if mclass == "xray":
                pdb_xray_idx.append(i)
            elif mclass == "em":
                pdb_em_idx.append(i)
        elif stype == "AlphaFold":
            alphafold_idx.append(i)

    # Filter PDB structures that pass BOTH cutoffs (resolution AND coverage)
    def passes_cutoffs(idx):
        s = structs[idx]
        res = s.get("resolution")
        cov = s.get("coverage")
        if res is None or cov is None:
            return False
        return res <= resolution_cutoff and cov >= coverage_cutoff

    eligible_xray = [i for i in pdb_xray_idx if passes_cutoffs(i)]
    eligible_em = [i for i in pdb_em_idx if passes_cutoffs(i)]
    eligible_pdb = eligible_xray + eligible_em

    if not eligible_pdb:
        # No PDB passes cutoffs, use AlphaFold if available
        if alphafold_idx:
            return _alphafold_fallback(structs, alphafold_idx, preferred_uniprot)
        # If no AlphaFold, return None (caller will handle UniProt ID fallback)
        return None

    # Categorize eligible PDB structures by resolution range
    ultra_high_res = []  # res <= 2Å
    high_res = []        # 2Å < res <= 2.5Å
    good_res = []        # 2.5Å < res <= resolution_cutoff

    for idx in eligible_pdb:
        res = structs[idx].get("resolution")
        if res <= 2.0:
            ultra_high_res.append(idx)
        elif res <= 2.5:
            high_res.append(idx)
        else:
            good_res.append(idx)

    # 1) Prefer X-ray < 2Å with highest coverage (tie-break by lowest resolution)
    ultra_high_xray = [i for i in ultra_high_res if i in eligible_xray]
    if ultra_high_xray:
        # Pick highest coverage, then lowest resolution
        best = max(ultra_high_xray, key=lambda i: (structs[i].get("coverage") or 0, -structs[i].get("resolution") or 0))
        return best

    # 2) If no X-ray < 2Å, prefer EM < 2Å with highest coverage (tie-break by lowest resolution)
    ultra_high_em = [i for i in ultra_high_res if i in eligible_em]
    if ultra_high_em:
        # Pick highest coverage, then lowest resolution
        best = max(ultra_high_em, key=lambda i: (structs[i].get("coverage") or 0, -structs[i].get("resolution") or 0))
        return best

    # 3) If no structures < 2Å, check 2-2.5Å range → pick highest coverage (tie-break by lowest resolution), X-ray first, then EM
    high_res_xray = [i for i in high_res if i in eligible_xray]
    if high_res_xray:
        best = max(high_res_xray, key=lambda i: (structs[i].get("coverage") or 0, -structs[i].get("resolution") or 0))
        return best
    
    high_res_em = [i for i in high_res if i in eligible_em]
    if high_res_em:
        best = max(high_res_em, key=lambda i: (structs[i].get("coverage") or 0, -structs[i].get("resolution") or 0))
        return best

    # 4) If no structures <= 2.5Å, use any eligible PDB 2.5-3.5Å → prefer coverage > 70%, then pick best resolution (X-ray first, then EM)
    good_res_xray = [i for i in good_res if i in eligible_xray]
    if good_res_xray:
        # Prefer structures with coverage > 70% if available
        high_cov_xray = [i for i in good_res_xray if structs[i].get("coverage", 0) > 70]
        if high_cov_xray:
            best = min(high_cov_xray, key=lambda i: structs[i].get("resolution") or float("inf"))
        else:
            best = min(good_res_xray, key=lambda i: structs[i].get("resolution") or float("inf"))
        return best
    
    good_res_em = [i for i in good_res if i in eligible_em]
    if good_res_em:
        # Prefer structures with coverage > 70% if available
        high_cov_em = [i for i in good_res_em if structs[i].get("coverage", 0) > 70]
        if high_cov_em:
            best = min(high_cov_em, key=lambda i: structs[i].get("resolution") or float("inf"))
        else:
            best = min(good_res_em, key=lambda i: structs[i].get("resolution") or float("inf"))
        return best

    # Fallback (shouldn't reach here if eligible_pdb is not empty)
    if alphafold_idx:
        return _alphafold_fallback(structs, alphafold_idx, preferred_uniprot)
    
    return None

def create_subfolder_structures(output_path, organism_name):
    """
    Create structures subfolder within structure folder.
    Create one folder per locus_tag and one per UniProt ID.

    :param output_path: Directory of the oraganism output.
    :param organism_name: Name of organism.
    """
    structure_dir = os.path.join(output_path, organism_name, 'structures')
    proteome_ids_file = os.path.join(structure_dir, 'uniprot_files', f'uniprot_{organism_name}_id_mapping.json')

    if files.file_check(proteome_ids_file):
        print(f'Creating subfolders for structures in {structure_dir}...')
        map_results = files.json_to_dict(proteome_ids_file)
        
        for locus_tag in map_results.keys():
            locus_tag_dir = os.path.join(structure_dir, locus_tag)
            os.makedirs(locus_tag_dir, exist_ok=True)

            uniprot_ids = map_results[locus_tag]
            if uniprot_ids:
                if isinstance(uniprot_ids, list):
                    for uniprot_id in uniprot_ids:
                        uniprot_dir = os.path.join(locus_tag_dir, uniprot_id)
                        os.makedirs(uniprot_dir, exist_ok=True)
                else:
                    uniprot_dir = os.path.join(locus_tag_dir, uniprot_ids)
                    os.makedirs(uniprot_dir, exist_ok=True)
    else:
        raise FileNotFoundError(f'{proteome_ids_file} not found.')

def create_summary_structure_table(batch_annotations, mapping_dict, locus_tag, resolution_cutoff = 3.5, coverage_cutoff = 40.0, strain_accession=None):
    """
    Create a summary table with structure information for a locus_tag.
    Only ONE structure will be marked as reference across all UniProt IDs.

    Priority for reference selection:
    1. Best PDB structure passing the cutoffs, across all mapped UniProt IDs
    2. Otherwise AlphaFold: the strain accession's model if available, else the
       first mapped accession's model

    :param mapping_dict: Dictionary mapping locus_tags to UniProt IDs.
    :param batch_annotations: Dictionary with UniProt annotations for all UniProt IDs.
    :param locus_tag: Locus tag to create summary for.
    :param resolution_cutoff: Resolution (Å) above to consider a PDB valid reference.
    :param coverage_cutoff: Minimum coverage (%) to consider a structure valid.
    :param strain_accession: Strain-proteome accession of the locus (see
        strain_accession_mapping). Its structures are added only when no mapped
        PDB qualifies, so loci with a PDB reference are unchanged.

    :return: DataFrame with structure summary.
    """
    uniprot_id = None

    summary_data = []
    uniprot_ids = mapping_dict.get(locus_tag)

    if uniprot_ids:
        # Normalize to list
        if not isinstance(uniprot_ids, list):
            uniprot_ids = [uniprot_ids]
        
        # Collect all structures from all UniProt IDs
        for uniprot_id in uniprot_ids:    
            if uniprot_id in batch_annotations:
                uni_info = batch_annotations[uniprot_id]
                structures_info = collect_structures_for_uniprot(uniprot_id, uni_info, resolution_cutoff, coverage_cutoff)
                for struct in structures_info:
                    summary_data.append(struct)
            else:
                print(f'  Warning: No annotations found for UniProt ID {uniprot_id}')

        # The mapped accessions can come from another strain because they carry
        # PDB entries. When none of those entries qualifies as reference, the
        # strain's own AlphaFold model is preferred over another strain's model.
        if strain_accession and strain_accession not in uniprot_ids:
            ref_idx = select_reference_structure(summary_data, resolution_cutoff, coverage_cutoff)
            falls_back = ref_idx is None or summary_data[ref_idx].get("structure_type") == "AlphaFold"
            if falls_back:
                if strain_accession in batch_annotations:
                    summary_data.extend(collect_structures_for_uniprot(
                        strain_accession, batch_annotations[strain_accession], resolution_cutoff, coverage_cutoff))
                else:
                    print(f'  Warning: No annotations found for strain UniProt ID {strain_accession}')


    if summary_data:
        # Select ONE reference structure across ALL UniProt IDs for this locus_tag
        ref_idx = select_reference_structure(summary_data, resolution_cutoff, coverage_cutoff,
                                             preferred_uniprot=strain_accession)
        if ref_idx is not None:
            summary_data[ref_idx]["is_reference"] = True
            print(f'  Selected reference: {summary_data[ref_idx]["structure_id"]} (UniProt: {summary_data[ref_idx]["uniprot_id"]})')
        else:
            print(f'  Warning: No reference structure selected for {locus_tag}.')

        summary_df = pd.DataFrame(summary_data)
    else:
        summary_data.append({
        "locus_tag": locus_tag,
        "uniprot_id": uniprot_id,
        "structure_type": "No structure found",
        "structure_id": "NONE",
        "method": None,
        "resolution": None,
        "chain": None,
        "residue_range": None,
        "coverage": None,
        "sequence_length": None,
        "is_reference": False
         })

        print(f'  No structure data found for {locus_tag}.')
        summary_df = pd.DataFrame(summary_data)

    return summary_df

def create_summary_structure_file(output_path, organism_name, resolution_cutoff= 3.5, coverage_cutoff=40.0, strain_taxid=None):

    """
    Create a TSV summary file with structure information for each locus_tag.
    The table includes:
    - uniprot_id
    - AlphaFold ID
    - PDB IDs

    :param output_path: Directory of the oraganism output.
    :param organism_name: Name of organism.
    :param resolution_cutoff: Resolution (Å) above to consider a PDB valid reference.
    :param coverage_cutoff: Minimum coverage (%) to consider a structure valid.
    :param strain_taxid: Strain Taxonomy ID. When given, loci whose mapped PDB
        entries do not qualify as reference use the strain accession's AlphaFold
        model (see create_summary_structure_table). Existing summaries are kept.

    """
    structure_dir = os.path.join(output_path, organism_name, 'structures')
    uniprot_files_dir = os.path.join(structure_dir, 'uniprot_files')
    proteome_ids_file = os.path.join(uniprot_files_dir, f'uniprot_{organism_name}_id_mapping.json')

    if not files.file_check(proteome_ids_file):
        raise FileNotFoundError(f'{proteome_ids_file} not found.')

    map_results = files.json_to_dict(proteome_ids_file)

    print(f'Creating structure summary table for each locus_tag in {structure_dir}...')

    all_uniprot_ids = []

    for uniprot_ids in map_results.values():
        if isinstance(uniprot_ids, list):
            all_uniprot_ids.extend(uniprot_ids)
        elif uniprot_ids:
            all_uniprot_ids.append(uniprot_ids)

    # Remove None and duplicates
    all_uniprot_ids = [uid for uid in all_uniprot_ids if uid]
    all_uniprot_ids = list(set(all_uniprot_ids))

    # Fetch all annotations at once
    if not files.file_check(os.path.join(structure_dir, 'uniprot_files', f'uniprot_{organism_name}_annotations.json')):
        print(f'Fetching UniProt annotations for {len(set(all_uniprot_ids))} unique UniProt IDs...')
        batch_annotations = uniprot_protein_annotations_batch(list(set(all_uniprot_ids)))
        files.dict_to_json(uniprot_files_dir, f'uniprot_{organism_name}_annotations.json', batch_annotations)
    else:
        batch_annotations = files.json_to_dict(os.path.join(uniprot_files_dir, f'uniprot_{organism_name}_annotations.json'))
        print(f'UniProt annotations file found for {len(batch_annotations)} UniProt IDs.')

    # Strain accessions are candidates only for loci mapped to other entries, and
    # only summaries still to be built need them, so fetch just those annotations.
    strain_map = strain_accession_mapping(output_path, organism_name, strain_taxid) if strain_taxid else {}
    missing_strain_ids = set()
    for locus_tag, strain_id in strain_map.items():
        mapped = map_results.get(locus_tag)
        mapped = mapped if isinstance(mapped, list) else [mapped]
        summary_table_path = os.path.join(structure_dir, locus_tag, f"{locus_tag}_structure_summary.tsv")
        if (strain_id and strain_id not in mapped and strain_id not in batch_annotations
                and not files.file_check(summary_table_path)):
            missing_strain_ids.add(strain_id)
    if missing_strain_ids:
        print(f'Fetching UniProt annotations for {len(missing_strain_ids)} strain UniProt IDs...')
        fetched = uniprot_protein_annotations_batch(sorted(missing_strain_ids))
        if fetched:
            batch_annotations.update(fetched)
            files.dict_to_json(uniprot_files_dir, f'uniprot_{organism_name}_annotations.json', batch_annotations)

    # Accessions recovered through UniParc may be withdrawn from UniProtKB, which
    # serves them as an empty document. Supply their records from the fallback
    # results so the structure summary can still be built.
    uniparc_annotations = uniparc_fallback_annotations(output_path, organism_name)
    for accession, annotation in uniparc_annotations.items():
        if accession not in batch_annotations:
            batch_annotations[accession] = annotation
            print(f'Using UniParc fallback annotation for {accession}.')

    for locus_tag in tqdm(map_results.keys(), desc='Locus tags'):
        
        summary_table_path = os.path.join(structure_dir, locus_tag, f"{locus_tag}_structure_summary.tsv")

        if not files.file_check(summary_table_path):
            
            summary_df = create_summary_structure_table(batch_annotations, map_results, locus_tag, resolution_cutoff, coverage_cutoff,
                                                        strain_accession=strain_map.get(locus_tag))
            if not summary_df.empty:
                # Ensure structure_id is stored as string to prevent scientific notation issues
                summary_df['structure_id'] = summary_df['structure_id'].astype(str)
                # A strain accession added here has no folder from create_subfolder_structures
                for added_id in summary_df['uniprot_id'].dropna().unique():
                    if isinstance(added_id, str) and added_id:
                        os.makedirs(os.path.join(structure_dir, locus_tag, added_id), exist_ok=True)
                summary_df.to_csv(summary_table_path, sep='\t', index=False, quoting=csv.QUOTE_NONNUMERIC)
            else:
                print(f'No structure data found for {locus_tag}')

        else:
            logging.info(f'Structure summary table already exists for {locus_tag}.')


##  ------------------- Download structures functions ------------------- ## 
def get_structure_PDB (output_path, PDB_id):
    """
    Download structure from PDB. Returns True if successful.
    
    :param output_path: Output directory path.
    :param PDB_id: ID of PDB structure.

    :return: True if successful, False otherwise.
    """
    res = False
    file_path = os.path.join(output_path, f"PDB_{PDB_id}.pdb")

    if not files.file_check(file_path):

        pdb_url = f"https://files.rcsb.org/download/{PDB_id}.pdb"

        for attempt in range(3):
            try:
                response = requests.get(pdb_url, timeout=30)
                if response.status_code == 200:
                    # Verify we got content
                    if len(response.content) > 0:
                        with open(file_path, 'wb') as file:
                            file.write(response.content)
                        # Verify file was written successfully
                        if os.path.exists(file_path) and os.path.getsize(file_path) > 0:
                            print(f"Downloaded {PDB_id}.pdb.")
                            res = True
                            break
                        else:
                            print(f"Warning: File {file_path} not written correctly, retrying...")
                    else:
                        print(f"Warning: Empty content received for {PDB_id}.pdb")
                elif response.status_code == 404:
                    # 404 means PDB format doesn't exist, no point retrying
                    print(f"PDB format not available for {PDB_id} (404).")
                    break
                else:
                    print(f"Failed to download .pdb for {PDB_id}, status code: {response.status_code}")
            except requests.exceptions.RequestException as e:
                print(f'Failed to download .pdb for {PDB_id}, attempt {attempt + 1}/3: {e}')
            
            if attempt == 2 and not res:
                print(f"Failed to download .pdb for {PDB_id} after 3 attempts.")
    else:
        print(f"PDB file {file_path} already exists.")
        res = True
    return res

def get_structure_CIF (output_path, PDB_id):
    """
    Download structure from PDB in CIF format. Returns True if successful.
    
    :param output_path: Output directory path.
    :param PDB_id: ID of PDB structure.

    :return: True if successful, False otherwise.
    """
    res = False
    file_path = os.path.join(output_path, f"PDB_{PDB_id}.cif")

    if not files.file_check(file_path):

        pdb_url = f"https://files.rcsb.org/download/{PDB_id}.cif"

        for attempt in range(3):
            try:
                response = requests.get(pdb_url, timeout=30)
                if response.status_code == 200:
                    # Verify we got content
                    if len(response.content) > 0:
                        with open(file_path, 'wb') as file:
                            file.write(response.content)
                        # Verify file was written successfully
                        if os.path.exists(file_path) and os.path.getsize(file_path) > 0:
                            print(f"Downloaded {PDB_id}.cif.")
                            res = True
                            break
                        else:
                            print(f"Warning: File {file_path} not written correctly, retrying...")
                    else:
                        print(f"Warning: Empty content received for {PDB_id}.cif")
                elif response.status_code == 404:
                    # 404 means structure doesn't exist at all
                    print(f"Structure {PDB_id} not found (404).")
                    break
                else:
                    print(f"Failed to download .cif for {PDB_id}, status code: {response.status_code}")
            except requests.exceptions.RequestException as e:
                print(f'Failed to download .cif for {PDB_id}, attempt {attempt + 1}/3: {e}')
            
            if attempt == 2 and not res:
                print(f"Failed to download .cif for {PDB_id} after 3 attempts.")
    else:
        print(f"CIF file {file_path} already exists.")
        res = True

    return res

def get_structure_alphafold(output_path, uniprot_id):
    """
    Download structure from AlphaFold. Returns True if successful.
    
    :param output_path: Output directory path.
    :param uniprot_id: ID of UniProt with AlphaFold structure.

    :return: True if successful, False otherwise.
    """

    res = False
    file_path = os.path.join(output_path, f"AF_{uniprot_id}.pdb")

    if not files.file_check(file_path):

        # Resolve the current model URL instead of pinning a version. If the API
        # is unreachable, fall back to the last known version so behaviour is no
        # worse than the previous hardcoded URL; a genuine 404 is still handled
        # by the loop below, so a transient API failure cannot be mistaken for
        # "no prediction exists".
        alphafold_url = alphafold_model_file_url(uniprot_id, file_format='pdb')
        if not alphafold_url:
            alphafold_url = (
                f'https://alphafold.ebi.ac.uk/files/'
                f'AF-{uniprot_id}-F1-model_v{ALPHAFOLD_FALLBACK_MODEL_VERSION}.pdb'
            )

        for attempt in range(3):
            try: 
                response = requests.get(alphafold_url, timeout=30)
                if response.status_code == 200:
                    # Verify we got content
                    if len(response.content) > 0:
                        with open(file_path, 'wb') as file:
                            file.write(response.content)
                        # Verify file was written successfully
                        if os.path.exists(file_path) and os.path.getsize(file_path) > 0:
                            print(f"Downloaded AlphaFold model {uniprot_id}.")
                            res = True
                            break
                        else:
                            print(f"Warning: File {file_path} not written correctly, retrying...")
                    else:
                        print(f"Warning: Empty content received for AlphaFold {uniprot_id}")
                elif response.status_code == 404:
                    # 404 means AlphaFold prediction doesn't exist for this UniProt ID
                    print(f"AlphaFold prediction not available for {uniprot_id} (404).")
                    marker_path = os.path.join(output_path, f".no_af_{uniprot_id}")
                    with open(marker_path, "w") as fh:
                        fh.write("404")
                    break

                else:
                    print(f"Failed to download AlphaFold for {uniprot_id}, status code: {response.status_code}")
            except requests.exceptions.RequestException as e:
                print(f"Failed to download AlphaFold prediction for {uniprot_id}, attempt {attempt + 1}/3: {e}")
            
            if attempt == 2 and not res:
                print(f"Failed to download AlphaFold prediction for {uniprot_id} after 3 attempts.")
    else:
        print(f"AlphaFold file {file_path} already exists.")
        res = True
    return res

def download_single_structure(structure_dir, locus_tag):
    """
    Download structures for a single locus_tag based on the summary table.
    Priority: Download .pdb if available, otherwise download .cif (for cryo-EM structures).
    :param structure_dir: Directory of the structures.
    :param locus_tag: Locus tag identifier.
    
    """

    summary_table_path = os.path.join(structure_dir, locus_tag, f"{locus_tag}_structure_summary.tsv")

    if files.file_check(summary_table_path):
        # Read structure_id as string to prevent scientific notation (e.g., 3E59 -> 3e+59)
        # Keep "NA" as string (valid chain name) instead of treating it as NaN
        summary_df = pd.read_csv(summary_table_path, sep='\t', dtype={'structure_id': str, 'uniprot_id': str, 'chain': str}, keep_default_na=False, na_values=['', '#N/A', '#N/A N/A', '#NA', '-1.#IND', '-1.#QNAN', '-NaN', '-nan', '1.#IND', '1.#QNAN', '<NA>', 'N/A', 'NULL', 'NaN', 'n/a', 'nan', 'null'])

        uniprot_ids = summary_df['uniprot_id'].unique()

        for uniprot_id in uniprot_ids:

            if uniprot_id and isinstance(uniprot_id, str):
                    
                uniprot_dir = os.path.join(structure_dir, locus_tag, uniprot_id)

                struct_rows = summary_df[summary_df['uniprot_id'] == uniprot_id]

                for _, row in struct_rows.iterrows():
                    struct_type = row['structure_type']
                    struct_id = row['structure_id']

                    if struct_type == 'PDB':
                        # Define file paths
                        pdb_file_path = os.path.join(uniprot_dir, f"PDB_{struct_id}.pdb")
                        cif_file_path = os.path.join(uniprot_dir, f"PDB_{struct_id}.cif")
                        
                        # Check if we already have a valid structure file
                        # Use try-except to handle potential race conditions or filesystem issues
                        try:
                            pdb_exists = files.file_check(pdb_file_path) and os.path.getsize(pdb_file_path) > 0
                        except OSError:
                            pdb_exists = False
                        
                        try:
                            cif_exists = files.file_check(cif_file_path) and os.path.getsize(cif_file_path) > 0
                        except OSError:
                            cif_exists = False
                        
                        if pdb_exists or cif_exists:
                            continue
                        
                        # Try PDB format first
                        success_pdb = get_structure_PDB(uniprot_dir, struct_id)
                        
                        # If PDB fails, try CIF (common for cryo-EM structures)
                        if not success_pdb:
                            print(f"  PDB format not available for {struct_id}, trying CIF format...")
                            success_cif = get_structure_CIF(uniprot_dir, struct_id)
                            
                            if not success_cif:
                                print(f"  Warning: Could not download {struct_id} in either PDB or CIF format.")

                    elif struct_type == 'AlphaFold':
                        # Check and download AlphaFold structure
                        # Note: This handles both cases:
                        # 1. AlphaFoldDB ID from UniProt API
                        # 2. Fallback attempt using UniProt ID directly when no AlphaFoldDB ID was found
                        af_file_path = os.path.join(uniprot_dir, f"AF_{uniprot_id}.pdb")
                        
                        # Check if we already have a valid AlphaFold file
                        try:
                            af_exists = files.file_check(af_file_path) and os.path.getsize(af_file_path) > 0
                        except OSError:
                            af_exists = False
                        
                        if not af_exists:
                            # Download using UniProt ID (works for both explicit and fallback cases)
                            success_af = get_structure_alphafold(uniprot_dir, uniprot_id)
                            if not success_af:
                                print(f"  Warning: Could not download AlphaFold model for {uniprot_id}.")
        
        # Remove AlphaFold rows only when we have an explicit 404 marker
        af_rows = summary_df[summary_df['structure_type'] == 'AlphaFold']
        if not af_rows.empty:
            drop_idx = []
            for idx, row in af_rows.iterrows():
                af_uniprot_id = row['uniprot_id']
                if not af_uniprot_id or not isinstance(af_uniprot_id, str) or pd.isna(af_uniprot_id):
                    continue

                af_uniprot_dir = os.path.join(structure_dir, locus_tag, af_uniprot_id)
                af_file_path = os.path.join(af_uniprot_dir, f"AF_{af_uniprot_id}.pdb")
                marker_path = os.path.join(af_uniprot_dir, f".no_af_{af_uniprot_id}")

                try:
                    af_exists = files.file_check(af_file_path) and os.path.getsize(af_file_path) > 0
                except OSError:
                    af_exists = False

                if (not af_exists) and files.file_check(marker_path):
                    drop_idx.append(idx)

            if drop_idx:
                summary_df = summary_df.drop(index=drop_idx)
                summary_df.to_csv(summary_table_path, sep='\t', index=False, quoting=csv.QUOTE_NONNUMERIC)
                print(f'Updated structure summary table for {locus_tag} after removing unavailable AlphaFold entries.')

    else:
        print(f'Structure summary table not found for {locus_tag}, skipping download check.')

def download_structures(output_path, organism_name):

    """
    Download structures for each locus_tag based on the summary table.
    
    Priority: Download .pdb if available, otherwise download .cif (for cryo-EM structures).
    
    :param output_path: Directory of the oraganism output.
    :param organism_name: Name of organism.

    """
    structure_dir = os.path.join(output_path, organism_name, 'structures')
    
    all_locus_tags = metadata.ref_gbk_locus(output_path, organism_name)

    for locus_tag in tqdm(all_locus_tags, desc='Locus tags'):
        try:
            download_single_structure(structure_dir, locus_tag)
        except Exception as e:
            logging.error(f"Error downloading structures for {locus_tag}: {e}")
            
def pdb_format_residue(residue):
    """
    Whether a residue can be written in PDB format.

    The PDB format has three columns for the residue name. Ligands with the newer
    five-character CCD codes (e.g. A1H49) overflow into the chain and residue
    number columns when Biopython writes them, and P2Rank then fails to load the
    whole file ("NumberFormatException: For input string: 'A 8'"). Such ligands are
    left out; pocket detection works on the protein atoms.

    :param residue: Biopython Residue.
    :return: False for a residue whose name is longer than three characters.
    """
    if len(residue.get_resname().strip()) > 3:
        print(f"    Skipping ligand {residue.get_resname().strip()} (CCD code too long for PDB format)")
        return False
    return True

def pdb_file_has_overflowing_resnames(pdb_file):
    """
    Detect a PDB file written with residue names longer than three characters.

    Column 21 of ATOM/HETATM records is blank in the PDB format; a longer residue
    name fills it. Used to rebuild reference files extracted before
    pdb_format_residue existed.

    :param pdb_file: Path to a .pdb file.
    :return: True if any ATOM/HETATM record has a non-blank column 21.
    """
    if not pdb_file.endswith('.pdb') or not os.path.isfile(pdb_file):
        return False
    with open(pdb_file) as handle:
        for line in handle:
            if line.startswith(('ATOM  ', 'HETATM')) and len(line) > 20 and line[20] != ' ':
                return True
    return False

def extract_chain_from_pdb(pdb_file, chain_ids, output_file):
    """
    Extracts one or more specific chains from a PDB file using Biopython
    into a single output file.

    :param pdb_file: Path to the input PDB file.
    :param chain_ids: Single chain ID (str) or list of chain IDs to extract.
    :param output_file: Path to the output PDB file where the extracted chain(s) will be saved.
    """

    # Normalize to list
    if isinstance(chain_ids, str):
        if ';' in chain_ids:
            chain_ids = [c.strip() for c in chain_ids.split(';')]
        else:
            chain_ids = [chain_ids]
    
    class MultiChainSelect(Select):
        """
        Biopython Select subclass to filter multiple chains.
        
        Accepts chains whose IDs match any in the provided list.
        Used for extracting different subunits.
        """
        def __init__(self, chain_ids: list):
            super().__init__()
            self.chain_ids = [str(c).strip() for c in chain_ids]

        def accept_chain(self, chain) -> bool:
            """Return True if chain ID is in the list of requested chains."""
            return chain.id in self.chain_ids

        def accept_residue(self, residue) -> bool:
            """Drop ligands whose CCD code does not fit the PDB format (see pdb_format_residue)."""
            return pdb_format_residue(residue)
    
    parser = PDBParser(QUIET=True)

    structure_id = Path(pdb_file).stem or "structure"
    structure = parser.get_structure(structure_id, pdb_file)
    
    # Verify that requested chains exist in the structure
    available_chains = [chain.id for model in structure for chain in model]
    missing_chains = [c for c in chain_ids if c not in available_chains]
    
    if missing_chains:
        print(f"    Warning: Chain(s) {missing_chains} not found in {Path(pdb_file).name}")
        print(f"    Available chains: {available_chains}")
        # Continue with available chains only
        chain_ids = [c for c in chain_ids if c in available_chains]
        if not chain_ids:
            raise ValueError(f"None of the requested chains found in {pdb_file}")

    io = PDBIO()
    io.set_structure(structure)

    selector = MultiChainSelect(chain_ids)
    io.save(output_file, select=selector)
    
    # Verify output file was created and has content
    if not os.path.exists(output_file) or os.path.getsize(output_file) == 0:
        raise IOError(f"Failed to create output file {output_file}")
    
    chains_str = ','.join(chain_ids)
    print(f"    Extracted chain(s) {chains_str} from {Path(pdb_file).name}")

def extract_chain_from_cif(cif_file, chain_ids, output_file):
    """
    Extracts one or more specific chains from a CIF file using Biopython.
    
    This function is similar to extract_chain_from_pdb but works with mmCIF format files,
    which are commonly used for cryo-EM structures.

    :param cif_file: Path to the input CIF file.
    :param chain_ids: Single chain ID (str) or list of chain IDs to extract.
    :param output_file: Path to the output file where the extracted chain(s) will be saved.
                        If multi-character chains are present, output will be in CIF format.
    """
    from Bio.PDB import MMCIFParser, MMCIFIO
    
    # Normalize to list
    if isinstance(chain_ids, str):
        if ';' in chain_ids:
            chain_ids = [c.strip() for c in chain_ids.split(';')]
        else:
            chain_ids = [chain_ids]
    
    class MultiChainSelect(Select):
        """
        Biopython Select subclass to filter multiple chains.
        
        Accepts chains whose IDs match any in the provided list.
        Used for extracting multiple different subunits.
        """
        def __init__(self, chain_ids: list, pdb_format: bool = False):
            super().__init__()
            self.chain_ids = [str(c).strip() for c in chain_ids]
            self.pdb_format = pdb_format

        def accept_chain(self, chain) -> bool:
            """Return True if chain ID is in the list of requested chains."""
            return chain.id in self.chain_ids

        def accept_residue(self, residue) -> bool:
            """In PDB output, drop ligands whose CCD code does not fit the format."""
            return pdb_format_residue(residue) if self.pdb_format else True
    
    parser = MMCIFParser(QUIET=True)

    structure_id = Path(cif_file).stem or "structure"
    structure = parser.get_structure(structure_id, cif_file)
    
    # Verify that requested chains exist in the structure
    available_chains = [chain.id for model in structure for chain in model]
    missing_chains = [c for c in chain_ids if c not in available_chains]
    
    if missing_chains:
        print(f"    Warning: Chain(s) {missing_chains} not found in {Path(cif_file).name}")
        print(f"    Available chains: {available_chains}")
        # Continue with available chains only
        chain_ids = [c for c in chain_ids if c in available_chains]
        if not chain_ids:
            raise ValueError(f"None of the requested chains found in {cif_file}")

    # Check if any chain ID has more than 1 character (requires CIF output format)
    has_multichar_chains = any(len(str(c)) > 1 for c in chain_ids)
    
    if has_multichar_chains:
        # Use MMCIFIO to preserve multi-character chain IDs
        io = MMCIFIO()
        io.set_structure(structure)
        selector = MultiChainSelect(chain_ids)
        # Ensure output file has .cif extension
        if not output_file.endswith('.cif'):
            output_file = output_file.rsplit('.', 1)[0] + '.cif'
        io.save(output_file, select=selector)
    else:
        # Use PDBIO for single-character chains (standard PDB format)
        io = PDBIO()
        io.set_structure(structure)
        selector = MultiChainSelect(chain_ids, pdb_format=True)
        io.save(output_file, select=selector)
    
    # Verify output file was created and has content
    if not os.path.exists(output_file) or os.path.getsize(output_file) == 0:
        raise IOError(f"Failed to create output file {output_file}")
    
    chains_str = ','.join(chain_ids)
    print(f"    Extracted chain(s) {chains_str} from {Path(cif_file).name} (CIF)")

def get_chain_all_pdbs_for_locus(locus_tag, locus_dir):
    """
    For each locus_tag, extract chain(s) from ALL downloaded PDB structures
    listed in the structure summary table (not only the reference one).

    Handles:
    - Single chains (monomers / homooligomers)
    - Multiple chains (fragmented proteins)

    AlphaFold structures are skipped (no chain extraction needed).

    :param locus_tag: Locus tag identifier.
    :param structure_dir: Directory of the structures.
    """

    summary_table_path = os.path.join(
        locus_dir, f"{locus_tag}_structure_summary.tsv"
    )

    if not files.file_check(summary_table_path):
        print(f'  Structure summary table not found for {locus_tag}, skipping.')
        return

    # Keep "NA" as string (valid chain name) instead of treating it as NaN
    summary_df = pd.read_csv(
        summary_table_path, sep='\t', dtype={'structure_id': str, 'uniprot_id': str, 'chain': str},
        keep_default_na=False, na_values=['', '#N/A', '#N/A N/A', '#NA', '-1.#IND', '-1.#QNAN', '-NaN', '-nan', '1.#IND', '1.#QNAN', '<NA>', 'N/A', 'NULL', 'NaN', 'n/a', 'nan', 'null']
    )

    # Keep only PDB entries
    pdb_rows = summary_df[summary_df['structure_type'] == 'PDB']

    if pdb_rows.empty:
        print(f'  No PDB structures found for {locus_tag}.')
        return

    for _, row in pdb_rows.iterrows():
        struct_id = row['structure_id']
        chain_field = row['chain']
        uniprot_id = row['uniprot_id']

        if not uniprot_id or not isinstance(uniprot_id, str) or pd.isna(uniprot_id) or uniprot_id.strip() == '':
            print(f"  Warning: Missing UniProt ID for structure {struct_id} in {locus_tag}, skipping.")
            continue

        # Parse chain field
        if not chain_field or pd.isna(chain_field):
            chain_ids = ['A']
            print(f'  Warning: No chain ID for {struct_id} in {locus_tag}, defaulting to A.')
        elif ';' in str(chain_field):
            chain_ids = [c.strip() for c in str(chain_field).split(';')]
        else:
            chain_ids = [str(chain_field)]

        uniprot_dir = os.path.join(locus_dir, uniprot_id)

        if not os.path.isdir(uniprot_dir):
            print(f'  ERROR: UniProt directory {uniprot_dir} not found for {locus_tag}.')
            continue

        pdb_file_path = os.path.join(uniprot_dir, f"PDB_{struct_id}.pdb")
        cif_file_path = os.path.join(uniprot_dir, f"PDB_{struct_id}.cif")

        output_chain_file = os.path.join(uniprot_dir, all_chains_filename(struct_id, chain_ids))

        # Check file validity
        try:
            pdb_valid = files.file_check(pdb_file_path) and os.path.getsize(pdb_file_path) > 0
        except OSError:
            pdb_valid = False

        try:
            cif_valid = files.file_check(cif_file_path) and os.path.getsize(cif_file_path) > 0
        except OSError:
            cif_valid = False

        if pdb_valid:
            if not files.file_check(output_chain_file):
                print(f'  Extracting chain(s) {chain_ids} from PDB {struct_id} ({locus_tag})')
                try:
                    extract_chain_from_pdb(
                        pdb_file_path, chain_ids, output_chain_file
                    )
                except Exception as e:
                    logging.exception(
                        f'Failed to extract chains {chain_ids} from {pdb_file_path}: {e}'
                    )
            else:
                logging.info(f'  Chain file already exists: {output_chain_file}')

        elif cif_valid:
            if not files.file_check(output_chain_file):
                print(f'  Extracting chain(s) {chain_ids} from CIF {struct_id} ({locus_tag})')
                try:
                    extract_chain_from_cif(
                        cif_file_path, chain_ids, output_chain_file
                    )
                except Exception as e:
                    logging.exception(
                        f'Failed to extract chains {chain_ids} from {cif_file_path}: {e}'
                    )
            else:
                logging.info(f'  Chain file already exists: {output_chain_file}')

        else:
            print(
                f'  ERROR: No valid PDB or CIF file for {struct_id} '
                f'in locus_tag {locus_tag}.'
            )

def get_chain_all_pdbs(output_path, organism_name):
    """
    For each locus_tag, extract chain(s) from ALL downloaded PDB structures
    listed in the structure summary table (not only the reference one).

    Handles:
    - Single chains (monomers / homooligomers)
    - Multiple chains (fragmented proteins)

    AlphaFold structures are skipped (no chain extraction needed).

    :param output_path: Directory of the organism output.
    :param organism_name: Name of organism.
    """
    structure_dir = os.path.join(output_path, organism_name, 'structures')
    all_locus_tags = metadata.ref_gbk_locus(output_path, organism_name)

    for locus_tag in all_locus_tags:
        locus_dir = os.path.join(structure_dir, locus_tag)

        if not os.path.isdir(locus_dir):
            continue
        
        try:
            get_chain_all_pdbs_for_locus(locus_tag, locus_dir)
        except Exception as e:
            logging.error(f"Error extracting chains for {locus_tag}: {e}")

def get_chain_reference_structure_for_locus (locus_tag, locus_dir):
    """
    For each locus_tag, get the reference structure chain(s) and save to a separate PDB file.
    
    Handles both:
    - Single chains (homooligomers or monomers): extracts one chain
    - Multiple chains (fragmented proteins): extracts ALL functional subunits
    
    IMPORTANT: Only ONE structure should be marked as reference per locus_tag.
    This function extracts the chain(s) from that single reference structure.

    :param locus_tag: Locus tag identifier.
    :param locus_dir: Directory of the locus.
    """
        
    summary_table_path = os.path.join(locus_dir, f"{locus_tag}_structure_summary.tsv")

    if files.file_check(summary_table_path):
        # Read structure_id as string to prevent scientific notation (e.g., 3E59 -> 3e+59)
        # Keep "NA" as string (valid chain name) instead of treating it as NaN
        summary_df = pd.read_csv(summary_table_path, sep='\t', dtype={'structure_id': str, 'uniprot_id': str, 'chain': str}, keep_default_na=False, na_values=['', '#N/A', '#N/A N/A', '#NA', '-1.#IND', '-1.#QNAN', '-NaN', '-nan', '1.#IND', '1.#QNAN', '<NA>', 'N/A', 'NULL', 'NaN', 'n/a', 'nan', 'null'])

        ref_rows = summary_df[summary_df['is_reference'] == True]

        if ref_rows.empty:
            logging.info(f'  Warning: No reference structure found for locus_tag {locus_tag}.')
            return
        
        if len(ref_rows) > 1:
            print(f'  ERROR: Multiple reference structures found for {locus_tag}. There should be only ONE.')
            print(f'  Found {len(ref_rows)} reference structures. Using first one.')
            ref_row = ref_rows.iloc[0]
        else:
            ref_row = ref_rows.iloc[0]
        
        struct_type = ref_row['structure_type']
        struct_id = ref_row['structure_id']
        chain_field = ref_row['chain']
        uniprot_id = ref_row['uniprot_id']

        if not uniprot_id or not isinstance(uniprot_id, str) or pd.isna(uniprot_id) or uniprot_id.strip() == '':
            print(f"  Warning: Missing UniProt ID for reference structure {struct_id} in {locus_tag}, skipping.")
            return
        
        # Parse chain field - can be single "A" or multiple "A;B;C"
        if not chain_field or pd.isna(chain_field):
            chain_ids = ['A']
            print(f'  Warning: No chain ID specified for {struct_id} in {locus_tag}, defaulting to chain A.')
        elif ';' in str(chain_field):
            # Multiple chains
            chain_ids = [c.strip() for c in str(chain_field).split(';')]
            print(f'  Warning: Multiple chains detected for {locus_tag}: extracting chains {chain_ids}')
        else:
            # Single chain
            chain_ids = [str(chain_field)]
        
        uniprot_dir = os.path.join(locus_dir, uniprot_id)
        
        # Check if uniprot_dir exists
        if not os.path.isdir(uniprot_dir):
            print(f'  ERROR: UniProt directory {uniprot_dir} not found for {locus_tag}.')
            return

        # Only extract chain(s) for PDB structures (AlphaFold doesn't need extraction)
        if struct_type == 'PDB':
            pdb_file_path = os.path.join(uniprot_dir, f"PDB_{struct_id}.pdb")
            cif_file_path = os.path.join(uniprot_dir, f"PDB_{struct_id}.cif")
            
            output_chain_file = os.path.join(uniprot_dir, reference_chain_filename(struct_id, chain_ids))

            # A reference written before long CCD codes were filtered cannot be read
            # by P2Rank: rebuild it, and drop the pocket results computed from it.
            if pdb_file_has_overflowing_resnames(output_chain_file):
                print(f'  Rebuilding {output_chain_file}: residue names overflow the PDB columns')
                os.remove(output_chain_file)
                stem = os.path.splitext(os.path.basename(output_chain_file))[0]
                for suffix in ('_fpocket', '_p2rank'):
                    stale = os.path.join(locus_dir, 'pockets', stem + suffix)
                    if os.path.isdir(stale):
                        shutil.rmtree(stale)
                drop_best_pocket_files(locus_dir, locus_tag)

            # Try PDB format first, then CIF format
            # Verify files exist AND have content (not empty/corrupt)
            try:
                pdb_valid = files.file_check(pdb_file_path) and os.path.getsize(pdb_file_path) > 0
            except OSError:
                pdb_valid = False
            
            try:
                cif_valid = files.file_check(cif_file_path) and os.path.getsize(cif_file_path) > 0
            except OSError:
                cif_valid = False
            
            if pdb_valid:
                if not files.file_check(output_chain_file):
                    print(f'  Extracting chain(s) {chain_ids} from {struct_id} for {locus_tag}')
                    try:
                        extract_chain_from_pdb(pdb_file_path, chain_ids, output_chain_file)
                    except Exception as e:
                        logging.exception(f'Failed to extract chain(s) {chain_ids} from {pdb_file_path}: {e}')
                else:
                    logging.info(f'  Chain file already exists: {output_chain_file}')
            elif cif_valid:
                # Use CIF file if PDB not available (common for cryo-EM)
                if not files.file_check(output_chain_file):
                    print(f'  Extracting chain(s) {chain_ids} from {struct_id} CIF for {locus_tag}')
                    try:
                        extract_chain_from_cif(cif_file_path, chain_ids, output_chain_file)
                    except Exception as e:
                        logging.exception(f'Failed to extract chain(s) {chain_ids} from {cif_file_path}: {e}')
                else:
                    logging.info(f'  Chain file already exists: {output_chain_file}')
            else:
                print(f'  ERROR: Neither PDB nor CIF file found (or files are empty) for {struct_id} in locus_tag {locus_tag}.')
                if files.file_check(pdb_file_path):
                    try:
                        size = os.path.getsize(pdb_file_path)
                        print(f'    Note: {pdb_file_path} exists but is empty (size: {size} bytes)')
                    except OSError:
                        print(f'    Note: {pdb_file_path} exists but size cannot be determined')
                if files.file_check(cif_file_path):
                    try:
                        size = os.path.getsize(cif_file_path)
                        print(f'    Note: {cif_file_path} exists but is empty (size: {size} bytes)')
                    except OSError:
                        print(f'    Note: {cif_file_path} exists but size cannot be determined')
        
        elif struct_type == 'AlphaFold':
            af_file_path = os.path.join(uniprot_dir, f"AF_{uniprot_id}.pdb")
            if not files.file_check(af_file_path):
                print(f'  ERROR: AlphaFold file {af_file_path} not found for locus_tag {locus_tag}.')
    else:
        print(f'  Structure summary table not found for {locus_tag}, skipping chain extraction.')

def get_chain_reference_structure(output_path, organism_name):
    """
    For each locus_tag, get the reference structure chain(s) and save to a separate PDB file.
    Uses get_chain_reference_structure_for_locus for each locus_tag.

    :param output_path: Directory of the oraganism output.
    :param organism_name: Name of organism.
    """
    structure_dir = os.path.join(output_path, organism_name, 'structures')
    
    all_locus_tags = metadata.ref_gbk_locus(output_path, organism_name)
    
    for locus_tag in all_locus_tags:
        locus_dir = os.path.join(structure_dir, locus_tag)
    
        if not os.path.isdir(locus_dir):
            continue

        try:
            get_chain_reference_structure_for_locus(locus_tag, locus_dir)
        except Exception as e:
            logging.error(f"Error extracting reference structure for {locus_tag}: {e}")

def drop_best_pocket_files(locus_dir, locus_tag):
    """
    Remove the cached best-pocket summaries of a locus.

    merge_structure_data reuses best_DS_fpocket_<locus>.json and
    best_prob_p2rank_<locus>.json whenever they exist, so after the reference
    changes they would keep reporting the pockets of the former structure.
    """
    for name in (f'best_DS_fpocket_{locus_tag}.json', f'best_prob_p2rank_{locus_tag}.json'):
        path = os.path.join(locus_dir, 'pockets', name)
        if os.path.isfile(path):
            os.remove(path)


def observed_chain_coverage(structure_file, chain_ids, seq_len):
    """
    Coverage (%) of a protein by the residues actually resolved in a PDB entry.

    The coverage in the summary comes from the residue range UniProt lists for the
    chain, which is the construct, not what was modelled: 13HR chain I is listed as
    1-312 and has 7 residues with coordinates. This counts standard residues with a
    CA atom in the requested chains, in the first model.

    :param structure_file: Path to the downloaded .pdb or .cif entry.
    :param chain_ids: List of chain IDs of this protein in the entry.
    :param seq_len: Length of the UniProt sequence.
    :return: Coverage in percent (capped at 100), or None if it cannot be computed.
    """
    if not seq_len or not structure_file or not os.path.isfile(structure_file):
        return None
    try:
        if structure_file.endswith('.cif'):
            from Bio.PDB import MMCIFParser
            structure = MMCIFParser(QUIET=True).get_structure('s', structure_file)
        else:
            structure = PDBParser(QUIET=True).get_structure('s', structure_file)
    except Exception as e:
        logging.warning(f'Could not parse {structure_file} to compute observed coverage: {e}')
        return None
    model = next(iter(structure), None)
    if model is None:
        return None
    observed = 0
    for chain in model:
        if chain.id in chain_ids:
            observed += sum(1 for residue in chain if residue.id[0] == ' ' and 'CA' in residue)
    return min(100.0, observed / float(seq_len) * 100.0)


def _sequence_references(structure_file):
    """
    Sequence-database segments of a PDB entry: list of (chain, db, accession, length).

    Read from DBREF/DBREF1/DBREF2 records (.pdb) or struct_ref/struct_ref_seq (.cif).
    """
    segments = []
    if structure_file.endswith('.cif'):
        import io
        from Bio.PDB.MMCIF2Dict import MMCIF2Dict
        # struct_ref* precede the coordinates; parsing a whole cryo-EM entry is slow
        header = []
        with open(structure_file, errors='replace') as handle:
            for line in handle:
                if line.startswith('_atom_site.'):
                    break
                header.append(line)
        while header and header[-1].strip() in ('loop_', '#', ''):
            header.pop()
        data = MMCIF2Dict(io.StringIO(''.join(header)))

        def column(key):
            value = data.get(key, [])
            return value if isinstance(value, list) else [value]

        refs = {ref_id: (db, acc) for ref_id, db, acc in zip(
            column('_struct_ref.id'), column('_struct_ref.db_name'), column('_struct_ref.pdbx_db_accession'))}
        for ref_id, chain, begin, end in zip(
                column('_struct_ref_seq.ref_id'), column('_struct_ref_seq.pdbx_strand_id'),
                column('_struct_ref_seq.seq_align_beg'), column('_struct_ref_seq.seq_align_end')):
            db, acc = refs.get(ref_id, ('?', '?'))
            try:
                length = int(end) - int(begin) + 1
            except ValueError:
                length = 0
            segments.append((chain, db, acc, length))
        return segments

    def span(line):
        try:
            return int(line[20:24]) - int(line[14:18]) + 1
        except ValueError:
            return 0

    pending = {}  # DBREF1 waits for its DBREF2, which holds the database and accession
    with open(structure_file, errors='replace') as handle:
        for line in handle:
            if line.startswith(('ATOM', 'HETATM', 'MODEL')):
                break
            if line.startswith('DBREF1'):
                pending[line[12]] = span(line)
            elif line.startswith('DBREF2'):
                db = 'UNP' if line[18:40].strip() else '?'
                segments.append((line[12], db, line[18:40].strip(), pending.pop(line[12], 0)))
            elif line.startswith('DBREF '):
                segments.append((line[12], line[26:32].strip(), line[33:41].strip(), span(line)))
    return segments


def chimeric_chains(structure_file, chain_ids, min_segment=10):
    """
    Chains of an entry built from more than one protein: fusions (MBP, T4L, GFP...)
    and chimeras such as 5XEC, where each chain joins P. aeruginosa cytochrome c551
    with H. thermophilus c552.

    A chain is chimeric when its sequence-database segments of at least min_segment
    residues point to two or more different entries. The accession alone is not
    compared with the UniProt of the row: many entries map the same protein to
    another strain's UniProt, to GenBank or to the PDB itself. Self-references
    (db 'PDB', synthetic or unmapped sequence) are ignored.

    :return: Dict chain -> sorted list of (db, accession), empty when no chain is chimeric
             or the entry cannot be read.
    """
    if not structure_file or not os.path.isfile(structure_file):
        return {}
    try:
        segments = _sequence_references(structure_file)
    except Exception as e:
        logging.warning(f'Could not read sequence references of {structure_file}: {e}')
        return {}
    sources = defaultdict(set)
    for chain, db, acc, length in segments:
        if chain in chain_ids and db != 'PDB' and length >= min_segment:
            sources[chain].add((db, acc))
    return {chain: sorted(v) for chain, v in sources.items() if len(v) > 1}


def validate_reference_structure_for_locus(locus_tag, locus_dir, resolution_cutoff=3.5, coverage_cutoff=40.0, strain_accession=None,
                                           pdb_references_only=False):
    """
    Check the reference structure of a locus against what was actually downloaded.

    Three cases the summary cannot see when it is built, before any download:
      1) A PDB reference whose resolved residues cover less than coverage_cutoff
         (UniProt lists the construct range, not the modelled one). Every PDB row
         gets an observed_coverage column, and the reference is selected again with
         it: another PDB that really passes, or AlphaFold.
      2) No reference row at all, because the AlphaFold row chosen as reference was
         removed after a 404 (download_single_structure). The reference is selected
         again among the remaining rows.
      3) A PDB reference whose chains are chimeras or fusions with another protein
         (chimeric_chains). Such rows get chimeric=True and are not eligible.
    When the new choice needs an AlphaFold model the summary lacks, AlphaFold rows
    are added (strain accession first) and downloaded. If no AlphaFold model exists,
    the previous PDB reference is kept, with a warning.

    :param locus_tag: Locus tag identifier.
    :param locus_dir: Path to the locus directory.
    :param resolution_cutoff: Maximum resolution (Å) for a PDB reference.
    :param coverage_cutoff: Minimum observed coverage (%) for a PDB reference.
    :param strain_accession: UniProt accession of the strain proteome for this locus.
    :param pdb_references_only: Only check loci whose reference is a PDB; loci without
        a reference row are left untouched (re-checks of an existing run, where such
        loci may hold models added outside the pipeline, e.g. manual AF3 models).
    :return: True if the summary was changed.
    """
    summary_path = os.path.join(locus_dir, f"{locus_tag}_structure_summary.tsv")
    if not files.file_check(summary_path):
        return False

    na_values = ['', '#N/A', '#N/A N/A', '#NA', '-1.#IND', '-1.#QNAN', '-NaN', '-nan', '1.#IND', '1.#QNAN', '<NA>', 'N/A', 'NULL', 'NaN', 'n/a', 'nan', 'null']

    def read_summary():
        table = pd.read_csv(summary_path, sep='\t', dtype={'structure_id': str, 'uniprot_id': str, 'chain': str},
                            keep_default_na=False, na_values=na_values)
        table['is_reference'] = table['is_reference'].astype(str).str.strip().str.lower().isin(['true', '1', 'yes'])
        if 'observed_coverage' not in table.columns:
            table['observed_coverage'] = float('nan')
        table['observed_coverage'] = pd.to_numeric(table['observed_coverage'], errors='coerce')
        if 'chimeric' not in table.columns:
            table['chimeric'] = None
        table['chimeric'] = table['chimeric'].map(
            lambda v: None if v is None or (not isinstance(v, str) and pd.isna(v)) or str(v).strip() == ''
            else str(v).strip().lower() in ('true', '1', 'yes')).astype(object)
        return table.reset_index(drop=True)

    df = read_summary()
    has_pdb = (df['structure_type'] == 'PDB').any()
    has_af = (df['structure_type'] == 'AlphaFold').any()
    if not has_pdb and not has_af:
        return False  # no structure at all ("No structure found")
    ref_rows = df.index[df['is_reference']].tolist()
    old_ref = ref_rows[0] if ref_rows else None
    if old_ref is None and pdb_references_only:
        return False
    if old_ref is not None and df.at[old_ref, 'structure_type'] != 'PDB':
        return False  # AlphaFold/ColabFold reference: nothing to check

    def entry_path(row):
        uniprot_dir = os.path.join(locus_dir, str(row['uniprot_id']))
        for ext in ('.pdb', '.cif'):
            candidate = os.path.join(uniprot_dir, f"PDB_{row['structure_id']}{ext}")
            if files.file_check(candidate):
                return candidate
        return None

    def chimeric_for(idx):
        row = df.loc[idx]
        if row['chimeric'] is not None:
            return row['chimeric']
        path = entry_path(row)
        if path is None:
            return False
        found = chimeric_chains(path, parse_chain_field(row['chain']))
        if found:
            print(f"  {locus_tag}: PDB {row['structure_id']} is a chimera/fusion "
                  f"({'; '.join(f'{c}: ' + ', '.join(a for _, a in v) for c, v in found.items())})")
        df.at[idx, 'chimeric'] = bool(found)
        return bool(found)

    def observed_for(idx):
        row = df.loc[idx]
        if not pd.isna(row['observed_coverage']):
            return row['observed_coverage']
        path = entry_path(row)
        try:
            seq_len = int(float(row['sequence_length']))
        except (TypeError, ValueError):
            seq_len = 0
        value = observed_chain_coverage(path, parse_chain_field(row['chain']), seq_len)
        if value is not None:
            df.at[idx, 'observed_coverage'] = round(value, 2)
        return value

    def select():
        structs = []
        for _, row in df.iterrows():
            res = pd.to_numeric(row.get('resolution'), errors='coerce')
            cov = row['observed_coverage'] if row['structure_type'] == 'PDB' else pd.to_numeric(row.get('coverage'), errors='coerce')
            if row['structure_type'] == 'PDB' and row['chimeric'] is True:
                cov = None  # never eligible
            structs.append({
                'uniprot_id': row['uniprot_id'], 'structure_type': row['structure_type'],
                'method': row.get('method'),
                'resolution': None if pd.isna(res) else float(res),
                'coverage': None if pd.isna(cov) else float(cov),
            })
        idx = select_reference_structure(structs, resolution_cutoff, coverage_cutoff, preferred_uniprot=strain_accession)
        return None if idx is None else df.index[idx]

    def write():
        # Unchanged content is not rewritten: later steps (pocket overlap, the
        # Foldseek pocket screen) detect changed loci by file modification time.
        content = df.to_csv(sep='\t', index=False, quoting=csv.QUOTE_NONNUMERIC)
        try:
            with open(summary_path, newline='') as handle:
                if handle.read() == content:
                    return
        except OSError:
            pass
        with open(summary_path, 'w', newline='') as handle:
            handle.write(content)

    if old_ref is not None:
        old_id = (df.at[old_ref, 'uniprot_id'], df.at[old_ref, 'structure_id'])
        observed = observed_for(old_ref)
        chimeric = chimeric_for(old_ref)
        if not chimeric and (observed is None or observed >= coverage_cutoff):
            write()  # records observed_coverage and chimeric
            return False
        if chimeric:
            print(f"  {locus_tag}: reference PDB {old_id[1]} is not the native protein, "
                  f"selecting the reference again.")
        else:
            print(f"  {locus_tag}: reference PDB {old_id[1]} resolves {observed:.1f}% of the protein "
                  f"(< {coverage_cutoff}%), selecting the reference again.")
    else:
        old_id = None
        chimeric = False
        print(f'  {locus_tag}: no reference row in the summary, selecting the reference again.')

    # Observed coverage for every PDB row, so another fragment is not picked instead.
    for idx in df.index[df['structure_type'] == 'PDB']:
        observed_for(idx)
        chimeric_for(idx)

    new_ref = select()
    if new_ref is None or df.at[new_ref, 'structure_type'] == 'AlphaFold':
        # Make sure the AlphaFold models exist: add missing rows (strain accession
        # first), download, and let download_single_structure drop 404 rows.
        candidates = ([strain_accession] if strain_accession else []) + list(df['uniprot_id'].dropna().unique())
        have_af = set(df.loc[df['structure_type'] == 'AlphaFold', 'uniprot_id'])
        seq_lens = pd.to_numeric(df['sequence_length'], errors='coerce').dropna()
        new_rows = []
        for uniprot_id in dict.fromkeys(candidates):
            if not isinstance(uniprot_id, str) or not uniprot_id or uniprot_id in have_af:
                continue
            if files.file_check(os.path.join(locus_dir, uniprot_id, f'.no_af_{uniprot_id}')):
                continue
            row = {c: None for c in df.columns}
            row.update({'uniprot_id': uniprot_id, 'structure_type': 'AlphaFold', 'structure_id': uniprot_id,
                        'method': 'AlphaFold', 'chain': 'A', 'coverage': 100.0,
                        'sequence_length': seq_lens.iloc[0] if len(seq_lens) else None, 'is_reference': False})
            new_rows.append(row)
            os.makedirs(os.path.join(locus_dir, uniprot_id), exist_ok=True)
        for row in new_rows:
            df.loc[len(df.index)] = row
        df['is_reference'] = False
        write()
        download_single_structure(os.path.dirname(os.path.normpath(locus_dir)), locus_tag)
        df = read_summary()
        new_ref = select()

    if new_ref is None and old_id is not None and not chimeric:
        # Nothing qualifies and no AlphaFold model exists: keep the previous PDB.
        match = df.index[(df['uniprot_id'] == old_id[0]) & (df['structure_id'] == old_id[1])].tolist()
        if match:
            new_ref = match[0]
            logging.warning(f'{locus_tag}: no structure passes the cutoffs and no AlphaFold model is available; '
                            f'keeping PDB {old_id[1]} as reference.')
    if new_ref is None:
        logging.warning(f'{locus_tag}: no reference structure available.')

    df['is_reference'] = False
    if new_ref is not None:
        df.at[new_ref, 'is_reference'] = True
        print(f"  {locus_tag}: reference is now {df.at[new_ref, 'structure_type']} {df.at[new_ref, 'structure_id']} "
              f"(UniProt {df.at[new_ref, 'uniprot_id']})")
    write()
    drop_best_pocket_files(locus_dir, locus_tag)

    if new_ref is not None and df.at[new_ref, 'structure_type'] == 'PDB':
        get_chain_reference_structure_for_locus(locus_tag, locus_dir)
    return True


def validate_reference_structures(output_path, organism_name, resolution_cutoff=3.5, coverage_cutoff=40.0, strain_taxid=None,
                                  pdb_references_only=False):
    """
    Run validate_reference_structure_for_locus for every locus.

    :param output_path: Directory of the organism output.
    :param organism_name: Name of organism.
    :param resolution_cutoff: Maximum resolution (Å) for a PDB reference.
    :param coverage_cutoff: Minimum observed coverage (%) for a PDB reference.
    :param strain_taxid: Strain Taxonomy ID, to prefer the strain AlphaFold model.
    :return: List of locus tags whose summary changed.
    """
    structure_dir = os.path.join(output_path, organism_name, 'structures')
    strain_map = strain_accession_mapping(output_path, organism_name, strain_taxid) if strain_taxid else {}
    changed = []
    for locus_tag in tqdm(metadata.ref_gbk_locus(output_path, organism_name), desc='Validating references'):
        locus_dir = os.path.join(structure_dir, locus_tag)
        if not os.path.isdir(locus_dir):
            continue
        try:
            if validate_reference_structure_for_locus(locus_tag, locus_dir, resolution_cutoff, coverage_cutoff,
                                                      strain_accession=strain_map.get(locus_tag),
                                                      pdb_references_only=pdb_references_only):
                changed.append(locus_tag)
        except Exception as e:
            logging.exception(f'Error validating the reference structure of {locus_tag}: {e}')
    return changed


def parse_chain_field(chain_field):
    """
    Turn a summary-table chain field ("A", "A;B", "0") into a list of chain IDs.
    Returns ['A'] when the field is empty. Chain IDs are kept as strings: "0" is a
    valid chain (e.g. cryo-EM complexes), not a missing value.
    """
    if chain_field is None or (not isinstance(chain_field, str) and pd.isna(chain_field)):
        return ['A']
    chain_field = str(chain_field).strip()
    if chain_field == '':
        return ['A']
    return [c.strip() for c in chain_field.split(';') if c.strip()]

def chains_filename_suffix(chain_ids):
    """
    The chain part of an extracted-chain file name. Long chain lists use compact
    notation to limit the name length. Shared by both namings below, which must
    agree on it: the reference of a full-mode run is resolved by building the
    name that run wrote.
    """
    if len(chain_ids) > 5:
        return f"{chain_ids[0]}_to_{chain_ids[-1]}_multi"
    return '_'.join(chain_ids)

def reference_chain_filename(struct_id, chain_ids):
    """
    File name of the extracted reference chain(s) for a PDB entry, e.g.
    PDB_6U5B_0_ref.pdb, as get_chain_reference_structure_for_locus writes it.
    Multi-character chains are saved as .cif by extract_chain_from_cif, with the same stem.
    """
    return f"PDB_{struct_id}_{chains_filename_suffix(chain_ids)}_ref.pdb"

def all_chains_filename(struct_id, chain_ids):
    """
    File name of the extracted chain(s) as get_chain_all_pdbs_for_locus writes it,
    e.g. PDB_1KNX_chain_A.pdb. Full mode extracts every structure of the locus under
    this name, the reference included, and writes no '_ref' file: there the reference
    is known from the summary table, not from the file name.
    Multi-character chains are saved as .cif by extract_chain_from_cif, with the same stem.
    """
    return f"PDB_{struct_id}_chain_{chains_filename_suffix(chain_ids)}.pdb"

def _pdb_rows_passing_cutoffs(summary_df, resolution_cutoff=3.5, coverage_cutoff=40.0):
    """
    Structure IDs of the PDB rows of a locus summary that pass the reference cutoffs.

    Uses observed_coverage when the summary has it (validate_reference_structures),
    else the UniProt coverage; chimeric rows never pass. The defaults are the pipeline
    defaults: this is a consistency check for a summary without a reference row.
    """
    passing = []
    for _, row in summary_df.iterrows():
        if str(row.get('structure_type')) != 'PDB':
            continue
        if str(row.get('chimeric', '')).strip().lower() in ('true', '1', 'yes'):
            continue
        res = pd.to_numeric(row.get('resolution'), errors='coerce')
        cov = pd.to_numeric(row.get('observed_coverage'), errors='coerce')
        if pd.isna(cov):
            cov = pd.to_numeric(row.get('coverage'), errors='coerce')
        if not pd.isna(res) and not pd.isna(cov) and res <= resolution_cutoff and cov >= coverage_cutoff:
            passing.append(str(row.get('structure_id')))
    return passing


def find_reference_structure_from_summary(locus_dir, colabfold=False):
    """
    Resolve the reference structure of a locus from its *_structure_summary.tsv
    (the row with is_reference=True), building the exact expected file name instead
    of globbing for any '*_ref.pdb'. Stale or extra files in the locus directory are
    therefore never picked up.

    Falls back to find_structures_for_locus() only when the locus has no summary table
    or the table has no reference row (legacy layouts).

    :param locus_dir: Path to the locus_tag directory.
    :param colabfold: Whether a ColabFold reference may be returned.
    :return: List with the reference structure path, or None.
    """
    locus_tag = os.path.basename(os.path.normpath(locus_dir))
    summary_table_path = os.path.join(locus_dir, f"{locus_tag}_structure_summary.tsv")

    if not files.file_check(summary_table_path):
        return find_structures_for_locus(locus_dir, colabfold=colabfold, colabfold_all_models=False)

    summary_df = pd.read_csv(
        summary_table_path, sep='\t',
        dtype={'structure_id': str, 'uniprot_id': str, 'chain': str},
        keep_default_na=False,
        na_values=['', '#N/A', '#N/A N/A', '#NA', '-1.#IND', '-1.#QNAN', '-NaN', '-nan', '1.#IND', '1.#QNAN', '<NA>', 'N/A', 'NULL', 'NaN', 'n/a', 'nan', 'null']
    )
    if 'is_reference' not in summary_df.columns:
        return find_structures_for_locus(locus_dir, colabfold=colabfold, colabfold_all_models=False)

    ref_rows = summary_df[summary_df['is_reference'].astype(str).str.strip().str.lower().isin(['true', '1', 'yes'])]
    if ref_rows.empty:
        passing = _pdb_rows_passing_cutoffs(summary_df)
        if passing:
            logging.warning(f"{locus_tag}: {summary_table_path} marks no reference structure, but PDB "
                            f"{', '.join(passing)} passes the default resolution/coverage cutoffs. The summary "
                            f"may be incomplete; check it or rebuild the structure stage.")
        return find_structures_for_locus(locus_dir, colabfold=colabfold, colabfold_all_models=False,
                                         summary_without_reference=not passing)
    if len(ref_rows) > 1:
        print(f"  ERROR: {len(ref_rows)} reference rows in {summary_table_path}. Using the first one.")
        logging.warning(f"{locus_tag}: {len(ref_rows)} structures are marked as reference in "
                        f"{summary_table_path}; using the first one ({ref_rows.iloc[0]['structure_id']}).")

    row = ref_rows.iloc[0]
    struct_type = str(row['structure_type']).strip().lower()
    struct_id = str(row['structure_id']).strip()
    uniprot_id = row['uniprot_id'] if isinstance(row['uniprot_id'], str) else ''
    uniprot_dir = os.path.join(locus_dir, uniprot_id.strip())

    candidates = []
    if struct_type == 'pdb':
        chain_ids = parse_chain_field(row['chain'])
        ref_pdb = os.path.join(uniprot_dir, reference_chain_filename(struct_id, chain_ids))
        # pocket_full_mode extracts every chain of the locus under PDB_<id>_chain_<chains>.pdb
        # and writes no '_ref' file, so the reference of such a run is looked for under that
        # name as well. The '_ref' names come first, so a run that has one keeps using it.
        full_mode_pdb = os.path.join(uniprot_dir, all_chains_filename(struct_id, chain_ids))
        candidates = [ref_pdb, ref_pdb[:-len('.pdb')] + '.cif',
                      full_mode_pdb, full_mode_pdb[:-len('.pdb')] + '.cif']
    elif struct_type == 'alphafold':
        candidates = [os.path.join(uniprot_dir, f"AF_{uniprot_id.strip() or struct_id}.pdb")]
    elif struct_type == 'colabfold':
        if not colabfold:
            print(f"  Reference for {locus_tag} is ColabFold but ColabFold is disabled.")
            return None
        candidates = sorted(glob.glob(os.path.join(locus_dir, 'CB_*.pdb')))

    for path in candidates:
        if files.file_check(path) and os.path.getsize(path) > 0:
            logging.info(f"  Using reference from summary table: {path}")
            return [path]

    expected = candidates[0] if candidates else f"{struct_type} {struct_id}"
    print(f"  ERROR: Reference structure from summary table not found for {locus_tag}: {expected}")
    logging.warning(f"Reference structure {expected} listed in {summary_table_path} was not found.")
    return None

def find_structures_for_locus(locus_dir, colabfold=False, colabfold_all_models=False, summary_without_reference=False):
    """
    Find ONLY the reference structure for a given locus_tag directory.
    
    Selection rules (DEFAULT TRACK - PDB/AF priority, CB as fallback only):
    1) Look for PDB reference structures (*_ref.pdb)
       (These are PDB chains extracted by extract_chain_from_pdb)
    2) If no '_ref.pdb' found, use AlphaFold models: files starting with 'AF_'
       (AlphaFold files don't need chain extraction)
    3) If no AlphaFold, use ColabFold models: files starting with 'CB_' if colabfold=True
       (ColabFold models generated locally - only as FALLBACK)
    4) If nothing found, return None
    
    NOTE: When colabfold_all_models=True, this function still returns ONLY the
    reference structure for the default pipeline. CB models are handled separately
    in the parallel ColabFold track.
    
    :param locus_dir: Path to the locus_tag directory.
    :param colabfold: Boolean indicating whether to consider ColabFold models as fallback.
    :param colabfold_all_models: Boolean (ignored here - CB handled separately in parallel track).
    :param summary_without_reference: The locus summary exists but marks no reference, i.e. no
        structure passed the cutoffs. Downloaded PDBs without a '*_ref.pdb' are then expected,
        not an error.
    :return: List of paths to structures to use.
    """

    # 1) First priority: Reference structures (*_ref.pdb)
    # Exclude folder pockets
    pdb_files = glob.glob(os.path.join(locus_dir, '**', 'PDB_*.pdb'), recursive=True)
    ref_files = glob.glob(os.path.join(locus_dir, '**', 'PDB*_ref.pdb'), recursive=True)
    ref_files = [f for f in ref_files if 'pockets' not in f.split(os.sep)]
    ref_files = sorted(set(ref_files))
    
    if len(ref_files) > 1:
        print(f"  ERROR: Found {len(ref_files)} '*_ref.pdb' files in {locus_dir}. There should be only ONE reference.")
        print(f"  Files found: {ref_files}")
        print(f"  Using first file: {ref_files[0]}")
        return [ref_files[0]]
    elif len(ref_files) == 1:
        print(f"  Using PDB reference: {ref_files[0]}")
        return [ref_files[0]]
    elif len(ref_files) == 0:
        if len(pdb_files) == 0:
            logging.info(f"  No PDB files found in {locus_dir}. Checking for CIF files...")
        elif summary_without_reference:
            logging.info(f"  {os.path.basename(os.path.normpath(locus_dir))}: none of its {len(pdb_files)} PDB "
                         f"structures passes the resolution/coverage cutoffs and there is no AlphaFold model, "
                         f"so it has no reference structure. To model it, enable ColabFold in config.yml "
                         f"(colabfold: enabled: True).")
        else:
            logging.info(f"  ERROR: Found {len(pdb_files)} PDB files in {locus_dir} but no '*_ref.pdb' file.")
            logging.warning(f" Error with reference structures in {locus_dir}. Please ensure that one PDB structure is marked as reference.")
        cif_files = glob.glob(os.path.join(locus_dir, '**', 'PDB_*.cif'), recursive=True)
        cif_ref_files = glob.glob(os.path.join(locus_dir, '**', 'PDB*_ref.cif'), recursive=True)
        cif_ref_files = [f for f in cif_ref_files if 'pockets' not in f.split(os.sep)]
        cif_ref_files = sorted(set(cif_ref_files))
        if len(cif_ref_files) > 1:
            print(f"  ERROR: Found {len(cif_ref_files)} '*_ref.cif' files in {locus_dir}. There should be only ONE reference.")
            print(f"  Files found: {cif_ref_files}")
            print(f"  Using first file: {cif_ref_files[0]}")
            return [cif_ref_files[0]]
        elif len(cif_ref_files) == 1:   
            print(f"  Using CIF reference: {cif_ref_files[0]}")
            return [cif_ref_files[0]]
        elif len(cif_ref_files) == 0 and len(cif_files) > 1:
            print(f"  ERROR: Found {len(cif_files)} CIF files in {locus_dir} but no '*_ref.cif' file.")
            logging.warning(f" Error with reference structures in {locus_dir}. Please ensure that one CIF structure is marked as reference.")
        elif len(cif_ref_files) == 0 and len(cif_files) == 0:
            logging.info(f"  No CIF files found in {locus_dir}. Checking for AlphaFold models...")
    
    # 2) Second priority: AlphaFold models (if no PDB ref exists)
    # Exclude folder pockets
    af_pdbs = glob.glob(os.path.join(locus_dir, '**', 'AF_*.pdb'), recursive=True)
    af_pdbs = [f for f in af_pdbs if 'pockets' not in f.split(os.sep)]
    af_pdbs = sorted(set(af_pdbs))
    
    if len(af_pdbs) > 1:
        print(f"  Warning: Found {len(af_pdbs)} AlphaFold models in {locus_dir}. Using first one.")
        print(f"  Using AlphaFold: {af_pdbs[0]}")
        return af_pdbs
    elif len(af_pdbs) == 1:
        #print(f"  Using AlphaFold model: {af_pdbs[0]}")
        return af_pdbs
    
    # 3) Third priority: ColabFold models (if no AlphaFold exists - FALLBACK ONLY)
    # Exclude folder pockets
    if colabfold:
        cb_pdbs = glob.glob(os.path.join(locus_dir, 'CB_*.pdb'))
        cb_pdbs = [f for f in cb_pdbs if 'pockets' not in f.split(os.sep) and 'colabfold_models' not in f.split(os.sep)]
        cb_pdbs = sorted(set(cb_pdbs))
        
        if len(cb_pdbs) > 1:
            print(f"  Warning: Found {len(cb_pdbs)} ColabFold models in {locus_dir}. Using first one.")
            print(f"  Using ColabFold: {cb_pdbs[0]}")
            return cb_pdbs
        elif len(cb_pdbs) == 1:
            print(f"  Using ColabFold model: {cb_pdbs[0]}")
            return cb_pdbs
    
    # 4) No reference structure found
    logging.info(f"  Warning: No reference structure found in {locus_dir} (checked: *_ref.pdb, *_ref.cif, AF_*.pdb, CB_*.pdb)")
    return None


##  ------------------- ColabFold functions ------------------- ##


def find_colabfold_for_locus(locus_dir):
    """
    Find ColabFold model for parallel processing (when colabfold_run_all=True).
    This is separate from the default structure selection.
    
    :param locus_dir: Path to the locus_tag directory.
    :return: List with ColabFold model path, or None if not found.
    """
    cb_pdbs = glob.glob(os.path.join(locus_dir, 'CB_*.pdb'))
    cb_pdbs = [f for f in cb_pdbs if 'pockets' not in f.split(os.sep) and 'colabfold_models' not in f.split(os.sep)]
    cb_pdbs = sorted(set(cb_pdbs))
    
    if len(cb_pdbs) >= 1:
        # Return first CB model for parallel track
        return [cb_pdbs[0]]
    
    return None

def locus_tag_to_fasta(locus_tag, gbk_path, output_fasta):
    """
    Extract the sequence for a given locus_tag from a GenBank file and save it to a FASTA file.
    :param locus_tag: Locus tag identifier.
    :param gbk_path: Path to the GenBank file.
    :param output_fasta: Path to the output FASTA file.
    """
    from Bio import SeqIO

    with open(gbk_path, 'r') as gbk_file:
        for record in SeqIO.parse(gbk_file, 'genbank'):
            for feature in record.features:
                if feature.type == 'CDS' and 'locus_tag' in feature.qualifiers:
                    if locus_tag in feature.qualifiers['locus_tag']:
                        sequence = feature.qualifiers.get('translation', [''])[0]
                        if sequence:
                            with open(output_fasta, 'w') as fasta_file:
                                fasta_file.write(f">{locus_tag}\n{sequence}\n")
                            print(f"Extracted sequence for {locus_tag} to {output_fasta}")
                            return
    
    # If we reach here, locus_tag was not found
    logging.error(f"Locus tag {locus_tag} not found in {gbk_path}")

def get_colabfold_plddt(colabfold_dir):
    """
    Extract average pLDDT score from ColabFold JSON output.
    
    :param colabfold_dir: Directory containing ColabFold results.
    :return: Average pLDDT score as float, or None if not found.
    """
    import json
    
    # Find the scores JSON file for rank_001
    scores_files = glob.glob(os.path.join(colabfold_dir, "*_scores_rank_001*.json"))
    
    if not scores_files:
        logging.warning(f"No pLDDT scores file found in {colabfold_dir}")
        return None
    
    scores_file = scores_files[0]
    
    try:
        with open(scores_file, 'r') as f:
            scores_data = json.load(f)
        
        # The JSON contains a 'plddt' key with a list of per-residue scores
        if 'plddt' in scores_data:
            plddt_values = scores_data['plddt']
            if plddt_values:
                avg_plddt = sum(plddt_values) / len(plddt_values)
                return round(avg_plddt, 2)
        
        logging.warning(f"No 'plddt' key found in {scores_file}")
        return None
        
    except Exception as e:
        logging.error(f"Error reading pLDDT scores from {scores_file}: {e}")
        return None

def update_summary_table_with_colabfold(locus_dir, locus_tag, uniprot_id, model_path, plddt_score):
    """
    Update or create the structure summary table to include ColabFold model.
    
    ColabFold is added when NO other structure is already marked as reference
    (no eligible PDB/AF).

    :param locus_dir: Directory of the locus_tag.
    :param locus_tag: Locus tag identifier.
    :param uniprot_id: UniProt ID associated with the locus_tag.
    :param model_path: Path to the ColabFold model PDB file.
    :param plddt_score: Average pLDDT score.
    """
    summary_table_path = os.path.join(locus_dir, f"{locus_tag}_structure_summary.tsv")

    # Check if there's already a reference structure marked in the table
    colabfold_is_reference = True  

    if os.path.exists(summary_table_path):
        # Keep "NA" as string (valid chain name) instead of treating it as NaN
        summary_df = pd.read_csv(
            summary_table_path,
            sep='\t',
            dtype={'structure_id': str, 'uniprot_id': str, 'chain': str},
            keep_default_na=False,
            na_values=['', '#N/A', '#N/A N/A', '#NA', '-1.#IND', '-1.#QNAN', '-NaN', '-nan', '1.#IND', '1.#QNAN', '<NA>', 'N/A', 'NULL', 'NaN', 'n/a', 'nan', 'null']
        )
        has_reference = (summary_df['is_reference'] == True).any()
        if has_reference:
            colabfold_is_reference = False  # Another structure is already reference
    
    # Create a new entry for the ColabFold model
    colabfold_entry = {
        "locus_tag": locus_tag,
        "uniprot_id": uniprot_id,
        "structure_type": "ColabFold",
        "structure_id": "CB_" + locus_tag,
        "method": "AlphaFold2",
        "resolution": None,
        "chain": "A",
        "residue_range": None,
        "coverage": 100.0,
        "sequence_length": None,
        "is_reference": colabfold_is_reference,
        "plddt": plddt_score
    }
    
    # Check if summary table exists
    if os.path.exists(summary_table_path):
        # Read existing table
        # Keep "NA" as string (valid chain name) instead of treating it as NaN
        summary_df = pd.read_csv(
            summary_table_path,
            sep='\t',
            dtype={'structure_id': str, 'uniprot_id': str, 'chain': str},
            keep_default_na=False,
            na_values=['', '#N/A', '#N/A N/A', '#NA', '-1.#IND', '-1.#QNAN', '-NaN', '-nan', '1.#IND', '1.#QNAN', '<NA>', 'N/A', 'NULL', 'NaN', 'n/a', 'nan', 'null']
        )
        
        # Check for existing ColabFold entry
        existing_cf = summary_df[
            (summary_df['structure_type'] == 'ColabFold')]

        if not existing_cf.empty:
            logging.info(f"ColabFold entry already exists in summary table for {locus_tag}, skipping update.")
            return

        # Add plddt column if it doesn't exist
        if 'plddt' not in summary_df.columns:
            summary_df['plddt'] = None
               
        # Append ColabFold entry
        summary_df = pd.concat([summary_df, pd.DataFrame([colabfold_entry])], ignore_index=True)
    else:
        # Create new table with just the ColabFold entry
        summary_df = pd.DataFrame([colabfold_entry])
    
    # Save updated table
    summary_df.to_csv(summary_table_path, sep='\t', index=False, quoting=csv.QUOTE_NONNUMERIC)
    logging.info(f"Updated summary table for {locus_tag} with ColabFold model (pLDDT: {plddt_score})")


def generate_colabfold_missing_single(locus_tag, output_path, organism_name, structures_dir, map_results, amber_option=False, gpu_option=False):
    """
    Generate ColabFold models for a SINGLE protein IF it lacks structures.
    
    Only runs ColabFold if no existing structures (PDB, AF, or ColabFold) are found.
    Skips processing if structures already exist.
    
    :param output_path: Directory of the oraganism output.
    :param organism_name: Name of organism.
    :param structures_dir: Directory where structures are stored.
    :param map_results: Dictionary mapping locus tags to UniProt IDs.
    :param amber_option: If True, generate Amber-relaxed models. Default is False (unrelaxed).
    :param gpu_option: If True, use GPU for Amber relaxation. Default is False (CPU relaxation).
    """

    if locus_tag in map_results:
        uniprot_id = map_results[locus_tag]
        if isinstance(uniprot_id, list):
            uniprot_id = uniprot_id[0]  # Get first UniProt ID
    else:
        uniprot_id = None  

    locus_dir = os.path.join(structures_dir, locus_tag)
    colab_dir = os.path.join(locus_dir, "colabfold_models")

    relaxed_file = os.path.join(locus_dir, f"CB_{locus_tag}_relaxed1.pdb")
    unrelaxed_file = os.path.join(locus_dir, f"CB_{locus_tag}_unrelaxed1.pdb")

    dest_file = relaxed_file if amber_option else unrelaxed_file

    if os.path.exists(locus_dir):
        
        if not files.file_check(dest_file):
            # Check if there are ANY downloaded structures (PDB or AlphaFold)
            # This prevents ColabFold from running when structures exist but chain extraction failed
            pdb_structures = (
                glob.glob(os.path.join(locus_dir, "**", "PDB_*.pdb"), recursive=True) +
                glob.glob(os.path.join(locus_dir, "**", "PDB_*.cif"), recursive=True)
            )
            af_structures = glob.glob(os.path.join(locus_dir, "**", "AF_*.pdb"), recursive=True)

            if pdb_structures or af_structures:
                logging.info(f"Structures already exist for {locus_tag} (PDB: {len(pdb_structures)}, AF: {len(af_structures)}). Skipping ColabFold.")
                return
            
            # Also check using find_structures_for_locus (checks for _ref.pdb)
            pdb_file = find_structures_for_locus(locus_dir, colabfold=False, colabfold_all_models=False)
            if not pdb_file:
                logging.info(f"No structures found for {locus_dir}")
                logging.info(f"Generating models with ColabFold for {locus_dir}")
                # Extract sequence to FASTA
                fasta_file = os.path.join(locus_dir, f"{locus_tag}.fasta")
                locus_tag_to_fasta(
                    locus_tag,
                    os.path.join(output_path, organism_name, "genome", f"{organism_name}.gbk"),
                    fasta_file
                )
                
                os.makedirs(colab_dir, exist_ok=True)

                #Check if colab .done.txt file already exists to skip re-running
                output_colab_file = os.path.join(colab_dir, f"{locus_tag}.done.txt")
                if not os.path.exists(output_colab_file):
                    programs.run_colabfold_batch(fasta_file, colab_dir, amber=amber_option, gpu_relax=gpu_option)
                else:
                    logging.info(f"ColabFold .done.txt file found for {locus_tag}, skipping re-run.")

    
                model_copied = False
                if amber_option:
                    #find resulting relaxed model pdb
                    glob_pattern = os.path.join(colab_dir, "*_relaxed_rank_001*.pdb")
                    relaxed_models = glob.glob(glob_pattern)
                    if len(relaxed_models) == 1:
                        logging.info(f"  ColabFold relaxed model generated for {locus_tag}: {relaxed_models[0]}")
                        #copy to main locus_dir
                        shutil.copy2(relaxed_models[0], dest_file)
                        model_copied = True
                    else:
                        logging.warning(f"  Warning: Expected 1 relaxed model, found {len(relaxed_models)} for {locus_tag}")
                else:
                    #find resulting unrelaxed model pdb
                    glob_pattern = os.path.join(colab_dir, "*_unrelaxed_rank_001*.pdb")
                    unrelaxed_models = glob.glob(glob_pattern)
                    if len(unrelaxed_models) == 1:
                        logging.info(f"  ColabFold unrelaxed model generated for {locus_tag}: {unrelaxed_models[0]}")
                        #copy to main locus_dir
                        shutil.copy2(unrelaxed_models[0], dest_file)
                        model_copied = True
                    else:
                        logging.warning(f"  Warning: Expected 1 unrelaxed model, found {len(unrelaxed_models)} for {locus_tag}")
                
                # Update summary table with ColabFold model
                if model_copied:
                    plddt_score = get_colabfold_plddt(colab_dir)
                    update_summary_table_with_colabfold(locus_dir, locus_tag, uniprot_id, dest_file, plddt_score)
                    logging.info(f"  Added ColabFold model to summary table for {locus_tag}")
        else:
            logging.info(f"ColabFold model already exists for {locus_tag}.")
            plddt_score = get_colabfold_plddt(colab_dir)
            update_summary_table_with_colabfold(locus_dir, locus_tag, uniprot_id, dest_file, plddt_score)
            print(f"  Updated summary table with existing ColabFold model for {locus_tag} (pLDDT: {plddt_score})")
    else:
        logging.error(f"The directory '{locus_dir}' was not found.")

def generate_colabfold_missing(output_path, organism_name, amber_option=False, gpu_option=False):
    """
    Generate ColabFold models for proteins MISSING structures.
    
    Scans all proteins in the genome and runs ColabFold only for those without
    existing structures (PDB, AlphaFold, or previous ColabFold models).
    
    :param output_path: Directory of the oraganism output.
    :param organism_name: Name of organism.
    :param amber_option: If True, generate Amber-relaxed models. Default is False (unrelaxed).
    :param gpu_option: If True, use GPU for Amber relaxation. Default is False (CPU relaxation).
    """

    structures_dir = os.path.join(output_path, organism_name, "structures")
    
    if not os.path.exists(structures_dir):
        logging.error(f"The directory '{structures_dir}' was not found.")
        return

    proteome_ids_file = os.path.join(structures_dir, 'uniprot_files', f'uniprot_{organism_name}_id_mapping.json')

    if files.file_check(proteome_ids_file):
        map_results = files.json_to_dict(proteome_ids_file)
    else:
        map_results = {}
        logging.warning(f"UniProt ID mapping file not found: {proteome_ids_file}")

    all_locus = metadata.ref_gbk_locus(output_path, organism_name)

    for locus_tag in tqdm(all_locus, desc='Locus tags'):
        try:
            generate_colabfold_missing_single(locus_tag, output_path, organism_name, structures_dir, map_results, amber_option, gpu_option)
        except Exception as e:
            logging.error(f"Error occurred while running ColabFold for {locus_tag}: {e}")

def generate_colabfold_all_single(locus_tag, output_path, organism_name, structures_dir, map_results, amber_option=False, gpu_option=False):
    """
    Generate ColabFold models for a SINGLE protein (ALL proteins mode).
    
    Runs ColabFold for every protein regardless of existing structures.
        
    :param output_path: Directory of the oraganism output.
    :param organism_name: Name of organism.
    :param structures_dir: Directory where structures are stored.
    :param map_results: Dictionary mapping locus tags to UniProt IDs.
    :param amber_option: If True, generate Amber-relaxed models. Default is False (unrelaxed).
    :param gpu_option: If True, use GPU for Amber relaxation. Default is False (CPU relaxation).
    """

    if locus_tag in map_results:
        uniprot_id = map_results[locus_tag]
        if isinstance(uniprot_id, list):
            uniprot_id = uniprot_id[0]  # Get first UniProt ID
    else:
        uniprot_id = None  

    locus_dir = os.path.join(structures_dir, locus_tag)
    colab_dir = os.path.join(locus_dir, "colabfold_models")

    relaxed_file = os.path.join(locus_dir, f"CB_{locus_tag}_relaxed1.pdb")
    unrelaxed_file = os.path.join(locus_dir, f"CB_{locus_tag}_unrelaxed1.pdb")

    dest_file = relaxed_file if amber_option else unrelaxed_file

    if os.path.exists(locus_dir):
        
        if not files.file_check(dest_file):
            logging.info(f"Generating models with ColabFold for {locus_dir}")
            # Extract sequence to FASTA
            fasta_file = os.path.join(locus_dir, f"{locus_tag}.fasta")
            locus_tag_to_fasta(
                locus_tag,
                os.path.join(output_path, organism_name, "genome", f"{organism_name}.gbk"),
                fasta_file
            )
            
            os.makedirs(colab_dir, exist_ok=True)

            # Check if colab .done.txt file already exists to skip re-running
            output_colab_file = os.path.join(colab_dir, f"{locus_tag}.done.txt")
            if not os.path.exists(output_colab_file):
                programs.run_colabfold_batch(fasta_file, colab_dir, amber=amber_option, gpu_relax=gpu_option)
            else:
                logging.info(f"ColabFold .done.txt file found for {locus_tag}, skipping re-run.")

            model_copied = False
            if amber_option:
                #find resulting relaxed model pdb
                glob_pattern = os.path.join(colab_dir, "*_relaxed_rank_001*.pdb")
                relaxed_models = glob.glob(glob_pattern)
                if len(relaxed_models) == 1:
                    logging.info(f"  ColabFold relaxed model generated for {locus_tag}: {relaxed_models[0]}")
                    #copy to main locus_dir
                    shutil.copy2(relaxed_models[0], dest_file)
                    model_copied = True
                else:
                    logging.warning(f"  Warning: Expected 1 relaxed model, found {len(relaxed_models)} for {locus_tag}")
            else:
                #find resulting unrelaxed model pdb
                glob_pattern = os.path.join(colab_dir, "*_unrelaxed_rank_001*.pdb")
                unrelaxed_models = glob.glob(glob_pattern)
                if len(unrelaxed_models) == 1:
                    logging.info(f"  ColabFold unrelaxed model generated for {locus_tag}: {unrelaxed_models[0]}")
                    #copy to main locus_dir
                    shutil.copy2(unrelaxed_models[0], dest_file)
                    model_copied = True
                else:
                    logging.warning(f"  Warning: Expected 1 unrelaxed model, found {len(unrelaxed_models)} for {locus_tag}")
            # Update summary table with ColabFold model
            if model_copied:
                plddt_score = get_colabfold_plddt(colab_dir)
                update_summary_table_with_colabfold(locus_dir, locus_tag, uniprot_id, dest_file, plddt_score)
                logging.info(f"  Added ColabFold model to summary table for {locus_tag}")
        else:
            plddt_score = get_colabfold_plddt(colab_dir)
            update_summary_table_with_colabfold(locus_dir, locus_tag, uniprot_id, dest_file, plddt_score)
            logging.info(f"ColabFold model already exists for {locus_tag}.")
            print(f"  Updated summary table with existing ColabFold model for {locus_tag} (pLDDT: {plddt_score})")
    else:
        logging.error(f"The directory '{locus_dir}' was not found.")

def generate_colabfold_all(output_path, organism_name, amber_option=False, gpu_option=False):
    """
    Generate ColabFold models for ALL proteins in the genome.
    
    Runs ColabFold for every protein, regardless of existing structures.
    Useful for complete proteome coverage, bulk updates, or benchmarking.
        
    :param output_path: Directory of the oraganism output.
    :param organism_name: Name of organism.
    :param amber_option: If True, generate Amber-relaxed models. Default is False (unrelaxed).
    :param gpu_option: If True, use GPU for Amber relaxation. Default is False (CPU relaxation).
    """
    structures_dir = os.path.join(output_path, organism_name, "structures")
    
    if not os.path.exists(structures_dir):
        logging.error(f"The directory '{structures_dir}' was not found.")
        return

    proteome_ids_file = os.path.join(structures_dir, 'uniprot_files', f'uniprot_{organism_name}_id_mapping.json')

    if files.file_check(proteome_ids_file):
        map_results = files.json_to_dict(proteome_ids_file)
    else:
        map_results = {}
        logging.warning(f"UniProt ID mapping file not found: {proteome_ids_file}")

    all_locus = metadata.ref_gbk_locus(output_path, organism_name)

    for locus_tag in tqdm(all_locus, desc='Locus tags'):
        try:
            generate_colabfold_all_single(locus_tag, output_path, organism_name, structures_dir, map_results, amber_option, gpu_option)
        except Exception as e:
            logging.error(f"Error occurred while running ColabFold for {locus_tag}: {e}")


##  ------------------- Pocket functions ------------------- ##

def select_structures_for_pockets(locus_dir, full_mode=False, resolution_cutoff=3.5, coverage_cutoff=40.0, colabfold=False, colabfold_all_models=False):
    """
    Select structures for pocket prediction based on the specified mode.
    
    Modes:
    - 'ref': Select only the reference structure.
    - 'all': Select all available structures.

    :param locus_dir: Path to the locus_tag directory.
    :param full_mode: Boolean, if True processes all structures in each locus directory.
    :param resolution_cutoff: Float, maximum resolution to consider for selecting structures.
    :param coverage_cutoff: Float, minimum coverage to consider for selecting structures.
    :param colabfold: Boolean, if True includes ColabFold models in the selection.
    :param colabfold_all_models: Boolean, if True includes all ColabFold models instead of just the top-ranked one.
    
    :return: Both lists: 1) paths to selected structures, 2) their IDs.
    """

    if resolution_cutoff == None:
        resolution_cutoff = 3.5
        print(f"  No resolution cutoff provided, using default: {resolution_cutoff} Å")
    if coverage_cutoff == None:
        coverage_cutoff = 40.0
        print(f"  No coverage cutoff provided, using default: {coverage_cutoff} %")

    selected_structures_path = []
    selected_structures_ids = []

    locus_tag = os.path.basename(locus_dir)
    
    summary_table_path = os.path.join(locus_dir, f"{locus_tag}_structure_summary.tsv")

    if not full_mode:
        ref_structure = find_reference_structure_from_summary(locus_dir, colabfold=colabfold)
        if ref_structure:
            selected_structures_path.extend(ref_structure)
        else:
            logging.info(f"  Warning: No reference structure found in {locus_dir}.")
    else:
        elegible_pdbs = False
        elegible_af = False
        if files.file_check(summary_table_path):
            # Keep "NA" as string (valid chain name) instead of treating it as NaN
            summary_df = pd.read_csv(summary_table_path, sep='\t', dtype={'structure_id': str, 'uniprot_id': str, 'chain': str}, keep_default_na=False, na_values=['', '#N/A', '#N/A N/A', '#NA', '-1.#IND', '-1.#QNAN', '-NaN', '-nan', '1.#IND', '1.#QNAN', '<NA>', 'N/A', 'NULL', 'NaN', 'n/a', 'nan', 'null'])
            #DF of PDBS
            PDBs_summary_df = summary_df[summary_df['structure_type'] == 'PDB']
            AFs_summary_df = summary_df[summary_df['structure_type'] == 'AlphaFold']
            CFs_summary_df = summary_df[summary_df['structure_type'] == 'ColabFold']

            for _, row in PDBs_summary_df.iterrows():
                uniprot_id = row['uniprot_id']
                if not uniprot_id or not isinstance(uniprot_id, str) or pd.isna(uniprot_id) or uniprot_id.strip() == '':
                    print(f"  Warning: Missing UniProt ID for structure {row['structure_id']} in {locus_dir}, skipping.")
                    continue

                struct_type = row['structure_type']
                struct_id = row['structure_id']
                coverage = row.get('coverage', None)
                resolution = row.get('resolution', None)
                
                uniprot_dir = os.path.join(locus_dir, uniprot_id)
                
                if (coverage is not None and coverage >= coverage_cutoff) and (resolution is not None and resolution <= resolution_cutoff):
                    
                    # PDB files - look for chain extracted files
                    pdb_glob = os.path.join(uniprot_dir, f"PDB_{struct_id}_*.pdb")
                    pdb_files = glob.glob(pdb_glob)
                    # Cif files - look for chain extracted files
                    cif_glob = os.path.join(uniprot_dir, f"PDB_{struct_id}_*.cif")
                    cif_files = glob.glob(cif_glob)

                    if pdb_files:
                        pdb_file_path = pdb_files[0]
                        # Check file validity
                        try:
                            pdb_valid = files.file_check(pdb_file_path) and os.path.getsize(pdb_file_path) > 0
                        except OSError:
                            pdb_valid = False
                    else:
                        pdb_file_path = None
                        pdb_valid = False
                    
                    if cif_files:
                        cif_file_path = cif_files[0]
                        try:
                            cif_valid = files.file_check(cif_file_path) and os.path.getsize(cif_file_path) > 0
                        except OSError:
                            cif_valid = False
                    else:
                        cif_file_path = None
                        cif_valid = False                    

                    
                    if pdb_valid:
                        selected_structures_path.extend([pdb_file_path])
                        selected_structures_ids.extend([struct_id])
                        elegible_pdbs = True
                    elif cif_valid:
                        selected_structures_path.extend([cif_file_path])
                        selected_structures_ids.extend([struct_id])
                        elegible_pdbs = True
                    else:
                        print(f"  Warning: No valid PDB or CIF file for {struct_id} in {locus_dir}.")
            
            if not elegible_pdbs and not AFs_summary_df.empty:
                for _, row in AFs_summary_df.iterrows():
                    uniprot_id = row['uniprot_id']
                    if not uniprot_id or not isinstance(uniprot_id, str) or pd.isna(uniprot_id) or uniprot_id.strip() == '':
                        print(f"  Warning: Missing UniProt ID for AlphaFold structure in {locus_dir}, skipping.")
                        continue
                    uniprot_dir = os.path.join(locus_dir, uniprot_id)
                    af_file_path = os.path.join(uniprot_dir, f"AF_{uniprot_id}.pdb")
                                        
                    try:
                        af_valid = files.file_check(af_file_path) and os.path.getsize(af_file_path) > 0
                    except OSError:
                        af_valid = False
                    
                    if af_valid:
                        selected_structures_path.extend([af_file_path])
                        selected_structures_ids.extend([f"AF_{uniprot_id}"])
                        elegible_af = True
                    else:
                        print(f"  Warning: No valid AlphaFold file for {uniprot_id} in {locus_dir}.")
            if not elegible_pdbs and not elegible_af and not CFs_summary_df.empty:
                for _, row in CFs_summary_df.iterrows():
                    struct_id = row['structure_id']
                    # Look for CB_*.pdb in locus_dir
                    glob_pattern = os.path.join(locus_dir, f"{struct_id}*.pdb")
                    cf_files = glob.glob(glob_pattern)
                    if not cf_files:
                        print(f"  Warning: No ColabFold file found for {struct_id} in {locus_dir}.")
                        continue 
                    cf_file_path = cf_files[0]
                    try:
                        cf_valid = files.file_check(cf_file_path) and os.path.getsize(cf_file_path) > 0
                    except OSError:
                        cf_valid = False
                    
                    if cf_valid:
                        selected_structures_path.extend([cf_file_path])
                        selected_structures_ids.extend([struct_id])
                    else:
                        print(f"  Warning: No valid ColabFold file for {locus_dir}.")       
    return selected_structures_path, selected_structures_ids


##  ------------------- Pocket pLDDT ------------------- ##
# Predicted models (AlphaFold DB, ColabFold) store the per-residue
# pLDDT in the B-factor column. A model with a good average pLDDT can still have
# its top pocket between disordered loops, whose coordinates are arbitrary: the
# pocket is then an artefact of the model. Each pocket therefore gets the mean
# pLDDT of its lining residues and the fraction of them below 50 (disordered).
# Experimental structures get None: their B-factor is atomic mobility, not
# confidence, and is not comparable.
PREDICTED_MODEL_PREFIXES = ('AF_', 'CB_')
POCKET_PLDDT_KEYS = ('mean_plddt', 'frac_plddt_lt50')
PLDDT_DISORDER_CUTOFF = 50.0
# The best pocket of a predicted model must have a mean pLDDT of at least this;
# when the top-scoring pocket fails, the next one by score is taken. When no
# pocket passes, the top-scoring pocket is kept (plddt_filter 'none_passed').
POCKET_MIN_MEAN_PLDDT = 70.0


def is_predicted_model(structure_name):
    """
    Whether a structure file or pocket folder name belongs to a predicted model.

    :param structure_name: File name, path or pocket folder name (AF_<uniprot>,
        CB_<locus>..., PDB_<code>_<chain>_ref...).
    :return: True for AlphaFold and ColabFold models.
    """
    return os.path.basename(str(structure_name)).startswith(PREDICTED_MODEL_PREFIXES)


def _pocket_residue_key(chain, number, icode=''):
    return str(chain).strip(), int(number), (icode or '').strip()


def residue_plddt_map(structure_file):
    """
    Per-residue pLDDT of a predicted model, read from the B-factor column.

    The CA atom is used, as some formats give every atom its own value; residues
    without CA take their first atom. Values on a 0-1 scale are converted to 0-100.

    :param structure_file: Path of a PDB file.
    :return: Dict {(chain, resseq, icode): pLDDT}, empty when unreadable.
    """
    plddt, first_atom = {}, {}
    try:
        with open(structure_file, encoding='utf-8', errors='replace') as handle:
            for line in handle:
                if line.startswith('ENDMDL'):
                    break
                if not line.startswith('ATOM') or len(line) < 66:
                    continue
                try:
                    key = _pocket_residue_key(line[21], line[22:26], line[26])
                    value = float(line[60:66])
                except ValueError:
                    continue
                first_atom.setdefault(key, value)
                if line[12:16].strip() == 'CA':
                    plddt[key] = value
    except OSError as error:
        logging.warning(f'Cannot read pLDDT from {structure_file}: {error}')
        return {}
    for key, value in first_atom.items():
        plddt.setdefault(key, value)
    if plddt and max(plddt.values()) <= 1.0:
        plddt = {key: value * 100 for key, value in plddt.items()}
    return plddt


def pocket_plddt_stats(residue_keys, plddt_map):
    """
    Mean pLDDT of a pocket and fraction of its residues with pLDDT < 50.

    :param residue_keys: Iterable of (chain, resseq, icode) lining the pocket.
    :param plddt_map: Output of residue_plddt_map.
    :return: Dict with mean_plddt and frac_plddt_lt50 (None when no residue maps).
    """
    values = [plddt_map[key] for key in set(residue_keys) if key in plddt_map]
    if not values:
        return dict.fromkeys(POCKET_PLDDT_KEYS)
    return {
        'mean_plddt': round(sum(values) / len(values), 2),
        'frac_plddt_lt50': round(sum(value < PLDDT_DISORDER_CUTOFF for value in values) / len(values), 3),
    }


def fpocket_pocket_residues(atm_file):
    """
    Residues lining an fpocket pocket, from its pocketN_atm.pdb file.

    :param atm_file: Path of pocketN_atm.pdb.
    :return: Set of (chain, resseq, icode).
    """
    residues = set()
    try:
        with open(atm_file, encoding='utf-8', errors='replace') as handle:
            for line in handle:
                if line.startswith(('ATOM', 'HETATM')) and len(line) >= 27:
                    try:
                        residues.add(_pocket_residue_key(line[21], line[22:26], line[26]))
                    except ValueError:
                        continue
    except OSError:
        pass
    return residues


def p2rank_pocket_residues(residue_ids):
    """
    Residues of a P2Rank pocket, from the residue_ids field ('A_12 A_13B ...').

    :param residue_ids: residue_ids value of a *_predictions.csv row.
    :return: Set of (chain, resseq, icode).
    """
    residues = set()
    for token in str(residue_ids or '').split():
        chain, _, number = token.rpartition('_')
        match = re.fullmatch(r'(-?\d+)([A-Za-z]?)', number)
        if chain and match:
            residues.add(_pocket_residue_key(chain, match.group(1), match.group(2)))
    return residues


def pocket_input_structure(pocket_folder, suffix):
    """
    Structure file a pocket folder was computed from.

    Pocket folders live in <locus>/pockets/<name>_fpocket|_p2rank and the input is
    <name>.pdb elsewhere in the locus folder (<locus>/<uniprot>/AF_<uniprot>.pdb,
    <locus>/CB_<locus>....pdb).

    :param pocket_folder: Path of the pocket folder.
    :param suffix: '_fpocket' or '_p2rank'.
    :return: Path, or None when not found.
    """
    folder = os.path.normpath(pocket_folder)
    name = os.path.basename(folder)
    if name.endswith(suffix):
        name = name[:-len(suffix)]
    locus_dir = os.path.dirname(os.path.dirname(folder))
    for root, dirs, list_files in os.walk(locus_dir):
        dirs[:] = sorted(d for d in dirs if d != 'pockets' and not d.endswith(('_fpocket', '_p2rank')))
        if f'{name}.pdb' in list_files:
            return os.path.join(root, f'{name}.pdb')
    return None


def pocket_folder_residues(pocket_folder, method, pocket_label):
    """
    Residues of one pocket of an fpocket or P2Rank run.

    :param pocket_folder: Path of the <name>_fpocket or <name>_p2rank folder.
    :param method: 'fpocket' or 'p2rank'.
    :param pocket_label: Label as stored in best_*.json ('Pocket 3', 'Pocket pocket1  ').
    :return: Set of (chain, resseq, icode); empty when not found.
    """
    label = re.sub(r'^Pocket\s+', '', str(pocket_label).strip()).strip()
    if method == 'fpocket':
        return fpocket_pocket_residues(os.path.join(pocket_folder, 'pockets', f'pocket{label}_atm.pdb'))
    for csv_file in glob.glob(os.path.join(pocket_folder, '*_predictions.csv')):
        try:
            df = pd.read_csv(csv_file, sep=',', skipinitialspace=True)
        except Exception as error:
            logging.warning(f'Cannot read {csv_file}: {error}')
            return set()
        df.columns = df.columns.str.strip()
        rows = df[df['name'].astype(str).str.strip() == label]
        if not rows.empty:
            return p2rank_pocket_residues(rows.iloc[0].get('residue_ids', ''))
    return set()


# The best fpocket and P2Rank pockets point to the same site when at least this
# share of the smaller pocket's residues is in both.
POCKET_SAME_SITE_MIN_OVERLAP = 50.0
POCKET_AGREEMENT_COLUMNS = ('fpocket_p2rank_shared_residues', 'fpocket_p2rank_overlap', 'fpocket_p2rank_same_site')


def pocket_method_agreement(locus_dir, fpocket_label, p2rank_label):
    """
    Overlap between the best fpocket and the best P2Rank pocket of the reference structure.

    Both pockets must come from the same structure (the locus reference, default
    track), so residues are compared by chain and number directly.

    :param locus_dir: Path of the locus folder.
    :param fpocket_label: Best fpocket pocket label ('Pocket 3').
    :param p2rank_label: Best P2Rank pocket label ('Pocket pocket1  ').
    :return: Dict with fpocket_p2rank_shared_residues, fpocket_p2rank_overlap
        (% of the smaller pocket) and fpocket_p2rank_same_site; None values when
        either pocket is missing.
    """
    result = dict.fromkeys(POCKET_AGREEMENT_COLUMNS)
    if not fpocket_label or not p2rank_label or 'No_pockets' in (fpocket_label, p2rank_label):
        return result
    pockets_dir = os.path.join(locus_dir, 'pockets')
    if not os.path.isdir(pockets_dir):
        return result
    folders = {}
    for method, suffix in (('fpocket', '_fpocket'), ('p2rank', '_p2rank')):
        candidates = [d for d in os.listdir(pockets_dir)
                      if d.endswith(suffix) and not d.startswith('CB_') and os.path.isdir(os.path.join(pockets_dir, d))]
        folder = _reference_pocket_folder(locus_dir, candidates, suffix)
        if not folder:
            return result
        folders[method] = folder
    if folders['fpocket'][:-len('_fpocket')] != folders['p2rank'][:-len('_p2rank')]:
        return result
    fp_residues = pocket_folder_residues(os.path.join(pockets_dir, folders['fpocket']), 'fpocket', fpocket_label)
    pr_residues = pocket_folder_residues(os.path.join(pockets_dir, folders['p2rank']), 'p2rank', p2rank_label)
    if not fp_residues or not pr_residues:
        return result
    shared = len(fp_residues & pr_residues)
    overlap = round(100.0 * shared / min(len(fp_residues), len(pr_residues)), 1)
    return {
        'fpocket_p2rank_shared_residues': shared,
        'fpocket_p2rank_overlap': overlap,
        'fpocket_p2rank_same_site': overlap >= POCKET_SAME_SITE_MIN_OVERLAP,
    }


def _model_plddt_map(pocket_folder, suffix):
    """pLDDT map of the model behind a pocket folder, or None for experimental structures."""
    if not is_predicted_model(os.path.basename(os.path.normpath(pocket_folder))):
        return None
    structure_file = pocket_input_structure(pocket_folder, suffix)
    if not structure_file:
        logging.warning(f'Model structure for {pocket_folder} not found; pocket pLDDT left empty.')
        return {}
    return residue_plddt_map(structure_file)


def annotate_fpocket_plddt(fpocket_folder, pockets):
    """
    Add mean_plddt and frac_plddt_lt50 to every pocket of one fpocket run.

    :param fpocket_folder: Path of the <name>_fpocket folder.
    :param pockets: Dict {'Pocket N': {...}} parsed from <name>_info.txt (modified in place).
    :return: The same dict.
    """
    if not isinstance(pockets, dict):
        return pockets
    plddt_map = _model_plddt_map(fpocket_folder, '_fpocket')
    for label, props in pockets.items():
        if not isinstance(props, dict):
            continue
        if plddt_map is None:
            props.update(dict.fromkeys(POCKET_PLDDT_KEYS))
            continue
        number = label.split()[-1]
        atm_file = os.path.join(fpocket_folder, 'pockets', f'pocket{number}_atm.pdb')
        props.update(pocket_plddt_stats(fpocket_pocket_residues(atm_file), plddt_map))
    return pockets


def _pockets_missing_plddt(pockets_by_structure):
    """True when a parsed pocket dict ({structure: {pocket: props}}) predates the pLDDT keys."""
    for pockets in (pockets_by_structure or {}).values():
        if isinstance(pockets, dict):
            for props in pockets.values():
                if isinstance(props, dict) and 'mean_plddt' not in props:
                    return True
    return False


def _best_pockets_missing_plddt(best_by_structure):
    """True when a best-pocket dict ({structure: {pocket, score...}}) predates the pLDDT filter."""
    if isinstance(best_by_structure, list):
        return any(_best_pockets_missing_plddt(item) for item in best_by_structure)
    for props in (best_by_structure or {}).values():
        if isinstance(props, dict) and props.get('pocket') is not None \
                and props.get('plddt_cutoff') != POCKET_MIN_MEAN_PLDDT:
            return True
    return False


def select_pocket_by_score(pockets, score_key, min_mean_plddt=POCKET_MIN_MEAN_PLDDT):
    """
    Best pocket of one structure: highest score among pockets passing the pLDDT cutoff.

    Pockets of experimental structures have mean_plddt None and all pass. For a
    predicted model, a pocket passes when its mean pLDDT is >= min_mean_plddt; if
    none passes, the highest-scoring pocket is returned anyway. Only pockets with a
    score > 0 are candidates, as before.

    :param pockets: Dict {'Pocket N': {score_key: float, 'mean_plddt': ..., ...}}.
    :param score_key: 'Druggability Score' (fpocket) or 'probability' (P2Rank).
    :param min_mean_plddt: Minimum mean pLDDT of the pocket residues.
    :return: Dict with pocket (label or None), score, mean_plddt, frac_plddt_lt50,
        plddt_filter ('not_model', 'passed', 'none_passed') and plddt_cutoff.
    """
    scored = []
    for label, props in pockets.items():
        if not isinstance(props, dict):
            continue
        score = props.get(score_key)
        if isinstance(score, (int, float)) and score > 0:
            scored.append((label, score, props))

    result = {'pocket': None, 'score': 0, **dict.fromkeys(POCKET_PLDDT_KEYS),
              'plddt_filter': None, 'plddt_cutoff': min_mean_plddt}
    if not scored:
        return result

    is_model = any(props.get('mean_plddt') is not None for _, _, props in scored)
    if is_model:
        passing = [item for item in scored
                   if item[2].get('mean_plddt') is not None and item[2]['mean_plddt'] >= min_mean_plddt]
        pool = passing or scored
        result['plddt_filter'] = 'passed' if passing else 'none_passed'
    else:
        pool = scored
        result['plddt_filter'] = 'not_model'

    # max() keeps the first of equal scores, as the former strict '>' loop did.
    label, score, props = max(pool, key=lambda item: item[1])
    result.update({'pocket': label, 'score': score,
                   **{key: props.get(key) for key in POCKET_PLDDT_KEYS}})
    return result


##  ------------------- FPocket functions ------------------- ##

def FPocket_models(directory):
    """
    Run Fpocket for all .pdb in a directory.
    Results are saved inside each fpocket output directory as all_pockets.json.

    :param directory: Directory with the models.
    """

    if os.path.exists(directory):
        for protein in tqdm(os.listdir(directory), desc="Processing", unit="protein"):
            protein_path = os.path.join(directory, protein)
            for template in os.listdir(protein_path):
                template_path = os.path.join(protein_path, template)
                for model_file in os.listdir(template_path):
                    model_pdb_path = os.path.join(template_path, model_file)
                    if os.path.isfile(model_pdb_path) and model_file.endswith('.pdb'):
                        fpocket_outdir = os.path.splitext(model_pdb_path)[0] + "_fpocket"
                        if not os.path.exists(fpocket_outdir):
                            print(f'Run Fpocket for {model_pdb_path}')
                            programs.run_fpocket(template_path, model_pdb_path)
                            print(f'FPocket prediction for {model_file} in {fpocket_outdir}.')
                            pockets_dict = pockets_data_to_dict(fpocket_outdir)
                            pockets_filter(pockets_dict)
    else:
        logging.error(f"The directory '{directory}' not found.")

def fpocket_for_structure(pdb, output_path, pockets_dir, container_engine='docker'):
    """
    Run Fpocket for a single PDB structure.

    This function uses the `run_fpocket` function from the `programs` module.
    Results are generated by Fpocket in a directory named '<pdb_basename>_fpocketc'
    inside `output_path`, and then moved into `pockets_dir`.

    :param pdb: Path to the PDB file.
    :param output_path: Directory where Fpocket will write its output.
    :param pockets_dir: Directory where the final pockets results will be stored.
    :param container_engine: Container engine to use ('docker' or 'singularity').
    """

    fpocket_outdir = os.path.basename(os.path.splitext(pdb)[0]) + "_fpocket"
    results_path = os.path.join(pockets_dir, fpocket_outdir)

    if not os.path.exists(results_path):
        print(f'Running Fpocket for {pdb}')
        programs.run_fpocket(output_path, pdb, container_engine=container_engine)

        # Move the fpocket results to the pockets directory
        source_path = os.path.join(output_path, fpocket_outdir)
        
        # Remove destination if it exists (handles race conditions)
        if os.path.exists(results_path):
            shutil.rmtree(results_path)
        
        shutil.move(source_path, pockets_dir)

        print(f'FPocket prediction for {pdb} completed.')
    else:
        logging.info(f'Fpocket results for {pdb} already present.')



def pockets_finder_for_locus(locus_dir, container_engine='docker', full_mode=False, colabfold=False, colabfold_all_models=False, resolution_cutoff=3.5, coverage_cutoff=40.0):
    """
    Run Fpocket for the selected structures in a locus_tag directory.

    This function handles TWO tracks:
    1) DEFAULT TRACK: Reference structure (PDB/AF priority, CB as fallback)
    2) PARALLEL COLABFOLD TRACK: CB model (only when colabfold_all_models=True)

    :param locus_dir: Path to the locus_tag directory.
    :param container_engine: Container engine to use ('docker' or 'singularity').
    :param full_mode: If True, process all PDB files in the locus directory.
    :param colabfold: If True, consider ColabFold as fallback in default track.
    :param colabfold_all_models: If True, run parallel CB track for ALL proteins.
    :param resolution_cutoff: Float, maximum resolution to consider for selecting structures.
    :param coverage_cutoff: Float, minimum coverage to consider for selecting structures.
    """

    if os.path.exists(locus_dir):

        pockets_dir = os.path.join(locus_dir, 'pockets')
        os.makedirs(pockets_dir, exist_ok=True)

        # TRACK 1: DEFAULT - Select reference structure (PDB/AF priority, CB fallback)
        if not full_mode:
            pdb_files = find_reference_structure_from_summary(locus_dir, colabfold=colabfold)
            if pdb_files:
                for pdb_file in pdb_files:
                    logging.info(f"Running Fpocket on default structure: {pdb_file}")
                    pdb_parent_dir = os.path.dirname(pdb_file)
                    fpocket_for_structure(pdb_file, pdb_parent_dir, pockets_dir, container_engine=container_engine)
            else:
                logging.info(f"No default structures to process in {locus_dir}")
            
            # TRACK 2: PARALLEL COLABFOLD (only when ColabFold is installed AND colabfold_all_models=True)
            if colabfold and colabfold_all_models:
                cb_files = find_colabfold_for_locus(locus_dir)
                if cb_files:
                    for cb_file in cb_files:
                        print(f"Running Fpocket on ColabFold model: {cb_file}")
                        cb_parent_dir = os.path.dirname(cb_file)
                        fpocket_for_structure(cb_file, cb_parent_dir, pockets_dir, container_engine=container_engine)
        else:
            # FULL MODE: Process ALL PDB structures
            selected_structures_path = select_structures_for_pockets(locus_dir, full_mode=full_mode, resolution_cutoff=resolution_cutoff, coverage_cutoff=coverage_cutoff, colabfold=colabfold, colabfold_all_models=False)[0]
            if not selected_structures_path:
                logging.info(f"No structures to process in {locus_dir}")
            else:
                logging.info(f"Running Fpocket on {len(selected_structures_path)} structures in {locus_dir}")

                # forkserver, not fork: the Nextflow steps run several genes in
                # threads, and a process forked while another thread holds a
                # lock (logging, I/O) can wait on it forever.
                with ProcessPoolExecutor(max_workers=min(len(selected_structures_path), multiprocessing.cpu_count()),
                                         mp_context=multiprocessing.get_context('forkserver')) as executor:
                    futures = []
                    for pdb_file in selected_structures_path:
                        pdb_parent_dir = os.path.dirname(pdb_file)
                        futures.append(
                            executor.submit(
                                fpocket_for_structure,
                                pdb_file,
                                pdb_parent_dir,
                                pockets_dir,
                                container_engine
                            )
                        )

                    for future in tqdm(as_completed(futures), total=len(futures), desc="Fpocket progress", leave=False):
                        try:
                            future.result()
                        except Exception as e:
                            logging.error(f"Error during Fpocket execution: {e}")
            
            # TRACK 2: PARALLEL COLABFOLD (only when ColabFold is installed AND colabfold_all_models=True)
            if colabfold and colabfold_all_models:
                cb_files = find_colabfold_for_locus(locus_dir)
                if cb_files:
                    for cb_file in cb_files:
                        print(f"Running Fpocket on ColabFold model: {cb_file}")
                        cb_parent_dir = os.path.dirname(cb_file)
                        fpocket_for_structure(cb_file, cb_parent_dir, pockets_dir, container_engine=container_engine)
    else:
        logging.error(f"The directory '{locus_dir}' was not found.")


def pockets_finder_for_all_loci(output_path, organism_name, container_engine='docker', full_mode=False, colabfold=False, colabfold_all_models=False, resolution_cutoff=3.5, coverage_cutoff=40.0):
    """
    Run Fpocket for all locus_tag directories under the 'structures' folder.

    :param output_path: Directory of the oraganism output.
    :param organism_name: Name of organism.
    :param container_engine: Container engine to use ('docker' or 'singularity').
    :param full_mode: If True, process all PDB files in each locus directory instead of just the reference or AlphaFold models.
    :param colabfold: If True, include ColabFold models in the processing.
    :param resolution_cutoff: Float, maximum resolution to consider for selecting structures.
    :param coverage_cutoff: Float, minimum coverage to consider for selecting structures.
    """

    structures_dir = os.path.join(output_path, organism_name, "structures")
    
    if not os.path.exists(structures_dir):
        logging.error(f"The directory '{structures_dir}' was not found.")
        return

    all_locus = metadata.ref_gbk_locus(output_path, organism_name)

    for locus_tag in tqdm(all_locus, desc='Locus tags'):
        locus_dir = os.path.join(structures_dir, locus_tag)
        if os.path.exists(locus_dir):
            pockets_finder_for_locus(locus_dir, container_engine=container_engine, full_mode=full_mode, colabfold=colabfold, colabfold_all_models=colabfold_all_models, resolution_cutoff=resolution_cutoff, coverage_cutoff=coverage_cutoff)
        else:
            print(f"Locus directory '{locus_dir}' does not exist, skipping.")

def pockets_parse_output(content):
    """
    Parse the output of Fpocket.
    Returns a dictionary with the pockets data.

    :param content: Content of the fpocket output file.

    :return: Dictionary with the data
    """

    data = {}
    current_pocket = None

    pocket_re = re.compile(r"^Pocket (\d+) :")
    key_value_re = re.compile(r"\t(.+?) :\s+(.+)")

    for line in content.split('\n'):
        pocket_match = pocket_re.match(line)
        key_value_match = key_value_re.match(line)

        if pocket_match:
            current_pocket = f"Pocket {pocket_match.group(1)}"
            data[current_pocket] = {}
        elif key_value_match and current_pocket:
            key = key_value_match.group(1).strip()
            value = key_value_match.group(2).strip()
            try:
                if '.' in value:
                    value = float(value)
                else:
                    value = int(value)
            except ValueError:
                pass
            data[current_pocket][key] = value

    return data

def pockets_data_to_dict(directory):
    if os.path.exists(directory):
        pockets_file = os.path.join(directory, 'all_pockets.json')

        if not files.file_check(pockets_file):
            print('Parsing pockets results.')
            pockets_dict = {}
            
            for root, dirs, list_files in os.walk(directory):
                for file in list_files:
                    if file.endswith('_info.txt'):
                        file_path = os.path.join(root, file)
                        
                        # Extract structure ID from folder name
                        # E.g., "PDB_1ABC_A_ref_fpocket" -> "1ABC"
                        # or "AF_P12345_fpocket" -> "P12345"
                        folder_name = os.path.basename(root)
                        if folder_name.endswith('_fpocket'):
                            folder_name = folder_name[:-8]  # Remove '_fpocket'
                        
                        # Parse structure ID
                        parts = folder_name.split('_')
                        if parts[0] == 'PDB' and len(parts) >= 2:
                            protein_ID = parts[1]  # Get PDB code (e.g., "1ABC")
                        elif parts[0] == 'AF' and len(parts) >= 2:
                            protein_ID = '_'.join(parts[1:])  # Get full UniProt ID
                        elif parts[0] == 'CB' and len(parts) >= 2:
                            protein_ID = folder_name.rsplit("_", 1)[0]  # Get full ColabFold ID
                        else:
                            protein_ID = folder_name
                        
                        with open(file_path, 'r') as f:
                            content = f.read()
                            if content:
                                pockets_dict[protein_ID] = annotate_fpocket_plddt(root, pockets_parse_output(content))
                            else:
                                pockets_dict[protein_ID] = 'No_pockets'

            files.dict_to_json(directory, 'all_pockets.json', pockets_dict)
            print(f'All pockets data saved to {pockets_file}.')
        else:
            pockets_dict = files.json_to_dict(pockets_file)
            if _pockets_missing_plddt(pockets_dict) and os.path.basename(os.path.normpath(directory)).endswith('_fpocket'):
                # Parsed before pocket pLDDT existed: annotate the cached pockets.
                for pockets in pockets_dict.values():
                    annotate_fpocket_plddt(directory, pockets)
                files.dict_to_json(directory, 'all_pockets.json', pockets_dict)
                print(f'Pocket pLDDT added to {pockets_file}.')
            else:
                print(f'All pockets data in {pockets_file}.')

        return pockets_dict
    else:
        print(f'{directory} not found.')
        return {}

def pockets_filter(pockets_dict):
    """
    Filter the pockets data to keep only the one with the highest Druggability Score.
    For predicted models only pockets with mean pLDDT >= POCKET_MIN_MEAN_PLDDT are
    considered, unless none passes (see select_pocket_by_score).
    Returns a dictionary with the filtered data.

    :param pockets_dict: Dictionary with the pockets data.

    :return: Dictionary with the best pockets data. 
    """

    DS_dict = {}
    for prots, pockets in pockets_dict.items():
        if pockets_dict[prots] == 'No_pockets':
            DS_dict[prots] = 'No_pockets'
        else:
            best = select_pocket_by_score(pockets, 'Druggability Score')
            DS_dict[prots] = {'maxDS': best.pop('score'), **best}

    return DS_dict

##  ------------------- P2Rank functions ------------------- ##
def p2rank_for_structure(pdb, output_path, p2rank_dir, cpus, alphafold=False, container_engine='docker'):
    """
    Run P2Rank for a single PDB structure.

    This function uses the `run_p2rank` function from the `programs` module.
    Results are generated by P2Rank in a directory inside `output_path`, 
    and then moved into `p2rank_dir`.

    :param pdb: Path to the PDB file.
    :param output_path: Directory where P2Rank will write its output.
    :param p2rank_dir: Directory where the final P2Rank results will be stored.
    :param cpus: Number of CPUs/threads to use.
    :param alphafold: Boolean, if True adds '-c alphafold' to the command.
    :param container_engine: Container engine to use ('docker' or 'singularity').
    """
    pdb_basename = os.path.basename(os.path.splitext(pdb)[0])
    
    output_folder = pdb_basename + "_p2rank"
    
    p2rank_output_dir_tmp = os.path.join(output_path, output_folder)
    p2rank_output_dir_final = os.path.join(p2rank_dir, output_folder)

    if os.path.exists(p2rank_output_dir_tmp):
        shutil.rmtree(p2rank_output_dir_tmp)

    # A failed run leaves its run.log behind, so a non-empty folder is not a
    # result: without the predictions file it is removed and P2Rank runs again.
    predictions_file = os.path.join(p2rank_output_dir_final, f'{os.path.basename(pdb)}_predictions.csv')
    if os.path.isdir(p2rank_output_dir_final) and os.listdir(p2rank_output_dir_final) \
            and not files.file_check(predictions_file):
        print(f'P2Rank results for {pdb} are incomplete (no predictions file); running again.')
        shutil.rmtree(p2rank_output_dir_final)

    if not os.path.exists(p2rank_output_dir_final) or not os.listdir(p2rank_output_dir_final):

        try:
    
            print(f'Running P2Rank for {pdb}')
            # Run the p2rank Docker command
            programs.run_p2rank(output_path, pdb, cpus, alphafold=alphafold, container_engine=container_engine)

            # Move the output directory to the final destination
            shutil.move(p2rank_output_dir_tmp, p2rank_dir)
            print(f'P2Rank prediction for {pdb} completed.')
        except Exception as e:
            logging.exception(f'Error running P2Rank for {pdb}: {e}')
    else:
        logging.info(f'P2Rank results directory for {pdb} already present.')


def p2rank_finder_for_locus(locus_dir, cpus, container_engine='docker', full_mode=False, colabfold=False, colabfold_all_models=False, resolution_cutoff=3.5, coverage_cutoff=40.0):
    """
    Run P2Rank for the selected structures in a locus_tag directory.

    This function handles TWO tracks:
    1) DEFAULT TRACK: Reference structure (PDB/AF priority, CB as fallback)
    2) PARALLEL COLABFOLD TRACK: CB model (only when colabfold_all_models=True)

    :param locus_dir: Path to the locus_tag directory.
    :param cpus: Number of CPUs/threads to use.
    :param container_engine: Container engine to use ('docker' or 'singularity').
    :param full_mode: Boolean, if True processes all structures in the locus directory.
    :param colabfold: Boolean indicating whether to consider CB as fallback.
    :param colabfold_all_models: Boolean indicating whether to run parallel CB track.
    :param resolution_cutoff: Float, maximum resolution to consider for selecting structures.
    """

    if os.path.exists(locus_dir):

        p2rank_dir = os.path.join(locus_dir, 'pockets')
        os.makedirs(p2rank_dir, exist_ok=True)

        # TRACK 1: DEFAULT - Select reference structure (PDB/AF priority, CB fallback)
        if not full_mode:
            pdb_files = find_reference_structure_from_summary(locus_dir, colabfold=colabfold)
            if pdb_files:
                for pdb_file in pdb_files:
                    # Determine if it's an AlphaFold or ColabFold structure (both need alphafold flag)
                    pdb_basename = os.path.basename(pdb_file)
                    is_alphafold = pdb_basename.startswith('AF_') or pdb_basename.startswith('CB_')
                    
                    logging.info(f"Running P2Rank on default structure: {pdb_file} (AlphaFold={is_alphafold})")
                    
                    pdb_parent_dir = os.path.dirname(pdb_file)
                    p2rank_for_structure(pdb_file, pdb_parent_dir, p2rank_dir, cpus, alphafold=is_alphafold, container_engine=container_engine)
            else:
                logging.info(f"No default structures to process in {locus_dir}")
            
            # TRACK 2: PARALLEL COLABFOLD (only when ColabFold is installed AND colabfold_all_models=True)
            if colabfold and colabfold_all_models:
                cb_files = find_colabfold_for_locus(locus_dir)
                if cb_files:
                    for cb_file in cb_files:
                        print(f"Running P2Rank on ColabFold model: {cb_file}")
                        cb_parent_dir = os.path.dirname(cb_file)
                        p2rank_for_structure(cb_file, cb_parent_dir, p2rank_dir, cpus, alphafold=True, container_engine=container_engine)
        else:
            # FULL MODE: Process ALL PDB structures
            selected_structures_path = select_structures_for_pockets(locus_dir, full_mode=full_mode, resolution_cutoff=resolution_cutoff, coverage_cutoff=coverage_cutoff, colabfold=colabfold, colabfold_all_models=False)[0]
            if not selected_structures_path:
                logging.info(f"No structures to process in {locus_dir}")
            else:
                logging.info(f"Running P2Rank on {len(selected_structures_path)} structures in {locus_dir}")

                for pdb_file in tqdm(selected_structures_path, desc="P2Rank progress", leave=False):
                    pdb_basename = os.path.basename(pdb_file)
                    is_alphafold = pdb_basename.startswith('AF_') or pdb_basename.startswith('CB_')
                    
                    pdb_parent_dir = os.path.dirname(pdb_file)
                    p2rank_for_structure(pdb_file, pdb_parent_dir, p2rank_dir, cpus, alphafold=is_alphafold, container_engine=container_engine)
            
            # TRACK 2: PARALLEL COLABFOLD (only when ColabFold is installed AND colabfold_all_models=True)
            if colabfold and colabfold_all_models:
                cb_files = find_colabfold_for_locus(locus_dir)
                if cb_files:
                    for cb_file in cb_files:
                        print(f"Running P2Rank on ColabFold model: {cb_file}")
                        cb_parent_dir = os.path.dirname(cb_file)
                        p2rank_for_structure(cb_file, cb_parent_dir, p2rank_dir, cpus, alphafold=True, container_engine=container_engine)                                        
    else:
        logging.error(f"The directory '{locus_dir}' was not found.")

def p2rank_finder_for_all_loci(output_path, organism_name, cpus, container_engine='docker', full_mode=False, colabfold=False, colabfold_all_models=False, resolution_cutoff=3.5, coverage_cutoff=40.0):
    """
    Run P2Rank for all locus_tag directories under the 'structures' folder.

    :param output_path: Directory of the oraganism output.
    :param organism_name: Name of organism.
    :param cpus: Number of CPUs/threads to use.
    :param container_engine: Container engine to use ('docker' or 'singularity').
    :param full_mode: Boolean, if True processes all structures in each locus directory.
    :param colabfold: Boolean indicating whether to run ColabFold or not (default: False).
    :param resolution_cutoff: Float, maximum resolution to consider for selecting structures.
    :param coverage_cutoff: Float, minimum coverage to consider for selecting structures.
    """

    structures_dir = os.path.join(output_path, organism_name, "structures")
    
    if not os.path.exists(structures_dir):
        logging.error(f"The directory '{structures_dir}' was not found.")
        return

    all_locus = metadata.ref_gbk_locus(output_path, organism_name)

    for locus_tag in tqdm(all_locus, desc='Locus tags'):
        locus_dir = os.path.join(structures_dir, locus_tag)
        if os.path.exists(locus_dir):
            p2rank_finder_for_locus(locus_dir, cpus, container_engine=container_engine, full_mode=full_mode, colabfold=colabfold, colabfold_all_models=colabfold_all_models, resolution_cutoff=resolution_cutoff, coverage_cutoff=coverage_cutoff)
        else:
            print(f"Locus directory '{locus_dir}' does not exist, skipping.")


def p2rank_parse_predictions(csv_file, plddt_map=None):
    """
    Parse P2Rank predictions CSV file to extract pocket information.
    
    The CSV file contains columns including 'name' (pocket number) and 'probability'
    (probability of being a ligand-binding site).
    
    :param csv_file: Path to the *_predictions.csv file from P2Rank.
    :param plddt_map: Per-residue pLDDT of the model (residue_plddt_map), or None
        for an experimental structure. Every pocket gets mean_plddt and
        frac_plddt_lt50 from its residue_ids (None for experimental structures).
    :return: Dictionary with pocket information, or 'No_pockets' if no data found.
    """
    if not os.path.exists(csv_file):
        return 'No_pockets'
    
    try:
        # Use skipinitialspace=True to strip leading whitespace after commas
        df = pd.read_csv(csv_file, sep=',', skipinitialspace=True)
        
        # Strip whitespace from column names
        df.columns = df.columns.str.strip()
        
        # Check if required columns exist
        if 'name' not in df.columns or 'probability' not in df.columns:
            print(f"Warning: Required columns 'name' and/or 'probability' not found in {csv_file}")
            return 'No_pockets'
        
        # Check if there are any pockets
        if len(df) == 0:
            return 'No_pockets'
        
        # Create dictionary with pocket data
        pockets_dict = {}
        for _, row in df.iterrows():
            pocket_name = f"Pocket {row['name']}"
            pockets_dict[pocket_name] = {
                'probability': float(row['probability'])
            }
            if plddt_map is None:
                pockets_dict[pocket_name].update(dict.fromkeys(POCKET_PLDDT_KEYS))
            else:
                residues = p2rank_pocket_residues(row.get('residue_ids', ''))
                pockets_dict[pocket_name].update(pocket_plddt_stats(residues, plddt_map))
        
        return pockets_dict
        
    except Exception as e:
        logging.exception(f"Error parsing P2Rank predictions file {csv_file}: {e}")
        return 'No_pockets'


def p2rank_data_to_dict(directory):
    """
    Parse P2Rank results from a directory to extract pocket predictions.
    
    This function can handle TWO modes:
    1. Single p2rank folder (e.g., "PDB_1ABC_p2rank") - returns results for that structure
    2. Parent directory containing multiple *_p2rank folders - returns aggregated results
    
    :param directory: Path to a p2rank folder OR parent directory containing p2rank folders.
    :return: Dictionary with P2Rank pocket data for structure(s).
    """
    if not os.path.exists(directory):
        print(f'Error: {directory} not found.')
        return {}
    
    # MODE 1: Check if this directory itself IS a p2rank folder
    if directory.endswith('_p2rank'):
        # Single p2rank folder mode - parse directly
        p2rank_file = os.path.join(directory, 'p2rank_pockets.json')
        
        if not files.file_check(p2rank_file):
            print(f'Parsing P2Rank results from {os.path.basename(directory)}.')
            p2rank_dict = {}
            
            # Extract structure ID from folder name
            folder_name = os.path.basename(directory).replace('_p2rank', '')
            parts = folder_name.split('_')
            
            if parts[0] == 'PDB' and len(parts) >= 2:
                protein_ID = parts[1]  # Get PDB code
            elif parts[0] == 'AF' and len(parts) >= 2:
                protein_ID = '_'.join(parts[1:])  # Get UniProt ID
            elif parts[0] == 'CB' and len(parts) >= 2:
                protein_ID = folder_name.rsplit("_", 1)[0]  # Get ColabFold ID
            else:
                protein_ID = folder_name
            
            # Find the predictions CSV file
            predictions_file = None
            for file in os.listdir(directory):
                if file.endswith('_predictions.csv'):
                    predictions_file = os.path.join(directory, file)
                    break
            
            if predictions_file:
                p2rank_dict[protein_ID] = p2rank_parse_predictions(predictions_file, _model_plddt_map(directory, '_p2rank'))
            else:
                print(f"Warning: No predictions CSV file found in {directory}")
                p2rank_dict[protein_ID] = 'No_pockets'
            
            files.dict_to_json(directory, 'p2rank_pockets.json', p2rank_dict)
        else:
            p2rank_dict = files.json_to_dict(p2rank_file)
            if _pockets_missing_plddt(p2rank_dict):
                # Parsed before pocket pLDDT existed: parse the predictions again.
                os.remove(p2rank_file)
                return p2rank_data_to_dict(directory)
        
        return p2rank_dict
    
    # MODE 2: Parent directory mode - scan for all *_p2rank subdirectories
    p2rank_file = os.path.join(directory, 'all_p2rank_pockets.json')
    
    if not files.file_check(p2rank_file):
        print('Parsing P2Rank results.')
        p2rank_dict = {}
        
        # Find all P2Rank output directories (ending with _p2rank)
        for item in os.listdir(directory):
            item_path = os.path.join(directory, item)
            
            if os.path.isdir(item_path) and item.endswith('_p2rank'):
                # Extract structure ID from folder name
                folder_name = item.replace('_p2rank', '')
                parts = folder_name.split('_')
                
                if parts[0] == 'PDB' and len(parts) >= 2:
                    protein_ID = parts[1]  # Get PDB code
                elif parts[0] == 'AF' and len(parts) >= 2:
                    protein_ID = '_'.join(parts[1:])  # Get UniProt ID
                elif parts[0] == 'CB' and len(parts) >= 2:
                    protein_ID = folder_name.rsplit("_", 1)[0]  # Get ColabFold ID
                else:
                    protein_ID = folder_name
                
                # Find the predictions CSV file
                predictions_file = None
                for file in os.listdir(item_path):
                    if file.endswith('_predictions.csv'):
                        predictions_file = os.path.join(item_path, file)
                        break
                
                if predictions_file:
                    p2rank_dict[protein_ID] = p2rank_parse_predictions(predictions_file, _model_plddt_map(item_path, '_p2rank'))
                else:
                    print(f"Warning: No predictions CSV file found in {item_path}")
                    p2rank_dict[protein_ID] = 'No_pockets'
        
        files.dict_to_json(directory, 'all_p2rank_pockets.json', p2rank_dict)
        print(f'All P2Rank pocket data saved to {p2rank_file}.')
    else:
        p2rank_dict = files.json_to_dict(p2rank_file)
        if _pockets_missing_plddt(p2rank_dict):
            # Parsed before pocket pLDDT existed: parse the predictions again.
            os.remove(p2rank_file)
            return p2rank_data_to_dict(directory)
        print(f'All P2Rank pocket data loaded from {p2rank_file}.')
    
    return p2rank_dict


def p2rank_filter(p2rank_dict):
    """
    Filter P2Rank pockets to keep only the one with the highest probability.
    For predicted models only pockets with mean pLDDT >= POCKET_MIN_MEAN_PLDDT are
    considered, unless none passes (see select_pocket_by_score).
    
    This function returns a dictionary
    with the best pocket (highest probability) for each structure.
    
    :param p2rank_dict: Dictionary with P2Rank pocket data.
    :return: Dictionary with the best pocket data (highest probability).
    """
    best_pockets_dict = {}
    
    for protein_id, pockets in p2rank_dict.items():
        if pockets == 'No_pockets':
            best_pockets_dict[protein_id] = 'No_pockets'
        else:
            best = select_pocket_by_score(pockets, 'probability')
            best_pockets_dict[protein_id] = {'max_probability': best.pop('score'), **best}
    
    return best_pockets_dict

def select_best_pocket_dict(pocket_dict, mode='fpocket'):
    """
    Select the best pocket from a given pocket dictionary based on maximum score.
    From a list of dicts like this {"7PTF": {"max_probability": 0.574, "pocket": "Pocket pocket1 "}, ...} 
    it selects the one with the highest 'max_probability' or 'maxDS' score.
    Pockets of a model where no pocket passed the pLDDT cutoff (plddt_filter
    'none_passed') are used only when no other structure has a pocket.
    :param pocket_dict: Dictionary containing pocket data with scores.
    :return: Dictionary with the best pocket information.
    """
    max_score = -float('inf')
    best_pocket = None
    no_pockets_fallback = None

    trusted = [pocket for pocket in pocket_dict
               if any(isinstance(props, dict) and props.get('plddt_filter') != 'none_passed'
                      for props in pocket.values())]
    if trusted:
        pocket_dict = trusted + [pocket for pocket in pocket_dict
                                 if not any(isinstance(props, dict) for props in pocket.values())]

    for pocket in pocket_dict:
        for struct_name, props in pocket.items():
            if not isinstance(props, dict):
                no_pockets_fallback = {struct_name: 'No_pockets'}
                continue  # Skip if props is not a dictionary
            if mode == 'fpocket':
                score = props.get('maxDS', -float('inf'))
            elif mode == 'p2rank':
                score = props.get('max_probability', -float('inf'))
            else:
                raise ValueError(f"Unknown mode '{mode}' for selecting best pocket.")

            if score > max_score:
                max_score = score
                best_pocket = pocket
    
    if best_pocket is None:
        if no_pockets_fallback is not None:
            return no_pockets_fallback
        else:
            return {}

    return best_pocket 

def _reference_pocket_folder(locus_dir, folders, suffix):
    """
    Return the default-track pocket folder of the locus reference structure.

    A single folder is used as before. With several (a former reference left
    folders behind after the mapping or PDB availability changed), the folder
    named after the reference in the locus summary is chosen; if it is absent
    the locus gets no score rather than a score from a stale structure.

    :param locus_dir: Path to the locus_tag directory.
    :param folders: Default-track pocket folder names ending in suffix.
    :param suffix: '_fpocket' or '_p2rank'.
    :return: Folder name, or None.
    """
    if len(folders) == 1:
        return folders[0]
    if not folders:
        return None
    reference = find_reference_structure_from_summary(locus_dir)
    if reference:
        expected = os.path.splitext(os.path.basename(reference[0]))[0] + suffix
        if expected in folders:
            return expected
    locus_tag = os.path.basename(os.path.normpath(locus_dir))
    logging.warning(f'{locus_tag}: none of {sorted(folders)} matches the reference structure; no {suffix[1:]} score assigned.')
    return None

def _best_pocket_file_current(path):
    """
    Whether a best_DS_fpocket_* / best_prob_p2rank_* file can be reused.

    Files written before pocket pLDDT existed lack mean_plddt and are rebuilt.
    """
    return files.file_check(path) and not _best_pockets_missing_plddt(files.json_to_dict(path))


def _merged_structure_data_current(merged_file):
    """Whether the merged structure JSON exists and already carries pocket pLDDT."""
    if not files.file_check(merged_file):
        return False
    merged = files.json_to_dict(merged_file)
    return not any(_best_pockets_missing_plddt(best)
                   for locus in merged.values() if isinstance(locus, dict)
                   for best in locus.values())


def merge_structure_data (output_path, organism_name, full_mode=False, colabfold=False, colabfold_all_models=False):
    """
    Merge all the structure data in a single dictionary.
    Saves the dictionary in a .json file named using the organism name followed by '_structure_data.json' in the 'structures' directory.
    Returns a dictionary with the merged data.

    :param output_path: Directory of the oraganism output.
    :param organism_name: Name of the organism.
    :param full_mode: If True, processes all pockets data instead of just the best ones. Gives the maximum value.
    :param colabfold: Boolean, if True includes ColabFold models in the selection.
    :param colabfold_all_models: Boolean, if True includes all ColabFold models

    :return: Dictionary with the merged data.
    """

    structure_dir = os.path.join(output_path, organism_name, 'structures')
    merged_file = os.path.join(structure_dir, f'{organism_name}_structure_data.json')

    all_locus_tags = metadata.ref_gbk_locus(output_path, organism_name)

    if not _merged_structure_data_current(merged_file):

        print('Merging all structure data.')

        merged_dict = {}

        for locus_tag in tqdm(all_locus_tags, desc='Locus tags'):

            locus_dir = os.path.join(structure_dir, locus_tag)
            
            # Skip if locus directory doesn't exist
            if not os.path.isdir(locus_dir):
                continue

            # Initialize entry for this locus_tag
            if locus_tag not in merged_dict:
                merged_dict[locus_tag] = {}

            # ========== FPocket Data ==========
            pockets_dir = os.path.join(locus_dir, 'pockets')
            
            if os.path.isdir(pockets_dir):
                # Get all fpocket folders
                all_fpocket_folders = [d for d in os.listdir(pockets_dir) if d.endswith('_fpocket') and os.path.isdir(os.path.join(pockets_dir, d))]
                
                # Separate DEFAULT track and COLABFOLD track results
                default_fpocket_folders = [f for f in all_fpocket_folders if not f.startswith('CB_')]
                colabfold_fpocket_folders = [f for f in all_fpocket_folders if f.startswith('CB_')]
                
                # Process DEFAULT track fpocket results
                if default_fpocket_folders:
                    best_pockets_file = os.path.join(pockets_dir, f'best_DS_fpocket_{locus_tag}.json')
                    
                    if not _best_pocket_file_current(best_pockets_file):
                        reference_folder = None
                        if not full_mode:
                            reference_folder = _reference_pocket_folder(locus_dir, default_fpocket_folders, '_fpocket')
                        if reference_folder:
                            # Reference structure (stale folders of former references are ignored)
                            fpocket_folder_path = os.path.join(pockets_dir, reference_folder)
                            pockets_dict = pockets_data_to_dict(fpocket_folder_path)
                            best_pockets_dict = pockets_filter(pockets_dict)
                            files.dict_to_json(pockets_dir, f'best_DS_fpocket_{locus_tag}.json', best_pockets_dict)
                            merged_dict[locus_tag]['fpocket_best_pockets'] = best_pockets_dict
                            
                        elif full_mode:
                            # Multiple PDB structures - find best across all
                            fpocket_structures_best_pockets = []
                            for fpocket_folder_name in default_fpocket_folders:
                                fpocket_folder_path = os.path.join(pockets_dir, fpocket_folder_name)
                                pockets_dict = pockets_data_to_dict(fpocket_folder_path)
                                best_pockets_dict = pockets_filter(pockets_dict)
                                fpocket_structures_best_pockets.append(best_pockets_dict)
                            
                            if fpocket_structures_best_pockets:
                                files.dict_to_json(pockets_dir, f'all_best_DS_fpocket_{locus_tag}.json', fpocket_structures_best_pockets)
                                best_pocket = select_best_pocket_dict(fpocket_structures_best_pockets, mode='fpocket')
                                files.dict_to_json(pockets_dir, f'best_DS_fpocket_{locus_tag}.json', best_pocket)
                                merged_dict[locus_tag]['fpocket_best_pockets'] = best_pocket
                    else:
                        best_pockets_dict = files.json_to_dict(best_pockets_file)
                        merged_dict[locus_tag]['fpocket_best_pockets'] = best_pockets_dict
                
                # Process COLABFOLD track fpocket results (only when ColabFold installed AND enabled)
                if colabfold and colabfold_fpocket_folders:
                    colabfold_pockets_file = os.path.join(pockets_dir, f'best_DS_fpocket_colabfold_{locus_tag}.json')
                    
                    if not _best_pocket_file_current(colabfold_pockets_file):
                        # Process first ColabFold result
                        cf_folder_path = os.path.join(pockets_dir, colabfold_fpocket_folders[0])
                        cf_pockets_dict = pockets_data_to_dict(cf_folder_path)
                        cf_best_pockets_dict = pockets_filter(cf_pockets_dict)
                        files.dict_to_json(pockets_dir, f'best_DS_fpocket_colabfold_{locus_tag}.json', cf_best_pockets_dict)
                        merged_dict[locus_tag]['fpocket_colabfold_pockets'] = cf_best_pockets_dict
                    else:
                        cf_best_pockets_dict = files.json_to_dict(colabfold_pockets_file)
                        merged_dict[locus_tag]['fpocket_colabfold_pockets'] = cf_best_pockets_dict

            # ========== P2Rank Data ==========
            p2rank_dir = os.path.join(locus_dir, 'pockets')
            
            if os.path.isdir(p2rank_dir):
                # Get all p2rank folders
                all_p2rank_folders = [d for d in os.listdir(p2rank_dir) if d.endswith('_p2rank') and os.path.isdir(os.path.join(p2rank_dir, d))]
                
                # Separate DEFAULT track and COLABFOLD track results
                default_p2rank_folders = [f for f in all_p2rank_folders if not f.startswith('CB_')]
                colabfold_p2rank_folders = [f for f in all_p2rank_folders if f.startswith('CB_')]
                
                # Process DEFAULT track p2rank results
                if default_p2rank_folders:
                    best_p2rank_file = os.path.join(p2rank_dir, f'best_prob_p2rank_{locus_tag}.json')
                    
                    if not _best_pocket_file_current(best_p2rank_file):
                        reference_folder = None
                        if not full_mode:
                            reference_folder = _reference_pocket_folder(locus_dir, default_p2rank_folders, '_p2rank')
                        if reference_folder:
                            # Reference structure (stale folders of former references are ignored)
                            p2rank_folder_path = os.path.join(p2rank_dir, reference_folder)
                            p2rank_dict = p2rank_data_to_dict(p2rank_folder_path)
                            best_p2rank_dict = p2rank_filter(p2rank_dict)
                            files.dict_to_json(p2rank_dir, f'best_prob_p2rank_{locus_tag}.json', best_p2rank_dict)
                            merged_dict[locus_tag]['p2rank_best_pockets'] = best_p2rank_dict
                            
                        elif full_mode:
                            # Multiple PDB structures - find best across all (SAME AS FPOCKET)
                            p2rank_structures_best_pockets = []
                            for p2rank_folder_name in default_p2rank_folders:
                                # Pass specific p2rank folder path (matching fpocket logic)
                                p2rank_folder_path = os.path.join(p2rank_dir, p2rank_folder_name)
                                p2rank_dict = p2rank_data_to_dict(p2rank_folder_path)
                                best_p2rank_dict = p2rank_filter(p2rank_dict)
                                p2rank_structures_best_pockets.append(best_p2rank_dict)
                            
                            if p2rank_structures_best_pockets:
                                files.dict_to_json(p2rank_dir, f'all_best_prob_p2rank_{locus_tag}.json', p2rank_structures_best_pockets)
                                best_pocket = select_best_pocket_dict(p2rank_structures_best_pockets, mode='p2rank')
                                files.dict_to_json(p2rank_dir, f'best_prob_p2rank_{locus_tag}.json', best_pocket)
                                merged_dict[locus_tag]['p2rank_best_pockets'] = best_pocket
                    else:
                        best_p2rank_dict = files.json_to_dict(best_p2rank_file)
                        merged_dict[locus_tag]['p2rank_best_pockets'] = best_p2rank_dict
                
                # Process COLABFOLD track p2rank results (only when ColabFold installed AND enabled)
                if colabfold and colabfold_p2rank_folders:
                    colabfold_p2rank_file = os.path.join(p2rank_dir, f'best_prob_p2rank_colabfold_{locus_tag}.json')
                    
                    if not _best_pocket_file_current(colabfold_p2rank_file):
                        # Process ColabFold p2rank result - pass specific folder path
                        if colabfold_p2rank_folders:
                            colabfold_p2rank_folder_path = os.path.join(p2rank_dir, colabfold_p2rank_folders[0])
                            p2rank_dict = p2rank_data_to_dict(colabfold_p2rank_folder_path)
                            best_p2rank_dict = p2rank_filter(p2rank_dict)
                            files.dict_to_json(p2rank_dir, f'best_prob_p2rank_colabfold_{locus_tag}.json', best_p2rank_dict)
                            merged_dict[locus_tag]['p2rank_colabfold_pockets'] = best_p2rank_dict
                    else:
                        best_p2rank_dict = files.json_to_dict(colabfold_p2rank_file)
                        merged_dict[locus_tag]['p2rank_colabfold_pockets'] = best_p2rank_dict

        files.dict_to_json(structure_dir, f'{organism_name}_structure_data.json', merged_dict)
        return merged_dict
    
    else:
        merged_dict = files.json_to_dict(merged_file)
        print(f'Merged structure data in {merged_file}.')
        return merged_dict

POCKET_PLDDT_COLUMNS = ('fpocket_mean_plddt', 'fpocket_frac_plddt_lt50', 'p2rank_mean_plddt', 'p2rank_frac_plddt_lt50')


def final_structure_table_current(final_table_file):
    """
    Whether the final structure summary exists and was built with the pocket pLDDT filter.

    The table must have the pocket pLDDT columns, and the merged structure data next
    to it must come from best pockets chosen with the current pLDDT cutoff.
    """
    if not files.file_check(final_table_file):
        return False
    header = pd.read_csv(final_table_file, sep='\t', nrows=0).columns
    if not all(column in header for column in POCKET_PLDDT_COLUMNS + POCKET_AGREEMENT_COLUMNS):
        return False
    merged_file = final_table_file.replace('_final_structure_summary.tsv', '_structure_data.json')
    return merged_file == final_table_file or _merged_structure_data_current(merged_file)


def final_structure_table(output_path, organism_name, full_mode=False, colabfold=False, colabfold_all_models=False):
    """
    Create a final summary table with structure and pocket information for each locus_tag.
    The table columns are as follows:
    -Not full_mode: gene, uniprot, structure, druggability_score, fpocket_pocket, p2rank_probability, p2rank_pocket
    -Full_mode: gene, uniprot, structure, best_fpocket_structure, druggability_score, fpocket_pocket, 
    best_p2rank_structure, p2rank_probability, p2rank_pocket
    -If colabfold_all_models (added to either mode): colabfold_plddt, colabfold_druggability_score, 
    colabfold_fpocket_pocket, colabfold_p2rank_probability, colabfold_p2rank_pocket
    -After each fpocket / P2Rank score: <method>_mean_plddt and <method>_frac_plddt_lt50 of
    that best pocket (mean pLDDT of its residues, fraction with pLDDT < 50). Empty for
    experimental structures. A table without these columns is rebuilt.
    -Not full_mode: fpocket_p2rank_shared_residues, fpocket_p2rank_overlap (% of the
    smaller pocket) and fpocket_p2rank_same_site (overlap >= 50 %) between both best pockets.


    :param output_path: Directory of the oraganism output.
    :param organism_name: Name of organism.
    :param full_mode: Boolean indicating whether to use full pocket mode for processing.
    :param colabfold: Boolean indicating whether to include ColabFold models (default: False).
    :param colabfold_all_models: Boolean indicating whether to include all ColabFold models
    """
    structure_dir = os.path.join(output_path, organism_name, 'structures')
    merged_file = os.path.join(structure_dir, f'{organism_name}_structure_data.json')
    final_table_file = os.path.join(structure_dir, f'{organism_name}_final_structure_summary.tsv')

    proteome_map_file = os.path.join(structure_dir, 'uniprot_files', f'uniprot_{organism_name}_id_mapping.json')
    map_results = files.json_to_dict(proteome_map_file) if files.file_check(proteome_map_file) else {}

    def get_pocket_data(locus_tag, uniprot_id, structure_id, structure_type, data, colabfold_track=False):
        """
        Helper function to retrieve pocket data for a given locus_tag and structure.
        
        :param colabfold_track: If True, extract from ColabFold parallel track data
        """
        
        # Select data source based on track
        if colabfold_track:
            fpocket_data = data.get('fpocket_colabfold_pockets', {})
            p2rank_data = data.get('p2rank_colabfold_pockets', {})
        else:
            fpocket_data = data.get('fpocket_best_pockets', {})
            p2rank_data = data.get('p2rank_best_pockets', {})
        
        # ========== FPocket Data ==========
        druggability_score = None
        fpocket_pocket = None
        fpocket_plddt = dict.fromkeys(POCKET_PLDDT_KEYS)
        
        if fpocket_data and structure_id:
            # For AlphaFold structures, use UniProt ID as key
            # For PDB structures, use PDB code as key
            if structure_type == 'AlphaFold':
                pocket_key = uniprot_id
            elif structure_type == 'ColabFold':
                pocket_key = f'CB_{locus_tag}'
            else:
                pocket_key = structure_id
            
            pocket_info = fpocket_data.get(pocket_key)
            if pocket_info:
                if pocket_info != 'No_pockets':
                    druggability_score = pocket_info.get('maxDS')
                    fpocket_pocket = pocket_info.get('pocket')
                    fpocket_plddt = {key: pocket_info.get(key) for key in POCKET_PLDDT_KEYS}
                else:
                    fpocket_pocket = 'No_pockets'
        
        # ========== P2Rank Data ==========
        p2rank_probability = None
        p2rank_pocket = None
        p2rank_plddt = dict.fromkeys(POCKET_PLDDT_KEYS)
        
        if p2rank_data and structure_id:
            # For AlphaFold structures, use UniProt ID as key
            # For PDB structures, use PDB code as key
            if structure_type == 'AlphaFold':
                pocket_key = uniprot_id
            elif structure_type == 'ColabFold':
                pocket_key = f'CB_{locus_tag}'
            else:
                pocket_key = structure_id
            
            pocket_info = p2rank_data.get(pocket_key)
            if pocket_info:
                if pocket_info != 'No_pockets':
                    p2rank_probability = pocket_info.get('max_probability')
                    p2rank_pocket = pocket_info.get('pocket')
                    p2rank_plddt = {key: pocket_info.get(key) for key in POCKET_PLDDT_KEYS}
                else:
                    p2rank_pocket = 'No_pockets'
                    
        return {
            'druggability_score': druggability_score,
            'fpocket_pocket': fpocket_pocket,
            'fpocket_mean_plddt': fpocket_plddt['mean_plddt'],
            'fpocket_frac_plddt_lt50': fpocket_plddt['frac_plddt_lt50'],
            'p2rank_probability': p2rank_probability,
            'p2rank_pocket': p2rank_pocket,
            'p2rank_mean_plddt': p2rank_plddt['mean_plddt'],
            'p2rank_frac_plddt_lt50': p2rank_plddt['frac_plddt_lt50'],
        }

    FPOCKET_FIELDS = ('druggability_score', 'fpocket_pocket', 'fpocket_mean_plddt', 'fpocket_frac_plddt_lt50')
    P2RANK_FIELDS = ('p2rank_probability', 'p2rank_pocket', 'p2rank_mean_plddt', 'p2rank_frac_plddt_lt50')
    
    if not final_structure_table_current(final_table_file):
        
        if not _merged_structure_data_current(merged_file):
            merged_dict = merge_structure_data(output_path, organism_name, full_mode=full_mode, colabfold=colabfold, colabfold_all_models=colabfold_all_models)
        else:
            merged_dict = files.json_to_dict(merged_file)

        rows = []
        all_locus_tags = metadata.ref_gbk_locus(output_path, organism_name)

        for locus_tag in all_locus_tags:

            # Get uniprot id from proteome mapping
            if map_results:
                uniprot_id = map_results.get(locus_tag)
                if isinstance(uniprot_id, list):
                    uniprot_id = uniprot_id[0]
            else:
                uniprot_id = None

            # Get pocket data for the reference structure
            data = merged_dict.get(locus_tag, {})

            # Get UniProt ID and structure ID from REFERENCE structure only
            structure_summary_path = os.path.join(
                structure_dir, locus_tag, f"{locus_tag}_structure_summary.tsv"
            )
            
            # Initialize all variables before conditional blocks
            structure_id = None
            structure_ids = None
            structure_type = None
            pocket = dict.fromkeys(FPOCKET_FIELDS + P2RANK_FIELDS)
            agreement = dict.fromkeys(POCKET_AGREEMENT_COLUMNS)
            cb_pocket = dict.fromkeys(FPOCKET_FIELDS + P2RANK_FIELDS)
            colabfold_plddt = None
            fp_uniprot_id = None
            pr_uniprot_id = None
            best_fpocket_id = None
            best_p2rank_id = None
            
            if files.file_check(structure_summary_path):
                # Read structure_id as string to prevent scientific notation (e.g., 3E59 -> 3e+59)
                # Keep "NA" as string (valid chain name) instead of treating it as NaN
                struct_df = pd.read_csv(structure_summary_path, sep='\t', dtype={'structure_id': str, 'uniprot_id': str, 'chain': str}, keep_default_na=False, na_values=['', '#N/A', '#N/A N/A', '#NA', '-1.#IND', '-1.#QNAN', '-NaN', '-nan', '1.#IND', '1.#QNAN', '<NA>', 'N/A', 'NULL', 'NaN', 'n/a', 'nan', 'null'])
              
                if not full_mode:
                
                    ref_rows = struct_df[struct_df['is_reference'] == True]
                    
                    if not ref_rows.empty:
                        if len(ref_rows) > 1:
                            print(f'  Warning: Multiple reference structures for {locus_tag}, using first.')
                        ref_row = ref_rows.iloc[0]
                        if ref_row['uniprot_id'] != uniprot_id:
                            print(f'  Warning: Different UniProt ID in reference structure ({ref_row["uniprot_id"]}) and mapping ({uniprot_id}) for {locus_tag}.')
                            uniprot_id = ref_row['uniprot_id']
                        structure_id = ref_row['structure_id']
                        structure_type = ref_row['structure_type']

                        use_colabfold_track = (structure_type == 'ColabFold' and colabfold)

                        pocket = get_pocket_data(locus_tag, uniprot_id, structure_id, structure_type, data, colabfold_track=use_colabfold_track)
                        agreement = pocket_method_agreement(os.path.join(structure_dir, locus_tag),
                                                            pocket['fpocket_pocket'], pocket['p2rank_pocket'])
                else:

                    # Select best structure for FPocket and P2Rank independently
                    fpocket_best = data.get('fpocket_best_pockets') or data.get('fpocket_colabfold_pockets') or {}
                    p2rank_best = data.get('p2rank_best_pockets') or data.get('p2rank_colabfold_pockets') or {}

                    best_fpocket_id = next(iter(fpocket_best.keys()), None)
                    best_p2rank_id = next(iter(p2rank_best.keys()), None)

                    all_structures_list = [s for s in struct_df['structure_id'].tolist() if s not in (None, 'NONE', 'nan', float('nan'), '')]
                    structure_ids = set(all_structures_list)

                    if not structure_ids:
                        structure_ids = None

                    # Resolve FPocket best structure row
                    if best_fpocket_id:
                        fp_row = struct_df[struct_df['structure_id'] == best_fpocket_id]
                        if not fp_row.empty:
                            fp_row = fp_row.iloc[0]
                            fp_uniprot_id = fp_row['uniprot_id']
                            fp_structure_id = fp_row['structure_id']
                            fp_structure_type = fp_row['structure_type']
                            fp_use_colabfold = (fp_structure_type == 'ColabFold' and colabfold)

                            fp_data = get_pocket_data(
                                locus_tag, fp_uniprot_id, fp_structure_id, fp_structure_type, data, colabfold_track=fp_use_colabfold
                            )
                            pocket.update({field: fp_data[field] for field in FPOCKET_FIELDS})

                    # Resolve P2Rank best structure row
                    if best_p2rank_id:
                        pr_row = struct_df[struct_df['structure_id'] == best_p2rank_id]
                        if not pr_row.empty:
                            pr_row = pr_row.iloc[0]
                            pr_uniprot_id = pr_row['uniprot_id']
                            pr_structure_id = pr_row['structure_id']
                            pr_structure_type = pr_row['structure_type']
                            pr_use_colabfold = (pr_structure_type == 'ColabFold' and colabfold)

                            pr_data = get_pocket_data(
                                locus_tag, pr_uniprot_id, pr_structure_id, pr_structure_type, data, colabfold_track=pr_use_colabfold
                            )
                            pocket.update({field: pr_data[field] for field in P2RANK_FIELDS})
                                        
                    candidates = [uniprot_id, fp_uniprot_id, pr_uniprot_id]
                    candidates = [x for x in candidates if x is not None and not pd.isna(x)]
                    uniprot_id = "|".join(sorted({str(x) for x in candidates if str(x).strip() != ""}))

                if colabfold_all_models:
                    colab_rows = struct_df[struct_df['structure_type'] == 'ColabFold']
                    if not colab_rows.empty:
                        # Get first ColabFold row
                        colab_row = colab_rows.iloc[0]
                        colabfold_plddt = colab_row.get('plddt', None)
                        cf_locus_tag = colab_row.get('locus_tag', locus_tag)
                        cf_structure_id = colab_row.get('structure_id', None)
                        cf_uniprot_id = colab_row.get('uniprot_id', None)
                        if cf_uniprot_id != uniprot_id:
                            print(f'  Warning: Different UniProt ID in ColabFold structure ({cf_uniprot_id}) and mapping ({uniprot_id}) for {locus_tag}.')
                            
                        # Extract ColabFold data from PARALLEL TRACK (colabfold_track=True)
                        cb_pocket = get_pocket_data(
                            cf_locus_tag, cf_uniprot_id, cf_structure_id, 'ColabFold', data, colabfold_track=True
                        )

            row = {
                'gene': locus_tag,
                'uniprot': uniprot_id,
            }

            # pocket pLDDT columns: mean pLDDT of the best pocket's residues and the
            # fraction below 50; empty for experimental structures.
            if full_mode:
                row.update({
                    'structure': structure_ids,
                    'best_fpocket_structure': best_fpocket_id,
                    **{field: pocket[field] for field in FPOCKET_FIELDS},
                    'best_p2rank_structure': best_p2rank_id,
                    **{field: pocket[field] for field in P2RANK_FIELDS},
                    # Best pockets may come from different structures: not compared.
                    **agreement,
                })
            else:
                row.update({
                    'structure': structure_id,
                    **{field: pocket[field] for field in FPOCKET_FIELDS + P2RANK_FIELDS},
                    # Do the best fpocket and P2Rank pockets point to the same site?
                    **agreement,
                })

            if colabfold_all_models:
                row.update({
                    'colabfold_plddt': colabfold_plddt,
                    **{f'colabfold_{field}': cb_pocket[field] for field in FPOCKET_FIELDS + P2RANK_FIELDS},
                })

            rows.append(row)

        final_df = pd.DataFrame(rows)
        # Structure ids are kept as text so a PDB code like 3E59 is not read back as
        # a number. Only the ids: astype on the whole column turned a gene with no
        # structure into the literal string 'None', and this table is merged into the
        # results, where 'None' reads as a structure rather than as a gene without one.
        # A set prints its ids in an order that changes from one process to the
        # next (string hashing is randomised), so the same run gave a different
        # table each time; the ids are written sorted, in the same set notation.
        if 'structure' in final_df.columns:
            final_df['structure'] = final_df['structure'].map(_structure_ids_text)
        final_df.to_csv(final_table_file, sep='\t', index=False)
        print(f'\nFinal structure summary table saved to {final_table_file}')
        print(f'  Total genes: {len(final_df)}')
        # Genes without pockets carry 'No_pockets', and tables written by an earlier
        # version hold 'None'/'nan' for a missing structure, so notna() alone counts
        # every gene.
        def _present(column):
            values = final_df[column].astype(str).str.strip()
            return int((final_df[column].notna() & ~values.isin(['', 'None', 'nan', 'NaN', 'No_pockets'])).sum())
        print(f'  Genes with structures: {_present("structure")}')
        print(f'  Genes with FPocket pockets: {_present("fpocket_pocket")}')
        print(f'  Genes with P2Rank pockets: {_present("p2rank_pocket")}')
        return final_df
    
    else:
        # Read structure column as string to prevent scientific notation (e.g., 3E59 -> 3e+59)
        # Keep "NA" as string (valid chain name) instead of treating it as NaN
        final_df = pd.read_csv(final_table_file, sep='\t', dtype={'structure': str}, keep_default_na=False, na_values=['', '#N/A', '#N/A N/A', '#NA', '-1.#IND', '-1.#QNAN', '-NaN', '-nan', '1.#IND', '1.#QNAN', '<NA>', 'N/A', 'NULL', 'NaN', 'n/a', 'nan', 'null'])
        print(f'Final structure summary table loaded from {final_table_file}')
        return final_df
    
def _revalidate_references(output_path, organism_name, cpus, container_engine, colabfold,
                           colabfold_all_models, resolution_cutoff, coverage_cutoff, strain_taxid):
    """
    Re-run validate_reference_structures on an existing run and pocket-scan the
    loci whose reference changed.

    The structure stage is skipped once its final table exists, so checks added
    later (chimeric PDB references) would never reach existing runs. Validation
    only reads the summaries and the entry headers; checks recorded in a summary
    are not repeated. FPocket and P2Rank skip structures that already have results,
    so only the new references are run.

    :return: True if any reference changed.
    """
    changed = validate_reference_structures(output_path, organism_name, resolution_cutoff=resolution_cutoff,
                                            coverage_cutoff=coverage_cutoff, strain_taxid=strain_taxid,
                                            pdb_references_only=True)
    if not changed:
        return False
    print(f'Reference re-selected for {len(changed)} genes ({", ".join(changed)}); running pockets for them.')
    structure_dir = os.path.join(output_path, organism_name, 'structures')
    for locus_tag in changed:
        locus_dir = os.path.join(structure_dir, locus_tag)
        pockets_finder_for_locus(locus_dir, container_engine=container_engine, colabfold=colabfold,
                                 colabfold_all_models=colabfold_all_models,
                                 resolution_cutoff=resolution_cutoff, coverage_cutoff=coverage_cutoff)
        p2rank_finder_for_locus(locus_dir, cpus, container_engine=container_engine, colabfold=colabfold,
                                colabfold_all_models=colabfold_all_models,
                                resolution_cutoff=resolution_cutoff, coverage_cutoff=coverage_cutoff)
    return True


def _check_structure_pipeline_parameters(output_path, organism_name, structure_dir, final_table_path, parameters):
    """
    Refuse to reuse a structure summary built with different options.

    The summary is the gate for the whole pipeline, which downloads structures and
    runs FPocket, P2Rank and optionally ColabFold, so it is never rebuilt
    automatically. The intermediate files are spread over the per-gene folders and
    two caches outside this module, so the message lists them rather than removing
    anything.

    An option the manifest does not mention is unknown rather than wrong, as for a
    summary built by an earlier version of FastTarget: those are reused with a
    warning. Only a recorded option that differs stops the run.

    :param output_path: Path of the output directory.
    :param organism_name: Name of the organism.
    :param structure_dir: Path of the organism structures directory.
    :param final_table_path: Path of the final structure summary table.
    :param parameters: Mapping of option name to the value for this run.
    :raises RuntimeError: If the recorded options differ from the current ones.
    """

    if not files.file_check(final_table_path):
        return

    unrecorded = files.manifest_unrecorded(final_table_path, parameters)
    if unrecorded:
        print(
            f'Warning: {final_table_path} does not record how it was built '
            f'({", ".join(unrecorded)} unknown). Reusing it; see the README if you '
            f'have changed any of those since it was built.'
        )

    if files.manifest_output_changed(final_table_path):
        raise RuntimeError(
            f'{final_table_path} no longer matches the checksum recorded when it was '
            f'built, so it was truncated or modified since. Remove it and the files '
            f'listed in the README to rebuild the structure summary.'
        )

    differences = files.manifest_differences(final_table_path, parameters)
    if not differences:
        return

    stale = [
        final_table_path,
        os.path.join(structure_dir, f'{organism_name}_structure_data.json'),
        os.path.join(structure_dir, '<locus_tag>', '<locus_tag>_structure_summary.tsv'),
        os.path.join(output_path, organism_name, 'offtarget', 'human_foldseek_dict.json'),
    ]
    if any(difference.startswith(('specie_taxid', 'strain_taxid')) for difference in differences):
        # A different organism means the downloaded proteome, its CD-HIT clusters and
        # the BLAST databases built from them are all for the wrong taxon.
        stale.append(os.path.join(structure_dir, 'uniprot_files'))
    raise RuntimeError(
        f'The structure summary in {structure_dir} was built with different options '
        f'({"; ".join(differences)}). Remove these to rebuild it:\n'
        + '\n'.join(f'  {path}' for path in stale)
        + '\nThe downloaded PDB and AlphaFold files are reused, so a rebuild does '
        'not download them again. Alternatively restore the previous options in '
        'the config.'
    )


def _structure_ids_text(value):
    """Structure ids of a gene as text: a set in sorted order, None when there is none."""
    if isinstance(value, (set, frozenset)):
        return '{' + ', '.join(repr(item) for item in sorted(value, key=str)) + '}' if value else None
    if value is None or pd.isna(value):
        return None
    return str(value)


def structure_settings(specie_taxid, strain_taxid, cpus=None, resolution_cutoff=3.5, coverage_cutoff=40.0,
                       container_engine='docker', full_mode=False, amber_option=False, gpu_option=False,
                       colabfold=False, colabfold_all_models=False, uniparc_fallback=False):
    """
    Collect the options of the structure stage in one dictionary.

    The stage is split into steps (structures_prepare, structures_locus,
    structures_colabfold_locus, structures_pockets_locus, structures_finish) so
    the Nextflow pipeline can run the per-locus steps in parallel. Every step
    receives this same dictionary, which is what keeps the two entry points from
    running the stage with different options.

    :return: Dictionary of the stage options.
    """
    return {
        'specie_taxid': specie_taxid,
        'strain_taxid': strain_taxid,
        'cpus': cpus or multiprocessing.cpu_count(),
        'resolution_cutoff': resolution_cutoff,
        'coverage_cutoff': coverage_cutoff,
        'container_engine': container_engine,
        'full_mode': bool(full_mode),
        'amber_option': bool(amber_option),
        'gpu_option': bool(gpu_option),
        'colabfold': bool(colabfold),
        'colabfold_all_models': bool(colabfold_all_models),
        'uniparc_fallback': bool(uniparc_fallback),
    }


def _structure_pipeline_parameters(settings):
    """The options a finished structure table depends on, as recorded in its manifest."""
    # Every option below changes what the summary contains, so the pipeline is
    # gated on them and not on the summary existing. Enabling uniparc_fallback over
    # an existing output directory would otherwise reuse a table built without it,
    # with nothing to say so. The intermediate files have to be cleared by hand,
    # which is what _check_structure_pipeline_parameters explains.
    return {
        # The taxids select the UniProt proteome and order the mapping tiers, so a
        # corrected strain taxid has to invalidate the mapping built with the old one.
        'specie_taxid': settings['specie_taxid'],
        'strain_taxid': settings['strain_taxid'],
        'full_mode': settings['full_mode'],
        'uniparc_fallback': settings['uniparc_fallback'],
        'colabfold': settings['colabfold'],
        'colabfold_all_models': settings['colabfold_all_models'],
        'amber_option': settings['amber_option'],
        'gpu_option': settings['gpu_option'],
        'resolution_cutoff': settings['resolution_cutoff'],
        'coverage_cutoff': settings['coverage_cutoff'],
        # PDB references are checked against the residues resolved in the file,
        # not the residue range UniProt lists (validate_reference_structures).
        'reference_coverage': 'observed_residues',
    }


def _final_structure_table_path(output_path, organism_name):
    return os.path.join(output_path, organism_name, 'structures', f'{organism_name}_final_structure_summary.tsv')


def structures_prepare(output_path, organism_name, settings):
    """
    Stage 1 of the structure pipeline and the per-gene tables of stage 2.

    Maps the genes to UniProt, then creates the per-gene folders and structure
    summaries. Nothing is done when the final structure table already exists for
    the same options: structures_finish then reuses or refreshes it.

    :return: Locus tags that still need structure_locus, colabfold and pockets,
        in genome order; empty when the final table already exists.
    """
    structure_dir = os.path.join(output_path, organism_name, 'structures')
    final_table_path = _final_structure_table_path(output_path, organism_name)
    _check_structure_pipeline_parameters(output_path, organism_name, structure_dir, final_table_path,
                                         _structure_pipeline_parameters(settings))
    if files.file_check(final_table_path):
        return []

    specie_taxid, strain_taxid = settings['specie_taxid'], settings['strain_taxid']
    try:
        print(f'\n[1.1] Downloading UniProt species data (TaxID: {specie_taxid})...')
        download_species_uniprot_data(output_path, organism_name, specie_taxid)

        print(f'\n[1.2] Parsing UniProt data into FASTA files...')
        uniprot_dir = os.path.join(output_path, organism_name, 'structures', 'uniprot_files')
        uniprot_file = os.path.join(uniprot_dir, f"uniprot_specie_taxid_{specie_taxid}_data.tsv")
        parse_uniprot_species_data(uniprot_file, specie_taxid, strain_taxid)

        print(f'\n[1.3] Clustering species proteome with CD-HIT...')
        cluster_uniprot_specie(output_path, organism_name, specie_taxid)

        print(f'\n[1.4] Creating BLAST databases...')
        create_uniprot_blast_db(output_path, organism_name, specie_taxid, strain_taxid)

        print(f'\n[1.5] Running BLAST searches against UniProt databases...')
        uniprot_proteome_blast(output_path, organism_name, specie_taxid, strain_taxid, cpus=settings['cpus'])

        print(f'\n[1.6] Mapping organism genes to UniProt IDs...')
        mapping_dict = uniprot_proteome_mapping(output_path, organism_name, specie_taxid, strain_taxid,
                                                uniparc_fallback=settings['uniparc_fallback'])
        print(f'    ✓ Mapped {len(mapping_dict)} genes to UniProt IDs')
    except Exception as e:
        logging.exception(f'\n    ✗ ERROR in Stage 1: {e}')
        raise

    print(f'\n{"─"*80}')
    print(f'STAGE 2: STRUCTURE DOWNLOAD AND ORGANIZATION')
    print(f'{"─"*80}')
    try:
        print(f'\n[2.1] Creating directory structure for each gene...')
        create_subfolder_structures(output_path, organism_name)

        print(f'\n[2.2] Generating structure summary tables...')
        create_summary_structure_file(output_path, organism_name, resolution_cutoff=settings['resolution_cutoff'],
                                      coverage_cutoff=settings['coverage_cutoff'], strain_taxid=strain_taxid)
    except Exception as e:
        logging.exception(f'\n    ✗ ERROR in Stage 2: {e}')
        raise
    return list(metadata.ref_gbk_locus(output_path, organism_name))


def structures_strain_mapping(output_path, organism_name, settings):
    """The strain accession of each gene, used to validate its reference structure."""
    strain_taxid = settings['strain_taxid']
    return strain_accession_mapping(output_path, organism_name, strain_taxid) if strain_taxid else {}


def structures_locus(output_path, organism_name, locus_tag, settings, strain_map=None):
    """
    Stage 2 for one gene: download its structures, extract the chains and check
    the reference against the residues the file resolves.

    A failure is logged and leaves the gene without structures, as when the
    stage ran over every gene in one loop.

    :param strain_map: Result of structures_strain_mapping, computed once per batch.
    :return: True if the reference structure was re-selected.
    """
    structure_dir = os.path.join(output_path, organism_name, 'structures')
    try:
        download_single_structure(structure_dir, locus_tag)
    except Exception as e:
        logging.error(f"Error downloading structures for {locus_tag}: {e}")
    locus_dir = os.path.join(structure_dir, locus_tag)
    if not os.path.isdir(locus_dir):
        return False
    try:
        if settings['full_mode']:
            get_chain_all_pdbs_for_locus(locus_tag, locus_dir)
        else:
            get_chain_reference_structure_for_locus(locus_tag, locus_dir)
    except Exception as e:
        logging.error(f"Error extracting chains for {locus_tag}: {e}")
    if strain_map is None:
        strain_map = structures_strain_mapping(output_path, organism_name, settings)
    try:
        return bool(validate_reference_structure_for_locus(
            locus_tag, locus_dir, settings['resolution_cutoff'], settings['coverage_cutoff'],
            strain_accession=strain_map.get(locus_tag)))
    except Exception as e:
        logging.exception(f'Error validating the reference structure of {locus_tag}: {e}')
        return False


def structures_uniprot_mapping(output_path, organism_name):
    """The UniProt mapping the ColabFold steps record in the structure summaries."""
    proteome_ids_file = os.path.join(output_path, organism_name, 'structures', 'uniprot_files',
                                     f'uniprot_{organism_name}_id_mapping.json')
    if files.file_check(proteome_ids_file):
        return files.json_to_dict(proteome_ids_file)
    logging.warning(f"UniProt ID mapping file not found: {proteome_ids_file}")
    return {}


def colabfold_pending(output_path, organism_name, locus_tag, settings):
    """
    Whether structures_colabfold_locus would run ColabFold itself for this gene.

    Lets the Nextflow pipeline ask for a GPU only for the genes that need a new
    model. Mirrors the checks in generate_colabfold_missing_single and
    generate_colabfold_all_single; tests compare the two.

    :return: True when a model has to be predicted.
    """
    if not settings['colabfold']:
        return False
    locus_dir = os.path.join(output_path, organism_name, 'structures', locus_tag)
    if not os.path.exists(locus_dir):
        return False
    suffix = 'relaxed1' if settings['amber_option'] else 'unrelaxed1'
    if files.file_check(os.path.join(locus_dir, f'CB_{locus_tag}_{suffix}.pdb')):
        return False
    if os.path.exists(os.path.join(locus_dir, 'colabfold_models', f'{locus_tag}.done.txt')):
        return False
    if settings['colabfold_all_models']:
        return True
    existing = (glob.glob(os.path.join(locus_dir, "**", "PDB_*.pdb"), recursive=True) +
                glob.glob(os.path.join(locus_dir, "**", "PDB_*.cif"), recursive=True) +
                glob.glob(os.path.join(locus_dir, "**", "AF_*.pdb"), recursive=True))
    if existing:
        return False
    return not find_structures_for_locus(locus_dir, colabfold=False, colabfold_all_models=False)


def structures_colabfold_locus(output_path, organism_name, locus_tag, settings, map_results=None):
    """
    Stage 2.5 for one gene: the ColabFold model, when ColabFold is enabled.

    :param map_results: Result of structures_uniprot_mapping, read once per batch.
    """
    if not settings['colabfold']:
        return
    structures_dir = os.path.join(output_path, organism_name, 'structures')
    if map_results is None:
        map_results = structures_uniprot_mapping(output_path, organism_name)
    single = generate_colabfold_all_single if settings['colabfold_all_models'] else generate_colabfold_missing_single
    try:
        single(locus_tag, output_path, organism_name, structures_dir, map_results,
               settings['amber_option'], settings['gpu_option'])
    except Exception as e:
        logging.error(f"Error occurred while running ColabFold for {locus_tag}: {e}")


def structures_pockets_locus(output_path, organism_name, locus_tag, settings, cpus=None):
    """Stage 3 for one gene: FPocket, then P2Rank, on its selected structures."""
    locus_dir = os.path.join(output_path, organism_name, 'structures', locus_tag)
    if not os.path.exists(locus_dir):
        print(f"Locus directory '{locus_dir}' does not exist, skipping.")
        return
    options = dict(container_engine=settings['container_engine'], full_mode=settings['full_mode'],
                   colabfold=settings['colabfold'], colabfold_all_models=settings['colabfold_all_models'],
                   resolution_cutoff=settings['resolution_cutoff'], coverage_cutoff=settings['coverage_cutoff'])
    pockets_finder_for_locus(locus_dir, **options)
    p2rank_finder_for_locus(locus_dir, cpus or settings['cpus'], **options)


def structures_finish(output_path, organism_name, settings):
    """
    Merge the per-gene results into the final structure table, or reuse it.

    After structures_prepare returned genes and every per-gene step ran, the table
    is built. When it already existed, it is reused, refreshed from the existing
    pocket results, or rebuilt for re-selected references.

    :return: DataFrame with the final structure summary table.
    """
    structure_dir = os.path.join(output_path, organism_name, 'structures')
    final_table_path = _final_structure_table_path(output_path, organism_name)
    pipeline_parameters = _structure_pipeline_parameters(settings)
    tables = dict(full_mode=settings['full_mode'], colabfold=settings['colabfold'],
                  colabfold_all_models=settings['colabfold_all_models'])

    if not files.file_check(final_table_path):
        try:
            print(f'\n[3.3] Merging structure and pocket data...')
            merged_data = merge_structure_data(output_path, organism_name, **tables)
            print(f'    ✓ Processed {len(merged_data)} genes')

            print(f'\n[3.4] Creating final summary table...')
            final_df = final_structure_table(output_path, organism_name, **tables)
        except Exception as e:
            logging.exception(f'\n    ✗ ERROR in Stage 3: {e}')
            raise

        print(f'\n{"─"*80}')
        print(f'STAGE 4: GENERATING STRUCTURE ANALYSIS REPORT')
        print(f'{"─"*80}')
        try:
            generate_structure_report(output_path, organism_name)
        except Exception as e:
            logging.exception(f'\n    ✗ ERROR in Stage 4 (Report generation): {e}')
            # Don't raise - report generation is non-critical

        print(f'\n{"="*80}')
        print(f'Pipeline finished')
        print(f'{"="*80}')

        files.write_manifest(final_table_path, pipeline_parameters, extra={'genes': len(final_df)})

        print(f'\nResults saved to: {final_table_path}')
        print(f'Structure data: {os.path.join(structure_dir, f"{organism_name}_structure_data.json")}')

    elif not final_structure_table_current(final_table_path):
        # Built before pocket pLDDT existed: the pocket runs are reused, only the
        # parsed pockets, the merged data and the table are rebuilt.
        print(f'{final_table_path} predates the pocket pLDDT filter; rebuilding it from the existing pocket results.')
        merge_structure_data(output_path, organism_name, **tables)
        final_df = final_structure_table(output_path, organism_name, **tables)
        files.write_manifest(final_table_path, pipeline_parameters, extra={'genes': len(final_df)})
        try:
            generate_structure_report(output_path, organism_name)
        except Exception as e:
            logging.exception(f'Error generating report: {e}')

    elif not settings['full_mode'] and _revalidate_references(
            output_path, organism_name, settings['cpus'], settings['container_engine'], settings['colabfold'],
            settings['colabfold_all_models'], settings['resolution_cutoff'], settings['coverage_cutoff'],
            settings['strain_taxid']):
        # A reference failed a check added after the table was built (e.g. a chimeric
        # PDB): pockets were run for the new references only; rebuild the table.
        # Both files are reused whenever they exist, so they must go first or the
        # former references would stay in the table.
        for stale in (os.path.join(structure_dir, f'{organism_name}_structure_data.json'), final_table_path):
            if os.path.isfile(stale):
                os.remove(stale)
        merge_structure_data(output_path, organism_name, **tables)
        final_df = final_structure_table(output_path, organism_name, **tables)
        files.write_manifest(final_table_path, pipeline_parameters, extra={'genes': len(final_df)})
        try:
            generate_structure_report(output_path, organism_name)
        except Exception as e:
            logging.exception(f'Error generating report: {e}')

    else:
        print(f'Final structure summary table already exists at {final_table_path}, loading existing data.')
        # Keep "NA" as string (valid chain name) instead of treating it as NaN
        final_df = pd.read_csv(final_table_path, sep='\t', dtype={'structure': str}, keep_default_na=False, na_values=['', '#N/A', '#N/A N/A', '#NA', '-1.#IND', '-1.#QNAN', '-NaN', '-nan', '1.#IND', '1.#QNAN', '<NA>', 'N/A', 'NULL', 'NaN', 'n/a', 'nan', 'null'])

        # Generate report even if table already exists
        try:
            print(f'\nGenerating structure analysis report...')
            generate_structure_report(output_path, organism_name)
        except Exception as e:
            logging.exception(f'Error generating report: {e}')

    return final_df


def pipeline_structures(output_path, organism_name, specie_taxid, strain_taxid, cpus=multiprocessing.cpu_count(), resolution_cutoff = 3.5, coverage_cutoff=40.0, container_engine='docker', full_mode=False, amber_option=False, gpu_option=False, colabfold=False, colabfold_all_models=False, uniparc_fallback=False):
    """
    Complete pipeline to obtain and process structures for drug target identification.

    This pipeline:
    1. Downloads and processes UniProt proteome data
    2. Maps organism genes to UniProt IDs via BLAST
    3. Downloads PDB and AlphaFold structures
    4. Runs FPocket and P2Rank for druggable pocket detection
    5. Generates final summary tables

    It runs the same steps the Nextflow pipeline runs in parallel, one gene after
    another: structures_prepare, then structures_locus, structures_colabfold_locus
    and structures_pockets_locus for each gene, then structures_finish.

    :param output_path: Path to the output directory.
    :param organism_name: Name of organism.
    :param specie_taxid: Species-level NCBI Taxonomy ID (e.g., 287 for P. aeruginosa).
    :param strain_taxid: Strain-level NCBI Taxonomy ID (e.g., 208964 for PAO1).
    :param cpus: Number of CPU cores to use. Default is all available cores.
    :param resolution_cutoff: Resolution cutoff for structure selection (default: 3.5 Å).
    :param coverage_cutoff: Coverage cutoff for structure selection (default: 40.0 %).
    :param container_engine: Container engine to use ('docker' or 'singularity').
    :param full_mode: Boolean indicating whether to run the pipeline in full mode (default: False).
    :param amber_option: Boolean indicating whether to use Amber refinement (default: False).
    :param gpu_option: Boolean indicating whether to use GPU acceleration (default: False).
    :param colabfold: Boolean indicating whether to run ColabFold or not (default: False).
    :param colabfold_all_models: Boolean indicating whether to run ColabFold for all proteins (default: False).
    :param uniparc_fallback: Boolean indicating whether to resolve genes left unmapped
        by BLAST through UniParc, accepting only AlphaFold models of a byte-identical
        sequence (default: False).
    :return: DataFrame with final structure summary table.
    """
    settings = structure_settings(specie_taxid, strain_taxid, cpus=cpus, resolution_cutoff=resolution_cutoff,
                                  coverage_cutoff=coverage_cutoff, container_engine=container_engine,
                                  full_mode=full_mode, amber_option=amber_option, gpu_option=gpu_option,
                                  colabfold=colabfold, colabfold_all_models=colabfold_all_models,
                                  uniparc_fallback=uniparc_fallback)

    print(f'\n{"="*80}')
    print(f'FASTTARGET STRUCTURE ANALYSIS PIPELINE')
    print(f'Organism: {organism_name}')
    print(f'Species TaxID: {specie_taxid} | Strain TaxID: {strain_taxid}')
    print(f'Using {cpus} CPU cores')
    print(f'{"="*80}\n')

    print(f'\n{"─"*80}')
    print(f'STAGE 1: UNIPROT PROTEOME ACQUISITION AND MAPPING')
    print(f'{"─"*80}')
    loci = structures_prepare(output_path, organism_name, settings)

    if loci:
        print(f'\n[2.3] Downloading structures, extracting chains and checking references...')
        strain_map = structures_strain_mapping(output_path, organism_name, settings)
        changed = [locus_tag for locus_tag in tqdm(loci, desc='Locus tags')
                   if structures_locus(output_path, organism_name, locus_tag, settings, strain_map)]
        print(f'    ✓ Reference re-selected for {len(changed)} genes')

        print(f'\n{"─"*80}')
        print(f'STAGE 2.5: COLABFOLD MODEL GENERATION FOR MISSING STRUCTURES')
        print(f'{"─"*80}')
        if colabfold:
            map_results = structures_uniprot_mapping(output_path, organism_name)
            for locus_tag in tqdm(loci, desc='ColabFold'):
                structures_colabfold_locus(output_path, organism_name, locus_tag, settings, map_results)
            print(f'    ✓ ColabFold model generation complete')

        print(f'\n{"─"*80}')
        print(f'STAGE 3: DRUGGABLE POCKET DETECTION')
        print(f'{"─"*80}')
        print(f'\n[3.1] Running FPocket and P2Rank for all structures...')
        for locus_tag in tqdm(loci, desc='Pockets'):
            structures_pockets_locus(output_path, organism_name, locus_tag, settings)

    return structures_finish(output_path, organism_name, settings)


def get_reference_structure_path(output_path, organism_name, locus_tag):
    """
    Get the file path of the reference structure for a given locus_tag.
    
    Convenience wrapper around find_reference_structure_from_summary(): the
    reference is the row marked is_reference=True in *_structure_summary.tsv,
    resolved to its exact file name. find_structures_for_locus() is used only for
    loci without a summary table or without a reference row.
    
    :param output_path: Path to output directory.
    :param organism_name: Name of organism.
    :param locus_tag: Locus tag identifier.
    
    :return: Absolute path to reference structure file, or None if not found.
    """
    structure_dir = os.path.join(output_path, organism_name, 'structures')
    locus_dir = os.path.join(structure_dir, locus_tag)

    # Check if locus directory exists
    if not os.path.isdir(locus_dir):
        return None

    # colabfold=True: a ColabFold model marked as reference in the table is returned too.
    reference_data = find_reference_structure_from_summary(locus_dir, colabfold=True)
    if reference_data:
        return reference_data[0]
    return None


def get_all_reference_structures(output_path, organism_name, path_mode=True):
    """
    Get a dictionary mapping all locus_tags to their reference structure paths.
    
    This function iterates through all locus_tag directories and finds their
    reference structures, returning a complete mapping.
    
    :param output_path: Path to output directory.
    :param organism_name: Name of organism.
    :param path_mode: If True, return full file paths. If False, return only structure names.
    
    :return: Dictionary with locus_tag as key and reference structure path as value.
             Locus tags without structures will have None as value.
    """
    structure_dir = os.path.join(output_path, organism_name, 'structures')
    
    # Get all locus_tags from genome
    all_locus_tags = metadata.ref_gbk_locus(output_path, organism_name)
    
    reference_structures = {}
    
    for locus_tag in all_locus_tags:
        if path_mode:
            ref_path = get_reference_structure_path(output_path, organism_name, locus_tag)
            if ref_path:
                reference_structures[locus_tag] = ref_path
            else:
                reference_structures[locus_tag] = None
        else:
            #get the name of the reference structure only
            ref_path = get_reference_structure_path(output_path, organism_name, locus_tag)
            if ref_path:
                ref_name = os.path.basename(ref_path).split('.')[0]
                reference_structures[locus_tag] = ref_name
            else:
                reference_structures[locus_tag] = None

    return reference_structures


def structure_kinds(structure):
    """
    Structure types behind a 'structure' cell of the final summary table.

    The cell carries the reference structure's id, or in full mode the ids of every
    structure of the locus. The table does not repeat the structure_type column, so
    the type is read from the id itself: a ColabFold model is CB_<locus_tag>, a PDB
    entry is a four-character code beginning with a digit, and anything else is the
    UniProt accession of a model.

    :param structure: Value of the structure column.
    :return: Set of 'PDB', 'AlphaFold' and 'ColabFold'; empty when there is no structure.
    """
    kinds = set()
    for token in str(structure).strip('{}').split(','):
        token = token.strip().strip('\'"')
        if not token or token.lower() in ('nan', 'none'):
            continue
        if token.startswith('CB_'):
            kinds.add('ColabFold')
        elif len(token) == 4 and token[0].isdigit() and token.isalnum():
            kinds.add('PDB')
        else:
            kinds.add('AlphaFold')
    return kinds


def reported_pocket(value):
    """
    Whether a pocket column names a pocket.

    'No_pockets' is a search that ran and found nothing, so it is not a pocket;
    counting it as one made the report disagree with the run summary, which
    excludes it.

    :param value: Value of a pocket column.
    :return: True when the value names a pocket.
    """
    text = str(value).strip()
    return bool(text) and text.lower() not in ('nan', 'none', 'no_pockets')


def generate_structure_report(output_path, organism_name):
    """
    Generate a comprehensive structure analysis report.
    
    Analyzes the final structure summary table and creates a detailed text report
    with statistics about structure availability and pocket predictions.
    
    :param output_path: Path to the output directory
    :param organism_name: Name of the organism
    :return: Path to the generated report file
    """
    
    structure_dir = os.path.join(output_path, organism_name, 'structures')
    final_table_path = os.path.join(structure_dir, f'{organism_name}_final_structure_summary.tsv')
    report_path = os.path.join(structure_dir, f'{organism_name}_STRUCTURE_REPORT.txt')
    
    # Load the final structure summary table
    if not os.path.exists(final_table_path):
        logging.error(f"Final structure summary table not found at {final_table_path}")
        return None
    
    try:
        df = pd.read_csv(final_table_path, sep='\t', dtype={'structure': str}, 
                        keep_default_na=False, na_values=['', '#N/A', '#N/A N/A', '#NA', 
                        '-1.#IND', '-1.#QNAN', '-NaN', '-nan', '1.#IND', '1.#QNAN', 
                        '<NA>', 'N/A', 'NULL', 'NaN', 'n/a', 'nan', 'null'])
    except Exception as e:
        logging.error(f"Error reading final structure summary table: {e}")
        return None
    
    # Calculate statistics
    total_proteins = len(df)
    
    # Count proteins with structures
    proteins_with_pdb = 0
    proteins_with_alphafold = 0
    proteins_with_colabfold = 0
    proteins_with_structures = set()
    
    for idx, row in df.iterrows():
        kinds = structure_kinds(row.get('structure', ''))

        if not kinds:
            continue

        proteins_with_structures.add(idx)

        if 'PDB' in kinds:
            proteins_with_pdb += 1

        if 'AlphaFold' in kinds:
            proteins_with_alphafold += 1

        if 'ColabFold' in kinds:
            proteins_with_colabfold += 1
    
    proteins_without_structures = total_proteins - len(proteins_with_structures)
    
    # Count proteins with pockets
    proteins_with_pockets = 0
    proteins_with_fpocket = 0
    proteins_with_p2rank = 0
    
    fpocket_col = 'fpocket_pocket'
    p2rank_col = 'p2rank_pocket'
    
    # Check for ColabFold versions if they exist
    colabfold_fpocket_col = 'colabfold_fpocket_pocket'
    colabfold_p2rank_col = 'colabfold_p2rank_pocket'
    
    for idx, row in df.iterrows():
        has_fpocket = False
        has_p2rank = False
        
        # Check standard pocket columns
        if fpocket_col in df.columns and reported_pocket(row.get(fpocket_col, '')):
            has_fpocket = True
            proteins_with_fpocket += 1

        if p2rank_col in df.columns and reported_pocket(row.get(p2rank_col, '')):
            has_p2rank = True
            proteins_with_p2rank += 1

        # Check ColabFold pocket columns. A gene counts once per method, whichever
        # track found the pocket.
        if colabfold_fpocket_col in df.columns and reported_pocket(row.get(colabfold_fpocket_col, '')):
            if not has_fpocket:
                proteins_with_fpocket += 1
            has_fpocket = True

        if colabfold_p2rank_col in df.columns and reported_pocket(row.get(colabfold_p2rank_col, '')):
            if not has_p2rank:
                proteins_with_p2rank += 1
            has_p2rank = True
        
        if has_fpocket or has_p2rank:
            proteins_with_pockets += 1
    
    proteins_without_pockets = total_proteins - proteins_with_pockets
    
    # Generate the report
    report_lines = []
    report_lines.append("=" * 80)
    report_lines.append("FASTTARGET STRUCTURE ANALYSIS REPORT".center(80))
    report_lines.append("=" * 80)
    report_lines.append("")
    report_lines.append(f"Organism: {organism_name}")
    report_lines.append(f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    report_lines.append("")
    report_lines.append("=" * 80)
    report_lines.append("STRUCTURE AVAILABILITY SUMMARY")
    report_lines.append("=" * 80)
    report_lines.append("")
    report_lines.append(f"Total number of proteins analyzed: {total_proteins}")
    report_lines.append("")
    
    # Structures section
    report_lines.append("-" * 80)
    report_lines.append("STRUCTURES")
    report_lines.append("-" * 80)
    report_lines.append(f"Proteins WITH any structure:          {len(proteins_with_structures):6d}  ({len(proteins_with_structures)/total_proteins*100:5.1f}%)")
    report_lines.append(f"  └─ With PDB structures:             {proteins_with_pdb:6d}  ({proteins_with_pdb/total_proteins*100:5.1f}%)")
    report_lines.append(f"  └─ With AlphaFold structures:       {proteins_with_alphafold:6d}  ({proteins_with_alphafold/total_proteins*100:5.1f}%)")
    report_lines.append(f"  └─ With ColabFold structures:       {proteins_with_colabfold:6d}  ({proteins_with_colabfold/total_proteins*100:5.1f}%)")
    report_lines.append("")
    report_lines.append(f"Proteins WITHOUT any structure:       {proteins_without_structures:6d}  ({proteins_without_structures/total_proteins*100:5.1f}%)")
    report_lines.append("")
    
    # Pockets section
    report_lines.append("-" * 80)
    report_lines.append("POCKETS")
    report_lines.append("-" * 80)
    report_lines.append(f"Proteins WITH pockets:                {proteins_with_pockets:6d}  ({proteins_with_pockets/total_proteins*100:5.1f}%)")
    
    # Only show FPocket and P2Rank if they exist
    if proteins_with_fpocket > 0 or 'fpocket_pocket' in df.columns:
        report_lines.append(f"  └─ With FPocket predictions:        {proteins_with_fpocket:6d}  ({proteins_with_fpocket/total_proteins*100:5.1f}%)")
    
    if proteins_with_p2rank > 0 or 'p2rank_pocket' in df.columns:
        report_lines.append(f"  └─ With P2Rank predictions:         {proteins_with_p2rank:6d}  ({proteins_with_p2rank/total_proteins*100:5.1f}%)")
    
    report_lines.append("")
    report_lines.append(f"Proteins WITHOUT pockets:             {proteins_without_pockets:6d}  ({proteins_without_pockets/total_proteins*100:5.1f}%)")
    report_lines.append("")
    report_lines.append("=" * 80)
    
    # Write report to file
    try:
        with open(report_path, 'w') as f:
            f.write('\n'.join(report_lines))
        
        logging.info(f"Structure report generated: {report_path}")
        
        return report_path
        
    except Exception as e:
        logging.error(f"Error writing report to file: {e}")
        return None
