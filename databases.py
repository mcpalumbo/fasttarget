#!/usr/bin/env python3
"""
FastTarget Databases Script

This script contains functions to download and prepare various biological databases,
including the human proteome, microbiome species catalogue, and DEG database.
It also includes functions to create BLAST and FOLDSEEK databases.

"""


import gzip
import hashlib
import sqlite3
import subprocess
import zipfile
from pathlib import Path
import tarfile
import shutil
import os
import time
import sys
import datetime
from ftscripts import programs,files
from ftscripts.microbiome_catalogues import (
    MGNIFY_CATALOGUES,
    catalogue_species_path,
    get_catalogue,
)
import tqdm
import requests
import multiprocessing
import urllib.request
import re
import glob
import json
import zlib
import logging
from urllib.parse import urlparse, parse_qs, urlencode
from requests.adapters import HTTPAdapter, Retry
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor, as_completed
import socket
import argparse
from functools import wraps  
from urllib3.exceptions import SSLError
from requests.exceptions import (
    SSLError as RequestsSSLError, 
    ConnectionError, 
    Timeout
)
import pandas as pd


TAXONOMY_RANKS = (
    "domain",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
)
TAXONOMY_RANK_PREFIXES = ("d__", "p__", "c__", "o__", "f__", "g__", "s__")

def microbiome_taxonomy_group_ids(taxonomy):
    """
    Returns stable taxonomy group IDs used as normalization denominators.

    Species are represented by representative genome IDs. Higher ranks are
    represented by semicolon-separated taxonomy paths and only include fully
    classified paths up to the selected rank.

    :param taxonomy: Dataframe with representative_genome_id and taxonomy ranks.
    :return: Dictionary mapping each rank to sorted group identifiers.
    """
    group_ids = {}
    for rank in TAXONOMY_RANKS:
        if rank == "species":
            group_ids[rank] = sorted(
                taxonomy["representative_genome_id"].astype(str).unique()
            )
            continue

        rank_index = TAXONOMY_RANKS.index(rank)
        path_columns = TAXONOMY_RANKS[:rank_index + 1]
        classified = taxonomy.loc[
            (taxonomy.loc[:, path_columns] != "unclassified").all(axis=1),
            path_columns,
        ]
        if classified.empty:
            group_ids[rank] = []
            continue

        paths = classified.astype(str).agg(";".join, axis=1)
        group_ids[rank] = sorted(paths.unique())

    return group_ids


def prepare_microbiome_representative_taxonomy(database_path, catalogue_name="human-gut"):
    """
    Prepares and validates the representative taxonomy for an MGnify catalogue.

    The expected IDs are all unique, non-null ``Species_rep`` values in the source
    metadata; their count must match the catalogue configuration.

    :param database_path: Path to the databases folder.
    :param catalogue_name: Name of a supported MGnify catalogue.
    :return: Dataframe containing one taxonomy row per representative genome.
    """
    catalogue = get_catalogue(catalogue_name)
    species_path = catalogue_species_path(
        database_path,
        catalogue_name,
    )
    metadata_path = os.path.join(species_path, "genomes-all_metadata.tsv")
    if not os.path.isfile(metadata_path):
        raise FileNotFoundError(f"Metadata file not found: {metadata_path}")

    metadata = pd.read_csv(
        metadata_path,
        sep="\t",
        dtype={"Genome": "string", "Species_rep": "string", "Lineage": "string"},
    )
    required_columns = {"Genome", "Species_rep", "Lineage"}
    missing_columns = required_columns - set(metadata.columns)
    if missing_columns:
        raise ValueError(
            f"{catalogue_name} metadata is missing required columns: "
            f"{', '.join(sorted(missing_columns))}."
        )

    expected_ids = set(metadata["Species_rep"].dropna())
    expected_count = catalogue["number_of_species"]
    if len(expected_ids) != expected_count:
        raise ValueError(
            f"{catalogue_name} metadata contains {len(expected_ids)} unique "
            f"Species_rep IDs; {expected_count} were expected."
        )

    representatives = metadata.loc[
        metadata["Genome"].eq(metadata["Species_rep"]),
        ["Species_rep", "Lineage"],
    ].copy()
    representatives.rename(
        columns={"Species_rep": "representative_genome_id"},
        inplace=True,
    )

    if representatives["representative_genome_id"].duplicated().any():
        duplicate_ids = representatives.loc[
            representatives["representative_genome_id"].duplicated(keep=False),
            "representative_genome_id",
        ].unique()
        raise ValueError(
            f"{catalogue_name} has duplicate representative rows: "
            f"{', '.join(map(str, duplicate_ids[:5]))}."
        )

    actual_ids = set(representatives["representative_genome_id"].dropna())
    missing_ids = expected_ids - actual_ids
    unexpected_ids = actual_ids - expected_ids
    if missing_ids or unexpected_ids:
        raise ValueError(
            f"{catalogue_name} representative rows do not match Species_rep IDs "
            f"({len(missing_ids)} missing, {len(unexpected_ids)} unexpected)."
        )
    if len(representatives) != expected_count:
        raise ValueError(
            f"{catalogue_name} has {len(representatives)} representative rows; "
            f"{expected_count} were expected."
        )

    prefix_to_rank = dict(zip(TAXONOMY_RANK_PREFIXES, TAXONOMY_RANKS))

    def parse_lineage(lineage):
        """
        Parses an MGnify lineage into the supported taxonomy ranks.

        :param lineage: Semicolon-separated MGnify taxonomy lineage.
        :return: Dictionary with normalized taxonomy rank values.
        """
        parsed = {rank: "unclassified" for rank in TAXONOMY_RANKS}
        if pd.isna(lineage):
            return parsed
        for item in str(lineage).split(";"):
            item = item.strip()
            rank = prefix_to_rank.get(item[:3])
            value = item[3:].strip()
            if rank and value:
                parsed[rank] = value
        return parsed

    taxonomy = pd.DataFrame(
        representatives["Lineage"].map(parse_lineage).tolist(),
        index=representatives.index,
        columns=TAXONOMY_RANKS,
    )

    output = pd.concat(
        [
            representatives[["representative_genome_id"]].reset_index(drop=True),
            taxonomy.reset_index(drop=True),
        ],
        axis=1,
    )
    taxonomy_path = os.path.join(species_path, "representative_taxonomy.parquet")
    manifest_path = os.path.join(species_path, "taxonomy_manifest.json")
    taxonomy_group_ids = microbiome_taxonomy_group_ids(output)
    manifest = {
        "catalogue": catalogue_name,
        "catalogue_url": catalogue["ftp_site"],
        "created_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "expected_species": expected_count,
        "representative_rows": len(output),
        "source_file": os.path.basename(metadata_path),
        "taxonomy_columns": list(output.columns),
        "unclassified_value": "unclassified",
        "taxonomy_group_id_format": (
            "species=representative_genome_id; "
            "higher ranks=semicolon-separated fully classified lineage path"
        ),
        "taxonomy_denominators": {
            rank: len(ids)
            for rank, ids in taxonomy_group_ids.items()
        },
        "taxonomy_group_ids": taxonomy_group_ids,
    }

    files.atomic_write_dataframe_parquet(output, taxonomy_path)
    files.atomic_write_json(manifest, manifest_path)
    print(f"{catalogue_name} representative taxonomy written to {taxonomy_path}.")
    return output

def retry_on_timeout(func, *args, max_retries=3, delay=5, **kwargs):
    """
    Retry a function call if a timeout occurs.

    :param func: The function to call.
    :param max_retries: Maximum number of retries.
    :param delay: Delay between retries (in seconds).
    :param args: Positional arguments to pass to the function.
    :param kwargs: Keyword arguments to pass to the function.
    :return: The result of the function call.
    """
    attempt = 0
    while attempt < max_retries:
        try:
            return func(*args, **kwargs)
        except (requests.exceptions.Timeout, socket.timeout) as e:
            attempt += 1
            print(f'Timeout occurred: {e}. Retrying {attempt}/{max_retries}...')
            time.sleep(delay)  # Add a delay before retrying
    raise Exception(f'Failed after {max_retries} retries due to timeout.')

def retry_with_backoff(max_retries=5, initial_delay=2, backoff_factor=2, max_delay=60):
    """
    Enhanced retry decorator with exponential backoff for network/SSL errors.
    """
    def decorator(func):
        @wraps(func)
        def wrapper(*args, **kwargs):
            delay = initial_delay
            last_exception = None
            
            for attempt in range(max_retries):
                try:
                    return func(*args, **kwargs)
                except (SSLError, RequestsSSLError, ConnectionError, Timeout, 
                        requests.exceptions.ChunkedEncodingError) as e:
                    last_exception = e
                    if attempt < max_retries - 1:
                        sleep_time = min(delay, max_delay)
                        logging.warning(
                            f"Attempt {attempt + 1}/{max_retries} failed for {func.__name__}: {str(e)}. "
                            f"Retrying in {sleep_time}s..."
                        )
                        time.sleep(sleep_time)
                        delay *= backoff_factor
                    else:
                        logging.error(
                            f"All {max_retries} attempts failed for {func.__name__}: {str(e)}"
                        )
            
            raise last_exception
        return wrapper
    return decorator

# Imported after retry_with_backoff: structures uses this decorator.
from ftscripts import structures

def download_with_progress(url, filepath, max_retries=3, backoff_factor=2):
    """
    Download a file from a URL with a progress indicator and retry logic.

    :param url: The URL to download from.
    :param filepath: The local path where the file should be saved.
    :param max_retries: Maximum number of attempts (default: 3).
    :param backoff_factor: Multiplier for exponential backoff (default: 2).
    """

    def reporthook(count, block_size, total_size):
        downloaded_mb = count * block_size / (1024 * 1024)
        if total_size > 0:
            total_mb = total_size / (1024 * 1024)
            pct = (downloaded_mb / total_mb) * 100
            print(f"\rDownloaded {downloaded_mb:.2f} / {total_mb:.2f} MB ({pct:.1f}%)",
                  end="", flush=True)
        else:
            print(f"\rDownloaded {downloaded_mb:.2f} MB",
                  end="", flush=True)

    for attempt in range(1, max_retries + 1):
        print(f"\nAttempt {attempt}/{max_retries}...")
        try:
            urllib.request.urlretrieve(url, filepath, reporthook=reporthook)
            print("\nDownload complete.")
            return True
        except Exception as e:
            print(f"\nError on attempt {attempt}: {e}")
            if attempt < max_retries:
                wait = backoff_factor ** (attempt - 1)
                print(f"Retrying in {wait} seconds...")
                time.sleep(wait)
            else:
                print("All retry attempts failed.")
                return False

def download_with_wget(url, filepath, max_retries=5, quiet=False):
    """
    Download a file using wget with resume capability and retry logic.

    The download goes to '<filepath>.part' and is renamed to filepath only after wget
    finishes, so an interrupted download never leaves a truncated file that looks
    complete (callers test existence with files.file_check). A later call resumes the
    .part file with 'wget -c'.

    :param url: The URL to download from.
    :param filepath: The local path where the file should be saved.
    :param max_retries: Number of retry attempts if download fails.
    :param quiet: Print one line per file instead of wget's progress dots.
    :return: True if the file was downloaded, False after max_retries failures.
    """
    partial = f'{filepath}.part'
    progress = ['-nv'] if quiet else ['--progress=dot:mega']
    for attempt in range(1, max_retries + 1):
        try:
            programs.run_bash_command(['wget', '-c', *progress, '-O', partial, url])
            os.replace(partial, filepath)
            if not quiet:
                print('Download complete.')
            return True
        except Exception as e:
            print(f'Error downloading {url}: {e}')
            if attempt < max_retries:
                print(f'Retrying... ({attempt}/{max_retries})')
                time.sleep(2)
    print(f'Max retries reached. Download failed: {url}')
    return False


def _format_duration(seconds):
    seconds = int(max(0, seconds))
    hours, rest = divmod(seconds, 3600)
    minutes, secs = divmod(rest, 60)
    return f'{hours}h {minutes:02d}m' if hours else f'{minutes}m {secs:02d}s'


def simple_concat_faa(input_dir: str, output_path: str):
    """
    Concatenate all .faa files from a directory into a single FASTA file.

    :param input_dir : Directory containing .faa files.
    :param output_path : Path to the output concatenated FASTA file.
    
    """
    faa_files = sorted(glob.glob(os.path.join(input_dir, "**", "*.faa"), recursive=True))

    if not faa_files:
        raise FileNotFoundError(f"No .faa files found in {input_dir}")

    with open(output_path, "w") as outfile:
        for fname in tqdm.tqdm(faa_files, desc="Concatenating .faa files", unit="file"):
            with open(fname) as infile:
                for line in infile:
                    outfile.write(line)


def batch_uniprot_mapping(source, dest, ids, max_retries=5, sleep_time=5):
    """
    Maps a list of UniProt IDs from a source database to a destination database using the UniProt API.
    More information: https://www.uniprot.org/help/id_mapping

    :param source (str): The source database (e.g., 'UniProtKB_AC-ID').
    :param dest (str): The destination database (e.g., 'PDB').
    :param ids (list): A list of UniProt IDs to map.
    :param max_retries (int): Number of retries in case of request failure.
    :param sleep_time (int): Number of seconds to wait between retries.
    
    :return A dictionary where keys are UniProt IDs and values are lists of mapped IDs from the destination database.
    """

    POLLING_INTERVAL = sleep_time
    API_URL = "https://rest.uniprot.org"
    
    retries = Retry(total=max_retries, backoff_factor=0.25, status_forcelist=[500, 502, 503, 504])
    session = requests.Session()
    session.mount("https://", HTTPAdapter(max_retries=retries))


    def check_response(response):
        try:
            response.raise_for_status()
        except requests.HTTPError:
            print(response.json())
            raise


    def submit_id_mapping(from_db, to_db, ids):
        request = requests.post(
            f"{API_URL}/idmapping/run",
            data={"from": from_db, "to": to_db, "ids": ",".join(ids)},
        )
        check_response(request)
        return request.json()["jobId"]


    def get_next_link(headers):
        re_next_link = re.compile(r'<(.+)>; rel="next"')
        if "Link" in headers:
            match = re_next_link.match(headers["Link"])
            if match:
                return match.group(1)


    def check_id_mapping_results_ready(job_id):
        while True:
            request = session.get(f"{API_URL}/idmapping/status/{job_id}")
            check_response(request)
            j = request.json()
            if "jobStatus" in j:
                if j["jobStatus"] in ("NEW", "RUNNING"):
                    print(f"Retrying in {POLLING_INTERVAL}s")
                    time.sleep(POLLING_INTERVAL)
                else:
                    raise Exception(j["jobStatus"])
            else:
                return bool(j["results"] or j["failedIds"])


    def get_batch(batch_response, file_format, compressed):
        batch_url = get_next_link(batch_response.headers)
        while batch_url:
            batch_response = session.get(batch_url)
            batch_response.raise_for_status()
            yield decode_results(batch_response, file_format, compressed)
            batch_url = get_next_link(batch_response.headers)


    def combine_batches(all_results, batch_results, file_format):
        if file_format == "json":
            for key in ("results", "failedIds"):
                if key in batch_results and batch_results[key]:
                    all_results[key] += batch_results[key]
        elif file_format == "tsv":
            return all_results + batch_results[1:]
        else:
            return all_results + batch_results
        return all_results


    def get_id_mapping_results_link(job_id):
        url = f"{API_URL}/idmapping/details/{job_id}"
        request = session.get(url)
        check_response(request)
        return request.json()["redirectURL"]


    def decode_results(response, file_format, compressed):
        if compressed:
            decompressed = zlib.decompress(response.content, 16 + zlib.MAX_WBITS)
            if file_format == "json":
                j = json.loads(decompressed.decode("utf-8"))
                return j
            elif file_format == "tsv":
                return [line for line in decompressed.decode("utf-8").split("\n") if line]
            elif file_format == "xlsx":
                return [decompressed]
            elif file_format == "xml":
                return [decompressed.decode("utf-8")]
            else:
                return decompressed.decode("utf-8")
        elif file_format == "json":
            return response.json()
        elif file_format == "tsv":
            return [line for line in response.text.split("\n") if line]
        elif file_format == "xlsx":
            return [response.content]
        elif file_format == "xml":
            return [response.text]
        return response.text


    def get_xml_namespace(element):
        m = re.match(r"\{(.*)\}", element.tag)
        return m.groups()[0] if m else ""


    def merge_xml_results(xml_results):
        merged_root = ElementTree.fromstring(xml_results[0])
        for result in xml_results[1:]:
            root = ElementTree.fromstring(result)
            for child in root.findall("{http://uniprot.org/uniprot}entry"):
                merged_root.insert(-1, child)
        ElementTree.register_namespace("", get_xml_namespace(merged_root[0]))
        return ElementTree.tostring(merged_root, encoding="utf-8", xml_declaration=True)


    def print_progress_batches(batch_index, size, total):
        n_fetched = min((batch_index + 1) * size, total)
        print(f"Fetched: {n_fetched} / {total}")


    def get_id_mapping_results_search(url):
        parsed = urlparse(url)
        query = parse_qs(parsed.query)
        file_format = query["format"][0] if "format" in query else "json"
        if "size" in query:
            size = int(query["size"][0])
        else:
            size = 500
            query["size"] = size
        compressed = (
            query["compressed"][0].lower() == "true" if "compressed" in query else False
        )
        parsed = parsed._replace(query=urlencode(query, doseq=True))
        url = parsed.geturl()
        request = session.get(url)
        check_response(request)
        results = decode_results(request, file_format, compressed)
        total = int(request.headers["x-total-results"])
        print_progress_batches(0, size, total)
        for i, batch in enumerate(get_batch(request, file_format, compressed), 1):
            results = combine_batches(results, batch, file_format)
            print_progress_batches(i, size, total)
        if file_format == "xml":
            return merge_xml_results(results)
        return results


    def get_id_mapping_results_stream(url):
        if "/stream/" not in url:
            url = url.replace("/results/", "/results/stream/")
        request = session.get(url)
        check_response(request)
        parsed = urlparse(url)
        query = parse_qs(parsed.query)
        file_format = query["format"][0] if "format" in query else "json"
        compressed = (
            query["compressed"][0].lower() == "true" if "compressed" in query else False
        )
        return decode_results(request, file_format, compressed)
                                                        
    # Submit mapping from UniProt to PDB
    job_id = submit_id_mapping(from_db=source, to_db=dest, ids=ids)
    print(f"Job ID: {job_id}")

    # Check if results are ready
    if check_id_mapping_results_ready(job_id):
        # Get the link to fetch results
        link = get_id_mapping_results_link(job_id)
        print(f"Results link: {link}")
        
        # Retrieve results
        results = get_id_mapping_results_search(link)
        print(f"Number of results: {len(results)}")

    # Parse the results into a dictionary
    dict_proteome = {}

    ids_not_mapped = list(set(results["failedIds"]))
    ids_mapped = results["results"]

    for result in ids_mapped:
        uniprot_id = result['from']
        mapped_id = result['to']
        if uniprot_id in dict_proteome:
            dict_proteome[uniprot_id].append(mapped_id)
        else:
            dict_proteome[uniprot_id] = [mapped_id]

    print(f"Number of IDs mapped: {len(ids_mapped)}")
    print(f"Number of IDs not mapped: {len(ids_not_mapped)}")

    return dict_proteome, ids_not_mapped

def download_DEG(database_path):

    """
    Downloads DEG Bacteria database. 
    The fasta file is located in "databases" folder.
    https://tubic.org/deg/public/index.php
    DOI: 10.1093/nar/gkaa917

    :param database_path =  Path to the databases folder.
    :return: download_status = True if download was successful, False otherwise.
    """
    deg_path = os.path.join(database_path, 'DEG10.aa.gz')
   
    url = 'http://tubic.org/deg/public/download/DEG10.aa.gz'
    
    download_status = False

    print('Downloading DEG database.')
    downloaded = download_with_wget(url, deg_path)

    if downloaded and files.file_check(deg_path):
        print('Finished.')
    
        try: 
            with gzip.open(deg_path, 'rb') as f_in:
                deg_fasta = os.path.splitext(deg_path)[0] + ".faa"
                with open(deg_fasta, 'wb') as f_out:
                    shutil.copyfileobj(f_in, f_out)
                    print(f'File {deg_fasta} downloaded and decompressed successfully.')
            os.remove(deg_path)
            download_status = True
        except Exception as e:
            print(f"An error occurred while decompressing the DEG database: {e}")
    else:
        # A failed wget leaves only '<deg_path>.part', kept so a retry resumes it.
        if os.path.exists(deg_path):
            os.remove(deg_path)
        print(f'Failed to download DEG database from {url}.')
        print('Please check if DEG database is available at the source URL.'
              ' You can also try to download it manually and place it in the databases folder.')
    return download_status

def extract_microbiome_species_ids(database_path, catalogue_name="human-gut"):
    """
    Extracts unique species IDs from the Human Gut Microbiome Species Catalogue metadata file.
    :param database_path =  Path to the databases folder.
    :return: species_ids = List of unique species IDs.
    """

    species_path = catalogue_species_path(
        database_path,
        catalogue_name,
    )
    meta_path = os.path.join(species_path, 'genomes-all_metadata.tsv')

    if  os.path.exists(meta_path):
        df = pd.read_csv(meta_path, sep='\t')
        species_ids = df['Species_rep'].unique().tolist()
        return species_ids
    else:
        raise FileNotFoundError(f"Metadata file not found: {meta_path}")


def download_microbiome_species_catalogue(database_path, catalogue_name="human-gut", download_workers=4):

    """
    Downloads a supported MGnify microbiome species catalogue.
    Each genome has its own folder with a .faa file inside 'genome'.
    Files are saved under 'databases/microbiomes/<catalogue>/species_catalogue'.

    :param database_path =  Path to the databases folder.
    :param catalogue_name: Name of a supported MGnify catalogue.

    """

    catalogue = get_catalogue(catalogue_name)
    base_url = catalogue["ftp_site"].rstrip("/") + "/"
    species_path = catalogue_species_path(
        database_path,
        catalogue_name,
    )
    os.makedirs(species_path, exist_ok=True)

    version = os.path.basename(catalogue["ftp_site"].rstrip("/"))
    info_path = os.path.join(species_path, f"README_{version}.txt")
    info_url = f"{base_url}README_{version}.txt"
    download_with_wget(info_url, info_path)

    meta_path = os.path.join(species_path, 'genomes-all_metadata.tsv')
    meta_url = f"{base_url}genomes-all_metadata.tsv"
    download_with_wget(meta_url, meta_path)
    prepare_microbiome_representative_taxonomy(database_path, catalogue_name)

    # Download species catalogue

    check_file = os.path.join(species_path, "download_check.txt")

    # Check if download was successfully completed before
    
    success_file = False
    if os.path.exists(check_file):
        with open(check_file, "a+") as f:
            f.seek(0)
            content = f.read()
            if "successfully" in content:
                success_file = True
            else:
                os.remove(check_file)

    success_check = check_microbiome_species_catalogue_download(
        database_path,
        catalogue_name,
    )

    if success_file and success_check:
        print("Species catalogue download was already completed successfully.")

    else:

        species_url = f"{base_url}species_catalogue/"
        representative_ids = set(
            extract_microbiome_species_ids(database_path, catalogue_name)
        )
        expected_species = catalogue["number_of_species"]
        if len(representative_ids) != expected_species:
            raise RuntimeError(
                f"{catalogue_name} metadata contains {len(representative_ids)} "
                f"species representatives; {expected_species} were expected."
            )

        # MGnify layout: species_catalogue/<first 11 chars of the ID>/<ID>/genome/<ID>.faa
        # (e.g. MGYG0004735/MGYG000473556). URLs are built directly instead of crawling
        # two HTML listings per species folder.
        expected_files = []
        pending = []
        for genome_id in sorted(representative_ids):
            faa_name = f"{genome_id}.faa"
            expected_files.append(faa_name)
            faa_out = os.path.join(species_path, genome_id, faa_name)
            if not files.file_check(faa_out):
                faa_url = f"{species_url}{genome_id[:11]}/{genome_id}/genome/{faa_name}"
                pending.append((faa_url, faa_out))

        total = len(expected_files)
        already = total - len(pending)
        print(f"{catalogue_name}: {total} species, {already} already downloaded, "
              f"{len(pending)} to download with {download_workers} parallel downloads.", flush=True)

        def fetch(job):
            url, out = job
            os.makedirs(os.path.dirname(out), exist_ok=True)
            return os.path.basename(out), download_with_wget(url, out, quiet=True)

        failed = []
        started = time.time()
        if pending:
            from concurrent.futures import ThreadPoolExecutor, as_completed
            with ThreadPoolExecutor(max_workers=max(1, download_workers)) as executor:
                futures = [executor.submit(fetch, job) for job in pending]
                for done, future in enumerate(as_completed(futures), start=1):
                    name, ok = future.result()
                    if not ok:
                        failed.append(name)
                    elapsed = time.time() - started
                    rate = done / elapsed if elapsed else 0.0
                    eta = (len(pending) - done) / rate if rate else 0.0
                    print(f"[{catalogue_name} {already + done}/{total}, {100 * (already + done) / total:.1f}%] "
                          f"{name} {'ok' if ok else 'FAILED'} | {rate:.1f} files/s | "
                          f"remaining ~{_format_duration(eta)} | failed {len(failed)}", flush=True)
        if failed:
            print(f"{len(failed)} {catalogue_name} files failed; run the download again to retry them.")
        # Check for missing files
        downloaded_files = [os.path.basename(f) for f in glob.glob(os.path.join(species_path, "**", "*.faa"), recursive=True)]
        missing_files = sorted(set(expected_files) - set(downloaded_files))
        
        with open(check_file, "w") as f:
            f.write(f"Expected files: {len(expected_files)}\n")
            f.write(f"Downloaded files: {len(downloaded_files)}\n")
            f.write(f"Missing files: {len(missing_files)}\n\n")
            if missing_files:
                f.write("List of missing files:\n")
                for mf in missing_files:
                    f.write(mf + "\n")
            else:
                f.write("All files downloaded successfully!\n")
        if missing_files:
            raise RuntimeError(
                f"{len(missing_files)} {catalogue_name} species files are missing "
                f"(listed in {check_file}). Run the download again to retry them; "
                "the catalogue is not indexed while incomplete."
            )

def check_microbiome_species_catalogue_download(
    database_path,
    catalogue_name="human-gut",
):
    """
    Checks if all .faa files from the species catalogue have been downloaded.
    The concatenated fasta file is located in "databases/species_catalogue" folder.

    :param database_path =  Path to the databases folder.

    """

    species_path = catalogue_species_path(
        database_path,
        catalogue_name,
    )
    species_ids = extract_microbiome_species_ids(database_path, catalogue_name)

    for id in species_ids:
        faa_file = os.path.join(species_path, id, f"{id}.faa")
        if not files.file_check(faa_file):
            print(f"Missing file: {faa_file}")
            return False
    return True

def concat_microbiome_species_catalogue(database_path):
    """
    Concatenates all .faa files from the species catalogue into a single FASTA file.
    The concatenated fasta file is located in "databases/species_catalogue" folder.

    :param database_path =  Path to the databases folder.

    """

    species_path = os.path.join(database_path, 'species_catalogue')
    output_faa = os.path.join(species_path, 'species_catalogue.faa')

    if not os.path.exists(output_faa):
        print('Concatenating species catalogue .faa files...')
        simple_concat_faa(species_path, output_faa)
        print(f'File {output_faa} created successfully.')
    else:
        print(f'{output_faa} already exists.')

    
def download_microbiome_protein_catalogue(database_path):

    """
    Downloads Human-gut protein catalogue from EBI Metagenomics (MGnify) clustered at 90% aa identity. 
    The fasta file is located in "databases" folder.
    https://www.ebi.ac.uk/metagenomics/genome-catalogues/human-gut-v2-0-2
    DOI: 10.1093/nar/gkz1035

    :param database_path =  Path to the databases folder.

    """

    extracted_dir = os.path.join(database_path, 'uhgp-90')
    faa_file_path = os.path.join(extracted_dir, 'uhgp-90.faa')

    info_path = os.path.join(database_path, 'README_uhgp_v2.0.2.txt')
    info_url = 'https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0.2/README_v2.0.2.txt'
    download_with_wget(info_url, info_path)

    if not files.file_check(os.path.join(database_path, 'uhgp-90.faa')):
        uhgp_path = os.path.join(database_path, 'uhgp-90.tar.gz')
        uhgp_url = 'https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0.2/protein_catalogue/uhgp-90.tar.gz'
        
        print('Downloading UHGP database.')
        download_with_wget(uhgp_url, uhgp_path)
        print('Finished.')

        with tarfile.open(uhgp_path, 'r:gz') as tar:
            tar.extractall(path=database_path)

        if os.path.exists(faa_file_path):
            shutil.move(faa_file_path, database_path)
        
        shutil.rmtree(extracted_dir)

        print(f'File {uhgp_path} downloaded and decompressed successfully')
    else:
        print(f'{faa_file_path} already exists.')

def download_human_PDB (database_path, cpus=None):
    """
    Downloads Human PDB structures.
    The PDB files are located in "databases/human_structures/PDB_files" folder.
    The list of PDB IDs is saved in "databases/human_structures/PDB_files/Human_PDB_ids.txt".
    The IDs that could not be downloaded are saved in "databases/human_structures/PDB_files/Failed_Human_PDB_ids.txt".

    :param database_path =  Path to the databases folder.
    :param cpus = Number of CPUs to use for downloading. Default is min(16, cpu_count()) to avoid issues on clusters.

    :return: all_pdb_ids = List with all PDB IDs.
    :return: failed_pdb = List with PDB IDs that failed to download.

    """
    
    # Set safe default for parallel workers
    if cpus is None:
        cpus = min(16, multiprocessing.cpu_count())
    print(f"Using {cpus} parallel workers for downloading structures")

    human_structures_pdb_path = os.path.join(database_path, 'human_structures', 'PDB_files')
    os.makedirs(human_structures_pdb_path, exist_ok=True)

    human_pdb_ids_path = os.path.join(human_structures_pdb_path, 'Human_PDB_ids.txt')
    human_ids_without_pdb_path = os.path.join(human_structures_pdb_path, 'Human_prots_without_PDB.txt')

    def download_pdb(pdb_id):
        """
        Download PDB structure. Returns PDB ID if failed.
        
        :param pdb_id: ID of PDB structure.
        
        :return: PDB ID if failed.
        """

        file_path_pdb = os.path.join(human_structures_pdb_path, f'PDB_{pdb_id}.pdb')
        file_path_cif = os.path.join(human_structures_pdb_path, f'PDB_{pdb_id}.cif')

        if not files.file_check(file_path_pdb) and not files.file_check(file_path_cif):
            pdb_res = structures.get_structure_PDB(human_structures_pdb_path, pdb_id)
            if not pdb_res:
                cif_res = structures.get_structure_CIF(human_structures_pdb_path, pdb_id)
                if not cif_res:
                    print(f'Failed to download PDB {pdb_id}.')
                    return pdb_id
                    
        else:
            print(f'PDB {pdb_id} already exists.')
        return None

    if not files.file_check(human_pdb_ids_path):

        human_uniprot_ids = structures.uniprot_proteome_ids('UP000005640')
        print('Number of Human Uniprot IDs:', len(human_uniprot_ids))

        print('----Mapping Human Uniprot IDs to PDB----')
        result_dict, ids_not_mapped= batch_uniprot_mapping('UniProtKB_AC-ID', 'PDB', human_uniprot_ids)

        all_pdb_ids = []
        for values in result_dict.values():
            all_pdb_ids.extend(values)

        all_pdb_ids = list(set(all_pdb_ids))

        # Save the list of PDB IDs to a text file
        files.list_to_file(human_pdb_ids_path, all_pdb_ids)      
        files.list_to_file(human_ids_without_pdb_path, ids_not_mapped)    
    else:
        all_pdb_ids = files.file_to_list(human_pdb_ids_path)
        all_pdb_ids = list(set(all_pdb_ids))

    print('Number of Human PDB structures:', len(all_pdb_ids))

    # Parallel download of PDB structures
    failed_pdb = []
    print('----Downloading Human PDB structures----')
    with ThreadPoolExecutor(max_workers=cpus) as executor:
        futures_pdb = {executor.submit(download_pdb, pdb_id): pdb_id for pdb_id in all_pdb_ids}
        for future in tqdm.tqdm(as_completed(futures_pdb), total=len(all_pdb_ids), desc="Downloading from PDB", unit="pdb"):
            result = future.result()
            if result:
                failed_pdb.append(result)
    print('Number of PDB structures that could not be downloaded:', len(failed_pdb))
    
    # Last try for failed PDB IDs
    print('----Trying to download failed PDB IDs----')
    final_failed_pdb = []
    if failed_pdb:
        for fail_id in tqdm.tqdm(failed_pdb, desc="Downloading failed PDB IDs", unit="pdb"):
            res = download_pdb(fail_id)
            if res:
                final_failed_pdb.append(res)
    
    print('----Download finished!----')

    fail_file_pdb = os.path.join(human_structures_pdb_path, 'Failed_Human_PDB_ids.txt')
    files.list_to_file(fail_file_pdb, final_failed_pdb)
    print('Number of PDB structures that could not be downloaded:', len(final_failed_pdb))
    print(f"The IDs that could not be downloaded are saved in {fail_file_pdb}")  

    return all_pdb_ids, final_failed_pdb


def download_human_AF (database_path):
    """
    Downloads Human AlphaFold structures.
    The PDB files are located in "databases/human_structures/AlphaFold_files" folder.
    The list of AlphaFold IDs is saved in "databases/human_structures/AlphaFold_files/Human_AF_ids.txt".

    :param database_path =  Path to the databases folder.

    :return: AF_models = List with AlphaFold IDs.

    """
    human_structures_AF_path = os.path.join(database_path, 'human_structures', 'AlphaFold_files')
    os.makedirs(human_structures_AF_path, exist_ok=True)

    af_ids_file = os.path.join(human_structures_AF_path, 'Human_AF_ids.txt')

    if not files.file_check(af_ids_file):

        human_AF_path = os.path.join(human_structures_AF_path, 'UP000005640_9606_HUMAN_v6.tar')

        if not os.path.exists(human_AF_path):       
            url_human_AF = 'https://ftp.ebi.ac.uk/pub/databases/alphafold/latest/UP000005640_9606_HUMAN_v6.tar'
            print('Downloading AlphaFold human database with progress bar.')
            if not download_with_wget(url_human_AF, human_AF_path):
                # No ID list is written, so the next run tries the archive again;
                # references fall back to per-protein AlphaFold downloads meanwhile.
                logging.warning('AlphaFold human archive could not be downloaded.')
                return []
            print('AlphaFold human database downloaded.')

        try:
            with tarfile.open(human_AF_path, 'r') as tar:
                tar.extractall(path=human_structures_AF_path)
        except Exception as e:
            logging.warning(f'Error decompressing AlphaFold files: {e}')
            os.remove(human_AF_path)
            return []

        AF_models = []

        for filename in os.listdir(human_structures_AF_path):
            file_path = os.path.join(human_structures_AF_path, filename)

            # Remove cif files
            if filename.endswith('.cif.gz'):
                os.remove(file_path)
            
            # Uncompress gz files
            elif filename.endswith('.pdb.gz'):
                with gzip.open(file_path, 'rb') as f_in:
                    pdb_filename = file_path[:-3]
                    with open(pdb_filename, 'wb') as f_out:
                        shutil.copyfileobj(f_in, f_out)
                    f_name = os.path.basename(pdb_filename)
                    AF_models.append(f_name)
                os.remove(file_path)

        files.list_to_file(af_ids_file, AF_models)

    else:
        AF_models = files.file_to_list(af_ids_file)
        print('AlphaFold human database already exists.')

    print('Number of AlphaFold structures:', len(AF_models))
    
    return AF_models


def find_latest_human_pdb_index(database_path):
    pattern = os.path.join(database_path, "human_pdb_index_all_*.csv")
    candidates = glob.glob(pattern)
    if not candidates:
        raise FileNotFoundError(
            f"No human PDB index found. Expected files like {pattern}"
        )
    return max(candidates, key=os.path.getmtime)


def parse_chain_ids(chain_str):
    if chain_str is None or (isinstance(chain_str, float) and pd.isna(chain_str)):
        return []
    return [c.strip() for c in str(chain_str).split(';') if c.strip()]
    

def download_human_sequences(database_path):
    """
    Downloads Human proteome form Uniprot (UP000005640). 
    The fasta file and annotations are located in "databases" folder.

    :param database_path =  Path to the databases folder.
    :return: download_status = True if download was successful, False otherwise.

    """
    download_status = False

    #Download fasta sequences
    humanprot_path = os.path.join(database_path, 'human_uniprot_UP000005640.faa')

    if not files.file_check(humanprot_path):
        
        try:
            url = 'https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=%28%28proteome%3AUP000005640%29%29'
            
            print('Downloading human proteome: fasta sequences.')
            download_with_wget(url, humanprot_path)
            print('Finished.')

            if files.file_check(humanprot_path):
                print(f'File {humanprot_path} downloaded successfully.')
                download_status = True
            else:
                print(f'Failed to download human fasta proteome from {url}.')
                print('Please check your internet connection or try to download it manually'
                    ' and place it in the databases folder.')
                download_status = False

        except Exception as e:
            print(f'Error downloading human proteome: {e}')
            download_status = False

    else:
        print(f'{humanprot_path} already exists.')
        download_status = True

    return download_status


def download_human_structures(database_path, cpus=None, index_csv=None):
    """
    Download representative human structures based on a precomputed index CSV.
    Uses only rows with is_reference == True and stores all structures in a single folder.

    :param database_path =  Path to the databases folder.
    :param cpus = Number of CPUs to use for downloading. Default is min(16, cpu_count()) to avoid issues on clusters.
    :param index_csv = Optional path to human_pdb_index_all_<release>.csv.
    """
    
    # Set safe default for parallel workers
    if cpus is None:
        cpus = min(16, multiprocessing.cpu_count())
    logging.info(f"Using {cpus} parallel workers for downloading structures")

    human_structures_path = os.path.join(database_path, 'human_structures')
    os.makedirs(human_structures_path, exist_ok=True)

    if index_csv is None:
        index_csv = find_latest_human_pdb_index(database_path)

    # Keep "NA" as string (valid chain name) instead of treating it as NaN
    df = pd.read_csv(index_csv, keep_default_na=False, na_values=['', '#N/A', '#N/A N/A', '#NA', '-1.#IND', '-1.#QNAN', '-NaN', '-nan', '1.#IND', '1.#QNAN', '<NA>', 'N/A', 'NULL', 'NaN', 'n/a', 'nan', 'null'])
    ref_mask = df.get("is_reference", False).astype(str).str.lower() == "true"
    ref_df = df[ref_mask].drop_duplicates(subset=["uniprot_id"])

    if ref_df.empty:
        raise ValueError(f"No reference structures found in {index_csv}.")

    logging.info(f"Using reference index: {index_csv}")
    logging.info(f"Number of reference structures: {len(ref_df)}")
    
    # Check if AlphaFold structures are needed and download them first
    has_af_structures = (ref_df.get("structure_type", "") == "AlphaFold").any()
    if has_af_structures:
        # download_human_AF reuses a completed extraction (its ID list), so a folder
        # left by an interrupted run is finished instead of being taken as complete.
        logging.info("Preparing AlphaFold structures (needed for some references)...")
        download_human_AF(database_path)

    def download_reference(row):
        uniprot_id = row.get("uniprot_id")
        struct_type = row.get("structure_type")
        struct_id = row.get("structure_id")
        chain_str = row.get("chain")

        if struct_type == "PDB":
            chain_ids = parse_chain_ids(chain_str)
            if not chain_ids:
                print(f"Missing chain for PDB {struct_id} ({uniprot_id}).")
                return None

            # Check if any chain ID is multi-character (will need CIF format output)
            has_multichar_chains = any(len(chain_id) > 1 for chain_id in chain_ids)
            file_ext = "cif" if has_multichar_chains else "pdb"
            
            chain_suffix = "_".join(chain_ids)
            output_file = os.path.join(human_structures_path, f"PDB_{uniprot_id}_{struct_id}_{chain_suffix}.{file_ext}")
            if files.file_check(output_file):
                return None

            pdb_path = os.path.join(human_structures_path, f"PDB_{struct_id}.pdb")
            cif_path = os.path.join(human_structures_path, f"PDB_{struct_id}.cif")

            # Check if any chain ID is multi-character (requires mmCIF format)
            has_multichar_chains = any(len(chain_id) > 1 for chain_id in chain_ids)
            
            if not files.file_check(pdb_path) and not files.file_check(cif_path):
                # Prefer CIF for multi-character chains
                if has_multichar_chains:
                    cif_res = structures.get_structure_CIF(human_structures_path, struct_id)
                    if not cif_res:
                        logging.warning(f"Failed to download CIF {struct_id} for {uniprot_id} (multi-char chains). Will try AlphaFold fallback.")
                        return uniprot_id  # Return uniprot_id for AlphaFold fallback
                else:
                    pdb_res = structures.get_structure_PDB(human_structures_path, struct_id)
                    if not pdb_res:
                        cif_res = structures.get_structure_CIF(human_structures_path, struct_id)
                        if not cif_res:
                            logging.warning(f"Failed to download PDB {struct_id} for {uniprot_id}. Will try AlphaFold fallback.")
                            return uniprot_id  # Return uniprot_id for AlphaFold fallback

            try:
                # Use CIF format for multi-character chains, or if only CIF is available
                if has_multichar_chains or (not files.file_check(pdb_path) and files.file_check(cif_path)):
                    if not files.file_check(cif_path):
                        # Need to download CIF if we only have PDB but need CIF
                        cif_res = structures.get_structure_CIF(human_structures_path, struct_id)
                        if not cif_res:
                            logging.warning(f"Failed to download CIF {struct_id} for {uniprot_id} (needed for multi-char chains). Will try AlphaFold fallback.")
                            return uniprot_id  # Return uniprot_id for AlphaFold fallback
                    structures.extract_chain_from_cif(cif_path, chain_ids, output_file)
                    # Remove original CIF file after successful extraction
                    if os.path.exists(cif_path):
                        os.remove(cif_path)
                elif files.file_check(pdb_path):
                    structures.extract_chain_from_pdb(pdb_path, chain_ids, output_file)
                    # Remove original PDB file after successful extraction
                    if os.path.exists(pdb_path):
                        os.remove(pdb_path)
            except Exception as e:
                logging.error(f"Failed to extract chain(s) {chain_ids} from PDB {struct_id} for {uniprot_id}: {e}. Will try AlphaFold fallback.")
                return uniprot_id  # Return uniprot_id for AlphaFold fallback

        elif struct_type == "AlphaFold":
            output_file = os.path.join(human_structures_path, f"AF_{uniprot_id}.pdb")
            if files.file_check(output_file):
                return None

            af_source_dir = os.path.join(human_structures_path, 'AlphaFold_files')
            
            # Try multiple filename patterns for AlphaFold structures
            af_pattern = os.path.join(af_source_dir, f"AF-{uniprot_id}-F1-model_*.pdb")
            af_matches = glob.glob(af_pattern)
            
            if not af_matches:
                af_pattern_second = os.path.join(af_source_dir, f"AF-{uniprot_id}*.pdb")
                af_matches = glob.glob(af_pattern_second)
            
            if not af_matches:
                af_alt = os.path.join(af_source_dir, f"AF_{uniprot_id}.pdb")
                if os.path.exists(af_alt):
                    af_matches = [af_alt]

            if af_matches:
                shutil.copyfile(af_matches[0], output_file)
                logging.debug(f"Copied AlphaFold structure for {uniprot_id}")
            else:
                # If not found in pre-downloaded files, structure is not available
                logging.warning(f"AlphaFold structure not found for {uniprot_id} in pre-downloaded files")
                return uniprot_id

        else:
            logging.warning(f"Unsupported structure type {struct_type} for {uniprot_id}.")
            return uniprot_id

        return None

    failed = []
    logging.info('----Downloading representative human structures----')
    with ThreadPoolExecutor(max_workers=cpus) as executor:
        futures = {executor.submit(download_reference, row): row for _, row in ref_df.iterrows()}
        for future in tqdm.tqdm(as_completed(futures), total=len(futures), desc="Downloading structures", unit="struct", 
                                 position=0, leave=True, ncols=80, bar_format='{l_bar}{bar}| {n_fmt}/{total_fmt} [{elapsed}<{remaining}]'):
            result = future.result()
            if result:
                failed.append(result)

    failed_file = os.path.join(human_structures_path, 'Failed_Human_ref_structures.txt')
    files.list_to_file(failed_file, failed)
    logging.info(f'Number of structures that could not be downloaded: {len(failed)}')
    logging.info(f"The failures are saved in {failed_file}")

    # Last attempt: Try downloading failed IDs from AlphaFold as a fallback
    if failed:
        logging.info('----Attempting to download failed structures from AlphaFold as fallback----')
        
        def download_af_fallback(uniprot_id):
            """Try downloading AlphaFold structure for failed ID using robust structures.get_structure_alphafold"""
            output_file = os.path.join(human_structures_path, f"AF_{uniprot_id}.pdb")
            
            # Skip if already exists
            if files.file_check(output_file):
                return None
            
            # Use the robust function from structures module (has retry logic, proper error handling, v6)
            result = structures.get_structure_alphafold(human_structures_path, uniprot_id)
            
            if result:
                logging.info(f"Successfully downloaded AlphaFold structure for {uniprot_id}")
                return None
            else:
                logging.debug(f"AlphaFold structure not available for {uniprot_id}")
                return uniprot_id
        
        final_failed = []
        with ThreadPoolExecutor(max_workers=cpus) as executor:
            futures = {executor.submit(download_af_fallback, uid): uid for uid in failed}
            for future in tqdm.tqdm(as_completed(futures), total=len(futures), 
                                   desc="Downloading from AlphaFold", unit="struct"):
                result = future.result()
                if result:
                    final_failed.append(result)
        
        # Update failed file with only the structures that couldn't be downloaded from AlphaFold either
        files.list_to_file(failed_file, final_failed)
        logging.info(f'After AlphaFold fallback: {len(final_failed)} structures still could not be downloaded')
        logging.info(f'Successfully recovered {len(failed) - len(final_failed)} structures from AlphaFold')

    # Regenerate the structure index file AFTER the fallback (to include AF-downloaded structures)
    downloaded_files_path = os.path.join(human_structures_path, 'human_structures.txt')
    all_structure_files = (
        glob.glob(os.path.join(human_structures_path, '*.pdb')) +
        glob.glob(os.path.join(human_structures_path, '*.cif'))
    )
    with open(downloaded_files_path, 'w') as f:
        for struct_file in tqdm.tqdm(all_structure_files, desc="Indexing structure files", unit="file"):
            f.write(f'{struct_file}\n')
    logging.info(f'List of downloaded files saved to {downloaded_files_path} ({len(all_structure_files)} total structures)')

    af_source_dir = os.path.join(human_structures_path, 'AlphaFold_files')
    if os.path.isdir(af_source_dir):
        shutil.rmtree(af_source_dir)
        logging.info(f'Removed AlphaFold cache folder {af_source_dir}')

    return True


def index_db_blast_human (database_path):

    """
    Makes a BLAST db for human proteome. 

    :param database_path =  Path to the databases folder.

    """

    #Human
    humanprot_path = os.path.join(database_path, 'human_uniprot_UP000005640.faa')
    humanprot_index_path = os.path.join(database_path, 'HUMAN_DB')

    try:
        programs.run_makeblastdb(
        input= humanprot_path,
        output= humanprot_index_path,
        title= 'HUMAN_DB',
        dbtype= 'prot',
        taxid=9606
        )
    except Exception as e:
        print('Error indexing Human database:', e)
        raise

def index_db_foldseek_human_structures (database_path, container_engine='docker'):

    """
    Makes a FOLDSEEK db for representative human structures. 

    :param database_path =  Path to the databases folder.
    :param container_engine: 'docker' or 'singularity'. Default is 'docker'.

    """

    human_structures_path = os.path.join(database_path, 'human_structures')
    representative_path = human_structures_path

    try:
        programs.run_foldseek_create_index_db(
            representative_path,
            'DB_human_reference',
            container_engine=container_engine,
        )
        print('Foldseek reference database created successfully.')
    except Exception as e:
        print('Error indexing human reference structures for Foldseek:', e)
        raise


def index_db_blast_microbiome_protein_catalogue (database_path):

    """
    Makes a BLAST db for gut microbiome protein catalogue. 

    :param database_path =  Path to the databases folder.

    """

    #Gut Microbiome
    microbiome_path = os.path.join(database_path, 'uhgp-90.faa')
    microbiome_index_path = os.path.join(database_path, 'MICROBIOME_DB')

    try:
        programs.run_makeblastdb(
        input= microbiome_path,
        output= microbiome_index_path,
        title= 'MICROBIOME_DB',
        dbtype= 'prot'
        )
    except Exception as e:
        print('Error indexing Microbiome database:', e)


def index_db_blast_microbiome_species_catalogue(
    database_path,
    catalogue_name="human-gut",
    specific_file=None,
):

    """
    Creates and verifies DIAMOND indexes for a microbiome species catalogue.

    :param database_path =  Path to the databases folder.
    :param catalogue_name: Name of a supported MGnify catalogue.
    :param specific_file =  Specific .faa file to index. If None, all .faa files in the
    species_catalogue folder will be indexed.

    """

    species_path = catalogue_species_path(
        database_path,
        catalogue_name,
    )
    if specific_file is None:
        prepare_microbiome_representative_taxonomy(database_path, catalogue_name)
        faa_files = sorted(
            glob.glob(os.path.join(species_path, "**", "*.faa"), recursive=True)
        )
        expected_species = get_catalogue(catalogue_name)["number_of_species"]
        if len(faa_files) != expected_species:
            raise RuntimeError(
                f"{catalogue_name} contains {len(faa_files)} representative FASTA "
                f"files; {expected_species} were expected."
            )
    else:
        faa_files = [specific_file]

    indexed = []
    already_indexed = []
    failed = []

    for faa_file in faa_files:
        if not files.file_check(faa_file):
            raise FileNotFoundError(f"File {faa_file} does not exist.")

        index_base = os.path.splitext(faa_file)[0] + "_DB"
        index_file = f"{index_base}.dmnd"
        if files.file_check(index_file):
            already_indexed.append(faa_file)
            continue

        last_error = None
        for attempt in range(1, 3):
            if os.path.exists(index_file):
                os.remove(index_file)
            try:
                programs.run_makediamonddb(
                    input=faa_file,
                    output=index_base,
                )
                if not files.file_check(index_file):
                    raise RuntimeError(
                        f"DIAMOND did not create a valid index at {index_file}."
                    )
                indexed.append(faa_file)
                last_error = None
                break
            except Exception as error:
                last_error = error
                if attempt == 1:
                    print(f"Warning: Retrying DIAMOND indexing for {faa_file}.")

        if last_error is not None:
            failed.append((faa_file, last_error))
            print(
                f"Error: DIAMOND indexing failed for {faa_file} after two "
                f"attempts: {last_error}"
            )

    print(
        f"{catalogue_name} indexing summary: {len(indexed)} created, "
        f"{len(already_indexed)} already present, {len(failed)} failed."
    )

    if failed:
        failed_files = ", ".join(path for path, _ in failed[:5])
        if len(failed) > 5:
            failed_files += f", and {len(failed) - 5} more"
        raise RuntimeError(
            f"Failed to index {len(failed)} {catalogue_name} representative "
            f"genomes after two attempts: {failed_files}."
        )

    return {
        "created": len(indexed),
        "already_present": len(already_indexed),
        "failed": 0,
    }

def index_db_blast_deg (database_path):

    """
    Makes a BLAST db for DEG. 

    :param database_path =  Path to the databases folder.

    """

    #DEG
    deg_path = os.path.join(database_path, 'DEG10.aa.faa')
    deg_index_path = os.path.join(database_path, 'DEG_DB')

    try:
        programs.run_makeblastdb(
        input= deg_path,
        output= deg_index_path,
        title= 'DEG_DB',
        dbtype= 'prot'
        )
    except Exception as e:
        print('Error indexing DEG database:', e)
        raise


def download_and_index_human_sequences(database_path):
    """
    Downloads Human proteome fasta sequences and indexes them.

    :param database_path =  Path to the 'databases' folder.

    """
    
    # Download and index Human proteome sequences
    print('----- 1. Downloading and indexing human sequences -----')
    
    humanprot_path = os.path.join(database_path, 'human_uniprot_UP000005640.faa')

    if not files.file_check(humanprot_path):
        if not download_human_sequences(database_path):
            raise RuntimeError('Human proteome download failed.')
        print('Human proteome downloaded')
        index_db_blast_human(database_path)
        print('Human blast db created')
    else:
        print('Human proteome already exists.')
        if not files.file_check(os.path.join(database_path, 'HUMAN_DB.phr')):
            print('Indexing human proteome')
            index_db_blast_human(database_path)
            print('Human blast db created')
        else:
            print('Human proteome already indexed')

    print('----- 1. Finished -----')

def download_and_index_human_structures(database_path, cpus=None, container_engine='docker'):
    """
    Downloads and indexes Human proteome structures.

    :param database_path =  Path to the 'databases' folder.
    :param cpus = Number of CPUs to use for downloading. Default is min(16, cpu_count()).
    :param container_engine = 'docker' or 'singularity'. Default is 'docker'.

    """
    
    # Download and index Human proteome structures
    print('----- 1. Downloading and indexing human structures -----')
    
    human_structures_path = os.path.join(database_path, 'human_structures')
    downloaded_files_path = os.path.join(human_structures_path, 'human_structures.txt')
    failed_file = os.path.join(human_structures_path, 'Failed_Human_ref_structures.txt')

    # Check if we need to download structures
    needs_download = False
    
    if not files.file_check(downloaded_files_path):
        # No index file exists, need to download everything
        needs_download = True
        print('No structure index found, will download structures.')
    elif os.path.exists(failed_file):
        # Check if there are failed structures that we should retry
        with open(failed_file, 'r') as f:
            failed_ids = [line.strip() for line in f if line.strip()]
        
        if failed_ids:
            print(f'Found {len(failed_ids)} failed structures from previous run, will retry.')
            needs_download = True
        else:
            print('All structures already downloaded successfully.')
    else:
        print('Structure index exists and no failed structures found.')
    
    if needs_download:
        download_human_structures(database_path, cpus=cpus)
        print('Human structures downloaded')
        index_db_foldseek_human_structures(database_path, container_engine=container_engine)
        print('Human foldseek db created')
        print('Human structures downloaded and indexed')
    else:
        print('Human structures already exist.')

        # Check for DB in correct location (DB_foldseek subdirectory)
        human_ref_db = os.path.join(human_structures_path, 'DB_foldseek', 'DB_human_reference')

        if not os.path.exists(human_ref_db):
            print('Indexing human structures for Foldseek')
            index_db_foldseek_human_structures(database_path, container_engine=container_engine)
            print('Human foldseek db created')
        else:
            print('Human foldseek db already created')

    print('----- 1. Finished -----')

def download_and_index_microbiome(database_path, catalogue_names=None, download_workers=4):
    """
    Downloads and indexes Microbiome database.

    :param database_path =  Path to the 'databases' folder.
    """

    print('----- 2. Downloading and indexing microbiome databases -----')
    catalogue_names = catalogue_names or ["human-gut"]

    for catalogue_name in catalogue_names:
        get_catalogue(catalogue_name)
        print(f"----- Microbiome catalogue: {catalogue_name} -----")
        species_path = catalogue_species_path(
            database_path,
            catalogue_name,
        )
        check_file = os.path.join(species_path, 'download_check.txt')

        if not files.file_check(check_file):
            download_microbiome_species_catalogue(database_path, catalogue_name, download_workers=download_workers)
        else:
            with open(check_file) as check_handle:
                content = check_handle.read()
            if "List of missing files:" in content:
                print(f"Some files are missing from {catalogue_name}; retrying.")
                download_microbiome_species_catalogue(database_path, catalogue_name, download_workers=download_workers)

        index_db_blast_microbiome_species_catalogue(
            database_path,
            catalogue_name,
        )

        print(f"{catalogue_name} downloaded and indexed")

    print('----- 2. Finished -----')

def check_microbiome_species_catalogue_downloaded(
    database_path,
    catalogue_name="human-gut",
):
    """
    Check if all species in the microbiome species catalogue have been indexed.
    
    :param database_path =  Path to the 'databases' folder.
    """

    species_path = catalogue_species_path(
        database_path,
        catalogue_name,
    )
    required_extensions = {".dmnd"}

    check = []
    
    for root, dirs, allfiles in os.walk(species_path):
        if root == species_path:
            continue

        files_set = set(os.path.splitext(f)[1] for f in allfiles)

        if required_extensions.issubset(files_set):
            continue

        faa_files = [f for f in allfiles if f.endswith(".faa")]

        if not faa_files:
            print(f"⚠️ No .faa or index files found in {root}")
        else:
            faa_path = os.path.join(root, faa_files[0])
            check.append(faa_path)
            print(f"❌ No diamond blast index files in {root} for {faa_path}")
    
    return check


def download_and_index_deg(database_path):
    """
    Downloads and indexes DEG database.

    :param database_path =  Path to the 'databases' folder.

    """

    # Download and index DEG database
    print('----- 3. Downloading and indexing DEG database -----')
    if not files.file_check(os.path.join(database_path, 'DEG10.aa.faa')):
        download_status = download_DEG (database_path)
        if download_status:
            index_db_blast_deg (database_path)
            print('DEG database downloaded and indexed')
        else:
            raise RuntimeError('Failed to download DEG database.')
    else:
        print('DEG database already exists.')
        if not files.file_check(os.path.join(database_path, 'DEG_DB.phr')):
            print('Indexing DEG database')
            index_db_blast_deg (database_path)
            print('DEG database indexed')
        else:
            print('DEG database already indexed')
    print('----- 3. Finished -----')



# Official sources. ChEMBL is pinned to a release after resolving latest.
CHEMBL_DOWNLOAD_ROOT = "https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/"
BINDINGDB_DOWNLOAD_ROOT = "https://www.bindingdb.org/rwd/bind/"


def _file_sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _download_ligand_file(url, destination, expected_sha256=None):
    """Resume interrupted downloads; never expose a partial file as complete."""
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.is_file():
        if expected_sha256 and _file_sha256(destination) != expected_sha256:
            raise ValueError(f"Checksum mismatch for existing file: {destination}")
        return destination
    partial = destination.with_name(destination.name + ".part")
    # aria2 is optional: parallel ranges speed up the multi-GB official dumps.
    accelerator = Path(sys.prefix) / "bin" / "aria2c"
    aria2 = str(accelerator) if accelerator.is_file() else None
    if aria2 and destination.name.endswith((".tar.gz", ".zip")):
        subprocess.run([
            aria2, "--continue=true", "--allow-overwrite=true", "--auto-file-renaming=false",
            "--file-allocation=none", "--max-connection-per-server=8", "--split=8",
            "--min-split-size=16M", "--max-tries=3", "--retry-wait=5",
            "--summary-interval=30", "--console-log-level=warn", "--enable-color=false",
            "--show-console-readout=false",
            "--dir=" + str(partial.parent.resolve()), "--out=" + partial.name, url,
        ], check=True)
        if expected_sha256 and _file_sha256(partial) != expected_sha256:
            partial.unlink()
            raise ValueError(f"SHA256 mismatch: {destination.name}")
        partial.replace(destination)
        return destination
    if partial.with_name(partial.name + ".aria2").exists():
        raise RuntimeError("This partial download requires aria2c to resume safely")
    for attempt in range(3):
        try:
            offset = partial.stat().st_size if partial.exists() else 0
            headers = {"Range": f"bytes={offset}-"} if offset else {}
            with requests.get(url, headers=headers, stream=True, timeout=(30, 120)) as response:
                response.raise_for_status()
                if response.status_code == 206:
                    content_range = response.headers.get("Content-Range", "")
                    if not content_range.startswith(f"bytes {offset}-"):
                        raise ValueError(f"Invalid Content-Range: {content_range}")
                else:
                    offset = 0
                length = response.headers.get("Content-Length")
                total = offset + int(length) if length else None
                with open(partial, "ab" if offset else "wb") as output:
                    with tqdm.tqdm(total=total, initial=offset, unit="B", unit_scale=True,
                                   desc=destination.name, mininterval=10) as progress:
                        for chunk in response.iter_content(chunk_size=1024 * 1024):
                            if chunk:
                                output.write(chunk)
                                progress.update(len(chunk))
                if total is not None and partial.stat().st_size != total:
                    raise IOError(f"Incomplete download: {partial}")
            if expected_sha256 and _file_sha256(partial) != expected_sha256:
                partial.unlink()
                raise ValueError(f"SHA256 mismatch: {destination.name}")
            partial.replace(destination)
            return destination
        except (requests.RequestException, OSError, ValueError):
            if attempt == 2:
                raise
            logging.warning("Download attempt %s failed for %s; retrying", attempt + 1, url)
            time.sleep(2 ** attempt)


def _extract_ligand_archive(archive, output_dir):
    """Extract regular files only; reject traversal, links and special entries."""
    output_dir = Path(output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    extracted = []

    def copy_member(name, size, source):
        target = (output_dir / name).resolve()
        if not target.is_relative_to(output_dir):
            raise ValueError(f"Unsafe archive member: {name}")
        target.parent.mkdir(parents=True, exist_ok=True)
        if not target.is_file() or target.stat().st_size != size:
            partial = target.with_name(target.name + ".part")
            with source() as incoming, open(partial, "wb") as outgoing:
                shutil.copyfileobj(incoming, outgoing, 8 * 1024 * 1024)
            if partial.stat().st_size != size:
                raise IOError(f"Incomplete extraction: {name}")
            partial.replace(target)
        extracted.append(target)

    if zipfile.is_zipfile(archive):
        with zipfile.ZipFile(archive) as bundle:
            for member in bundle.infolist():
                if member.is_dir():
                    continue
                if (member.external_attr >> 16) & 0o170000 == 0o120000:
                    raise ValueError(f"Archive contains a symlink: {member.filename}")
                copy_member(member.filename, member.file_size, lambda m=member: bundle.open(m))
    else:
        with tarfile.open(archive, "r:gz") as bundle:
            for member in bundle:
                if member.isdir():
                    continue
                if not member.isfile():
                    raise ValueError(f"Non-regular archive member: {member.name}")
                copy_member(member.name, member.size, lambda m=member: bundle.extractfile(m))
    return extracted


def _write_ligand_metadata(folder, metadata):
    destination = Path(folder) / "metadata.json"
    partial = destination.with_suffix(".json.part")
    partial.write_text(json.dumps(metadata, indent=2) + "\n")
    partial.replace(destination)


def download_chembl(database_path):
    """Download and unpack the current official ChEMBL SQLite release."""
    latest = CHEMBL_DOWNLOAD_ROOT + "latest/"
    response = requests.get(latest, timeout=(30, 120))
    response.raise_for_status()
    versions = re.findall(r'href="chembl_(\d+)_sqlite\.tar\.gz"', response.text)
    if not versions:
        raise ValueError("No SQLite release found in the official ChEMBL directory")
    version = str(max(map(int, versions)))
    root = CHEMBL_DOWNLOAD_ROOT + f"releases/chembl_{version}/"
    folder = Path(database_path).expanduser().resolve() / "chembl" / f"chembl_{version}"
    archive_name = f"chembl_{version}_sqlite.tar.gz"
    checksum_file = _download_ligand_file(root + "checksums.txt", folder / "checksums.txt")
    checksums = dict((parts[1].lstrip("*"), parts[0]) for line in checksum_file.read_text().splitlines()
                     if len(parts := line.split()) == 2)
    expected = checksums.get(archive_name)
    if not expected or not re.fullmatch(r"[a-fA-F0-9]{64}", expected):
        raise ValueError(f"Missing official SHA256 for {archive_name}")
    archive = _download_ligand_file(root + archive_name, folder / archive_name, expected)
    extracted = _extract_ligand_archive(archive, folder)
    databases = [path for path in extracted if path.suffix in (".db", ".sqlite", ".sqlite3")]
    if len(databases) != 1:
        raise ValueError(f"Expected one ChEMBL SQLite database, found {len(databases)}")
    db = databases[0]
    connection = sqlite3.connect(db.as_uri() + "?mode=ro", uri=True)
    try:
        tables = [row[0] for row in connection.execute("SELECT name FROM sqlite_master WHERE type='table'")]
        required = {"activities", "assays", "target_dictionary", "target_components",
                    "component_sequences", "molecule_dictionary", "molecule_hierarchy", "compound_structures"}
        if not required.issubset(tables):
            raise ValueError(f"ChEMBL missing tables: {required - set(tables)}")
        schema = {name: [dict(zip(("cid", "name", "type", "notnull", "default", "pk"), row))
                         for row in connection.execute('PRAGMA table_info("' + name.replace('"', '""') + '")')]
                  for name in tables}
        release_info = connection.execute("SELECT * FROM version").fetchall() if "version" in tables else []
    finally:
        connection.close()
    (folder / "schema.json").write_text(json.dumps(schema, indent=2) + "\n")
    for name in ("LICENSE", "REQUIRED.ATTRIBUTION", "README"):
        _download_ligand_file(root + name, folder / name)
    _write_ligand_metadata(folder, {
        "source": "ChEMBL", "version": version, "format": "sqlite", "status": "ready",
        "source_url": root + archive_name, "archive": archive.name, "sha256": expected,
        "checksum_verified": True, "database": str(db.relative_to(folder)),
        "schema": "schema.json", "release_info": release_info,
        "prepared_at": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    })
    logging.info("ChEMBL %s ready: %s (%s tables)", version, db, len(tables))
    return db


def download_bindingdb(database_path):
    """Download and unpack the current monthly BindingDB MySQL dump."""
    version = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m")
    name = f"BDB-mySQL_All_{version}_dmp.zip"
    url = BINDINGDB_DOWNLOAD_ROOT + name
    folder = Path(database_path).expanduser().resolve() / "bindingdb" / version
    archive = _download_ligand_file(url, folder / name)
    if not zipfile.is_zipfile(archive):
        raise ValueError(f"BindingDB response is not a ZIP archive: {archive}")
    extracted = _extract_ligand_archive(archive, folder)
    sql_files = [path for path in extracted if path.suffix.lower() in (".sql", ".dmp")]
    if not sql_files:
        raise ValueError("BindingDB archive has no SQL files")
    schema = {}
    for sql_file in sql_files:
        current_table = None
        with open(sql_file, encoding="utf-8") as handle:
            for line in handle:
                match = re.match(r"CREATE TABLE `([^`]+)` \(", line)
                if match:
                    current_table = match.group(1)
                    schema[current_table] = [line.rstrip()]
                elif current_table:
                    schema[current_table].append(line.rstrip())
                    if line.startswith(")"):
                        current_table = None
    if not schema:
        raise ValueError("BindingDB dump has no CREATE TABLE definitions")
    (folder / "schema.json").write_text(json.dumps(schema, indent=2) + "\n")
    _write_ligand_metadata(folder, {
        "source": "BindingDB", "version": version, "format": "mysql_dump",
        "status": "extracted", "source_url": url, "archive": name,
        "sha256": _file_sha256(archive), "checksum_verified": False,
        "checksum_note": "Local SHA256; ZIP CRC checked during extraction. No upstream SHA256 supplied.",
        "sql_files": [str(path.relative_to(folder)) for path in sql_files],
        "schema": "schema.json", "tables": sorted(schema),
        "usage": "Native MySQL SQL dump; import instructions in INSTALL_mysql. Not a SQLite database.",
        "prepared_at": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    })
    logging.info("BindingDB %s extracted: %s SQL files in %s", version, len(sql_files), folder)
    return sql_files


def download_ncbi_taxonomy(database_path):
    """Prepare the official taxonomy locally; no TaxonKit dependency required."""
    root = Path(database_path) / 'ncbi_taxonomy'
    root.mkdir(parents=True, exist_ok=True)
    url = 'https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz'
    response = requests.get(url + '.md5', timeout=(30, 120))
    response.raise_for_status()
    checksum = response.text.split()[0].lower()
    if not re.fullmatch(r'[0-9a-f]{32}', checksum):
        raise ValueError('Invalid NCBI taxonomy checksum')
    archive = root / 'taxdump.tar.gz'

    def archive_md5():
        digest = hashlib.md5()
        with archive.open('rb') as handle:
            for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
                digest.update(block)
        return digest.hexdigest()

    # NCBI republishes taxdump often: an archive from an earlier run is stale,
    # not corrupt, so it is downloaded again once before giving up.
    had_archive = archive.is_file()
    _download_ligand_file(url, archive)
    if archive_md5() != checksum and had_archive:
        logging.info('NCBI taxonomy archive is outdated; downloading the current release')
        archive.unlink()
        _download_ligand_file(url, archive)
        # Extraction keeps files of the same size; drop the old release's tables.
        for old_dump in root.glob('*.dmp'):
            old_dump.unlink()
    if archive_md5() != checksum:
        archive.unlink()
        raise ValueError('NCBI taxonomy checksum mismatch; the archive was removed, retry the download')
    _extract_ligand_archive(archive, root)
    for name in ('nodes.dmp', 'names.dmp', 'merged.dmp', 'delnodes.dmp'):
        if not (root / name).is_file():
            raise ValueError(f'Incomplete NCBI taxonomy: missing {name}')
    _write_ligand_metadata(root, {'source': 'NCBI Taxonomy', 'status': 'ready',
                                'url': url, 'md5': checksum,
                                'prepared_at': datetime.datetime.now(datetime.timezone.utc).isoformat()})
    return root


def main_download(
    database_path,
    selected_databases,
    cpus=None,
    container_engine='docker',
    microbiome_catalogues=None,
    download_workers=4,
):
    """Main download function"""

    print(f"📥 Downloading databases: {', '.join(selected_databases)}")
    print(f"🐳 Container engine: {container_engine}")
    
    if not os.path.exists(database_path):
        os.makedirs(database_path)
    
    success_count = 0
    failed_databases = []
    selected_databases = [name for selected in selected_databases
                          for name in (("chembl", "bindingdb", "taxonomy") if selected == "ligands" else (selected,))]
    for db_name in selected_databases:
        try:
            print(f"\n{'='*20} {db_name.upper()} {'='*20}")
            
            if db_name == 'human-sequences':
                download_and_index_human_sequences(database_path)
                success_count += 1
            
            elif db_name == 'human-structures':
                download_and_index_human_structures(database_path, cpus=cpus, container_engine=container_engine)
                success_count += 1

            elif db_name == 'microbiome':
                download_and_index_microbiome(
                    database_path,
                    microbiome_catalogues,
                    download_workers=download_workers,
                )
                success_count += 1
                    
            elif db_name == 'taxonomy':
                download_ncbi_taxonomy(database_path)
                success_count += 1

            elif db_name == 'chembl':
                download_chembl(database_path)
                success_count += 1

            elif db_name == 'bindingdb':
                download_bindingdb(database_path)
                success_count += 1

            elif db_name == 'deg':
                download_and_index_deg(database_path)
                success_count += 1
                    
        except Exception as e:
            print(f"❌ Failed to download {db_name}: {e}")
            failed_databases.append(db_name)
    
    print(f"\n🎯 Summary: {success_count}/{len(selected_databases)} databases completed successfully")
    if failed_databases:
        raise RuntimeError(
            "Database preparation failed for: "
            + ", ".join(failed_databases)
        )


if __name__ == '__main__':
    # Set up logging to both file and console
    logs_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'log_databases')
    os.makedirs(logs_dir, exist_ok=True)
    
    log_file = os.path.join(logs_dir, f'databases_{datetime.datetime.now().strftime("%Y%m%d_%H%M%S")}.log')
    
    logging.basicConfig(
        level=logging.INFO, 
        format='%(asctime)s - %(levelname)s: %(message)s',
        handlers=[
            logging.StreamHandler(),  # Console output
            logging.FileHandler(log_file, mode='w')  # File output
        ]
    )
    
    logging.info(f"Log file created: {log_file}")
    
    default_base_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'databases')

    parser = argparse.ArgumentParser(
        description="FastTarget Database Management",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
        Examples:
        python databases.py --download all          # Download all databases
        python databases.py --download human-sequences --database-path /home/fasttarget/databases   # Download only human sequences
        python databases.py --download human-structures  # Download only human structures (needed for foldseek)
        python databases.py --download microbiome --microbiome-catalogues human-gut marine
        python databases.py --download deg            # Download DEG database
        python databases.py --download ligands        # Download ChEMBL SQLite and BindingDB SQL
        python databases.py --download chembl         # Download only ChEMBL
        python databases.py --download bindingdb      # Download only BindingDB
                """
        )
    
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--download', choices=['human-sequences', 'human-structures', 'microbiome', 'deg', 'chembl', 'bindingdb', 'taxonomy', 'ligands', 'all'],
                      help="Download specified database(s)")
    parser.add_argument('--database-path', type=str, default=default_base_path,
                       help="Path to the database folder (default: ./databases)")
    parser.add_argument('--cpus', type=int, default=None,
                       help="Number of parallel workers for downloads (default: min(16, cpu_count()) - safe for clusters)")
    parser.add_argument('--container-engine', type=str, choices=['docker', 'singularity'], default='docker',
                       help="Container engine to use for Foldseek (default: docker)")
    parser.add_argument(
        '--microbiome-catalogues',
        nargs='+',
        choices=sorted(MGNIFY_CATALOGUES),
        default=['human-gut'],
        help="MGnify catalogues to download with --download microbiome (default: human-gut)",
    )
    parser.add_argument('--download-workers', type=int, default=4,
                        help="Parallel file downloads for MGnify species catalogues (default: 4)")

    args = parser.parse_args()
    
    database_path = args.database_path
    print(f"Using database path: {database_path}")

    # Determine databases to process
    if hasattr(args, 'download') and args.download:
        databases_to_process = ['human-sequences', 'human-structures', 'microbiome', 'deg', 'chembl', 'bindingdb', 'taxonomy'] if args.download == 'all' else [args.download]
        main_download(
            database_path,
            databases_to_process,
            cpus=args.cpus,
            container_engine=args.container_engine,
            microbiome_catalogues=args.microbiome_catalogues,
            download_workers=args.download_workers,
        )
