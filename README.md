
# **FastTarget Setup Instructions**

## 🚀 Quick Start

**Want to get started quickly?** Follow these minimal steps:

1. **Clone and setup environment:**
   ```bash
   git clone https://github.com/mcpalumbo/fasttarget.git
   cd fasttarget
   conda env create -f requirements.yml
   conda activate fasttarget
   bash setup_docker.sh  # or setup_containers.sh for apptainer/singularity
   ```

2. **Download databases:**

   **[Download pre-built databases here](LINK_TO_PREBUILT_DATABASES)**

   Simply extract the downloaded file into your `fasttarget/` directory.
   Or download with: 

   ```bash
   python databases.py --download all # or the database of choice
   ```
   *Note: This downloads ~30GB of data and may take time.*

3. **Prepare your config file:**
   - Copy `config.yml` and edit the essential fields:
     - `organism.name` (e.g., `PAO1`)
     - `organism.tax_id` (e.g., `287` for *P. aeruginosa*)
     - `organism.strain_taxid` (e.g., `208964`)
     - `organism.gbk_file` (path to your GenBank file)
     - Enable/disable modules as needed

4. **Run the pipeline:**
   ```bash
   python fasttarget.py --config_file your_config.yml
   ```

5. **Results:**
   - Find your results in `organism/your_organism_name/your_organism_name_results_DATE/`
   - Main output: `your_organism_name_results_table.tsv`

📖 **Need more details?** Continue reading the comprehensive documentation below.

> **Note:** Resource usage varies with organism size and enabled modules. The heaviest steps are typically colabfold, offtarget.foldseek_human, and offtarget.microbiome (large databases and long runtimes). Core-genome conservation (core) can also become one of the heaviest steps when many genomes are pulled for your taxon; the number of genomes depends on how many assemblies are deposited in NCBI. In practice, FastTarget runs on a mid-range workstation (e.g., Ryzen 5 with 32 GB RAM); very old or low-memory machines may struggle with heavy modules.

---

## Table of Contents

- [Overview](#overview)
- [Detailed Setup Instructions](#detailed-setup-instructions)
  - [Conda Environment Setup](#conda-environment-setup)
  - [Container Images](#container-images)
  - [ColabFold Installation (Optional)](#colabfold-installation-optional)
- [Databases Setup](#databases-setup)
- [Test Case](#test-case)
- [Configuration File Guide](#editing-the-configyml-file)
- [Running FastTarget](#running-the-fasttarget-pipeline)
- [Output Reference](#understanding-output-columns)
- [Running with Nextflow (HPC)](#running-nextflow)
- [Troubleshooting](#troubleshooting-and-tips)
- [Key Files and Components](#key-files-and-components)

---

## Overview


**FastTarget** is a modular pipeline to prioritize bacterial drug targets, combining:
- **Metabolic network analysis** (*Pathway Tools* or *SBML + MetaGraphTools*)
- **Structural analysis** (*UniProt mapping*, *PDB/AlphaFold* download, pocket detection)
- **Core-genome conservation** (*Roary* / *CoreCruncher*)
- **Offtarget screening** (*human proteome*, *gut microbiome*, *Foldseek*)
- **Essentiality checks** (*DEG*)
- **Localization** (*PSORTb*)
- **User metadata merging** and final results export

### Execution Modes

FastTarget can be executed in two alternative ways:

**1. Standalone (local execution)**
   - Python driver: `fasttarget.py`
   - Runs the entire pipeline from the command line on a local machine
   - **Recommended if you:**
      - Want to test the pipeline
      - Are working with small datasets
      - Are running FastTarget on a personal computer or single server

**2. HPC / Cluster execution**
   - Nextflow workflow: `nextflow/main.nf`
   - Designed for high-performance computing (HPC) environments
   - **Recommended if you:**
      - Run large datasets
      - Use an HPC cluster
      - Need parallel execution for speed and scalability

> Both execution modes use the same analysis code and configuration file format: `config.yml`

---

## Detailed Setup Instructions

Dependencies are split between the conda environment and containers. The conda environment provides Python and core libraries; external bioinformatics tools are executed via Docker/Singularity containers unless explicitly noted (e.g., ColabFold).

### Conda Environment Setup

To set up the conda environment for this project, follow these steps:

1. **Create the conda environment:**
   ```bash
   conda env create -f requirements.yml
   ```

2. **Activate the conda environment:**
   ```bash
   conda activate fasttarget
   ```

### Container Images

This project requires the use of **container images** to run specific bioinformatics tools.

- For **standalone** use: available with **Docker** or **Singularity**.
- For **Nextflow**: the same, set by `container_engine` in the YAML (the Nextflow steps start the containers as the standalone pipeline does).

Pull container images using the provided scripts:

```bash
# Docker images
bash setup_docker.sh

# Singularity images (if preferred or Nextflow)
bash setup_containers.sh
```

> **Note:** This pipeline is designed to run Docker commands without `sudo`.

To set up Docker so that `sudo` is not required, follow these steps:

1. **Create the Docker group** (if it doesn't already exist):
   ```bash
   sudo groupadd docker
   ```
2. **Add your user to the Docker group** (replace `your-username`):
   ```bash
   sudo usermod -aG docker your-username
   ```
3. **Log out and log back in** for the changes to take effect.

After completing these steps, you will be able to run Docker commands without needing to prepend `sudo`.

> ⚠️ **Warning:**
> If you have Docker Desktop installed, this solution may not work and could result in errors. Certain configurations with Docker Desktop can lead to issues.

### ColabFold Installation (Optional)

**ColabFold is not automatically installed** by this pipeline. Unlike other bioinformatics tools that run through containers or are included in the fasttarget conda environment, ColabFold must be **manually installed** if you want to use AI-based structure prediction.

**When do you need ColabFold?**
- Only if you plan to use `colabfold.enabled: True` in your `config.yml`
- For generating AlphaFold2 models of proteins without available structures

**Installation steps:**

1. Follow the official ColabFold installation instructions: [https://github.com/sokrypton/ColabFold](https://github.com/sokrypton/ColabFold)

2. Verify that `colabfold_batch` is accessible in your PATH:
   ```bash
   which colabfold_batch
   ```
   
   This command should return the path to the ColabFold executable. If it doesn't, you need to add ColabFold to your PATH or the pipeline will fail when trying to run structure prediction.

> 💡 **Tip:** If you don't need structure prediction or already have sufficient structures from PDB/AlphaFold databases, you can skip ColabFold installation entirely and set `colabfold.enabled: False` in your config.


## Databases Setup


> **IMPORTANT:** You must have the required databases **BEFORE** running the FastTarget pipeline. The databases are not automatically downloaded during pipeline execution.

### Two Ways to Get the Databases

You have **two options** to obtain the necessary databases:

#### **Option 1: Download Pre-built Databases (Fastest)**

If you want to **save time** and get started quickly, you can download a ready-to-use database package:

📦 **[Download pre-built databases here](LINK_TO_PREBUILT_DATABASES)**

Simply extract the downloaded file into your `fasttarget/` directory. This package includes:
- Human proteome (UP000005640) - sequences and structures
- DEG database (essential genes)
- UHGP microbiome catalog

> **Note:** This option gives you a stable, tested version of all databases. However, these databases may not reflect the very latest updates from UniProt or other sources. If you download Option 1 you can ignore Option 2, and jump to the following section.

#### **Option 2: Download/Update Databases with Python Script (Latest Version)**

If you want the **most up-to-date** versions of the databases, use the `databases.py` script:

> **Download all databases (recommended):**
```bash
python databases.py --download all
```

> **Download individual databases:**
```bash
# Only human proteome sequences (FASTA)
python databases.py --download human-sequences

# Only human structures (PDB/AlphaFold - needed for Foldseek)
python databases.py --download human-structures

# Human gut catalogue (default)
python databases.py --download microbiome

# Any supported combination
python databases.py --download microbiome \
  --microbiome-catalogues human-gut human-oral marine

# Only DEG database
python databases.py --download deg
```

> **Optional parameters:**
```bash
# Specify custom database location
python databases.py --download all --database-path /path/to/databases

# Control number of parallel downloads
python databases.py --download all --cpus 8
```

### Required Databases


This repository uses several key databases for analysis:

1. **Human Proteome from UniProt (UP000005640):**
   - The complete *Homo sapiens* proteome including all annotated proteins.
   - Human PDB or AlphaFold structures for use with Foldseek.
   - **Note:** Requires over **20GB** of storage space.

2. **Database of Essential Genes (DEG):**
   - Contains essential bacterial genes from [DEG](http://origin.tubic.org/deg/public/index.php/download).
   - **Size:** ~500MB.

3. **MGnify microbiome species catalogues:**
   - Supported catalogues: `human-gut`, `human-oral`, `human-skin`, `human-vaginal`, `marine`, `soil`, `barley-rhizosphere`, `maize-rhizosphere`, and `tomato-rhizosphere`.
   - Each selected catalogue stores and indexes its representative genomes independently.
   - Database size depends on the selected catalogues; environmental catalogues can be substantially larger than `human-gut`.

| Catalogue | Species representatives |
|---|---:|
| `human-gut` | 4,744 |
| `human-oral` | 452 |
| `human-skin` | 579 |
| `human-vaginal` | 280 |
| `marine` | 13,223 |
| `soil` | 19,472 |
| `barley-rhizosphere` | 86 |
| `maize-rhizosphere` | 336 |
| `tomato-rhizosphere` | 579 |

> **Storage:** Requirements depend on the selected catalogues. `marine` and `soil` require substantially more space than the default `human-gut` catalogue.

**Which databases do you need?**
- For **human offtarget analysis** (BLASTp) → download `human-sequences`
- For **microbiome offtarget analysis** → download `microbiome`
- For **DEG essentiality analysis** → download `deg`
- For **Foldseek structural comparison** against human → download `human-structures`

### About the Human PDB/AlphaFold Index

The repository includes a **pre-calculated CSV file** (`databases/human_pdb_index_all_2026_01.csv`) that maps human proteins to their PDB and AlphaFold structures according to Uniprot 2026-01 release. This file is ready to use and works with the pre-built databases.

You only need to rebuild the index if you want the **latest UniProt release** before downloading with `databases.py --download human-structures` 

**How to rebuild the index:**

```bash
python ftscripts/build_human_pdb_index.py
```

This script will:
1. Query UniProt for the latest human protein entries
2. Fetch PDB and AlphaFold structure information
3. Generate a new CSV index file in `databases/`

> ⏱️ **Note:** Building the index can take several hours depending on your internet connection and UniProt server response times. Only run this if you need the absolute latest structure mappings.

## Test Case

> ### 🧪 **Test Case**

To test the pipeline, we provide only 20 proteins from the small genome of *Mycoplasma pneumoniae*.
This dataset includes the GenBank (GBK) file and the SBML file for metabolism analysis. 
You can find the test dataset in the `organism/test` folder.

> **Note:** The test suite requires the databases to be downloaded first. Make sure to run `python databases.py --download all` before testing. If you want to test the pipeline without downloading large databases, you can disable database-dependent modules in your `config_test.yml`, and only test the modules you are interested in.

**1. Run the pipeline with the test dataset:**
```bash
python fasttarget.py --config_file config_test.yml
```

**2. Validate the test output:**
After running the test, you can validate the results using:
```bash
python validate_test.py --test_dir organism/test
```

## Editing the `config.yml` File


The `config.yml` file is the **central configuration file** for this repository. It allows you to specify various settings related to your organism, CPU usage, structural data, metabolism, core genome analysis, offtarget analysis, DEG (Database of Essential Genes) analysis, localization, and metadata. Follow these steps to correctly fill out this file:

1. **Organism Information:**
   - `organism.name`: Enter a short alias/name for your genome without spaces or symbols. Example: `PAO1`.
   - `organism.tax_id`: Fill in the NCBI Taxonomy ID of your organism's species. Example: `287` for *Pseudomonas aeruginosa*. This is used to obtain the genomes for calculating the core genome.
   - `organism.strain_taxid`: Fill in the NCBI Taxonomy ID of the specific strain. Example: `208964` for *Pseudomonas aeruginosa* PAO1. This is used for structure analysis to map strain-specific proteins.
   - `organism.gbk_file`: Provide the path to the GenBank (GBK) file of your genome.

2. **CPU Usage Preferences:**
   - `cpus`: Specify the number of CPUs to be used for running this pipeline. Use `null` for auto-detection, or specify a number (e.g., `4`, `8`, `16`).

3. **Container Engine:**
   - `container_engine`: Choose `docker`, `singularity`, or `apptainer` for running containerized tools. Make sure to run the appropriate setup script (`setup_docker.sh` or `setup_containers.sh`) before using.

4. **Structures:**
   - `structures.enabled`: Set to `True` if structural data is to be used; otherwise, set to `False`.
   - `structures.pocket_full_mode`: Set to `True` to find pockets in all structures for each protein (not only the best one). Note: This significantly increases runtime and resource usage.
   - `structures.uniparc_fallback`: Set to `True` to resolve genes that BLAST could not map by looking them up in UniParc by sequence checksum, accepting an AlphaFold DB model only when its sequence is identical to your protein. Useful for under-studied organisms whose UniProt entries have been pruned as "not part of a reference proteome". Requires internet access.

   > `structures.proteome_uniprot` is no longer used. Structure mapping is driven by `organism.tax_id` and `organism.strain_taxid`. The key is still accepted in existing config files and ignored.

   **Understanding Reference Structure:**
   
   A **reference structure** is the single best structure selected for each protein based on quality criteria:
   - For **PDB structures**: Selected based on resolution (≤3.5Å) and coverage (>40%) with X-ray preferred over EM
   - For **AlphaFold structures**: Used when no suitable PDB structure meets the criteria. A gene is mapped to a species UniProt entry (≥95% identity) ahead of its strain entry when that entry has PDB structures; if none of them meets the criteria, the strain entry's AlphaFold model is used rather than the other entry's.
   - For **ColabFold models**: Used when enabled and no other structures are available
   
   **Pocket Detection Modes:**
   
   - **Standard mode** (`pocket_full_mode: False`):
     - Analyzes pockets only in the **reference structure** (fastest)
     - Returns a single structure ID and its best pocket
     - Recommended for most cases
   
   - **Full mode** (`pocket_full_mode: True`):
     - Analyzes pockets in **all available structures** for each protein
     - Identifies the structure with the best pocket among all
     - Useful for comprehensive pocket comparison across multiple structures
     - **Warning:** Significantly increases computation time and storage requirements

5. **ColabFold (AI-based structure prediction):**
   - `colabfold.enabled`: Set to `True` to generate AlphaFold2 models using ColabFold for proteins without structures.
   - `colabfold.amber`: Set to `True` to perform Amber refinement on ColabFold models (improves accuracy but slower).
   - `colabfold.gpu`: Set to `True` to use GPU acceleration for ColabFold model generation.
   - `colabfold.colabfold_run_all`: Set to `True` to run ColabFold for all proteins, not only those without structures.

6. **Core Genome Analysis:**
   - `core.enabled`: Set to `True` if core genome analysis is required; otherwise, set to `False`.
   - `core.roary`: Enable Roary for core genome analysis by setting this to `True`.
   - `core.corecruncher`: Enable CoreCruncher by setting this to `True`.
   - `core.min_identity`: Minimum percentage identity for core genome analysis (0-100). Example: `95` for 95% identity.
   - `core.min_core_freq`: Minimum frequency for a gene to be considered core (0-100). Example: `99` means gene must be present in 99% of genomes.

   Both values are recorded in a `.manifest.json` file next to each output; see
   [Changing parameters on an existing output directory](#changing-parameters-on-an-existing-output-directory).

7. **Metabolism:**
   
   **Option A: Using Pathway Tools files (metabolism-PathwayTools):**
   - `metabolism-PathwayTools.enabled`: Set to `True` if you have Pathway Tools output files.
   - Provide paths to your SBML file, chokepoint file, and smarttable file.
   - **Note:** To get help on how to generate these files, please read the tutorials in the `tutorial` folder.
   
   **Option B: Using only SBML file (metabolism-SBML):**
   - `metabolism-SBML.enabled`: Set to `True` if you only have an SBML file (no Pathway Tools files).
   - Provide path to your SBML file.
   - Optionally provide a filter file (TSV format) to exclude ubiquitous compounds from graph generation.
   - Uses MetaGraphTools Docker container to analyze the metabolic network.
   - **Note:** This is useful if you prefer to use an external SBML instead of a Pathway Tools automatically generated model.
   - ⚠️ **IMPORTANT:** Gene IDs in your SBML file must match the locus tags in your GenBank file for correct mapping. Inconsistent gene identifiers will result in failed mapping and missing data in the final results.

8. **Offtarget Analysis:**
   - `offtarget.enabled`: Set to `True` to enable offtarget analysis.
   - `offtarget.human`: Set to `True` to enable human offtarget analysis.
   - `offtarget.microbiome`: Set to `True` to enable microbiome offtarget analysis.
   - `offtarget.microbiome_threads_per_genome`: DIAMOND threads per representative genome. Standalone uses this value to calculate its worker count; each Nextflow microbiome job uses it within its `microbiome_shard_cpus`. Default: `4`.
   - `offtarget.microbiome_catalogues`: Select one or more supported catalogues. Each entry requires `name`, `identity_filter`, and `coverage_filter`.
   - Catalogue filters are independent. Hits equal to or above both thresholds are retained.
   ```yaml
   microbiome_catalogues:
     - name: human-gut
       identity_filter: 40
       coverage_filter: 70
     - name: marine
       identity_filter: 50
       coverage_filter: 80
   ```
   In standalone mode, `cpus: 16` and `microbiome_threads_per_genome: 4` run up to four representative-genome searches concurrently. CPU affinity limits are respected.
   Nextflow divides each catalogue into jobs of at most 250 representative genomes (`--microbiome_genomes_per_job`), each with `--microbiome_shard_cpus` CPUs (default 8). Each job writes validated per-genome TSV files to the output directory; the catalogue step then consolidates them exactly as the standalone search does, so retries and `-resume` only search the genomes still missing.
   - `offtarget.foldseek_human`: Set to `True` to use Foldseek for structural comparison against human proteome. **Note:** Requires both `offtarget.enabled` AND `structures.enabled` to be `True`.

9. **DEG Analysis:**
   - `deg.enabled`: Set to `True` to enable DEG analysis.
   - `deg.deg_identity_filter`: Filter value of % identity, only hits with higher values will be used. Recommended: `30-60`.
   - `deg.deg_coverage_filter`: Filter value of query coverage, only hits with higher values will be used. Recommended: `50-80`.

10. **Localization:**
   - `psortb.enabled`: Set to `True` to enable localization analysis.
   - `psortb.gram_type`: Specify the gram type: `n` (Gram-negative), `p` (Gram-positive), or `a` (archaea).

11. **Metadata:**
   - `metadata.enabled`: Set to `True` if you have additional metadata tables to include.
   - Provide a list of paths to your metadata tables under `meta_tables`.
   - **Format requirements:**
     - Files must be in TSV (tab-separated) or CSV (comma-separated) format
     - Must contain a header row with column names
     - **REQUIRED:** First column must be named `gene` and contain locus tags that match those in your GenBank file
     - Additional columns can contain any metadata you want to include (e.g., gene names, annotations, expression values, functional categories)
     - Example:
       ```
       gene            gene_name    function
       MPN_RS02380     alaS         Alanine--tRNA ligase
       MPN_RS02220     apt          Adenine phosphoribosyltransferase
       ```
   - All metadata tables will be merged with the main results table by the `gene` column

### Validating and Viewing the Configuration



After editing the `config.yml` file, you can use the `configuration.py` script to **validate and print the configuration**. This will help you ensure that everything is loaded correctly.

#### Steps:

1. **Run the Configuration Script:**
   - In your terminal, navigate to the repository directory and run the following command:
   ```bash
   python configuration.py --config_file config.yml
   ```

2. **Validation:**
   - The script will first validate that all the required keys are present in the `config.yml` file. If any required key is missing, an error will be raised.

3. **View the Loaded Configuration:**
   - After validation, the script will print the loaded configuration details, allowing you to verify that everything is set up correctly.


### Ligands: AlphaFill (standalone)

Set `ligands.enabled: True` and `ligands.alphafill.enabled: True` in your YAML to
add AlphaFill ligand annotations to the standalone pipeline. Disable the entire
module with `ligands.enabled: False`, or only AlphaFill with
`ligands.alphafill.enabled: False`. Older YAMLs without `ligands` keep it disabled. This module can run
with `structures.enabled: False`: it reuses the structure module's UniProt mapping
or builds that mapping without running pocket detection or ColabFold. Creating a
new mapping requires UniProt access, CD-HIT and BLAST in the FastTarget environment.

```yaml
ligands:
  enabled: True
  alphafill:
    enabled: True
    download_cif: always
    generate_pymol: True
    enrich_donors: True
    max_workers: 4
    strict_errors: False
    similarity_fallback: True
    fallback_identity: 95
    fallback_coverage: 95
    # rsync_proxy: 127.0.0.1:1080  # optional existing SOCKS tunnel
```

The final FastTarget table contains one row per reference CDS, with unique compound
codes and counts for high, intermediate, low and unknown confidence. Each compound
is assigned to its best known confidence across all associated UniProt accessions.
High plus intermediate counts equal `alphafill_unique_accepted_compounds`. Unavailable
results have empty counts; `alphafill_complete` indicates whether metadata was
obtained for all mapped accessions.

Detailed transfers and donor annotations are written to
`organism/<name>/ligands/alphafill/alphafill_ligands_all.tsv`; the separate
`alphafill_accession_summary.tsv` provides per-accession status, transfer counts and
artifact paths. CIFs are primary outputs at
`models/<locus_tag>/<uniprot_id>_alphafill.cif`, alongside
`<uniprot_id>_view_alphafill.py`. Open a viewer with PyMOL's `run /path/to/viewer.py`.
All stored artifact paths are relative to the `ligands/alphafill/` directory.
`alphafill_selection.tsv` is the per-locus starting point: it records the original
UniProt mapping, the selected accession, whether it was direct, an exact sequence
match or a similar protein, and the identity and coverage of both proteins. The
fallback evaluates only the best BLAST candidate meeting the configured thresholds;
it stops even when that candidate has no transplants. `result_status` distinguishes
`entry_found_without_transplants`, `alphafill_entry_not_found` (HTTP 404), and
`incomplete_download` (an execution error). The mapped and selected AlphaFill
statuses appear in separate columns. A `README.txt` beside the outputs
explains each file. AlphaFill first downloads required IDs in rsync batches, then
tries HTTPS for missing or invalid archive files. Valid downloads and completed
analysis are cached so interrupted runs can resume without repeating them.

The default confidence limits are local RMSD <0.92 Å and TCS <0.64 for high, or
local RMSD <3.10 Å and TCS <1.27 for intermediate; both metrics must meet a tier's
limits. Global RMSD and identity do not filter transfers. `download_cif` accepts
`always`, `accepted_only` (at least one high/intermediate transfer), or `never`.
`refresh_cache: True` forces new API downloads. With `strict_errors: True`, execution
errors stop the pipeline after available AlphaFill outputs are saved. Missing
AlphaFill entries remain valid results. In Nextflow, AlphaFill runs after the structures step, so it reuses its UniProt mapping and pockets.

### Changing parameters on an existing output directory

FastTarget resumes by reusing outputs that are already on disk, which is what makes
a re-run cheap. Steps whose results depend on a config value also record the values
they used, in a `<output>.manifest.json` file next to the output, so a changed
parameter is noticed instead of being quietly ignored.

Cheap results are rebuilt for you, since they only re-read a file that is already
there:

| Output | Rebuilt when you change |
|---|---|
| `conservation/core_roary.tsv` | `core.min_core_freq` |
| `essentiality/hit_in_deg.tsv` | `deg.deg_identity_filter`, `deg.deg_coverage_filter` |
| `localization/psortb_localization.tsv` | `psortb.gram_type` |

Expensive results are never rebuilt automatically. If the recorded parameters no
longer match, the run stops and names what to remove, so that hours of computation
are never discarded on your behalf:

| Output | Stops when you change |
|---|---|
| `conservation/roary_output/results/` | `core.min_core_freq`, `core.min_identity` |
| `conservation/corecruncher_output/` | `core.min_core_freq`, `core.min_identity` |
| `localization/*_psortb_*.txt` | `psortb.gram_type` |
| `structures/<name>_final_structure_summary.tsv` | `structures.pocket_full_mode`, `structures.uniparc_fallback`, the ColabFold options |

Removing a structure summary does not discard the downloaded PDB and AlphaFold
files, so rebuilding it does not download them again.

Outputs produced by an earlier version of FastTarget have no manifest. Their
parameters are unknown rather than wrong, so they are reused with a warning; delete
them if you are unsure what they were built with.

## Running the FastTarget Pipeline


Once you have downloaded the required databases and set up the configuration file, you can run the FastTarget pipeline using the `fasttarget.py` script.

### Steps:

1. **Run the FastTarget Script:**
   - In your terminal, navigate to the repository directory and run the following command:
   ```bash
   python fasttarget.py
   ```

   > **Tip:** If you want to run the pipeline with your own config file, use:
   ```bash
   python fasttarget.py --config_file my_config.yml
   ```

The results are stored in a file called `your_organism_name_results_table.tsv` in the folder of your organism.

### Optional KEGG and GO functional annotation

Set `metabolism-annotation.enabled: True` to add organism-specific KEGG metabolic
pathways, their BRITE categories, and UniProt GO annotations to the final results
table. This step does not require the network analysis or a container. It uses
`organism.strain_taxid` to select the exact KEGG and UniProt strain; if KEGG has
no unambiguous match, set `metabolism-annotation.kegg_organism` explicitly.
An optional `metabolism-annotation.sbml_file` supplies gene-product identifiers
and gene-reaction associations. If omitted, an enabled SBML or Pathway Tools
metabolism section supplies its model. GO terms are matched to genome locus tags
using UniProt ordered locus names or SBML UniProt cross-references.

The output `organism/<name>/metabolism/functional_annotations.tsv` has one row per
reference CDS. The `kegg_pathway_evidence` column distinguishes organism gene
links from pathways inferred through a model reaction. Generic KEGG overview maps
are excluded from the pathway column so broad categories remain informative.
GO slim terms and IDs are included by default; set `go_slim: False` to skip the GO ontology
download. Empty annotations mean no match was found, not that the function is absent.
This step needs network access to KEGG, UniProt and, for GO slim, the GO ontology.

### Understanding Output Columns

The output columns vary depending on your configuration:

**Core columns (always present):**
- `gene`: Locus_tag ID
- `uniprot`: UniProt identifier(s) for the protein

**Metabolism columns** (if metabolism analysis enabled):
- `betweenness_centrality`: Measure of the protein's centrality within the metabolic network
- `edges`: Number of edges connected to the protein in the network
- `chokepoints`: Whether the protein catalyzes a unique reaction (chokepoint)
- `MGT_in_model` / `PTOOLS_in_model`: Whether the gene belongs to the metabolic model (SBML gene products / Pathway Tools smarttable)

Columns are prefixed `MGT_` (SBML + MetaGraphTools) or `PTOOLS_` (Pathway Tools). Genes outside the model are left empty in every metabolism column, so they are not confused with model genes that are not chokepoints or have centrality 0. Model genes whose reactions are not in the filtered network (e.g. transport reactions removed with ubiquitous compounds) are also empty in the network metrics (centrality, edges, PageRank, degree).

**Structure columns** (if `structures.enabled: True`):

*Standard mode* (`pocket_full_mode: False`):
- `structure`: ID of the reference structure (PDB code, UniProt ID for AlphaFold, or ColabFold ID)
- `druggability_score`: Druggability score from FPocket for the best pocket in the reference structure
- `fpocket_pocket`: ID of the best FPocket-predicted pocket
- `p2rank_probability`: Probability score from P2Rank for the best pocket
- `p2rank_pocket`: ID of the best P2Rank-predicted pocket

*Full mode* (`pocket_full_mode: True`):
- `structure`: Set of all structure IDs available for this protein
- `best_fpocket_structure`: Structure containing the best FPocket pocket
- `druggability_score`: Druggability score from FPocket across all structures
- `fpocket_pocket`: ID of the best pocket found by FPocket
- `best_p2rank_structure`: Structure containing the best P2Rank pocket
- `p2rank_probability`: Best probability score from P2Rank across all structures
- `p2rank_pocket`: ID of the best pocket found by P2Rank

*ColabFold additional columns* (if `colabfold_run_all: True`):
- `colabfold_plddt`: Predicted Local Distance Difference Test score (model confidence)
- `colabfold_druggability_score`: FPocket druggability score for ColabFold model
- `colabfold_fpocket_pocket`: Best FPocket pocket in ColabFold model
- `colabfold_p2rank_probability`: P2Rank probability for ColabFold model
- `colabfold_p2rank_pocket`: Best P2Rank pocket in ColabFold model

**Conservation columns** (if `core.enabled: True`):
- `core_roary`: Whether the gene is in the core genome (Roary analysis)
- `core_corecruncher`: Whether the gene is in the core genome (CoreCruncher analysis)

**Offtarget columns** (if `offtarget.enabled: True`):
- `human_offtarget`: % identity of the most significant BLASTp hit in the human proteome (lowest e-value, ties broken by bitscore; only hits with e-value <= 1e-5), or `no_hit`
- `human_offtarget_qcovhsp` / `human_offtarget_qcovs`: query coverage (%) of that hit (HSP / all HSPs with that subject)
- `human_offtarget_evalue` / `human_offtarget_bitscore`: e-value and bitscore of that hit
- `human_offtarget_subject`: human UniProt accession of that hit
- `<catalogue>_offtarget_norm`: Fraction of analyzed catalogue genomes with at least one valid hit.
- `<catalogue>_offtarget_counts`: Number of analyzed catalogue genomes with a valid hit.
- `<catalogue>_genomes_analyzed`: Number of genomes used as the normalization denominator.
- `foldseek_human_offtarget`: Structural similarity to human proteins (if `foldseek_human: True`)

**Essentiality columns** (if `deg.enabled: True`):
- `hit_in_deg`: BLASTp hit in the Database of Essential Genes (DEG)

**Localization columns** (if `psortb.enabled: True`):
- `psortb_localization`: Predicted subcellular localization

**Metadata columns** (if `metadata.enabled: True`):
- Additional columns from your metadata tables will be merged based on the `gene` column

### Post-run microbiome hit plots

Standalone FastTarget writes `hit_details_family.tsv` and `hit_details_genus.tsv`
under `<output-path>/<organism-name>/offtarget/microbiomes/<catalogue>/`.
Each TSV lists the taxa with hits for every locus with evidence. It reports
both the percentage of the locus's hits in a taxon and the percentage of
that taxon's representatives with hits. Unclassified hits contribute to the
first percentage and have no value for the second. The final FastTarget
table keeps its existing microbiome columns.

For standalone `human-gut`, FastTarget also summarizes hits to the 31 core
species from [Silva et al., Table S5](https://doi.org/10.1016/j.chom.2026.01.013).
The versioned panel in `ftscripts/data/silva_core_human_gut_v2.0.2.tsv` maps
UHGG v1 IDs via `Genome_accession` to the `Species_rep` of UHGG v2.0.2.
The final table reports counts, `n/total`, and names of core species,
genera and families with hits (denominators: 31, 17 and 4). The number
of core species hit **within** each genus or family is reported separately
in `silva_core/core_species_by_genus.tsv` and
`silva_core/core_species_by_family.tsv` in the human-gut results directory.
The panel must be checked and updated when the catalogue version changes.

Standalone `human-gut` also adds `human_gut_prevalence_ge_<cutoff>_n` and
`human_gut_prevalence_ge_<cutoff>_n_norm` for cutoffs 30, 40, 50, 60 and 70.
Thresholds are inclusive and use the mean of Silva's six continent
prevalences, not abundance. Each count is divided by the number of species
in the corresponding evaluated subset (226, 158, 99, 50 and 31 for v2.0.2).
These nested subsets are not additive. The 1,717 representatives without
prevalence data are excluded. The same summary and the denominators are
written to `species_blast_results/silva_prevalence/`.
No family or genus prevalence is inferred from species prevalences.

After running FastTarget with `offtarget.microbiome: True`, use `ftscripts/microbiome_hit_plots.py` to visualize MGnify/offtarget hits for selected locus tags:

```bash
python ftscripts/microbiome_hit_plots.py \
  --output-path <output-path> \
  --organism-name <organism-name> \
  --databases-path <databases-path> \
  --catalogue human-gut \
  --locus-tags <locus_tag_1> <locus_tag_2>
```

The script writes static PNG/SVG plots, reproducible TSV summaries, and an interactive Plotly HTML report under:

```text
<output-path>/<organism-name>/offtarget/microbiomes/<catalogue>/plots
```

If a Newick tree is provided with `--tree`, it also writes SVG radial trees highlighting representatives with hits.
For `human-gut` runs with Silva core results, the interactive report adds a
separate panel with the counts by rank and a family chart showing which core
species had hits.

Family and genus summaries group by the complete taxonomic path. Composition plots
show unclassified hits separately; these hits do not count toward classified
taxon counts or family penetrance.

## Running (Nextflow)

Nextflow is not bundled with FastTarget. Install Nextflow on your system before running the Nextflow pipeline. Tested with Nextflow v25.10.3.

## ⚡ **Running (Nextflow)**

The Nextflow pipeline gives the same results as `fasttarget.py`, faster: it runs the
same Python steps, but as separate jobs, so independent modules run at the same time
and the slow ones are split. It reads the same YAML; activate the `fasttarget`
environment and launch it from the directory the YAML paths are relative to (as for
`fasttarget.py`):

```bash
conda activate fasttarget
nextflow run nextflow/main.nf --config_file config.yml -resume
```

What runs in parallel:

| Work | Split into | Parameter (default) |
|---|---|---|
| Structure download, chains, reference check | batches of genes, several genes at a time inside each job | `--structures_loci_per_job` (25) |
| ColabFold | GPU jobs only for the genes that need a new model, one gene per GPU of the job at a time | `--colabfold_loci_per_job` (10), `--job_gpus` (1) |
| FPocket and P2Rank | the same gene batches, several genes at a time | `--job_cpus` |
| Human and DEG BLAST | chunks of the proteome, joined in order (same output as one search) | `--blast_sequences_per_chunk` (500), `--blast_cpus` (4) |
| Microbiome DIAMOND | shards of each catalogue's genomes | `--microbiome_genomes_per_job` (250), `--microbiome_shard_cpus` (8) |
| Metabolism, ligands (ChEMBL, BindingDB, AlphaFill), core genome (Roary, Panaroo, CoreCruncher), PSORTb, metadata | one job each, all at the same time | `--job_cpus` |

`--job_cpus` defaults to `cpus` in the YAML; `--max_jobs` (10, 50 with `-profile slurm`)
is how many jobs run at the same time. The steps that only plan, split, join or parse
use 1 CPU.

### On a SLURM cluster

With `-profile slurm` every step that does the work is a SLURM job of `--job_cpus`
CPUs (and `--job_gpus` GPUs for ColabFold); SLURM may run several of them on the same
node. Submit the launcher from the FastTarget checkout:

```bash
NODES=node1,node2 sbatch -w node1 -p PARTITION -t 7-00:00:00 nextflow/slurm_launch.sh \
    config.yml /path/to/output --job_cpus 4 --job_memory 16.GB
```

The launcher job runs Nextflow and the 1-CPU steps (plans, splits, joins, parsing,
merge). `NODES` keeps the whole run on those nodes: the launcher excludes every other
node, so the jobs share the CPUs, memory and GPUs of the nodes listed, and `-w` puts the
launcher on one of them. Without `NODES` the jobs go to any node of the partition.
`FASTTARGET_HOME`, `CONDA_BASE`, `CONDA_ENV` and `NEXTFLOW` can be set before `sbatch`;
the arguments after the output path go to Nextflow. If the launcher's time limit ends
the run, submit it again: `-resume` goes on from where it stopped.

Cluster settings, all optional (default: the scheduler's):

| Parameter | What |
|---|---|
| `--queue`, `--gpu_queue` | partition of the CPU jobs and of the ColabFold jobs |
| `--job_cpus`, `--job_memory`, `--job_time`, `--job_gpus` | what each job asks for (default CPUs: `cpus` in the YAML) |
| `--max_jobs` | jobs in the queue at the same time (50) |
| `--exclude_nodes`, `--gpu_exclude_nodes` | nodes to skip, comma-separated (e.g. nodes without Singularity); `NODES` sets them |
| `--cluster_options` | extra `sbatch` options of every job, written with `=`: `--cluster_options='--account=lab'` |
| `--gpu_cluster_options` | how a job asks for GPUs (default `--gres=gpu:<job_gpus>`) |
| `--light_local false` | send the 1-CPU steps to the cluster too |

Settings of your own cluster can go in a file of your own, outside the repository,
passed with `-c`:

```groovy
// my_cluster.config
params {
    queue      = 'cpu'
    gpu_queue  = 'gpu'
    job_cpus   = 4
    job_memory = '15.GB'
}
```

```bash
NODES=node1,node2 sbatch -w node1 -p cpu nextflow/slurm_launch.sh config.yml /path/to/output -c my_cluster.config
```

- The repository, `databases/`, the output path and the Nextflow `work/` directory must
  be on a disk every node sees, and the `fasttarget` environment must be available on
  them. Use `container_engine: singularity` in the YAML when the nodes have no Docker.
- Structure downloads, ColabFold MSAs (public server), NCBI `datasets`, AlphaFill and
  KEGG need internet on the node that runs the step.

Every job calls `python fasttarget.py --step NAME`, which runs the same function as the
standalone pipeline (see `STEPS` in `fasttarget.py`), so a module the YAML disables does
nothing, and a failed step is recorded and reported at the end without stopping the
steps that do not depend on it. The final merge writes the same results table and
exits with an error when a step failed, as `fasttarget.py` does. Use `-resume` to
continue an interrupted run; the steps also reuse the results already in the output
directory, as in standalone runs. Run reports are written to `<output_path>/pipeline_info/`.

## Troubleshooting and tips


## 🛠️ **Troubleshooting and Tips**

- If a module repeatedly fails, check its module log under the organism folder and the `ftscripts/logger.py` outputs.
- For large genomes prefer Nextflow: structures, pockets, ColabFold, BLAST and the microbiome searches are split into parallel jobs (see [Running (Nextflow)](#running-nextflow)).
- Use `configuration.py` to catch configuration mistakes before running long jobs.


## Key files and components


## 📁 **Key Files and Components**

### Main Scripts
- `fasttarget.py` — main Python pipeline driver for standalone execution
- `configuration.py` — loads, validates, and prints `config.yml` configuration
- `databases.py` — manages database downloads

### Configuration Files
- `config.yml` — main configuration template (copy and edit for your project)
- `config_test.yml` — configuration for running the test case
- `requirements.yml` — conda environment specification

### Setup Scripts
- `setup_docker.sh` — pulls required Docker container images
- `setup_containers.sh` — pulls required Singularity/Apptainer container images (auto-detects which is available)
- `setup_singularity.sh` — legacy script, use setup_containers.sh instead

### Core Modules (`ftscripts/`)
Package containing all analysis implementations called by both `fasttarget.py` and Nextflow:
- `files.py` — file handling, I/O operations, JSON/dict utilities
- `genome.py` — genome processing, core genome analysis (Roary/CoreCruncher)
- `structures.py` — structure downloading, mapping, pocket prediction
- `pathways.py` — metabolic network analysis (Pathway Tools / SBML)
- `offtargets.py` — offtarget screening (human, microbiome, Foldseek)
- `essentiality.py` — DEG database analysis
- `metadata.py` — metadata table merging and processing
- `programs.py` — external program execution wrappers
- `logger.py` — logging configuration and utilities
- `build_human_pdb_index.py` — script to rebuild human PDB/AlphaFold index

### Data Directories
- `databases/` — downloaded database files and indexes (human proteome, DEG, and selected catalogues under `microbiomes/<catalogue>/species_catalogue`)
- `organism/` — default output folder; each run creates a subfolder with results
- `singularity_sfi_files/` — cached Singularity container images

### Nextflow Implementation
- `nextflow/` — HPC/cluster parallelized implementation
  - `main.nf` — main Nextflow workflow orchestration
  - `nextflow.config` — Nextflow configuration and profiles
  - `modules/steps.nf` — the processes; each runs one `fasttarget.py --step`
  - `workflows/fasttarget.nf` — which steps run in parallel, and how the work is split

### Documentation & Examples
- `README.md` — project overview and information
- `tutorial/` — additional tutorials (e.g., obtaining Pathway Tools files)
- `validate_test.py` — script to validate test case results

### ChEMBL and BindingDB in standalone FastTarget

Enable `ligands.enabled` and independently `ligands.chembl.enabled` and/or
`ligands.bindingdb.enabled` in the YAML. These analyses do not require
`structures.enabled`. In Nextflow each source is its own job, started as soon as the genome is ready.

Prepare local inputs with the **fasttarget conda environment**:

```bash
python databases.py --download ligands
# Or prepare only the missing taxonomy:
python databases.py --download taxonomy
```

`ligands` downloads ChEMBL, BindingDB and NCBI Taxonomy. BindingDB's native
MySQL dump is converted once to a reusable SQLite copy when first used;
no MySQL server is needed. ChEMBL uses the local SQLite release directly.
No DuckDB or TaxonKit installation is required. The biological analysis
never downloads these databases. Taxonomy download failure must be resolved
before running these sources.

Each source's `database: null` selects the latest prepared local release.
`ligands.taxonomy_dir: null` uses `databases/ncbi_taxonomy`. Explicit relative
paths are resolved against the databases directory passed to FastTarget;
absolute paths are also accepted. Species descendants are expanded from
NCBI `nodes.dmp`, including merged taxids, without a remote taxonomy query.

Defaults: identity >=90%, coverage >=70% of **both** sequences. Each source
donor is assigned to its best passing BLAST match (bit score, then E-value);
exact best ties assign evidence to all tied loci. Evidence from multiple
strains accumulates at the locus. Counts represent unique compounds, not
measurements; ChEMBL compounds collapse to parent IDs. No active/inactive
classification is inferred.

Each source adds exactly five columns to the final table: `gene`,
`<source>_status`, `<source>_target_count`, `<source>_compounds`, and
`<source>_compound_count` (`gene` remains the shared merge key).
All reference loci remain represented. No evidence produces zero counts;
an execution failure produces status `error` and missing counts.
`strict_errors: true` stops the pipeline on source errors.

Details and provenance are written to `<output>/<organism>/ligands/chembl/`
and `.../bindingdb/`. `pipeline_status.json` indicates whether the latest
pipeline invocation completed; after a failed rerun, older detail files
must not be treated as current results. `include_human: true` enables human
protein and complex evidence in detail tables only. This is an off-target
hint, not a toxicity or selectivity conclusion.

ChEMBL preserves direct and source-inferred homology evidence separately
from the local BLAST mapping; its homology label has no universal percentage
identity threshold. `direct_only`, `min_confidence_score`, `require_pchembl`
and `exclude_problematic` control protein evidence filtering. Bacterial
targets are restricted to single proteins. `include_species_context: true`
adds structured cellular/organism assays and other bacterial target context
for the selected compounds, **only in detail tables**. BindingDB general/MIC
assays remain deferred because species attribution is unreliable in its dump.
