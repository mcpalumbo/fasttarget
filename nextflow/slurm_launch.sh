#!/bin/bash
# Run the FastTarget Nextflow pipeline on SLURM.
#
# Nextflow runs in this job, and so do the 1-CPU steps (plans, splits, joins,
# parsing, merge). The steps that do the work are sent as SLURM jobs of
# --job_cpus CPUs each; SLURM may run several of them on one node.
#
# To keep the whole run on a few nodes, list them in NODES: every other node is
# excluded, so the jobs share those nodes' CPUs and GPUs. Put this job on one of
# them with -w:
#
#   NODES=node1,node2 sbatch -w node1 [-p PARTITION -t TIME] nextflow/slurm_launch.sh \
#       config.yml /path/to/output --job_cpus 4 --job_memory 16.GB
#
# Submit it from the FastTarget checkout (the YAML paths are relative to it, as
# for fasttarget.py). Extra arguments go to nextflow: job size, queues, or
# -c site.config with your cluster's settings.
#
#SBATCH --job-name=fasttarget_nf
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --output=fasttarget_nf_%j.out
#SBATCH --error=fasttarget_nf_%j.err

set -eo pipefail   # no -u: conda activate reads unset variables

CONFIG=${1:?usage: sbatch slurm_launch.sh CONFIG.yml OUTPUT_PATH [nextflow options]}
OUTPUT=${2:?usage: sbatch slurm_launch.sh CONFIG.yml OUTPUT_PATH [nextflow options]}
shift 2

# Where FastTarget, its conda environment and Nextflow are; change them here or
# set them before sbatch.
FASTTARGET_HOME=${FASTTARGET_HOME:-${SLURM_SUBMIT_DIR:-$PWD}}
CONDA_BASE=${CONDA_BASE:-$HOME/miniconda3}
CONDA_ENV=${CONDA_ENV:-fasttarget}
NEXTFLOW=${NEXTFLOW:-nextflow}
DATABASES=${DATABASES:-$FASTTARGET_HOME/databases}
NODES=${NODES:-}            # e.g. node1,node2 or node[1-2]; empty: any node

if [ ! -f "$FASTTARGET_HOME/fasttarget.py" ]; then
    echo "FastTarget not found in $FASTTARGET_HOME: submit from the checkout or set FASTTARGET_HOME" >&2
    exit 1
fi

echo "job ${SLURM_JOB_ID} on ${SLURM_JOB_NODELIST}, started $(date '+%F %T')"

# NODES: exclude every other node, for the CPU and the GPU jobs alike.
NODE_ARGS=()
if [ -n "$NODES" ]; then
    allowed=$(scontrol show hostnames "$NODES" | sort -u)
    others=$(sinfo -h -N -o '%N' | sort -u | grep -vxF -f <(echo "$allowed") | paste -sd, || true)
    echo "jobs run only on: $(echo $allowed)"
    if [ -n "${SLURM_JOB_NODELIST:-}" ] && ! echo "$allowed" | grep -qxF "$SLURM_JOB_NODELIST"; then
        echo "warning: this job runs on $SLURM_JOB_NODELIST, which is not in NODES (submit with -w)" >&2
    fi
    if [ -n "$others" ]; then
        NODE_ARGS=(--exclude_nodes="$others" --gpu_exclude_nodes="$others")
    fi
fi

eval "$("$CONDA_BASE/bin/conda" shell.bash hook)"
conda activate "$CONDA_ENV"
# Nextflow needs Java 17+; the fasttarget environment has it.
export NXF_JAVA_HOME=${NXF_JAVA_HOME:-$CONDA_PREFIX}
mkdir -p "$OUTPUT"
export NXF_TEMP=${NXF_TEMP:-$OUTPUT/.nxf_tmp}
mkdir -p "$NXF_TEMP"

"$NEXTFLOW" run "$FASTTARGET_HOME/nextflow/main.nf" \
    -profile slurm \
    -work-dir "$OUTPUT/work" \
    --config_file "$CONFIG" \
    --databases_path "$DATABASES" \
    --output_path "$OUTPUT" \
    --python "$CONDA_PREFIX/bin/python" \
    "${NODE_ARGS[@]}" \
    -resume "$@"

echo "finished $(date '+%F %T')"
