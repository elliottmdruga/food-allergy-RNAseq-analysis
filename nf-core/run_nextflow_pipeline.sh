#!/bin/bash
#SBATCH -p shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH -t 48:00:00
#SBATCH -J nf_pipeline
#SBATCH -A gtw111
#SBATCH --constraint=lustre
#SBATCH -o nf_pipeline.%j.out
#SBATCH -e nf_pipeline.%j.err
#SBATCH --export=ALL
set -euo pipefail
module purge
module load cpu
module load slurm
module load singularitypro/4.1.2
module load anaconda3/2021.05/q4munrg
set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /expanse/lustre/projects/[PROJECT]/$USER/envs/nextflow_env
set -u
export PATH="$HOME/bin:$PATH"
export NXF_HOME="$HOME/.nextflow"
export NXF_WORK=/expanse/lustre/projects/[PROJECT]/$USER/nf_work
export NXF_SINGULARITY_CACHEDIR=/expanse/lustre/projects/[PROJECT]/$USER/nf_singularity_cache
mkdir -p "$NXF_WORK" "$NXF_SINGULARITY_CACHEDIR"
nextflow run nf-core/rnaseq -r 3.19.0 -c pipeline.config -work-dir ./nf_work -resume -params-file nf-params.json