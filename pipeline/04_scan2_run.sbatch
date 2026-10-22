#!/bin/bash
#SBATCH --job-name=grogu_scan2run
#SBATCH --partition=owners
#SBATCH --nodes=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=128G
#SBATCH --time=1-00:00:00
#SBATCH --requeue
#SBATCH --output=/scratch/users/cgawad/groguexp3_scan2/logs/scan2run_%A.out
#SBATCH --error=/scratch/users/cgawad/groguexp3_scan2/logs/scan2run_%A.err
set -eo pipefail
RUN=/scratch/users/cgawad/groguexp3_scan2
source /home/groups/cgawad/miniconda3/etc/profile.d/conda.sh
conda activate update_scan2
export PATH=$HOME/bin_scan2:$PATH   # force live SOE chromInfo URL via Rscript wrapper
cd "$RUN"
echo "### scan2 run START $(date) on $(hostname) 128c ###"
scan2 -d "$RUN" run --joblimit 64 --snakemake-args " --cores 64 --keep-going --rerun-incomplete --nolock"
echo "### scan2 run DONE $(date) ###"
