#!/bin/bash
#SBATCH --job-name=panel_mkpanel_reuse
#SBATCH --partition=owners,cgawad
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --requeue
#SBATCH --output=/scratch/users/cgawad/panel_pta_normal/logs/makepanel_reuse_%j.out
#SBATCH --error=/scratch/users/cgawad/panel_pta_normal/logs/makepanel_reuse_%j.err
set -eo pipefail
P=/scratch/users/cgawad/panel_pta_normal
source /home/groups/cgawad/miniconda3/etc/profile.d/conda.sh
conda activate update_scan2
export PATH=$HOME/bin_scan2:$PATH
cd "$P/panel_scan2"
echo "### makepanel REUSE START $(date) on $(hostname) ###"
scan2 -d "$P/panel_scan2" makepanel --joblimit 16 --snakemake-args " --cores 16 --keep-going --rerun-triggers mtime --nolock"
echo "### makepanel REUSE DONE $(date) ###"
