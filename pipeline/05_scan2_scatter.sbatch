#!/bin/bash
#SBATCH --job-name=scan2_driver
#SBATCH --partition=owners
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --requeue
#SBATCH --output=/scratch/users/cgawad/groguexp3_scan2/logs/driver_%j.out
#SBATCH --error=/scratch/users/cgawad/groguexp3_scan2/logs/driver_%j.err
set -eo pipefail
RUN=/scratch/users/cgawad/groguexp3_scan2
source /home/groups/cgawad/miniconda3/etc/profile.d/conda.sh
conda activate update_scan2
export PATH=$HOME/bin_scan2:$PATH
cd "$RUN"
echo "### scan2 SCATTER driver START $(date) on $(hostname) ###"
scan2 -d "$RUN" run --joblimit 30 \
  --cluster "sbatch -p owners -c {threads} --mem={resources.mem} -t 4:00:00 --requeue --export=ALL --parsable -o %logdir/{rule}.{jobid}.out -e %logdir/{rule}.{jobid}.err" \
  --snakemake-args " --jobscript /scratch/users/cgawad/groguexp3_scan2/cluster_jobscript.sh --keep-going --nolock --restart-times 2 --max-jobs-per-second 2 --max-status-checks-per-second 1"
echo "### scan2 SCATTER driver DONE $(date) ###"
