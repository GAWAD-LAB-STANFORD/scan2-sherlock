#!/bin/bash
#SBATCH --job-name=grogu_gvcf
#SBATCH --partition=owners,cgawad
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=4:00:00
#SBATCH --requeue
#SBATCH --output=/scratch/users/cgawad/groguexp3_scan2/logs/gvcf_%A.out
#SBATCH --error=/scratch/users/cgawad/groguexp3_scan2/logs/gvcf_%A.err
set -euo pipefail
RUN=/scratch/users/cgawad/groguexp3_scan2
REF=/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38/Homo_sapiens_assembly38.fasta
GATK="$RUN/gatk"
ml purge; ml biology sentieon/202503.01
export SENTIEON_INSTALL_DIR=/share/software/user/restricted/sentieon/202503.01/
for MMQ in 1 60; do
  sentieon driver -t 8 -r "$REF" --algo GVCFtyper "$GATK/hc_raw.mmq${MMQ}.vcf" $GATK/mmq${MMQ}_*.g.vcf.gz
done
echo "GVCFtyper DONE $(date)"; ls -la "$GATK"/hc_raw.mmq*.vcf
