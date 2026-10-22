#!/bin/bash
#SBATCH --job-name=grogu_hc
#SBATCH --partition=owners,cgawad
#SBATCH --array=1-9
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --requeue
#SBATCH --output=/scratch/users/cgawad/groguexp3_scan2/logs/hc_%A_%a.out
#SBATCH --error=/scratch/users/cgawad/groguexp3_scan2/logs/hc_%A_%a.err
set -euo pipefail
RUN=/scratch/users/cgawad/groguexp3_scan2
REF=/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38/Homo_sapiens_assembly38.fasta
DBSNP=/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38/Homo_sapiens_assembly38.dbsnp138.vcf.gz
GATK="$RUN/gatk"; INTERVAL="$RUN/autosomes.bed"
ml purge; ml biology sentieon/202503.01
export SENTIEON_INSTALL_DIR=/share/software/user/restricted/sentieon/202503.01/
line=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$RUN/samples.txt")
SAMPLE=$(printf '%s' "$line" | cut -f1); BAM=$(printf '%s' "$line" | cut -f2)
echo "### $SAMPLE  BAM=$BAM  START $(date)"; sentieon driver --version || true
sentieon driver -t 16 -r "$REF" -i "$BAM" --interval "$INTERVAL" --algo QualCal -k "$DBSNP" "$GATK/${SAMPLE}_recal.table"
for MMQ in 1 60; do
  sentieon driver -t 16 -r "$REF" -i "$BAM" --interval "$INTERVAL" -q "$GATK/${SAMPLE}_recal.table" \
    --algo Haplotyper --trim_soft_clip --dbsnp "$DBSNP" --min_map_qual "$MMQ" --emit_mode gvcf \
    "$GATK/mmq${MMQ}_${SAMPLE}.g.vcf.gz"
done
echo "### $SAMPLE DONE $(date)"
