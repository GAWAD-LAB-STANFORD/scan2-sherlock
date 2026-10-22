#!/bin/bash
#SBATCH --job-name=panel_gvcf60
#SBATCH --partition=owners,cgawad
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --requeue
#SBATCH --output=/scratch/users/cgawad/panel_pta_normal/logs/gvcf60_%j.out
#SBATCH --error=/scratch/users/cgawad/panel_pta_normal/logs/gvcf60_%j.err
set -eo pipefail
P=/scratch/users/cgawad/panel_pta_normal
REF=/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38/Homo_sapiens_assembly38.fasta
DBSNP=/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38/Homo_sapiens_assembly38.dbsnp138.vcf.gz
ml purge; ml biology sentieon/202503.01
export SENTIEON_INSTALL_DIR=/share/software/user/restricted/sentieon/202503.01/
cd "$P/gatk"
VARGS=""; N=0
for g in mmq60_*.g.vcf.gz; do VARGS="$VARGS -v $g"; N=$((N+1)); done
echo "### GVCFtyper mmq60 over $N gVCFs START $(date)"
[ "$N" -ne 33 ] && { echo "ERROR expected 33 got $N"; exit 1; }
sentieon driver -r "$REF" -t 16 --algo GVCFtyper -d "$DBSNP" "$P/gatk/panel_hc.mmq60.vcf" $VARGS
echo "### mmq60 DONE $(date)"; ls -la "$P/gatk/panel_hc.mmq60.vcf"
