#!/bin/bash
#SBATCH --job-name=grogu_scan2
#SBATCH --partition=owners,cgawad
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=192G
#SBATCH --time=1-00:00:00
#SBATCH --requeue
#SBATCH --output=/scratch/users/cgawad/groguexp3_scan2/logs/scan2_%A.out
#SBATCH --error=/scratch/users/cgawad/groguexp3_scan2/logs/scan2_%A.err
set -euo pipefail
RUN=/scratch/users/cgawad/groguexp3_scan2
REF=/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38/Homo_sapiens_assembly38.fasta
DBSNP=/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38/Homo_sapiens_assembly38.dbsnp138.vcf.gz
BULK=/oak/stanford/groups/cgawad/home/Cancer_Studies/Grogu/260302_b_precursor_flu_infxn/Results_matched_normal_260313_175207/secondary_analyses/alignment/GRG_Ex3_NoTx_NoIAV_Bulk.bam
EAGLE_PANEL=/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38/eagle_1000g_panel
EAGLE_GENMAP=/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38/genetic_map_hg38_withX.txt.gz
NC=32
source /home/groups/cgawad/miniconda3/etc/profile.d/conda.sh
conda activate update_scan2
cd $RUN
SC_ARGS=""
while IFS=$'\t' read -r name bam; do
  [ "$name" = "GRG_Ex3_NoTx_NoIAV_Bulk" ] && continue
  SC_ARGS="$SC_ARGS --sc-bam $bam"
done < $RUN/samples.txt
echo "single cells:$SC_ARGS"
scan2 -d $RUN config --verbose --genome hg38 --phaser eagle \
  --eagle-refpanel $EAGLE_PANEL --eagle-genmap $EAGLE_GENMAP \
  --gatk gatk3_joint --gatk-vcf $RUN/gatk/hc_raw.mmq60.vcf \
  --ref $REF --dbsnp $DBSNP --abmodel-n-cores 16 --genotype-n-cores 16 \
  --bulk-bam $BULK $SC_ARGS
scan2 -d $RUN validate
scan2 -d $RUN run --joblimit $NC --snakemake-args " --cores $NC --keep-going --rerun-incomplete --nolock"
echo "### SCAN2 call_mutations DONE $(date)"
