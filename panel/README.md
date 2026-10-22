# Cross-sample PTA artifact panel (`scan2 makepanel`)

SCAN2 can filter recurrent cross-sample artifacts with a panel of normals, passed to
`call_mutations` / `rescue` as `--cross-sample-panel panel.tab.gz`. Build it from **normal PTA single
cells on the same reference** (so disease variants don't pollute it). Here: 31 normal PTA cells
(6 kindred CD34 cord-blood + 25 H9 ES) + a nominal bulk, on assembly38/hg38.

## The expensive trap

`scan2 makepanel --gatk gatk3_joint` re-runs a **full joint GATK HaplotypeCaller across every panel
cell** (rule `gatk_scatter` → `gatk_gather`). On ~32 PTA BAMs that is enormous — measured
~225 CPU-h per chunk × 22 chunks ≈ **~5,000 CPU-h** (GATK's local assembly is pathological on the
high, uneven coverage of PTA single-cell BAMs). It will not finish in a normal wall, and because GATK
regions do not checkpoint, a timeout + `--rerun-incomplete` restarts each unfinished chunk from zero
and never converges.

Crucially, `makepanel` **ignores `--gatk-vcf`**: its include chain (`snakefile.makepanel` →
`snakefile.select_gatk`) wires in `gatk3_joint` and never the `copy_user_vcf` shortcut, which exists
only on the `call_mutations` path.

## The reuse shortcut (what actually works)

`makepanel` only needs **`gatk/hc_raw.mmq60.vcf`** (then `vcf_to_tab` → `process_tab` → `panel.tab.gz`).
`vcf_to_tab` is a generic awk (`totab.panel.sh`) that just sums the per-sample AD field from
`GT:AD:...`, so a **Sentieon GVCFtyper joint VCF is a drop-in**. Pre-place it at the exact gather target
and snakemake skips the whole re-call:

```bash
RUN=/scratch/users/cgawad/panel_pta_normal          # your makepanel analysis dir
# 1) fix the genome (default is hs37d5!) — see GOTCHAS.md #6
sed -i 's/^genome: hs37d5/genome: hg38/' $RUN/panel_scan2/scan.yaml
# 2) drop the prebuilt joint VCF in as the gather output (+ its .idx)
mkdir -p $RUN/panel_scan2/gatk
rm -f $RUN/panel_scan2/gatk/hc_raw.mmq60_chunk*.vcf*          # clear any aborted scatter
ln -sf $RUN/gatk/panel_hc.mmq60.vcf     $RUN/panel_scan2/gatk/hc_raw.mmq60.vcf
ln -sf $RUN/gatk/panel_hc.mmq60.vcf.idx $RUN/panel_scan2/gatk/hc_raw.mmq60.vcf.idx
# 3) DRY RUN — must show only vcf_to_tab + process_tab + makepanel (NO gatk_scatter)
scan2 -d $RUN/panel_scan2 makepanel --joblimit 1 \
  --snakemake-args ' --cores 1 -n --rerun-triggers mtime --nolock'
# 4) real run (03b_makepanel_reuse.sbatch)
scan2 -d $RUN/panel_scan2 makepanel --joblimit 16 \
  --snakemake-args ' --cores 16 --keep-going --rerun-triggers mtime --nolock'
```

Result: `panel_scan2/panel/panel.tab.gz` (+ `.tbi`). Columns:
`#chr pos dbsnp refnt altnt nalleles unique.donors unique.cells unique.bulks max.out sum.out sum.bulk`.
This reuse turned a ~13-day step into ~13 minutes.

## Building the joint VCF (if you don't already have one)

`01_panel_hc.sbatch` (Sentieon Haplotyper, mmq1 & mmq60 gVCF per cell) → `02b_gvcf_mmq60.sbatch`
(GVCFtyper over all cells → `gatk/panel_hc.mmq60.vcf`). Validate every gVCF with `bgzip -t` before
GVCFtyper (GOTCHAS.md #8). `metadata.csv` for makepanel has columns `sample,donor,amp` (amp=PTA).

## Files

- `01_panel_hc.sbatch`, `02b_gvcf_mmq60.sbatch` — build the per-cell gVCFs + joint VCF.
- `03_makepanel.sbatch` — the stock (expensive) makepanel driver; **avoid for large PTA sets**.
- `03b_makepanel_reuse.sbatch` — the reuse driver used after the pre-place steps above.
