# SCAN2 end-to-end recipe (GroguExp3) — hardened, with every gotcha + fix

Single-cell somatic SNV calling on 8 GroguExp3 PTA cells (4 NoIAV sc3B_5-8 + 4 +IAV sc6B_5-8)
+ matched bulk, for the per-cell APOBEC ±IAV comparison. Run dir: `/scratch/users/cgawad/groguexp3_scan2`.

STATUS LEGEND:  [OK] confirmed passing   [FIX] fix applied, re-running   [TODO] not yet reached

## 0. Environment (one-time, reusable for ANY SCAN2 run here)
- conda env **`update_scan2`** (NOT `scan2` — that one is gatk-stubbed).
- Sentieon module `biology sentieon/202503.01` (license auto srcc-license-srcf.stanford.edu:8990).
- Reference = **`GATK_Resource_Bundle_hg38/Homo_sapiens_assembly38.fasta`** (full analysis set, 3366 contigs
  incl ALT+HLA — the BAMs' actual ref). dbSNP = **uncompressed** `Homo_sapiens_assembly38.dbsnp138.vcf`
  (SCAN2 wants a `.idx`; the `.vcf.gz` only has `.tbi`).

### 0a. chromInfo dead-URL wrapper  [OK — fixes GenomeInfoDb for every Bioconductor/SCAN2 R step]
GenomeInfoDb's `getChromInfoFromUCSC("hg38")` defaults to the retired `hgdownload.cse.ucsc.edu`; live host
is `hgdownload.soe.ucsc.edu`. `.onLoad` re-pins `.cse.` at library() time and SCAN2 runs `Rscript --vanilla`
(ignores profiles). FIX:
- `$HOME/scan2_soe_Rprofile.R`: setHook(packageEvent("GenomeInfoDb","onLoad"), \() options(UCSC.goldenPath.url="https://hgdownload.soe.ucsc.edu/goldenPath"))
- `$HOME/bin_scan2/Rscript` wrapper: strips --vanilla, sets R_PROFILE_USER to the above, execs real Rscript.
- Every sbatch that runs scan2/R must `export PATH=$HOME/bin_scan2:$PATH`.
  Verified: getChromInfoFromUCSC("hg38") -> 711 rows under --vanilla.

### 0b. Patched scripts mirror  [FIX — scan2 v1.0 package newer than its snakemake-layer .R scripts]
The `$LIB/scan2/*.R` scripts predate the installed `scan2` R package (v1.0): function signatures drifted.
FIX (non-invasive): `cp -rL $LIB/scan2 $RUN/scan2_scripts_patched`, patch there, and set `scripts:` in
scan.yaml to that dir (`config['scripts']` drives only the `script:` .R directives). Patches so far:
  - **integrate_tables.R**: stock call put `genome` into the new `sc.samples` slot. Patched to derive
    sc.samples from the mmq60 tab header + read snv/indel_min_bulk_dp (11) & max_bulk_alt (0) from
    snakemake@config, and name every arg to make.integrated.table().  [FIX, job 48672679]
  - (watch for the SAME skew in call_mutations.R / genotype.R / fdr / rescue scripts downstream.)

## 1. Haplotyper (Sentieon) -> GATK joint VCFs  [OK]
`01_sentieon_hc.sbatch` (array [1-9], BQSR + Haplotyper mmq1 & mmq60 --emit_mode gvcf, autosomes) -> job done
`02_gvcftyper.sbatch` -> `gatk/hc_raw.mmq1.vcf` + `hc_raw.mmq60.vcf` (both must sit in analysis-dir gatk/).
  HC 48062602 / GVCFtyper 48062603 COMPLETED Oct 16.

## 2. scan2 config + validate  [OK]
`scan2 -d $RUN init`  (MUST precede config)  ->  `scan2 ... config` (--ref assembly38, --dbsnp uncompressed
.vcf, --phaser eagle w/ eagle_1000g_panel + genetic_map_hg38_withX.txt.gz, --gatk gatk3_joint
--gatk-vcf gatk/hc_raw.mmq60.vcf)  ->  `scan2 ... validate`  (exit 0, 2026-10-18).

## 3. scan2 run (call_mutations)  [genotype max_bulk_af fix applied — see GOTCHAS.md #5]
`04_scan2_run.sbatch`: owners,cgawad / 20c / 120G / 2-00:00:00; conda activate update_scan2;
`export PATH=$HOME/bin_scan2:$PATH`; `scan2 -d $RUN run --joblimit 20 --snakemake-args " --cores 20
--keep-going --rerun-incomplete --nolock"`. Produces `call_mutations/<sample>/scan2_object.rda` per cell.
History: 48393622 (JAVA_HOME unbound->dropped set -u) -> 48396369 (chromInfo, 38%) -> 48481703
(integrate_tables skew) -> 48672679 (integrate_tables patched; abmodel done) -> genotype crashed on
ALL cells at `compute.static.filters` with `max.bulk.af.test ... zero length but not NULL`.

**Genotype fix (GOTCHAS.md #5):** the config writer never emits `*_max_bulk_af`, which the R package
reads, so `sfp$max.bulk.af` was NULL. Add to `scan.yaml` — set them to **`0`, not `1`**:
```yaml
snv_max_bulk_af: 0
indel_max_bulk_af: 0
```
Use `0`: the scan2 R fallback is `1` and clears the crash, but `1` makes `compute.mutburden` flag the
genome-wide burden INVALID (`unsupported.filters = max.bulk.alt>0 | max.bulk.af>0`); `0` clears the crash,
keeps the burden valid, and gives the same PASS SNV set (see GOTCHAS.md #5). No R patch. Then re-run
`04_scan2_run.sbatch` (abmodel fits are preserved; `--rerun-incomplete` resumes straight into the 8 genotype
cells + final call_mutations). Confirmed: `compute.static.filters` runs clean afterward.

## 4. scan2 rescue (signature-based, NO panel)  [TODO]
Fresh dir; `scan2 -d <rescuedir> init`; `config --analysis rescue --rescue-target-fdr 0.01 --genome hg38
--ref .../Homo_sapiens_assembly38.fasta --dbsnp .../Homo_sapiens_assembly38.dbsnp138.vcf` + `--scan2-object
<sample> <rda>` per cell (glob call_mutations/*/scan2_object.rda); `validate`; `scan2 rescue --joblimit 20
--rescue-n-cores 20 --snakemake-args " --cores 20 --keep-going --rerun-incomplete --nolock"`.
MUST also `export PATH=$HOME/bin_scan2:$PATH`. (Signature-based rescue needs no cross-sample panel.)

## 5. APOBEC readout  [TODO]
Per-cell SBS96 (assembly38 context) -> fit COSMIC v3.4 by NNLS -> SBS2+SBS13; classify TpC + YTCA/RTCA;
compare +IAV (sc6B_5-8) vs NoIAV (sc3B_5-8). Efficient fitting, NOT de-novo SigProfilerExtractor.

## 6. Cross-sample PTA artifact panel (makepanel)  [separate, DONE — see panel/README.md]
A reusable panel-of-normals (`--cross-sample-panel`) is built from normal PTA single cells with
`scan2 makepanel`. The big lesson: `makepanel --gatk gatk3_joint` **re-runs** a full joint GATK
HaplotypeCaller across every panel cell (~5,000 CPU-h for ~32 PTA cells) and ignores `--gatk-vcf`.
Reuse a prebuilt GVCFtyper joint VCF by pre-placing it as `panel_scan2/gatk/hc_raw.mmq60.vcf` so
snakemake skips scatter/gather and runs only `vcf_to_tab` + `process_tab` (~13 min). Full steps and the
`genome: hs37d5 -> hg38` fix are in `panel/README.md` and GOTCHAS.md #10.
