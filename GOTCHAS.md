# SCAN2 on Sherlock — gotchas and fixes

Every problem below was hit on a real run and verified fixed. Ordered roughly by where it bites in the
pipeline. Format: **symptom → root cause → fix → verification**.

---

## 1. Wrong conda env calls nothing

**Symptom.** `scan2` runs but GATK steps are stubbed / produce nothing usable.
**Root cause.** Two envs exist; the one named `scan2` is GATK-stubbed.
**Fix.** Use **`update_scan2`**:
```bash
source /home/groups/cgawad/miniconda3/etc/profile.d/conda.sh
conda activate update_scan2
```
The scan2 package lives at `/home/groups/cgawad/miniconda3/envs/update_scan2/lib/scan2` (snakemake
workflow) and `.../lib/R/library/scan2` (the R package).

---

## 2. Reference and dbSNP must be exactly right

**Symptom.** Sentieon errors `Contig HLA-DRB1*… not present in the reference`; or SCAN2 can't find a dbSNP index.
**Root cause.** The PTA BAMs are aligned to the **full** GATK hg38 analysis set (ALT + HLA contigs), not
`GRCh38_no_alt`. And SCAN2 wants a Picard/GATK `.idx` for dbSNP, which only exists for the **uncompressed** VCF.
**Fix.**
- `ref = GATK_Resource_Bundle_hg38/Homo_sapiens_assembly38.fasta` (3366 contigs — matches the BAM `@SQ`).
- `dbsnp = GATK_Resource_Bundle_hg38/Homo_sapiens_assembly38.dbsnp138.vcf` (**uncompressed**; the `.vcf.gz`
  only ships a `.tbi`, SCAN2 needs the `.idx`).
- `--genome hg38` (see #6 — do not let it default).
**Verification.** Sentieon validates the whole header without the HLA error; `scan2 validate` exits 0.

---

## 3. GenomeInfoDb points at a retired UCSC host (chromInfo dead URL)

**Symptom.** Any R/SCAN2 step that resolves chromosome info hangs or errors; traceback through
`getChromInfoFromUCSC("hg38")`.
**Root cause.** GenomeInfoDb's default `UCSC.goldenPath.url` is `hgdownload.cse.ucsc.edu`, which was retired;
the live host is `hgdownload.soe.ucsc.edu`. Worse: GenomeInfoDb's `.onLoad` **re-pins** `.cse.` at
`library()` time, and SCAN2 invokes `Rscript --vanilla` (ignores `~/.Rprofile`), so neither pre-setting the
option nor a normal Rprofile works.
**Fix.** A `setHook` that fires *after* `.onLoad`, delivered through an `Rscript` shim that re-adds a profile
to `--vanilla`:
- `fixes/scan2_soe_Rprofile.R` → install at `~/scan2_soe_Rprofile.R`.
- `fixes/bin_scan2_Rscript` → install at `~/bin_scan2/Rscript` (`chmod +x`); it strips `--vanilla`, sets
  `R_PROFILE_USER` to the hook file, and execs the real `Rscript`.
- Every R/SCAN2 sbatch: `export PATH=$HOME/bin_scan2:$PATH`.
**Verification.** `getChromInfoFromUCSC("hg38")` returns 711 rows under `--vanilla`. Compute nodes do have
outbound internet (SOE host returns 200).
**Reusable for any Bioconductor job here**, not just SCAN2.

---

## 4. snakemake-layer `.R` scripts are older than the `scan2` R package (v1.0 skew)

**Symptom.** An R step dies with `argument "X" is missing`, `match.arg` errors, or `unused argument`.
First seen at rule `integrate_tables`: `Error in match.arg(genome): argument "genome" is missing`.
**Root cause.** The `$LIB/scan2/*.R` scripts (the `script:` directives the snakemake rules call) predate the
installed `scan2` R package. Function signatures drifted — e.g. v1.0's `make.integrated.table()` inserted a
new `sc.samples` argument *before* `genome` and added required `snv.min.bulk.dp`/`indel.min.bulk.dp`, so a
positional call shoved `genome` into the `sc.samples` slot.
**Fix (non-invasive, reusable).** Mirror the scripts and point `scripts:` at the copy — nothing shared is
touched:
```bash
cp -rL $LIB/scan2 $RUN/scan2_scripts_patched     # $LIB = .../envs/update_scan2/lib/scan2
# edit the offending .R in the mirror; then in scan.yaml:
#   scripts: /scratch/users/cgawad/<run>/scan2_scripts_patched
```
`config['scripts']` only drives the `script:` .R directives, so this is safe. See
`fixes/integrate_tables.PATCHED.R`: it derives `sc.samples` from the mmq60 tab header, reads the bulk-dp /
max-alt thresholds live from `snakemake@config`, and names every argument to `make.integrated.table()`.
**Verification.** `integrate_tables.log` printed `Derived 8 sc.samples …` and built `integrated_table.tab.gz`;
the run advanced into abmodel.
**Note.** The skew is systemic — expect the same class of error in other `.R` scripts downstream and patch
each the same way in the mirror as it surfaces. (`integrate_tables.R` `sink()`s its stdout to its own log, so
grep the per-rule log, not the driver `.err`.)

---

## 5. The config writer omits a key the R package reads (`max_bulk_af`)

**Symptom.** Rule `genotype` fails on **every** cell with
`Error in [.data.table(object@gatk, muttype == mt, ...) : RHS of assignment to existing column
'max.bulk.af.test' is zero length but not NULL`. The traceback runs through `with_progress … resolve.list`
(a futures wrapper), which hides the real call stack.
**Root cause.** The failing assignment is in the S4 method `compute.static.filters(SCAN2)`:
`max.bulk.af.test = bulk.af <= sfp$max.bulk.af`, where `sfp <- object@static.filter.params[[mt]]`. The setter
`add.static.filter.params` builds `sfp$max.bulk.af = yaml[[paste0(mt, "_max_bulk_af")]]` — reading the keys
`snv_max_bulk_af` / `indel_max_bulk_af`. **This install's scan2 python config-writer never writes those keys**
(not in its default dict, no CLI flag) while the **R package reads them** → `sfp$max.bulk.af` is `NULL` →
`bulk.af <= NULL` is `logical(0)` → a length-0 RHS against N>0 rows → the data.table error. It is **not**
indel-specific and not a per-chunk edge case; it is a python↔R version skew.
**Fix.** Add the keys to `scan.yaml` with the R package's own hardcoded default (`max.bulk.af = 1`, i.e. rely
on `max_bulk_alt = 0`, no extra AF filter):
```yaml
snv_max_bulk_af: 1
indel_max_bulk_af: 1
```
No R patch needed — it is a missing config value. The complete set of yaml keys the R side reads is exactly
`{snv,indel}_{min_sc_alt,min_sc_dp,max_bulk_alt,max_bulk_af,min_bulk_dp}`; confirm all ten are present.
**Verification.** `yaml::read_yaml()` returns 1 for both; `compute.static.filters` runs clean (0 "zero length"
errors) and advances into `compute.fdr` / `call.mutations`.
**General rule.** When a SCAN2 R step dies on a `:=` "zero length but not NULL", first check for a `NULL`
`static.filter.params` field = a `scan.yaml` key the python writer omitted; add it with the R default rather
than patching R.

---

## 6. `--genome` silently defaults to hs37d5 (wrong for hg38 data)

**Symptom.** Latent — surfaces late (e.g. in `make_panel.R` or mutation-signature steps) as wrong seqnames /
out-of-bound ranges, or an empty result.
**Root cause.** `scan2 config --genome {hs37d5,hg38,mm10}` defaults to `hs37d5` (GRCh37). If you don't pass
`--genome hg38`, the yaml says `genome: hs37d5` while your data are hg38.
**Fix.** Always set `genome: hg38` in `scan.yaml` (pass `--genome hg38` at config). A known-good assembly38
run uses exactly `genome: hg38`.
**Verification.** Panel output sites land on `chr1`-style contigs; no seqinfo/out-of-bound warnings.

---

## 7. abmodel is the throughput bottleneck

**Symptom.** `scan2 run` sits for days in `abmodel_scatter`; a 2-day wall times out.
**Root cause.** Each AB-model fit takes ~22 min and uses `abmodel_n_cores: 16`. On a 20-core node only **one
fit runs at a time** → 8 cells × ~22 autosomal fits ≈ 176 fits ≈ ~60 h.
**Fix — two options.**
- **Fat node, local driver (`04_scan2_run.sbatch`):** make `--cores` a multiple of 16
  (e.g. 64 → 4 concurrent fits, 128 → 8). Simple, one job.
- **Native scatter (`05_scan2_scatter.sbatch`), best throughput:** `scan2 run --cluster "sbatch …"` submits
  each fit as its own 16-core job (~25 concurrent observed), robust to preemption (`--requeue` +
  `--restart-times`, `--rerun-incomplete` keeps finished fits). Needs `cluster_jobscript.sh` so each submitted
  job re-establishes the conda env + the chromInfo PATH shim.
**Verification.** Fat-64c ran ~4 concurrent; scatter ran ~25 concurrent, zero chromInfo errors in any
`cluster-logs/*.err`.
**Gotchas within the scatter.** Every scan2 rule declares its own `mem` (abmodel `1000*16`, genotype
`1500*20`) so `{resources.mem}` resolves — do **not** add `--default-resources` (it would starve genotype).
The snakemake 7 jobscript template is `#!/bin/sh\n# properties = {properties}\n{exec_job}` and is run through
Python `.format()`, so **no other literal `{}`** may appear in it.

---

## 8. Preempted Haplotyper leaves truncated gVCFs that `tabix` accepts but GVCFtyper rejects

**Symptom.** GVCFtyper fails `Failed to read vcf …, truncated file`, even though a `.tbi` exists and a
resume-guard skipped re-running that sample.
**Root cause.** A preempted Haplotyper task leaves a truncated `.g.vcf.gz`; `tabix` will index it anyway, so a
`[ -s file ] && [ -f file.tbi ]` guard wrongly treats it as done.
**Fix.** Validate gVCFs with **`bgzip -t`** (block-gzip integrity), not by `.tbi` presence. Re-run and
re-index any that fail, then GVCFtyper.
**Verification.** All regenerated gVCFs pass `bgzip -t`; GVCFtyper completes.

---

## 9. Scheduling realities on Sherlock

- `cgawad` nodes are 24-core → a 32-core request is `BadConstraints`. Size to the partition.
- `normal` QOS has a per-user cap (`MaxTRESPU cpu=512`); a big array hits `QOSMaxCpuPerUserLimit`.
- `owners` is preemptible but has a very high per-user cap (`cpu=16384`); it is the right home for both the
  compute jobs and a long-lived scatter **driver**, with `--requeue`. Fairshare (depressed when the account's
  other large pipelines run) shows up as queue latency, not a hard cap.

---

## 10. `makepanel` re-runs a full joint GATK call and ignores `--gatk-vcf`

**Symptom.** `scan2 makepanel --gatk gatk3_joint` spends enormous CPU in `gatk_scatter` even though you passed
`--gatk-vcf` with a prebuilt joint VCF. Measured ~225 CPU-h/chunk × 22 chunks ≈ **~5,000 CPU-h** for 32 PTA
cells (GATK local assembly is pathological on high/uneven-coverage PTA BAMs).
**Root cause.** `snakefile.makepanel` includes only `snakefile.select_gatk`, which wires in `gatk3_joint`; the
`copy_user_vcf` shortcut lives in `snakefile.gatk_user_vcf`, which is **only** included on the call_mutations
path. So on the makepanel path `--gatk-vcf` is never honored and it re-calls from scratch.
**Fix.** Pre-place your existing joint VCF at the exact target the gather rule would produce, so snakemake sees
it satisfied and skips scatter/gather:
```bash
ln -sf $RUN/gatk/panel_hc.mmq60.vcf  $RUN/panel_scan2/gatk/hc_raw.mmq60.vcf
ln -sf $RUN/gatk/panel_hc.mmq60.vcf.idx $RUN/panel_scan2/gatk/hc_raw.mmq60.vcf.idx
# remove any aborted gatk/hc_raw.mmq60_chunk*.vcf first; fix genome: hg38 (see #6)
```
Dry-run (`--snakemake-args ' --cores 1 -n'`) and confirm the plan is only `vcf_to_tab` + `process_tab` +
`makepanel`. See `panel/README.md`.
**Verification.** Dry-run showed 3 jobs (no gatk_scatter); the panel built in ~13 min instead of ~13 days,
producing a valid `panel.tab.gz`.

---

## Quick triage table

| error text / symptom | section |
|---|---|
| `Contig HLA-… not present` | 2 |
| hangs in `getChromInfoFromUCSC` / cse.ucsc | 3 |
| `argument "genome" is missing` / `match.arg` / `unused argument` | 4 |
| `max.bulk.af.test … zero length but not NULL` | 5 |
| wrong seqnames / out-of-bound ranges late | 6 |
| days in `abmodel_scatter` / wall timeout | 7 |
| GVCFtyper `truncated file` despite `.tbi` | 8 |
| `BadConstraints` / `QOSMaxCpuPerUserLimit` | 9 |
| makepanel burning CPU despite `--gatk-vcf` | 10 |
