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
**Fix.** Add the keys to `scan.yaml` — set them to **`0`, not `1`** (see the warning below):
```yaml
snv_max_bulk_af: 0
indel_max_bulk_af: 0
```
No R patch needed — it is a missing config value. The complete set of yaml keys the R side reads is exactly
`{snv,indel}_{min_sc_alt,min_sc_dp,max_bulk_alt,max_bulk_af,min_bulk_dp}`; confirm all ten are present.
**Use 0, not the R fallback of 1.** The R method's own hardcoded fallback is `max.bulk.af = 1`, and adding the
key as `1` clears the crash — but it then **invalidates the genome-wide mutation burden**. `compute.mutburden`
sets `unsupported.filters <- (max.bulk.alt > 0 | max.bulk.af > 0)`, so a valid burden requires
`max.bulk.af = 0`; with `1`, SCAN2's own `show()` prints `NA muts per genome (INVALID: static.filter.params)`.
Setting it to `0` clears the crash **and** keeps the burden valid. Either value gives the **same PASS SNV
calls**: `max_bulk_alt = 0` already binds, so `bulk.alt = 0 ⟹ bulk.af = 0` and the AF test is redundant at the
call level — source-verified, and confirmed empirically (a repaired re-run with `0` reproduced the `1`-run's
PASS SNV set to >99.8%, 14,097 of 14,112 shared sites, while the per-genome burden went from INVALID to valid).
**Verification.** `yaml::read_yaml()` returns 0 for both; `compute.static.filters` runs clean (0 "zero length"
errors) and advances into `compute.fdr` / `call.mutations`; SCAN2 `show()` then reports a finite per-genome
burden instead of `NA (INVALID)`.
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

## 11. `cross_sample_panel` filters indels only, not SNVs (in this build)

**Symptom.** You wire a cross-sample PTA artifact panel into `scan.yaml` expecting it to remove recurrent
artifacts from the **SNV** calls, and the PASS SNV set does not change.
**Root cause.** In this `scan2` build the panel columns (`unique.donors` / `unique.cells` / `max.out`) gate
**indels only**. In `compute.static.filters`, `csf.test <- (muttype == "snv" | unique.donors <= 1 | max.out <= 2)`
is **always TRUE for SNVs** (the `muttype == "snv"` disjunct short-circuits the panel terms), and `static.filter`
ANDs `csf.test` in, so the panel never enters the SNV PASS decision — it only constrains indels.
**Fix / expectation.** Still wire the panel (`cross_sample_panel: /path/panel.tab.gz`) — it is needed for a
valid indel burden and indel calls — but do not expect it to touch SNVs. To cut recurrent SNV artifacts use
depth, the FDR targets, or the signature-based `rescue` path, not the panel.
**Verification.** Source read of `compute.static.filters` (above) + `call.mutations`; and a re-run that added
the panel (and set `max_bulk_af=0`) left the PASS SNV set >99.8% identical (14,097 of 14,112 sites) while the
indel calls and the genome-wide burden changed.

---

## 12. `--nolock` + two jobs on one run dir = silent concurrent-write corruption

**Symptom.** None at launch — the danger is silent. Two SCAN2 invocations (e.g. an owners job and a cgawad
resubmit) pointed at the **same** run dir while both pass `--nolock` interleave writes to shared targets
(`integrated_table.tab.gz`, per-cell `scan2_object.rda`) with no snakemake lock to stop them.
**Root cause.** `--nolock` is used here so a preempted+requeued job resumes without a stale-lock refusal, but it
removes the only guard against two concurrent runs on one directory.
**Fix.** Never run two jobs on one run dir at once. Before any resubmit (different partition, retune, etc.),
confirm the previous job is gone: `squeue -j <oldjob>` empty **and** `sacct -j <oldjob>` terminal. One run dir,
one live job.
**Verification.** Convention, enforced by hand; there is no in-pipeline guard once `--nolock` is set.

---

## 13. `--cores` / node choice does not change the calls (determinism)

**Symptom / question.** "If I move the run to a bigger/smaller node or change `--cores`, do the somatic calls
change?" — No.
**Root cause.** SCAN2 pins its work partition (chunk count) and RNG seeds (`future.seed`, serial `set.seed`),
and `abmodel_n_cores` is config-pinned, so `--cores` / `--joblimit` / node size change only concurrency and
wall-clock, not outputs. Matching `--cores` to a multiple of `abmodel_n_cores` (see #7) is a throughput choice,
not a correctness one.
**Lone caveat.** One abmodel hSNP `sample()` is unseeded, giving a **tiny** run-to-run wobble in the PASS set
(observed >99.8% identical across reruns) — present in any rerun, independent of cores/node.
**Verification.** Source read of the SCAN2 RNG/partition handling; two reruns at different core counts and on
different partitions agreed to >99.8% of PASS sites.

---

## 14. "Done" means N objects + the DONE marker — and an SSH drop is not "job gone"

**Symptom.** A watcher or script concludes a run finished (or failed) when it did not. Two traps: (a) counting
`scan2_object.rda` files mid-write, and (b) an SSH/tunnel failure returning empty output that a `squeue` check
misreads as "job no longer queued".
**Fix.** Treat a run as complete only when **all N per-cell `scan2_object.rda` exist AND** the sbatch log shows
the post-run marker (or `sacct -j <job> -X` shows `COMPLETED`). Treat it as failed only when `sacct` shows a
terminal fail state — not when `squeue` is empty. In any remote watcher, probe connectivity first (e.g.
`ssh -o BatchMode=yes host echo OK`); if the probe fails the state is **unknown — keep waiting**, never
"stopped".
**Verification.** A prior watcher emitted a false "stopped" when the authenticated tunnel dropped; the job was
in fact `COMPLETED`. A connectivity probe + marker/`sacct` check removed the false terminal.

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
| panel wired but PASS SNVs unchanged | 11 |
| two jobs on one run dir / `--nolock` | 12 |
| "do cores/node change the calls?" | 13 |
| watcher says done/stopped but it isn't | 14 |
