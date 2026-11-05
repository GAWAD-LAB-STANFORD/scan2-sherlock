# scan2-sherlock

A hardened, reproducible recipe for running **[SCAN2](https://github.com/parklab/SCAN2)** (single-cell
somatic SNV/indel calling from PTA whole-genome data) on **Stanford Sherlock**, aligned to
**assembly38 / hg38**, with Sentieon for the GATK steps.

SCAN2 itself works; getting it to run end-to-end on this cluster took solving a stack of
environment and version-skew problems that are not in the SCAN2 docs. This repo captures every
one of those, with the exact fix and a working set of `sbatch` scripts, so the next run (or the
next person) does not rediscover them.

> Scope: this is an **operational recipe and fix set**, not a fork of SCAN2. It wraps the stock
> `scan2` package (the `update_scan2` conda env here) and the parklab snakemake workflow.

## The headline lessons

Each is documented in full — symptom, root cause, fix, verification — in **[GOTCHAS.md](GOTCHAS.md)**.

1. **Use the `update_scan2` conda env, not `scan2`.** The `scan2` env here is GATK-stubbed and cannot call.
2. **GenomeInfoDb points at a dead UCSC host.** `getChromInfoFromUCSC("hg38")` defaults to the retired
   `hgdownload.cse.ucsc.edu`; the live host is `.soe.`. SCAN2 runs `Rscript --vanilla`, so the fix is a
   `setHook` Rprofile + an `Rscript` PATH shim (`fixes/`). Every R/SCAN2 sbatch must export that shim.
3. **The snakemake-layer `.R` scripts are older than the installed `scan2` R package (v1.0).** Signatures
   drifted → `integrate_tables` put `genome` in the wrong argument slot. Fix = a patched scripts mirror
   pointed to by `scripts:` in `scan.yaml` (`fixes/integrate_tables.PATCHED.R`).
4. **The config writer omits a key the R package reads.** `scan.yaml` had no `*_max_bulk_af`, so
   `compute.static.filters` hit `bulk.af <= NULL` → a data.table "zero length but not NULL" crash on every
   cell. Fix = add `snv_max_bulk_af: 0` + `indel_max_bulk_af: 0`. Use **0, not** the R fallback of 1: `1`
   clears the crash but flags the genome-wide burden INVALID; `0` keeps it valid and gives the same PASS SNV
   calls (GOTCHAS.md #5).
5. **Reference + dbSNP specifics.** Align/call against the full `Homo_sapiens_assembly38.fasta` (ALT+HLA,
   3366 contigs — the BAMs' real ref), and give SCAN2 the **uncompressed** `.dbsnp138.vcf` (it needs a
   `.idx`, not the `.vcf.gz`'s `.tbi`).
6. **abmodel is the compute bottleneck.** `abmodel_n_cores: 16` means `--cores` must be a multiple of 16 on
   a fat node, or fits serialize. Best throughput = native `--cluster` scatter (one 16-core job per fit).
7. **Preempted Haplotyper leaves truncated gVCFs that `tabix` indexes happily but GVCFtyper rejects.**
   Validate every gVCF with `bgzip -t`, not by `.tbi` presence.
8. **`makepanel --gatk gatk3_joint` re-runs a full joint GATK HaplotypeCaller across all panel cells**
   (~5,000 CPU-h for 32 PTA cells) and ignores `--gatk-vcf`. Reuse an existing GVCFtyper joint VCF by
   pre-placing it as `gatk/hc_raw.mmq60.vcf` — see **[panel/README.md](panel/README.md)**. That turned a
   ~13-day step into ~13 minutes.

## Repo layout

```
README.md              this file
GOTCHAS.md             every bug + root cause + fix + how it was verified
SCAN2_RECIPE.md        end-to-end step-by-step for a call_mutations run
pipeline/              working sbatch scripts for the main pipeline
  01_sentieon_hc.sbatch    Sentieon BQSR + Haplotyper (mmq1 & mmq60 gVCF)
  02_gvcftyper.sbatch      GVCFtyper -> gatk/hc_raw.mmq{1,60}.vcf
  03_scan2_call.sbatch     scan2 init/config/validate
  04_scan2_run.sbatch      scan2 run, LOCAL fat-node driver (--cores N)
  05_scan2_scatter.sbatch  scan2 run, native --cluster scatter driver
  cluster_jobscript.sh     snakemake jobscript for the scatter driver
  autosomes.bed            analysis regions
panel/                 reusable cross-sample PTA artifact panel (makepanel)
  01_panel_hc.sbatch  02b_gvcf_mmq60.sbatch  03_makepanel.sbatch
  03b_makepanel_reuse.sbatch   the reuse-the-joint-VCF shortcut
  README.md                the ~5,000 CPU-h lesson + the reuse trick
fixes/                 the pieces that make it run
  scan2_soe_Rprofile.R     chromInfo dead-URL setHook
  bin_scan2_Rscript        the Rscript PATH shim (install as ~/bin_scan2/Rscript)
  integrate_tables.PATCHED.R   v1.0-skew patch for integrate_tables
  scan.yaml.example        a working config (incl. the max_bulk_af keys)
```

## Environment (one-time)

- Conda env **`update_scan2`** (`source /home/groups/cgawad/miniconda3/etc/profile.d/conda.sh; conda activate update_scan2`).
- Sentieon module `biology sentieon/202503.01`.
- Reference `GATK_Resource_Bundle_hg38/Homo_sapiens_assembly38.fasta`; dbSNP uncompressed `Homo_sapiens_assembly38.dbsnp138.vcf` (+ `.idx`).
- Install the chromInfo shim: put `fixes/scan2_soe_Rprofile.R` at `~/scan2_soe_Rprofile.R` and
  `fixes/bin_scan2_Rscript` at `~/bin_scan2/Rscript` (chmod +x); every R/SCAN2 sbatch does
  `export PATH=$HOME/bin_scan2:$PATH`.

## Run order

`pipeline/01` → `02` → `03` (init/config/validate) → `04` **or** `05` (run) → per-cell
`call_mutations/<sample>/scan2_object.rda`. Then rescue / APOBEC readout downstream. The step-by-step
with exact commands is in [SCAN2_RECIPE.md](SCAN2_RECIPE.md).

## Provenance

Built from a real SCAN2 run (GroguExp3, 8 TEL-AML/ETV6-RUNX1 PTA single cells ± influenza A, + matched
bulk) on Sherlock, 2026-10. Every fix here was observed failing and verified fixed on that run and on the
companion makepanel build. Paths and account names are Gawad Lab / Sherlock specific — adapt for other
sites. Lab-internal; not an official SCAN2 distribution.
