#!/usr/bin/env Rscript

# detect script being run by snakemake
# if so, make a mock commandArgs function
.libPaths("/home/groups/cgawad/miniconda3/envs/update_scan2/lib/R/library")
if ('snakemake' %in% ls()) {
    logfile <- snakemake@log[[1]]
    con <- file(logfile, 'w')
    sink(con, type='output')
    sink(con, type='message')

    commandArgs <- function(...) {
        ret <- unlist(c(
            snakemake@input['mmq60'],
            snakemake@input['mmq1'],
            snakemake@input['phasing'],
            # if the user did not provide a panel, this entry is NULL and c() drops
            # NULL values silently. replace with NA and handle it later.
            ifelse(is.null(snakemake@params[['cross_sample_panel']]), NA,
                snakemake@params[['cross_sample_panel']]),
            snakemake@params['bulk_sample'],
            snakemake@params['genome'],
            snakemake@output['tab'],
            snakemake@output['tabgz'],
            snakemake@output['details'],
            snakemake@threads
        ))
        ret
    }
    cat('Got command line arguments from snakemake:\n')
    print(commandArgs())
}

args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 9) {
    stop("usage: integrate_tables.R mmq60.tab.gz mmq1.tab.gz phased_hets.vcf.gz cross_sample_panel.tab.gz bulk_sample_id genome_string out.tab out.tab.gz out_resampling_details.rda [n.cores]")
}

mmq60 <- args[1]
mmq1 <- args[2]
phasing <- args[3]
panel <- args[4]
bulk.sample <- args[5]
genome <- args[6]
out.tab <- args[7]
out.tab.gz <- args[8]
out.rda <- args[9]

n.cores <- 1
if (length(args) == 10)
    n.cores <- as.integer(args[10])

for (f in c(out.tab, out.tab.gz, paste0(out.tab.gz, '.tbi'), out.rda)) {
    if (file.exists(f))
        stop(paste('output file', f, 'already exists, please delete it first'))
}

suppressMessages(library(scan2))
suppressMessages(library(future))
plan(multicore, workers=n.cores)

if (is.na(panel))
    panel <- NULL

# Currently the chunking used here isn't configurable by user.
# --- PATCH (SCAN2 v1.0 version-skew fix): the stock integrate_tables.R predates the
#     sc.samples + bulk-depth arguments that make.integrated.table() now requires, so
#     `genome` fell into the sc.samples slot and grs=genome.string.to.tiling(genome)
#     failed with "argument genome is missing". Derive sc.samples from the tab header
#     and read thresholds live from the snakemake config (scan.yaml); name every arg. ---
hdr <- strsplit(readLines(gzfile(mmq60), n=1L), '\t')[[1]]
.cols <- hdr[-(1:7)]                                   # drop sitewide: #chr pos dbsnp refnt altnt mq mqrs
.samps <- .cols[!.cols %in% c('ref','alt')]            # per-sample triplets: <name> ref alt
sc.samples <- setdiff(unname(.samps), unname(bulk.sample))
cat('Derived', length(sc.samples), 'sc.samples:', paste(sc.samples, collapse=', '), '\n')
.cfgint <- function(key, default) {
    v <- if (exists('snakemake')) snakemake@config[[key]] else NULL
    if (is.null(v) || length(v) == 0 || is.na(v)) as.integer(default) else as.integer(v)
}
snv.min.bulk.dp    <- .cfgint('snv_min_bulk_dp', 11L)
indel.min.bulk.dp  <- .cfgint('indel_min_bulk_dp', 11L)
snv.max.bulk.alt   <- .cfgint('snv_max_bulk_alt', 0L)
indel.max.bulk.alt <- .cfgint('indel_max_bulk_alt', 0L)
cat('bulk thresholds: snv.min.dp=', snv.min.bulk.dp, ' indel.min.dp=', indel.min.bulk.dp,
    ' snv.max.alt=', snv.max.bulk.alt, ' indel.max.alt=', indel.max.bulk.alt, '\n')
results <- make.integrated.table(mmq60, mmq1, phasing,
    bulk.sample=unname(bulk.sample), sc.samples=sc.samples, genome=unname(genome),
    snv.min.bulk.dp=snv.min.bulk.dp, indel.min.bulk.dp=indel.min.bulk.dp,
    snv.max.bulk.alt=snv.max.bulk.alt, indel.max.bulk.alt=indel.max.bulk.alt,
    panel=panel)


inttab <- results$gatk
write.integrated.table(inttab=inttab, out.tab=out.tab, out.tab.gz=out.tab.gz)

resampling.details <- results$resampling.details
save(resampling.details, file=out.rda)

if ('snakemake' %in% ls()) {
    sink()
}
