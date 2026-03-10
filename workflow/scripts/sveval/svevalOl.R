library(sveval)
library(GenomicRanges)
library(getopt)

chromosomes <- c(paste0("chr", 1:22))

# Get the files from the command-line argument
opts <- getopt(matrix(c(
  "truth",   "t", 1, "character",
  "calls",   "c", 1, "character",
  "region",  "r", 2, "character",   # <-- make optional (2 instead of 1)
  "simprep", "s", 1, "character",
  "eval",    "e", 1, "character",
  "output",  "o", 1, "character"
), byrow = TRUE, ncol = 4))

# Check required arguments (exclude region)
if (is.null(opts$truth) | is.null(opts$calls) |
    is.null(opts$simprep) | is.null(opts$eval) |
    is.null(opts$output)) {
  stop("Usage: Rscript svevalOl.R -truth truth.vcf -calls calls.vcf [-region region.bed] -simprep simpleRepeats.bed -eval call|geno -output sveval_out")
}

truth.vcf  <- opts$truth
calls.vcf  <- opts$calls
eval_mode  <- opts$eval
output_prefix <- opts$output
simpleRepeats.bed <- opts$simprep

# --------------------------
# Optional region handling
# --------------------------
region_bed_gr <- NULL

if (!is.null(opts$region)) {
  region.bed <- opts$region
  region_bed_df <- read.table(region.bed, header = FALSE, as.is = TRUE)

  region_bed_gr <- GRanges(
    seqnames = region_bed_df[,1],
    ranges = IRanges(start = region_bed_df[,2], end = region_bed_df[,3])
  )

  region_bed_gr <- region_bed_gr[
    seqnames(region_bed_gr) %in% chromosomes
  ]
}

## --------------------------
## Load Truth SVs
## --------------------------
truth = readSVvcf(truth.vcf)
truth <- subset(truth, seqnames(truth) %in% chromosomes)
truth = subset(truth, type!='BND' & type!='CPX')
truth$type = ifelse(truth$type == 'DUP', 'INS', truth$type)

## --------------------------
## Load Comparison SVs
## --------------------------
comp = readSVvcf(calls.vcf)
comp <- subset(comp, seqnames(comp) %in% chromosomes)
comp = subset(comp, type!='BND' & type!='CPX')
comp$type = ifelse(comp$type == 'DUP:TANDEM', 'INS', comp$type)
comp$type = ifelse(comp$type == 'DUP', 'INS', comp$type)

## --------------------------
## Load simple repeats
## --------------------------
simprep = read.table(simpleRepeats.bed, as.is=TRUE)
simprep = GRanges(simprep[,1], IRanges(simprep[,2], simprep[,3]))

## --------------------------
## Run sveval
## --------------------------
if (eval_mode == 'geno') {

  if (is.null(region_bed_gr)) {
    sveval.o = svevalOl(comp, truth,
                        max.ins.dist=100,
                        geno.eval=TRUE,
                        merge.hets=TRUE,
                        stitch.hets=TRUE,
                        simprep=simprep,
                        method='bipartite')
  } else {
    sveval.o = svevalOl(comp, truth,
                        max.ins.dist=100,
                        geno.eval=TRUE,
                        merge.hets=TRUE,
                        stitch.hets=TRUE,
                        simprep=simprep,
                        bed.regions=region_bed_gr,
                        method='bipartite')
  }

} else {

  if (is.null(region_bed_gr)) {
    sveval.o = svevalOl(comp, truth,
                        min.ol=0.1,
                        max.ins.dist=100,
                        simprep=simprep,
                        method='coverage')
  } else {
    sveval.o = svevalOl(comp, truth,
                        min.ol=0.1,
                        max.ins.dist=100,
                        simprep=simprep,
                        bed.regions=region_bed_gr,
                        method='coverage')
  }
}

## --------------------------
## Write output
## --------------------------
eval_results <- paste0(output_prefix, '-evalResults.tsv')

# Check if sveval.o$eval has any qual != 0
has_non_zero_qual <- any(sveval.o$eval$qual != 0)

if (has_non_zero_qual) {
  # If there are non-zero qual values, write the curve data
  write.table(sveval.o$curve,
              file = eval_results,
              sep = "\t",
              quote = FALSE,
              row.names = FALSE)
} else {
  # If all qual values are 0, write the eval summary
  write.table(sveval.o$eval,
              file = eval_results,
              sep = "\t",
              quote = FALSE,
              row.names = FALSE)
}
