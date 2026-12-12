# Rscript import_salmon.R samples.tsv output.rds <quant.sf files> <transcript maps>
# Supply one quant per manifest row, then one map per species in sorted order.
args <- commandArgs(trailingOnly = TRUE)
samples <- read.delim(args[1], stringsAsFactors = FALSE)
species <- sort(unique(samples$species), method = "radix")
stopifnot(all(c("sample", "species", "condition") %in% names(samples)),
          nrow(samples) == 28L, length(species) == 6L, !anyDuplicated(samples$sample),
          length(args) == 2L + nrow(samples) + length(species))
quants <- setNames(args[2L + seq_len(nrow(samples))], samples$sample)
maps <- setNames(tail(args, length(species)), species)
if (anyDuplicated(normalizePath(quants))) stop("Each library needs its own quant.sf")

by_species <- lapply(species, function(sp) {
    ids <- samples$sample[samples$species == sp]
    mapping <- read.delim(maps[[sp]], colClasses = "character", na.strings = "")
    stopifnot(all(c("transcript_id", "gene_symbol") %in% names(mapping)))
    mapping <- unique(data.frame(
        TXNAME = sub("\\.[0-9]+$", "", mapping$transcript_id),
        GENEID = toupper(mapping$gene_symbol)
    ))
    if (anyNA(mapping) || anyDuplicated(mapping$TXNAME)) {
        stop("Empty or ambiguous transcript-to-symbol mapping for ", sp)
    }
    tximport::tximport(quants[ids], type = "salmon", tx2gene = mapping,
        countsFromAbundance = "no", dropInfReps = TRUE,
        ignoreTxVersion = TRUE, ignoreAfterBar = TRUE)
})
names(by_species) <- species
genes <- Reduce(intersect, lapply(by_species, function(x) rownames(x$counts)))
if (length(genes) != 13595L) {
    stop("Expected 13,595 shared symbols in the manuscript panel, observed ", length(genes),
         ". Check the six reference annotations, maps and quantifications.")
}

combine <- function(field) {
    mat <- do.call(cbind, unname(lapply(by_species, function(x) x[[field]][genes, , drop = FALSE])))
    mat[, samples$sample, drop = FALSE]
}
obj <- list(count.matrix = round(combine("counts")), length.matrix = combine("length"))
dir.create(dirname(args[2]), recursive = TRUE, showWarnings = FALSE)
saveRDS(obj, args[2])
