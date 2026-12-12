#!/usr/bin/env Rscript
suppressPackageStartupMessages({
    library(rGREAT)
    library(GenomicRanges)
    library(BSgenome.Hsapiens.UCSC.hg38)
    library(simplifyEnrichment)
    library(org.Hs.eg.db)
})
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4)
out <- args[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)

read_bed <- function(path) {
    tab <- read.delim(path, header = FALSE, comment.char = "#", quote = "")[, 1:3]
    names(tab) <- c("chrom", "start0", "end")
    tab$chrom[tab$chrom == "chr23"] <- "chrX"
    tab$chrom[tab$chrom == "chr24"] <- "chrY"
    stopifnot(nrow(tab) > 0, !anyNA(tab), !anyDuplicated(tab), all(tab$start0 >= 0),
              all(tab$end > tab$start0), all(tab$chrom %in% seqnames(Hsapiens)))
    gr <- GRanges(tab$chrom, IRanges(tab$start0 + 1L, tab$end))
    seqlengths(gr) <- seqlengths(Hsapiens)[seqlevels(gr)]
    stopifnot(all(end(gr) <= seqlengths(gr)[as.character(seqnames(gr))]))
    gr
}
bars <- read_bed(args[1])
universe <- read_bed(args[2])
stopifnot(all(countOverlaps(bars, universe, type = "equal") == 1L))
fit <- great(bars, gene_sets = "GO:BP", tss_source = "GREAT:hg38",
             min_gene_set_size = 5, mode = "basalPlusExt", basal_upstream = 5000,
             basal_downstream = 1000, extension = 1000000, background = universe,
             exclude = "gap", cores = as.integer(args[4]))
terms <- getEnrichmentTable(fit, min_region_hits = 5)
selected <- subset(terms, p_adjust < 0.05 & p_adjust_hyper < 0.05 & fold_enrichment > 2)
selected$cluster <- seq_len(nrow(selected))
if (nrow(selected) > 1) {
    sim <- GO_similarity(go_id = selected$id, ont = "BP", db = "org.Hs.eg.db",
                         measure = "Sim_Resnik_1999")
    stopifnot(setequal(rownames(sim), selected$id))
    clusters <- binary_cut(sim, cutoff = 0.8)
    selected$cluster <- clusters[match(selected$id, rownames(sim))]
}
ranked <- selected[order(selected$cluster, selected$p_adjust, selected$id), , drop = FALSE]
save_table <- function(x, name) {
    write.table(x, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE)
}
save_table(terms, "all_terms.tsv")
save_table(ranked, "enriched.tsv")
save_table(ranked[!duplicated(ranked$cluster), , drop = FALSE], "representatives.tsv")
assoc <- getRegionGeneAssociations(fit, by_middle_points = FALSE, use_symbols = TRUE)
save_table(data.frame(chrom = as.character(seqnames(assoc)), start0 = start(assoc) - 1L,
                      end = end(assoc), genes = vapply(assoc$annotated_genes, paste, "", collapse = ";"),
                      signed_distance_bp = vapply(assoc$dist_to_TSS, paste, "", collapse = ";")),
           "bar_genes.tsv")
writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
