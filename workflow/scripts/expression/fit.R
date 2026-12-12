# Refit the species-blocked lengthNorm.limma model and export Figure 3G/N values.
# Rscript fit.R matrices.rds samples.tsv limma.tsv figure3.tsv
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("Supply input RDS, sample manifest, model TSV and figure TSV")
obj <- readRDS(args[1])
samples <- read.delim(args[2], stringsAsFactors = FALSE)
required <- c("sample", "species", "condition")
expected <- c(Artibeus_jamaicensis = 6L, Rhinolophus_sinicus = 4L, Myotis_myotis = 2L,
              Homo_sapiens = 9L, Canis_lupus_familiaris = 3L, Equus_caballus = 4L)
bat_species <- names(expected)[1:3]
stopifnot(all(required %in% names(samples)), !anyNA(samples[required]),
          !anyDuplicated(samples$sample), !anyDuplicated(names(samples)),
          setequal(samples$species, names(expected)),
          all(table(samples$species)[names(expected)] == expected),
          all(samples$condition == ifelse(samples$species %in% bat_species, "bat", "nonbat")))

if (isS4(obj)) {
    # Read stable archived slots directly; the model only consumes these matrices and labels.
    counts <- attr(obj, "count.matrix")
    lengths <- attr(obj, "length.matrix")
    phenotype <- attr(obj, "sample.annotations")
    stopifnot(setequal(rownames(phenotype), samples$sample),
              all(phenotype[samples$sample, "condition"] == samples$condition),
              all(phenotype[samples$sample, "species"] == samples$species))
} else {
    counts <- obj$count.matrix
    lengths <- obj$length.matrix
}
targets <- c("RYR2", "CAMK2D")
stopifnot(is.matrix(counts), is.matrix(lengths), identical(dim(counts), c(13595L, 28L)),
          identical(dim(counts), dim(lengths)), identical(dimnames(counts), dimnames(lengths)),
          !anyDuplicated(rownames(counts)), !anyDuplicated(colnames(counts)),
          setequal(samples$sample, colnames(counts)), all(targets %in% rownames(counts)),
          all(is.finite(counts) & counts >= 0 & counts == round(counts)),
          all(is.finite(lengths) & lengths > 0), all(colSums(counts) > 0))
samples <- samples[match(colnames(counts), samples$sample), , drop = FALSE]
samples$condition <- factor(samples$condition, levels = c("nonbat", "bat"))
design <- model.matrix(~ condition, samples)

# Reproduce compcodeR 1.46.0 lengthNorm.limma's TPM/log2 transform.
rates <- counts / lengths
rate_totals <- colSums(rates)
effective_library_sizes <- rate_totals * edgeR::calcNormFactors(rates, method = "TMM")
model_log2 <- log2(1e6 * sweep((counts + 0.5) / lengths, 2, effective_library_sizes + 1, "/"))
cor_fit <- limma::duplicateCorrelation(model_log2, design = design, block = samples$species)
fit <- limma::lmFit(model_log2, design = design, block = samples$species,
                    correlation = cor_fit$consensus.correlation)
fit <- limma::eBayes(fit)
p <- fit$p.value[, "conditionbat"]
model <- data.frame(gene = rownames(counts), logFC_bat_minus_nonbat = fit$coefficients[, "conditionbat"],
                    pvalue = p, adjpvalue = p.adjust(p, method = "BH"))

# The published dots use a separate, count-based TMM factor fitted across all genes.
figure_factors <- edgeR::calcNormFactors(edgeR::DGEList(counts), method = "TMM")$samples$norm.factors
figure_values <- log2(1 + sweep(rates[targets, , drop = FALSE], 2,
                                rate_totals * figure_factors / 1e6, "/"))
figure <- do.call(rbind, lapply(targets, function(gene) {
    data.frame(gene = gene, sample = samples$sample, species = samples$species,
               condition = samples$condition, figure_log2_expression = unname(figure_values[gene, ]),
               model_qvalue = unname(model$adjpvalue[model$gene == gene]))
}))
for (path in args[3:4]) dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
write.table(model, args[3], sep = "\t", quote = FALSE, row.names = FALSE)
write.table(figure, args[4], sep = "\t", quote = FALSE, row.names = FALSE)
