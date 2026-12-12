# Compare every new model row and focal-gene plot point against the archived v14 fit.
# Rscript verify_archive.R limma.tsv figure3.tsv phylo_data_lengthNorm.limma.rds v14_plot_data_long.tsv
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("Supply new model, new plot points, archived fit and archived plot table")
model <- read.delim(args[1])
figure <- read.delim(args[2])
original <- attr(readRDS(args[3]), "result.table")
points <- read.delim(args[4])
points <- points[points$gene %in% c("RYR2", "CAMK2D"), ]
key <- function(x) paste(x$gene, x$sample)
stopifnot(nrow(model) == 13595L, !anyDuplicated(model$gene),
          setequal(model$gene, rownames(original)),
          nrow(figure) == 56L, nrow(points) == 56L, !anyDuplicated(key(figure)),
          setequal(key(figure), key(points)))
original <- original[model$gene, ]
points <- points[match(key(figure), key(points)), ]
delta <- c(logFC = max(abs(model$logFC_bat_minus_nonbat - original$logFC)),
           pvalue = max(abs(model$pvalue - original$pvalue)),
           adjpvalue = max(abs(model$adjpvalue - original$adjpvalue)),
           plot = max(abs(figure$figure_log2_expression - points$expr)))
print(delta)
stopifnot(all(is.finite(delta)), all(delta < 1e-8))
