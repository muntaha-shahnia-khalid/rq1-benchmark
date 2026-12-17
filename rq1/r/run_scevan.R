#!/usr/bin/env Rscript
# SCEVAN on one mixture. Usage: Rscript run_scevan.R <workdir> <n_cores>
# Writes <workdir>/scevan_calls.tsv with columns cell, class (tumor / normal / filtered)
# These are the two steps of SCEVAN::pipelineCNA that decide the class, with its default settings.
# Later steps (clonal profile, subclones, plots) are skipped: they need a tumour clone.
a <- commandArgs(TRUE); wd <- normalizePath(a[1]); nc <- as.integer(a[2])
src <- normalizePath(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(src, "common.R")); suppressPackageStartupMessages(library(SCEVAN))
stopifnot(packageVersion("SCEVAN") == "1.0.3")
x <- read_mixture(wd); setwd(wd); RNGkind("Mersenne-Twister", "Inversion", "Rejection"); set.seed(RQ1_SEED)
out <- file.path(wd, "scevan_out"); dir.create(out, showWarnings = FALSE)
pr <- SCEVAN:::preprocessingMtx(x$counts, "mix", par_cores = nc, findConfident = FALSE, ngenes_chr = 5,
                                perc_genes = 0.1, organism = "human", output_dir = out)
classify <- SCEVAN:::classifyTumorCells
if (RQ1_FAST) {
  load_fast(src)
  classify <- swap_calls(classify, loops_over("nonLinSmooth"), quote(.Call("fast_smooth", count_mtx_relat)))
  classify <- with_helpers(classify, list(plotCNA = function(...) invisible(NULL)))
}
cl <- classify(pr$count_mtx_norm, pr$count_mtx_annot, "mix", par_cores = nc, ground_truth = NULL,
                                  norm_cell_names = x$ref, SEGMENTATION_CLASS = TRUE, SMOOTH = TRUE, beta_vega = 0.5,
                                  FIXED_NORMAL_CELLS = FALSE, output_dir = out)
d <- data.frame(cell = colnames(x$counts), class = "filtered")
d$class[d$cell %in% colnames(cl$CNAmat)[-(1:3)]] <- "normal"
d$class[d$cell %in% cl$tum_cells] <- "tumor"
write.table(d, "scevan_calls.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(table(d$class)); cat("R", R.version$major, R.version$minor, "SCEVAN", as.character(packageVersion("SCEVAN")), "\n")
