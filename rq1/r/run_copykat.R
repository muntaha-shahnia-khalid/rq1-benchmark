#!/usr/bin/env Rscript
# CopyKAT on one mixture. Usage: Rscript run_copykat.R <workdir> <n_cores>
# Writes <workdir>/copykat_calls.tsv with columns cell.names, copykat.pred
a <- commandArgs(TRUE); wd <- normalizePath(a[1]); nc <- as.integer(a[2])
src <- normalizePath(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(src, "common.R")); suppressPackageStartupMessages(library(copykat))
stopifnot(packageVersion("copykat") == "1.2.5")
x <- read_mixture(wd); setwd(wd); RNGkind("Mersenne-Twister", "Inversion", "Rejection"); set.seed(RQ1_SEED)
f <- copykat::copykat
if (RQ1_FAST) {
  load_fast(src); skip <- function(...) invisible(NULL)
  f <- swap_calls(f, loops_over("dlm.sm"), quote(.Call("fast_dlm", norm.mat)))
  f <- with_helpers(f, list(convert.all.bins.hg20 = convert_bins, write.table = skip, jpeg = skip, pdf = skip, dev.off = skip,
                            heatmap.3 = skip, legend = skip, par = skip))
}
res <- f(rawmat = x$counts, id.type = "S", ngene.chr = 5, win.size = 25, KS.cut = 0.1, sam.name = "mix",
               distance = "euclidean", norm.cell.names = x$ref, output.seg = "FALSE", plot.genes = "FALSE",
               genome = "hg20", n.cores = nc)
p <- as.data.frame(res$prediction)[, c("cell.names", "copykat.pred")]
write.table(p, "copykat_calls.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(table(p$copykat.pred)); cat("R", R.version$major, R.version$minor, "copykat", as.character(packageVersion("copykat")), "\n")
