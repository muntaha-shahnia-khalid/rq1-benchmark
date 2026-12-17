# Shared by run_copykat.R and run_scevan.R
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
RQ1_SEED <- 1234L  # fixed seed for every mixture
# The packages' slowest helpers are replaced by faster code with the same arithmetic, and drawing and text
# output that the calls do not use are skipped. Set RQ1_ORIGINAL=1 to run the untouched package code;
# scripts/check_fast_r.py compares the two, cell by cell.
RQ1_FAST <- Sys.getenv("RQ1_ORIGINAL") != "1"

read_mixture <- function(wd) {
  m <- as.matrix(Matrix::readMM(file.path(wd, "counts.mtx")))
  rownames(m) <- readLines(file.path(wd, "genes.txt")); colnames(m) <- readLines(file.path(wd, "cells.txt"))
  m <- m[!duplicated(rownames(m)), , drop = FALSE]; storage.mode(m) <- "integer"
  list(counts = m, ref = readLines(file.path(wd, "reference_cells.txt")))
}

load_fast <- function(src) {
  so <- file.path(src, paste0("fast", .Platform$dynlib.ext))
  if (!file.exists(so)) {  # compile once, in a private folder, then move into place
    Sys.setenv(PATH = paste(normalizePath(file.path(R.home(), "..", "..", "bin"), mustWork = FALSE), Sys.getenv("PATH"), sep = .Platform$path.sep))
    d <- tempfile(); dir.create(d); file.copy(file.path(src, "fast.c"), d)
    system2(file.path(R.home("bin"), "R"), c("CMD", "SHLIB", shQuote(file.path(d, "fast.c"))), stdout = FALSE, stderr = FALSE,
            env = "PKG_CFLAGS=-O3")
    file.copy(file.path(d, basename(so)), paste0(so, Sys.getpid())); file.rename(paste0(so, Sys.getpid()), so)
  }
  dyn.load(so)
  parDist <- function(x, method = "euclidean", ...) {
    stopifnot(method == "euclidean"); storage.mode(x) <- "double"
    structure(.Call("fast_dist", x), Size = nrow(x), Labels = rownames(x), Diag = FALSE, Upper = FALSE, method = "euclidean", class = "dist")
  }
  assignInNamespace("parDist", parDist, ns = "parallelDist")
}

# copykat's convert.all.bins.hg20 with column medians from matrixStats
convert_bins <- function(DNA.mat, RNA.mat, n.cores) {
  anno <- get("full.anno", asNamespace("copykat")); DNA <- DNA.mat[-which(DNA.mat$chrom == 24), ]
  end <- DNA$chrompos; start <- c(0, end[-length(end)])
  by <- lapply(split(seq_len(nrow(anno)), anno$chromosome_name), function(i)
    list(mid = 0.5 * (anno$start_position[i] + anno$end_position[i]), g = anno$hgnc_symbol[i]))
  M <- as.matrix(RNA.mat[, 8:ncol(RNA.mat)]); dimnames(M) <- NULL; rows <- split(seq_len(nrow(M)), RNA.mat$hgnc_symbol)
  hit <- lapply(seq_len(nrow(DNA)), function(i) { b <- by[[as.character(DNA$chrom[i])]]
    g <- b$g[which(b$mid <= end[i] & b$mid >= start[i])]; sort(unlist(rows[intersect(g, names(rows))], use.names = FALSE)) })
  none <- lengths(hit) == 0; out <- matrix(NA_real_, nrow(DNA), ncol(M))
  for (i in which(!none)) out[i, ] <- if (length(hit[[i]]) == 1) M[hit[[i]], ] else matrixStats::colMedians(M, rows = hit[[i]])
  ok <- which(!none); for (i in which(none)) { d <- abs(ok - i); out[i, ] <- out[ok[which(d == min(d))[1]], ] }
  colnames(out) <- colnames(RNA.mat)[8:ncol(RNA.mat)]
  list(DNA.adj = DNA, RNA.adj = cbind(DNA[, 1:3], as.data.frame(out, check.names = FALSE)))
}

# replace calls inside a function body: test(call) decides, new is the replacement
swap_calls <- function(f, test, new) {
  n <- 0; go <- function(e) { if (!is.call(e)) return(e); if (test(e)) { n <<- n + 1; return(new) }
    as.call(lapply(as.list(e), function(z) if (missing(z)) z else go(z))) }
  b <- go(body(f)); stopifnot(n >= 1); body(f) <- b; f
}
loops_over <- function(fun) function(e) identical(deparse(e[[1]]), "parallel::mclapply") && any(sapply(as.list(e), identical, as.name(fun)))

# run a package function with some helpers replaced, leaving the package itself untouched
with_helpers <- function(f, helpers) { e <- list2env(helpers, parent = environment(f)); environment(f) <- e; f }
