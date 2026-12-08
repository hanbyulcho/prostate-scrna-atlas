# Code release header: computes the CNV score of each luminal cluster from its pseudobulk expression (cluster_cnv_score). Methods: Copy-number inference.
# Input: all_cells_metadata.csv and all_cells_integrated.h5ad of the data deposit, and genes.gtf of the 10x Genomics reference GRCh38-2020-A (the script checks its md5).
# Output: cnv_score.csv with cluster_id, library_id, batch_group, reference, n_genes_used, n_segments and cluster_cnv_score.
# Scores are written with 17 significant digits. The deposited cluster_cnv_score holds the same values with 15.
# Cluster pseudobulk = the summed raw counts of all cells of a cluster_id, including cells outside the luminal objects (815 clusters).
# Clusters are ordered by library_id, then cluster number, as in the run. The 13 MT- genes are dropped before TMM (edgeR).
# Batch correction: limma removeBatchEffect on log2(CPM + 1), with study_id as batch, keeps the differences between five batch-correction groups (batch_group).
# These are ERG and ETV (ETS call), mCRPC, and the other clusters of primary tumor or of normal, benign or BPH samples.
# ETS call outside mCRPC samples: ERG CPM at or above its cutoff, otherwise ETV1 CPM at or above its cutoff (as luminal_labels.py).
# Reference clusters: the 169 clusters of normal and benign samples without an ETS call (54 samples).
# The CNV reference averages their corrected profiles within each sample, then over samples.
# Per cluster, genes with corrected log2(CPM + 1) above 2 in cluster and reference are kept.
# Their log2 fold change over the reference is median-centered, then smoothed and segmented with DNAcopy defaults after set.seed(1).
# Score = mean absolute segment mean, weighted by the genes in each segment. Run with R 4.1.3 and the packages of env/r413.
# Usage: Rscript cnv_score.R all_cells_metadata.csv all_cells_integrated.h5ad genes.gtf <output folder>
.libPaths(c("<R_LIBRARY>", .Library))   # the R 4.1.3 library of env/r413
suppressPackageStartupMessages({ library(data.table); library(rhdf5); library(Matrix); library(edgeR); library(limma); library(DNAcopy) })
args <- commandArgs(TRUE)
if (length(args) != 4L) stop("Usage: Rscript cnv_score.R all_cells_metadata.csv all_cells_integrated.h5ad genes.gtf <output folder>")
META <- args[1]; H5 <- args[2]; GTF <- args[3]; OUT <- args[4]
ERG_CUT <- 51.47405547702239        # ERG CPM cutoff, as luminal_labels.py
ETV1_CUT <- 37.18005452107064       # ETV1 CPM cutoff, as luminal_labels.py
GTF_MD5 <- "97d0768dced6086008e6e2eee49e5665"   # genes.gtf of refdata-gex-GRCh38-2020-A, the copy used
SEED <- 1L; CHUNK <- 10000L         # set.seed(1) before each segment; cells per read of X

## clusters, their batch-correction group and the reference
M <- fread(META, select = c("cell_id", "library_id", "study_id", "disease_state", "cluster_id", "cluster_erg_cpm", "cluster_etv1_cpm"),
           colClasses = "character")[cluster_id != ""]
K <- unique(M[, .(cluster_id, library_id, study_id, disease_state, erg = as.numeric(cluster_erg_cpm), etv1 = as.numeric(cluster_etv1_cpm))])
stopifnot(!anyDuplicated(K$cluster_id), !anyNA(K$erg), !anyNA(K$etv1),
          all(K$disease_state %in% c("normal", "benign", "BPH", "primary_tumor", "mCRPC")))
K <- K[order(library_id, as.integer(sub(".*_c", "", cluster_id)))]
call <- ifelse(K$disease_state == "mCRPC", "none", ifelse(K$erg >= ERG_CUT, "ERG", ifelse(K$etv1 >= ETV1_CUT, "ETV", "none")))
K[, batch_group := ifelse(call != "none", call, ifelse(disease_state == "mCRPC", "mCRPC",
                          ifelse(disease_state == "primary_tumor", "primary_other", "non_tumor_other")))]
K[, reference := disease_state %in% c("normal", "benign") & call == "none"]

## genes: positions from the GTF, in Cell Ranger feature order (= the h5ad var order); seqnames levels in order of appearance
stopifnot(unname(tools::md5sum(GTF)) == GTF_MD5)
nhdr <- 0L; con <- file(GTF, "r"); while (startsWith(readLines(con, 1L), "#")) nhdr <- nhdr + 1L; close(con)
g <- fread(GTF, sep = "\t", header = FALSE, skip = nhdr, select = c(1L, 3L, 4L, 5L, 9L), quote = "",
           col.names = c("seqname", "type", "start", "end", "attr"))
lev <- unique(g$seqname); g <- g[type == "gene"]
chr <- data.frame(seqnames = factor(g$seqname, levels = lev), start = as.integer(g$start), end = as.integer(g$end),
                  gene_id = sub('.*gene_id "([^"]+)".*', "\\1", g$attr), gene_name = sub('.*gene_name "([^"]+)".*', "\\1", g$attr),
                  stringsAsFactors = FALSE)
stopifnot(!anyNA(chr$start), !any(grepl("gene_id|gene_name", chr$gene_id)), !any(grepl("gene_name", chr$gene_name)))
stopifnot(identical(as.vector(h5read(H5, "var/gene_ids")), chr$gene_id), h5readAttributes(H5, "X")[["encoding-type"]] == "csr_matrix")

## pseudobulk counts (genes x clusters), read in blocks of CHUNK cells
cells <- as.vector(h5read(H5, "obs/_index")); ip <- as.vector(h5read(H5, "X/indptr", bit64conversion = "double"))
col_of_row <- match(M$cluster_id[match(cells, M$cell_id)], K$cluster_id)
stopifnot(sum(!is.na(col_of_row)) == nrow(M))
P <- sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(nrow(chr), nrow(K)))
for (s in seq(1L, length(cells), by = CHUNK)) {
  e <- min(s + CHUNK - 1L, length(cells)); n <- ip[e + 1L] - ip[s]
  if (all(is.na(col_of_row[s:e])) || n == 0) next
  ix <- as.vector(h5read(H5, "X/indices", start = ip[s] + 1, count = n)); x <- as.vector(h5read(H5, "X/data", start = ip[s] + 1, count = n))
  rw <- rep(s:e, diff(ip[s:(e + 1L)])); k <- !is.na(col_of_row[rw])
  P <- P + sparseMatrix(i = ix[k] + 1L, j = col_of_row[rw[k]], x = as.numeric(x[k]), dims = dim(P))
}
counts <- as.matrix(P); rm(P)
dimnames(counts) <- list(make.unique(chr$gene_name), K$cluster_id)

## normalization, batch correction and reference
counts <- counts[!grepl("^MT-", rownames(counts)), , drop = FALSE]
dge <- calcNormFactors(DGEList(counts = counts))
logcpm <- log2(cpm(dge) + 1)
group <- as.factor(K$batch_group)
crt <- removeBatchEffect(logcpm, batch = K$study_id, design = model.matrix(~group))
cols <- which(K$reference)
w <- 1 / as.vector(table(K$library_id[cols])[K$library_id[cols]]); w <- w / sum(w)
ref <- drop(crt[, cols, drop = FALSE] %*% w); names(ref) <- rownames(crt)

## segment and score each cluster
quiet <- function(expr) withCallingHandlers(expr, warning = function(wn) {   # DNAcopy notes genes that share a start position
  if (grepl("repeated maploc", conditionMessage(wn))) invokeRestart("muffleWarning") })
score <- function(id) {
  tmp <- cbind(crt[, id], ref)
  tmp <- tmp[tmp[, 1] > 2 & tmp[, 2] > 2, , drop = FALSE]
  tmp <- tmp[rownames(tmp) %in% chr$gene_name, , drop = FALSE]
  loc <- chr[match(rownames(tmp), chr$gene_name), ]
  dif <- tmp[, 1] - tmp[, 2]; dif <- dif - median(dif)
  sm <- quiet(smooth.CNA(CNA(cbind(dif), loc$seqnames, loc$start, data.type = "logratio", sampleid = id)))
  set.seed(SEED); o <- quiet(segment(sm, verbose = 0))$output
  c(nrow(sm), nrow(o), sum(o$num.mark * abs(o$seg.mean)) / sum(o$num.mark))
}
S <- t(vapply(K$cluster_id, score, numeric(3)))
res <- data.frame(cluster_id = K$cluster_id, library_id = K$library_id, batch_group = K$batch_group, reference = K$reference,
                  n_genes_used = as.integer(S[, 1]), n_segments = as.integer(S[, 2]), cluster_cnv_score = sprintf("%.17g", S[, 3]))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
f <- file.path(OUT, "cnv_score.csv"); tmp <- paste0(f, ".tmp")
fwrite(res, tmp); stopifnot(nrow(fread(tmp)) == nrow(res), file.rename(tmp, f))
cat(nrow(res), "clusters;", sum(K$reference), "reference clusters in", length(unique(K$library_id[cols])), "samples\n")
