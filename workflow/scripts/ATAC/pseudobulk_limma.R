# limma-voom test of aPT versus PT on donor x state pseudobulks, shared by
# pt_apt_pseudobulk_da.R and DAdiagnostics/da_diagnostics_limma.R.
# TMM factors are computed on promoter peaks and applied to all peaks (library sizes stay whole-matrix);
# the model is ~ donor + state (+ centred covariates), so the state effect is a within-donor comparison.

# The R images have no R.utils, so gzipped tables are read through zcat
fread_gz <- function(path, ...) {
  if (grepl("\\.gz$", path)) data.table::fread(cmd = paste("zcat", shQuote(path)), ...) else data.table::fread(path, ...)
}

read_pseudobulk <- function(counts_path, samples_path) {
  m <- fread_gz(counts_path, nThread = 4)
  peaks <- m$peak
  m <- as.matrix(m[, -1])
  rownames(m) <- peaks
  s <- data.table::fread(samples_path)
  stopifnot(identical(colnames(m), s$pseudobulk))
  s[, `:=`(donor = factor(donor), state = factor(state, levels = c("PT", "aPT")))]
  list(counts = m, samples = s)
}

call_direction <- function(tt, fdr_max, log2fc_min) {
  data.table::fifelse(tt$adj.P.Val < fdr_max & tt$logFC > log2fc_min, "aPT-open",
    data.table::fifelse(tt$adj.P.Val < fdr_max & tt$logFC < -log2fc_min, "PT-open", "ns"))
}

run_pseudobulk_limma <- function(counts, samples, is_promoter, covariates = character()) {
  covs <- samples[, ..covariates]
  for (cv in covariates) data.table::set(covs, j = cv, value = covs[[cv]] - mean(covs[[cv]]))
  design <- model.matrix(reformulate(c("donor", "state", covariates)),
                         data = cbind(samples[, .(donor, state)], covs))
  dge <- edgeR::DGEList(counts)
  # TMM assumes that most features do not differ between groups. Between PT and aPT about a third of the tested
  # peaks differ, mostly PT-open distal/intronic peaks, so TMM on all peaks absorbs part of that real change.
  # Promoter peaks are used as a reference set expected to change less between states. Check (17 Nov 2026,
  # PT/aPT): TMM on all peaks gave the same peak ranking (Spearman rho of logFC 0.9997, no direction flips) and
  # shifted logFC by about -0.1 (aPT-open 18,088 -> 14,430; PT-open 25,697 -> 32,945).
  dge$samples$norm.factors <- edgeR::calcNormFactors(edgeR::DGEList(counts[is_promoter, ]),
                                                     method = "TMM")$samples$norm.factors
  v <- limma::voom(dge, design)
  fit <- limma::eBayes(limma::lmFit(v, design))
  tt <- data.table::as.data.table(
    limma::topTable(fit, coef = "stateaPT", number = Inf, sort.by = "none", confint = TRUE),
    keep.rownames = "peak"
  )
  list(table = tt[, .(peak, logFC, CI.L, CI.R, AveExpr, t, P.Value, adj.P.Val)], v = v,
       df_prior = fit$df.prior, df_residual = fit$df.residual[1])
}
