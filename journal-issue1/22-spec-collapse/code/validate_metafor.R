# Part C: reference values from metafor on a seeded sample of corpus analyses + dat.bcg.
# usage: Rscript validate_metafor.R <work dir> <results dir>
Sys.setenv(RENV_CONFIG_SYNCHRONIZED_CHECK = "FALSE")
suppressMessages(library(metafor)); suppressMessages(library(metadat))
args <- commandArgs(TRUE); work <- args[1]; res <- args[2]
st <- read.csv(file.path(work, "study_effects.csv"))
an <- read.csv(file.path(work, "analyses_all.csv"))
an <- an[an$eligible %in% c(TRUE, "True"), ]
set.seed(20261209)
ids <- sample(an$ma_id, 60)
sets <- lapply(ids, function(i) { d <- st[st$ma_id == i, ]; list(id = i, y = d$y, v = d$v) })
b <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg)
write.csv(data.frame(y = as.numeric(b$yi), v = as.numeric(b$vi)), file.path(work, "bcg_yv.csv"), row.names = FALSE)
sets[[length(sets) + 1]] <- list(id = "dat.bcg", y = as.numeric(b$yi), v = as.numeric(b$vi))
rows <- list()
for (s in sets) {
  for (est in c("REML", "DL", "PM")) {
    f <- tryCatch(rma(s$y, s$v, method = est, control = list(maxiter = 1000, stepadj = 0.5)), error = function(e) NULL)
    if (is.null(f)) next
    kn <- rma(s$y, s$v, method = est, test = "knha", control = list(maxiter = 1000, stepadj = 0.5))
    ah <- rma(s$y, s$v, method = est, test = "adhoc", control = list(maxiter = 1000, stepadj = 0.5))
    rows[[length(rows) + 1]] <- data.frame(id = s$id, k = length(s$y), est = est, tau2 = f$tau2, mu = as.numeric(f$beta),
      wald_lo = f$ci.lb, wald_hi = f$ci.ub, knha_lo = kn$ci.lb, knha_hi = kn$ci.ub, adhoc_lo = ah$ci.lb, adhoc_hi = ah$ci.ub)
  }
  for (sd in c("left", "right")) {
    tf <- tryCatch(trimfill(rma(s$y, s$v, method = "REML"), estimator = "L0", side = sd), error = function(e) NULL)
    if (!is.null(tf)) rows[[length(rows) + 1]] <- data.frame(id = s$id, k = length(s$y), est = paste0("TF_", sd),
      tau2 = tf$tau2, mu = as.numeric(tf$beta), wald_lo = tf$ci.lb, wald_hi = tf$ci.ub, knha_lo = tf$k0, knha_hi = NA, adhoc_lo = NA, adhoc_hi = NA)
  }
}
out <- do.call(rbind, rows)
write.csv(out, file.path(res, "metafor_reference.csv"), row.names = FALSE)
writeLines(c(paste("metafor", as.character(packageVersion("metafor"))), R.version.string), file.path(res, "metafor_version.txt"))
cat("rows", nrow(out), "\n")
