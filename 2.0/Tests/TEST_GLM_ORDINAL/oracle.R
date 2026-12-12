# Proportional-odds reference values for TEST_GLM_ORDINAL (not run by the test
# itself; its outputs are committed).  Needs only base R and MASS.
#
# Mirrors what plink2 --glm ordinal omit-ref does, with the conventions of
# ../TEST_GLM_MULTINOMIAL/oracle.py:
# * Levels in natural-sort order (here plain sorting suffices: alpha < beta <
#   delta < gamma).  logit P(y <= k) = theta_k - x'beta, as in MASS::polr.
# * A1 = the ALT alleles, dosages at plink2's 1/16384 resolution, samples with
#   a missing call dropped per variant.
# * On chrX, the SEX covariate is added (1 = male, 2 = female), male haploid
#   calls are coded 0/2, and the non-additive models skip chrX.
# * One row per ALT allele A1, whose (recoded) column(s) are tested, with the
#   other non-constant ALT alleles as additive nuisance predictors.
# * The maximum-likelihood estimate does not exist when a column's per-level
#   ranges are in increasing (or decreasing) order of level: SEP (plink2's
#   SEPARATION) for the likelihood ratio and Wald tests, and for the score test
#   too when the column is a nuisance one.  As in plink2, the omitted allele's
#   count (additive model, multiallelic variant) and the column the
#   genotypic/hethom basis leaves out are checked too.  A constant tested
#   column gives CONST (CONST_ALLELE), and plink2's correlation and VIF checks
#   (defaults 0.999 and 50) CORR and VIF.
# * Fits: MASS::polr for a starting point, then Newton steps with the analytic
#   gradient and a central-difference Hessian of it, until the gradient
#   vanishes to ~1e-10.  So the Hessian, used for the Wald and score
#   statistics and the standard errors (observed information, as in polr and
#   plink2), shares none of plink2's algebra.
#
# Usage: Rscript oracle.R <use covariates: 0/1> <model> <output>
# where <model> is one of add, dominant, recessive, hetonly, genotypic, hethom.
suppressMessages(library(MASS))
args <- commandArgs(TRUE)
use_covar <- args[1] == "1"
model <- args[2]
out_fname <- args[3]
fixture_dir <- "../TEST_GLM_MULTINOMIAL"

phe <- read.table(file.path(fixture_dir, "pheno.txt"), header=TRUE, comment.char="", stringsAsFactors=FALSE)
level_names <- sort(unique(phe$CAT))
y_all <- match(phe$CAT, level_names)
n <- length(y_all)
cov_all <- as.matrix(read.table(file.path(fixture_dir, "covar.txt"), header=TRUE, comment.char="")[, 2:6])
sex_all <- read.table(file.path(fixture_dir, "sex.txt"), header=TRUE, comment.char="")[, 2]

read_variants <- function(fname) {
  con <- if (endsWith(fname, ".gz")) gzfile(fname) else file(fname)
  lines <- readLines(con)
  close(con)
  lines <- lines[!startsWith(lines, "#")]
  lapply(lines, function(ln) {
    t <- strsplit(ln, "\t")[[1]]
    alleles <- c(t[4], strsplit(t[5], ",")[[1]])
    fmt <- strsplit(t[9], ":")[[1]]
    counts <- matrix(0, length(alleles), n)
    cells <- t[10:length(t)]
    for (i in seq_len(n)) {
      parts <- strsplit(cells[i], ":")[[1]]
      if (parts[1] %in% c("./.", ".")) {
        counts[, i] <- NA
      } else if ("DS" %in% fmt) {
        ds <- round(as.numeric(parts[2]) * 16384) / 16384
        counts[2, i] <- ds
        counts[1, i] <- 2 - ds
      } else if (!grepl("/", parts[1])) {
        a <- as.integer(parts[1]) + 1
        counts[a, i] <- counts[a, i] + 2
      } else {
        for (a in as.integer(strsplit(parts[1], "/")[[1]]) + 1) {
          counts[a, i] <- counts[a, i] + 1
        }
      }
    }
    list(chrom=t[1], id=t[3], alleles=alleles, counts=counts)
  })
}
variants <- c(read_variants(file.path(fixture_dir, "mn.vcf.gz")), read_variants(file.path(fixture_dir, "mn_multi.vcf.gz")), read_variants("ord_extra.vcf"))

recode <- function(x) {
  domdev <- ifelse(x > 1, 2 - x, x)
  switch(model,
         dominant=list(pmin(x, 1)),
         recessive=list(ifelse(x < 1, 0, x - 1)),
         hetonly=list(domdev),
         genotypic=list(x, domdev),
         hethom=list(ifelse(x < 1, 0, x - 1), domdev),
         list(x))
}

# yv: class indices 1..K (all present).
ordered_ranges <- function(x, yv) {
  K <- max(yv)
  mn <- sapply(1:K, function(k) min(x[yv == k]))
  mx <- sapply(1:K, function(k) max(x[yv == k]))
  all(mx[-K] <= mn[-1]) || all(mn[-K] >= mx[-1])
}

# Log-likelihood and gradient; par = (theta_1..theta_{K-1}, beta).
loglik <- function(par, X, yv, K) {
  theta <- c(-Inf, par[1:(K - 1)], Inf)
  if (any(diff(theta) <= 0)) return(-Inf)
  eta <- if (ncol(X)) drop(X %*% par[-(1:(K - 1))]) else rep(0, length(yv))
  sum(log(plogis(theta[yv + 1] - eta) - plogis(theta[yv] - eta)))
}
gradient <- function(par, X, yv, K) {
  theta <- c(-Inf, par[1:(K - 1)], Inf)
  eta <- if (ncol(X)) drop(X %*% par[-(1:(K - 1))]) else rep(0, length(yv))
  a <- theta[yv + 1] - eta
  b <- theta[yv] - eta
  p <- plogis(a) - plogis(b)
  ga <- dlogis(a) / p
  gb <- -dlogis(b) / p
  g_theta <- sapply(1:(K - 1), function(k) sum(ga[yv == k]) + sum(gb[yv == k + 1]))
  c(g_theta, if (ncol(X)) -drop(crossprod(X, ga + gb)) else numeric(0))
}
fd_hessian <- function(par, X, yv, K) {
  h <- 1e-5
  m <- length(par)
  H <- matrix(0, m, m)
  for (j in 1:m) {
    e <- rep(0, m)
    e[j] <- h
    H[, j] <- (gradient(par + e, X, yv, K) - gradient(par - e, X, yv, K)) / (2 * h)
  }
  0.5 * (H + t(H))
}
fit <- function(X, yv, K) {
  yf <- factor(yv, levels=1:K, ordered=TRUE)
  start <- c(qlogis(cumsum(tabulate(yv, K))[1:(K - 1)] / length(yv)), rep(0, ncol(X)))
  if (ncol(X)) {
    f <- tryCatch(suppressWarnings(polr(yf ~ X, method="logistic")), error=function(e) NULL)
    if (!is.null(f)) start <- c(f$zeta, coef(f))
  }
  par <- unname(start)
  for (iter in 1:50) {
    g <- gradient(par, X, yv, K)
    if (max(abs(g)) < 1e-10) break
    step <- solve(-fd_hessian(par, X, yv, K), g)
    mult <- 1
    ll <- loglik(par, X, yv, K)
    while (loglik(par + mult * step, X, yv, K) < ll - 1e-12 && mult > 1e-8) mult <- mult / 2
    par <- par + mult * step
  }
  if (max(abs(gradient(par, X, yv, K))) > 1e-7) stop("oracle fit did not converge")
  list(par=par, ll=loglik(par, X, yv, K))
}

fmt <- function(v) sprintf("%.10g", v)
fmt_list <- function(v) paste(ifelse(is.na(v), "NA", fmt(v)), collapse=",")

out <- file(out_fname, "w")
cat("#ID\tA1\tOBS_CT\tDF\tLRT\tSCORE\tWALD\tBETA\tSE\n", file=out)
for (v in variants) {
  if (v$chrom == "X" && model != "add") next
  nm <- !is.na(v$counts[1, ])
  present <- sort(unique(y_all[nm]))
  yv <- match(y_all[nm], present)
  K <- length(present)
  z <- NULL
  if (use_covar) z <- cov_all[nm, , drop=FALSE]
  if (v$chrom == "X") z <- cbind(z, sex_all[nm])
  base <- if (is.null(z)) matrix(0, sum(nm), 0) else scale(z)
  alt_counts <- v$counts[-1, nm, drop=FALSE]
  na_slots <- rep(NA, length(recode(alt_counts[1, ])))
  for (a in seq_len(nrow(alt_counts))) {
    emit <- function(df, lr, score, wald, betas, ses) {
      cat(v$id, "\t", v$alleles[a + 1], "\t", sum(nm), "\t", df, "\t", lr, "\t", score, "\t", wald, "\t", fmt_list(betas), "\t", fmt_list(ses), "\n", sep="", file=out)
    }
    nuisance <- list()
    for (b in seq_len(nrow(alt_counts))) {
      if (b != a && min(alt_counts[b, ]) != max(alt_counts[b, ])) nuisance[[length(nuisance) + 1]] <- alt_counts[b, ]
    }
    tested <- recode(alt_counts[a, ])
    if (any(sapply(tested, function(cc) min(cc) == max(cc)))) {
      emit("NA", "CONST", "CONST", "CONST", na_slots, na_slots)
      next
    }
    # plink2's correlation / VIF check on the non-intercept predictors
    preds <- base
    for (cc in c(nuisance, tested)) preds <- cbind(preds, cc)
    if (ncol(preds) > 1) {
      cm <- cor(preds)
      if (any(abs(cm[upper.tri(cm)]) > 0.999)) {
        emit("NA", "CORR", "CORR", "CORR", na_slots, na_slots)
        next
      }
      if (kappa(cm, exact=TRUE) > 1e14 || max(diag(solve(cm))) > 50) {
        emit("NA", "VIF", "VIF", "VIF", na_slots, na_slots)
        next
      }
    }
    if (any(sapply(nuisance, ordered_ranges, yv))) {
      emit("NA", "SEP", "SEP", "SEP", na_slots, na_slots)
      next
    }
    sep_cols <- tested
    if (model == "add" && nrow(alt_counts) > 1) sep_cols[[length(sep_cols) + 1]] <- v$counts[1, nm]
    if (model %in% c("genotypic", "hethom")) {
      x <- alt_counts[a, ]
      sep_cols[[length(sep_cols) + 1]] <- if (model == "genotypic") ifelse(x < 1, 0, x - 1) else x
    }
    tested_sep <- any(sapply(sep_cols, ordered_ranges, yv))
    X0 <- base
    for (cc in nuisance) X0 <- cbind(X0, cc - mean(cc))
    X1 <- X0
    for (cc in tested) X1 <- cbind(X1, cc - mean(cc))
    nt <- length(tested)
    f0 <- fit(X0, yv, K)
    start <- c(f0$par, rep(0, nt))
    idx <- length(start) - nt + seq_len(nt)
    g <- gradient(start, X1, yv, K)
    score <- sum(g * solve(-fd_hessian(start, X1, yv, K), g))
    if (tested_sep) {
      emit(nt, "SEP", fmt(score), "SEP", na_slots, na_slots)
      next
    }
    f1 <- fit(X1, yv, K)
    V <- solve(-fd_hessian(f1$par, X1, yv, K))
    gam <- f1$par[idx]
    wald <- sum(gam * solve(V[idx, idx, drop=FALSE], gam))
    emit(nt, fmt(2 * (f1$ll - f0$ll)), fmt(score), fmt(wald), gam, sqrt(diag(V)[idx]))
  }
}
close(out)
