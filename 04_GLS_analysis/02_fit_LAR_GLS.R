#!/usr/bin/env Rscript
# GLS sensitivity for genus stem-age KDE-LAR. R dependency: nlme.
# Uses ORIGINAL quadratic time structure; no spline terms.
# CAR(1) treats time_ma as continuous (appropriate for 0.1,1,2,... grid),
# but 0.1-Ma KDE curve rows are NOT independent biological observations.

args <- commandArgs(trailingOnly = TRUE)
arg <- function(nm, default=NULL) {
  at <- which(args == paste0('--', nm))
  if (length(at)) {
    if (at[length(at)] == length(args)) stop('Missing value for --', nm)
    return(args[at[length(at)] + 1])
  }
  default
}
root <- arg('lar-dir', 'genus_LAR_results')
outdir <- arg('outdir', 'LAR_GLS_results')
sigmas <- as.numeric(strsplit(arg('sigmas', '1'), ',', fixed=TRUE)[[1]])
bins <- as.numeric(strsplit(arg('bins', '1,2,3,4,5'), ',', fixed=TRUE)[[1]])
include_0p1 <- tolower(arg('include-0p1', 'false')) %in% c('true','yes','1')
if (include_0p1) bins <- unique(c(0.1, bins))
min_n <- as.integer(arg('min-n', '20'))
lb_lag_arg <- as.integer(arg('lb-lag', '10'))
if (any(!is.finite(sigmas)) || any(!is.finite(bins)) || any(sigmas<=0) || any(bins<=0)) stop('Bad sigmas/bins')
if (!requireNamespace('nlme', quietly=TRUE)) stop('Install nlme: conda install -c conda-forge r-nlme')
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)

fmt <- function(x) gsub('\\.', 'p', sprintf('%g', x))
zscore <- function(x) {
  s <- stats::sd(x)
  if (!is.finite(s) || s < 1e-12) return(rep(NA_real_, length(x)))
  as.numeric((x - mean(x)) / s)
}
fit_gls <- function(form, dat) {
  tryCatch(nlme::gls(as.formula(form), data=dat,
      correlation=nlme::corCAR1(form=~time_ma),
      method='ML', na.action=na.fail,
      control=nlme::glsControl(maxIter=200, msMaxIter=200, opt='optim')),
      error=function(e) { message('[FIT ERROR] ', form, ': ', conditionMessage(e)); NULL })
}
aicc <- function(m) {
  if (is.null(m)) return(NA_real_)
  K <- attr(stats::logLik(m), 'df')
  n <- stats::nobs(m)
  if (!is.finite(K) || n <= K+1) return(NA_real_)
  stats::AIC(m) + 2*K*(K+1)/(n-K-1)
}
# Consistent correlation-matrix-weighted pseudo-R2 for all models in each comparison.
# Formula is descriptive, NOT standard independent-error adjusted R2.
pseudo_adj <- function(fits, dat, ycol) {
  n <- nrow(dat)
  if (n > 400) return(rep(NA_real_, length(fits)))
  R <- tryCatch(nlme::corMatrix(fits[[3]]$modelStruct$corStruct), error=function(e) NULL)
  if (is.null(R)) return(rep(NA_real_, length(fits)))
  if (is.list(R)) R <- R[[1]]
  if (nrow(R) != n) return(rep(NA_real_, length(fits)))
  U <- tryCatch(chol(R), error=function(e) NULL)
  if (is.null(U)) return(rep(NA_real_, length(fits)))
  qf <- function(v) sum(forwardsolve(t(U), v)^2)
  invr <- function(v) backsolve(U, forwardsolve(t(U), v))
  y <- dat[[ycol]]
  one <- rep(1,n)
  ybar_w <- sum(invr(one)*y)/sum(invr(one)*one)
  tss <- qf(y - ybar_w)
  if (tss <= 1e-12) return(rep(NA_real_, length(fits)))
  vapply(fits, function(m) {
    e <- as.numeric(y - stats::predict(m))
    r2 <- 1-qf(e)/tss
    p <- length(stats::coef(m))
    1-(1-r2)*(n-1)/(n-p)
  }, numeric(1))
}
neff_mean <- function(m, dat) {
  phi <- tryCatch(as.numeric(stats::coef(m$modelStruct$corStruct, unconstrained=FALSE))[1], error=function(e) NA_real_)
  n <- nrow(dat)
  if (!is.finite(phi) || phi < 0 || phi >= 1) return(c(phi, NA_real_))
  if (n <= 1) return(c(phi, NA_real_))
  dt <- stats::median(diff(dat$time_ma))
  lag <- seq_len(n-1)
  den <- n + 2 * sum((n-lag) * phi^(dt*lag))
  c(phi, n*n/den)
}
responses <- c('moss_LAR','liver_LAR')
results <- list(); idx <- 0L
for (sigma in sigmas) {
  for (width in bins) {
    file <- file.path(root, paste0('sigma_',fmt(sigma),'Ma'), paste0('LAR_GLS_',fmt(width),'Ma.csv'))
    if (!file.exists(file)) { message('[SKIP missing] ',file); next }
    raw <- read.csv(file, check.names=FALSE)
    for (resp in responses) {
      idx <- idx+1L
      tag <- paste(resp, sigma, width, sep='|')
      base <- data.frame(response=resp,sigma_ma=sigma,bin_ma=width,status='NOT_RUN',n=NA_integer_,
            covariates='', beta=NA_real_,SE=NA_real_,CI_low=NA_real_,CI_high=NA_real_,
            p_gls=NA_real_,LRT=NA_real_,LRT_p=NA_real_,AIC_M0=NA_real_,AIC_M1=NA_real_,
            AIC_M2=NA_real_,deltaAIC_M2minusM1=NA_real_,AICc_M2=NA_real_,
            deltaAICc_M2minusM1=NA_real_,adjPseudoR2_M1=NA_real_,adjPseudoR2_M2=NA_real_,
            delta_adjPseudoR2=NA_real_,rho_CAR1_per_Ma=NA_real_,
            Neff_mean_DESCRIPTIVE=NA_real_,ACF1_normalized=NA_real_,LB_lag=NA_integer_,
            LB_p=NA_real_,ordinary_LM_adjR2_SUPPLEMENT=NA_real_,stringsAsFactors=FALSE)
      if (!all(c('time_ma',resp,'angio_LAR','fern_gymno_LAR') %in% names(raw))) {
        base$status <- 'MISSING_COLUMNS'; results[[idx]]<-base; next
      }
      dat <- raw[,unique(c('time_ma',resp,'angio_LAR','fern_gymno_LAR',intersect(c('temperature','kpg'),names(raw)))),drop=FALSE]
      dat[] <- lapply(dat, as.numeric)
      dat <- dat[stats::complete.cases(dat),,drop=FALSE]
      dat <- dat[order(dat$time_ma),,drop=FALSE]
      base$n <- nrow(dat)
      if (nrow(dat) < min_n) {
        base$status <- 'TOO_FEW_BINS'; results[[idx]]<-base; next
      }
      dat$y_z <- zscore(dat[[resp]])
      dat$angio_z <- zscore(dat[['angio_LAR']])
      dat$other_z <- zscore(dat[['fern_gymno_LAR']])
      if (any(!is.finite(dat$y_z)) || any(!is.finite(dat$angio_z)) || any(!is.finite(dat$other_z))) {
        base$status <- 'ZERO_VARIANCE'; results[[idx]]<-base; next
      }
      dat$t_c <- (dat$time_ma - mean(dat$time_ma)) / 100
      covars <- c('other_z')
      if ('temperature' %in% names(dat) && stats::sd(dat$temperature)>1e-12) {
        dat$temp_z <- zscore(dat$temperature); covars <- c(covars,'temp_z')
      }
      if ('kpg' %in% names(dat) && stats::sd(dat$kpg)>1e-12) covars <- c(covars,'kpg')
      base$covariates <- paste(covars,collapse='+')
      m0s <- 'y_z ~ t_c + I(t_c^2)'
      m1s <- paste(m0s, paste(covars,collapse=' + '), sep=' + ')
      m2s <- paste(m1s, 'angio_z', sep=' + ')
      m0 <- fit_gls(m0s, dat)
      m1 <- fit_gls(m1s, dat)
      m2 <- fit_gls(m2s, dat)
      if (any(vapply(list(m0,m1,m2),is.null,logical(1)))) {
        base$status <- 'FIT_FAILED'; results[[idx]]<-base; next
      }
      # This catches severe coefficient-identifiability problems separately from successful convergence.
      stab <- summary(m2)$tTable
      if (!'angio_z' %in% rownames(stab)) {
        base$status <- 'COEF_MISSING'; results[[idx]]<-base; next
      }
      r <- stab['angio_z',]
      npar <- length(stats::coef(m2))
      df <- nrow(dat)-npar
      ci <- as.numeric(r['Value']) + c(-1,1) * qt(.975, df) * as.numeric(r['Std.Error'])
      ll1 <- as.numeric(stats::logLik(m1)); ll2 <- as.numeric(stats::logLik(m2))
      lrt <- max(0,2*(ll2-ll1)); lrt_p <- stats::pchisq(lrt,df=1,lower.tail=FALSE)
      ne <- neff_mean(m2, dat)
      resid_n <- as.numeric(stats::residuals(m2,type='normalized'))
      acf1 <- as.numeric(stats::acf(resid_n,plot=FALSE,lag.max=1)$acf[2])
      lag <- min(lb_lag_arg,max(2L, floor(nrow(dat)/5)))
      bp <- stats::Box.test(resid_n, lag=lag, type='Ljung-Box', fitdf=1)$p.value
      pr <- pseudo_adj(list(m0,m1,m2), dat, 'y_z')
      lmfit <- tryCatch(stats::lm(as.formula(m2s),data=dat),error=function(e) NULL)
      base$status <- 'OK'
      base$beta <- as.numeric(r['Value']); base$SE <- as.numeric(r['Std.Error'])
      base$CI_low <- ci[1]; base$CI_high <- ci[2]
      base$p_gls <- as.numeric(r['p-value']); base$LRT <- lrt; base$LRT_p <- lrt_p
      base$AIC_M0 <- stats::AIC(m0); base$AIC_M1 <- stats::AIC(m1); base$AIC_M2 <- stats::AIC(m2)
      base$deltaAIC_M2minusM1 <- base$AIC_M2-base$AIC_M1
      base$AICc_M2 <- aicc(m2); base$deltaAICc_M2minusM1 <- aicc(m2)-aicc(m1)
      base$adjPseudoR2_M1 <- pr[2]; base$adjPseudoR2_M2 <- pr[3]
      base$delta_adjPseudoR2 <- pr[3]-pr[2]
      base$rho_CAR1_per_Ma <- ne[1]; base$Neff_mean_DESCRIPTIVE <- ne[2]
      base$ACF1_normalized <- acf1; base$LB_lag <- lag; base$LB_p <- bp
      base$ordinary_LM_adjR2_SUPPLEMENT <- if (is.null(lmfit)) NA_real_ else summary(lmfit)$adj.r.squared
      results[[idx]]<-base
      cat(sprintf('[OK] %-10s sigma=%g bin=%g N=%d beta=%+.4f GLS_P=%.3g LRT_P=%.3g LB_P=%.3g\n',
            resp,sigma,width,nrow(dat),base$beta,base$p_gls,lrt_p,bp))
    }
  }
}
if (!length(results)) stop('No input tables found. Check --lar-dir and --sigmas')
all <- do.call(rbind,results)
write.csv(all,file.path(outdir,'LAR_GLS_model_sensitivity.csv'),row.names=FALSE)
cat('\nOutput: ',file.path(outdir,'LAR_GLS_model_sensitivity.csv'),'\n',sep='')
cat('WARNING: 0.1-Ma rows are overlapping-kernel values, NOT independent biological replicates.\n')
cat('WARNING: mean-equivalent effective N is not regression coefficient degrees of freedom.\n')
cat('WARNING: p-values/LRT remain model-based and require residual/autocorrelation diagnostics.\n')
