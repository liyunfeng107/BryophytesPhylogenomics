#!/usr/bin/env Rscript
# Genus stem-age KDE-LAR: parametric bootstrap LRT for nested nlme::gls CAR(1) models.
# Mimics 02_fit_LAR_GLS.R (ML, same covariates, standardized response / predictors).
# Null simulations use the estimated M1 Gaussian covariance, re-fit M1 and M2.
# Important: bootstrap p is CONDITIONAL on the fitted CAR(1) null, not model-free.

argv <- commandArgs(trailingOnly=TRUE)
arg <- function(nm, default=NULL) {
  where <- which(argv == paste0('--',nm))
  if (length(where)==0L) return(default)
  i <- tail(where,1)
  if (i >= length(argv)) stop('Missing value after --', nm)
  argv[i+1L]
}
input_dir <- arg('lar-dir','genus_LAR_results')
outdir <- arg('outdir','LAR_CAR1_bootstrap')
sigmas <- as.numeric(strsplit(arg('sigmas','1'),',',fixed=TRUE)[[1]])
bins <- as.numeric(strsplit(arg('bins','3,4'),',',fixed=TRUE)[[1]])
responses <- strsplit(arg('responses','moss_LAR,liver_LAR'),',',fixed=TRUE)[[1]]
B <- as.integer(arg('B','199'))
seed <- as.integer(arg('seed','2026'))
lb_lag_arg <- as.integer(arg('lb-lag','10'))
if (!requireNamespace('nlme',quietly=TRUE)) stop('Install nlme in R environment')
if (any(!is.finite(c(sigmas,bins))) || any(c(sigmas,bins)<=0) || !is.finite(B) || B<1L || !is.finite(seed)) stop('Bad arguments')
if (!all(responses %in% c('moss_LAR','liver_LAR'))) stop('Invalid responses')
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
fmt <- function(x) gsub('\\.','p',sprintf('%g',x))
zs <- function(x) {
  s <- stats::sd(x)
  if (!is.finite(s) || s < 1e-12) stop('Zero variance in a modeled variable')
  as.numeric((x-mean(x))/s)
}
fit <- function(f,dat) {
  tryCatch(nlme::gls(f, data=dat, correlation=nlme::corCAR1(form=~time_ma),
    method='ML', na.action=na.fail,
    control=nlme::glsControl(maxIter=200,msMaxIter=200,opt='optim')),
    error=function(e) e)
}
get_lb <- function(model, n) {
  if (inherits(model,'error')) return(NA_real_)
  resid <- tryCatch(as.numeric(stats::residuals(model,type='normalized')),error=function(e) numeric())
  if (length(resid)!=n || any(!is.finite(resid))) return(NA_real_)
  lag <- min(lb_lag_arg,max(2L,floor(n/5)))
  tryCatch(as.numeric(stats::Box.test(resid,lag=lag,type='Ljung-Box',fitdf=1)$p.value),error=function(e) NA_real_)
}
prep <- function(raw,resp) {
  keep <- unique(c('time_ma',resp,'angio_LAR','fern_gymno_LAR',intersect(c('temperature','kpg'),names(raw))))
  if (!all(c('time_ma',resp,'angio_LAR','fern_gymno_LAR') %in% names(raw))) stop('Input table missing required column')
  dat <- raw[,keep,drop=FALSE]
  dat[] <- lapply(dat,as.numeric)
  dat <- dat[stats::complete.cases(dat),,drop=FALSE]
  dat <- dat[order(dat$time_ma),,drop=FALSE]
  if (nrow(dat)<20L) stop('Less than 20 complete time bins')
  dat$y_z <- zs(dat[[resp]])
  dat$angio_z <- zs(dat[['angio_LAR']])
  dat$other_z <- zs(dat[['fern_gymno_LAR']])
  dat$t_c <- (dat$time_ma-mean(dat$time_ma))/100
  covars <- c('other_z')
  if ('temperature' %in% names(dat) && is.finite(stats::sd(dat$temperature)) && stats::sd(dat$temperature)>1e-12) {
    dat$temp_z <- zs(dat$temperature)
    covars <- c(covars,'temp_z')
  }
  if ('kpg' %in% names(dat) && is.finite(stats::sd(dat$kpg)) && stats::sd(dat$kpg)>1e-12) covars <- c(covars,'kpg')
  m1f <- stats::as.formula(paste('y_z ~ t_c + I(t_c^2) +',paste(covars,collapse=' + ')))
  m2f <- stats::update.formula(m1f,~ . + angio_z)
  list(dat=dat,m1f=m1f,m2f=m2f,covars=paste(covars,collapse='+'))
}
run_one <- function(file,resp,sigma,bin,B,seed) {
  raw <- utils::read.csv(file,check.names=FALSE)
  p <- prep(raw,resp)
  dat <- p$dat
  n <- nrow(dat)
  m1 <- fit(p$m1f,dat)
  if (inherits(m1,'error')) stop('Observed M1: ',conditionMessage(m1))
  m2 <- fit(p$m2f,dat)
  if (inherits(m2,'error')) stop('Observed M2: ',conditionMessage(m2))
  ll0 <- as.numeric(stats::logLik(m1)); ll1 <- as.numeric(stats::logLik(m2))
  observed <- max(0,2*(ll1-ll0))
  coefs <- summary(m2)$tTable
  observed_beta <- as.numeric(coefs['angio_z','Value'])
  R <- nlme::corMatrix(m1$modelStruct$corStruct)
  if (is.list(R)) R <- R[[1]]
  if (!is.matrix(R) || nrow(R)!=n || ncol(R)!=n) stop('Null correlation matrix has invalid dimensions')
  U <- chol(R)                    # R = t(U) %*% U
  sig <- as.numeric(m1$sigma)    # ML residual SD of null model
  mu <- as.numeric(stats::fitted(m1))
  if (length(mu)!=n || !is.finite(sig) || sig<=0) stop('Invalid fitted null mean or covariance')
  set.seed(seed)
  result <- vector('list',B)
  successful <- 0L
  for (i in seq_len(B)) {
    eps <- as.vector(t(U) %*% stats::rnorm(n)) * sig
    sim <- dat
    sim$y_z <- mu + eps
    b1 <- fit(p$m1f,sim)
    b2 <- fit(p$m2f,sim)
    if (inherits(b1,'error') || inherits(b2,'error')) {
      e1 <- if(inherits(b1,'error')) conditionMessage(b1) else ''
      e2 <- if(inherits(b2,'error')) conditionMessage(b2) else ''
      result[[i]] <- data.frame(iter=i,success=FALSE,LRT=NA_real_,error=paste(e1,e2,sep=' | '))
    } else {
      lrt <- 2*(as.numeric(stats::logLik(b2))-as.numeric(stats::logLik(b1)))
      if (!is.finite(lrt) || lrt < -1e-5) {
        result[[i]] <- data.frame(iter=i,success=FALSE,LRT=NA_real_,error='Nonfinite / materially negative LRT')
      } else {
        successful <- successful+1L
        result[[i]] <- data.frame(iter=i,success=TRUE,LRT=max(0,lrt),error='')
      }
    }
    if (i %% 100L == 0L || i==B) cat(sprintf('  bootstrap %d/%d; successful=%d\n',i,B,successful))
  }
  boot <- do.call(rbind,result)
  exceed <- sum(boot$success & boot$LRT >= observed,na.rm=TRUE)
  rate <- successful/B
  use_p <- rate >= .95 && successful >= min(99,B)
  p_boot <- if(use_p) (exceed+1)/(successful+1) else NA_real_
  status <- if(use_p) 'OK' else 'LOW_BOOTSTRAP_FIT_SUCCESS'
  prefix <- sprintf('%s_sigma_%s_bin_%s',resp,fmt(sigma),fmt(bin))
  utils::write.csv(boot,file.path(outdir,paste0(prefix,'_null_LRT.csv')),row.names=FALSE)
  summary <- data.frame(response=resp,sigma_ma=sigma,bin_ma=bin,n=n,covariates=p$covars,
    B_requested=B,B_success=successful,success_rate=rate,observed_beta=observed_beta,
    observed_LRT=observed,asymptotic_LRT_p=stats::pchisq(observed,df=1,lower.tail=FALSE),
    null_LB_p=get_lb(m1,n),alt_LB_p=get_lb(m2,n),
    exceedances=exceed,bootstrap_p=p_boot,status=status,
    stringsAsFactors=FALSE)
  cat(sprintf('[%s] sigma=%g bin=%g N=%d LRT=%g beta=%.4f bootstrap_p=%s success=%d/%d M1_LB=%g M2_LB=%g\n',
    resp,sigma,bin,n,observed,observed_beta,ifelse(is.finite(p_boot),sprintf('%.6g',p_boot),'NA'),successful,B,
    summary$null_LB_p,summary$alt_LB_p))
  summary
}
result <- list(); j <- 0L
for (si in seq_along(sigmas)) for (bi in seq_along(bins)) {
  sigma <- sigmas[si]; width <- bins[bi]
  filename <- file.path(input_dir,paste0('sigma_',fmt(sigma),'Ma'),paste0('LAR_GLS_',fmt(width),'Ma.csv'))
  if (!file.exists(filename)) stop('Missing LAR input table: ',filename)
  for (ri in seq_along(responses)) {
    resp <- responses[ri]
    j <- j+1L
    result[[j]] <- tryCatch(run_one(filename,resp,sigma,width,B,seed+si*100000L+bi*1000L+ri),
      error=function(e) {
        message('[FIT ERROR] ',resp,' sigma=',sigma,' bin=',width,': ',conditionMessage(e))
        data.frame(response=resp,sigma_ma=sigma,bin_ma=width,n=NA_integer_,covariates='',
          B_requested=B,B_success=NA_integer_,success_rate=NA_real_,observed_beta=NA_real_,
          observed_LRT=NA_real_,asymptotic_LRT_p=NA_real_,null_LB_p=NA_real_,alt_LB_p=NA_real_,
          exceedances=NA_integer_,bootstrap_p=NA_real_,status='FIT_FAILED',stringsAsFactors=FALSE)
      })
  }
}
summary <- do.call(rbind,result)
utils::write.csv(summary,file.path(outdir,'LAR_CAR1_bootstrap_summary.csv'),row.names=FALSE)
cat('\nSUMMARY\n')
print(summary,row.names=FALSE)
cat('\nSaved: ',file.path(outdir,'LAR_CAR1_bootstrap_summary.csv'),'\n',sep='')
cat('Caution: bootstrap conditions on fitted Gaussian CAR(1) M1; if null_LB_p is small, this null model may be misspecified.\n')
