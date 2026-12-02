# =============================================================
# STATINFERRA RESEARCH PROGRAMME | PAPER 02 | PROTOCOL 1.0
# Comparative Monte Carlo assessment of distributional properties
# Author: Ebuka Emmanuel Ajaegbu | Independent Researcher
# Standalone base R (no external packages or scripts).
# Default: full study. Optional smoke test: Sys.setenv(PAPER02_SMOKE='1')
# =============================================================

run_paper02 <- function() {
  old_options <- options(digits = 17)
  on.exit(options(old_options), add = TRUE)
  smoke <- identical(Sys.getenv('PAPER02_SMOKE'), '1')
  B_values <- c(100L, 500L, 1000L, 5000L, 10000L)
  M <- if (smoke) 12L else 1000L
  seed <- 123L
  est_names <- c('Mean','Variance','SD','Median','Q025','Q975')
  probs <- c(Median=.5, Q025=.025, Q975=.975)
  labels <- c(Mean='Mean', Variance='Variance', SD='Standard deviation',
              Median='Median', Q025='2.5th percentile', Q975='97.5th percentile')
  z <- qnorm(.975)
  # Use a new directory for each run; never overwrite earlier evidence.
  root <- Sys.getenv('PAPER02_OUTPUT_DIR', unset=file.path(path.expand('~'), 'StatInferra_Research','Paper_02'))
  dir.create(root, recursive=TRUE, showWarnings=FALSE)
  out <- file.path(root, paste0(if(smoke) 'SMOKE_' else 'Full_Study_', format(Sys.time(),'%Y%m%d_%H%M%S')))
  if(dir.exists(out)) out <- tempfile(pattern=paste0(basename(out),'_'),tmpdir=root)
  if(!dir.create(out)) stop('Cannot create output directory: ',out)
  dir.create(file.path(out,'figures'))
  message('Output folder: ',out)
  write_table <- function(x, name) write.csv(x, file.path(out,name), row.names=FALSE, na='NA')

  # STAGE 1: Population models -----------------------------------------
  # mu4 is the fourth central moment when the mean exists.
  # max_moment = supremum of finite absolute moment orders; strict <.
  model <- function(label, params, discrete, r, q, p, d, mu, v, mu4,
                    max_moment=Inf, symmetric=FALSE, support_max=Inf) {
    list(label=label, params=params, discrete=discrete, r=r, q=q, p=p, d=d,
         mu=mu, v=v, mu4=mu4, max_moment=max_moment,
         symmetric=symmetric, support_max=support_max)
  }
  # Normal first to reproduce the pilot's stream with seed 123.
  models <- list(
    Normal=model('Normal','mu=500; sigma=20',FALSE,
      function(n) rnorm(n,500,20), function(p) qnorm(p,500,20),
      function(x) pnorm(x,500,20),function(x) dnorm(x,500,20),
      500,400,3*400^2,symmetric=TRUE),
    Bernoulli=model('Bernoulli','p=0.12',TRUE,
      function(n) rbinom(n,1,.12),function(p) qbinom(p,1,.12),
      function(x) pbinom(x,1,.12),function(x) dbinom(x,1,.12),
      .12,.12*.88,.12*.88*(1-3*.12*.88),support_max=1),
    Binomial=model('Binomial','m=20; p=0.12',TRUE,
      function(n) rbinom(n,20,.12),function(p) qbinom(p,20,.12),
      function(x) pbinom(x,20,.12),function(x) dbinom(x,20,.12),
      2.4,2.112,3*2.112^2+2.112*(1-6*.12*.88),support_max=20),
    Poisson=model('Poisson','lambda=5',TRUE,
      function(n) rpois(n,5),function(p) qpois(p,5),
      function(x) ppois(x,5),function(x) dpois(x,5),5,5,5+3*5^2),
    Geometric=model('Geometric','p=0.2; failures before success',TRUE,
      function(n) rgeom(n,.2),function(p) qgeom(p,.2),
      function(x) pgeom(x,.2),function(x) dgeom(x,.2),
      4,20,20^2*(9+.2^2/.8)),
    Uniform=model('Uniform','min=0; max=10',FALSE,
      function(n) runif(n,0,10),function(p) qunif(p,0,10),
      function(x) punif(x,0,10),function(x) dunif(x,0,10),
      5,100/12,10^4/80,symmetric=TRUE),
    Exponential=model('Exponential','rate=0.2',FALSE,
      function(n) rexp(n,.2),function(p) qexp(p,.2),
      function(x) pexp(x,.2),function(x) dexp(x,.2),5,25,9*25^2),
    Gamma=model('Gamma','shape=2; rate=0.4',FALSE,
      function(n) rgamma(n,shape=2,rate=.4),function(p) qgamma(p,shape=2,rate=.4),
      function(x) pgamma(x,shape=2,rate=.4),function(x) dgamma(x,shape=2,rate=.4),
      5,12.5,(3+6/2)*12.5^2),
    Student_t3=model('Student t (df=3)','df=3',FALSE,
      function(n) rt(n,3),function(p) qt(p,3),function(x) pt(x,3),
      function(x) dt(x,3),0,3,Inf,max_moment=3,symmetric=TRUE),
    Cauchy=model('Cauchy','location=0; scale=1',FALSE,
      function(n) rcauchy(n,0,1),function(p) qcauchy(p,0,1),
      function(x) pcauchy(x,0,1),function(x) dcauchy(x,0,1),
      NA_real_,NA_real_,NA_real_,max_moment=1,symmetric=TRUE)
  )
  ids <- names(models)
  targets <- function(md) setNames(c(md$mu,md$v,sqrt(md$v),md$q(unname(probs))),est_names)
  scales <- function(md) {
    s <- if(is.finite(md$v)) sqrt(md$v) else diff(md$q(c(.25,.75)))/2
    setNames(c(s, s^2,s,s,s,s),est_names)
  }
  population <- do.call(rbind,lapply(ids,function(id) {
    md <- models[[id]]; t <- targets(md); s <- scales(md)
    data.frame(Model=id,Distribution=md$label,Parameters=md$params,
      Family=if(md$discrete) 'Discrete' else 'Continuous',Estimator=est_names,
      True_Value=unname(t),Target_Defined=is.finite(t),
      Error_Scale=ifelse(is.finite(t),unname(s),NA_real_),
      Scale_Definition=if(is.finite(md$v)) 'Population SD (variance uses SD squared)' else 'Half IQR for quantiles only',
      Fourth_Central_Moment=md$mu4,Absolute_Moment_Order_Limit=md$max_moment,
      Quantile_Type=if(md$discrete) 1L else 7L,row.names=NULL)
  }))
  design <- expand.grid(B=B_values,Model=ids,KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  design$M <- M; design$Observations <- design$B*as.double(M)
  design$Run_Mode <- if(smoke) 'SMOKE_NOT_RESEARCH' else 'FULL'
  design$Seed_Initial <- seed
  write_table(population,'01_Population_Properties.csv')
  write_table(design,'02_Experimental_Design.csv')

  # STAGE 2: Theory and existence of performance metrics ----------------
  # An estimate can be finite in every run even if its population moments
  # do not exist. Moment limits for quantile order statistics follow from
  # their Beta-distributed CDF transforms (heavy tails with index alpha).
  quantile_ranks <- function(B,p,type) {
    h <- if(type==1L) ceiling(B*p) else 1+(B-1)*p
    if(abs(h-round(h)) < 1e-10) h <- round(h)
    c(k=floor(h),j=ceiling(h),w=h-floor(h))
  }
  estimate_moment_limit <- function(md,B,e) {
    if(e %in% names(probs)) {
      if(is.infinite(md$max_moment)) return(Inf)
      r <- quantile_ranks(B,probs[[e]],7L)
      return(md$max_moment*min(r[['k']],B+1-r[['j']]))
    }
    if(e=='Variance') md$max_moment/2 else md$max_moment
  }
  # Expected continuous order statistic via U_(k) ~ Beta(k,B+1-k).
  # Integrate over the uniform probability scale; no random numbers used.
  order_expectation <- function(md,B,k) {
    ans <- tryCatch(integrate(function(u) {
      md$q(qbeta(u,k,B+1-k))
    },0,1,rel.tol=2e-9,abs.tol=2e-10,subdivisions=1000L,
    stop.on.error=FALSE),error=function(e) NULL)
    if(is.null(ans) || !is.finite(ans$value) || !identical(ans$message,'OK'))
      return(c(value=NA_real_,error=NA_real_))
    c(value=ans$value,error=ans$abs.error)
  }
  # Discrete inverse-ECDF quantile: X_(ceil(B*p)).
  # P(X_(k)<=x)=pbeta(F(x),k,B+1-k). Difference stable in both tails.
  discrete_reference <- function(md,B,p,truth) {
    k <- ceiling(B*p)
    upper <- if(is.finite(md$support_max)) md$support_max else
      max(truth, md$q(qbeta(1-1e-13,k,B+1-k)))
    x <- seq.int(0L,as.integer(upper))
    F <- md$p(x); F0 <- md$p(x-1)
    G <- pbeta(F,k,B+1-k); G0 <- pbeta(F0,k,B+1-k)
    S <- pbeta(F,k,B+1-k,lower.tail=FALSE)
    S0 <- pbeta(F0,k,B+1-k,lower.tail=FALSE)
    mass <- pmax(0,ifelse(G0>.5,S0-S,G-G0))
    omitted <- pbeta(md$p(upper),k,B+1-k,lower.tail=FALSE)
    # Unnormalised sum: omitted tail documented; no claim of exactness
    # on infinite support. Evaluate errors directly to avoid cancellation.
    bias <- sum((x-truth)*mass)
    mse <- sum((x-truth)^2*mass)
    list(expected=truth+bias, bias=bias, variance=max(0,mse-bias^2),
         mse=mse, hit=sum(mass[x==truth]), omitted=omitted,
         method=if(is.finite(md$support_max)) 'Exact discrete order statistic' else 'Numerical discrete order statistic (truncated tail)',
         integration_error=NA_real_)
  }
  theoretical <- function(id,md,B,e) {
    truth <- targets(md)[[e]]; lim <- estimate_moment_limit(md,B,e)
    a <- list(expected=NA_real_,bias=NA_real_,variance=NA_real_,mse=NA_real_,
              asymptotic_se=NA_real_,hit=NA_real_,omitted=NA_real_,
              integration_error=NA_real_,method='Not supplied')
    if(!is.finite(truth)) {a$method <- 'Undefined population target'; return(a)}
    if(e=='Mean') {
      a$expected <- truth; a$variance <- md$v/B; a$method <- 'Exact mean and variance'
    } else if(e=='Variance') {
      a$expected <- truth
      a$variance <- if(is.infinite(md$mu4)) Inf else
        (md$mu4-(B-3)/(B-1)*md$v^2)/B
      a$method <- if(is.infinite(a$variance)) 'Exact unbiasedness; infinite estimator variance and MSE' else 'Exact mean and variance'
    } else if(e=='SD') {
      if(id=='Normal') {
        c4 <- sqrt(2/(B-1))*exp(lgamma(B/2)-lgamma((B-1)/2))
        a$expected <- sqrt(md$v)*c4; a$variance <- md$v*(1-c4^2)
        a$method <- 'Exact Normal chi-distribution moments'
      } else if(is.finite(md$mu4)) {
        a$asymptotic_se <- sqrt((md$mu4-md$v^2)/(4*md$v*B))
        a$method <- 'First-order delta-method SE; exact bias not supplied'
      } else a$method <- 'Finite second moment; no regular root-B SD reference supplied'
    } else {
      p <- probs[[e]]
      if(md$discrete) {
        r <- discrete_reference(md,B,p,truth)
        for(nm in names(r)) a[[nm]] <- r[[nm]]
        return(a)
      }
      a$asymptotic_se <- sqrt(p*(1-p)/B)/md$d(truth)
      if(e=='Median' && md$symmetric && lim>1) {
        a$expected <- truth; a$method <- 'Exact symmetry expectation; asymptotic SE'
      } else {
        rr <- quantile_ranks(B,p,7L)
        l <- order_expectation(md,B,rr[['k']])
        u <- if(rr[['j']]==rr[['k']]) l else order_expectation(md,B,rr[['j']])
        a$expected <- (1-rr[['w']])*l[['value']]+rr[['w']]*u[['value']]
        a$integration_error <- (1-rr[['w']])*l[['error']]+rr[['w']]*u[['error']]
        a$method <- if(is.finite(a$expected)) 'Numerical type-7 expectation; asymptotic SE' else 'Numerical expectation unavailable; asymptotic SE'
      }
    }
    a$bias <- a$expected-truth
    a$mse <- a$variance+a$bias^2
    a
  }
  message('Computing theoretical references...')
  refs <- vector('list',nrow(design)*length(est_names)); idx <- 0L
  for(i in seq_len(nrow(design))) {
    id <- design$Model[i]; B <- design$B[i]; md <- models[[id]]
    for(e in est_names) {
      idx <- idx+1L; a <- theoretical(id,md,B,e)
      refs[[idx]] <- data.frame(Model=id,B=B,Estimator=e,
        Theory_Expected=a$expected,Theory_Bias=a$bias,Theory_Variance=a$variance,
        Theory_SE=sqrt(a$variance),Theory_MSE=a$mse,Asymptotic_SE=a$asymptotic_se,
        Theory_Hit_Probability=a$hit,Discrete_Omitted_Tail=a$omitted,
        Numerical_Integration_Abs_Error=a$integration_error,Reference_Method=a$method,
        Estimator_Moment_Order_Limit=estimate_moment_limit(md,B,e))
    }
  }
  reference <- do.call(rbind,refs); rownames(reference) <- NULL
  write_table(reference,'03_Theoretical_References.csv')

  # STAGE 3: Simulation -------------------------------------------------
  # Non-overlapping sequential blocks from a documented pseudorandom stream.
  # No random draws in summary or graphics stages. The Normal block comes first.
  RNGkind('Mersenne-Twister','Inversion','Rejection'); set.seed(seed)
  initial_state <- .Random.seed
  rng_states <- vector('list',nrow(design)); names(rng_states) <- paste(design$Model,design$B,sep='_')
  blocks <- vector('list',nrow(design))
  for(i in seq_len(nrow(design))) {
    id <- design$Model[i]; B <- design$B[i]; md <- models[[id]]
    rng_states[[i]] <- .Random.seed
    ans <- matrix(NA_real_,nrow=M,ncol=6L,dimnames=list(NULL,est_names))
    for(j in seq_len(M)) {
      X <- md$r(B)
      if(length(X)!=B || any(!is.finite(X))) stop('Invalid generated sample: ',id,' B=',B,' experiment=',j)
      s2 <- var(X)
      q <- quantile(X,probs=unname(probs),type=if(md$discrete) 1L else 7L,names=FALSE)
      ans[j,] <- c(mean(X),s2,sqrt(s2),q)
    }
    blocks[[i]] <- data.frame(Model=id,B=B,Experiment=seq_len(M),ans,check.names=FALSE)
    message(sprintf('[%02d/%02d] %s | B=%d | M=%d',i,nrow(design),id,B,M))
  }
  final_state <- .Random.seed
  simulation <- do.call(rbind,blocks); rownames(simulation) <- NULL
  write_table(simulation,'04_Experiment_Data.csv')
  saveRDS(list(initial=initial_state,configuration_start=rng_states,final=final_state,
               RNGkind=RNGkind(),seed=seed,design=design),file.path(out,'RNG_States.rds'))

  # STAGE 4: Performance and Monte Carlo uncertainty ---------------------
  # Empirical finite-run summaries are preserved even when their population
  # analogues are infinite, but flagged and excluded from regular comparisons.
  evaluate <- function(x,id,md,B,e,ref) {
    truth <- targets(md)[[e]]; defined <- is.finite(truth)
    scale <- if(defined) scales(md)[[e]] else NA_real_
    lim <- ref$Estimator_Moment_Order_Limit
    finite1 <- lim>1; finite2 <- lim>2; finite4 <- lim>4
    err <- if(defined) x-truth else rep(NA_real_,length(x))
    bias <- if(defined && finite1) mean(err) else NA_real_
    vv <- var(x); se <- sqrt(vv)
    mse <- if(defined) mean(err^2) else NA_real_; rmse <- sqrt(mse)
    mae <- if(defined) mean(abs(err)) else NA_real_
    # These are large-M plug-in estimates, not guaranteed accurate for heavy tails.
    mb <- if(defined && finite2) se/sqrt(M) else NA_real_
    mv <- if(finite4 && defined) sd((x-mean(x))^2)/sqrt(M) else NA_real_
    mm <- if(defined && finite4) sd(err^2)/sqrt(M) else NA_real_
    ma <- if(defined && finite2) sd(abs(err))/sqrt(M) else NA_real_
    mse_status <- if(!defined) 'Undefined target' else if(finite2) 'Finite' else 'Infinite; finite-run summary only'
    bias_mc_status <- if(!defined) 'Undefined target' else if(!finite2) 'Unavailable: infinite estimator variance' else if(isTRUE(mb==0)) 'Zero observed variability; not proof of zero uncertainty' else 'Approximate plug-in MCSE'
    qs <- quantile(x,c(.05,.25,.5,.75,.95),names=FALSE,type=7)
    ea <- if(defined) quantile(abs(err),c(.5,.9,.95),names=FALSE,type=7) else rep(NA_real_,3)
    # Distribution-free order-statistic interval for the true 90th
    # percentile of absolute errors across independent experiments.
    # Conservative for ties; no finite error moments required.
    error_order <- if(defined) sort(abs(err)) else numeric()
    rank_lo <- qbinom(.025,M,.9)
    rank_hi <- qbinom(.975,M,.9)+1L
    error_q90_lo <- if(!defined) NA_real_ else if(rank_lo<1) 0 else error_order[rank_lo]
    error_q90_hi <- if(!defined) NA_real_ else if(rank_hi>M) Inf else error_order[rank_hi]
    discrete_q <- md$discrete && e %in% names(probs)
    hit <- if(discrete_q) sum(x==truth) else NA_integer_
    hp <- hit/M
    # Wilson interval for exact-hit frequency, including all/none cases.
    center <- (hp+z^2/(2*M))/(1+z^2/M)
    half <- z*sqrt(hp*(1-hp)/M+z^2/(4*M^2))/(1+z^2/M)
    data.frame(Model=id,B=B,M=M,Estimator=e,True_Value=truth,Target_Defined=defined,
      Error_Scale=scale,Estimator_Moment_Order_Limit=lim,
      Estimator_Variance_Status=if(finite2) 'Finite' else 'Infinite or undefined',
      MSE_Status=mse_status,Bias_MCSE_Status=bias_mc_status,
      Average_Estimate_Finite_Run=mean(x),Empirical_Variance_Finite_Run=vv,Empirical_SE_Finite_Run=se,
      Bias=bias,MSE_Finite_Run=mse,RMSE_Finite_Run=rmse,MAE_Finite_Run=mae,
      MCSE_Bias=mb,MCSE_Variance=mv,MCSE_SE=if(se>0) mv/(2*se) else NA_real_,
      MCSE_MSE=mm,MCSE_RMSE=if(is.finite(rmse)&&rmse>0) mm/(2*rmse) else NA_real_,MCSE_MAE=ma,
      Bias_MC_Lower95=bias-z*mb,Bias_MC_Upper95=bias+z*mb,
      Standardised_Bias=bias/scale,Standardised_RMSE_Finite_Run=rmse/scale,
      Standardised_MAE_Finite_Run=mae/scale,
      Median_Estimate=qs[3],Estimate_Q05=qs[1],Estimate_Q25=qs[2],Estimate_Q75=qs[4],Estimate_Q95=qs[5],
      Estimate_IQR=qs[4]-qs[2],Estimate_Central90_Width=qs[5]-qs[1],
      Median_Absolute_Error=ea[1],Absolute_Error_Q90=ea[2],Absolute_Error_Q95=ea[3],
      Absolute_Error_Q90_MC_Lower95=error_q90_lo,Absolute_Error_Q90_MC_Upper95=error_q90_hi,
      Standardised_Median_Absolute_Error=ea[1]/scale,
      Standardised_Absolute_Error_Q90=ea[2]/scale,
      Discrete_Exact_Hits=hit,Discrete_Hit_Proportion=hp,
      Hit_Wilson_Lower95=pmax(0,center-half),Hit_Wilson_Upper95=pmin(1,center+half),
      Bias_Discrepancy_in_MCSE=if(is.finite(ref$Theory_Bias)&&is.finite(mb)&&mb>0) (bias-ref$Theory_Bias)/mb else NA_real_)
  }
  pp <- vector('list',nrow(reference)); k <- 0L
  for(i in seq_len(nrow(design))) {
    id <- design$Model[i]; B <- design$B[i]
    for(e in est_names) {
      k <- k+1L
      pp[[k]] <- evaluate(blocks[[i]][[e]],id,models[[id]],B,e,reference[k,])
    }
  }
  performance <- do.call(rbind,pp); rownames(performance) <- NULL
  performance <- cbind(performance,reference[setdiff(names(reference),names(performance))])
  write_table(performance,'05_Estimator_Performance.csv')

  # STAGE 5: Descriptive convergence exponents ---------------------------
  # Fit log(error) ~ log(B) only when meaningful. Never replace zeros by
  # arbitrary constants. No root-B reference for discrete quantiles, t3
  # sample variance/SD, or undefined targets. Slopes are descriptive.
  convergence <- list()
  for(id in ids) for(e in est_names) {
    d <- performance[performance$Model==id & performance$Estimator==e,]
    discrete_q <- models[[id]]$discrete && e %in% names(probs)
    rootB <- all(d$Target_Defined) && !discrete_q && !(id=='Student_t3' && e %in% c('Variance','SD'))
    for(metric in c('Standardised_RMSE_Finite_Run','Standardised_Median_Absolute_Error','Standardised_Absolute_Error_Q90')) {
      y <- d[[metric]]; ok <- is.finite(y)&y>0
      eligible <- all(d$Target_Defined) && !(metric=='Standardised_RMSE_Finite_Run' && any(d$MSE_Status!='Finite'))
      fit <- if(eligible && all(ok) && sum(ok)>=3) lm(log(y[ok])~log(d$B[ok])) else NULL
      convergence[[length(convergence)+1L]] <- data.frame(Model=id,Estimator=e,Metric=metric,
        Exponent=if(is.null(fit)) NA_real_ else unname(coef(fit)[2]),
        R_Squared=if(is.null(fit)) NA_real_ else summary(fit)$r.squared,
        Positive_Configurations=sum(ok),Zero_Configurations=sum(y==0,na.rm=TRUE),
        Reference_Exponent=if(rootB) -.5 else NA_real_,
        Status=if(!eligible) 'Undefined target or infinite MSE: no slope' else if(is.null(fit)) 'Zero/nonfinite errors: no slope' else 'Descriptive log-log fit across all five B values')
    }
  }
  convergence <- do.call(rbind,convergence); rownames(convergence) <- NULL
  write_table(convergence,'06_Convergence_Rates.csv')
  # Special Cauchy diagnostics: location is not the population mean.
  # These compare the empirical central width of raw mean and median.
  tail_diag <- performance[performance$Model %in% c('Student_t3','Cauchy'),
     c('Model','B','M','Estimator','Target_Defined','MSE_Status','Median_Estimate','Estimate_IQR','Estimate_Central90_Width','Median_Absolute_Error','Absolute_Error_Q90','MSE_Finite_Run','MCSE_MSE')]
  write_table(tail_diag,'07_Heavy_Tail_Diagnostics.csv')
  write_table(performance[!is.na(performance$Discrete_Hit_Proportion),
    c('Model','B','Estimator','True_Value','Discrete_Exact_Hits','Discrete_Hit_Proportion','Hit_Wilson_Lower95','Hit_Wilson_Upper95','Theory_Hit_Probability','Discrete_Omitted_Tail')], '08_Discrete_Quantile_Diagnostics.csv')

  # STAGE 6: Output integrity checks -------------------------------------
  valid <- performance$Target_Defined & is.finite(performance$Bias)
  identity <- (M-1)/M*performance$Empirical_Variance_Finite_Run[valid]+performance$Bias[valid]^2
  nq <- performance$Model=='Normal' & performance$Estimator=='Mean'
  tvar <- performance$Model=='Student_t3' & performance$Estimator=='Variance'
  cundef <- performance$Model=='Cauchy' & performance$Estimator %in% c('Mean','Variance','SD')
  cq <- performance$Model=='Cauchy' & performance$Estimator %in% c('Q025','Q975') & performance$B==100
  tmean <- performance$Model=='Student_t3' & performance$Estimator=='Mean'
  discrete_rows <- simulation$Model %in% ids[vapply(models,function(md) md$discrete,logical(1))]
  dq <- as.matrix(simulation[discrete_rows,c('Median','Q025','Q975')])
  check <- c(
    expected_design=nrow(design)==50L,
    expected_observations=sum(design$Observations)==16600*10*as.double(M),
    expected_rows=nrow(simulation)==50L*M,
    unique_experiment_keys=!anyDuplicated(simulation[c('Model','B','Experiment')]),
    group_counts=all(table(simulation$Model,simulation$B)==M),
    all_estimates_finite=all(is.finite(as.matrix(simulation[est_names]))),
    variance_nonnegative=all(simulation$Variance>=0),
    sd_squared_equals_variance=isTRUE(all.equal(simulation$SD^2,simulation$Variance,tolerance=1e-12)),
    quantile_order=all(simulation$Q025<=simulation$Median & simulation$Median<=simulation$Q975),
    discrete_quantiles_integer=all(dq==floor(dq)),
    performance_rows=nrow(performance)==300L,
    mse_decomposition=isTRUE(all.equal(performance$MSE_Finite_Run[valid],identity,tolerance=1e-10)),
    rmse_identity=isTRUE(all.equal(performance$RMSE_Finite_Run^2,performance$MSE_Finite_Run,tolerance=1e-12)),
    normal_mean_theory=isTRUE(all.equal(performance$Theory_SE[nq],20/sqrt(performance$B[nq]),tolerance=1e-12)),
    cauchy_undefined_targets=all(!performance$Target_Defined[cundef]) && all(is.na(performance$MSE_Finite_Run[cundef])) && all(is.na(performance$Bias[cundef])),
    t3_variance_infinite=all(is.infinite(performance$Theory_MSE[tvar])) && all(is.na(performance$MCSE_Bias[tvar])) && all(is.na(performance$MCSE_MSE[tvar])),
    t3_mean_mse_mcse_unavailable=all(is.finite(performance$Theory_MSE[tmean])) && all(is.na(performance$MCSE_MSE[tmean])),
    cauchy_small_tail_quantile_mcse=all(is.na(performance$MCSE_MSE[cq])) && all(is.finite(performance$MCSE_Bias[cq])),
    discrete_reference_tail=all(reference$Discrete_Omitted_Tail[!is.na(reference$Discrete_Omitted_Tail)]<1e-10),
    rng_states_recorded=length(rng_states)==nrow(design),
    normal_first=identical(design$Model[1:5],rep('Normal',5L)))
  checks <- data.frame(Check=names(check),Passed=unname(check))
  write_table(checks,'09_Integrity_Checks.csv')
  if(!all(check)) stop('Integrity checks failed: ',paste(names(check)[!check],collapse=', '))

  # STAGE 7: Publication figures ----------------------------------------
  cols <- setNames(c('#1F5A88','#B45309','#087F75','#7056A3','#A63D55','#4A7580','#926A26','#46783C','#CA5262','#3D4557'),ids)
  pchs <- setNames(c(16,17,15,18,1,2,0,5,6,4),ids)
  credit <- 'Ebuka Emmanuel Ajaegbu | StatInferra Research Programme | Paper 02'
  setup <- function(mf=c(2,3)) par(mfrow=mf,mar=c(4.2,4.5,2.6,1),oma=c(5.8,.5,4,.5),
      las=1,bg='white',col.axis='#43546A',col.lab='#142D4E',col.main='#142D4E')
  heading <- function(title,subtitle) {
    mtext(title,3,outer=TRUE,line=2.2,font=2,cex=1.45,col='#142D4E')
    mtext(subtitle,3,outer=TRUE,line=.6,cex=.9,col='#43546A')
    mtext(credit,1,outer=TRUE,line=4.6,cex=.8,col='#43546A')
  }
  # Legend in outer margin via a figure overlay; avoids covering data.
  global_legend <- function() {
    par(fig=c(0,1,0,.115),new=TRUE,mar=c(0,0,0,0),oma=c(0,0,0,0))
    plot.new(); legend('center',legend=vapply(models,function(x)x$label,character(1)),
      col=cols,pch=pchs,lty=1,lwd=1.7,ncol=5,bty='n',cex=.9)
  }
  compare_plot <- function(metric,title,ylab,subtitle,positive=TRUE,regular_mse=FALSE) {
    setup()
    for(e in est_names) {
      d <- performance[performance$Estimator==e,]
      y <- d[[metric]]
      if(regular_mse) y[d$MSE_Status!='Finite'] <- NA_real_
      if(positive) y[is.finite(y)&y<=0] <- NA_real_
      ok <- is.finite(y)
      if(!any(ok)) {plot.new(); title(labels[[e]]); text(.5,.5,'No positive applicable values'); next}
      yr <- range(y[ok],if(!positive) 0 else numeric())
      if(diff(yr)==0) yr <- if(positive) yr*c(.8,1.2) else yr+c(-1,1)*max(.01,abs(yr[1])*.1)
      plot(B_values,rep(NA_real_,length(B_values)),type='n',log=if(positive) 'xy' else 'x',
           ylim=yr,xlab='Observations per experiment (B)',ylab=ylab,main=labels[[e]],xaxt='n')
      axis(1,at=B_values,labels=format(B_values,big.mark=',',trim=TRUE),cex.axis=.8)
      grid(col='#E2E8F0'); if(!positive) abline(h=0,lty=2,col='#9CA3AF')
      for(id in ids) {
        ii <- d$Model==id
        lines(d$B[ii],y[ii],type='b',col=cols[[id]],pch=pchs[[id]],lwd=1.7,cex=.75)
      }
      if(positive && any(d[[metric]]==0,na.rm=TRUE)) mtext('Zero values omitted (see CSV)',side=3,line=.1,cex=.65,col='#64748B')
    }
    heading(title,subtitle); global_legend()
  }
  plot_precision <- function() compare_plot('Standardised_RMSE_Finite_Run','Standardised RMSE across distributions','RMSE / population scale','Finite-MSE targets only | Log-log scales | 6 population properties',regular_mse=TRUE)
  plot_bias <- function() compare_plot('Standardised_Bias','Finite-run standardised bias','Bias / population scale','Signed bias; uncertainty reported separately in the performance table',positive=FALSE)
  plot_robust <- function() compare_plot('Standardised_Absolute_Error_Q90','90th percentile of absolute estimation error','90th percentile error / scale','Robust finite-run error quantile | Includes t3 variance and SD')
  plot_benchmarks <- function() {
    setup()
    for(e in est_names) {
      d <- performance[performance$Estimator==e & performance$Target_Defined,]
      r <- ifelse(is.finite(d$Theory_SE),d$Theory_SE,d$Asymptotic_SE)
      ratio <- d$Empirical_SE_Finite_Run/r
      ratio[!is.finite(ratio)|r<=0|ratio<=0|d$Estimator_Variance_Status!='Finite'] <- NA_real_
      if(!any(is.finite(ratio))) {plot.new(); title(labels[[e]]); next}
      plot(B_values,rep(NA_real_,5),type='n',log='xy',ylim=range(c(ratio,1),na.rm=TRUE),main=labels[[e]],
           xlab='B',ylab='Empirical SE / reference SE',xaxt='n')
      axis(1,at=B_values,labels=format(B_values,big.mark=',',trim=TRUE),cex.axis=.8)
      abline(h=1,lty=2,col='#B58A45',lwd=1.8)
      for(id in ids) {ii <- d$Model==id; if(any(ii)) lines(d$B[ii],ratio[ii],type='b',col=cols[[id]],pch=pchs[[id]],lwd=1.4,cex=.7)}
    }
    heading('Estimator precision against theory','Exact or asymptotic references as labelled in CSV | Zero or unavailable ratios omitted'); global_legend()
  }
  plot_heavy <- function() {
    setup(c(2,2))
    d <- performance[performance$Model=='Cauchy',]
    for(e in c('Mean','Median')) {
      a <- d[d$Estimator==e,]; yr <- range(a$Estimate_Q05,a$Estimate_Q95,0)
      plot(a$B,a$Median_Estimate,type='n',log='x',ylim=yr,main=paste('Cauchy sample',tolower(e)),xlab='B',ylab='Raw statistic (central 90%)')
      arrows(a$B,a$Estimate_Q05,a$B,a$Estimate_Q95,angle=90,code=3,length=.035,col='#286C91',lwd=1.8)
      points(a$B,a$Median_Estimate,pch=19,col='#087F75'); abline(h=0,col='#B58A45',lty=2)
    }
    d <- performance[performance$Model=='Student_t3' & performance$Estimator=='Variance',]
    plot(d$B,d$Median_Estimate,type='n',log='x',ylim=range(3,d$Estimate_Q05,d$Estimate_Q95),main='t3 sample variance',xlab='B',ylab='Raw statistic (central 90%)')
    arrows(d$B,d$Estimate_Q05,d$B,d$Estimate_Q95,angle=90,code=3,length=.035,col='#286C91',lwd=1.8)
    points(d$B,d$Median_Estimate,pch=19,col='#087F75'); abline(h=3,lty=2,col='#B58A45')
    plot(d$B,d$RMSE_Finite_Run,type='b',log='xy',pch=19,lwd=2,col='#A63D55',main='t3 variance: finite-run RMSE',xlab='B',ylab='Descriptive RMSE (not finite population MSE)')
    heading('Heavy tails and limits of conventional estimation','Central 90% empirical ranges; Cauchy location 0 is not a population mean')
  }
  plot_discrete <- function() {
    setup(c(2,2))
    for(id in ids[vapply(models,function(md) md$discrete,logical(1))]) {
      d <- performance[performance$Model==id & !is.na(performance$Discrete_Hit_Proportion),]
      plot(B_values,rep(NA_real_,5),type='n',log='x',ylim=c(0,1),xlab='B',ylab='Exact-target hit proportion',main=models[[id]]$label)
      for(i in seq_along(probs)) {
        a <- d[d$Estimator==names(probs)[i],]; cc <- c('#286C91','#087F75','#B45309')[i]
        lines(a$B,a$Theory_Hit_Probability,col=cc,lty=2,lwd=1.5)
        lines(a$B,a$Discrete_Hit_Proportion,col=cc,type='b',pch=c(16,17,15)[i],lwd=1.5)
      }
      legend('bottomright',legend=c('Median','Q2.5%','Q97.5%'),col=c('#286C91','#087F75','#B45309'),lty=1,pch=c(16,17,15),bty='n',cex=.8)
    }
    heading('Discrete population quantiles','Type 1 inverse empirical CDF | Points: empirical | Dashed: order-statistic reference')
  }
  plot_bias_mc <- function(id) {
    setup()
    for(e in est_names) {
      d <- performance[performance$Model==id & performance$Estimator==e,]
      if(!all(d$Target_Defined)) {plot.new();title(labels[[e]]);text(.5,.5,'Undefined target');next}
      yr <- range(c(0,d$Bias,d$Bias_MC_Lower95,d$Bias_MC_Upper95,d$Theory_Bias),finite=TRUE)
      if(diff(yr)==0) yr <- yr+c(-.01,.01)
      plot(d$B,d$Bias,type='n',log='x',ylim=yr,main=labels[[e]],xlab='B',ylab='Bias (original units)')
      abline(h=0,lty=3,col='#94A3B8'); ok <- is.finite(d$Bias_MC_Lower95)&is.finite(d$Bias_MC_Upper95)&d$Bias_MC_Lower95!=d$Bias_MC_Upper95
      if(any(ok)) arrows(d$B[ok],d$Bias_MC_Lower95[ok],d$B[ok],d$Bias_MC_Upper95[ok],angle=90,code=3,length=.035,col='#286C91')
      points(d$B,d$Bias,pch=19,col='#286C91'); lines(d$B,d$Theory_Bias,col='#B58A45',lty=2,lwd=2)
      if(any(!is.finite(d$MCSE_Bias))) mtext('Some MCSEs unavailable',3,line=.1,cex=.65)
    }
    heading(paste('Bias and Monte Carlo uncertainty:',models[[id]]$label),'Points: empirical bias | Bars: approximate 95% MC intervals | Gold: theoretical or numerical bias')
  }
  save_figure <- function(name,fun,w=13,h=9) {
    for(ext in c('pdf','png')) {
      path <- file.path(out,'figures',paste0(name,'.',ext))
      if(ext=='pdf') pdf(path,width=w,height=h,useDingbats=FALSE) else png(path,width=w,height=h,units='in',res=300)
      tryCatch(fun(),finally=dev.off())
    }
  }
  save_figure('Figure_01_Standardised_RMSE',plot_precision)
  save_figure('Figure_02_Standardised_Bias',plot_bias)
  save_figure('Figure_03_Robust_Error_Q90',plot_robust)
  save_figure('Figure_04_Precision_vs_Theory',plot_benchmarks)
  save_figure('Figure_05_Heavy_Tails',plot_heavy)
  save_figure('Figure_06_Discrete_Quantile_Hits',plot_discrete)
  for(id in ids) save_figure(paste0('Bias_MCSE_',id),function() plot_bias_mc(id))

  # STAGE 8: Reproducibility package ------------------------------------
  saveRDS(list(population=population,design=design,reference=reference,
               simulation=simulation,performance=performance,convergence=convergence,
               checks=checks),file.path(out,'Paper02_Results.rds'))
  capture.output(sessionInfo(),file=file.path(out,'Session_Info.txt'))
  writeLines(c('StatInferra Paper 02 | Comparative Monte Carlo | Protocol 1.0',
    paste('Mode:',if(smoke) 'SMOKE TEST - DO NOT USE AS RESEARCH EVIDENCE' else 'FULL STUDY'),
    paste('M:',M,'| B:',paste(B_values,collapse=', '),'| seed:',seed),
    'Normal first, same RNG kind and seed as pilot. Sequential non-overlapping PRNG blocks.',
    'Each row is one sample, all six statistics paired. Discrete quantiles type 1; continuous type 7.',
    'All sample-statistic rows retained; original random observations not stored. RNG states reproduce samples.',
    'Finite-run metrics can be finite even when theoretical moments are infinite. See status fields.',
    'Cauchy mean, variance and SD have no finite population target; error metrics unavailable.',
    't3 variance has infinite MSE; empirical squared errors are descriptive only.',
    'MCSE suppressed when necessary moments do not exist; zeros in finite runs are not proof of certainty.',
    'Q90 absolute-error Monte Carlo intervals use binomial order-statistic ranks; conservative with ties.',
    'Exact, numerical and asymptotic theoretical references are explicitly labelled.',
    'Convergence exponents are descriptive fits, not asymptotic proofs. No substitution for zero errors.',
    'Figures use original values except stated scales and omissions. Full data in CSV/RDS.',
    'MD5 manifest covers exported files excluding itself. Keep the original R script with these outputs.'),file.path(out,'README.txt'))
  # Preserve source if this script was invoked through source() or Rscript.
  ofiles <- unlist(lapply(sys.frames(),function(f) if(!is.null(f$ofile)) as.character(f$ofile) else NULL))
  arg <- grep('^--file=',commandArgs(FALSE),value=TRUE)
  candidates <- unique(c(rev(ofiles),sub('^--file=','',arg)))
  candidates <- candidates[file.exists(candidates)&!dir.exists(candidates)]
  if(length(candidates)) file.copy(candidates[1],file.path(out,'Paper_02_Comparative_Monte_Carlo_v1.R'),overwrite=FALSE)
  files <- list.files(out,recursive=TRUE,full.names=TRUE)
  hash <- tools::md5sum(files)
  write_table(data.frame(File=substring(files,nchar(out)+2L),MD5=unname(hash)), '10_MD5_Manifest.csv')
  message('All ',sum(check),' integrity checks passed. Output: ',out)
  if(interactive()) print(head(performance[c('Model','B','Estimator','Bias','RMSE_Finite_Run','MSE_Status')],12))
  invisible(out)
}

paper02_output_dir <- run_paper02()
