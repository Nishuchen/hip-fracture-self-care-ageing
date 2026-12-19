source("scripts/08_aa_pair_input.R")
B <- as.integer(protocol$estimation$bootstrap_resamples)
cell8 <- c("report_Q1","report_Q4","negative_Q1","negative_Q4")
contrasts8 <- function(x) {
  names(x) <- cell8
  a <- x[[1]]-x[[2]]; b <- x[[3]]-x[[4]]
  p <- x[[1]]-x[[3]]; r <- x[[2]]-x[[4]]
  stopifnot(abs((p-r)-(a-b))<1e-8)
  c(x,report_gap=a,negative_gap=b,extra=a-b,report_minus_negative_Q1=p,report_minus_negative_Q4=r)
}
prepare8 <- function(v,q){
  d <- copy(v)
  d[,wealth:=q[rownum]]
  d <- d[wealth %in% c(1L,4L)]
  d[,`:=`(cell=1L+(wealth==4L)+2L*(1L-fx),age0=(age-75)/10)]
  stopifnot(!anyNA(d),all(d[,uniqueN(cell),by=k]$V1==4L),all(d[,uniqueN(wealth),by=country]$V1==2L))
  bycell <- d[,.(intervals=.N,adl=sum(outcome),persons=uniqueN(rownum),
                 households=uniqueN(group),mean_age=mean(age),waves=uniqueN(k),
                 countries=uniqueN(country)),by=cell][order(cell)]
  bycell[,category:=cell8[cell]]
  # Aggregate identical design rows in memory for the bootstrap likelihood.
  d[,ix:=.GRP,by=.(cell,age0,sex,k,country)]
  df <- d[!duplicated(ix)]
  stopifnot(identical(df$ix,seq_len(nrow(df))))
  f <- if(uniqueN(d$country)>1L)
         ~ 0 + factor(cell) + age0 + I(age0^2) + sex + factor(k) + factor(country) else
         ~ 0 + factor(cell) + age0 + I(age0^2) + sex + factor(k)
  X <- model.matrix(f,data=df)
  stopifnot(all(max.col(X[,1:4])==df$cell),all(rowSums(X[,1:4])==1))
  stats <- function(w) rowsum(cbind(n=w,hit=w*d$outcome),d$ix,reorder=FALSE)
  init <- stats(rep(1L,nrow(d)))
  fit <- glm.fit(X,cbind(init[,2],init[,1]-init[,2]),family=binomial())
  stopifnot(fit$converged,fit$rank==ncol(X),all(is.finite(fit$coefficients)))
  # Independent ungrouped reference GLM with explicit interaction.
  ref <- if(uniqueN(d$country)>1L)
     outcome ~ fx*factor(wealth)+age0+I(age0^2)+sex+factor(k)+factor(country) else
     outcome ~ fx*factor(wealth)+age0+I(age0^2)+sex+factor(k)
  other <- glm(ref,data=d,family=binomial())
  stopifnot(other$converged,max(abs(other$fitted.values-fit$fitted.values[d$ix]))<1e-5)
  target <- which(df$fx==1L)
  Z <- X[target,-(1:4),drop=FALSE]
  reference <- vapply(1:4,function(j){
    test <- copy(d[fx==1L])
    test[, `:=`(fx=as.integer(j<=2L),wealth=if(j%%2==1L)1L else 4L)]
    mean(predict(other,newdata=test,type="response"))
  },numeric(1))
  # glm.fit on a grouped binomial likelihood. If a resample has 0% or
  # 100% ADL in a cell, its limiting fitted probability is exactly 0 or 1.
  # Drop just that cell's likelihood for nuisance slopes, retain the target.
  fitonce <- function(freq,point=FALSE){
    st <- stats(freq[d$group])
    r <- rowsum(st,df$cell,reorder=TRUE)
    stopifnot(all(r[,1]>0),all(r[,1]>=r[,2]))
    rates <- r[,2]/r[,1]
    boundary <- rates %in% c(0,1)
    beta <- fit$coefficients
    if(!point){
      use <- st[,1]>0 & !boundary[df$cell]
      cols <- c(!boundary,rep(TRUE,ncol(X)-4L))
      newfit <- glm.fit(X[use,cols,drop=FALSE],cbind(st[use,2],st[use,1]-st[use,2]),
                  start=beta[cols],family=binomial(),control=glm.control(maxit=60L,epsilon=1e-10))
      stopifnot(newfit$converged,newfit$rank==sum(cols),all(is.finite(newfit$coefficients)))
      beta[cols] <- newfit$coefficients
    }
    eta <- as.numeric(Z%*%beta[-(1:4)])
    mass <- st[target,1]/sum(st[target,1])
    probs <- vapply(1:4,function(j) if(boundary[j]) rates[j] else sum(mass*plogis(eta+beta[j])),numeric(1))
    if(point){
      stopifnot(max(abs(probs-reference))<1e-6,
        max(abs(rates-bycell$adl/bycell$intervals))<1e-12)
    }
    c(setNames(contrasts8(100*rates),paste0("crude_",names(contrasts8(rates)))),
      setNames(contrasts8(100*probs),paste0("std_",names(contrasts8(probs)))),
      boundary=as.integer(any(boundary)))
  }
  list(fit=fitonce,counts=bycell)
}
analyse8 <- function(obj,co,mode,seed){
  v <- if(mode=="dated") obj$v[fx==0L | dated] else copy(obj$v)
  if(mode=="history")v[,outcome:=history]
  m <- ncol(obj$W)
  methods <- lapply(seq_len(m),function(i) prepare8(v,obj$W[,i]))
  counts <- rbindlist(lapply(seq_len(m),function(i)copy(methods[[i]]$counts)[,completion:=i]))
  counts[,`:=`(cohort=co,analysis=mode)]
  setcolorder(counts,c("cohort","analysis","completion","category"))
  get_est <- function(w,point=FALSE) do.call(cbind,lapply(methods,function(method)method$fit(w,point)))
  pt <- get_est(rep(1L,obj$ng),TRUE)
  cat(co,mode,"point estimates (pp)\n")
  print(round(rowMeans(pt),3))
  print(counts[,.(mean_visits=mean(intervals),mean_adl=mean(adl)),by=category])
  flush.console()
  set.seed(seed)
  sims <- array(NA_real_,dim=c(nrow(pt),m,B))
  for(i in 1:B){
    fr <- tabulate(sample.int(obj$ng,obj$ng,replace=TRUE),nbins=obj$ng)
    sims[,,i] <- get_est(fr)
    if(i%%100==0L){cat(co,mode,"resamples",i,"\n");flush.console()}
  }
  stopifnot(all(is.finite(sims)))
  boundary_draws <- sum(apply(sims[nrow(pt),,,drop=FALSE],3,max)>0)
  metrics <- rbindlist(lapply(seq_len(nrow(pt)-1L),function(j){
    x <- pt[j,]
    boot <- matrix(sims[j,,],nrow=m)
    within <- mean(apply(boot,1,var))
    between <- if(m>1L) var(x) else 0
    extra <- (1+1/m)*between
    deg <- if(extra>0) (m-1)*(1+within/extra)^2 else Inf
    se <- sqrt(within+extra)
    ci <- if(m==1L) as.numeric(quantile(boot,c(.025,.975))) else mean(x)+c(-1,1)*qt(.975,deg)*se
    data.table(cohort=co,analysis=mode,metric=rownames(pt)[j],
       estimate=mean(x),lo=ci[1L],hi=ci[2L],se=se,within_variance=within,between_variance=between,
       completions=m,draws=B,boundary_draws=boundary_draws,ci_method=if(m>1L)"Rubin_t" else "percentile")
  }))
  print(metrics[metric %in% c("std_extra","std_report_gap","std_negative_gap"),.(cohort,analysis,metric,estimate,lo,hi)])
  list(metrics=metrics,cells=counts)
}
run8 <- function(co) {
  seed <- seed7+800L+match(co,cohort7)
  set.seed(seed)
  obj <- input8(co)
  print(obj$desc)
  modes <- c("main","history",if(co=="share") "dated")
  res <- lapply(modes,function(mode)analyse8(obj,co,mode,seed))
  stopifnot(identical(res[[1]]$cells$intervals,res[[2]]$cells$intervals),
            all(res[[1]]$cells$adl<=res[[2]]$cells$adl))
  for(key in c("flow","desc"))save8(obj[[key]],paste0(co,"_",key),seed)
  for(key in c("metrics","cells"))save8(rbindlist(lapply(res,"[[",key)),paste0(co,"_",key),seed)
  cat("Finished",co,"\n")
}
if(sys.nframe()==0L){
  args <- commandArgs(TRUE)
  stopifnot(length(args)>0L,all(args %in% cohort7))
  for(co in args){run8(co);gc()}
}
