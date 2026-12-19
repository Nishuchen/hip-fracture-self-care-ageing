# Internal, piped only: Rscript ... <cohort> <imputation>, no file exports.
if(!identical(Sys.getenv("S7_PARENT"), "joint")) stop("Use the Stage 7 driver")
source("R/stage5_adl.R")
args <- commandArgs(TRUE)
a <- s5args(args[1],as.integer(args[2]))
x <- s5data(a)
if(a$co=="share"){
  source("scripts/07_share.R")
  target <- s7_share_base(x[k==0L,id])
  x <- x[id %in% target$id]
  x[, wealth_q := target$wealth_q[match(id,target$id)]]
  x[, study_country := factor(target$country[match(id,target$id)])]
  stopifnot(nlevels(x$study_country)==13L,!anyNA(x$study_country))
}
invisible(assert_cdm_valid(x,a$co,active_nodes=a$active))
stopifnot(!anyNA(x[,a$active,with=FALSE])) # active nodes only
x[, ':='(.stage2_outcome=y_comp,.stage2_compete=d_death)]
x <- stage2_ipcw_panel(x,a$active,a$k)
setorder(x,id,k)
b <- x[k==0L]
base_names <- stage2_base_present(x)
base_names <- setdiff(base_names,c("sex","wealth_q","age_base"))
# Same spline basis and fixed knot locations for all resamples in this imputation.
if (a$rr>=2) {
  ns1 <- splines::ns(x[k>0L,age_base],df=3)
  ag <- predict(ns1,b$age_base)
} else ag <- matrix((b$age_base-75)/10,ncol=1)
colnames(ag)<-paste0("AGE",seq_len(ncol(ag)))
if(a$co=="share") base_names <- c(base_names,"study_country")
base <- cbind(ag,model.matrix(reformulate(base_names),b)[,-1,drop=FALSE])
colnames(base)<-paste0("X",seq_len(ncol(base)))
cluster <- if (a$co=="charls") substr(b$id,1L,9L) else b$id
bb <- data.table(cluster=match(cluster,unique(cluster))-1L,
                 sx=as.integer(as.character(b$sex)),wq=as.integer(as.character(b$wealth_q)),
                 ab=s3_age_band(b$age_base)-1L,base)
ord <- match(x$id,b$id)
out <- cbind(x[,c("k","ipcw","y_comp","y_hipfx","d_death",a$active),with=FALSE],bb[ord])
stopifnot(!anyNA(out), all(out$sx%in%1:2), all(out$wq%in%1:4),all(out$ab%in%0:3))
# Only sequential local group numbers, no participant or household identifiers.
fwrite(out,file="",sep=",",quote=FALSE,nThread=1L)
