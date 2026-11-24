.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
suppressPackageStartupMessages(library(SKAT))
suppressPackageStartupMessages(library(MetaSKAT))
stopifnot(packageVersion("SKAT")=="2.2.5", packageVersion("MetaSKAT")=="0.90")
a <- commandArgs(trailingOnly=TRUE)
read_matrix <- function(p) as.matrix(read.table(p, header=FALSE))
# SKAT 2.2.5 uses all SVD U columns for deficient designs. Supply a full-rank
# basis so covariance adjustment retains precisely the original covariate span.
design <- function(cov) {
  z <- cbind(1,cov); s <- svd(z,nv=0)
  rank <- sum(s$d > max(dim(z))*.Machine$double.eps*s$d[1])
  if(rank==1) return("intercept")
  svd(scale(cov,center=TRUE,scale=FALSE),nv=0)$u[,seq_len(rank-1),drop=FALSE]
}
null <- function(y,x) {
  if(is.character(x)) SKAT_Null_Model(y~1,out_type="C",Adjustment=FALSE)
  else SKAT_Null_Model(y~x,out_type="C",Adjustment=FALSE)
}
if(a[1]=="check") {
  print(sessionInfo())
} else if(a[1]=="export") {
  # prepared directory, BED work directory, cutoff, phenotype index, output prefix
  y <- read_matrix(file.path(a[2],"A/pheno.txt"))[,as.integer(a[5])+1]
  cov <- read_matrix(file.path(a[2],"A/cov.txt")); obj <- null(y,design(cov))
  stopifnot(length(obj$id_include)==length(y),is.finite(obj$s2),obj$s2>0)
  Generate_Meta_Files(obj,file.path(a[3],"input.bed"),file.path(a[3],"input.bim"),
    file.path(a[3],paste0(a[4],".set")),paste0(a[6],".MSSD"),paste0(a[6],".MInfo"),length(y))
  expected <- read.table(file.path(a[3],paste0(a[4],".set")),colClasses="character")
  actual <- read.table(paste0(a[6],".MInfo"),header=TRUE,colClasses="character")
  pairs <- function(x,y) sort(paste(x,y,sep="\t"))
  stopifnot(identical(pairs(expected[,1],expected[,2]),pairs(actual$SetID,actual$SNPID)))
  write.table(data.frame(n=length(y),rank=ncol(obj$X1),variance=obj$s2),
              paste0(a[6],".null.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  print(sessionInfo())
} else if(a[1]=="combine") {
  # two prefixes, gene list, output CSV, model
  info <- Open_MSSD_File_2Read(paste0(a[2:3],".MSSD"),paste0(a[2:3],".MInfo"))
  genes <- readLines(a[4]); rows <- list()
  for(g in genes) {
    error <- ""
    fit <- tryCatch({
      if(!g %in% info$Set_unique) list(list(p.value=1),list(p.value=1))
      else lapply(c(0,1),function(r) MetaSKAT_MSSD_OneSet(info,g,combined.weight=a[6]=="Hom",
        is.separate=a[6]=="Het",weights.beta=c(1,25),method="davies",r.corr=r,MAF.cutoff=1,missing_cutoff=.15))
    },error=function(e) {error <<- conditionMessage(e); list(list(p.value=NA),list(p.value=NA))})
    conv <- fit[[1]]$param$Is_Converged
    rows[[length(rows)+1]] <- data.frame(gene_id=g,r_burden_p=fit[[2]]$p.value,
      r_skat_davies_p=fit[[1]]$p.value,r_skat_davies_converged=if(is.null(conv)) NA else conv,
      status=if(nzchar(error)) "error" else if(g %in% info$Set_unique) "ok" else "empty_both",error=error)
  }
  write.csv(do.call(rbind,rows),a[5],row.names=FALSE)
} else if(a[1]=="oracle") source(a[2],local=TRUE)
# Short-lived R processes release readers on exit; no private close API needed.
