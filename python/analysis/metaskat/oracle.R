# One fresh R process per unit: compare only official package computations.
y <- lapply(a[5:6],function(p) read_matrix(file.path(p,"A/pheno.txt"))[,as.integer(a[7])+1])
x <- lapply(a[5:6],function(p) design(read_matrix(file.path(p,"A/cov.txt"))))
obj <- Meta_Null_Model(y,x,2,out_type="C")
info <- Open_MSSD_File_2Read(paste0(a[3:4],".MSSD"),paste0(a[3:4],".MInfo"))
trace("Met_SKAT_Get_Pvalue",where=asNamespace("MetaSKAT"),print=FALSE,
      tracer=quote(assign("captured",list(score=Score,cov=Phi),envir=.GlobalEnv)))
results <- list()
for(gene in info$Set_unique) {
  records <- lapply(info$EachInfo,function(i) i$Info[i$Info$SetID==gene,])
  ids <- unique(unlist(lapply(records,function(r) r$SNPID)))
  z <- read_matrix(file.path(a[8],paste0(gene,".txt")))
  stopifnot(ncol(z)==length(ids))
  for(model in c("Hom","Het")) for(rho in c(0,1)) {
    options <- list(combined.weight=model=="Hom",is.separate=model=="Het",weights.beta=c(1,25),method="davies",r.corr=rho,missing_cutoff=.15)
    captured <- NULL
    individual <- do.call(MetaSKAT_wZ,c(list(Z=z,obj=obj,impute.method="fixed"),options))
    direct <- captured; captured <- NULL
    summary <- do.call(MetaSKAT_MSSD_OneSet,c(list(Cohort.Info=info,SetID=gene,MAF.cutoff=1),options))
    score_error <- max(abs(direct$score-captured$score))/max(1,abs(direct$score))
    cov_error <- max(abs(direct$cov-captured$cov))/max(1,abs(direct$cov))
    p_error <- abs(individual$p.value-summary$p.value)
    stopifnot(score_error<1e-9,cov_error<2e-6,p_error<=2e-7+1e-5*abs(individual$p.value))
    results[[length(results)+1]] <- data.frame(gene=gene,model=model,rho=rho,variants=length(ids),
      p_abs_error=p_error,score_scaled_error=score_error,cov_scaled_error=cov_error)
  }
}
write.csv(do.call(rbind,results),file.path(a[8],"comparison.csv"),row.names=FALSE)
