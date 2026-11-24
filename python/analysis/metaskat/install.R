lib <- Sys.getenv("R_LIBS_USER")
dir.create(lib, recursive=TRUE, showWarnings=FALSE)
.libPaths(c(lib, .libPaths()))
options(repos=c(CRAN="https://cran.r-project.org"))
versions <- c(SKAT="2.2.5", MetaSKAT="0.90")
for(p in names(versions)) {
  if(dir.exists(file.path(lib,p)) && as.character(packageVersion(p,lib.loc=lib))==versions[p]) next
  deps <- c("Rcpp", "RcppEigen", "RSpectra", "SPAtest")
  missing <- deps[!vapply(deps, requireNamespace, logical(1), quietly=TRUE)]
  if(length(missing)) install.packages(missing, lib=lib)
  tarball <- file.path(dirname(lib), "downloads", paste0(p,"_",versions[p],".tar.gz"))
  if(!file.exists(tarball)) {
    dir.create(dirname(tarball), recursive=TRUE, showWarnings=FALSE)
    url <- paste0(getOption("repos")[1],"/src/contrib/")
    result <- try(download.file(paste0(url,basename(tarball)),tarball,quiet=TRUE),silent=TRUE)
    if(inherits(result,"try-error") || result!=0) download.file(paste0(url,"Archive/",p,"/",basename(tarball)),tarball)
  }
  install.packages(tarball, repos=NULL, type="source", lib=lib)
}
stopifnot(all(vapply(names(versions), function(p) as.character(packageVersion(p)), "") == versions))
