future_fsApply <-
  function(x,FUN,...,simplify=TRUE, use.exprs=FALSE,
           parallel=TRUE)
  {
    if(missing(FUN))
      stop("fsApply function missing")
    FUN <- match.fun(FUN)
    if(!is.function(FUN))
      stop("This is not a function!")
    if(parallel){
      if(!requireNamespace("future.apply", quietly = TRUE))
        stop("For parallelization, please install future and future.apply.")
      res <- structure(future.apply::future_lapply(
        future.seed = TRUE,
        sampleNames(x),function(n) {
          y <- x[[n, returnType = "flowFrame"]]
          FUN(if(use.exprs) exprs(y) else y,...)
        }),names=sampleNames(x))} else {
          # row.names and sampleNames had damn well better match,
          # use this to give us access to the phenoData
          res <- structure(lapply(sampleNames(x),function(n) {
            #can't define coerce method for cytoframe
            #since there is already existing implitcit coerce
            #								 y <- as(x[[n]],"flowFrame")
            y <- x[[n, returnType = "flowFrame"]]
            FUN(if(use.exprs) exprs(y) else y,...)
          }),names=sampleNames(x))
        }
    if(simplify) {
      if(all(sapply(res,is,"flowFrame"))) {
        res <- as(res,"flowSet")
        phenoData(res) = phenoData(x)[sampleNames(x),]
      } else if(all(sapply(res,is.numeric)) || all(
        sapply(res,is.character)) &&
        diff(range(sapply(res,length))) == 0) {
        res <- do.call(rbind,res)
      }
    }
    res
  }
