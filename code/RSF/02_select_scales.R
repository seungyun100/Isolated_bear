source("code/01_config.R")
local({
  library(terra)
  out <- rsf_out
  s <- readRDS(file.path(out,"tables","sample_base_100m.rds"))
  grid <- rast(file.path(out,"rasters","forest_prop_100m.tif"))
  stopifnot(nrow(s)==20000L)
  terraOptions(memfrac=0.15,memmax=1,progress=0)
  vars <- c("BUD","DBF","ENF","VRM","ELE")
  scales <- c(25,50,100,150,250,500,1000,2000,4000)
  v <- rep(vars,each=9)
  sc <- rep(scales,5)
  names_in <- paste0(v,ifelse(v %in% vars[1:3],"1820",""),"_focal_",sc,".tif")
  files <- list.files(file.path(DATA,"candidate_predictors"),recursive=TRUE,full.names=TRUE)
  paths <- vapply(names_in,function(nm) {
    hits <- files[basename(files)==nm]
    if (length(hits)!=1L) stop(nm," matches: ",length(hits))
    hits[[1]]
  },character(1),USE.NAMES=FALSE)
  paths <- c(paths,file.path(DATA,"candidate_predictors","distance",c("DistMainR_notunnel_whole_mainland.tif","DistMinorR_notunnel_whole_mainland.tif","Dist_edge1820.tif")))
  labels <- c(paste(v,sc,sep="_"),"DistMainR","DistMinorR","DistEdge_signed")
  require_files(paths)
  process <- function(i) {
    cat(sprintf("[%02d/48] %s\n",i,labels[i]))
    rr <- crop(rast(paths[i]),grid,snap="out")
    g <- resample(rr,grid,method=if(i<=45) "average" else "bilinear",threads=FALSE)
    names(g) <- labels[i]
    dest <- file.path(out,"rasters",paste0(labels[i],"_100m.tif"))
    writeRaster(g,dest)
    layer <- rast(dest)
    stopifnot(compareGeom(layer,grid,stopOnError=FALSE))
    a <- values(layer,mat=FALSE)
    x <- a[s$cell]
    if (length(x)!=20000L || any(!is.finite(x))) stop("Invalid sampled values: ",labels[i])
    if (i==48L) stopifnot(min(a,na.rm=TRUE)<0,max(a,na.rm=TRUE)>0)
    stat <- data.frame(label=labels[i],n=length(x),min=min(x),mean=mean(x),max=max(x),negative=sum(x<0),positive=sum(x>0))
    fit <- NULL
    if (i<=45) {
      m <- glm(presence~x,data=data.frame(presence=s$presence,x=x),family=binomial())
      cc <- summary(m)$coefficients
      stopifnot(isTRUE(m$converged),"x" %in% rownames(cc),all(is.finite(cc)),is.finite(AIC(m)))
      fit <- data.frame(variable=v[i],scale=sc[i],n=nobs(m),beta=cc["x",1],SE=cc["x",2],z=cc["x",3],p=cc["x",4],AIC=AIC(m))
    }
    list(x=x,stat=stat,fit=fit)
  }
  fits <- vector("list",45)
  stats_list <- vector("list",48)
  for (i in seq_along(paths)) {
    item <- process(i)
    s[[labels[i]]] <- item$x
    stats_list[[i]] <- item$stat
    if (i<=45) fits[[i]] <- item$fit
    if (i%%4L==0L) gc()
  }
  tab <- do.call(rbind,fits)
  tab$delta_AIC <- tab$AIC-ave(tab$AIC,tab$variable,FUN=min)
  best <- tab[tab$delta_AIC==0, ,drop=FALSE]
  best <- best[!duplicated(best$variable), ,drop=FALSE]
  write.csv(tab,file.path(out,"scale_comparison.csv"),row.names=FALSE)
  write.csv(best,file.path(out,"best_scales.csv"),row.names=FALSE)
  saveRDS(s,file.path(out,"all_covariates.rds"))
})
