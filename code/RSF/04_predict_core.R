source("code/01_config.R")
local({
  library(terra)
  library(sf)
  out <- rsf_out
  obj <- readRDS(file.path(out,"model.rds"))
  model <- obj$model
  pars <- obj$scaling
  files <- predictor_path("RSF",paste0(c("BUD_4000","DBF_4000","DistMainR","DistMinorR"),".tif"))
  require_files(files)
  r <- rast(files)
  stopifnot(all(res(r)==100),nlyr(r)==4)
  land <- rast(file.path(DATA,"landcover.tif"))
  zones <- st_read(file.path(out,"vectors","ABC.gpkg"),quiet=TRUE)
  A <- st_geometry(zones[zones$zone=="A",])
  grid <- r[[1]]
  val <- function(r) values(r,mat=FALSE)
  abc <- is.finite(val(rasterize(vect(st_as_sf(st_buffer(A,17800))),grid,field=1,touches=FALSE)))
  inside <- is.finite(val(rasterize(vect(st_as_sf(A)),grid,field=1,touches=FALSE)))
  dry <- val(resample(ifel(is.na(land),NA,ifel(land==0,0,1)),grid,method="average",threads=FALSE))>=0.5
  terms <- c("BUD","DBF","log_DistMainR","log_DistMinorR")
  z <- lapply(seq_along(terms),function(i) {
    v <- val(r[[i]])
    if(i>2) v <- log1p(v)
    j <- match(terms[i],pars$variable)
    (v-pars$mean[j])/pars$sd[j]
  })
  b <- coef(model)
  p <- 1/(1+exp(-(b[[1]]+z[[1]]*b[["BUD_z"]]+z[[2]]*b[["DBF_z"]]+z[[2]]^2*b[["I(DBF_z^2)"]]+z[[3]]*b[["log_DistMainR_z"]]+z[[4]]*b[["log_DistMinorR_z"]])))
  p[!is.finite(dry)|!dry] <- NA_real_
  q <- quantile(p[abc],seq(0,1,.1),type=7,na.rm=TRUE,names=FALSE)
  stopifnot(all(diff(q)>0))
  bins <- cut(p,c(-Inf,q[2:10],Inf),right=TRUE,labels=FALSE)
  savegrid <- function(x,n) writeRaster(setValues(rast(grid),x),file.path(out,paste0(n,".tif")),overwrite=TRUE)
  savegrid(p,"suitability_100m")
  savegrid(bins,"bins_100m")
  savegrid(ifelse(abc,bins,NA),"bins_ABC_100m")
  gps <- readRDS(file.path(PRIVATE,"retained_gps.rds"))
  stopifnot(all(c("real_id","x2_","y2_") %in% names(gps)))
  ids <- unique(gps$real_id)
  gps_bins <- bins[cellFromXY(grid,cbind(gps$x2_,gps$y2_))]
  stopifnot(all(gps_bins %in% 1:10))
  counts <- as.matrix(table(factor(gps$real_id,levels=ids),factor(gps_bins,levels=1:10)))
  threshold <- function(n) max(which(rev(cumsum(rev(n)))/sum(n)>=.90))
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  set.seed(20261102)
  boot <- t(replicate(1000,{
    n <- colSums(counts[match(sample(ids,length(ids),replace=TRUE),ids),,drop=FALSE])
    c(threshold_bin=threshold(n),n_locations=sum(n))
  }))
  write.csv(boot,file.path(out,"bootstrap.csv"),row.names=FALSE)
  yes <- is.finite(bins)&bins>=8
  suitable <- setValues(rast(grid),ifelse(yes,1,NA))
  pid <- val(patches(suitable,directions=8))
  keys <- sort(unique(pid[yes]))
  tab <- data.frame(patch=keys,cells=tabulate(match(pid[yes],keys),length(keys)),A_cells=tabulate(match(pid[yes&inside],keys),length(keys)))
  tab$km2 <- tab$cells/100
  core <- tab[tab$km2>=62.4,,drop=FALSE]
  write.csv(core,file.path(out,"core_summary.csv"),row.names=FALSE)
  savegrid(ifelse(pid %in% core$patch & inside,1,NA),"start_domain")
  savegrid(ifelse(pid %in% core$patch[core$A_cells==0],pid,NA),"target_ID")
  savegrid(ifelse(pid %in% core$patch,pid,NA),"core_ID")
  write.csv(data.frame(suitable_km2=sum(yes)/100,n_core=nrow(core),n_targets=sum(core$A_cells==0)),file.path(out,"area_summary.csv"),row.names=FALSE)
})
