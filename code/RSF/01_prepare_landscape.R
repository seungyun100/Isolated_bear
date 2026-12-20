source("code/01_config.R")
local({
  library(terra)
  library(sf)
  out <- rsf_out
  for (d in c("rasters","tables","vectors")) dir.create(file.path(out,d),showWarnings=FALSE)
  shp <- file.path(PRIVATE,"confirmed_occurrence.gpkg")
  land <- file.path(DATA,"landcover.tif")
  require_files(c(shp,land))
  A <- st_transform(st_union(st_make_valid(st_read(shp,quiet=TRUE))),32653)
  inner <- st_buffer(A,8900)
  B <- st_make_valid(st_difference(inner,A))
  C <- st_make_valid(st_difference(st_buffer(A,17800),inner))
  zones <- st_sf(zone=c("A","B","C"),geometry=c(A,B,C))
  areas <- as.numeric(st_area(zones))/1e6
  stopifnot(length(areas)==3L,all(is.finite(areas)),all(areas>0))
  st_write(zones,file.path(out,"vectors","ABC.gpkg"),quiet=TRUE)
  b <- st_bbox(C)
  grid <- rast(xmin=floor(b[[1]]/100)*100,xmax=ceiling(b[[3]]/100)*100,
               ymin=floor(b[[2]]/100)*100,ymax=ceiling(b[[4]]/100)*100,resolution=100,crs="EPSG:32653")
  lulc <- rast(land)
  stopifnot(nlyr(lulc)==1L,isTRUE(st_crs(crs(lulc))==st_crs(32653)))
  forest_fraction <- function(g) {
    x <- crop(lulc,g,snap="out")
    f <- ifel(x==0,NA,ifel(x %in% c(6,7,8,9,11),1,0))
    resample(f,g,method="average",threads=FALSE)
  }
  # Sequential smoke test on a small interior tile.
  xy <- st_coordinates(st_point_on_surface(A))[1,1:2]
  tile <- crop(grid,ext(xy[1]-500,xy[1]+500,xy[2]-500,xy[2]+500))
  trial <- forest_fraction(tile)
  vals <- values(trial,mat=FALSE)
  stopifnot(compareGeom(tile,trial,stopOnError=FALSE),any(is.finite(vals)),all(vals>=0 & vals<=1,na.rm=TRUE))
  cat("Tile test passed. Preparing sampling domain.\n")
  fp <- forest_fraction(grid)
  names(fp) <- "forest_prop"
  stopifnot(compareGeom(grid,fp,stopOnError=FALSE))
  writeRaster(fp,file.path(out,"rasters","forest_prop_100m.tif"))
  domain <- function(poly,label) {
    m <- mask(fp,vect(poly),touches=FALSE)>=0.5
    writeRaster(ifel(m,1,NA),file.path(out,"rasters",paste0("eligible_domain_",label,"_100m.tif")))
    which(values(m,mat=FALSE)==1)
  }
  a <- domain(A,"A")
  c_cells <- domain(C,"C")
  counts <- c(length(a),length(c_cells))
  print(data.frame(zone=c("A","B","C"),area_km2=areas,eligible=c(counts[1],NA,counts[2])))
  stopifnot(all(counts>=10000L),!length(intersect(a,c_cells)))
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  set.seed(20261025)
  cells <- c(sample(a,10000L,replace=FALSE),sample(c_cells,10000L,replace=FALSE))
  xy <- xyFromCell(grid,cells)
  s <- data.frame(cell=cells,x=xy[,1],y=xy[,2],zone=rep(c("A","C"),each=10000L),
                  presence=rep(c(1L,0L),each=10000L),forest_prop=values(fp,mat=FALSE)[cells])
  stopifnot(nrow(s)==20000L,!anyNA(s),!anyDuplicated(s$cell),all(s$forest_prop>=0.5))
  saveRDS(s,file.path(out,"tables","sample_base_100m.rds"))
  write.csv(s,file.path(out,"tables","sample_base_100m.csv"),row.names=FALSE)
})
