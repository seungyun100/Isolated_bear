source("code/01_config.R")
library(ggplot2)
local({
  library(terra)
  obj <- readRDS(file.path(rsf_out,"model.rds"))
  abc <- crop(rast(file.path(rsf_out,"bins_ABC_100m.tif")),rast(file.path(rsf_out,"rasters","forest_prop_100m.tif")))
  full <- rast(file.path(rsf_out,"bins_100m.tif"))
  stopifnot(nlyr(abc)==1L,nlyr(full)==1L,all(res(abc)==100),same.crs(abc,full))
  clipped <- crop(full,abc)
  stopifnot(compareGeom(abc,clipped,stopOnError=FALSE))
  val <- function(r) values(r,mat=FALSE)
  idx <- which(is.finite(val(abc)))
  bins <- val(clipped)[idx]
  stopifnot(length(idx)>0L,all(bins==val(abc)[idx]),all(bins %in% 1:10),all(tabulate(bins,10)>0))
  keys <- c("ELE_4000","VRM_4000","DBF_4000","ENF_2000","DistEdge_signed","BUD_4000","DistMainR","DistMinorR")
  labs <- c("Elevation (m)","Terrain ruggedness (VRM)","Deciduous broadleaf forest (proportion)",
            "Evergreen needleleaf forest (proportion)","Signed distance to forest edge (m)",
            "Built-up area (proportion)","Distance to main road (m)","Distance to minor road (m)")
  paths <- file.path(rsf_out,"rasters",paste0(keys,"_100m.tif"))
  stopifnot(all(file.exists(paths)))
  out <- rsf_out
  load_one <- function(i) {
    rr <- rast(paths[i])
    stopifnot(nlyr(rr)==1L,same.crs(rr,abc),all(res(rr)==100))
    r <- crop(rr,abc)
    stopifnot(compareGeom(r,abc,stopOnError=FALSE))
    y <- val(r)[idx]
    x <- split(y,factor(bins,levels=1:10))
    x <- lapply(x,function(a) a[is.finite(a)])
    stopifnot(length(x)==10L,all(lengths(x)>0),diff(range(unlist(x)))>0)
    x
  }
  first <- load_one(1L)
  cat("ABC bin and elevation check:",length(idx),"cells\n")
  xs <- c(list(first),lapply(2:8,load_one))
  sums <- do.call(rbind,lapply(1:8,function(i) {
    x <- xs[[i]]
    do.call(rbind,lapply(1:10,function(j) {
      y <- x[[j]]
      q <- unname(quantile(y,c(.05,.25,.5,.75,.95),type=7))
      data.frame(variable=keys[i],bin=j,n=length(y),missing=sum(bins==j)-length(y),
                 min=min(y),q05=q[1],q25=q[2],median=q[3],q75=q[4],q95=q[5],max=max(y),
                 mean=mean(y),zero_fraction=mean(y==0),ABC_mean=mean(unlist(x)))
    }))
  }))
  write.csv(sums,file.path(out,"Fig5_summary.csv"),row.names=FALSE)
  mat <- summary(obj$model)$coefficients
  terms <- c("DBF_z","I(DBF_z^2)","BUD_z","log_DistMainR_z","log_DistMinorR_z")
  labels4 <- c("Deciduous broadleaf forest","Deciduous broadleaf forest²","Built-up area",
               "Distance to main road","Distance to minor road")
  stopifnot(all(terms %in% rownames(mat)),all(c("Estimate","Std. Error") %in% colnames(mat)))
  cf <- data.frame(term=terms,label=factor(labels4,levels=rev(labels4)),beta=mat[terms,"Estimate"],SE=mat[terms,"Std. Error"])
  cf$lo <- cf$beta-1.96*cf$SE
  cf$hi <- cf$beta+1.96*cf$SE
  stopifnot(all(is.finite(cf$lo)),all(cf$hi>cf$lo))
  write.csv(cf,file.path(out,"Fig4_coefficients.csv"),row.names=FALSE,fileEncoding="UTF-8")
  p4 <- ggplot(cf,aes(x=beta,y=label)) +
    geom_vline(xintercept=0,linetype="dashed",linewidth=0.5) +
    geom_errorbar(aes(xmin=lo,xmax=hi),orientation="y",width=0.16,linewidth=0.65) +
    geom_point(size=2.5) +
    labs(x="Standardized coefficient estimate",y=NULL) +
    theme_bw(base_size=11) +
    theme(panel.grid=element_blank(),axis.title=element_text(size=11),
          axis.text=element_text(size=9),plot.margin=margin(8,8,8,8))
  labels5 <- c("Elevation (m)","VRM","Deciduous broadleaf\nforest (proportion)",
               "Evergreen needleleaf\nforest (proportion)","Distance to\nforest edge (m)",
               "Built-up area\n(proportion)","Distance to\nmain road (m)","Distance to\nminor road (m)")
  sums$panel <- factor(sums$variable,levels=keys,labels=labels5)
  means <- unique(sums[c("panel","ABC_mean")])
  stopifnot(nrow(means)==8L,nrow(sums)==80L,all(table(sums$panel,sums$bin)==1L),
            all(sums$q05<=sums$q25),all(sums$q25<=sums$median),
            all(sums$median<=sums$q75),all(sums$q75<=sums$q95))
  shade <- data.frame(left=7.5,right=10.5)
  p5 <- ggplot(sums) +
    geom_rect(data=shade,aes(xmin=left,xmax=right),ymin=-Inf,ymax=Inf,fill="grey75",alpha=0.22) +
    geom_hline(data=means,aes(yintercept=ABC_mean),linetype="dashed",linewidth=0.55,colour="grey40") +
    geom_segment(aes(x=bin,xend=bin,y=q05,yend=q95),linewidth=0.40,colour="grey35") +
    geom_segment(aes(x=bin-0.13,xend=bin+0.13,y=q05,yend=q05),linewidth=0.40,colour="grey35") +
    geom_segment(aes(x=bin-0.13,xend=bin+0.13,y=q95,yend=q95),linewidth=0.40,colour="grey35") +
    geom_rect(aes(xmin=bin-0.27,xmax=bin+0.27,ymin=q25,ymax=q75),fill="white",colour="grey30",linewidth=0.55) +
    geom_segment(aes(x=bin-0.27,xend=bin+0.27,y=median,yend=median),linewidth=0.75,colour="grey10") +
    facet_grid(rows=vars(panel),scales="free_y",switch="y") +
    scale_x_continuous(breaks=1:10,limits=c(0.5,10.5),expand=c(0,0)) +
    labs(x="Landscape suitability bin (low to high)",y=NULL) +
    theme_bw(base_size=14) +
    theme(panel.background=element_rect(fill="white",colour=NA),
          panel.border=element_rect(fill=NA,colour="grey55",linewidth=0.55),
          panel.grid.major.x=element_blank(),panel.grid.minor=element_blank(),
          panel.grid.major.y=element_line(colour="grey87",linewidth=0.45),
          strip.background=element_blank(),strip.placement="outside",
          strip.text.y.left=element_text(angle=0,size=14,colour="grey15",lineheight=0.95,margin=margin(r=18)),
          axis.text.x=element_text(size=12,colour="grey20"),axis.text.y=element_text(size=11,colour="grey20"),
          axis.title.x=element_text(size=14,colour="grey15",margin=margin(t=8)),
          panel.spacing.y=grid::unit(0.12,"lines"),plot.margin=margin(t=8,r=12,b=8,l=8))
  stopifnot(nrow(ggplot_build(p4)$data[[2]])==5L,nrow(ggplot_build(p5)$data[[6]])==80L)
  ggsave(file.path(out,"Fig4_RSF_coefficients.png"),p4,width=6.5,height=4.5,dpi=400,bg="white")
  ggsave(file.path(out,"Fig5_ABC_boxplots.png"),p5,width=9.4,height=12.8,dpi=400,bg="white")
  print(aggregate(cbind(n,missing)~variable,data=sums,FUN=sum))
  cat("PNG and tables saved in",out,"\n")
})
