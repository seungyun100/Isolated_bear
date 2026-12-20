source("code/01_config.R")
local({
  library(terra)
  out <- rsf_out
  s <- readRDS(file.path(out,"all_covariates.rds"))
  best <- read.csv(file.path(out,"best_scales.csv"))
  saveq <- function(x,n) write.csv(x,file.path(out,paste0(n,".csv")),row.names=FALSE)
  stopifnot(nrow(s)==20000L,nrow(best)==5L)
  audit <- new.env()
  audit$rows <- list()
  fit <- function(f,d,id) {
    w <- character()
    m <- withCallingHandlers(glm(f,data=d,family=binomial()),warning=function(e) {
      w <<- c(w,conditionMessage(e))
      invokeRestart("muffleWarning")
    })
    p <- fitted(m)
    eps <- 10*.Machine$double.eps
    audit$rows[[id]] <- data.frame(model=id,n=length(p),converged=m$converged,full_rank=m$rank==length(coef(m)),
      near_zero=sum(p<eps),near_one=sum(p>1-eps),max_abs_beta=max(abs(coef(m))),warnings=length(w),message=paste(unique(w),collapse=" | "))
    if (!isTRUE(m$converged) || any(!is.finite(coef(m)))) {
      saveq(do.call(rbind,audit$rows),"fit_diagnostics")
      stop("Review fit: ",id)
    }
    m
  }
  d <- s[c("cell","x","y","presence","zone","DistEdge_signed")]
  for(i in seq_len(nrow(best))) d[[best$variable[i]]] <- s[[paste(best$variable[i],best$scale[i],sep="_")]]
  d$log_DistMainR <- log1p(s$DistMainR)
  d$log_DistMinorR <- log1p(s$DistMinorR)
  d$abs_DistEdge <- abs(s$DistEdge_signed)
  edge <- rast(file.path(out,"rasters","DistEdge_signed_100m.tif"))
  land <- rast(file.path(DATA,"landcover.tif"))
  stopifnot(same.crs(land,edge),nlyr(edge)==1L,nlyr(land)==1L)
  center <- resample(crop(land,edge,snap="out"),edge,method="near",threads=FALSE)
  forest <- values(center,mat=FALSE) %in% c(6,7,8,9,11)
  a <- values(edge,mat=FALSE)
  stopifnot(all(a[s$cell]==d$DistEdge_signed))
  pos <- mean(forest[which(a>0)])
  neg <- mean(forest[which(a<0)])
  stopifnot(is.finite(pos),is.finite(neg),pos!=neg)
  d$outside_forest <- as.integer(if(pos>neg) d$DistEdge_signed<0 else d$DistEdge_signed>0)
  saveq(data.frame(positive_forest=pos,negative_forest=neg,outside_sign=if(pos>neg) "negative" else "positive"),"edge_sign")
  v <- c("BUD","DBF","ENF","VRM","ELE","log_DistMainR","log_DistMinorR","abs_DistEdge")
  pars <- data.frame(variable=v,mean=unname(vapply(d[v],mean,numeric(1))),sd=unname(vapply(d[v],sd,numeric(1))))
  stopifnot(all(is.finite(pars$mean)),all(pars$sd>0))
  for(i in seq_along(v)) d[[paste0(v[i],"_z")]] <- (d[[v[i]]]-pars$mean[i])/pars$sd[i]
  saveq(pars,"scaling")
  saveq(data.frame(variable=v,cor(d[v])),"correlations")
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  set.seed(20261025)
  d$fold <- kmeans(scale(d[c("x","y")]),centers=4,nstart=100)$cluster
  stopifnot(all(table(d$fold,d$presence)>0))
  saveRDS(d,file.path(out,"sample_folds_private.rds"))
  linear <- presence~BUD_z+DBF_z+log_DistMainR_z+log_DistMinorR_z
  base <- presence~BUD_z+DBF_z+I(DBF_z^2)+log_DistMainR_z+log_DistMinorR_z
  vrm <- presence~BUD_z+DBF_z+I(DBF_z^2)+VRM_z+log_DistMainR_z+log_DistMinorR_z
  forms <- list(linear_DBF=linear,base=base,VRM=vrm,Edge=update(base,.~.+abs_DistEdge_z*outside_forest),
                VRM_Edge=update(vrm,.~.+abs_DistEdge_z*outside_forest))
  scores <- coefs <- models <- list()
  for(n in names(forms)) {
    for(j in 1:4) {
      id <- paste0(n,"_",j)
      test <- d[d$fold==j, ,drop=FALSE]
      m <- fit(forms[[n]],d[d$fold!=j, ,drop=FALSE],id)
      p <- predict(m,newdata=test,type="response")
      y <- test$presence
      stopifnot(all(is.finite(p)))
      k <- sum(y)
      auc <- (sum(rank(p)[y==1])-k*(k+1)/2)/(k*(length(y)-k))
      z <- pmin(pmax(p,1e-15),1-1e-15)
      scores[[id]] <- data.frame(model=n,fold=j,n_test=length(y),AUC=auc,logloss=-mean(y*log(z)+(1-y)*log(1-z)),Brier=mean((y-p)^2))
      coefs[[id]] <- data.frame(model=n,fold=j,term=names(coef(m)),beta=unname(coef(m)))
    }
    models[[n]] <- fit(forms[[n]],d,paste0(n,"_full"))
  }
  cv <- do.call(rbind,scores)
  saveq(do.call(rbind,coefs),"fold_coefficients")
  saveq(do.call(rbind,audit$rows),"fit_diagnostics")
  sm <- aggregate(cbind(AUC,logloss,Brier)~model,cv,mean)
  sm$AIC <- vapply(sm$model,function(n) AIC(models[[n]]),numeric(1))
  saveq(sm,"CV_summary")
  candidates <- sm[sm$model!="linear_DBF",]
  winner <- candidates$model[which.min(candidates$logloss)]
  final <- models[[winner]]
  cc <- summary(final)$coefficients
  cf <- data.frame(variable=rownames(cc),beta=cc[,1],SE=cc[,2])
  stopifnot(winner=="base")
  saveq(cf,"coefficients")
  saveRDS(list(model=final,scaling=pars,winner=winner),file.path(out,"model.rds"))
})
