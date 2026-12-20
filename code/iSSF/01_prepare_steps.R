source("code/01_config.R")
local({
  resolution <- 100L
  out <- issf_out
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  data_dir <- file.path(out,"data")
  dir.create(data_dir,showWarnings=FALSE)
  sc <- readRDS(file.path(PRIVATE,"scaling_parameters_reference_10m.RDS"))
  d <- as.data.frame(readRDS(file.path(PRIVATE,paste0("df_sens_full_",resolution,"m.RDS"))))
  movement <- c("sl_","log_sl_","cos_ta_","log_sl_:cos_ta_")
  keys <- c("end_ELE","end_VRM","start_VRM","end_PBUD","end_PDBF","start_PDBF",
            "log_end_DistMainR","log_end_DistMinorR","log_start_DistMinorR","log_end_DistEdgeAbs")
  ends <- c("z_end_ELE","z_end_ELE2","z_end_VRM","z_end_VRM2","z_end_PBUD","z_end_PDBF","z_end_PDBF2",
            "z_log_end_DistMainR","z_log_end_DistMinorR","z_log_end_DistEdgeAbs")
  starts <- c("z_start_VRM","z_start_PDBF","z_log_start_DistMinorR")
  finite <- c(movement[1:3],ends,starts)
  basic <- c("candidate_row_id","id","year","step_id_","step_id_id_year","case_","x1_","y1_","x2_","y2_","t1_","t2_","sl_","ta_","log_sl_","cos_ta_")
  prepare <- function(x) {
    x$real_id <- sub("_[0-9]{4}$","",x$id)
    x$Sex <- ifelse(grepl("^F",x$real_id,ignore.case=TRUE),"Female",ifelse(grepl("^M",x$real_id,ignore.case=TRUE),"Male",NA_character_))
    md <- format(x$t1_,"%m-%d")
    x$Season <- ifelse(md>="06-01" & md<="07-31","Mating",ifelse(md>="09-01" & md<="10-31","Hyperphagia",NA_character_))
    x$year <- as.integer(format(x$t1_,"%Y"))
    x$period <- ifelse(x$year<=2014,"E","L")
    x$case_ <- as.integer(x$case_)
    x <- x[!is.na(x$Sex)&!is.na(x$Season), ,drop=FALSE]
    x$id_season <- paste(x$id,x$Season,sep="__")
    for(k in keys) {
      if(startsWith(k,"log_")) x[[k]] <- log(pmax(x[[sub("^log_","",k)]],0.0001))
      x[[paste0("z_",k)]] <- (x[[k]]-sc[[k]][["mean"]])/sc[[k]][["sd"]]
    }
    for(k in c("z_end_ELE","z_end_VRM","z_end_PDBF")) x[[paste0(k,"2")]] <- x[[k]]^2
    stopifnot(!anyNA(x$step_id_id_year))
    g <- match(x$step_id_id_year,unique(x$step_id_id_year))
    valid <- Reduce("&",lapply(x[finite],is.finite))
    ng <- max(g)
    good <- tabulate(g[!valid],ng)==0 & tabulate(g[x$case_==1],ng)==1
    x <- x[good[g], ,drop=FALSE]
    n <- table(x$id_season[x$case_==1])
    x[x$id_season %in% names(n)[n>=80], ,drop=FALSE]
  }

  def <- list(final_model_terms=c(movement,ends,paste0("log_sl_:",starts)),min_used_steps=80L)
  x <- prepare(d)
  if(resolution==100L) stopifnot(nrow(x)==207064L,sum(x$case_==1)==18824L,length(unique(x$id_season))==41L)
  saveRDS(x,file.path(data_dir,"FINAL_iSSF_data_100m_filtered.RDS"))
  saveRDS(def,file.path(data_dir,"FINAL_iSSF_model_definition.RDS"))
  saveRDS(sc,file.path(data_dir,"FINAL_scaling_parameters_reference_10m.RDS"))
})
