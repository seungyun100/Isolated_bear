source("code/01_config.R")
local({
  library(amt)
  library(survival)
  library(dplyr)
  out <- issf_out
  dir.create(file.path(out,"models"),showWarnings=FALSE)
  inp <- file.path(out,"data",c("FINAL_iSSF_data_100m_filtered.RDS","FINAL_iSSF_model_definition.RDS","FINAL_scaling_parameters_reference_10m.RDS"))
  d <- readRDS(inp[1])
  def <- readRDS(inp[2])
  tt <- def$final_model_terms
  vars <- unique(c("case_","step_id_id_year","Sex","Season","id","real_id","id_season","candidate_row_id",unlist(strsplit(tt,":",fixed=TRUE))))
  stopifnot(is.data.frame(d),length(tt)==17L,!anyDuplicated(tt),all(vars %in% names(d)),nrow(d)==207064L,
            !anyNA(d[vars]),!anyDuplicated(d$candidate_row_id),all(d$case_ %in% 0:1))
  u <- d[d$case_==1L, ,drop=FALSE]
  g <- match(d$step_id_id_year,u$step_id_id_year)
  stopifnot(nrow(u)==18824L,length(unique(u$real_id))==12L,length(unique(u$id_season))==41L,
            !anyDuplicated(u$step_id_id_year),!anyNA(g),all(tabulate(g,nrow(u))==11L),
            all(d$id_season==u$id_season[g]),all(u$sl_>20),sum(d$case_==0L & d$sl_<=20)==55169L,
            all(table(as.character(u$id_season))>=80L))
  expected <- c(Female__Hyperphagia=8781L,Female__Mating=5261L,Male__Hyperphagia=3398L,Male__Mating=1384L)
  key <- function(x) paste(x$Sex,x$Season,sep="__")
  idx <- unique(u[c("Sex","Season","real_id","id","id_season")])
  idx <- idx[order(idx$Sex,idx$Season,idx$real_id,idx$id_season), ,drop=FALSE]
  stopifnot(nrow(idx)==41L,all(table(key(u))[names(expected)]==expected),
            all(table(key(idx))[names(expected)]==c(17,10,10,4)),
            all(table(key(unique(idx[c("Sex","Season","real_id")])))[names(expected)]==c(7,7,5,2)))
  filenames <- c("02_track_coefficients_100m.csv","02_individual_IVW_coefficients_100m.csv","FINAL_population_coefficients_100m.csv","FINAL_iSSF_simulation_beta_100m.RDS")
  pool <- function(x,by) {
    x$w <- 1/x$std_error^2
    x$bw <- x$estimate*x$w
    x$n_fits <- 1L
    t <- aggregate(x[c("w","bw","n_fits")],by=x[c(by,"term")],FUN=sum)
    t$estimate <- t$bw/t$w
    t$std_error <- sqrt(1/t$w)
    t$conf_low <- t$estimate-1.96*t$std_error
    t$conf_high <- t$estimate+1.96*t$std_error
    t$w <- t$bw <- NULL
    stopifnot(all(is.finite(t$estimate)),all(is.finite(t$std_error)),all(t$std_error>0))
    t
  }
  set.seed(42)
  f <- as.formula(paste("case_ ~",paste(tt,collapse=" + "),"+ strata(step_id_id_year)"),env=globalenv())
  fits <- vector("list",41)
  warnings_by_track <- character(41)
  for(i in seq_len(41)) {
    track <- idx$id_season[i]
    x <- d[d$id_season==track, ,drop=FALSE]
    cat(sprintf("Track %02d/41 (%d used)\n",i,sum(x$case_)))
    w <- character()
    fit <- withCallingHandlers(amt::fit_issf(data=x,formula=f,model=TRUE),warning=function(e) {
      w <<- c(w,conditionMessage(e))
      invokeRestart("muffleWarning")
    })
    warnings_by_track[i] <- paste(unique(w),collapse=" | ")
    if(length(w)) cat("Warning:",warnings_by_track[i],"\n")
    stopifnot(!is.null(fit$model))
    b <- coef(fit$model)
    V <- vcov(fit$model)
    stopifnot(length(b)==17L,setequal(names(b),tt),all(is.finite(b)),is.matrix(V),
              identical(rownames(V),names(b)),identical(colnames(V),names(b)),all(is.finite(diag(V))),all(diag(V)>0))
    se <- sqrt(diag(V))
    fits[[i]] <- data.frame(Sex=x$Sex[1],Season=x$Season[1],real_id=x$real_id[1],id=x$id[1],id_season=track,
                            term=names(b),estimate=unname(b),std_error=unname(se),conf_low=unname(b-1.96*se),conf_high=unname(b+1.96*se))
    saveRDS(fit,file.path(out,"models",sprintf("track_%02d.rds",i)))
  }
  write.csv(data.frame(idx,warning=warnings_by_track),file.path(out,"track_index_private.csv"),row.names=FALSE)
  tracktab <- do.call(rbind,fits)
  ind <- pool(tracktab,c("Sex","Season","real_id"))
  ind$n_tracks <- ind$n_fits
  pop <- pool(ind,c("Sex","Season"))
  pop$n_individuals <- pop$n_fits
  pop$n_tracks <- as.integer(table(key(idx))[key(pop)])
  pop$n_used_steps <- unname(expected[key(pop)])
  tables <- list(tracktab,ind,pop)
  for(i in 1:3) {
    write.csv(tables[[i]],file.path(out,filenames[i]),row.names=FALSE)
    saveRDS(tables[[i]],file.path(out,sub("[.]csv$",".RDS",filenames[i])))
  }

  betas <- setNames(lapply(names(expected),function(k) {
    p <- pop[key(pop)==k,,drop=FALSE]
    stopifnot(nrow(p)==17L,setequal(p$term,tt))
    setNames(p$estimate,p$term)[tt]
  }),names(expected))
  saveRDS(betas,file.path(out,filenames[4]))
})
