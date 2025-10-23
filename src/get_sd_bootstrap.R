# for time to dropout setting
get_sd_bootstrap<- function(JM.fit, simdat, base_shape, base_scale,
                            at.rep ,k.runs=50, big1=0.1, big2=0.15, 
                             independent.raneff = "byModel"){
  group <- simdat$patid  # grouping variable, e.g patient ID
  uniqueID <- unique(group)   
  n <- length(uniqueID)  # sample size
  ni <- table(group)   # possible number of repeated measurements for each subject before truncation
  N <- nrow(simdat)
  t <- simdat$day
  cd4 <- simdat$cd4
  
  
  # estimates from JM
  d1 <- JM.fit$dispersion["d1"]
  d3 <- JM.fit$dispersion["d3"]
  d <- c(d1, d3)
  Mat <- JM.fit$SIGMA
  beta <- JM.fit$fixedest[c("beta1", "beta2", "beta3")]
  alpha0 <- JM.fit$fixedest["alpha0"]
  alpha1 <-  JM.fit$fixedest["alpha1"]
  alpha <- c(alpha0, alpha1)
  sigma_a <- JM.fit$dispersion["siga0"]
  Jdf <- JM.fit$Jdf

  eta <- JM.fit$fixedest[c("eta1", "eta2")]
  eta1 <- as.numeric(eta[1])
  eta2 <- as.numeric(eta[2])
  
  
  true.fixed <- c(beta, alpha, eta)
  n.par <- length(true.fixed)
  ################ models
  nf1 <- function(p1,p2,p3,t) p1+p2*exp(-p3*t)
  nf2 <- function(p1,p2,p3,t) p1+p2*t+p3*t^2

  
  ### JM model
  
  # variance model:  
  if(is.null(Jdf)){
    # residual dispersion model:  
    sigma2.bt <- list(
      model=~1+cd4+(1|patid),
      link='log',
      ran.dist="normal",
      str.fixed=alpha,
      str.disp=sigma_a,
      lower.fixed=NULL,
      upper.fixed=NULL,
      fixName="alpha",
      ranName="a",
      dispName="siga"
    )} else {
      sigma2.bt <- list(
        model=~1+cd4+(1|patid),
        link='log',
        ran.dist="inverse-Chi",
        str.fixed=alpha,
        lower.fixed=NULL,
        upper.fixed=NULL,
        fixName="alpha",
        ranName="a",
        df=Jdf,
      )
    }
  

  # mean model
  nlmeObject.bt <- list(
    nf = "nf1",
    model= lgcopy ~ nf(p1,p2,p3,day),
    var=c("day"),
    fixed = p1+p2+p3 ~1,
    random = p1+p3 ~1,
    family='normal', 
    ran.dist='normal',
    fixName="beta",
    ranName="u",
    dispName="d",
    sigma=sigma2.bt,    # residual dispersion model (include residual random eff)
    ran.Cov=NULL,  # random effect dispersion model (include random random eff (double random eff))
    str.fixed=beta,  # starting value for fixed effect
    str.disp=d,  # starting value for fixed dispersion of random eff
    lower.fixed=NULL, # lower bounds for fixed eff
    upper.fixed=rep(100,3), # upper bounds for fixed eff
    lower.disp=c(0,0), # lower bounds for fixed dispersion of random eff
    upper.disp=c(Inf, Inf) # upper bounds for  fixed dispersion of random eff
  )
  
  nlmeObjects.bt <- list(nlmeObject.bt)
  
  ## create object for survival model
  survObject.bt <- list(
    model= obs_time ~ u3+a0,
    event="status",
    var=c("u3", "a0"),
    fixName='eta',
    lower.fixed=NULL, upper.fixed=NULL,
    distribution=NULL,
    str.fixed= eta)
  
  
  ## bootstrap
  est <- disp.est <- est_short <-  c()
  List.JM <- NULL
  
  for(k in 1:k.runs){
    
    cat("This is run", at.rep, "--- BT run", k, "\n")
    
    JM.fit.bt <- surv.fit.bt  <-  0
    class(JM.fit.bt) <-class(surv.fit.bt) <-  "try-error"
    convg <- FALSE
    
    
    while(convg==FALSE | class(JM.fit.bt)=="try-error" | class(surv.fit.bt)=="try-error"){
      
      ## generate random effects
      if(is.null(Jdf)){
        a0_scaled <- rnorm(n,sd=1)
        a0 <- sigma_a*a0_scaled
      } else {
        a0 <- log(df/rchisq(n, df))
        a0_scaled <- scale(a0, center=T,scale=T)
      }
      
      u_scaled <- MASS::mvrnorm(n,mu=rep(0, nrow(Mat)),Sigma=Mat)
      u1_scaled <- u_scaled[,1]
      u3_scaled <- u_scaled[,2]
      u1 <- d1*u1_scaled
      u3 <- d3*u3_scaled
      u <- cbind(u1, 0, u3)
      
      ## survival data set - simulate time to dropout
      
      cov <- data.frame(patid=1:n, u3=u3_scaled, a0=a0_scaled)
      dropout <- simsurv(dist='weibull', lambdas=base_scale, gammas=base_shape, 
                         betas=c(u3=eta1, a0=eta2),x=cov)$eventtime
      
      simdat.bt <- c()
      simdat.surv.bt <- c()
      
      for(i in 1:n){
        indexi <- simdat$patid==uniqueID[i] 
        nii <- ni[i]
        ti <- t[indexi]
        cdi <- cd4[indexi]
        
        
        ## get time-varying variance
        a0i <- a0[i]
        sdi <- sqrt(exp(alpha0+alpha1*cdi+a0i))
        errori <- rnorm(nii, sd=sdi)
        
        ## simulate lgcopy
        ui <- u[i,]
        tolEffi <- beta+ui
        lgcopyi <- nf1(tolEffi[1], tolEffi[2],tolEffi[3],ti)+errori
        
        
        dati <- data.frame(patid=uniqueID[i], day=ti, lgcopy=lgcopyi, cd4=cdi)
        
        ## decide observe time
        dropi <- dropout[i]
        
        obs_time <- pmin(dropi, max(ti))
        status <- as.numeric(dropi <= max(ti))
        dati_surv <- data.frame(patid=i, obs_time=obs_time, status=status)
        
        simdat.surv.bt <- rbind(simdat.surv.bt, dati_surv)
        
        dati <- dati %>% filter(day<=obs_time)
        
        simdat.bt <- rbind(simdat.bt, dati)
      }
      
      simdat.bt <- simdat.bt %>% arrange(patid, day)
      simdat.surv.bt <- simdat.surv.bt %>% arrange(patid)
      
      patient_counts <- simdat.bt %>%
        group_by(patid) %>%
        summarise(n_obs = n())
      
      # Identify patients with more than one time point
      valid_patients <- patient_counts %>%
        filter(n_obs > 1) %>%
        pull(patid)  # Extract valid patient IDs
      
      simdat.bt.ana <- simdat.bt %>%
        filter(patid %in% valid_patients)
      
      simdat.surv.bt.ana <- simdat.surv.bt %>%
        filter(patid %in% valid_patients)
      
      
      ran_eff <- data.frame(c(1:n), u3_scaled, a0_scaled)
      names(ran_eff) <- c("patid", "u3", "a0")
      ran_eff <- ran_eff %>%
        filter(patid %in% valid_patients)
      
      my.surv.dat <- merge(simdat.surv.bt.ana, ran_eff, by='patid', all=TRUE)
      
      surv.fit.bt <- try(coxph(Surv(obs_time, status)~u3+a0 , data=my.surv.dat))
      
      if(class(surv.fit.bt)!="try-error"){
        JM.fit.bt <- try(Rnlme(nlmeObjects=nlmeObjects.bt, long.data=simdat.bt.ana, 
                survObject=survObject.bt, surv.data=simdat.surv.bt.ana,
                idVar="patid", eventTime="obs_time", survFit=surv.fit.bt,
                sd.method="None", 
                dispersion.SD = FALSE, independent.raneff = independent.raneff,
                iterMax=20,itertol=3e-3, Ptol=2e-2,
                ))
        
        if(class(JM.fit.bt)!="try-error") convg <- JM.fit.bt$convergence
      }
     
      
    }
    
    est <- rbind(est, c(JM.fit.bt$fixedest, JM.fit.bt$dispersion))
    est_short <- rbind(est_short, JM.fit.bt$fixedest)
  }
  
  
  
  drop.index1 <- apply(est_short,1,FUN=function(t){max(abs((t-true.fixed)/true.fixed))>big1})
  
  
  drop.index2 <- apply(est_short,1,FUN=function(t){max(abs((t-true.fixed)/true.fixed))>big2})
  
  if((k.runs-sum(drop.index1))==0) {
    se.bt1=rep(NA, n.par)
  } else {
    se.bt1=apply(matrix(est[!drop.index1,], ncol=n.par), 2, sd)
  }
  
  
  if((k.runs-sum(drop.index2))==0) {
    se.bt2=rep(NA, length(true.fixed))
  } else {
    se.bt2=apply(matrix(est[!drop.index2,], ncol=n.par), 2, sd)
  }
  
  return(list(se.bt=apply(est, 2, sd), se.bt1=se.bt1, 
              se.bt2=se.bt2, 
              runs.bt1=k.runs-sum(drop.index1), 
              runs.bt2=k.runs-sum(drop.index2)))
  
  
}