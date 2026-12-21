rm(list=ls())
library(here)
source(here::here("analysis", "Models_without_GLMM_adj_other_supp as time 0", "00_dependencies.R"))

########################## source all functions  
(file.sources = list.files(path=here::here("src"),pattern="*.R$"))
(file.sources <- paste0(here::here("src"), "/", file.sources))
sapply(file.sources,source)
set.seed(123)
#########################################################

JM.fit <- readRDS(here("analysis", "Models_without_GLMM_adj_other_supp as time 0", "Rnlme.fit.rds"))


t_val <- JM.fit$fixedest/JM.fit$fixedSD
p_val <- 2*pnorm(abs(t_val), lower.tail=FALSE)
# age u3 a0
rbind(round(JM.fit$fixedest,3), round(JM.fit$fixedSD,3), round(p_val,3))

dat <- JM.fit$long.data |> filter(!is.na(cd4))
survdat <- JM.fit$surv.data
k.runs <- 2

big1 <- 0.3
big2 <- 0.5


group <- dat$patid  # grouping variable, e.g patient ID
uniqueID <- unique(group)   
n <- length(uniqueID)  # sample size
ni <- table(group)   # possible number of repeated measurements for each subject before truncation
N <- nrow(dat)
t <- dat$day_p
cd4 <- dat$cd4

base_scale <-  0.04694694
base_shape <-  0.9284727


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

eta <- JM.fit$fixedest[c("eta1", "eta2", "eta3", 'eta4', "eta5")]
eta1 <- as.numeric(eta[1])
eta2 <- as.numeric(eta[2])
eta3 <- as.numeric(eta[3])
eta4 <- as.numeric(eta[4])
eta5 <- as.numeric(eta[5])

Bi <- JM.fit$Bi
SurvParValue=c(as.list(JM.fit$fixedest),JM.fit$dispersion)


true.fixed <- c(beta, alpha, eta)
n.par <- length(true.fixed)
###################### estimate the censoring distribution
fit_cens <- survfit(
  Surv(time_to_reb, 1 - reb) ~ 1,
  data = survdat
)

# Estimated censoring survival function
time_c <- fit_cens$time
surv_c <- fit_cens$surv

# Estimated censoring CDF
cdf_c <- 1 - surv_c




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
      df=Jdf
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
  model= obs_time ~ age+sex_F+RSK_IDU_RA+u3+a0,
  event="status",
  var=c("age", "sex_F","RSK_IDU_RA", "u3" , "a0"),
  fixName='eta',
  lower.fixed=NULL, upper.fixed=NULL,
  distribution=NULL,
  str.fixed= eta)


## bootstrap
est <- disp.est <- est_short <-  c()
List.JM <- NULL

for(k in 1:k.runs){
  
  cat("This is BT run", k, "\n")
  
  JM.fit.bt <- surv.fit.bt  <-  0
  class(JM.fit.bt) <-class(surv.fit.bt) <-  "try-error"
  convg <- FALSE
  
  
  while(convg==FALSE | class(JM.fit.bt)=="try-error" | class(surv.fit.bt)=="try-error"){
    
    ## generate random effects
    if(is.null(Jdf)){
      a0_scaled <- rnorm(n,sd=1)
      a0 <- sigma_a*a0_scaled
    } else {
      a0 <- log(Jdf/rchisq(n, Jdf))
      a0_scaled <- scale(a0, center=T,scale=T)
    }
    
    u_scaled <- MASS::mvrnorm(n,mu=rep(0, nrow(Mat)),Sigma=Mat)
    u1_scaled <- u_scaled[,1]
    u3_scaled <- u_scaled[,2]
    u1 <- d1*u1_scaled
    u3 <- d3*u3_scaled
    u <- cbind(u1, 0, u3)
    
    ## survival data set -
    
    cov <- data.frame(patid=uniqueID, u3=u3_scaled, a0=a0_scaled, 
                      age=survdat$age,sex_F=survdat$sex_F, RSK_IDU_RA=survdat$RSK_IDU_RA
                      )

    event_time <- simsurv(dist='weibull', lambdas=base_scale, gammas=base_shape, 
            betas=c(age=eta1, sex_F=eta2, RSK_IDU_RA=eta3 ,u3=eta4, a0=eta5),x=cov)$eventtime

    
    # censor_time <- sapply(runif(n), function(ui) {
    #   idx <- which(cdf_c >= ui)[1]
    #   
    #   if (is.na(idx)) {
    #     return(Inf)
    #   }
    #   
    #   time_c[idx]
    # })
    
    #status= event_time <= censor_time
    #obs_time = pmin(event_time, censor_time)
    
    status=1
    obs_time=event_time
    
    simdat.surv <- cov |> 
      dplyr::select(patid, age, sex_F,RSK_IDU_RA) |> 
      mutate(obs_time=obs_time,
             status=status)
      
   # mean(status)
    
    simdat <- c()

    
    for(i in 1:n){
      indexi <- dat$patid==uniqueID[i] 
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
      
      
      dati <- dati %>% filter(day<=obs_time[i])
      
      simdat <- rbind(simdat, dati)
    }
    
    simdat <- simdat %>% arrange(patid, day)
    simdat.surv <- simdat.surv %>% arrange(patid)
    
    patient_counts <- simdat %>%
      group_by(patid) %>%
      summarise(n_obs = n())
    
    # Identify patients with more than one time point
    valid_patients <- patient_counts %>%
      filter(n_obs > 1) %>%
      pull(patid)  # Extract valid patient IDs
    
    simdat <- simdat %>%
      filter(patid %in% valid_patients)
    
    simdat.surv <- simdat.surv %>%
      filter(patid %in% valid_patients)
    
    
    ran_eff <- data.frame(uniqueID, u3_scaled, a0_scaled)
    names(ran_eff) <- c("patid", "u3", "a0")
    ran_eff <- ran_eff %>%
      filter(patid %in% valid_patients)
    
    my.surv.dat <- merge(simdat.surv, ran_eff, by='patid', all=TRUE)
    
    surv.fit.bt <- try(coxph(Surv(obs_time, status)~age+sex_F+RSK_IDU_RA+
                               u3+a0 , data=my.surv.dat))
    
    if(class(surv.fit.bt)!="try-error"){
      JM.fit.bt <- try(Rnlme(nlmeObjects=nlmeObjects.bt, long.data=simdat, 
                             survObject=survObject.bt, surv.data=simdat.surv,
                             idVar="patid", eventTime="obs_time", survFit=surv.fit.bt,
                             sd.method="HL", 
                             dispersion.SD = TRUE, independent.raneff = "byModel",
                             iterMax=20))
      
      if(class(JM.fit.bt)!="try-error") convg <- JM.fit.bt$convergence
    }
    
    
  }
  
  est <- rbind(est, c(JM.fit.bt$fixedest, JM.fit.bt$dispersion))
  est_short <- rbind(est_short, JM.fit.bt$fixedest)
}

est <- data.frame(est)
names(est) <- c(names(JM.fit.bt$fixedest), names(JM.fit.bt$dispersion))



drop.index1 <- apply(est_short,1,FUN=function(t){max(abs((t-true.fixed)/true.fixed))>big1})


drop.index2 <- apply(est_short,1,FUN=function(t){max(abs((t-true.fixed)/true.fixed))>big2})

if((k.runs-sum(drop.index1))==0) {
  se.bt1=rep(NA, n.par)
} else {
  se.bt1=apply(est[!drop.index1,], 2, sd)
}


if((k.runs-sum(drop.index2))==0) {
  se.bt2=rep(NA, length(true.fixed))
} else {
  se.bt2=apply(est[!drop.index2,], 2, sd)
}

BT.res <- list(est=est,
  se.bt=apply(est, 2, sd), se.bt1=se.bt1, 
            se.bt2=se.bt2, 
            runs.bt1=k.runs-sum(drop.index1), 
            runs.bt2=k.runs-sum(drop.index2))

saveRDS(BT.res, here::here("analysis", 
                           "Models_without_GLMM_adj_other_supp as time 0", 
                           "BT.res.rds"))


drop.index1 <- abs((est_short[,1]-true.fixed[1])/true.fixed[1]) >1

if((k.runs-sum(drop.index1))==0) {
  se.bt1=rep(NA, 11)
} else {
  se.bt1=apply(est[!drop.index1,], 2, sd)
}


t_val <- JM.fit$fixedest/se.bt1[1:9]
p_val <- 2*pnorm(abs(t_val), lower.tail=FALSE)
# age u3 a0
rbind(round(JM.fit$fixedest,3), round(se.bt1[1:9],3), round(p_val,3))
