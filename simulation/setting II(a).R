library(nlme)
library(tidyverse)
library(Deriv)
library(stringr)
library(LaplacesDemon)
library(purrr)
library(MASS)
library(xtable)
library(cli)
library(simsurv)
library(survival)
library(SurvRegCensCov)
library(R.utils)
library(lme4)

rm(list=ls())

########################## source all functions  
(file.sources = list.files(path=here::here("src"),pattern="*.R$"))
(file.sources <- paste0(here::here("src"), "/", file.sources))
sapply(file.sources,source)
######################### Simulation setting

set.seed(1)
rep <- 100
k.runs <- 100 # number of bootstrap runs
n <- 300
ni <- 10
N <- n*ni
median_target <- 30
#median_target <- 4
max_cen <- 100
time_interval <-10

ti <- seq(0, time_interval, length.out=ni)

uniqueID <- seq(1:n)   


## parameters in NLME mean model
beta <- c(1.5, 2.0, 0.8)
#beta <- c(1.5, 2.0, 8)

d1 <- 0.4
d3 <- 0.2
d <- c(d1, d3)


## parameters in NLME variance model
alpha0 <- 1.7
alpha1 <-  -0.2
alpha <- c(alpha0, alpha1)
sigma_a <- 0.7


## parameters in LME measurement error model
gamma <- c(17, 1, -0.07)
#gamma <- c(17, 10, -7)


sigma_b0 <- 1.8
sigma_b1 <- 0.2
sigma_b <- c(sigma_b0, sigma_b1)
Mat <- matrix(c(1,0.5,  0.5, 1), ncol=2)



## parameters in the survival model
base_shape <- 1.5
base_scale <- log(2) / median_target^base_shape


eta1 <- -1.5
eta2 <- -2

eta <- c(eta1, eta2)

true.fixed <- c(beta, alpha, eta)

nf1 <- function(p1,p2,p3,t) p1+p2*exp(-p3*t)
nf2 <- function(p1,p2,p3,t) p1+p2*t+p3*t^2

script <- "
nf1 <- function(p1,p2,p3,t) p1+p2*exp(-p3*t)
"
writeLines(script, here::here("src","nf1.R"))

script <- "
nf2 <- function(p1,p2,p3,t) p1+p2*t+p3*t^2
"
writeLines(script, here::here("src","nf2.R"))
########################## model specification


### JM model

# variance model:  
sigma2 <- list(
  model=~1+cd4+(1|patid),
  link='log',
  ran.dist="normal",
  str.fixed=alpha,
  str.disp=sigma_a,
  lower.fixed=NULL,
  upper.fixed=NULL,
  fixName="alpha",
  ranName="a",
  #df=3,
  dispName="siga"
  #trueVal.model=list(var="cd4.true", model=lmeObject)
)

# mean model
nlmeObject <- list(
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
  sigma=sigma2,    # residual dispersion model (include residual random eff)
  ran.Cov=NULL,  # random effect dispersion model (include random random eff (double random eff))
  str.fixed=beta,  # starting value for fixed effect
  str.disp=d,  # starting value for fixed dispersion of random eff
  lower.fixed=NULL, # lower bounds for fixed eff
  upper.fixed=rep(100,3), # upper bounds for fixed eff
  lower.disp=c(0,0), # lower bounds for fixed dispersion of random eff
  upper.disp=c(Inf, Inf) # upper bounds for  fixed dispersion of random eff
)

nlmeObjects <- list(nlmeObject)

## create object for survival model
survObject <- list(
  model= obs_time ~ u3+a0,
  event="status",
  var=c("u3", "a0"),
  fixName='eta',
  lower.fixed=NULL, upper.fixed=NULL,
  distribution=NULL,
  str.fixed= eta)



##########################  run simulation
est.Naive <- sd.Naive <-  est.TS <- sd.TS <- est.JM <- sd.JM <- c()
sd.bt.JM<- sd.bt1.JM <- sd.bt2.JM <- c()

############################################################
## Counters
############################################################

successful_runs <- 0

## Every newly generated dataset
total_data_generated <- 0

## Dataset actually reaching JM1
total_JM1_attempts <- 0

## Dataset actually reaching JM2
total_JM2_attempts <- 0

############################################################
## Runtime
############################################################

runtime_JM1 <- numeric(0)
runtime_JM2 <- numeric(0)

############################################################
## Convergence log
############################################################

attempt_log <- data.frame(
  total_data_generated = integer(),
  JM1_attempt = logical(),
  JM1_converged = logical(),
  JM2_attempt = logical(),
  JM2_converged = logical()
)


##############################################
while(successful_runs < rep){
  
  total_data_generated <- total_data_generated + 1
  
  cat("\n============================================\n")
  cat("Generated dataset:", total_data_generated, "\n")
  cat("Successful runs:", successful_runs, "/", rep, "\n")
  cat("============================================\n")
    
    
    ##########################  simulate data set
    cat("--Simulating data\n")
    ## generate random effects
    a0_scaled <- rnorm(n,sd=1)
    a0 <- sigma_a*a0_scaled
    
    
    D <- diag(rep(1, nrow(Mat))) %*% Mat %*% diag(rep(1, nrow(Mat)))
    u_scaled <- MASS::mvrnorm(n,mu=rep(0, nrow(D)),Sigma=D)
    u1_scaled <- u_scaled[,1]
    u3_scaled <- u_scaled[,2]
    u1 <- d1*u1_scaled
    u3 <- d3*u3_scaled
    u <- cbind(u1, 0, u3)
    
    B <- diag(sigma_b) %*% Mat %*% diag(sigma_b)
    b <- MASS::mvrnorm(n,mu=rep(0, nrow(B)),Sigma=B)
    
    
    b0 <- b[,1]
    b1 <- b[,2]
    
    ## survival data set - simulate time to rebound
    
    cov <- data.frame(patid=1:n, u3=u3_scaled, a0=a0_scaled)
    reb_time <- simsurv(dist='weibull', lambdas=base_scale, gammas=base_shape, 
                        betas=c(u3=eta1, a0=eta2),x=cov)
    
    
    censor_time <- runif(n, min = 1, max = max_cen)
    
    obs_time <- pmin(reb_time$eventtime, censor_time)
    status <- as.integer(reb_time$eventtime <= censor_time)
    
    mean(status)
    summary(obs_time)
    
    simdat.surv <- data.frame(patid=1:n, obs_time=obs_time, status=status)
    
    simdat <- c()
    simdat.org <- c()
    
    ## longitudinal data set
    for(i in 1:n){
      
      ## simulate CD4
      b0i <- b0[i]
      b1i <- b1[i]
      cdi_true <- nf2(gamma[1]+b0i, gamma[2]+b1i, gamma[3], ti)
      
      
      ## get time-varying variance
      a0i <- a0[i]
      sdi <- sqrt(exp(alpha0+alpha1*cdi_true+a0i))
      errori <- rnorm(ni, sd=sdi)
      
      ## simulate lgcopy
      ui <- u[i,]
      tolEffi <- beta+ui
      lgcopyi <- nf1(tolEffi[1], tolEffi[2],tolEffi[3],ti)+errori
      
      
      dati <- data.frame(patid=uniqueID[i], day=ti, lgcopy=lgcopyi, cd4=cdi_true)
      
      simdat.org <- rbind(simdat.org , dati)
      
      dati <- dati %>% filter(day<obs_time[i])
      
      simdat <- rbind(simdat, dati)
    }
    
    simdat <- simdat %>% dplyr::arrange(patid, day)
    simdat.org <- simdat.org %>% dplyr::arrange(patid, day)
    
    
    patient_counts <- simdat %>%
      group_by(patid) %>%
      summarise(n_obs = n())
    
    # Identify patients with more than one time point
    valid_patients <- patient_counts %>%
      filter(n_obs > 1) %>%
      pull(patid)  # Extract valid patient IDs
    
    summary(patient_counts$n_obs)
    length(valid_patients)
    
    simdat.ana <- simdat %>%
      filter(patid %in% valid_patients)
    
    simdat.surv.ana <- simdat.surv %>%
      filter(patid %in% valid_patients)
    
    #table(tapply(simdat$day, simdat$patid, length))
    
    cat("--Done \n")
    
    ##########################################################
    ## Preliminary models
    ## These DO NOT count as JM attempts
    ##########################################################
    
    
    cat("--Fit NLME() \n")
    dat_g <- groupedData(lgcopy~day|patid, data=simdat.ana)
    
    ## fit NLME model
    nlme.fit <- withTimeout({try(nlme(lgcopy~nf1(p1,p2,p3, day),fixed = p1+p2+p3 ~1,random  = p1+p3 ~1,
                                      data=dat_g,start=beta))},timeout=5,onTimeout="warning")
    
    cat("--Done \n")
    
    if(class(nlme.fit)[1]=="try-error"){
      
      cat("-- NLME failed: regenerate data\n")
      
      next
    }
      
      cat("--Fit LME() \n")
      
      my.dat <- simdat.ana %>% 
        mutate(
          resid = log((residuals(nlme.fit))^2)
        )
      
      var.fit <- try(lmer(resid~cd4+(1|patid), data=my.dat))
      
      cat("--Done \n")
      
      
      if(class(var.fit)=="try-error"){
        
        cat("-- LME failed: regenerate data\n")
        
        next
        
      }
        
        est_u3 <- data.frame(row.names(ranef(nlme.fit)), scale(ranef(nlme.fit)$p3, center=T,scale=T))
        names(est_u3) <- c("patid", "est_u3")
        
        est_a0 <- data.frame(row.names(ranef(var.fit)$patid), 
                             scale(ranef(var.fit)$patid[["(Intercept)"]], center=T,scale=T))
        
        names(est_a0) <- c("patid", "est_a0")
        
        
        my.surv.dat <- merge(simdat.surv.ana, est_u3, by='patid', all=TRUE)
        my.surv.dat <- merge(my.surv.dat, est_a0, by='patid', all=TRUE)
        
        
        ## fit survival Cox model
        cat("--Fit survival model \n")
        surv.fit0 <- try(coxph(Surv(obs_time, status)~est_u3+est_a0 , data=my.surv.dat))
        surv.fit00 <- try(coxph(Surv(obs_time, status)~est_u3 , data=my.surv.dat))
        
        cat("--Done \n")
        
        
        if(class(surv.fit0)=="try-error" | class(surv.fit00)=="try-error"){
          
          cat("-- Preliminary Cox failed: regenerate data\n")
          
          next
        }
        
        ##########################################################
        ## NOW this counts as a JM1 attempt
        ##########################################################
        
        total_JM1_attempts <- total_JM1_attempts + 1
        
        cat(
          "-- JM1 attempt:",
          total_JM1_attempts,
          "\n"
        )
          
          #### Two-step 
          
          cat("\n--Running Two-step (JM+Cox)  \n")
          
          cat("\n--Step 1: JM to estimate Bi  \n")
          
          time_JM1 <- system.time({
            JM1 <- try(Rnlme(nlmeObjects=nlmeObjects, long.data=simdat.ana, 
                           survObject=NULL, surv.data=NULL,
                           idVar="patid", eventTime=NULL, survFit=NULL,
                           sd.method="HL", 
                           dispersion.SD = TRUE, independent.raneff = "byModel",
                           iterMax=20,itertol=3e-3, Ptol=2e-2))
          })["elapsed"]
          
          JM1convg <- FALSE
          
          if(class(JM1)!="try-error") JM1convg <- JM1$convergence
          
          cat("\n--Done\n")
          
          ##########################################################
          ## If JM1 fails, regenerate data
          ##########################################################
          
          if(class(JM1)=="try-error" | JM1convg==FALSE){
            
            attempt_log <- rbind(
              attempt_log,
              data.frame(
                total_data_generated = total_data_generated,
                JM1_attempt = TRUE,
                JM1_converged = FALSE,
                JM2_attempt = FALSE,
                JM2_converged = NA
              )
            )
            
            cat("-- JM1 did not converge: regenerate data\n")
            
            next
            
          }
          
          ##########################################################
          ## JM1 converged -> proceed to Cox using JM1 estimates
          ##########################################################
          
            my.surv.dat <- simdat.surv.ana %>%  
              mutate(
                est_u3=JM1$Bi[["u3"]],
                est_a0=JM1$Bi[["a0"]])
            
            cat("\n--Step 2: Cox PH  \n")
            surv.fit <- try(coxph(Surv(obs_time, status)~est_u3+est_a0, data=my.surv.dat))
            
            cat("\n--Done\n")
            
            if(class(surv.fit)=="try-error"){
              
              
              ## JM1 did converge, so this IS a JM1 success
              ## but JM2 is not attempted.
              
              attempt_log <- rbind(
                attempt_log,
                data.frame(
                  total_data_generated = total_data_generated,
                  JM1_attempt = TRUE,
                  JM1_converged = TRUE,
                  JM2_attempt = FALSE,
                  JM2_converged = NA
                )
              )
              
              cat("-- Cox after JM1 failed: regenerate data\n")
              
              next
            }
            
            ##########################################################
            ## NOW this counts as a JM2 attempt
            ##########################################################
              
            total_JM2_attempts <- total_JM2_attempts + 1
            
            cat(
              "-- JM2 attempt:",
              total_JM2_attempts,
              "\n"
            )
              
              cat("\n--Running Joint model  \n")
              time_JM2 <- system.time({
                
                JM2 <- try(Rnlme(nlmeObjects=nlmeObjects, long.data=simdat.ana, 
                               survObject=survObject, surv.data=simdat.surv.ana,
                               idVar="patid", eventTime="obs_time", survFit=surv.fit0,
                               sd.method="HL", 
                               dispersion.SD = TRUE, independent.raneff = "byModel",
                               iterMax=20,itertol=3e-3, Ptol=2e-2))
              })["elapsed"]
              
              cat("\n--Done\n")
              
              JM2convg <- FALSE
              
              if(class(JM2)!="try-error") JM2convg <- JM2$convergence
              
              ##########################################################
              ## Record JM convergence information
              ##########################################################
              
              attempt_log <- rbind(
                attempt_log,
                data.frame(
                  total_data_generated = total_data_generated,
                  JM1_attempt = TRUE,
                  JM1_converged = TRUE,
                  JM2_attempt = TRUE,
                  JM2_converged = JM2convg
                )
              )
              
              ##########################################################
              ## JM2 failed -> regenerate
              ##########################################################
              
              if(class(JM2)=="try-error" || JM2convg==FALSE) {
                
                cat("-- JM2 failed: regenerate data\n")
                
                next
              }
              
              ##########################################################
              ## Successful run
              ##########################################################
                
                successful_runs <- successful_runs + 1
                cat("SUCCESSFUL RUN:", successful_runs, "/", rep, "\n")
                
          
                
                ##########################################################
                ## Bootstrap
                ##########################################################
                cat("--Runing Bootstrapping SE for JM \n\n")
  JM2.SD.BT <- get_sd_bootstrap1(JM.fit=JM2, simdat=simdat.org,
                                base_shape=base_shape, base_scale=base_scale,
                                 at.rep=successful_runs ,
                                k.runs=k.runs, independent.raneff = "byModel")
  cat("--done\n")
  
                ##########################################################
                ## Store runtimes
                ##########################################################
                
                runtime_JM1[successful_runs] <- time_JM1
                runtime_JM2[successful_runs] <- time_JM2
  
  ############### store output
  #### TS-Naive

  est.Naive <- rbind(est.Naive, 
                     c(fixef(nlme.fit),
                       fixef(var.fit),
                       coef(surv.fit00)))
  
  sd.Naive <- rbind(sd.Naive, 
                    c(summary(nlme.fit)$tTable[,"Std.Error"],
                      summary(var.fit)$coefficients[,"Std. Error"],
                      summary(surv.fit00)$coefficients[,"se(coef)"]))
  
  
  #### TS-JM
  est.TS <- rbind(est.TS, 
                  c(JM1$fixedest, 
                    coef(surv.fit)))
  sd.TS <- rbind(sd.TS, 
                 c(JM1$fixedSD, 
                   summary(surv.fit)$coefficients[,"se(coef)"]))
  
  
  #### JM: 
  
  est.JM <- rbind(est.JM, JM2$fixedest)
  sd.JM <- rbind(sd.JM, JM2$fixedSD)
  sd.bt.JM <- rbind(sd.bt.JM, JM2.SD.BT$se.bt)
  sd.bt1.JM <- rbind(sd.bt1.JM, JM2.SD.BT$se.bt1)
  sd.bt2.JM <- rbind(sd.bt2.JM, JM2.SD.BT$se.bt2) 
  
  
  
}

colnames(est.Naive) <- colnames(sd.Naive) <-colnames(est.JM)[-length(colnames(est.JM))]
colnames(est.TS) <- colnames(sd.TS) <- colnames(sd.JM) <-   colnames(est.JM)
colnames(sd.bt.JM) <-  colnames(sd.bt1.JM) <- colnames(sd.bt2.JM) <- colnames(est.JM)

Naive.out <- list(True=c(beta,alpha,eta[-length(eta)]),Est=est.Naive, SD=sd.Naive)
TS.out <- list(True=c(beta,alpha,eta),Est=est.TS, SD=sd.TS)
JM.out <- list(True=c(beta,alpha,eta),Est=est.JM, SD=sd.JM,
              SD.BT=sd.bt.JM, SD.BT1=sd.bt1.JM, SD.BT2=sd.bt2.JM)
Runtime <- list(TS=runtime_JM1, JM=runtime_JM2)
Log <- attempt_log

list(Naive.out=Naive.out,TS.out=TS.out,JM.out=JM.out, Runtime=Runtime, Log=Log)

#saveRDS(list(Naive.out=Naive.out,TS.out=TS.out,JM.out=JM.out, Runtime, Log), 
#        here::here("simulation","res","s1.rds"))

####### process the simulation results
#res <- readRDS(here::here("simulation", "res" ,"s1.rds"))


get_summary<- function(out){
  Est <- apply(out$Est, 2, mean, na.rm=TRUE)
  
  Bias_mat <- t(apply(out$Est, 1, FUN=function(t){t-out$True}))
  
  rBias <- (Est-out$True)/abs(out$True)*100
  
  rMSE <-  apply(Bias_mat, 2, FUN=function(t){sqrt(mean(t^2, na.rm=TRUE))})/abs(out$True)*100
  
  SE.em <- apply(out$Est, 2, sd, na.rm=TRUE)
  
  SE <- apply(out$SD,2, FUN = function(t){sqrt(mean(t^2, na.rm=TRUE))})
  
  
  lower <- out$Est-1.96*out$SD
  upper <- out$Est+1.96*out$SD
  
  Coverage <- c()
  for(i in 1:length(out$True)){
    cov <- (lower[,i] <= out$True[i]) & (out$True[i]<= upper[,i])
    Coverage <- c(Coverage, mean(cov, na.rm=TRUE))
  }
  
  if(!is.null(out$SD.BT)){
    SE.BT <- apply(out$SD.BT,2, FUN = function(t){sqrt(mean(t^2, na.rm=TRUE))})
    # SE.BT1 <- apply(out$SD.BT1,2, FUN = function(t){sqrt(mean(t^2, na.rm=TRUE))})
    #  SE.BT2 <- apply(out$SD.BT2,2, FUN = function(t){sqrt(mean(t^2, na.rm=TRUE))})
    
    lower.bt <- out$Est-1.96*out$SD.BT
    upper.bt <- out$Est+1.96*out$SD.BT
    
    #lower.bt1 <- out$Est-1.96*out$SD.BT1
    #upper.bt1 <- out$Est+1.96*out$SD.BT1
    
    #lower.bt2 <- out$Est-1.96*out$SD.BT2
    # upper.bt2 <- out$Est+1.96*out$SD.BT2
    
    Coverage.bt <- Coverage.bt1 <-  Coverage.bt2 <- c()
    for(i in 1:length(out$True)){
      cov <- (lower.bt[,i] <= out$True[i]) & (out$True[i]<= upper.bt[,i])
      Coverage.bt <- c(Coverage.bt, mean(cov, na.rm=TRUE))
      
      # cov <- (lower.bt1[,i] <= out$True[i]) & (out$True[i]<= upper.bt1[,i])
      #Coverage.bt1 <- c(Coverage.bt1, mean(cov, na.rm=TRUE))
      
      #cov <- (lower.bt2[,i] <= out$True[i]) & (out$True[i]<= upper.bt2[,i])
      # Coverage.bt2 <- c(Coverage.bt2, mean(cov, na.rm=TRUE))
    }
    
    
    
  }
  
  
  
  res <- cbind(True=out$True,Est, SE, SE.em, rBias, rMSE, Coverage)
  
  
  if(!is.null(out$SD.BT)) res <- cbind(True=out$True, Est, SE, SE.em, SE.BT, rBias, rMSE, Coverage, 
                                       Coverage.bt)
  #SE.BT1, Coverage.bt1,
  #SE.BT2, Coverage.bt2),
  
  
  res
}


(naive <- get_summary(Naive.out))
(ts <- get_summary(TS.out))
(jm <- get_summary(JM.out))







