rm(list=ls())
source(here::here("analysis", "Models_without_GLMM_adj_other", "00_dependencies.R"))

dat <- readRDS(here::here("data","for_models_without_GLMM_adj_other","long.data.rds"))
surv.dat <- readRDS(here::here("data","for_models_without_GLMM_adj_other","surv.data.rds"))
subID <- readRDS(here::here("data","subID.rds"))
subdat <-  readRDS(here::here("data","subdat.rds"))
########################## source all functions  
(file.sources = list.files(path=here::here("src"),pattern="*.R$"))
(file.sources <- paste0(here::here("src"), "/", file.sources))
sapply(file.sources,source)
set.seed(123)

########################## Models for starting values

## (1) Model 1.1 : NLME mean structure model
### nlme model
dat_vl <- dat %>% filter(!is.na(lgcopy)) 
dat1_vl <- groupedData(lgcopy~day_p|patid, data=dat_vl)

nf <- function(p1,p2,p3,t) p1+p2*exp(-p3*t)
start0 <- c(p1=10,p2=6,p3=5)
nls.fit  <- nls(lgcopy~nf(p1,p2,p3, day_p), data=dat_vl, start=start0)
start <- coef(nls.fit)

#nlme.fit <- nlme(lgcopy~nf(p1,p2,p3, day),fixed = p1+p2+p3 ~1,random = p3 ~1,
#                 data =dat1_vl,start=c(start0),
#                 control = nlmeControl(maxIter = 500,msMaxIter = 1000))

# Model 1: random p1
nlme1 <- nlme(lgcopy~nf(p1,p2,p3, day_p),fixed = p1+p2+p3 ~1,random = p1 ~1,
              data =dat1_vl,start=c(start))
# Model 2: random p1 p2
nlme2 <- nlme(lgcopy~nf(p1,p2,p3, day_p),fixed = p1+p2+p3 ~1,random = p1+p2 ~1,
              data =dat1_vl,start=c(start),
              control = nlmeControl(maxIter = 1000,msMaxIter = 1000))
# Model 3: random p1 p3
nlme3 <- nlme(lgcopy~nf(p1,p2,p3, day_p),fixed = p1+p2+p3 ~1,random = p1+p3 ~1,
              data =dat1_vl,start=c(start),
              control = nlmeControl(maxIter = 1000,msMaxIter = 1000))
# Model 4: random p1 p2 p3
nlme4 <- nlme(lgcopy~nf(p1,p2,p3, day_p),fixed = p1+p2+p3 ~1,random = p1+p2+p3 ~1,
              data =dat1_vl,start=c(start))
# Model 5: random p2
nlme5 <- nlme(lgcopy~nf(p1,p2,p3, day_p),fixed = p1+p2+p3 ~1,random = p2 ~1,
              data =dat1_vl,start=c(start),
              control = nlmeControl(maxIter = 1000,msMaxIter = 1000))
# Model 6: random p2 p3
nlme6 <- nlme(lgcopy~nf(p1,p2,p3, day_p),fixed = p1+p2+p3 ~1,
             # random = pdDiag(list(p2 ~ 1, p3 ~ 1)),
             random = p2 + p3 ~1,
              data =dat1_vl,start=c(start),
              control = nlmeControl(maxIter = 1000,msMaxIter = 1000))
              
# Model 7: random p3
nlme7 <- nlme(lgcopy~nf(p1,p2,p3, day_p),fixed = p1+p2+p3 ~1,random = p3 ~1,
              data =dat1_vl,start=c(start0))

anova(nlme1, nlme3, nlme6, nlme7)


nlme <- nlme3
summary(nlme)
plot(nlme)

resid_nlme <- residuals(nlme, level = 1,type = "response")


## get the estimated random effect 
estBi <- data.frame(row.names(ranef(nlme)), 
                    scale(ranef(nlme)$p1, center=T,scale=T),
                    scale(ranef(nlme)$p3, center=T,scale=T))
names(estBi) <- c("patid", "est_u1","est_u3")
my.dat <- merge(dat, estBi, by='patid',all=T)

## (2) Model 1.2 : NLME variance model: info about within-error
dat_vl$resid <- log((residuals(nlme))^2)

dat_cd <- dat_vl %>% filter(!is.na(cd4)) 

var.fit <- lmer(resid~cd4+(1|patid), data=dat_cd)
summary(var.fit)



## (4) model 2: Cox model for time to rebound
# using the estimated random effect from model 1.1 (est_u1, scaled)
# using the estimated random effect from model 1.1 (est_u3, scaled)
# using the estimated random effect from model 1.2 (est_a0, scaled)

est_u1 <- data.frame(row.names(ranef(nlme)), scale(ranef(nlme)$p1, center=T,scale=T))
names(est_u1) <- c("patid", "est_u1")

est_u3 <- data.frame(row.names(ranef(nlme)), scale(ranef(nlme)$p3, center=T,scale=T))
names(est_u3) <- c("patid", "est_u3")

est_a0 <- data.frame(row.names(ranef(var.fit)$patid), scale(ranef(var.fit)$patid[["(Intercept)"]], center=T,scale=T))
names(est_a0) <- c("patid", "est_a0")


my.surv.dat <- merge(surv.dat, est_u1, by='patid', all=TRUE)
my.surv.dat <- merge(my.surv.dat, est_u3, by='patid', all=TRUE)
my.surv.dat <- merge(my.surv.dat, est_a0, by='patid', all=TRUE)

summary(my.surv.dat)

my.surv.dat <-   my.surv.dat %>% 
  mutate(est_a0 = if_else(is.na(est_a0),mean(est_a0, na.rm = TRUE), est_a0))

# Cox model

(cox.fit <- coxph(Surv(time_to_reb, reb)~age+sex_F+RSK_IDU_RA+
                    est_u3+est_a0 , data=my.surv.dat))
summary(cox.fit)
cox.fit$coefficients

(cox.fit1 <- coxph(Surv(time_to_reb, reb)~age+sex_F+RSK_IDU_RA+
                     est_u3 , data=my.surv.dat))
summary(cox.fit1)
cox.fit1$coefficients


########################## Models for ROBUST NLME method: a_i ~ inverse-chi(k=3)

### (1)  Create objects for longitudinal data

nf1 <- function(p1,p2,p3,t) p1+p2*exp(-p3*t)

# variance model:  
sigma2 <- list(
  model=~1+cd4+(1|patid),
  link='log',
  ran.dist="inverse-Chi",
  str.fixed=fixef(var.fit),
  #str.disp=1,
  lower.fixed=NULL,
  upper.fixed=NULL,
  fixName="alpha",
  ranName="a",
  df=3
)

# mean model
nlmeObject <- list(
  nf = "nf1",
  model= lgcopy ~ nf(p1,p2,p3, day_p),
  var=c("day_p"),
  fixed = p1+p2+p3 ~1,
  random = p1+p3 ~1,
  family='normal', 
  ran.dist='normal',
  fixName="beta",
  ranName="u",
  dispName="d",
  sigma=sigma2,    # residual dispersion model (include residual random eff)
  ran.Cov=NULL,  # random effect dispersion model (include random random eff (double random eff))
  str.fixed=fixef(nlme),  # starting value for fixed effect
  str.disp=apply(ranef(nlme),2,sd),  # starting value for fixed dispersion of random eff
  lower.fixed=NULL, # lower bounds for fixed eff
  upper.fixed=rep(100,3), # upper bounds for fixed eff
  lower.disp=c(0,0), # lower bounds for fixed dispersion of random eff
  upper.disp=c(Inf,Inf) # upper bounds for  fixed dispersion of random eff
)

nlmeObjects <- list(nlmeObject)

get_Jloglike(nlmeObjects)

### (2) Create object for survival model
survObject <- list(
  model= time_to_reb ~ age+sex_F+RSK_IDU_RA+
    u3+a0,
  event="reb", 
  var=c("age","sex_F", "RSK_IDU_RA", "u3", "a0"),
  fixName='eta',
  lower.fixed=NULL, upper.fixed=NULL,
  distribution=NULL,
  str.fixed= summary(cox.fit)$coeff[,1])

# joint models
Rnlme.fit <- Rnlme(nlmeObjects=nlmeObjects, long.data=as.data.frame(dat), 
                   survObject=survObject, surv.data=as.data.frame(surv.dat),
                   idVar="patid", eventTime="time_to_reb", survFit=cox.fit,
                   sd.method="HL", 
                   dispersion.SD = TRUE, independent.raneff = "byModel",
                   iterMax=50,
                   itertol=2e-3, Ptol=2e-2)


t_val <- Rnlme.fit$fixedest/Rnlme.fit$fixedSD
p_val <- 2*pnorm(abs(t_val), lower.tail=FALSE)
# age u3 a0
rbind(round(Rnlme.fit$fixedest,3), round(Rnlme.fit$fixedSD,3), round(p_val,3))

# Two steps: Rnlme.fit & cox.fit
Rnlme.fit1 <- Rnlme(nlmeObjects=nlmeObjects, long.data=as.data.frame(dat), 
                    survObject=NULL, surv.data=NULL,
                    idVar="patid", eventTime=NULL, survFit=NULL,
                    sd.method="HL", 
                    dispersion.SD = TRUE, independent.raneff = "byModel",
                    iterMax=50, itertol=2e-3, Ptol=2e-2)

surv.dat1 <- surv.dat %>%  mutate(est_u3=Rnlme.fit1$Bi[["u3"]],
                                  est_a0=Rnlme.fit1$Bi[["a0"]])

(cox.fit2 <- coxph(Surv(time_to_reb, reb)~age+sex_F+RSK_IDU_RA+
                     est_u3+est_a0 , data=surv.dat1))

t_val <- Rnlme.fit1$fixedest/Rnlme.fit1$fixedSD
p_val <- 2*pnorm(abs(t_val), lower.tail=FALSE)
# age u3 a0
rbind(round(Rnlme.fit1$fixedest,3), round(Rnlme.fit1$fixedSD,3), round(p_val,3))
round(summary(cox.fit2)$coeff[,1],3)
summary(cox.fit2)

# Two steps: nlme.fit & cox.fit
ts.out <- round(c(fixef(nlme) ,summary(cox.fit1)$coeff[,1]),2)

summary(nlme)$tTable
summary(var.fit)
summary(cox.fit1)$coefficients


save.image(file=here("analysis", "Models_without_GLMM_adj_other_supp as time 0", "02_model_fitting.RData"))



