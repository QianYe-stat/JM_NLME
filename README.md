JM_NLME
================

<!-- README.md is generated from README.Rmd. Please edit that file -->

## 2nd Thesis Project

## This repo contains R code that was used for the real data analysis and simulations in my paper \`\`Jointly Modeling Means and Variances for Nonlinear Mixed Effects Models with Time to Event’’

------------------------------------------------------------------------

### What’s in the repo

> `/src`: source code

- `00_dependencies.R`: the dependencies packages  
- `Rnlme.R`: the function which jointly models mean and variance for
  NLME. Measurement error model can be added if needed.
- `get_sd_bootstrap.R`: the function produces adjusted SD by using
  parametric bootstrapping, which is used for time to dropout setting
- `get_sd_bootstrap1.R`: the function produces adjusted SD by using
  parametric bootstrapping, which is used for time to rebound setting
- `get_Jloglike.R`, `est_fixed.R`, etc: all the other R files are
  self-defined functions sourced in the above functions and main
  analysis.

> `/data`:

- `/toy`: toy datasets generated from simulation to illustrate how to
  use our methods.
  - `longdat.rds`: the data for the longitudinal process
  - `survdat.rds`: the data for the survival process
- `raw_data.csv`: (**EMPTY**) DTP data used in the real analysis. The
  data that support the findings of this study are confidential due to
  privacy or ethical restrictions.

> `/simulation`: R files for different simulation settings (*see details
> about the simulation design in my paper Section 5*)

- `Setting_I(a)`: Setting I(a): $n=100$ subjects, $n_i=50$ equally
  spaced longitudinal measurements per subject, and ~50% censoring rate
  ($p=1.5$ and $\kappa=0.004$).
- `Setting_I(b)`: Setting I(b): $n=200$ subjects, $n_i=50$ equally
  spaced longitudinal measurements per subject, and ~50% censoring rate
  ($p=1.5$ and $\kappa=0.004$).
- `Setting_I(c)`: Setting I(c): $n=100$ subjects, $n_i=50$ equally
  spaced longitudinal measurements per subject, and ~20% censoring rate
  ($p=1.5$ and $\kappa=0.02$).
- `Setting_II(a)`: Setting II(a): $n=300$ subjects, $n_i=10$ equally
  spaced longitudinal measurements per subject, and approximately 50%
  censoring rate ($p=1.5$ and $\kappa=0.004$).
- `Setting_II(b)`: Setting II(b): $n=300$ subjects, $n_i$ varies across
  subjects while maintaining an average of approximately 10 measurements
  per subject, and approximately 50% censoring rate ($p=1.5$ and
  $\kappa=0.004$).

> `/real data analysis`: R files for real data analysis (*see details in
> my paper Section 4*)

- `00_dependencies.R`: the dependencies packages
- `01_data_process.R`: reprocess the raw data and produce clean data for
  analysis
- `02_model_fitting.R`: fit the data by using three methods
- `03_plot.R`: plot Figure 1 in the paper
- `04_diagnotic.R`: model diagnostic
- `05_bootstrap.R`: generate bootstrap-based SE for JM model

> `/figures`: figures used in the paper based on the real data analysis

### How to re-produce the results in the paper

> Download the entire repo in your local path

> Simulations

- Run each file in the `/simulation` folder

> Real data analysis

- Run the following R scripts in the `\real data analysis` step by step
  - `00_dependencies.R`: install all dependencies packages
  - `01_data_process.R`: pre-process the raw data; make and save the
    analytic data
  - `02_model_fitting.R`: fit models for three methods: JM, TS-1, TS-2
  - `03_plot.R`: plot Figure 1 in the paper
  - `04_diagnotic.R`: generate plots for model diagnostic
  - `05_bootstrap.R`: generate bootstrap-based SE for JM model

### Example: apply the proposed methods to the toy data

``` r

########################### load packages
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

###############################################


#### Read in the data
long.dat <- readRDS(here::here("data", "toy", "longdat.rds"))
surv.dat <- readRDS(here::here("data", "toy", "survdat.rds"))

# 100 unique patients
# max 50 repeated measurements per patient, 
# follow-up truncated by event time
# long var: patid, day, lgcopy, cd4
# surv var: patid obs_time status

#### pre-define the functions we need for modeling
nf1 <- function(p1,p2,p3,t) p1+p2*exp(-p3*t)
nf2 <- function(p1,p2,p3,t) p1+p2*t+p3*t^2

#### TS-1 method

long.dat1 <- groupedData(lgcopy~day|patid, data=long.dat)

# get starting values
nf <- function(p1,p2,p3,t) p1+p2*exp(-p3*t)
start0 <- c(p1=1,p2=0.6,p3=0.5)
nls.fit  <- nls(lgcopy~nf(p1,p2,p3, day), data=long.dat1, start=start0)
start <- coef(nls.fit)

# fit nlme, without consider modeling the variance
nlme.fit <- nlme(lgcopy~nf1(p1,p2,p3, day),fixed = p1+p2+p3 ~1,random  = p1+p3 ~1, data=long.dat1,start=start)

# estimate the random effect u3 from nlme.fit
est_u3 <- data.frame(row.names(ranef(nlme.fit)), scale(ranef(nlme.fit)$p3, center=T,scale=T))
names(est_u3) <- c("patid", "est_u3")

surv.dat1 <- merge(surv.dat, est_u3, by='patid', all=TRUE)

# fit survival Cox model
surv.fit1 <- coxph(Surv(obs_time, status)~est_u3 , data=surv.dat1)

#### TS-2 method

# get starting values
long.dat1$resid <- log((residuals(nlme.fit))^2)
var.fit <- lmer(resid~cd4+(1|patid), data=long.dat1)
summary(var.fit)

# variance model:  
sigma2 <- list(
  model=~1+cd4+(1|patid),
  link='log',
  ran.dist="inverse-Chi",
  str.fixed=fixef(var.fit),
  lower.fixed=NULL,
  upper.fixed=NULL,
  fixName="alpha",
  ranName="a",
  df=3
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
  str.fixed=fixef(nlme.fit),  # starting value for fixed effect
  str.disp=apply(ranef(nlme.fit),2,sd),  # starting value for fixed dispersion of random eff
  lower.fixed=NULL, # lower bounds for fixed eff
  upper.fixed=rep(100,3), # upper bounds for fixed eff
  lower.disp=c(0,0), # lower bounds for fixed dispersion of random eff
  upper.disp=c(Inf, Inf) # upper bounds for  fixed dispersion of random eff
)

nlmeObjects <- list(nlmeObject)

# Identify patients with more than one time point
valid_patients <- long.dat %>%
  group_by(patid) %>%
  summarise(n_obs = n()) %>%
  filter(n_obs > 1) %>%
  pull(patid)  # Extract valid patient IDs

long.dat2 <- long.dat %>%
  filter(patid %in% valid_patients)

surv.dat2 <- surv.dat %>%
  filter(patid %in% valid_patients)

# Joint modeling mean and variance for nlme
Rnlme.fit1 <- try(Rnlme(nlmeObjects=nlmeObjects, long.data=long.dat2, 
                 survObject=NULL, surv.data=NULL,
                 idVar="patid", eventTime=NULL, survFit=NULL,
                 sd.method="HL", 
                 dispersion.SD = TRUE, independent.raneff = "byModel",
                 iterMax=20,itertol=3e-3, Ptol=2e-2))

# estimate the random effects u3 and a0 from Rnlme()
surv.dat2 <- surv.dat2 %>%  mutate(est_u3=Rnlme.fit1$Bi[["u3"]],
                                  est_a0=Rnlme.fit1$Bi[["a0"]])

# fit survival Cox model
surv.fit2 <- coxph(Surv(obs_time, status)~est_u3+est_a0, data=surv.dat2)

t_val <- Rnlme.fit1$fixedest/Rnlme.fit1$fixedSD
p_val <- 2*pnorm(abs(t_val), lower.tail=FALSE)
# age u3 a0
rbind(round(Rnlme.fit1$fixedest,3), round(Rnlme.fit1$fixedSD,3), round(p_val,3))
round(summary(surv.fit2)$coeff[,1],3)
summary(surv.fit2)

#### JM method

## create object for survival model
survObject <- list(
  model= obs_time ~ u3+a0,
  event="status",
  var=c("u3", "a0"),
  fixName='eta',
  lower.fixed=NULL, upper.fixed=NULL,
  distribution=NULL,
  str.fixed= c(summary(surv.fit1)$coeff[,1],0))

## fit the baseline cox
est_a0 <- data.frame(row.names(ranef(var.fit)$patid), 
                     scale(ranef(var.fit)$patid[["(Intercept)"]], center=T,scale=T))
names(est_a0) <- c("patid", "est_a0")

surv.dat3 <- merge(surv.dat1, est_a0, by='patid', all=TRUE) %>%
  filter(patid %in% valid_patients)

surv.fit3 <- coxph(Surv(obs_time, status)~est_u3+est_a0 , data=surv.dat3) 

# Joint modeling mean and variance for nlme & Cox PH
Rnlme.fit2 <- Rnlme(nlmeObjects=nlmeObjects, long.data=long.dat2, 
      survObject=survObject, surv.data=surv.dat2,
      idVar="patid", eventTime="obs_time", survFit=surv.fit3,
      sd.method="HL", 
      dispersion.SD = TRUE, independent.raneff = "byModel",
      iterMax=20,itertol=3e-3, Ptol=2e-2)
```
