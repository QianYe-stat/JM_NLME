rm(list=ls())
set.seed(123)
### read in the data
dat00 <- read_csv(here::here("data","raw_data.csv"))
names(dat00)
summary(dat00)
length(unique(dat00$ID))


### data process


## data within 1 year (before rebound); for VL trajectories
dat0 <- dat00 %>% dplyr::select(ID, SEX, SEX_AT_BIRTH, FARVDT, AGE_FARV, DT, VLOAD, CD4, END_FOLLOW_DT, 
                                SUPP200_DT, SUPP200, REB200, REB200_DT, NON_BB_CLASSES_F, VD_BASE, RSK_IDU_RA) %>% 
  mutate(SEX=as_factor(SEX),
         SEX_AT_BIRTH=as_factor(SEX_AT_BIRTH),
         NON_BB_CLASSES_F=as_factor(NON_BB_CLASSES_F),
         SUPP200=as.numeric(SUPP200),
         REB200=as.numeric(REB200),
         DT=as.Date(DT, format="%d-%b-%y"),
         FARVDT=as.Date(FARVDT, format="%d-%b-%y"),
         END_FOLLOW_DT=as.Date(END_FOLLOW_DT, format="%d-%b-%y"),
         SUPP200_DT=as.Date(SUPP200_DT, format="%d-%b-%y"),
         REB200_DT=as.Date(REB200_DT, format="%d-%b-%y"))%>% 
  rename(gender=SEX, sex=SEX_AT_BIRTH, ENDDT=END_FOLLOW_DT,
         supp=SUPP200, suppDT=SUPP200_DT, reb=REB200, rebDT=REB200_DT,
         patid=ID, cd4=CD4, trt=NON_BB_CLASSES_F, age=AGE_FARV) %>% 
  arrange(patid, DT) %>% 
  filter(DT>=FARVDT&DT<=ENDDT) %>% # only include records during the study period
  mutate(lgcopy=log10(VLOAD), 
         cd4=sqrt(cd4), 
         day=as.numeric(DT-FARVDT), 
         time_to_SUPP=as.numeric(suppDT-FARVDT),
         FU_tol=ENDDT-FARVDT,
         supp=case_when(supp==99 ~ NA_real_,
                        TRUE ~ supp),
         reb=case_when(reb %in% c(88,99) ~ NA_real_,
                       reb %in% c(2,3) ~ 0,
                       TRUE ~ reb)
  ) %>% 
  mutate(end_p1=case_when(
    supp==0 ~ ENDDT,
    is.na(supp) ~ ENDDT,
    supp==1 & reb==0 ~ ENDDT,
    supp==1 & reb==1 ~ rebDT,
    supp==1 & is.na(reb) ~ ENDDT
  ),
  end_p2=case_when(
    supp==0 ~ ENDDT,
    is.na(supp) ~ ENDDT,
    supp==1 ~ suppDT
  )) %>% 
  filter(day<=365) %>% # include records within the first year
  filter(DT <= end_p1) %>% # include records before rebound 
  filter(trt != "CAN/") %>% # exclude ppl with CAN regimen (only 5 ppl)
  # filter(FU_tol>=365.25) %>% # set min FU >=  1 year
  filter(VD_BASE>50) %>% # Naive patient with VL > 50
  mutate(trt=case_when( trt=="IIN/" ~ "IIN",
                        trt=="IIN/ENH/" ~ "IIN",
                        trt=="PI/" ~ "PI",
                        trt=="PI/ENH/" ~ "PI",
                        trt=="NNR/" ~ "NNR",
                        trt=="PI/IIN/ENH/" ~ "PI/IIN"
  )) %>% 
  #mutate(day_raw=day, day=day/max(day)) %>% 
  filter(supp==1) %>%  # only include those who suppressed
  filter(trt=="NNR") %>% # only include those with NNR treatment
  filter(RSK_IDU_RA != 9) %>% 
  mutate(day_raw=day, day=day/max(day)*10, 
         day_p_raw=as.numeric(DT-suppDT),
         day_p=day_p_raw/max(day_raw)) %>% 
  filter(!is.na(reb)) %>% 
  mutate(trt_iin=if_else(trt=="IIN", 1, 0),
         trt_pi=if_else(trt=="PI", 1,0),
         trt_pi_iin=if_else(trt=="PI/IIN", 1,0),
         sex_F=if_else(sex=="F", 1,0)) %>% 
  filter(day_p>=-1)




length(unique(dat0$patid))


## get final data "dat" with repeated measured >=4
ni_vl <- tapply(dat0$lgcopy, dat0$patid, function(t){sum(!is.na(t))})
ni_cd  <-  tapply(dat0$cd4, dat0$patid, function(t){sum(!is.na(t))})

ni <-  pmin(ni_vl, ni_cd)
summary(ni)

long_ID <- names(ni)[ni>=4] # include patients with 4 or more measurements on lgcopy or cd4
dat <- dat0 %>% filter(patid %in% long_ID)
uniqueID <- unique(dat$patid)
length(uniqueID)

## check the proportion, again
summary(dat)
table(dat$supp, exclude=NULL)
table(dat$reb, exclude=NULL)
length(unique(dat$patid))



ni_vl <- tapply(dat$lgcopy, dat$patid, function(t){sum(!is.na(t))})
ni_cd  <-  tapply(dat$cd4, dat$patid, function(t){sum(!is.na(t))})

ni <-  pmin(ni_vl, ni_cd)
summary(ni)
summary(ni_vl)
summary(ni_cd)

sum(!is.na(dat$lgcopy))
sum(!is.na(dat$cd4))
1-sum(!is.na(dat$cd4))/sum(!is.na(dat$lgcopy))

max(dat$day)
max(dat$day_raw)
max(dat0$day_raw)
summary(dat$day_p)

### Survival data (time to rebound)
surv.dat <- dat %>% 
  arrange(patid, desc(DT)) %>% 
  group_by(patid) %>% 
  filter(row_number()==1) %>% 
  ungroup() %>% 
  dplyr::select(patid, sex_F, age, VD_BASE, reb, end_p1, suppDT, DT, FARVDT, day_raw, trt,
                trt_iin, trt_pi, trt_pi_iin, RSK_IDU_RA) %>% 
  mutate(time_to_reb_raw=as.numeric(end_p1-suppDT),
         time_to_reb=as.numeric(end_p1-suppDT)/max(day_raw),
         lgVD_base=log(VD_BASE))

(median(surv.dat$day_raw))/365.25
summary(surv.dat$day_raw)
table(surv.dat$reb)
sum(is.na(surv.dat$reb))

summary(surv.dat$time_to_reb_raw)
summary(surv.dat$time_to_reb)






### Plot the trajectory
subID <- sample(uniqueID, 20)
subdat <- subset(dat, patid %in% subID) %>% filter(!is.na(lgcopy))

subdat1 <- groupedData(lgcopy~day_raw|patid, data=subdat)

plot(subdat1, xlab = "Time in days", ylab="Viral load in log10 scale")

ggplot(subdat, aes(day_raw, lgcopy, group=patid)) +geom_line()+
  geom_point(shape=1)+  theme(legend.position="bottom")+
  xlab('Time in days') + 
  ylab('Viral load in log10 scale')


subID_1 <- c("0911-20931","0211-19917","0211-17595")
subdat <- subset(dat, patid %in% subID_1) %>% filter(!is.na(lgcopy))
subdat1 <- groupedData(lgcopy~day_raw|patid, data=subdat)
ggplot(subdat, aes(day_raw, lgcopy, group=patid)) +geom_line()+
  geom_point(shape=1)+  theme(legend.position="bottom")+
  xlab('Time in days') + 
  ylab('Viral load in log10 scale')






### save the output data
saveRDS(dat, here::here("data","for_models_without_GLMM_adj_other","long.data.rds"))
saveRDS(surv.dat, here::here("data","for_models_without_GLMM_adj_other" ,"surv.data.rds"))
saveRDS(subID, here::here("data","subID.rds"))
saveRDS(subdat, here::here("data","subdat.rds"))
