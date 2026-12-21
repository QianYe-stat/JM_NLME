rm(list=ls())
source(here::here("analysis", "Models_without_GLMM_adj_other_supp as time 0", "00_dependencies.R"))

load(here("analysis", "Models_without_GLMM_adj_other_supp as time 0", "02_model_fitting.RData"))

### JM

names(Rnlme.fit)


eta1 <- Rnlme.fit$fixedest[["eta1"]]
eta2 <- Rnlme.fit$fixedest[["eta2"]]
eta3 <- Rnlme.fit$fixedest[["eta3"]]
eta4 <- Rnlme.fit$fixedest[["eta4"]]
eta5 <- Rnlme.fit$fixedest[["eta5"]]

surv.data <- Rnlme.fit[["surv.data"]] |> 
  mutate(u3=Rnlme.fit$Bi[["u3"]],
         a0=Rnlme.fit$Bi[["a0"]],
         lp=eta1*age+eta2*sex_F+eta3*RSK_IDU_RA+eta4*u3+eta5*a0,
         cs_resid=Th0 * exp(lp))

# lp_jm: fitted subject-specific linear predictor from your JM
c_jm <- concordance(
  Surv(time_to_reb, reb) ~ I(-lp),
  data = surv.data
)$concordance

cs_fit_jm <- survfit(
  Surv(cs_resid, reb) ~ 1,
  data = surv.data
)

cs_haz_jm <- -log(cs_fit_jm$surv)

#cs_haz<- cumsum(
#  cs_fit$n.event / cs_fit$n.risk
#)

### TS2
c_ts2 <- concordance(cox.fit2)$concordance

H <- basehaz(cox.fit2, centered = FALSE)
lp <- predict(
  cox.fit2,
  newdata =  surv.dat1,
  type = "lp",
  reference = "zero"
)

# Evaluate the step-function cumulative baseline hazard
idx <- findInterval(surv.dat1$time_to_reb, H$time)

H0 <- numeric(nrow(surv.dat1))
valid <- idx > 0

H0[valid] <- H$hazard[idx[valid]]

# Cox-Snell residuals
cox_snell <- H0 * exp(lp)

# Cumulative hazard of Cox-Snell residuals
cs_fit_ts2 <- survfit(Surv(cox_snell, reb) ~ 1, data = surv.dat1)

cs_haz_ts2 <- -log(cs_fit_ts2$surv)


### TS1
c_ts1 <- concordance(cox.fit1)$concordance

# Baseline cumulative hazard
H <- basehaz(cox.fit1, centered = FALSE)

# Linear predictor on the same uncentered scale
lp <- predict(
  cox.fit1,
  newdata = my.surv.dat,
  type = "lp",
  reference = "zero"
)

# Evaluate the step-function cumulative baseline hazard
idx <- findInterval(my.surv.dat$time_to_reb, H$time)

H0 <- numeric(nrow(my.surv.dat))
valid <- idx > 0

H0[valid] <- H$hazard[idx[valid]]

# Cox-Snell residuals
cox_snell <- H0 * exp(lp)

# Cumulative hazard of Cox-Snell residuals
cs_fit_ts1 <- survfit(Surv(cox_snell, reb) ~ 1, data = my.surv.dat)

cs_haz_ts1 <- -log(cs_fit_ts1$surv)
#cs_haz_ts1 <- cumsum(cs_fit$n.event / cs_fit$n.risk)

### C-S residual  Plot

# Common axis limits
# Check which object contains non-finite values
sapply(
  list(JM = cs_haz_jm, TS1 = cs_haz_ts1, TS2 = cs_haz_ts2),
  function(x) sum(!is.finite(x))
)

# Use only finite values to determine axis limits
all_x <- c(cs_fit_jm$time, cs_fit_ts1$time, cs_fit_ts2$time)
all_y <- c(cs_haz_jm, cs_haz_ts1, cs_haz_ts2)

lim <- max(c(all_x, all_y)[is.finite(c(all_x, all_y))])

plot(cs_fit_jm$time, cs_haz_jm,
     type = "n",
     xlim = c(0, lim), ylim = c(0, lim),
     xlab = "Cox-Snell residual",
     ylab = "Estimated cumulative hazard",
     main = "Cox-Snell residual diagnostics")

abline(a = 0, b = 1, lty = 2, col = "grey40", lwd = 2)

lines(cs_fit_jm$time[is.finite(cs_haz_jm)],
      cs_haz_jm[is.finite(cs_haz_jm)],
      type = "s", col = "#0072B2", lwd = 2)

lines(cs_fit_ts1$time[is.finite(cs_haz_ts1)],
      cs_haz_ts1[is.finite(cs_haz_ts1)],
      type = "s", col = "#D55E00", lwd = 2)

lines(cs_fit_ts2$time[is.finite(cs_haz_ts2)],
      cs_haz_ts2[is.finite(cs_haz_ts2)],
      type = "s", col = "#009E73", lwd = 2)

legend("topleft",
       legend = c("JM", "TS-1", "TS-2", "Ideal fit"),
       col = c("#0072B2", "#D55E00", "#009E73", "grey40"),
       lty = c(1, 1, 1, 2), lwd = 2, bty = "n")


# Prepare plotting data
cs_plot_data <- rbind(
  data.frame(residual = cs_fit_ts1$time,
             cumhaz = cs_haz_ts1, model = "TS-1"),
  data.frame(residual = cs_fit_ts2$time,
             cumhaz = cs_haz_ts2, model = "TS-2"),
  data.frame(residual = cs_fit_jm$time,
             cumhaz = cs_haz_jm, model = "JM")
)

cs_plot_data <- cs_plot_data[
  is.finite(cs_plot_data$residual) &
    is.finite(cs_plot_data$cumhaz) &
    cs_plot_data$residual >= 0 &
    cs_plot_data$cumhaz >= 0, ]

rmax <- min(
  max(cs_fit_jm$time[is.finite(cs_fit_jm$time)], na.rm = TRUE),
  max(cs_fit_ts1$time[is.finite(cs_fit_ts1$time)], na.rm = TRUE),
  max(cs_fit_ts2$time[is.finite(cs_fit_ts2$time)], na.rm = TRUE)
)

ggplot(cs_plot_data,
            aes(x = residual, y = cumhaz, color = model)) +
  geom_step(linewidth = 1) +
  geom_abline(intercept = 0, slope = 1,
              linetype = "dashed", color = "grey40", linewidth = 0.8) +
  scale_color_manual(
                values = c("TS-1" = "#D55E00",
                           "TS-2" = "#009E73",
                           "JM" = "#0072B2" ),,
                breaks = c("TS-1", "TS-2", "JM"),
                labels = c(
                  paste("TS-1    ", sprintf("%.2f", c_ts1)),
                  paste("TS-2    ", sprintf("%.2f", c_ts2)),
                  paste("JM       ", sprintf("%.2f", c_jm))
                ),
                name = "Model       C-index"
              ) +
  coord_cartesian(xlim = c(0, rmax), ylim = c(0, rmax)) +
  theme_classic(base_size = 13) +
  theme(legend.position = "right",
        legend.title = element_text(face = "bold")) +
  labs(
    x = "Cox–Snell residual",
    y = "Estimated cumulative hazard"
  ) 

## Plot trajectories JM vs TS-1 vs TS-2 ## 


plot_ID <- sample(Rnlme.fit$uniqueID, 4)



## TS-1
ts1.fit <- fitted(nlme)
plot_dat <- subset(Rnlme.fit$long.data, patid %in% plot_ID) %>% filter(!is.na(lgcopy)) %>% 
  mutate(ts1_res=10^(ts1.fit[names(ts1.fit)%in%plot_ID]))

## TS-2

u1 <-  Rnlme.fit1$Bi[Rnlme.fit1$uniqueID%in%plot_ID,]$u1
d1 <-  Rnlme.fit1$dispersion[["d1"]]
u3 <-  Rnlme.fit1$Bi[Rnlme.fit1$uniqueID%in%plot_ID,]$u3
d3 <-  Rnlme.fit1$dispersion[["d3"]]
beta1 <- Rnlme.fit1$fixedest["beta1"]
beta2 <- Rnlme.fit1$fixedest["beta2"]
beta3 <- Rnlme.fit1$fixedest["beta3"]

plot_ni <- tapply(plot_dat$patid, plot_dat$patid, length)
u1 <- rep(u1, plot_ni)*d1
u3 <- rep(u3, plot_ni)*d3

plot_dat <- plot_dat %>% mutate(ts2_res=10^((beta1+u1)+(beta2)*exp(-(beta3+u3)*day_p)))

## JM
u1 <-  Rnlme.fit$Bi[Rnlme.fit$uniqueID%in%plot_ID,]$u1
d1 <-  Rnlme.fit$dispersion[["d1"]]
u3 <-  Rnlme.fit$Bi[Rnlme.fit$uniqueID%in%plot_ID,]$u3
d3 <-  Rnlme.fit$dispersion[["d3"]]
beta1 <- Rnlme.fit$fixedest["beta1"]
beta2 <- Rnlme.fit$fixedest["beta2"]
beta3 <- Rnlme.fit$fixedest["beta3"]

plot_ni <- tapply(plot_dat$patid, plot_dat$patid, length)
u1 <- rep(u1, plot_ni)*d1
u3 <- rep(u3, plot_ni)*d3

plot_dat <- plot_dat %>% mutate(jm_res=10^((beta1+u1)+(beta2)*exp(-(beta3+u3)*day_p)))



line_type <-  c("Observed" = "dotted", "TS-1" = "dashed", "TS-2" = "solid" ,"JM" = "solid")

x_lim <- range(plot_dat$day_raw, na.rm = TRUE)

ggplot(plot_dat, aes(day_raw, VLOAD)) +
  geom_line(aes(day_raw, VLOAD, linetype="Observed"), color="black", linewidth = 1)+
  geom_line(aes(day_raw, ts1_res, linetype="TS-1"), color="#D55E00", linewidth = 1)+
  geom_line(aes(day_raw, ts2_res, linetype="TS-2"), color="#009E73", linewidth = 1)+
  geom_line(aes(day_raw, jm_res, linetype="JM"), color="#0072B2", linewidth = 1)+
  facet_wrap(~patid, ncol=2)+
  labs(linetype="Methods")+
  scale_linetype_manual(values = line_type,
                        breaks = c("Observed", "TS-1", "TS-2", "JM"))+
  guides(
    linetype = guide_legend(
      keywidth = unit(2, "cm")
    )
  ) +
  geom_point(shape=20, size = 2, stroke = 0.8) +
  scale_y_log10(
    labels = comma,
    breaks = c( 35, 40, 100, 1000, 10000, 100000, 1000000),
    minor_breaks = NULL
  ) +
  # Common x-axis for time since baseline
  scale_x_continuous(
    limits = x_lim,
    breaks = seq(
      floor(x_lim[1] / 90) * 90,
      ceiling(x_lim[2] / 90) * 90,
      by = 90
    ),
    #labels = function(x) paste0(x, " days"),
    minor_breaks = NULL
  ) +
  labs(
    x = "Length of follow-up in days",
    y = "Viral Load (copies/mL log10-scaled)",
  ) + 
  theme(
    strip.background = element_blank(),
    strip.text.x = element_blank(),
    axis.text.x      = element_text(size = 16, hjust = 1),
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    axis.text.y      = element_text(size = 13),
    legend.position  = "right",
    legend.title     = element_text(face = "bold", size = 20),
    legend.text      = element_text(size = 20),
  ) 


ggsave(
  here("fig", "VL_fitted.png"),
  width = 18,
  height = 12,
  units = "in",
  dpi = 300
)  

### residual plot

resid_ID <- sample(Rnlme.fit$uniqueID, 334)



## TS-1
ts1.fit <- fitted(nlme)
plot_dat <- subset(Rnlme.fit$long.data, patid %in% resid_ID) %>% filter(!is.na(lgcopy)) %>% 
  mutate(ts1_res=(ts1.fit[names(ts1.fit)%in%resid_ID]))
ts1_sigma <- sigma(nlme)


## TS-2

u1 <-  Rnlme.fit1$Bi[Rnlme.fit1$uniqueID%in%resid_ID,]$u1
d1 <-  Rnlme.fit1$dispersion[["d1"]]
u3 <-  Rnlme.fit1$Bi[Rnlme.fit1$uniqueID%in%resid_ID,]$u3
d3 <-  Rnlme.fit1$dispersion[["d3"]]
a0 <-  Rnlme.fit1$Bi[Rnlme.fit$uniqueID %in% resid_ID, ]$a0
beta1 <- Rnlme.fit1$fixedest["beta1"]
beta2 <- Rnlme.fit1$fixedest["beta2"]
beta3 <- Rnlme.fit1$fixedest["beta3"]
alpha0 <- Rnlme.fit1$fixedest["alpha0"]
alpha1 <- Rnlme.fit1$fixedest["alpha1"]

plot_ni <- tapply(plot_dat$patid, plot_dat$patid, length)
u1 <- rep(u1, plot_ni)*d1
u3 <- rep(u3, plot_ni)*d3
a0 <- rep(a0, plot_ni)


plot_dat <- plot_dat %>% mutate(ts2_res=((beta1+u1)+(beta2)*exp(-(beta3+u3)*day_p)),
                                ts2_sigma = exp(
                                  (alpha0 + alpha1 * cd4 + a0) / 2
                                )
                                )

## JM
u1 <-  Rnlme.fit$Bi[Rnlme.fit$uniqueID%in%resid_ID,]$u1
d1 <-  Rnlme.fit$dispersion[["d1"]]
u3 <-  Rnlme.fit$Bi[Rnlme.fit$uniqueID%in%resid_ID,]$u3
d3 <-  Rnlme.fit$dispersion[["d3"]]
a0 <-  Rnlme.fit$Bi[Rnlme.fit$uniqueID %in% resid_ID, ]$a0
beta1 <- Rnlme.fit$fixedest["beta1"]
beta2 <- Rnlme.fit$fixedest["beta2"]
beta3 <- Rnlme.fit$fixedest["beta3"]
alpha0 <- Rnlme.fit$fixedest["alpha0"]
alpha1 <- Rnlme.fit$fixedest["alpha1"]

plot_ni <- tapply(plot_dat$patid, plot_dat$patid, length)
u1 <- rep(u1, plot_ni)*d1
u3 <- rep(u3, plot_ni)*d3
a0 <- rep(a0, plot_ni)*1

plot_dat <- plot_dat %>% mutate(jm_res=((beta1+u1)+(beta2)*exp(-(beta3+u3)*day_p)),
                                jm_sigma = exp(
                                  (alpha0 + alpha1 * cd4 + a0) / 2
                                ))


plot_dat <- plot_dat %>%
  mutate(
    ts1_resid = lgcopy - ts1_res,
    ts1_std = ts1_resid/ts1_sigma,
    ts2_resid = lgcopy - ts2_res,
    ts2_std = ts2_resid/ts2_sigma,
    jm_resid  = lgcopy - jm_res,
    jm_std = jm_resid/jm_sigma,
  )



resid_dat <- plot_dat %>%
  dplyr::select(patid, day_raw, ts1_std, ts2_std, jm_std) %>%
  pivot_longer(
    cols = c(ts1_std, ts2_std, jm_std),
    names_to = "Method",
    values_to = "Residual"
  ) %>%
  mutate(
    Method = factor(
      Method,
      levels = c("ts1_std", "ts2_std", "jm_std"),
      labels = c("TS-1", "TS-2", "JM")
    )
  )

ggplot(resid_dat, aes(x = day_raw, y = Residual, color = Method)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "black", linewidth = 0.7) +
  geom_point(size = 2, alpha = 0.4) +
 # geom_line(alpha = 0.6, linewidth = 0.7) +
  facet_wrap(~Method, ncol = 3) +
  scale_color_manual(
    values = c(
      "TS-1" = "#D55E00",
      "TS-2" = "#009E73",
      "JM" = "#0072B2"
    )
  ) +
  labs(
    x = "Length of follow-up in days",
    y = "Standardized residuals",
    color = "Methods"
  ) +
  theme_bw() +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size=22, face="bold"),
    axis.text.x = element_text(size = 14),
    axis.title = element_text(size = 18),
    axis.text.y = element_text(size = 13),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 22),
    legend.text = element_text(size = 22)
  )


ggsave(
  here("fig", "VL_residual.png"),
  width = 18,
  height = 12,
  units = "in",
  dpi = 300
)  

ggplot(resid_dat,
       aes(x = Method, y = Residual, fill = Method)) +
  geom_violin(
    alpha = 0.7,
    trim = FALSE,
    na.rm = TRUE
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "black"
  ) +
  scale_fill_manual(
    values = c(
      "TS-1" = "#D55E00",
      "TS-2" = "#009E73",
      "JM" = "#0072B2"
    )
  ) +
  labs(
    x = "Methods",
    y = "Standardized residuals"
  ) +
  theme_bw() +
  theme(
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    legend.position = "none"
  )
