rm(list=ls())
set.seed(123)
### read in the data
dat00 <- read_csv(here::here("data","raw_data.csv"))
names(dat00)
summary(dat00)
length(unique(dat00$ID))


### data process

dat0 <- dat00 %>% dplyr::select(ID,  FARVDT, DT, VLOAD,  END_FOLLOW_DT, 
                                SUPP200_DT, SUPP200, REB200, REB200_DT, NON_BB_CLASSES_F, 
                                VD_BASE, RSK_IDU_RA) %>% 
  mutate(
         SUPP200=as.numeric(SUPP200),
         REB200=as.numeric(REB200),
         DT=as.Date(DT, format="%d-%b-%y"),
         FARVDT=as.Date(FARVDT, format="%d-%b-%y"),
         END_FOLLOW_DT=as.Date(END_FOLLOW_DT, format="%d-%b-%y"),
         SUPP200_DT=as.Date(SUPP200_DT, format="%d-%b-%y"),
         REB200_DT=as.Date(REB200_DT, format="%d-%b-%y"))%>% 
  rename(ENDDT=END_FOLLOW_DT,
         supp=SUPP200, suppDT=SUPP200_DT, reb=REB200, rebDT=REB200_DT,
         trt=NON_BB_CLASSES_F, ) %>% 
  arrange(ID, DT) %>% 
  group_by(ID) %>%
  mutate(
    # First VL <= 200 after rebound
    trunc_date = {
      x <- DT > rebDT 
      if (any(x, na.rm = TRUE)) {
        min(DT[x], na.rm = TRUE)
      } else {
        as.Date(NA)
      }
    }
  ) %>%
  filter(
    is.na(trunc_date) | DT < trunc_date
  ) %>%
  ungroup() |> 
  filter(DT>=FARVDT&DT<=ENDDT) %>% # only include records during the study period
  mutate(
         day=as.numeric(DT-FARVDT), 
         supp=case_when(supp==99 ~ NA_real_,
                        TRUE ~ supp),
         reb=case_when(reb %in% c(88,99) ~ NA_real_,
                       reb %in% c(2,3) ~ 0,
                       TRUE ~ reb)
  )%>% 
  filter(trt != "CAN/") %>% # exclude ppl with CAN regimen (only 5 ppl)
  filter(VD_BASE>50) %>% # Naive patient with VL > 50
  mutate(trt=case_when( trt=="IIN/" ~ "IIN",
                        trt=="IIN/ENH/" ~ "IIN",
                        trt=="PI/" ~ "PI",
                        trt=="PI/ENH/" ~ "PI",
                        trt=="NNR/" ~ "NNR",
                        trt=="PI/IIN/ENH/" ~ "PI/IIN"
  )) %>% 
  filter(supp==1) %>%  # only include those who suppressed
  filter(trt=="NNR") %>% # only include those with NNR treatment
  filter(RSK_IDU_RA != 9) |> 
  filter(!is.na(reb)) |> 
  filter(reb==1) |> 
  mutate(
  reb=case_when(
    DT == rebDT ~ 1,
    TRUE ~ 0
  ),
  classified = case_when(
      reb == 1 ~ "Viral Rebound",
      VLOAD==35 ~ "Censored",
      TRUE ~ "Unclassified"
    ),
  classified = factor(classified)
  ) |> 
  dplyr::select(ID, VLOAD, DT, supp, reb, classified, day) 
  
#### Plot decay and rebound
## for Chapter 4 real data analysis

good_id <- sample(unique(dat0$ID), 4)

good_id <- c("0211-16234", "0114-24304", "0211-18988", "1012-22748",
             "0211-17347", "0213-23383" )

good_id <- c("0211-16234", "0114-24304", "0211-18988", "1012-22748")

dat_plot <- dat0 %>%
  filter(ID %in% good_id) |> 
  filter(!is.na(VLOAD)) 


summary(dat_plot |> filter(VLOAD<50) |> pull(VLOAD))

# Common x-axis range across all 5 subjects
x_lim <- range(dat_plot$day, na.rm = TRUE)

dat_plot |> 
  ggplot(aes(x = day, y = VLOAD, group=ID)) +
  # line for 50 & 1000
  geom_hline(yintercept = 40, linetype = "dashed", color ="black", linewidth = 1)+ 
  geom_hline(yintercept = 1000, linetype = "dashed", color = "firebrick", linewidth = 1) +
  # line + points
  geom_line(color = "black", linewidth = 0.7, ) +
  geom_point(aes(color = classified, shape = classified), size = 6, stroke = 2) +
 # facet_wrap(~ ID, ncol = 1) +
  scale_y_log10(
    labels = comma,
    breaks = c( 35, 40, 100, 1000, 10000, 100000),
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
  scale_color_manual(
    values = c(
      "Viral Rebound"     = "#d62728",
      "Censored"          = "#1f1f1f",
      "Unclassified"      = "#1f1f1f"
    ),
    breaks = c("Viral Rebound", "Censored"),
    labels = c(
      "Viral Rebound: VL consistently exceeding 1000 copies/mL",
      "Censored: VL below the detection threshold of 40 copies/mL (recorded as 35 copies/mL)"
    )
  ) +
  scale_shape_manual(values = c(
    "Viral Rebound" = 15,
    "Censored"      =1,
    "Unclassified" = 16
    
  ),
  breaks = c("Viral Rebound", "Censored"),
  labels = c(
    "Viral Rebound: VL consistently exceeding 1000 copies/mL",
    "Censored: VL below the detection threshold of 40 copies/mL (recorded as 35 copies/mL)"
  )
  ) +
  labs(
    x = "Length of follow-up in days",
    y = "Viral Load (copies/mL log10-scaled)",
    color = "Status", shape = "Status",
    #  title = "VL Trajectories — Unclassified 50–1000 after Suppression",
    caption = paste0(
      "Solid symbols = observed VL measurements.\n",
      "Dashed lines indicate VL thresholds of 40 copies/mL (black) and 1,000 copies/mL (red)."
    )
  ) + 
  theme_minimal(base_size = 11) +
  theme(
    plot.caption     = element_text(size = 28, face="bold", lineheight = 1),
    legend.position  = "bottom",
    legend.title     = element_blank(),
    legend.text      = element_text(size = 28),
    # Remove ID labels
    strip.text = element_blank(),
    strip.background = element_blank(),
    
    panel.grid.minor.x = element_line(color = "grey85", linewidth = 0.8),
    panel.grid.minor.y = element_blank(),
    panel.grid.major = element_line(color = "grey90", linewidth = 0.8),
    axis.text.x      = element_text(size = 24, hjust = 1),
    axis.title.x = element_text(size = 28, margin = margin(t = 10)),
    axis.title.y = element_text(size = 28, margin = margin(t = 10)),
    axis.text.y      = element_text(size = 23),
    #plot.margin      = margin(10, 10, 10, 10)
  ) +
  guides(color = guide_legend(
    nrow = 3,
    byrow = TRUE,
    override.aes = list(
      shape = c(15, 1),
      size = 6,
      stroke = 2
    )
  ),
  shape = "none")


ggsave(
  here("fig", "VL_trajectory_by_ppl1.png"),
  width = 22,
  height = 14,
  units = "in",
  dpi = 300
)

test <-  dat0 |> filter(VLOAD<50)

