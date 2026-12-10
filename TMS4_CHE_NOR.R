

# CHE and NOR TMS4 general means per season ------------------------------------------------

# Delta hi-lo and warm-ambi -----------------------------------------------


## Data used: 
## Date:      08.12.2026
## Author:    Nadine Arzt
## Purpose:   


# load library ------------------------------------------------------------
library(conflicted)
conflict_prefer_all("dplyr", quiet = TRUE)
library(tidyverse)
library(lubridate)
library(slider) 
library(colorspace)


# import tomst data -----------------------------------------------------
tms_che <- read.csv("Data/RangeX_clean_EnvTMS4_2021_2023_CHE.csv")


# import metadata ---------------------------------------------------------
meta_p_che <- read.csv("Data/RangeX_clean_MetadataPlot_CHE.csv")


# combine metadata with tms data ------------------------------------------
env_che <- tms_che |> 
  left_join(meta_p_che, by = "unique_plot_ID")


# Date as date ------------------------------------------------------------
env_che <- env_che |> 
  mutate(date_time = parse_date_time(date_time, orders = c("Y-m-d H:M:S", "Y-m-d H:M", "Y-m-d")))

# check if CHE has NAs in date_time ------------------------------------------------
date_na <- env_che |> 
  filter(is.na(date_time))
date_na

# plot_ID_original as chr -------------------------------------------------
env_che <- env_che |> mutate(plot_ID_original = as.character(plot_ID_original))

# block_ID_original as chr -------------------------------------------------
env_che <- env_che |> mutate(block_ID_original  = as.character(block_ID_original ))


# block_ID as chr -------------------------------------------------
env_che <- env_che |> mutate(block_ID  = as.character(block_ID ))

env_che_22 <- env_che |>
  mutate(
    date = as.Date(date_time),
    year = lubridate::year(date_time),
    hour = hour(date_time)
  ) |>
  filter(year == 2022)


# data availability 2022 ---------------------------------------------------
env_che_22_ <- env_che |>
  mutate(
    date = as.Date(date_time),
    year = lubridate::year(date_time)
  ) |>
  filter(year == 2022) |>
  group_by(site, unique_plot_ID, treat_warming, treat_competition, added_focals) |>
  summarise(
    start_date = min(date, na.rm = TRUE),
    end_date   = max(date, na.rm = TRUE),
    n_records  = n(),
    .groups = "drop"
  ) |>
  arrange(site, start_date)
env_che_22_

# 2022-01-01 2022-12-31
# for 19 plots

env_che_22_ |>
  count(site, treat_warming, treat_competition)

# 1 hi    ambi          bare                  1
# 2 hi    ambi          vege                  4
# 3 hi    warm          bare                  3
# 4 hi    warm          vege                  4
# 5 lo    ambi          bare                  4
# 6 lo    ambi          vege                  3



# calculate daily mean per treatment --------------------------------------
tms_che_treat <- env_che_22 |>
  group_by(date, site, treat_warming, treat_competition, added_focals) |>
  summarise(
    
    T3_mean_24h = mean(TMS_T3, na.rm = TRUE),
    T3_mean_12h = mean(TMS_T3[hour >=8 & hour < 20], 
                       na.rm = TRUE),
    .groups = "drop")
tms_che_treat


# calculate daily mean, minimum and maximum per treatment ------------------
tms_che_treat <- env_che_22 |>
  group_by(date, site, treat_warming, treat_competition, added_focals) |>
  summarise(
    across(
      c(TMS_T1, TMS_T2, TMS_T3),
      list(
        mean_24h = ~ mean(.x, na.rm = TRUE),
        mean_12h = ~ mean(.x[hour >= 8 & hour < 20], na.rm = TRUE),
        min_24h  = ~ min(.x, na.rm = TRUE),
        max_24h  = ~ max(.x, na.rm = TRUE)
      ),
      .names = "{.fn}_{.col}"
    ),
    .groups = "drop"
  )

tms_che_treat

# cut away the first days of the year to not have GDD start in this warm period before being cold again
# tms_che_treat <- tms_che_treat |>
#   filter(date >= as.Date("2022-01-07"),
#          date<= as.Date("2022-10-23")) # same day as in Norway
# 

# delete control plots ----------------------------------------------------
# we only need the plots with focals for now
tms_final_che <- tms_che_treat |> 
  filter(added_focals == "wf")

tms_final_che$treatment_site_temp_comp <- paste(tms_final_che$site, tms_final_che$treat_warming,tms_final_che$treat_competition, sep = "_")

# column with site_warming treatment --------------------------------------
tms_final_che$treatment_site_temp <- paste(tms_final_che$site, tms_final_che$treat_warming, sep = "_")


tms_final_che <- tms_final_che |>
  mutate(treatment_site_temp= factor(treatment_site_temp,
                                     levels = c("lo_ambi",
                                                "hi_ambi",
                                                "hi_warm")))

tms_che_plot <- tms_final_che |>
  filter(
    date >= as.Date("2022-04-15"),
    date <= as.Date("2022-09-15")
  ) |>
  pivot_longer(
    cols = matches("^(mean_24h|min_24h|max_24h)_TMS_T[123]$"),
    names_to = c(".value", "sensor"),
    names_pattern = "(mean_24h|min_24h|max_24h)_(TMS_T[123])"
  ) |>
  mutate(
    treatment = interaction(
      treatment_site_temp,
      treat_competition,
      sep = "_"
    )
  )


ggplot(
  tms_che_plot,
  aes(
    x = date,
    color = treatment,
    fill = treatment,
    group = treatment
  )
) +
  geom_ribbon(
    aes(
      ymin = min_24h,
      ymax = max_24h
    ),
    alpha = 0.12,
    color = NA
  ) +
  geom_line(
    aes(y = mean_24h),
    linewidth = 0.8
  ) +
  facet_wrap(~sensor, ncol = 1) +
  labs(
    x = NULL,
    y = "Temperature (°C)",
    color = "Treatment",
    fill = "Treatment"
  ) +
  theme_bw(base_size = 12)


ggplot(
  tms_che_plot,
  aes(
    x = treatment,
    y = mean_24h,
    fill = treatment
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.6
  ) +
  geom_boxplot(
    width = 0.12,
    outlier.shape = NA,
    fill = "white"
  ) +

  facet_wrap(~sensor, ncol = 3) +
  labs(
    x = NULL,
    y = "Daily mean temperature (°C)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )



# low high ----------------------------------------------------------------


# filter only ambient -----------------------------------------------------
tms_final_che_ambi <- tms_che_plot |> 
  filter(treat_warming == "ambi")


# low vs high: ambient -----------------------------------------------

tms_che_delta_hl <- tms_final_che_ambi |>
  select(date, treat_competition, sensor, mean_24h, site) |>
  pivot_wider(
    names_from = site,
    values_from = mean_24h
  ) |>
  mutate(
    delta = hi - lo
  )
tms_che_delta_hl


ggplot(
  tms_che_delta_hl,
  aes(
    x = treat_competition,
    y = delta,
    fill = treat_competition
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey40"
  ) +
  geom_violin(
    trim = FALSE,
    alpha = 0.6
  ) +
  geom_boxplot(
    width = 0.12,
    fill = "white",
    outlier.shape = NA
  ) +
  facet_wrap(~sensor, ncol = 3) +
  scale_x_discrete(
    labels = c(
      bare = "Without vegetation",
      vege = "With vegetation"
    )
  ) +
  labs(
    x = NULL,
    y = expression(Delta*" Temperature (°C)")
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none"
  )


# warm vs ambient: high site ---------------------------------------------

tms_final_che_warm <- tms_che_plot |>
  filter(site == "hi")

tms_che_delta_aw <- tms_final_che_warm |>
  select(date, treat_competition, sensor, mean_24h, treat_warming) |>
  pivot_wider(
    names_from = treat_warming,
    values_from = mean_24h
  ) |>
  mutate(
    delta = warm - ambi
  )
tms_che_delta_aw


ggplot(
  tms_che_delta_aw,
  aes(
    x = treat_competition,
    y = delta,
    fill = treat_competition
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey40"
  ) +
  geom_violin(
    trim = FALSE,
    alpha = 0.6
  ) +
  geom_boxplot(
    width = 0.12,
    fill = "white",
    outlier.shape = NA
  ) +
  facet_wrap(~sensor, ncol = 3) +
  scale_x_discrete(
    labels = c(
      bare = "Without vegetation",
      vege = "With vegetation"
    )
  ) +
  labs(
    x = NULL,
    y = expression(Delta*" Temperature (°C)")
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "none")



########################

# CHE  --------------------------------------------------------------------



tms_che_treat <- env_che_22 |>
  group_by(date, site, treat_warming, treat_competition, added_focals) |>
  summarise(
    across(
      c(TMS_T1, TMS_T2, TMS_T3),
      list(
        mean_day = ~ mean(.x[hour >= 8 & hour < 20], na.rm = TRUE),
        mean_night = ~ mean(.x[hour < 8 | hour >= 20], na.rm = TRUE)
      ),
      .names = "{.fn}_{.col}"
    ),
    .groups = "drop"
  )
tms_che_treat

tms_che_violin <- tms_che_treat |>
  filter(
    added_focals == "wf",
    date >= as.Date("2022-04-15"),
    date <= as.Date("2022-09-15")
  ) |>
  mutate(
    treatment_site_temp = paste(site, treat_warming, sep = "_")
  ) |>
  pivot_longer(
    cols = matches("^mean_(day|night)_TMS_T[123]$"),
    names_to = c("period", "sensor"),
    names_pattern = "mean_(day|night)_(TMS_T[123])",
    values_to = "temperature"
  )
tms_che_violin

tms_che_violin <- tms_che_treat |>
  filter(
    added_focals == "wf",
    (site == "hi" & date >= as.Date("2022-04-13")) |
      (site == "lo" & date >= as.Date("2022-04-13")),
    date <= as.Date("2022-09-15")
  ) |>
  mutate(
    treatment_site_temp = paste(site, treat_warming, sep = "_")
  ) |>
  pivot_longer(
    cols = matches("^mean_(day|night)_TMS_T[123]$"),
    names_to = c("period", "sensor"),
    names_pattern = "mean_(day|night)_(TMS_T[123])",
    values_to = "temperature"
  )
tms_che_violin




ggplot(
  tms_che_violin,
  aes(
    x = treatment_site_temp,
    y = temperature,
    fill = treat_competition,
    group = interaction(treatment_site_temp, treat_competition)
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.6,
    position = position_dodge(width = 0.8)
  ) +
  geom_boxplot(
    width = 0.12,
    outlier.shape = NA,
    fill = "white",
    position = position_dodge(width = 0.8)
  ) +
  facet_grid(period ~ sensor) +
  labs(
    x = NULL,
    y = "Daily mean temperature (°C)",
    fill = "Competition"
  ) +
  theme_bw(base_size = 12)



tms_delta_hl_che <- tms_che_violin |>
  filter(treat_warming == "ambi") |>
  select(date, treat_competition, period, sensor,
         site, temperature) |>
  pivot_wider(
    names_from = site,
    values_from = temperature
  ) |>
  mutate(delta = hi - lo)
tms_delta_hl_che

tms_delta_wa_che <- tms_che_violin |>
  filter(site == "hi") |>
  select(date, treat_competition, period, sensor,
         treat_warming, temperature) |>
  pivot_wider(
    names_from = treat_warming,
    values_from = temperature
  ) |>
  mutate(delta = warm - ambi)
tms_delta_wa_che



ggplot(
  tms_delta_hl_che,
  aes(
    x = sensor,
    y = delta,
    fill = treat_competition
  )
) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.12, fill = "white", outlier.shape = NA) +
  facet_grid(period ~ treat_competition) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = "CHE hi - lo",
    x = "Sensor",
    y = "Delta temperature (°C)"
  ) 


ggplot(
  tms_delta_hl_che,
  aes(
    x = sensor,
    y = delta,
    fill = treat_competition)) +
  geom_violin(trim = FALSE, alpha = 0.6,
              position = position_dodge(width = 0.8)) +
  geom_boxplot(width = 0.12,alpha = 0.4, outlier.shape = NA,
               position = position_dodge(width = 0.8)) +
  facet_grid( ~ period) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = "CHE hi - lo",
       x = "Sensor",
       y = "Delta temperature (°C)")+
  scale_fill_manual(
    values = c(
      "vege" = "#528B8B",
      "bare" = "#CD950C"))+
  theme(legend.position = "bottom")






ggplot(
  tms_delta_wa_che,
  aes(
    x = sensor,
    y = delta,
    fill = treat_competition)) +
  geom_violin(trim = FALSE, alpha = 0.6,
              position = position_dodge(width = 0.8)) +
  geom_boxplot(width = 0.12,alpha = 0.4, outlier.shape = NA,
               position = position_dodge(width = 0.8)) +
  facet_grid( ~ period) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = "CHE warm-ambient",
       x = "Sensor",
       y = "Delta temperature (°C)")+
  scale_fill_manual(
    values = c(
      "vege" = "#528B8B",
      "bare" = "#CD950C"))+
  theme(legend.position = "bottom")










# NOR ---------------------------------------------------------------------

source("RangeX_data_paper_cleaning_tomst_2023.R")
source("TMS4_Weatherstation_predictions_NOR_12h.R")

rx_tomst_23_clean
# or try longer period from growing season start
tms_final_nor


tms_nor_violin <- tms_final_nor |>
  filter(
    added_focals == "wf",
    date >= as.Date("2023-04-20"),
    date <= as.Date("2023-09-15")
  ) |>
  mutate(
    treatment_site_temp = paste(site, treat_warming, sep = "_")
  ) |>
  rename(TMS_T3 = temp_mean) |>
  pivot_longer(
    cols = c(TMS_T1, TMS_T2, TMS_T3),
    names_to = "sensor",
    values_to = "temperature"
  )
tms_nor_violin






ggplot(
  tms_nor_violin,
  aes(
    x = treatment_site_temp,
    y = temperature,
    fill = treat_competition,
    group = interaction(treatment_site_temp, treat_competition)
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.6,
    position = position_dodge(width = 0.8)
  ) +
  geom_boxplot(
    width = 0.12,
    outlier.shape = NA,
    fill = "white",
    position = position_dodge(width = 0.8)
  ) +
  facet_grid( ~ sensor) +
  labs(
    x = NULL,
    y = "Daily mean temperature (°C)",
    fill = "Competition"
  ) +
  theme_bw(base_size = 12)



tms_delta_hl_nor <- tms_nor_violin |>
  filter(treat_warming == "ambi") |>
  select(date, treat_competition,  sensor,
         site, temperature) |>
  pivot_wider(
    names_from = site,
    values_from = temperature
  ) |>
  mutate(delta = hi - lo)
tms_delta_hl_nor

tms_delta_wa_nor <- tms_nor_violin |>
  filter(site == "hi") |>
  select(date, treat_competition, sensor,
         treat_warming, temperature) |>
  pivot_wider(
    names_from = treat_warming,
    values_from = temperature
  ) |>
  mutate(delta = warm - ambi)
tms_delta_wa_nor



ggplot(
  tms_delta_hl_nor,
  aes(
    x = sensor,
    y = delta,
    fill = treat_competition)) +
  geom_violin(trim = FALSE, alpha = 0.6,
              position = position_dodge(width = 0.8)) +
  geom_boxplot(width = 0.12,alpha = 0.4, outlier.shape = NA,
               position = position_dodge(width = 0.8)) +
  #facet_grid( ~ period) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = "NOR hi - lo",
       x = "Sensor",
       y = "Delta temperature (°C)")+
  scale_fill_manual(
    values = c(
      "vege" = "#528B8B",
      "bare" = "#CD950C"))+
  theme(legend.position = "bottom")






ggplot(
  tms_delta_wa_nor,
  aes(
    x = sensor,
    y = delta,
    fill = treat_competition)) +
  geom_violin(trim = FALSE, alpha = 0.6,
              position = position_dodge(width = 0.8)) +
  geom_boxplot(width = 0.12,alpha = 0.4, outlier.shape = NA,
               position = position_dodge(width = 0.8)) +
  #facet_grid( ~ period) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = "NOR warm-ambient",
       x = "Sensor",
       y = "Delta temperature (°C)")+
  scale_fill_manual(
    values = c(
      "vege" = "#528B8B",
      "bare" = "#CD950C"))+
  theme(legend.position = "bottom")






# CHE and NOR -------------------------------------------------------------

# Combine daytime data: CHE and NOR ---------------------------------------

# Combine daytime data: CHE and NOR ---------------------------------------

tms_combined <- bind_rows(
  tms_che_violin |>
    filter(period == "day") |>
    mutate(region = "CHE"),
  
  tms_nor_violin |>
    mutate(region = "NOR")
) |>
  mutate(
    region = recode(region,
                    "CHE" = "Switzerland",
                    "NOR" = "Norway"),
    region = factor(region, levels = c("Norway", "Switzerland"))
  ) |> 
  mutate(
    sensor = factor(
      sensor,
      levels = c("TMS_T1", "TMS_T2", "TMS_T3"),
      labels = c("soil", "surface", "air")
    )
  ) |> 
  mutate(
    treat_competition = factor(
      treat_competition,
      levels = c("vege", "bare"),
      labels = c("with", "without")
    )
  )
tms_combined



# High - low: ambient only -----------------------------------------------

tms_delta_hl_combined <- tms_combined |>
  filter(treat_warming == "ambi") |>
  select(date, region, treat_competition, sensor, site, temperature) |>
  pivot_wider(
    names_from = site,
    values_from = temperature
  ) |>
  mutate(
    delta = hi - lo,
    delta_type = "high - low"
  )


# Warm - ambient: high site -----------------------------------------------

tms_delta_wa_combined <- tms_combined |>
  filter(site == "hi") |>
  select(date, region, treat_competition, sensor,
         treat_warming, temperature) |>
  pivot_wider(
    names_from = treat_warming,
    values_from = temperature
  ) |>
  mutate(
    delta = warm - ambi,
    delta_type = "warmed - ambient"
  )


# Combine both delta datasets ---------------------------------------------

tms_delta_combined <- bind_rows(
  tms_delta_hl_combined,
  tms_delta_wa_combined
) |>
  mutate(
    delta_type = factor(
      delta_type,
      levels = c("high - low", "warmed - ambient")
    )
  )

theme_set(theme_bw(base_size = 11))

delta_tms <- ggplot(
  tms_delta_combined,
  aes(
    x = sensor,
    y = delta,
    fill = treat_competition
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.6,
    colour = NA,
    position = position_dodge(width = 0.8)
  ) +
  geom_boxplot(
    width = 0.12,
    alpha = 0.4,
    outlier.shape = NA,
    linewidth = 0.2,
    position = position_dodge(width = 0.8),
    show.legend = FALSE
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey66"
  ) +
  facet_grid(region ~ delta_type,
             scales = "free_y") +
  scale_fill_manual(
    values = c(
      "with" = "#528B8B",
      "without" = "#CD950C"
    )
  )+
  scale_y_continuous(
    breaks = scales::breaks_width(2)
  )+
  labs(
    x = "Sensor",
    y = expression(Delta*" Temperature (°C)"),
    fill = "Biotic interactions"
  ) +
  theme(
    legend.position = "bottom")
delta_tms

# ggsave(filename = "Output/Temperature/Figures_for_manuscript/Delta_temperature_general_NOR_CHE_12h.png", 
#       plot = delta_tms, 
#       width = 18, height = 15, units = "cm", dpi = 600)







# NOR: daily daytime minimum and maximum -------------------------------

tms_nor_minmax <- rx_tomst_23_clean |>
  mutate(
    date_time = as.POSIXct(date_time),
    date = as.Date(date_time),
    hour = lubridate::hour(date_time)
  ) |>
  filter(
    added_focals == "wf",
    hour >= 8 & hour < 20,
    date >= as.Date("2023-04-20"),
    date <= as.Date("2023-09-15")
  ) |>
  group_by(date, site, treat_warming, treat_competition, added_focals) |>
  summarise(
    across(
      c(TMS_T1, TMS_T2, TMS_T3),
      list(
        min = ~ min(.x, na.rm = TRUE),
        max = ~ max(.x, na.rm = TRUE)
      ),
      .names = "{.fn}_{.col}"
    ),
    .groups = "drop"
  )
tms_nor_minmax



# CHE: daily daytime minimum and maximum -------------------------------

tms_che_minmax <- env_che_22 |>
  group_by(date, site, treat_warming, treat_competition, added_focals) |>
  summarise(
    across(
      c(TMS_T1, TMS_T2, TMS_T3),
      list(
        min = ~ min(.x[hour >= 8 & hour < 20], na.rm = TRUE),
        max = ~ max(.x[hour >= 8 & hour < 20], na.rm = TRUE)
      ),
      .names = "{.fn}_{.col}"
    ),
    .groups = "drop"
  ) |>
  filter(
    added_focals == "wf",
    date >= as.Date("2022-04-15"),
    date <= as.Date("2022-09-15")
  )
tms_che_minmax


# Combine CHE and NOR ---------------------------------------------------

tms_minmax_combined <- bind_rows(
  tms_che_minmax |> mutate(region = "Switzerland"),
  tms_nor_minmax |> mutate(region = "Norway")
) |>
  mutate(
    region = factor(region, levels = c("Norway", "Switzerland"))
  ) |>
  pivot_longer(
    cols = matches("^(min|max)_TMS_T[123]$"),
    names_to = c(".value", "sensor"),
    names_pattern = "(min|max)_(TMS_T[123])"
  ) |>
  mutate(
    sensor = factor(
      sensor,
      levels = c("TMS_T1", "TMS_T2", "TMS_T3"),
      labels = c("Soil", "Surface", "Air")
    ),
    treatment = interaction(
      site, treat_warming, treat_competition,
      sep = "_"
    )
  )

minmax_tms <- ggplot(
  tms_minmax_combined,
  aes(
    x = date,
    color = treatment,
    fill = treatment,
    group = treatment
  )
) +
  geom_ribbon(
    aes(ymin = min, ymax = max),
    alpha = 0.12,
    colour = NA
  ) +
  geom_line(
    aes(y = min),
    linewidth = 0.5,
    linetype = "dashed"
  ) +
  geom_line(
    aes(y = max),
    linewidth = 0.5
  ) +
  facet_grid(region ~ sensor, scales = "free_y") +
  labs(
    x = NULL,
    y = "Daytime temperature (°C)",
    color = "Treatment",
    fill = "Treatment"
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "bottom"
  )

minmax_tms

# VWC per treatment -------------------------------------------------------

vwc_nor <- rx_tomst_23_clean |>
  mutate(
    date = as.Date(date_time),
    treatment_site_temp = paste(site, treat_warming, sep = "_")
  ) |>
  filter(
    added_focals == "wf",
    date >= as.Date("2023-04-20"),
    date <= as.Date("2023-09-15")
  ) |>
  group_by(date, treatment_site_temp, treat_competition) |>
  summarise(
    VWC = mean(VWC, na.rm = TRUE),
    .groups = "drop"
  )

# Plot --------------------------------------------------------------------

vwc_plot <- rx_tomst_23_clean |>
  mutate(
    date = as.Date(date_time),
    treatment_site_temp = paste(site, treat_warming, sep = "_")
  ) |>
  ggplot(
    aes(
      x = date,
      y = VWC,
      colour = treatment_site_temp,
      group = interaction(unique_plot_ID)
    )
  ) +
  geom_line(alpha = 0.6, linewidth = 0.3) +
  facet_wrap(~ treat_competition) +
  labs(
    x = NULL,
    y = "Volumetric water content (VWC)",
    colour = "Treatment"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

vwc_plot

# Monthly mean VWC per plot -----------------------------------------------

vwc_monthly <- rx_tomst_23_clean |>
  mutate(
    date = as.Date(date_time),
    month = floor_date(date, unit = "month"),
    treatment_site_temp = paste(site, treat_warming, sep = "_")
  ) |>
  filter(
    added_focals == "wf",
    date >= as.Date("2023-04-20"),
    date <= as.Date("2023-09-15")
  ) |>
  group_by(
    unique_plot_ID, month, site, treat_warming,
    treatment_site_temp, treat_competition
  ) |>
  summarise(
    VWC = mean(VWC, na.rm = TRUE),
    .groups = "drop"
  ) |>
  group_by(month, treatment_site_temp, treat_competition) |>
  summarise(
    VWC = mean(VWC, na.rm = TRUE),
    .groups = "drop"
  )
# Plot --------------------------------------------------------------------

vwc_monthly_plot <- ggplot(
  vwc_monthly,
  aes(
    x = month,
    y = VWC,
    colour = treatment_site_temp,
    group = treatment_site_temp
  )
) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2) +
  facet_wrap(~ treat_competition) +
  scale_x_date(date_labels = "%b", date_breaks = "1 month") +
  labs(
    x = NULL,
    y = "Mean VWC",
    colour = "Treatment"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

vwc_monthly_plot


###################################
# Monthly mean VWC --------------------------------------------------------

vwc_monthly <- rx_tomst_23_clean |>
  mutate(
    date = as.Date(date_time),
    month = floor_date(date, unit = "month"),
    treatment_site_temp = paste(site, treat_warming, sep = "_"),
    treatment_site_temp = recode(
      treatment_site_temp,
      "hi_ambi" = "high ambient",
      "hi_warm" = "high warmed",
      "lo_ambi" = "low ambient"
    )
  ) |>
  filter(
    added_focals == "wf",
    date >= as.Date("2023-04-20"),
    date <= as.Date("2023-09-15")
  ) |>
  group_by(
    unique_plot_ID, month, treatment_site_temp, treat_competition
  ) |>
  summarise(
    VWC = mean(VWC, na.rm = TRUE),
    .groups = "drop"
  ) |>
  group_by(month, treatment_site_temp, treat_competition) |>
  summarise(
    VWC = mean(VWC, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(
    treatment_site_temp_comp = paste(
      treatment_site_temp,
      recode(treat_competition, "vege" = "with", "bare" = "without")
    )
  )

# Colours -----------------------------------------------------------------

define_colors <- c(
  "high ambient with" = "turquoise4",
  "high ambient without" = lighten("turquoise4", 0.7),
  "high warmed with" = "darkred",
  "high warmed without" = lighten("darkred", 0.7),
  "low ambient with" = "grey34",
  "low ambient without" = lighten("grey34", 0.7)
)

# Plot --------------------------------------------------------------------

vwc_monthly_plot <- ggplot(
  vwc_monthly,
  aes(
    x = month,
    y = VWC,
    colour = treatment_site_temp_comp,
    group = treatment_site_temp_comp
  )
) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2) +
  scale_colour_manual(values = define_colors) +
  scale_x_date(date_labels = "%b", date_breaks = "1 month") +
  labs(
    x = NULL,
    y = "Mean VWC",
    colour = "Treatment"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

vwc_monthly_plot

# ggsave(filename = "Output/Temperature/Figures_for_manuscript/Soil_moisture_NOR.png", 
#       plot = vwc_monthly_plot, 
#       width = 15, height = 11, units = "cm", dpi = 600)


# VWC per plot and month ---------------------------------------------------

vwc_violin <- rx_tomst_23_clean |>
  mutate(
    date = as.Date(date_time),
    month = floor_date(date, unit = "month"),
    treatment_site_temp = paste(site, treat_warming, sep = "_"),
    treatment_site_temp = recode(
      treatment_site_temp,
      "hi_ambi" = "high ambient",
      "hi_warm" = "high warmed",
      "lo_ambi" = "low ambient"
    )
  ) |>
  filter(
    added_focals == "wf",
    date >= as.Date("2023-04-20"),
    date <= as.Date("2023-09-15")
  ) |>
  group_by(
    unique_plot_ID, month, treatment_site_temp, treat_competition
  ) |>
  summarise(
    VWC = mean(VWC, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(
    treatment_site_temp_comp = paste(
      treatment_site_temp,
      recode(treat_competition, "vege" = "with", "bare" = "without")
    )
  )  |>
  mutate(
    month_label = factor(
      format(month, "%b"),
      levels = c("Apr", "May", "Jun", "Jul", "Aug", "Sep")
    )
  ) |>
  mutate(
    treatment_site_temp_comp = paste(
      treatment_site_temp,
      recode(treat_competition, "vege" = "with", "bare" = "without")
    )
  )

# Violin plot -------------------------------------------------------------
vwc_violin_plot <- ggplot(
  vwc_violin,
  aes(
    x = month_label,
    y = VWC,
    fill = treatment_site_temp_comp,
    group = interaction(month_label, treatment_site_temp_comp)
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.7,
    width = 1.2,
    colour = NA,
    position = position_dodge(width = 0.8)
  ) +
  geom_boxplot(
    width = 0.12,
    linewidth = 0.2,
    colour = "black",
    outlier.shape = NA,
    position = position_dodge(width = 0.8),
    show.legend = FALSE
  ) +
  facet_wrap(
    ~ treat_competition,
    labeller = as_labeller(c(
      "bare" = "Without biotic interactions",
      "vege" = "With biotic interactions"
    ))
  ) +
  scale_fill_manual(values = define_colors) +
  labs(
    x = NULL,
    y = "Mean VWC",
    fill = "Treatment"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")
vwc_violin_plot 

# ggsave(filename = "Output/Temperature/Figures_for_manuscript/Soil_moisture_violin_NOR.png", 
#       plot = vwc_violin_plot, 
#       width = 17, height = 12, units = "cm", dpi = 600)





####################################################

# Monthly mean VWC --------------------------------------------------------

vwc_monthly_che <- env_che_22 |>
  mutate(
    date = as.Date(date_time),
    month = floor_date(date, unit = "month"),
    treatment_site_temp = paste(site, treat_warming, sep = "_"),
    treatment_site_temp = recode(
      treatment_site_temp,
      "hi_ambi" = "high ambient",
      "hi_warm" = "high warmed",
      "lo_ambi" = "low ambient"
    )
  ) |>
  filter(
    added_focals == "wf",
    date >= as.Date("2022-04-20"),
    date <= as.Date("2022-09-15")
  ) |>
  group_by(
    unique_plot_ID, month, treatment_site_temp, treat_competition
  ) |>
  summarise(
    VWC = mean(VWC, na.rm = TRUE),
    .groups = "drop"
  ) |>
  group_by(month, treatment_site_temp, treat_competition) |>
  summarise(
    VWC = mean(VWC, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(
    treatment_site_temp_comp = paste(
      treatment_site_temp,
      recode(treat_competition, "vege" = "with", "bare" = "without")
    )
  )


# Plot --------------------------------------------------------------------

vwc_monthly_plot_che <- ggplot(
  vwc_monthly_che,
  aes(
    x = month,
    y = VWC,
    colour = treatment_site_temp_comp,
    group = treatment_site_temp_comp
  )
) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2) +
  scale_colour_manual(values = define_colors) +
  scale_x_date(date_labels = "%b", date_breaks = "1 month") +
  labs(
    x = NULL,
    y = "Mean VWC",
    colour = "Treatment"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

vwc_monthly_plot_che


# VWC per plot and month ---------------------------------------------------

vwc_violin_che <- env_che_22 |>
  mutate(
    date = as.Date(date_time),
    month = floor_date(date, unit = "month"),
    treatment_site_temp = paste(site, treat_warming, sep = "_"),
    treatment_site_temp = recode(
      treatment_site_temp,
      "hi_ambi" = "high ambient",
      "hi_warm" = "high warmed",
      "lo_ambi" = "low ambient"
    )
  ) |>
  filter(
    added_focals == "wf",
    date >= as.Date("2022-04-20"),
    date <= as.Date("2022-09-15")
  ) |>
  group_by(
    unique_plot_ID, month, treatment_site_temp, treat_competition
  ) |>
  summarise(
    VWC = mean(VWC, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(
    treatment_site_temp_comp = paste(
      treatment_site_temp,
      recode(treat_competition, "vege" = "with", "bare" = "without")
    )
  )  |>
  mutate(
    month_label = factor(
      format(month, "%b"),
      levels = c("Apr", "May", "Jun", "Jul", "Aug", "Sep")
    )
  ) |>
  mutate(
    treatment_site_temp_comp = paste(
      treatment_site_temp,
      recode(treat_competition, "vege" = "with", "bare" = "without")
    )
  )

# Violin plot -------------------------------------------------------------
vwc_violin_plot_che <- ggplot(
  vwc_violin_che,
  aes(
    x = month_label,
    y = VWC,
    fill = treatment_site_temp_comp,
    group = interaction(month_label, treatment_site_temp_comp)
  )
) +
  geom_violin(
    aes(group = interaction(month_label, treatment_site_temp_comp)),
    trim = FALSE,
    alpha = 0.7,
    width = 0.9,
    colour = NA,
    position = position_dodge(width = 0.9),
    drop = FALSE
  ) +
  geom_boxplot(
    aes(group = interaction(month_label, treatment_site_temp_comp)),
    width = 0.15,
    linewidth = 0.2,
    colour = "black",
    outlier.shape = NA,
    position = position_dodge(width = 0.9),
    show.legend = FALSE
  ) +
  geom_point(
    position = position_dodge(width = 1),
    size = 1.2,
    colour = "black",
    alpha = 0.6
  )+
  facet_wrap(
    ~ treat_competition,
    labeller = as_labeller(c(
      "bare" = "Without biotic interactions",
      "vege" = "With biotic interactions"
    ))
  ) +
  scale_fill_manual(values = define_colors) +
  labs(
    x = NULL,
    y = "Mean VWC",
    fill = "Treatment"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")
vwc_violin_plot_che

# ggsave(filename = "Output/Temperature/Figures_for_manuscript/Soil_moisture_violin_NOR.png", 
#       plot = vwc_violin_plot, 
#       width = 17, height = 12, units = "cm", dpi = 600)





# VWC NOR and CHE ---------------------------------------------------------

vwc_plot_combined <- ggplot(
  vwc_violin_combined,
  aes(
    x = month_label,
    y = VWC,
    colour = treatment_site_temp_comp
  )
) +
  geom_boxplot(
    aes(group = interaction(month_label, treatment_site_temp_comp),
                            fill = treatment_site_temp_comp),
    width = 0.5,
    alpha = 0.6,
    outlier.shape = NA,
    linewidth = 0.3,
    position = position_dodge(width = 0.7),
    show.legend = F
  )+
  geom_point(
    position = position_jitterdodge(
      jitter.width = 0.5,
      dodge.width = 0.7
    ),
    alpha = 0.22,
    size = 1.8
  ) +
  facet_grid(
    region ~ treat_competition,
    labeller = labeller(
      treat_competition = c(
        "bare" = "Without biotic interactions",
        "vege" = "With biotic interactions"
      )
    )
  ) +
  scale_colour_manual(values = define_colors) +
  scale_fill_manual(values = define_colors)+
  labs(
    x = NULL,
    y = "Monthly mean soil water content (VWC)",
    colour = "Treatment"
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "bottom"
  )

vwc_plot_combined

# ggsave(filename = "Output/Temperature/Figures_for_manuscript/Soil_moisture_NOR_CHE.png", 
#       plot = vwc_plot_combined, 
#       width = 20, height = 15, units = "cm", dpi = 600)





# VWC deltas: Norway and Switzerland ---------------------------------------
# 1. Calculate monthly mean VWC: Norway ------------------------------------

vwc_monthly_nor <- rx_tomst_23_clean |>
  mutate(
    date = as.Date(date_time),
    month = format(date, "%b")
  ) |>
  filter(
    added_focals == "wf",
    date >= as.Date("2023-04-20"),
    date <= as.Date("2023-09-15")
  ) |>
  group_by(month, site, treat_warming, treat_competition) |>
  summarise(
    VWC = mean(VWC, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(region = "Norway")


# 2. Calculate monthly mean VWC: Switzerland -------------------------------

vwc_monthly_che <- env_che_22 |>
  mutate(
    month = format(date, "%b")
  ) |>
  filter(
    added_focals == "wf",
    date >= as.Date("2022-04-20"),
    date <= as.Date("2022-09-15")
  ) |>
  group_by(month, site, treat_warming, treat_competition) |>
  summarise(
    VWC = mean(VWC, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(region = "Switzerland")


# 3. Combine Norway and Switzerland ---------------------------------------

vwc_monthly_combined <- bind_rows(
  vwc_monthly_nor,
  vwc_monthly_che
) |>
  mutate(
    month = factor(
      month,
      levels = c("Apr", "May", "Jun", "Jul", "Aug", "Sep")
    ),
    region = factor(
      region,
      levels = c("Norway", "Switzerland")
    )
  )
# 4. High - low: ambient only ---------------------------------------------

vwc_delta_hl <- vwc_monthly_combined |>
  filter(treat_warming == "ambi") |>
  select(month, region, treat_competition, site, VWC) |>
  pivot_wider(
    names_from = site,
    values_from = VWC
  ) |>
  mutate(
    delta = hi - lo,
    delta_type = "high - low"
  ) |>
  filter(!is.na(delta))


# 5. Warmed - ambient: high site ------------------------------------------

vwc_delta_wa <- vwc_monthly_combined |>
  filter(site == "hi") |>
  select(month, region, treat_competition, treat_warming, VWC) |>
  pivot_wider(
    names_from = treat_warming,
    values_from = VWC
  ) |>
  mutate(
    delta = warm - ambi,
    delta_type = "warmed - ambient"
  ) |>
  filter(!is.na(delta))


# 6. Combine both delta datasets ------------------------------------------

vwc_delta_combined <- bind_rows(
  vwc_delta_hl,
  vwc_delta_wa
) |>
  mutate(
    delta_type = factor(
      delta_type,
      levels = c("high - low", "warmed - ambient")
    ),
    treat_competition = factor(
      treat_competition,
      levels = c("vege", "bare"),
      labels = c("with vegetation", "without vegetation")
    )
  )


# 7. Plot ------------------------------------------------------------------

delta_vwc <- ggplot(
  vwc_delta_combined,
  aes(
    x = treat_competition,
    y = delta,
    fill = treat_competition
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.6,
    colour = NA
  ) +
  geom_boxplot(
    width = 0.12,
    alpha = 0.4,
    outlier.shape = NA,
    linewidth = 0.2
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey66"
  ) +
  facet_grid(
    region ~ delta_type
  ) +
  scale_fill_manual(
    values = c(
      "with vegetation" = "#528B8B",
      "without vegetation" = "#CD950C"
    )
  ) +
  labs(
    x = NULL,
    y = expression(Delta*" VWC"),
    fill = "Biotic interactions"
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "bottom"
  )

delta_vwc
# 7. Plot ------------------------------------------------------------------

delta_vwc <- ggplot(
  vwc_delta_combined,
  aes(
    x = month,
    y = delta,
    fill = treat_competition
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey66"
  ) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  facet_grid(
    region ~ delta_type
  ) +
  scale_fill_manual(
    values = c(
      "with vegetation" = "#528B8B",
      "without vegetation" = "#CD950C"
    )
  ) +
  labs(
    x = NULL,
    y = expression(Delta*" VWC"),
    fill = "Biotic interactions"
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "bottom"
  )

delta_vwc

# 8. Save figure -----------------------------------------------------------

# ggsave(
#   filename = "Output/Temperature/Figures_for_manuscript/Delta_VWC_NOR_CHE.png",
#   plot = delta_vwc,
#   width = 18,
#   height = 13,
#   units = "cm",
#   dpi = 600
# )


# Monthly temperature deltas: Norway and Switzerland ----------------------

# High - low: ambient only -----------------------------------------------

tms_delta_hl_monthly <- tms_combined |>
  filter(treat_warming == "ambi") |>
  select(date, region, treat_competition, sensor, site, temperature) |>
  pivot_wider(
    names_from = site,
    values_from = temperature
  ) |>
  mutate(
    delta = hi - lo,
    delta_type = "high - low"
  )


# Warmed - ambient: high site ---------------------------------------------

tms_delta_wa_monthly <- tms_combined |>
  filter(site == "hi") |>
  select(date, region, treat_competition, sensor,
         treat_warming, temperature) |>
  pivot_wider(
    names_from = treat_warming,
    values_from = temperature
  ) |>
  mutate(
    delta = warm - ambi,
    delta_type = "warmed - ambient"
  )


# Combine daily deltas ----------------------------------------------------

tms_delta_monthly <- bind_rows(
  tms_delta_hl_monthly,
  tms_delta_wa_monthly
) |>
  mutate(
    month = floor_date(date, unit = "month"),
    delta_type = factor(
      delta_type,
      levels = c("high - low", "warmed - ambient")
    )
  ) |>
  group_by(
    month, region, treat_competition, sensor, delta_type
  ) |>
  summarise(
    delta = mean(delta, na.rm = TRUE),
    .groups = "drop"
  )

tms_delta_monthly <- tms_delta_monthly |>
  mutate(
    month = factor(
      format(month, "%b"),
      levels = c("Apr", "May", "Jun", "Jul", "Aug", "Sep")
    )
  )

# Plot --------------------------------------------------------------------

delta_tms_monthly <- ggplot(
  tms_delta_monthly,
  aes(
    x = month,
    y = delta,
    fill = treat_competition
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey66"
  ) +
  geom_col(
    position = position_dodge(width = 0.5),
    width = 0.45
  ) +
  facet_grid(
    region + sensor ~ delta_type,
    scales = "free_y",
    labeller = labeller(
      sensor = c(
        "soil" = "Soil",
        "surface" = "Surface",
        "air" = "Air"
      )
    )
  ) +
  scale_x_discrete(
    drop = TRUE,
    expand = expansion(add = 0.1)
  ) +
  scale_fill_manual(
    values = c(
      "with" = "#528B8B",
      "without" = "#CD950C"
    )
  ) +
  labs(
    x = NULL,
    y = expression(Delta*" Temperature (°C)"),
    fill = "Biotic interactions"
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "bottom",
    strip.placement = "outside",
    strip.background = element_rect(fill = "grey90")
  )

delta_tms_monthly

# ggsave(filename = "Output/Temperature/Figures_for_manuscript/Temperature_delta_S_S_A_month_NOR_CHE.png", 
#       plot = delta_tms_monthly, 
#       width = 23, height = 20, units = "cm", dpi = 600)



delta_tms_monthly2 <- ggplot(
  tms_delta_monthly,
  aes(
    x = month,
    y = delta,
    colour = sensor,
    group = interaction(sensor, treat_competition),
    linetype = treat_competition
  )
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey66") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  facet_grid(region ~ delta_type) +
  scale_colour_manual(
    values = c(
      "soil" = "#528B8B",
      "surface" = "#CD950C",
      "air" = "#3977A8"
    ),
    labels = c("Soil", "Surface", "Air")
  ) +
  scale_linetype_manual(
    values = c("with" = "solid", "without" = "dashed")
  ) +
  scale_x_discrete(drop = TRUE) +
  labs(
    x = NULL,
    y = expression(Delta*" Temperature (°C)"),
    colour = "Sensor",
    linetype = "Biotic interactions"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")
delta_tms_monthly2












