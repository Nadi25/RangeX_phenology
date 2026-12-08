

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

