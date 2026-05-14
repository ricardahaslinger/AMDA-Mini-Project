# ------------------------------------------------------------------------------
#   Applied Methods of Demographic Analysis           --------------------------
#   Mini-Project                                      --------------------------
#   By Karla Rusu-Schönberger and Ricarda Haslinger   --------------------------
# ------------------------------------------------------------------------------

## Set-up
# quick look at two downloaded eurostat extracts (nuts3 and nuts2 indicators)
nuts3 <- read.csv("demo_r_pjanind3__custom_20990397_linear.csv", header = T, 
                  sep = ",")
head(nuts3)
summary(nuts3)

nuts2 <- read.table("demo_r_pjanind2__custom_20990354_linear.csv", header = T, 
                    sep = ",")
head(nuts2)
summary(nuts2)

## load packages

library(eurostat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(janitor)
library(stringr)

# -------------------------------
# Countries (Eastern Europe)
# -------------------------------

countries <- c("PL","RO","BG","CZ","HU") 
# focus on countries with sufficient regional coverage and sizable migration flows

# helper to keep nuts2 or nuts3 geocodes for our chosen countries
keep_geo <- function(df) {
  df |>
    filter(
      substr(geo, 1, 2) %in% countries,
      nchar(geo) %in% c(4,5)
    )
}

# -------------------------------
# 1. Population (female 15-49)
# -------------------------------

pop_reg <- get_eurostat("demo_r_pjangrp3", time_format = "num") |>
  filter(
    sex == "F",
    age %in% c("Y15-19","Y20-24","Y25-29","Y30-34",
               "Y35-39","Y40-44","Y45-49")
  ) |>
  keep_geo() |>
  rename(pop = values) |>
  clean_names()

# this is the denominator (female exposure) for asfr.
# keep five-year age groups 15-49 to align with typical fertility measurement.

unique(pop_reg$geo)
# confirm geography coverage

head(pop_reg)

# -------------------------------
# 2. Births (single-year ages)
# -------------------------------

births_raw <- get_eurostat("demo_r_fagec", time_format = "num")
# raw births by mother's single-year age; will aggregate to 5-year bins to match exposure

births_reg <- births_raw |>
  filter(
    substr(geo,1,2) %in% countries,
    age %in% paste0("Y", 15:49)
  ) |>
  rename(births = values) |>
  clean_names()
# limit to our countries, keep maternal ages 15-49 to be consistent

unique(births_reg$geo)

# -------------------------------
# 3. Deaths (female, age-specific)
# -------------------------------

deaths_reg <- get_eurostat("demo_r_magec3", time_format = "num") |>
  filter(
    sex == "F",
    age %in% c("Y15-19","Y20-24","Y25-29","Y30-34",
               "Y35-39","Y40-44","Y45-49"),
    substr(geo,1,2) %in% countries,
    nchar(geo) %in% c(4,5)
  ) |>
  rename(deaths = values) |>
  clean_names()
# idea use later to construct a simple net migration proxy at nuts2

# -------------------------------
# 4. Unify to nuts2 as nuts3 not available for births; add country names
# -------------------------------

unique(births_reg$geo)
unique(deaths_reg$geo)
unique(pop_reg$geo)

keep_nuts2 <- function(df) {
  df |>
    filter(nchar(geo) == 4,
           !grepl("X$", geo, ignore.case = TRUE))
}
# idea: keep only nuts2 and drop pseudo‑aggregates like “HUX/HUXX”.

pop_reg <- pop_reg |>
  keep_nuts2()

deaths_reg <- deaths_reg |>
  keep_nuts2()

births_reg <- births_reg |> 
  keep_nuts2()
# now births, population, and deaths should all align to nuts2 geographic level

# confirm births are now at nuts2 only
unique(births_reg$geo)

# add readable country labels for later coloring and aggregation in plots
country_labs <- c(BG = "Bulgaria", CZ = "Czechia", HU = "Hungary", 
                  PL = "Poland", RO = "Romania")

add_country <- function(df){
  df |>
    mutate(country = substr(geo, 1, 2),
           country = factor(country, levels = names(country_labs), 
                            labels = country_labs))
}

births_reg <- add_country(births_reg)
pop_reg <- add_country(pop_reg)
deaths_reg <- add_country(deaths_reg)
# all three datasets now carry “country” factor

# -------------------------------
# 5. Create 5-years age groups (for births)
# -------------------------------

# aggregate single‑year maternal ages to 5-year groups to match exposure
births_5y <- births_reg |>
  mutate(age5 = case_when(
    age %in% paste0("Y",15:19) ~ "Y15-19",
    age %in% paste0("Y",20:24) ~ "Y20-24",
    age %in% paste0("Y",25:29) ~ "Y25-29",
    age %in% paste0("Y",30:34) ~ "Y30-34",
    age %in% paste0("Y",35:39) ~ "Y35-39",
    age %in% paste0("Y",40:44) ~ "Y40-44",
    age %in% paste0("Y",45:49) ~ "Y45-49",
    TRUE ~ NA_character_
  )) |>
  filter(!is.na(age5)) |>
  group_by(geo, time_period, age5, country) |>
  summarise(births = sum(births, na.rm = TRUE), .groups = "drop")

# checck structures
head(births_reg)
head(deaths_reg)
head(pop_reg)

# -------------------------------
# 6. Mid-year exposure: average of jan 1(t) and jan 1(t+1)
# -------------------------------

pop_next <- pop_reg |>
  mutate(time_period = time_period - 1) |>
  rename(pop_next = pop)

pop_mid <- pop_reg |>
  left_join(pop_next, by = c("geo","age" = "age","time_period", "country")) |>
  mutate(exposure = ifelse(!is.na(pop_next), 0.5*(pop + pop_next), pop))
# idea: use mid-year approximation for person-years at risk
# this hopefully stabilizes asfr by approximating average population over year

ages5 <- c("Y15-19", "Y20-24", "Y25-29", "Y30-34", "Y35-39", "Y40-44", "Y45-49")

exposure_panel <- pop_mid |>
  filter(age %in% ages5) |>
  select(geo, country, time_period, age, exposure)
# get aligned exposures for the seven five-year age groups

# remove 2025 as data still incomplete in that year
exposure_panel <- exposure_panel |> 
  filter(time_period <= 2024)

# -------------------------------
# 7. Merge births and exposures: compute asfr, tfr, mac
# -------------------------------

fert <- exposure_panel |>
  left_join(births_5y |> rename(age = age5),
            by = c("geo","country","time_period","age")) |>
  mutate(births = replace_na(births, 0),
         asfr = ifelse(exposure > 0, births / exposure, 0))
# now building the complete region-year-age grid from exposure, 
#  and attach births (0 if missing), compute asfr = births / exposure

tfr_panel <- fert |>
  group_by(geo, time_period, country) |>
  summarise(TFR = sum(asfr * 5, na.rm = TRUE), .groups = "drop") # TFR from ASFR 
# note tfr equals the sum of age-specific fertility rates across five-year ages 
#  multiplied by 5, thus births per woman across the reproductive span

age_mid <- c("Y15-19" = 17.5, "Y20-24" = 22.5, "Y25-29" = 27.5, "Y30-34" = 32.5,
             "Y35-39" = 37.5, "Y40-44" = 42.5, "Y45-49" = 47.5)

mac_panel <- fert |>
  mutate(age_mid = age_mid[age]) |>
  group_by(geo, time_period, country) |>
  summarise(MAC = weighted.mean(age_mid, w = asfr, na.rm = TRUE), 
            .groups = "drop") # MAC from ASFR 
# mean age at childbearing here is asfr‑weighted mean of age midpoints

# tfr by region, colored by country, with country‑average
tfr_avg <- tfr_panel |>
  group_by(country, time_period) |>
  summarise(TFR = mean(TFR, na.rm = TRUE), .groups = "drop")

ggplot() +
  geom_line(data = tfr_panel, aes(time_period, TFR, group = geo, 
                                  color = country), alpha = 0.20) +
  geom_line(data = tfr_avg, aes(time_period, TFR, color = country), 
              linewidth = 1.2) +
  scale_color_brewer(palette = "Set1") +
  labs(title = "TFR by region (thin) and country average (bold)", x = "", 
       y = "TFR", color = "Country") +
  theme_minimal()
# interpretation: thin regional lines show within-country dispersion and time 
# trends; bold lines show country averages

# mac by region, country‑colored with country averages
mac_avg <- mac_panel |>
  group_by(country, time_period) |>
  summarise(MAC = mean(MAC, na.rm = TRUE), .groups = "drop")

ggplot() +
  geom_line(data = mac_panel, aes(time_period, MAC, group = geo, 
                                  color = country), alpha = 0.20) +
  geom_line(data = mac_avg, aes(time_period, MAC, color = country), 
              linewidth = 1.2) +
  scale_color_brewer(palette = "Set1") +
  labs(title = "Mean age at childbearing by region (thin) and country average (bold)", 
       x = "", y = "Years", color = "Country") +
  theme_minimal()

# see within‑country spread for tfr
ggplot(tfr_panel, aes(time_period, TFR, group = geo)) +
  geom_line(alpha = 0.2, color = "deeppink") +
  facet_wrap(~ country, scales = "free_y") +
  theme_minimal() +
  labs(title = "TFR by region, faceted by country", x = "", y = "TFR")
# interpretation: within-country facets reveal regional heterogeneity without 
#                 cross-country scale issues

# -------------------------------
# 8. General Fertility Rate (composition-sensitive)
# -------------------------------

# here gfr used, gfr = births per 1,000 women 15-49; 
# sensitive to age composition of women (weights = observed age shares)
gfr_panel <- fert |>
  group_by(geo, country, time_period) |>
  summarise(
    births_tot = sum(births, na.rm = TRUE),
    exposure_tot = sum(exposure, na.rm = TRUE),
    GFR = 1000 * births_tot / exposure_tot,
    .groups = "drop"
  )

gfr_avg <- gfr_panel |>
  group_by(country, time_period) |>
  summarise(GFR = mean(GFR, na.rm = TRUE), .groups = "drop")

ggplot() +
  geom_line(data = gfr_panel,
            aes(time_period, GFR, group = geo, color = country),
            alpha = 0.15) +
  geom_line(data = gfr_avg,
              aes(time_period, GFR, color = country), linewidth = 1.3) +
  scale_color_brewer(palette = "Set1") +
  labs(title = "General Fertility Rate by region and country average",
       x = "", y = "Births per 1,000 women 15–49",
       color = "Country") +
  theme_minimal()
# interpretation: composition-sensitive period fertility level (per 1,000)

# -------------------------------
# 9. Net migration proxy
# -------------------------------

reg_pop_15_49 <- pop_reg |>
  group_by(geo, country, time_period) |>
  summarise(pop_15_49 = sum(pop, na.rm = TRUE), .groups = "drop")

reg_births_tot <- births_5y |>
  group_by(geo, country, time_period) |>
  summarise(births_tot = sum(births, na.rm = TRUE), .groups = "drop")

deaths_tot <- deaths_reg |>
  group_by(geo, country, time_period) |>
  summarise(deaths_tot = sum(deaths, na.rm = TRUE), .groups = "drop")

mig_proxy <- reg_pop_15_49 |>
  arrange(geo, time_period) |>
  group_by(geo) |>
  mutate(dPop = pop_15_49 - lag(pop_15_49)) |>
  ungroup() |>
  left_join(reg_births_tot, by = c("geo","country","time_period")) |>
  left_join(deaths_tot, by = c("geo","country","time_period")) |>
  mutate(net_mig_proxy = dPop - (births_tot - deaths_tot), # pop - b + d
         mig_per_1000 = 1000 * net_mig_proxy / lag(pop_15_49))
# proxy net migration for women 15-49 per 1,000 women
# negative values suggest net out-migration

gfr_link <- gfr_panel |>
  left_join(
    mig_proxy |> 
      select(geo, time_period, mig_per_1000),
    by = c("geo", "time_period")
  ) |>
  filter(!is.na(mig_per_1000))

ggplot(gfr_link,
       aes(mig_per_1000, GFR, color = country)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm") +
  labs(
    title = "General fertility rate vs net migration proxy",
    subtitle = "Descriptive regional association",
    x = "Net migration proxy per 1,000 women 15–49",
    y = "General fertility rate"
  ) +
  theme_minimal() +
  scale_color_brewer(palette = "Set1")
# interpretation: if slope < 0, regions with more outflow tend to have more 
#                 negative composition effects, consistent with migration 
#                 shifting the age structure away from childbearing ages;
#                 gray areas are 95% confidence intervals
# note this is only correlation, not causation; only proxies used
