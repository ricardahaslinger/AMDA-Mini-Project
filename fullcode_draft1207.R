# ------------------------------------------------------------------------------
#   Applied Methods of Demographic Analysis           --------------------------
#   Mini-Project                                      --------------------------
#   By Karla Rusu-Schönberger and Ricarda Haslinger   --------------------------
# ------------------------------------------------------------------------------

## load packages

library(eurostat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(janitor)
library(stringr)
library(agesched)
library(fixest)
library(modelsummary)

# -------------------------------
# Countries (Eastern Europe)
# -------------------------------

countries <- c("PL","RO","BG","CZ","HU") 
# focus on countries with sufficient regional coverage and sizable migration 
# flows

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

dat_raw <- get_eurostat("demo_r_d2jan", time_format = "num")

pop_reg <- dat_raw %>%
  filter(sex == "F", age != "TOTAL") %>%
  mutate(
    age_num = as.numeric(sub("Y", "", age)),
    age_group = case_when(
      age_num >= 15 & age_num <= 19 ~ "Y15-19",
      age_num >= 20 & age_num <= 24 ~ "Y20-24",
      age_num >= 25 & age_num <= 29 ~ "Y25-29",
      age_num >= 30 & age_num <= 34 ~ "Y30-34",
      age_num >= 35 & age_num <= 39 ~ "Y35-39",
      age_num >= 40 & age_num <= 44 ~ "Y40-44",
      age_num >= 45 & age_num <= 49 ~ "Y45-49",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(age_group)) %>%
  # aggregate single-year ages into 5-year groups
  group_by(freq, unit, sex, geo, TIME_PERIOD, age_group) %>%
  summarise(pop = sum(values), .groups = "drop") %>%
  # keep only NUTS regions
  keep_geo() %>%
  rename(
    age = age_group
  ) %>%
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
# raw births by mother's single-year age; will aggregate to 5-year bins to match 
# exposure

births_reg <- births_raw |>
  filter(
    substr(geo,1,2) %in% countries,
    age %in% paste0("Y", 15:49)
  ) |>
  rename(births = values) |>
  clean_names()
# limit to our countries, keep maternal ages 15-49 to be consistent

unique(births_reg$geo)
head(births_reg)

# -------------------------------
# 3. Deaths (female, age-specific)
# -------------------------------

dat_raw <- get_eurostat("demo_r_magec", time_format = "num")

deaths_reg <- dat_raw %>%
  filter(sex == "F", age != "TOTAL") %>%
  mutate(
    age_num = as.numeric(sub("Y", "", age)),
    age_group = case_when(
      age_num >= 15 & age_num <= 19 ~ "Y15-19",
      age_num >= 20 & age_num <= 24 ~ "Y20-24",
      age_num >= 25 & age_num <= 29 ~ "Y25-29",
      age_num >= 30 & age_num <= 34 ~ "Y30-34",
      age_num >= 35 & age_num <= 39 ~ "Y35-39",
      age_num >= 40 & age_num <= 44 ~ "Y40-44",
      age_num >= 45 & age_num <= 49 ~ "Y45-49",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(age_group)) %>%
  # aggregate single-year ages into 5-year groups
  group_by(freq, unit, sex, geo, TIME_PERIOD, age_group) %>%
  summarise(deaths = sum(values), .groups = "drop") %>%
  # keep only NUTS regions
  keep_geo() %>%
  rename(
    age = age_group
  ) %>%
  clean_names()

head(deaths_reg)

# reason for 1990-2024 time span
cat("Population years:", range(pop_reg$time_period), "\n") # 2014 2025 
cat("Birth years:", range(births_reg$time_period), "\n") # 1990 2024 
cat("Death years:", range(deaths_reg$time_period), "\n") # 2013 2024 

# -------------------------------
# 4. Unify to only nuts2 values and add country names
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

# remove 2025 as data still incomplete in that year and not available everywhere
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
# all numbers drop from 1990 to 2005, then increase until 2020 then drop again
# Poland has no data fro some regions from 2014-2016 and Romania has no data 
# until 1996
# values stay between mostly between 1.0 and 2.0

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
  labs(title = "Mean age at childbearing by region (thin) and country average 
       (bold)", 
       x = "", y = "Years", color = "Country") +
  theme_minimal()
# all rather rise consistently from 1990 country means 24-27 to 2024 country 
# means 28-31

# see within‑country spread for tfr
ggplot(tfr_panel, aes(time_period, TFR, group = geo)) +
  geom_line(alpha = 0.8, color = "mediumpurple") +
  facet_wrap(~ country, scales = "free_y") +
  theme_minimal() +
  labs(title = "TFR by region, faceted by country", x = "", y = "TFR")
# interpretation: within-country facets reveal regional heterogeneity without 
#                 cross-country scale issues
# clear differences across countries, tho all begin by dropping and end with 
# dropping again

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
# pretty stable between 30 (in 2024) and 60 (in 1990), 1990-2003 decrease, then 
# slight uptake and rather constant over2010s, fall after 2020

# -------------------------------
# 8b. Standardized GFR (fixed age composition)
# -------------------------------

# lecture idea:
# compare composition-sensitive gfr with a standardized fertility measure
# using fixed female age weights across regions/years

std_weights <- fert |>
  group_by(country, age) |>
  summarise(exposure = sum(exposure, na.rm = TRUE), .groups = "drop") |>
  group_by(country) |>
  mutate(ws = exposure / sum(exposure, na.rm = TRUE)) |>
  select(country, age, ws)

sgfr_panel <- fert |>
  left_join(std_weights, by = c("country","age")) |>
  group_by(geo, country, time_period) |>
  summarise(
    sGFR = 1000 * sum(ws * asfr, na.rm = TRUE),
    .groups = "drop"
  )

# compare raw gfr vs standardized gfr
gfr_compare <- gfr_panel |>
  left_join(
    sgfr_panel,
    by = c("geo","country","time_period")
  )

# descriptive summary table
summary_table <- gfr_compare |>
  left_join(
    tfr_panel,
    by = c("geo","country","time_period")
  ) |>
  group_by(country) |>
  summarise(
    regions = n_distinct(geo),
    mean_TFR = mean(TFR, na.rm=TRUE),
    mean_GFR = mean(GFR, na.rm=TRUE),
    mean_sGFR = mean(sGFR, na.rm=TRUE)
  )

ggplot(gfr_compare, aes(time_period)) +
  geom_line(aes(y = GFR, group = geo), 
            alpha = 0.4, color = "mediumpurple") +
  geom_line(aes(y = sGFR, group = geo, color = country),
            alpha = 0.4) +
  facet_wrap(~ country, scales = "free_y") +
  labs(
    title = "Observed GFR vs standardized GFR",
    subtitle = "Standardized GFR uses fixed female age weights",
    x = "",
    y = "Births per 1,000 women"
  ) +
  theme_minimal()
# interpretation:
# differences between gfr and sgfr indicate the role of changing age composition
# there are differences especially in later years, especially in hungary and 
# bulgaria and middle years czechia

# -------------------------------
# 8c. Kitagawa decomposition of GFR
# -------------------------------

# lecture idea:
# decompose fertility change into:
# 1. age composition effect
# 2. fertility rate effect

# baseline = first observed year per region

decomp_base <- fert |>
  group_by(geo) |>
  slice_min(order_by = time_period,
            n = 1,
            with_ties = FALSE) |>
  mutate(
    w_base = exposure / sum(exposure, na.rm = TRUE),
    r_base = asfr
  ) |>
  select(geo, age, w_base, r_base)

decomp_panel <- fert |>
  group_by(geo, time_period) |>
  mutate(
    w_t = exposure / sum(exposure, na.rm = TRUE),
    r_t = asfr
  ) |>
  ungroup() |>
  left_join(decomp_base,
            by = c("geo","age")) |>
  group_by(geo, country, time_period) |>
  summarise(
    comp_eff =
      1000 * sum((w_t - w_base) * r_base, na.rm = TRUE),
    rate_eff =
      1000 * sum(w_t * (r_t - r_base), na.rm = TRUE),
    dGFR = comp_eff + rate_eff, .groups = "drop"
  )

# country averages
decomp_avg <- decomp_panel |>
  group_by(country, time_period) |>
  summarise(
    comp_eff = mean(comp_eff, na.rm = TRUE),
    rate_eff = mean(rate_eff, na.rm = TRUE),
    .groups = "drop"
  )

ggplot(decomp_avg, aes(time_period)) +
  geom_line(aes(y = comp_eff, color = "Composition effect"),
            linewidth = 1.1) +
  geom_line(aes(y = rate_eff, color = "Rate effect"),
            linewidth = 1.1) +
  facet_wrap(~ country, scales = "free_y") +
  labs(
    title = "Kitagawa decomposition of fertility change",
    x = "",
    y = "Contribution to GFR change",
    color = ""
  ) +
  theme_minimal()
# interpretation:
# composition effect reflects changing female age structure;
# rate effect reflects changes in age-specific fertility behavior
# rate effect always pretty stable (mini decrease) around 0, composition effect
# always way lower (bulgaria -60 lowest, poland -20 highest) tho with some 
# upward jumps for hungary of -35 to -30 and for poland from -30 to -20 - most
# likely as new data enters because the years coincide
# only outlier Romania with composition rate stable at 0 and rate effect
# jumping up to about 6 (in 1996) and then slightly decreasing again to in 2024
# about 3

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
    x = "Net migration proxy per 1,000 women 15–49",
    y = "General fertility rate"
  ) +
  theme_minimal() +
  scale_color_brewer(palette = "Set1")
# interpretation: slope < 0, regions with stronger net out-migration tend to 
# exhibit lower fertility levels; decomposition below will clarify whether this
# operates mainly through age composition or fertility-rate changes;
# gray areas are 95% confidence intervals
# note this is only correlation, not causation; only proxies used
# all except poland are significantly declining (poland declining but not sign)

# -------------------------------
# 10. Migration and fertility decomposition
# -------------------------------

# link migration intensity to:
# 1. composition effects
# 2. fertility-rate effects

reg_data <- decomp_panel |>
  left_join(
    mig_proxy |>
      select(geo, time_period, mig_per_1000),
    by = c("geo","time_period")
  ) |>
  arrange(geo, time_period) |>
  group_by(geo) |>
  mutate(
    mig_l1 = lag(mig_per_1000, 1)
  ) |>
  ungroup() |>
  filter(!is.na(mig_l1))

# composition channel
m_comp <- feols(
  comp_eff ~ mig_l1 | geo + time_period,
  data = reg_data,
  cluster = ~ geo
)

# country fixed effects
m_comp_country <- feols(
  comp_eff ~ mig_l1 | country + time_period,
  data = reg_data,
  cluster = ~ country
)

# behavioral/rate channel
m_rate <- feols(
  rate_eff ~ mig_l1 | geo + time_period,
  data = reg_data,
  cluster = ~ geo
)

summary(m_comp)
summary(m_rate)
# interpretation:
# composition model:
# does migration reshape the age distribution of women?

# rate model:
# does migration relate to fertility behavior net of composition?

modelsummary(
  list(
    "Composition" = m_comp,
    "Rate" = m_rate,
    "Country FE" = m_comp_country
  ),
  output = "markdown"
)

ggplot(reg_data,
       aes(mig_l1, comp_eff, color = country)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(
    title = "Migration and fertility composition effects",
    x = "Lagged net migration per 1,000",
    y = "Composition effect"
  ) +
  theme_minimal()

# Upwards slope means regions with more positive net migration tend to have more 
# positive fertility composition effects. 
# Poland significantly decreases, Czechia and Hungary and Bulgaria significantly 
# increase, Romania around 0

# -------------------------------
# 11. Country fixed effects
# -------------------------------

# No FE
m0 <- feols(
  comp_eff ~ mig_l1, 
  data = reg_data)
m0
# simple correlation check

# Country FE
m1 <- feols(
  comp_eff ~ mig_l1 | country,
  data = reg_data,
  cluster = ~ country
)
m1
# control for country differences

# Country and Year FE
m2 <- feols(
  comp_eff ~ mig_l1 | country + time_period,
  data = reg_data,
  cluster = ~ country
)
m2
# remove time shocks like e.g. covid

# Region and Year FE
m3 <- feols(
  comp_eff ~ mig_l1 | geo + time_period,
  data = reg_data,
  cluster = ~ geo
)
m3

# compare
etable(m0, m1, m2, m3)

coefplot <- data.frame(
  model = c("No FE",
            "Country FE",
            "Country + Year FE",
            "Region + Year FE"),
  beta = c(
    coef(m0)["mig_l1"],
    coef(m1)["mig_l1"],
    coef(m2)["mig_l1"],
    coef(m3)["mig_l1"]
  )
)

ggplot(coefplot, aes(model, beta, group = 1)) +
  geom_point(size = 3) +
  geom_line() +
  labs(
    title = "Migration coefficient across model specifications",
    x = "",
    y = "Estimated coefficient"
  ) +
  theme_minimal()
# coefs: country + year fe > no fe > country fe > region + year fe

# -------------------------------
# 12. Robustness checks
# -------------------------------

# idea: check whether our main findings are robust to alternative specifications

# 12.1.1. Excluding Poland (as there are some missing data)

reg_data_nopl <- reg_data |>
  filter(country != "Poland")

m_comp_nopl <- feols(
  comp_eff ~ mig_l1 | geo + time_period,
  data = reg_data_nopl,
  cluster = ~ geo
)

m_rate_nopl <- feols(
  rate_eff ~ mig_l1 | geo + time_period,
  data = reg_data_nopl,
  cluster = ~ geo
)

summary(m_comp_nopl)
summary(m_rate_nopl)
# interpretation:
# if estimates remain similar after excluding Poland,
# results are unlikely to be driven by missing Polish observations

# 12.1.2. Excluding Romania (as there are some missing data)

reg_data_noro <- reg_data |>
  filter(country != "Romania")

m_comp_noro <- feols(
  comp_eff ~ mig_l1 | geo + time_period,
  data = reg_data_noro,
  cluster = ~ geo
)

m_rate_noro <- feols(
  rate_eff ~ mig_l1 | geo + time_period,
  data = reg_data_noro,
  cluster = ~ geo
)

summary(m_comp_noro)
summary(m_rate_noro)
# interpretation:
# if estimates remain similar after excluding Romania,
# results are unlikely to be driven by missing Romanian observations

# 12.2. Two-year migration lag

reg_data_lag2 <- reg_data |>
  group_by(geo) |>
  mutate(
    mig_l2 = lag(mig_per_1000, 2)
  ) |>
  ungroup() |>
  filter(!is.na(mig_l2))

m_comp_lag2 <- feols(
  comp_eff ~ mig_l2 | geo + time_period,
  data = reg_data_lag2,
  cluster = ~ geo
)

m_rate_lag2 <- feols(
  rate_eff ~ mig_l2 | geo + time_period,
  data = reg_data_lag2,
  cluster = ~ geo
)

summary(m_comp_lag2)
summary(m_rate_lag2)
# interpretation:
# migration may affect fertility composition only after some delay.
# similar coefficients would suggest results are not sensitive
# to the chosen lag length.

# 12.3. Overall standardized GFR

# use one common female age distribution for all countries
# instead of country-specific age weights

overall_weights <- fert |>
  group_by(age) |>
  summarise(
    exposure = sum(exposure, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(
    ws = exposure / sum(exposure)
  ) |>
  select(age, ws)

sgfr_overall <- fert |>
  left_join(overall_weights, by = "age") |>
  group_by(geo, country, time_period) |>
  summarise(
    sGFR_overall = 1000 * sum(ws * asfr, na.rm = TRUE),
    .groups = "drop"
  )

gfr_compare_overall <- gfr_panel |>
  left_join(
    sgfr_overall,
    by = c("geo", "country", "time_period")
  )

ggplot(gfr_compare_overall,
       aes(time_period)) +
  geom_line(aes(y = GFR, group = geo),
            alpha = 0.4,
            color = "mediumpurple") +
  geom_line(aes(y = sGFR_overall,
                group = geo,
                color = country),
            alpha = 0.4) +
  facet_wrap(~country, scales = "free_y") +
  labs(
    title = "Observed GFR vs standardized GFR (overall sample weights)",
    subtitle = "Robustness check using one common age distribution",
    x = "",
    y = "Births per 1,000 women"
  ) +
  theme_minimal()
# interpretation:
# if standardized GFR remains similar when using one common
# European age distribution instead of country-specific weights,
# conclusions about the importance of age composition are robust
# least differences in poland most in bulgaria  and hungary

# 12.4. Wittgenstein country-level net migration

# use observed country-level net migration from the Wittgenstein Centre
# instead of the regional migration proxy

# load
wic_mig <- read.csv("wcde_data.csv", skip = 8)
head(wic_mig)

# clean
wic_mig <- wic_mig |>
  rename(
    country = Area,
    period = Period,
    net_mig = Net
  ) |>
  mutate(
    country = recode(
      country,
      "Czech Republic" = "Czechia"
    )
  )

# split considering only 5 year groups
wic_mig <- wic_mig |>
  separate(period,
           into = c("start", "end"),
           sep = "-",
           convert = TRUE) |>
  rowwise() |>
  mutate(
    time_period = list(start:(end - 1))
  ) |>
  unnest(time_period) |>
  mutate(
    mig_country = (net_mig * 1000) / 5 # consider mig was in 1000s
  ) |>
  select(country, time_period, mig_country)

head(wic_mig)

# attach country-level migration to regional decomposition panel
reg_data_wic <- decomp_panel |>
  left_join(
    wic_mig,
    by = c("country", "time_period")
  ) |>
  arrange(country, time_period) |>
  group_by(country) |>
  mutate(
    mig_country_l1 = lag(mig_country)
  ) |>
  ungroup() |>
  filter(!is.na(mig_country_l1))


# composition channel
m_comp_wic <- feols(
  comp_eff ~ mig_country_l1 | geo + time_period,
  data = reg_data_wic,
  cluster = ~ country
)


# rate channel
m_rate_wic <- feols(
  rate_eff ~ mig_country_l1 | geo + time_period,
  data = reg_data_wic,
  cluster = ~ country
)

summary(m_comp_wic)
summary(m_rate_wic)

# interpretation: this robustness check replaces the migration proxy with 
#                 observed country-level net migration from the Wittgenstein 
#                 Centre. Similar estimates would suggest that the main findings 
#                 do not depend on constructing migration indirectly from 
#                 regional population change.
# neither significant, tho wittgentstein closer

modelsummary(list("Proxy migration" = m_comp, 
                  "Wittgenstein migration" = m_comp_wic), output = "markdown")


ggplot(reg_data_wic,
       aes(mig_country_l1, comp_eff, color = country)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(
    title = "Composition effect vs Wittgenstein net migration",
    x = "Lagged country net migration (persons per year)",
    y = "Composition effect"
  ) +
  theme_minimal()
# all lines near flat and insignificant now 

# also directly compare numbers since results are somewhat different

mig_proxy_country <- mig_proxy |>
  group_by(country, time_period) |>
  summarise(
    proxy_mig = sum(net_mig_proxy, na.rm = TRUE),
    proxy_mig_per1000 = mean(mig_per_1000, na.rm = TRUE),
    .groups = "drop"
  )


# merge
mig_compare <- mig_proxy_country |>
  left_join(
    wic_mig,
    by = c("country", "time_period")
  )


# look at absolute differences
mig_compare <- mig_compare |>
  mutate(
    difference = proxy_mig - mig_country,
    relative_difference = difference / abs(mig_country)
  )
head(mig_compare)


# compare trends
ggplot(mig_compare,
       aes(time_period)) +
  geom_line(aes(y = proxy_mig,
                color = "Regional proxy")) +
  geom_line(aes(y = mig_country,
                color = "Wittgenstein"),
            linewidth = 1.1) +
  facet_wrap(~country, scales = "free_y") +
  labs(
    title = "Comparison of migration measures",
    subtitle = "Regional population-based proxy vs Wittgenstein net migration",
    x = "",
    y = "Net migration (persons per year)"
  ) +
  theme_minimal()
# big differences, proxy is way lower
