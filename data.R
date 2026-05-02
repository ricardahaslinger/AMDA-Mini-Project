# ------------------------------------------------------------------------------
#   Applied Methods of Demographic Analysis           --------------------------
#   Mini-Project                                      --------------------------
#   By Karla Rusu-Schönberger and Ricarda Haslinger   --------------------------
# ------------------------------------------------------------------------------

# Set-up

setwd("C:/Rici/Universität/MSc Global Demography/2. Semester/AMDA/Projekt")
nuts3 <- read.csv("demo_r_pjanind3__custom_20990397_linear.csv", header = T, 
                  sep = ",")
head(nuts3)
summary(nuts3)

nuts2 <- read.table("demo_r_pjanind2__custom_20990354_linear.csv", header = T, 
                    sep = ",")
head(nuts2)
summary(nuts2)

library(eurostat)
library(dplyr)
library(janitor)
library(stringr)

# -------------------------------
# Countries (Eastern Europe)
# -------------------------------

countries <- c("PL","RO","BG","CZ","HU") 
# only use countries where theres enough data (in my opinion)

keep_geo <- function(df) {
  df |>
    filter(
      substr(geo, 1, 2) %in% countries,
      nchar(geo) %in% c(4,5)
    )
}

# -------------------------------
# 1. POPULATION (female 15–49)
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

unique(pop_reg$geo)
head(pop_reg)

# -------------------------------
# 2. BIRTHS (single-year ages)
# -------------------------------

births_raw <- get_eurostat("demo_r_fagec", time_format = "num")

births_reg <- births_raw |>
  filter(
    substr(geo,1,2) %in% countries,
    age %in% paste0("Y", 15:49)   # IMPORTANT FIX
  ) |>
  rename(births = values) |>
  clean_names()

# safety check
if (nrow(births_reg) == 0) stop("Births still empty → check dataset coverage!")

# -------------------------------
# 3. DEATHS (female, age-specific)
# -------------------------------

deaths_reg <- get_eurostat("demo_r_magec3", time_format = "num") |>
  filter(
    sex == "F",
    substr(geo,1,2) %in% countries,
    nchar(geo) %in% c(4,5)
  ) |>
  rename(deaths = values) |>
  clean_names()

# -------------------------------
# 4. CREATE 5-YEAR AGE GROUPS
# -------------------------------

births_reg <- births_reg |>
  mutate(age_group = case_when(
    age %in% paste0("Y",15:19) ~ "15-19",
    age %in% paste0("Y",20:24) ~ "20-24",
    age %in% paste0("Y",25:29) ~ "25-29",
    age %in% paste0("Y",30:34) ~ "30-34",
    age %in% paste0("Y",35:39) ~ "35-39",
    age %in% paste0("Y",40:44) ~ "40-44",
    age %in% paste0("Y",45:49) ~ "45-49",
    TRUE ~ NA_character_
  ))

head(births_reg)
head(deaths_reg)
head(pop_reg)
