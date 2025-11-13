library(tidyverse)
library(readxl)
library(writexl)
library(gtsummary)
library(gt)
library(gtExtras)
library(stringr)
library(lubridate)
library(dplyr)


hpiv2 <- read_excel("GitHub/HPIV2/data/PF2_UoN_NL_metadata.xlsx")

######## Adding AGE Categories ########################

hpiv2 <- hpiv2 %>%
  mutate(
    age_categories = case_when(
      str_detect(Age, regex("m", ignore_case = TRUE)) ~ "<1",
      Age == "<1" ~ "<1",
      suppressWarnings(as.numeric(Age)) <= 4 ~ "1-4",
      suppressWarnings(as.numeric(Age)) <= 9 ~ "5-9",
      suppressWarnings(as.numeric(Age)) <= 14 ~ "10-14",
      suppressWarnings(as.numeric(Age)) <= 24 ~ "15-24",
      suppressWarnings(as.numeric(Age)) <= 44 ~ "25-44",
      suppressWarnings(as.numeric(Age)) <= 65 ~ "45–65",
      suppressWarnings(as.numeric(Age)) > 65 ~ ">65",
      TRUE ~ NA_character_
    ),
    date = as.Date(date),
    year = year(date),
    G = case_when(
      str_detect(G, regex("^m", ignore_case = TRUE)) ~ "Male",
      str_detect(G, regex("^f", ignore_case = TRUE)) ~ "Female",
      TRUE ~ "Unknown"
    )
  ) %>%
  relocate(age_categories, .after = Age)




# 1. Total, Male, Female per country
summary_sex <- hpiv2 %>%
  group_by(country) %>%
  summarise(
    Total = n(),
    Male = sum(G == "Male", na.rm = TRUE),
    Female = sum(G == "Female", na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_longer(-country, names_to = "Variable", values_to = "Count")

# 2. Age category counts per country
summary_age <- hpiv2 %>%
  group_by(country, age_categories) %>%
  summarise(Count = n(), .groups = "drop") %>%
  rename(Variable = age_categories)

# 3. Year counts per country
summary_year <- hpiv2 %>%
  group_by(country, year) %>%
  summarise(Count = n(), .groups = "drop") %>%
  rename(Variable = year)

# Combine all summaries
summary_sex <- summary_sex %>% mutate(Variable = as.character(Variable))
summary_age <- summary_age %>% mutate(Variable = as.character(Variable))
summary_year <- summary_year %>% mutate(Variable = as.character(Variable))

table1_long <- bind_rows(summary_sex, summary_age, summary_year)


# Pivot so countries are columns
table1 <- table1_long %>%
  pivot_wider(names_from = country, values_from = Count, values_fill = 0)

# Display with gt
table1 %>%
  gt() %>%
  tab_header(
    title = "Table 1: HPIV2 Summary by Country",
    subtitle = "Counts by sex, age categories, and years"
  )

  
# 
# ########## Year counts ##################
# 
# year_summary <- hpiv2 %>%
#   group_by(country, year) %>%
#   summarise(count = n(), .groups = "drop")%>%
#   rename(Variable = year)
# 
# ########## Age counts ##################
# 
# age_summary <- hpiv2 %>%
#   group_by(country, age_categories) %>%
#   summarise(count = n(), .groups = "drop")%>%
#   rename(Variable = age_categories)
# 
# ########## Sex counts ##################
# 
# 
# summary_sex <- hpiv2 %>%
#   group_by(country) %>%
#   summarise(
#     Total = n(),
#     Male = sum(G == "Male", na.rm = TRUE),
#     Female = sum(G == "Female", na.rm = TRUE),
#     .groups = "drop"
#   ) %>%
#   pivot_longer(-country, names_to = "Variable", values_to = "Count")
# 
# 
# 
# table1_long <- bind_rows(summary_sex, age_summary, year_summary)
# table1 <- table1_long %>%
#   pivot_wider(names_from = country, values_from = Count, values_fill = 0)
# 
# 
# ######## Summary ########################
# 
# hpiv2_summary <- hpiv2 %>%
#   group_by(country) %>%
#   summarise(
#     total = n(),
#     male = sum(G == "Male", na.rm = TRUE),
#     female = sum(G == "Female", na.rm = TRUE),
#     date_range = paste0(
#       format(min(date, na.rm = TRUE), "%Y-%m-%d"), " – ",
#       format(max(date, na.rm = TRUE), "%Y-%m-%d")
#     ),
#     `<1` = sum(age_categories == "<1", na.rm = TRUE),
#     `1-4` = sum(age_categories == "1-4", na.rm = TRUE),
#     `5-9` = sum(age_categories == "5-9", na.rm = TRUE),
#     `10-14` = sum(age_categories == "10-14", na.rm = TRUE),
#     `15-24` = sum(age_categories == "15-24", na.rm = TRUE),
#     `25-44` = sum(age_categories == "25-44", na.rm = TRUE),
#     `45–65` = sum(age_categories == "45–65", na.rm = TRUE),
#     `>65` = sum(age_categories == ">65", na.rm = TRUE)
#   )
# 
#   
# 
# 
# 
# 
# ########## Table #######################################
# 
# hpiv2_summary %>%
#   gt() %>%
#   tbl_summary(by = country)
# 
