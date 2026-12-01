#Stats test for relationship between clade and age
library(ggthemes)
library(scales)
library(tidyverse)
library(readxl)
library(dplyr)
library(rlang)
library(writexl)
library(stats)
library(rcompanion)


clade_age <- read_tsv("nextstrain_HPIV2_hemagglutinin-neuraminidase_metadata.tsv", show_col_types = FALSE)

clean <- clade_age %>%
  select(strain, age_category,clade_membership) %>%
  filter(!is.na(age_category))


summ_clade <- clean %>%
  group_by(clade_membership)%>%
  count(clade_membership)

summ_clade <- clean %>%
  group_by(clade_membership)%>%
  count(clade_membership)

summ_age <- clean %>%
  group_by(age_category)%>%
  count(age_category)

clean <- clean %>%
  mutate(
    new_age = case_when(
      age_category %in% c("<1", "1-4")               ~ "0-4",
      age_category %in% c("5-9", "10-14")            ~ "5-14",
      age_category %in% c("15-24", "25-44","45-65") ~ "15-65",
      age_category %in% c(">65")            ~ ">65",
      TRUE ~ NA_character_
    ),
    new_age = factor(new_age,
                     levels = c("0-4", "5-14", "15-65", ">65"),
                     ordered = TRUE)
  )

main_clades <- clean  %>% #filtering clades with low sample numbers
filter(clade_membership != "1")%>%
  filter(clade_membership != "1-3")%>%
  filter(clade_membership != "2")%>%
  filter(clade_membership != "2-2")%>%
  filter(clade_membership != "2-3")%>%
  filter(clade_membership != "2-6")

main_clades %>%
  count(new_age)

tab = table(main_clades$clade_membership,main_clades$new_age)
tab


CHI = chisq.test(tab)
CHI

cramerV(tab, bias.correct = TRUE, ci = TRUE, R = 10000)
