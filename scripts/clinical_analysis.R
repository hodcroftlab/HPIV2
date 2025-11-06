library (ggplot2)
library(ggthemes)
library(scales)
library(tidyverse)
library(readxl)
library(dplyr)
library(lubridate)
library(rlang)
library(writexl)
library(janitor) 
library(gtsummary)
library(gt)
library(flextable)

hpiv2 <- read_excel("GitHub/HPIV2/data/PF2_UoN_NL_metadata.xlsx")

seq <- hpiv2 %>% 
  group_by(country) %>%
  count(G)


