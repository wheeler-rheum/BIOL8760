library(tidyr)
library(dplyr)
library(readr)
library(tidyverse)
library(RColorBrewer)
library(ggrepel)
library(lme4)
library(lmerTest) 
library(broom.mixed)

# Import proteomic data
Wheeler_PR_00_23_added_data_exported_Extended_NPX_values_2026_06_11 <- read_delim("/slowdata/data/rheumatology/mtx_predictors/proteomics/Wheeler_PR-00-23_added_data_exported_Extended_NPX_values_2026-06-11.csv", delim = ";", escape_double = FALSE, trim_ws = TRUE)
View(Wheeler_PR_00_23_added_data_exported_Extended_NPX_values_2026_06_11)
proteomics <- Wheeler_PR_00_23_added_data_exported_Extended_NPX_values_2026_06_11

# Fix columns
proteomics <- proteomics %>%
  separate(
    col    = SampleID,
    into   = c("ID", "Timepoint"),
    sep    = "\\.",        # split on the period
    extra  = "merge",      # keep any extra periods in the second column
    remove = FALSE         # keep the original ID column
  ) %>%
  mutate(Timepoint = gsub("_", " ", Timepoint))  # "Week_16" -> "Week 16"

# Make it wide
proteomics <- proteomics %>%
  select(ID, Timepoint, Assay, NPX) %>%
  pivot_wider(
    id_cols     = c(ID, Timepoint),
    names_from  = Assay,
    values_from = NPX
  )
# Drop controls
proteomics <- proteomics %>%
  filter(!grepl("Sample", ID, ignore.case = TRUE))

# Import clinical data
mtx_predictors_patient_data <- read_csv("/fastdata/data/rheumatology/noah_predictors_project/mtx_predictors_patient_data.csv")
View(mtx_predictors_patient_data)

#### Analysis ######
proteomics <- proteomics %>% 
  mutate(across(3:1039, as.numeric))

# Drop columns with null values (the model can't handle it)
proteomics <- proteomics %>% select(where(~ sum(is.na(.)) == 0))

protein_cols <- setdiff(names(proteomics), c("ID", "Timepoint"))

# One row per individual with both timepoints
base <- proteomics %>% filter(Timepoint == "Baseline") %>% select(-Timepoint)
wk16 <- proteomics %>% filter(Timepoint == "Week 16") %>% select(-Timepoint)
paired_all <- inner_join(base, wk16, by = "ID", suffix = c("_base", "_wk16"))

results <- map_dfr(protein_cols, function(p) {
  x  <- paired_all[[paste0(p, "_base")]]
  y  <- paired_all[[paste0(p, "_wk16")]]
  ok <- complete.cases(x, y)
  tt <- t.test(y[ok], x[ok], paired = TRUE)   # Week 16 minus Baseline
  tibble(
    Assay   = p,
    n         = sum(ok),
    mean_diff = unname(tt$estimate),
    ci_low    = tt$conf.int[1],
    ci_high   = tt$conf.int[2],
    p_value   = tt$p.value
  )
}) %>%
  mutate(
    p_adj_BH   = p.adjust(p_value, method = "BH"),
    p_adj_bonf = p.adjust(p_value, method = "bonferroni")
  ) %>%
  arrange(p_adj_BH)
