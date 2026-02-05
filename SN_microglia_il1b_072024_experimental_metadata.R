# Read in & clean up experimental metadata (provided by S. Nicolas)
# NB: sample #24 mistakenly labeled "CTRL", meant to be "Scramble" (30/07/24; S. Nicolas)
# NB: the variable "study" = batch number
exp_design <- read_excel("IL1bEx-Microglia info.xlsx", sheet=1) %>% clean_names() %>%
  rename("low_quantity" = "quantity_below_requirement_but_ok_to_proceed",
         "sample" = "tube",
         "rat_number" = "real_rat_number") %>%
  mutate(across(!where(is.numeric), ~tolower(.x))) %>%
  mutate(intervention = str_replace(intervention, "sed", "sedentary")) %>%
  mutate(virus = ifelse(str_detect(virus,  "ctrl"), "scramble", virus)) %>%
  mutate(low_quantity = ifelse(str_detect(low_quantity, "x"), T, F)) %>%
  mutate(low_quantity = replace_na(low_quantity, replace = F)) %>%
  mutate(sample = as.character(sample),
         rat_number = as.character(rat_number),
         study = relevel(as.factor(str_replace(study, " ", "_")), ref = "study_1"),
         virus = relevel(as.factor(str_replace(virus, "-", "")), ref = "scramble"),
         intervention = relevel(as.factor(intervention), ref = "sedentary"),
         condition = as.factor(paste0(virus, "_", intervention)),
         measured_quantity_ng_ul = as.double(measured_quantity_ng_ul)) %>%
  relocate(condition, .after = intervention) %>%
  arrange(sample)





