library(tidyverse)

tibble(sample_number = unique(str_extract(dir("90-1003430144/00_fastq/"), "[0-9]+(?=.*\\.fastq\\.gz)"))) %>%
  write_delim("output/sample_number.txt", col_names = F)
