source("scripts/SN_microglia_il1b_072024_DEA.R")
##=========================================================================
# Check if varPart Rdata file exists & query whether to load it
varpart_path <- list.files(path="output/R/r_data/", pattern = "varPart", full.names = T)
if (!is.null(varpart_path)) {
  if (menu(c("Yes", "No"), title=paste0("load ", varpart_path, "?")) == 1) {
    
    load(varpart_path)
    
  }
}

##=========================================================================
# Full model with technical & experimental covariates
# Separate models with/without voom weights 
full_formula <- ~(1 | study) + (1 | low_quantity) + (1 | condition)
full_varPart_noweights <- fitExtractVarPartModel(dge, full_formula, dge$targets, useWeights = F)
full_varPart_weights <- fitExtractVarPartModel(dge, full_formula, dge$targets, useWeights = T)

##=========================================================================
# Corrected model
# Create design with only technical covariates
corrected_design <- create_design_contrasts(exp_design,
                        sample_names="sample",
                        technical_covariates = c("study", "low_quantity"),
                        make_pairwise_contrasts=F)

# Regress out technical covariates before fitting
corrected_residuals <- residuals(lmFit(dge, design=corrected_design$design), dge)

# Fit model on residuals with only experimental condition
# Separate models with voom weights 
corrected_formula <- ~(1 | condition)
corrected_varPart <- fitExtractVarPartModel(corrected_residuals, corrected_formula, dge$targets)
##=========================================================================
# Extract gene-level variance explained & add in gene symbols 
varpart_models <- list(full_noweights = rownames_to_column(as.data.frame(full_varPart_noweights), "ensembl"),
                       full_weights = rownames_to_column(as.data.frame(full_varPart_weights), "ensembl"),
                       corrected = rownames_to_column(as.data.frame(corrected_varPart), "ensembl"))

varpart_models <- tibble(model = names(varpart_models),
                         data = map(model, ~as_tibble(varpart_models[[.x]]))) %>%
  nest_inner_join(data, select(as_tibble(rowData(gse)), gene_id, gene_name),
                  by = c("ensembl" = "gene_id")) %>%
  mutate(data = map(data, function(df) 
    pivot_longer(df, where(is.double), names_to = "covariate", values_to = "var_expl"))) %>%
  mutate(model = factor(model, levels = c("full_noweights", "full_weights", "corrected"))) %>%
  nest_mutate(data, covariate = factor(covariate, 
                            levels = c("Residuals", "study", "low_quantity", "condition")))

##=========================================================================
# Figures
# Variance explained plots
var_expl_plot <- unnest(varpart_models, data) %>% 
  ggplot(aes(x=covariate, y=var_expl*100, fill = covariate)) +
  geom_violin(scale="width") +
  geom_boxplot(width = 0.1, fill = "gray", color = "black", 
               outlier.size = 0.5, outlier.alpha = 0.8) +
  facet_wrap(~model, scales = "free_x") +
  scale_fill_viridis(discrete = T, option = "A", begin = 0.2, end = 0.9) +
  ylab("Variance explained (%)") +
  theme(axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 12),
        axis.title.y = element_text(size = 13))

var_expl_log_plot <- unnest(varpart_models, data) %>% 
  ggplot(aes(x=covariate, y=log10(var_expl*100), fill = covariate)) +
  geom_hline(yintercept = c(2, 1, 0), color = "black", linetype = "dashed") +
  geom_violin(scale="width") +
  geom_boxplot(width = 0.2, fill = "gray", color = "black", 
               outlier.size = 0.5, outlier.alpha = 0.8) +
  facet_wrap(~model, scales = "free_x") +
  scale_fill_viridis(discrete = T, option = "A", begin = 0.2, end = 0.9) +
  ylab(expression(Log[10]("%"~Variance~explained))) +
  theme(axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 12),
        axis.title.y = element_text(size = 13))

var_expl_comb_plot <- wrap_plots(var_expl_plot, var_expl_log_plot, guides = "collect")

##=========================================================================
# Figures
# Variance explained - selected features 
var_expl_feature_plot <- varpart_models %>% 
  unnest(data) %>%
  filter(covariate == "condition") %>%
  arrange(desc(var_expl)) %>%
  pivot_wider(names_from = "model", values_from = "var_expl") %>%
  slice_head(n=10) %>%
  pivot_longer(where(is.double), names_to = "model", values_to = "var_expl") %>%
  ggplot(aes(y = var_expl*100, 
             x = gene_name,
             fill = factor(model, levels = c("full_noweights", "full_weights", "corrected")))) +
  geom_col(position = "dodge2", color = "black") +
  facet_wrap(~covariate) +
  scale_fill_viridis(discrete = T, option = "F", begin = 0.3, end = 0.95, name = "Model") + 
  ylab("Variance explained (%)") +
  theme(axis.text.x = element_text(size = 12, hjust = 1, vjust = 1, angle = 45),
        axis.title.x = element_blank())

##=========================================================================
if (!file.exists("output/R/r_data")) {
  dir.create("output/R/r_data", recursive = T)
}
if (menu(c("Yes", "No"), title="Save varPart data to Rdata file?") == 1) {
  
  save(list=c("full_varPart_noweights", 
              "full_varPart_weights", 
              "corrected_varPart"), file=paste0("output/R/r_data/", "varPart_", Sys.Date(), ".Rdata"))
  
}
if (menu(c("Yes", "No"), title="Write figures to file?") == 1) {

  ggsave(filename = paste0("output/R/figures/var_expl_comb_plot.jpeg"),
         plot = var_expl_comb_plot,
         height = 6, width = 12, units = "in", dpi = 500)
  ggsave(filename = paste0("output/R/figures/var_expl_feature_plot.jpeg"),
         plot = var_expl_feature_plot,
         height = 5, width = 10, units = "in", dpi = 500)

}
