# Run DEA script
source("scripts/SN_microglia_il1b_072024_DEA.R")
##=========================================================================
# Figures
# Custom function for Prism-like figure formatting using ggprism library
prism_theme <- function(plt, ...) {
  
  plt <- plt &
    theme(text = element_text(family = "arial", face = "plain")) &
    theme_prism(base_fontface = "plain", base_size = 12, base_family = "Arial Unicode MS") &
    theme(legend.key.size = unit(0.3, "cm"))
  return(plt)
  
}

# Cowplot needs the cairo_pdf null device to combine unicode and regular text
set_null_device(cairo_pdf)
##=========================================================================
# Results reformatting
# HTML reformatting labels
exp_labels <- c("il1b" = "IL-1&beta;",
                "scramble" = "Scr",
                "exercise" = "Ex",
                "sedentary" = "Sed")

# Reformat DEA & GSEA results
# DEA
dea_results_master <- dea_results_master %>%
  filter(contrast_type != "technical_covariate") %>%
  mutate(title = ifelse(contrast_type != "pairwise_contrast", 
                        contrast_label, 
                        paste0("Group: ", str_extract(contrast_label, "(?<=\\.IN\\.).+")))) %>%
  mutate(title = ifelse(contrast_type == "technical_covariate", paste0("Covariate: ", title), title)) %>%
  mutate(across(where(is.character) & !contrast, ~str_replace_all(.x, exp_labels)))

# GSEA
gsea_results_df <- gsea_results_df %>% 
  mutate(contrast_label = str_replace_all(contrast_label, exp_labels))
gsea_results_master <- gsea_results_master  %>% 
  mutate(contrast_label = str_replace_all(contrast_label, exp_labels))

##=========================================================================
# Figures
# Volcano plots
volcano_plot_list <- dea_results_master %>%
  split(~contrast_label, drop=T) %>%
  map(function(df) 
  {df <- df 
  title <- df$title
  group1 <- df$exp_level
  group2 <- df$ref_level
  df %>% unnest(results) %>%
    volcano_plot(., 
                 feature_id=gene_name,
                 alt_feature_id=entrezid,
                 log_fc=log_fc,
                 p_value=p_value, 
                 signif_column=adj_p_val,
                 group1=group1,
                 group2=group2,
                 contrast=title,
                 display_title=T,
                 show_top_n=T,
                 top_n=3,
                 force=100,
                 size=3,
                 force_pull=0.1) +
    coord_cartesian(clip = "off") +
    xlab(paste0("Up in ", group2, " &larr;FC<sub>log<sub>2</sub></sub> &rarr; Up in ", group1))
  })

##=========================================================================
# Figures
# GSEA plots
# Top N enriched terms by FDR
gsea_top_paths_plot <- unnest(gsea_results_df, results) %>%
  filter(contrast_label %in% 
           filter(select(dea_results_master, contrast_label, contrast_type), 
                  contrast_type!="technical_covariate")$contrast_label) %>%
  mutate(log_fdr = -log10(p.adjust)) %>%
  mutate(Description = paste0(Description, " (", ONTOLOGY, ": ", ID, ")") %>% str_wrap(., width = 25)) %>%
  mutate(contrast_label = str_replace_all(contrast_label, exp_labels)) %>%
  pathway_plot(., 
               set_var = Description,
               enrichment_var = log_fdr,
               fill_var = NES,
               fill_type = "grad",
               group_var = contrast_label,
               rank_var = log_fdr,
               facet_cols = c("contrast_label"),
               top_n = 5,
               free_xy = "free_y",
               trunc_str = 100,
               x_title = expression(-Log[10](FDR)),
               legend_title = "NES") +
  ggtitle("Top 5 enriched GO terms (BP, CC, MF)")

# GSEA plots for "immune", "cytokine", "leukocyte"-related significant GO terms
gsea_plot_list <- gsea_results_df %>% 
  unnest(results) %>%
  gsea_plot(., 
            gsea_nested_df=gsea_results_master,
            pathway_id_col=ID,
            pathway_name_col=Description,
            pathways=c("immune", "cytokine", "leukocyte"),
            pval_col=p.adjust,
            grouping_col=contrast_label,
            top_n_pathways=3,
            display_pvalue_table=F,
            font_size=12,
            theme=NULL)

# Core enrichment in selected GSEA pathways
gsea_core_plot <- gsea_results_df %>%
  unnest(results) %>%
  feature_enrichment_plot(.,
                          pathways=c("immune", "cytokine", "leukocyte"),
                          pathway_id_col=Description,
                          pathway_feature_id_col=core_enrichment_symbol,
                          feature_sep="/",
                          grouping_col=contrast_label,
                          pathway_type="GSEA",
                          facet_cols=c("contrast_label"),
                          dea_df=unnest(dea_results_master, results),
                          feature_id_col=gene_name,
                          log_fc_col=log_fc,
                          pval_col=p_value,
                          fill_col=NULL,
                          top_n_pathway_features=3,
                          trunc_str=25)

##=========================================================================
# Figure reformatting: ggprism & Markdown
# Volcano plots
# Main figure
main_volcano_plots <- volcano_plot_list[str_detect(names(volcano_plot_list), "Ex\\.VS")] %>%
  map(., ~prism_theme(.x)) %>%
  wrap_plots(nrow = 1) +
  plot_annotation(tag_levels = "A")  &
  theme(axis.title.x = element_markdown(),
        plot.title = element_markdown())

# Supplementary
supp_volcano_plots <-volcano_plot_list[str_detect(names(volcano_plot_list), "VS\\.Scr")] %>%
  map(., ~prism_theme(.x)) %>%
  wrap_plots(nrow = 1) +
  plot_annotation(tag_levels = "A")  &
  theme(axis.title.x = element_markdown(),
        plot.title = element_markdown())

# GSEA plots
gsea_top_paths_plot <- prism_theme(gsea_top_paths_plot) + 
  theme(axis.title.y = element_blank(),
        legend.title = element_text(),
        strip.text = element_markdown())

gsea_core_plot <- prism_theme(gsea_core_plot) + 
  theme(axis.title.y = element_blank(),
        strip.text = element_markdown())

gsea_plot_list <- map(gsea_plot_list, function(plt) {
  
  plt <- prism_theme(plt)
  plt[[1]] <- plt[[1]] + theme(legend.position = "inside", legend.position.inside = c(0.7, 0.8))
  plt[[2]] <- plt[[2]] + guides(color="none") + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  return(plt)
  
}) %>%
  wrap_plots(nrow=1) &
  theme(plot.title = element_blank())

##=========================================================================
# Figures
# Compose main figure
gsea_plots <- plot_grid(gsea_top_paths_plot, gsea_plot_list, gsea_core_plot, 
                        ncol = 1, 
                        rel_heights = c(0.8, 0.95, 0.85), 
                        labels = c("D", "E", "F"), 
                        label_fontface = "plain")

main_fig <- plot_grid(main_volcano_plots, gsea_plots, nrow=2, rel_heights = c(0.3, 1))

##=========================================================================
# Save GSEA results as MS Word file with package gt
gsea_results_df %>%
  unnest(results) %>%
  mutate(across(matches("core_enrichment"), ~str_replace_all(.x, "/", ", "))) %>%
  mutate(across(where(is.double), ~signif(.x, 2))) %>%
  select(contrast_label:p.adjust, -enrichmentScore) %>%
  rename("Ontology" = "ONTOLOGY", "Set size" = "setSize", "p" = "pvalue", "FDR" = "p.adjust") %>%
  gt(groupname_col = "contrast_label", process_md = T) %>%
  tab_style(style = cell_text(align = "center"), locations = cells_body(columns = where(is.numeric))) %>%
  tab_header(title = "Enriched GO terms among nominal DEGs") %>%
  tab_footnote("Abbreviations: Normalized Enrichment Score (NES), False Discovery Rate (FDR)") %>%
  fmt_markdown() %>%
  gtsave("output/R/results/gsea_results_df.html")

##=========================================================================
# Write figures to output directory
if (menu(c("Yes", "No"), title="Write figures to file?") == 1) {
  
  # File path to figure directory
  write_path <- "output/R/figures/"
  
  # Main figure
  ggsave(filename = paste0(write_path, "main_fig", ".jpeg"),
         plot = main_fig,
         height = 14, width = 11, units = "in", dpi = 600)
  
  # Supplementary figure
  ggsave(filename = paste0(write_path, "supp_fig", ".jpeg"),
         plot = supp_volcano_plots,
         height = 4, width = 11, units = "in", dpi = 600)
  
  
}