# Load libraries
library(mixOmics)
library(clusterProfiler)
library(enrichplot)
library(SummarizedExperiment)
library(org.Rn.eg.db)
library(tximeta)
library(edgeR)
library(limma)
library(variancePartition)
library(BiocParallel)
library(ggh4x)
library(tidytext)
library(RColorBrewer)
library(patchwork)
library(viridis)
library(ggrepel)
library(ggbeeswarm)
library(readxl)
library(janitor)
library(nplyr)
library(tidyverse)
library(rlang)
library(assertthat)
library(arrangements)
library(ggprism)
library(gt)
library(cowplot)
library(ggtext)

##=========================================================================
# Create Limma design & contrasts function
create_design_contrasts <- function(metadata_table=NULL,
                                    sample_names=NULL,
                                    experimental_covariates=NULL,
                                    technical_covariates=NULL,
                                    make_pairwise_contrasts=T,
                                    pairwise_contrast_covariates=NULL,
                                    main_effect_contrasts=NULL,
                                    technical_contrasts=NULL,
                                    custom_contrasts=NULL) {
  
  ##=========================================================================
  # Check function arguments
  assert_that(is_tibble(metadata_table), msg = "Metadata table must be a tibble!")
  assert_that(length(metadata_table) > 0, msg = "Metadata table is empty!")
  assert_that(all(!experimental_covariates %in% technical_covariates),
              msg = "Experimental and technical covariates overlap!")
  if(!is.null(experimental_covariates)){
    assert_that(has_name(metadata_table, experimental_covariates), 
                msg = "Not all experimental covariates exist in metadata table!")
  }
  if(!is.null(technical_covariates)){
    assert_that(has_name(metadata_table, technical_covariates), 
                msg = "Not all technical covariates exist in metadata table!")
  }
  
  ##=========================================================================
  # Create design matrix
  # Extract columns of technical & experimental covariates (the former can only contain factor & logical variables)
  categorical_covariates <- select(metadata_table, {{experimental_covariates}}) %>% 
    select(where(is.factor))
  technical_covariates <- select(metadata_table, {{technical_covariates}})
  
  # Check variable requirements
  assert_that(all(ncol(categorical_covariates) == length({{experimental_covariates}})), 
              msg = "All experimental covariates must be factors!")
  
  # Paste categorical variables into a unified condition variable to be used for contrasts
  metadata_table <- metadata_table %>% rowwise() %>%
    mutate(experimental_condition = paste0(c_across(colnames(categorical_covariates)), collapse = "@"))
  
  # Store metadata variables in temporary environment for model.matrix/frame to access
  temp_env <- new_environment(as.list(metadata_table), parent = current_env())
  
  # Initialize design formula as string without intercept (to use a marginal means model)
  design_formula <- "~ 0"
  
  # Add experimental condition variable to design formula
  if(length(categorical_covariates) != 0) {
    design_formula <- paste(design_formula, "+", "experimental_condition")
  }
  
  # Add technical covariates to design formula
  if (length(technical_covariates) != 0) {
    design_formula <- paste(design_formula, "+", paste(paste(colnames(technical_covariates)), collapse="+"))
  }
  
  # Convert design formula string to formula object
  design_formula <- as.formula(design_formula)
  
  # Create design matrix
  design_matrix <- model.frame(formula=design_formula, data=metadata_table)
  design_matrix <- model.matrix(design_matrix, data=metadata_table)
  
  # Clean column names
  colnames(design_matrix) <- str_remove(colnames(design_matrix), "experimental_condition")
  colnames(design_matrix) <- str_replace_all(colnames(design_matrix), "@", "_")
  rownames(design_matrix) <- metadata_table[[sample_names]]
  
  ##=========================================================================
  # Create contrasts
  # Initialize tibble that will hold contrasts
  contrasts = tibble(contrast_type = character(0),
                     covariate = character(0),
                     covariate_type = character(0),
                     ref_level = character(0),
                     exp_level = character(0),
                     contrast_label = character(0),
                     contrast = character(0))
  
  # Categorical covariates (i.e. experimental)
  if(make_pairwise_contrasts | !is.null(main_effect_contrasts)) {
    
    # Create a tibble containing categorical factors & their reference & experimental levels
    # Define pairwise contrasts as exp_level VS ref_level
    exp_factor_table <- tibble(covariate = colnames(categorical_covariates),
                               covariate_type = sapply(categorical_covariates, class),
                               ref_level = sapply(categorical_covariates, function(x) levels(x)[1]),
                               exp_level = sapply(categorical_covariates, function(x) levels(x)[2])) %>%
      unnest(c("ref_level", "exp_level"), keep_empty = T) %>%
      mutate(contrast_label = paste0(exp_level, ".VS.", ref_level)) %>%
      pivot_longer(c("ref_level", "exp_level"), names_to = "level_type", values_to = "level")
    
  }
  
  # Pairwise contrasts - experimental
  if (make_pairwise_contrasts) {
    assert_that(length(categorical_covariates) != 0, 
                msg = "Experimental covariates must be included if make_pairwise_contrasts=TRUE")
    
    # Identify all unique pairs of experimental_condition levels
    # Identify pairs (V1 & V2) with all factors in common except one (the one being tested for) (i.e. ncol(categorical_covariates)-1)
    # Identify which factor is different and which are constant using by REGEX, removing V1 from V2
    # Look up the factor level identified in V2 in exp_factor_table & check if it is the reference
    # If V2 == reference (i.e. V1 == experimental), define contrast V1-V2; else, define contrast V2-V1
    # NB: using "@" to separate factors as it is unlikely to occur natively in metadata_table
    pairwise_contrasts <- as_tibble(combinations(unique(metadata_table$experimental_condition), k = 2)) %>%
      mutate(constant = str_count(V2, str_replace_all(V1, "@", "|"))) %>%
      filter(constant == ncol(categorical_covariates)-1) %>%
      mutate(variable = str_remove_all(str_remove_all(V2, "@"), 
                                       str_replace_all(V1, "@", "|"))) %>%
      mutate(constant = str_replace_all(V2, variable, "")) %>%
      mutate(constant = str_replace(constant, "(?<=[a-z])@+(?=[a-z])", ".")) %>%
      mutate(constant = str_remove_all(constant, "@")) %>%
      mutate(contrast = ifelse(variable %in% filter(exp_factor_table, level_type == "ref_level")$level, 
                               paste0(V1, "-", V2),
                               paste0(V2, "-", V1))) %>%
      select(-V1, -V2) %>%
      inner_join(exp_factor_table, by = c("variable" = "level")) %>%
      mutate(contrast_label = paste0(contrast_label, ".IN.", constant)) %>%
      select(-constant, -variable, -level_type) %>%
      mutate(contrast_type = "pairwise_contrast", .before=covariate)
    
    # Add in reference level for covariates from exp_factor_table
    pairwise_contrasts <- pairwise_contrasts %>%
      full_join(select(pivot_wider(exp_factor_table, names_from = "level_type", values_from = "level"),
                       covariate, ref_level, exp_level), by = "covariate") 
    
    # Filter for desired pairwise contrasts according to supplied character vectors
    if(!is.null({{pairwise_contrast_covariates}})) {
      
      pairwise_contrasts <- pairwise_contrasts %>% 
        filter(covariate %in% {{pairwise_contrast_covariates}})
      
    }
    
    # Add pairwise contrasts to contrasts table
    # Replace "@" with "_" as the former is not an allowed character in Limma
    contrasts <- bind_rows(contrasts, pairwise_contrasts) %>%
      mutate(contrast = str_replace_all(contrast, "@", "_"))
    
  }
  
  # Main effects contrasts - experimental
  if (!is.null(main_effect_contrasts)) {
    
    # Check that experimental factors supplied for main effects contrasts only have 2 levels
    assert_that(all(map(colnames(categorical_covariates), 
                        function(x) nlevels(exp_design[[x]])) == 2),
                msg = "Main effects can only be defined for covariates with 2 levels!")
    
    main_effects_contrasts <- select(metadata_table, 
                                     colnames(categorical_covariates), 
                                     experimental_condition) %>%
      distinct() %>%
      pivot_longer(colnames(categorical_covariates), 
                   names_to = "covariate", 
                   values_to = "level") %>%
      inner_join(exp_factor_table, 
                 by = c("covariate", "level")) %>%
      select(-level) %>%
      pivot_wider(names_from = "level_type", 
                  values_from = "experimental_condition", 
                  values_fn = ~paste0("(",paste(.x,collapse = "+"), ")/", length(.x))) %>%
      mutate(contrast = paste0(exp_level, "-", ref_level)) %>%
      select(covariate, contrast_label, contrast) %>%
      mutate(contrast_type = "main_effect", .before=covariate)
    
    # Add in reference level for covariates from exp_factor_table
    main_effects_contrasts <- main_effects_contrasts %>%
      full_join(select(pivot_wider(exp_factor_table, names_from = "level_type", values_from = "level"), 
                       covariate, covariate_type, ref_level, exp_level),
                by = "covariate")
    
    # Add pairwise contrasts to contrasts table
    # Replace "@" with "_" as the former is not an allowed character in Limma
    contrasts <- bind_rows(contrasts, main_effects_contrasts) %>%
      mutate(contrast = str_replace_all(contrast, "@", "_"))
    
  }
  
  # Technical covariate effects
  if (!is.null(technical_contrasts)) {
    # Create a tibble containing technical covariates & their reference & experimental levels
    # Define pairwise contrasts as exp_level VS ref_level
    technical_effects <- tibble(contrast_type = "technical_covariate",
                                covariate = colnames(technical_covariates),
                                covariate_type = sapply(technical_covariates, class),
                                ref_level = sapply(technical_covariates, function(x) levels(x)[1]),
                                exp_level = sapply(technical_covariates, function(x) levels(x)[2])) %>%
      unnest(c("ref_level", "exp_level"), keep_empty = T) %>%
      mutate(ref_level = ifelse(covariate_type == "logical", "FALSE", ref_level),
             exp_level = ifelse(covariate_type == "logical", "TRUE", exp_level)) %>%
      mutate(contrast_label = covariate) %>%
      mutate(contrast = map2(.x=ref_level, .y=exp_level, function(.x,.y) {
        
        paste0(c(colnames(design_matrix)[str_which(colnames(design_matrix), .y)],
                 colnames(design_matrix)[str_which(colnames(design_matrix), .x)]), 
               collapse = "-")
      })) %>%
      mutate(contrast = unlist(contrast))
    
    # Add pairwise contrasts to contrasts table
    contrasts <- bind_rows(contrasts, technical_effects)
    
  }
  
  # Custom contrasts - supplied as a named list of lists
  # format: list(contrasts=contrasts, contrast_label_covariate=contrast_label_covariate)
  # 'contrasts' is a named list with names == names(contrast_label_covariate) & contrasts as string in Limma format
  # contrasts must be formatted according to metadata table with respect to covariate order & case
  # 'contrast_label_covariate' is a named list with names == names(contrasts)
  # each contrast_label has as element the name of the associated covariate in the metadata_table (identically formatted)
  if(!is.null(custom_contrasts)){
    
    assert_that(has_name(custom_contrasts, "contrasts"), 
                msg="Custom contrast list must have names 'contrasts' & 'contrast_label_covariate'")
    assert_that(has_name(custom_contrasts, "contrast_label_covariate"), 
                msg="Custom contrast list must have names 'contrasts' & 'contrast_label_covariate'")
    
    custom_contrasts_table <- tibble(contrast_label = names(custom_contrasts$contrasts),
                                     contrast = custom_contrasts$contrasts) %>% 
      inner_join(., 
                 tibble(contrast_label = names(custom_contrasts$contrast_label_covariate),
                        covariate = custom_contrasts$contrast_label_covariate),
                 by="contrast_label") %>%
      unnest(c(contrast, covariate))
    
    assert_that(has_name(metadata_table, custom_contrasts_table$covariate), 
                msg = "Not all custom covariates exist in metadata table!")
    
    custom_covariates <- metadata_table %>%
      select(all_of(custom_contrasts_table$covariate))
    
    custom_effects <- tibble(contrast_type = "custom_contrast",
                             covariate = colnames(custom_covariates),
                             covariate_type = sapply(custom_covariates, class),
                             ref_level = sapply(custom_covariates, function(x) levels(x)[1]),
                             exp_level = sapply(custom_covariates, function(x) levels(x)[2]))
    
    custom_effects <- inner_join(custom_effects, 
                                 custom_contrasts_table,
                                 by="covariate")
    
    # Add pairwise contrasts to contrasts table
    contrasts <- bind_rows(contrasts, custom_effects)
    
  }
  
  ##=========================================================================
  # Create a named list of contrast, which "makeContrasts" (Limma) takes as input
  contrast_list <- set_names(as.list(contrasts$contrast), contrasts$contrast_label)
  
  # Create contrast matrix
  contr_matrix <- makeContrasts(contrasts = contrast_list,
                                levels = design_matrix)
  colnames(contr_matrix) <- names(contrast_list)
  
  ##=========================================================================
  # Return design_matrix, contrasts matrix, and contrasts table as list
  design_contrast_list <- list(design = design_matrix,
                               contrasts = contr_matrix,
                               contrasts_table = contrasts)
  return(design_contrast_list)
  
}

##=========================================================================
# Add feature symbol to pathway feature enrichment name vector
add_symbol_to_path <- function(result_df=NULL,
                               path_feature_col=NULL,
                               path_id_col=NULL,
                               symbol_df=NULL,
                               feature_id_col=NULL,
                               feature_symbol_col=NULL) {
  
  symbol_df <- symbol_df %>%
    select({{feature_id_col}}, {{feature_symbol_col}}) %>%
    rename("feature_key_col" = {{feature_id_col}})
  
  result_df <- result_df %>%
    mutate(new_symbol_col = str_split({{path_feature_col}}, "/")) %>%
    mutate(new_symbol_col = map(new_symbol_col, function(ls) {
      
      ls <- symbol_df %>% 
        inner_join(tibble(feature_key_col = ls), by = "feature_key_col") %>%
        mutate(across({{feature_symbol_col}}, ~paste0(.x, collapse="/"))) %>%
        select({{feature_symbol_col}}) %>%
        distinct() %>%
        rename_with(~paste0(as_name(quo({{path_feature_col}})), "_symbol"))
      
      return(ls)
      
    })) %>%
    unnest(new_symbol_col)
  
  return(result_df)
}

##=========================================================================
# Functions for plotting
# Volcano plots
volcano_plot <- function(dea_table=NULL,
                         log_fc=log_fc,
                         p_value=p_value,
                         contrast=NULL,
                         group1=NULL,
                         group2=NULL,
                         signif_column=adj_p_val,
                         signif_cutoff=0.05,
                         show_top_n=F,
                         top_n=10,
                         feature_id=NULL,
                         alt_feature_id=NULL,
                         feature_id_to_label=NULL,
                         feature_to_label_sig=F,
                         display_title=F,
                         display_caption=T,
                         theme=NULL,
                         ...) {
  
  
  # Extract max absolute value of log_fc to center x axis on 0
  fc_max <- dea_table %>% summarize(fc_max = max(abs({{log_fc}}), na.rm=T))
  
  # Check if any p values == 0, set to x/10, where x = lowest non-zero p-value
  if(any(is.infinite(log10(select(dea_table, {{p_value}})[[1]])))) {
    print("At least one p-value is exactly equal to 0.")
    print("Censored p-values will be set a factor 10 lower than the lowest non-zero p-value")
    
    pval_min <- dea_table %>% 
      filter(!is.infinite(-log10({{p_value}}))) %>%
      summarize(min_p = min({{p_value}}, na.rm=T)) %>%
      mutate(min_p = min_p/10)
    
    dea_table <- dea_table %>% 
      mutate(across({{p_value}}, ~ifelse(is.infinite(-log10(.x)), 
                                         pval_min[[1]], .x)))
    
  }
  
  # Add variable labeling DE features according signif_column < signif_cutoff parameters
  dea_table <- dea_table %>% 
    mutate(reg = ifelse({{signif_column}} < {{signif_cutoff}} & {{log_fc}} > 0, "Up", 
                        ifelse({{signif_column}} < {{signif_cutoff}} & {{log_fc}} < 0, "Down", "ns")))
  
  # Main plot
  dea_plot <- ggplot(dea_table, 
                     aes(x = {{log_fc}}, 
                         y = -log10({{p_value}}), 
                         label = ifelse(is.na({{feature_id}}), {{alt_feature_id}}, {{feature_id}}), 
                         fill = reg, 
                         color = reg)) +
    geom_point(aes(alpha = {{p_value}}, 
                   size = -log10({{p_value}})*abs({{log_fc}})), 
               shape = 21,
               stroke = 0.5,
               color = "black", 
               show.legend = F) +
    scale_alpha("{{p_value}}", 
                range = c(0.81, 1/nrow(dea_table)^2), 
                guide = "none") + 
    scale_size("{{log_fc}}", 
               range = c(1/nrow(dea_table), 4), 
               guide = "none")  +
    scale_fill_manual(aesthetics = c("fill", "color"),
                      values = plasma(3),
                      breaks = c("Up", "Down"),
                      guide = "none") +
    xlab(bquote("Up in"~.(group2) %<-% FC[log[2]] %->% ~ "Up in" ~ .(group1))) +
    ylab(expression(-Log[10]*(italic(p)-value))) + 
    scale_x_continuous(limits = c(-fc_max[[1]], fc_max[[1]]), 
                       expand = expansion(mult=0.1))
  
  # Show top N DE features by feature_id & alt_feature_id
  if ({{show_top_n}}) {
    
    top_n_df <- dea_table %>%
      filter(reg != "ns") %>%
      group_by(reg) %>%
      arrange({{signif_column}}, .by_group = T) %>%
      slice(1:{{top_n}}, .preserve = T)
    
    dea_plot <- dea_plot + 
      geom_label_repel(
        data = top_n_df,
        inherit.aes = F,
        mapping = aes(x = {{log_fc}}, 
                      y = -log10({{p_value}}), 
                      label = {{feature_id}},
                      color = reg),
        fill = alpha(c("white"),0.8),
        min.segment.length = 0.5, 
        segment.color = "black", 
        segment.size = 0.8, 
        max.overlaps = 50, 
        show.legend = F,
        ...)
  }
  
  # Show a given set of features, supplied as a character vector
  if (!is.null({{feature_id_to_label}})) {
    
    id_label_df <- dea_table %>%
      filter({{feature_id}} %in% {{feature_id_to_label}})
    
    if({{feature_to_label_sig}}) {
      
      id_label_df <- id_label_df %>% filter(reg != "ns")
      
    }
    
    dea_plot <- dea_plot + 
      geom_label_repel(
        data = id_label_df,
        inherit.aes = F,
        mapping = aes(x = {{log_fc}}, 
                      y = -log10({{p_value}}), 
                      label = {{feature_id}},
                      color = reg),
        fill = alpha(c("white"),0.8),
        min.segment.length = 1, 
        segment.color = "black", 
        segment.size = 0.8, 
        max.overlaps = 50, 
        show.legend = F,
        ...)
  }
  
  # Display title according to display_title parameter
  if ({{display_title}}) {
    dea_plot <- dea_plot + 
      labs(title = {{contrast}})
  }
  
  # Display caption with #features & #DE features according to display_caption parameter
  if ({{display_caption}}) {
    dea_plot <- dea_plot +
      labs(caption = paste0("Number of DE features (FDR < 0.05): ", 
                            nrow(filter(dea_table, reg != "ns")),
                            "\nNumber of features: ",
                            nrow(dea_table)))
  }
  
  # Default theme
  if (is.null({{theme}})) {
    
    dea_plot <- dea_plot + 
      theme(axis.text.x = element_text(size = 24), 
            axis.text.y = element_text(size = 24),
            axis.title.x = element_text(size = 24),
            axis.title.y = element_text(size = 24),
            plot.title = element_text(size = 24, face = "bold"),
            plot.subtitle = element_text(size = 22),
            plot.caption = element_text(size = 13, face = "italic"),
            axis.line = element_line(colour = "black"))
    
  } else {
    dea_plot <- dea_plot + 
      theme(axis.text.x = element_text(size = 24), 
            axis.text.y = element_text(size = 24),
            axis.title.x = element_text(size = 24),
            axis.title.y = element_text(size = 24),
            plot.title = element_text(size = 24, face = "bold"),
            plot.subtitle = element_text(size = 22),
            plot.caption = element_text(size = 13, face = "italic"),
            axis.line = element_line(colour = "black")) +
      {{theme}}
  }
  
  # Return plot
  return(dea_plot)
  
}

# GSEA running ES plot
gsea_plot <- function(results_df=NULL, 
                      gsea_nested_df=NULL,
                      pathway_id_col=ID,
                      pathway_name_col=Description,
                      pathways=NULL,
                      pval_col=p.adjust,
                      grouping_col=contrast,
                      top_n_pathways=5,
                      display_pvalue_table=T,
                      font_size=18,
                      pathway_title_wrap_n=20,
                      theme=NULL) {
  
  # Filter for gene sets containing "pathways" string parameter used as RegEx
  # Select top_n_pathways ranked by pval_col
  gsea_select_pathways <- tibble(pathway = tolower(pathways),
                                 results = map(pathway, function(pathway) {
                                   
                                   results_df <- results_df %>%
                                     filter(str_detect(tolower({{pathway_name_col}}), pattern=pathway)) %>%
                                     group_by({{grouping_col}}) %>%
                                     arrange({{pval_col}}, .by_group = T) %>%
                                     slice(1:{{top_n_pathways}}, .preserve = T)})) %>%
    unnest(results)
  
  # Generate named list of GSEA plots for each pathway term grouped by grouping_col
  # Split gsea_select_pathways by ~pathway*grouping_col to preserve names
  gsea_plot_list <- gsea_select_pathways %>%
    split(as.formula(paste0("~pathway+", as_name(quo({{grouping_col}})))), drop = T, sep = ".") %>%
    map(function(df) {
      
      # Extract current group & pathway ID
      group <- unique(select(df, {{grouping_col}})[[1]])
      ID <- select(df, {{pathway_id_col}})[[1]]
      
      # Extract GSEA object from nested df & deframe to get named list
      gsea_obj <- gsea_nested_df %>%
        filter({{grouping_col}} %in% group)
      gsea_obj <- deframe(gsea_obj)[[1]]
      
      # Wrap pathway description string
      gsea_obj@result <- gsea_obj@result %>%
        mutate(Description = str_wrap(Description, width=pathway_title_wrap_n, whitespace_only = F))
      
      # Create GSEA plot with enrichplot's gseaplot2
      # Create subplots to alter y axis titles
      gsea_plot_1 <- gseaplot2(gsea_obj,
                             geneSetID = ID,
                             subplots = 1,
                             base_size = font_size,
                             title = group,
                             color = viridis(length(ID), option = "B", begin = 0, end = 0.55),
                             pvalue_table = display_pvalue_table) +
        ylab("Running ES")
      
      gsea_plot_2 <- gseaplot2(gsea_obj,
                               geneSetID = ID,
                               subplots = 2,
                               base_size = font_size,
                               title = group,
                               color = viridis(length(ID), option = "B", begin = 0, end = 0.55),
                               pvalue_table = display_pvalue_table)
      
      gsea_plot_3 <- gseaplot2(gsea_obj,
                               geneSetID = ID,
                               subplots = 3,
                               base_size = font_size,
                               title = group,
                               color = viridis(length(ID), option = "B", begin = 0, end = 0.55),
                               pvalue_table = display_pvalue_table) +
        ylab("Weighted FC")
      
      gsea_plt <- wrap_plots(list(gsea_plot_1, gsea_plot_2, gsea_plot_3), ncol = 1, heights = c(1.5, 0.5, 1)) &
        scale_x_continuous(n.breaks = 3)
      
      return(gsea_plt)
      
      
    })
  
  # Return list of lists
  return(gsea_plot_list)   
}

# Plotting (weighted) FCs of pathway (core) enrichment features
feature_enrichment_plot <- function(pathway_results_df=NULL,
                                    pathways=NULL,
                                    pathway_id_col=NULL,
                                    pathway_feature_id_col=NULL,
                                    feature_sep="/",
                                    grouping_col=NULL,
                                    pathway_type=c("ORA", "GSEA"),
                                    facet_cols=NULL,
                                    dea_df=NULL,
                                    feature_id_col=NULL,
                                    log_fc_col=log_fc,
                                    pval_col=p_value,
                                    fill_col=NULL,
                                    top_n_pathway_features=5,
                                    trunc_str=30) {
  
  pathways <- paste0(tolower(pathways), collapse = "|")
  
  selected_pathways <- pathway_results_df %>%
    filter(str_detect(tolower({{pathway_id_col}}), pattern=pathways)) %>%
    select({{grouping_col}}, {{pathway_id_col}}, {{pathway_feature_id_col}}) %>%
    mutate(across({{pathway_id_col}}, ~str_wrap(.x, width=trunc_str))) %>%
    mutate(across({{pathway_feature_id_col}}, ~str_split(.x, pattern=feature_sep))) %>%
    unnest({{pathway_feature_id_col}})
  
  dea_df <- dea_df %>%
    select({{grouping_col}}, any_of(facet_cols), 
           {{feature_id_col}}, {{log_fc_col}}, 
           {{pval_col}}, {{fill_col}})
  
  selected_pathways <- inner_join(selected_pathways, dea_df, 
                                  by = join_by({{grouping_col}},
                                               {{pathway_feature_id_col}} == {{feature_id_col}}))
  
  if(pathway_type=="GSEA") {
    
    selected_pathways <- selected_pathways %>%
      mutate(across({{log_fc_col}}, ~.x*-log10({{pval_col}})))
    
  }
  
  top_n_df <- selected_pathways %>%
    group_by({{grouping_col}}, {{pathway_id_col}}) %>%
    arrange(desc({{log_fc_col}}), .by_group = T) %>%
    slice(1:{{top_n_pathway_features}}, .preserve = T)
  
  pathway_plot <- selected_pathways %>%
    ggplot(aes(x = {{log_fc_col}}, 
               y = {{pathway_id_col}},
               fill = {{fill_col}})) +
    geom_beeswarm(shape = 21, size = 1, side = 0, cex = 0.5, alpha = 0.9) +
    geom_text_repel(data=top_n_df,
                    mapping = aes(x = {{log_fc_col}}, 
                                  y = {{pathway_id_col}}, 
                                  label = {{pathway_feature_id_col}})) +
    facet_wrap(facets = facet_cols, scales="free") +
    scale_fill_distiller(palette = "RdPu", direction = 1) +
    theme(axis.text.x = element_text(size = 12),
          axis.title.y = element_blank(),
          strip.text = element_text(size = 10))
  
  if (pathway_type=="GSEA") {
    
    pathway_plot <- pathway_plot + 
      xlab(expression(-Log[10](italic(p)-value)~bold(x)~FC[Log[2]]))
  }
  if (pathway_type=="ORA") {
    
    pathway_plot <- pathway_plot + 
      xlab(expression(Fold~Change[Log[2]]))
  }
  
  return(pathway_plot)
}

# Generic pathway enrichment plot
pathway_plot <- function(pathway_df=NULL,
                         enrichment_var=NULL,
                         set_var=NULL,
                         fill_var=NULL,
                         fill_type=c("grad", "div"),
                         group_var=NULL,
                         rank_var=NULL,
                         facet_cols=NULL,
                         free_xy="free_y",
                         top_n=10,
                         trunc_str=50,
                         x_title=NULL,
                         legend_title=NULL) {
  
  pathway_df <- pathway_df %>%
    group_by({{group_var}}) %>%
    arrange(desc({{rank_var}}), .by_group = T) %>%
    slice(1:{{top_n}}, .preserve = T) %>%
    ungroup() %>%
    mutate(across({{set_var}}, ~str_trunc(.x, width=trunc_str, side="right")))
  
  pathway_figure <- pathway_df %>%
    ggplot(aes(x = {{enrichment_var}}, 
               y = reorder_within({{set_var}}, by={{enrichment_var}}, within=facet_cols, fun=max),
               fill = {{fill_var}})) +
    geom_col(color="black") +
    facet_wrap(facets=facet_cols, scales=free_xy, ncol = 2) +
    scale_y_reordered() +
    theme(axis.text.x = element_text(size = 14),
          axis.title.x = element_text(size = 15),
          axis.title.y = element_blank(),
          legend.key.size = unit(0.8, "cm"),
          legend.text = element_text(size = 12),
          legend.title = element_text(size = 12))
  
  if (fill_type=="grad") {
    
    pathway_figure <- pathway_figure +
      scale_fill_distiller(palette = "RdPu", direction = 1)
    
  }
  if (fill_type=="div") {
    
    pathway_figure <- pathway_figure + 
      scale_fill_distiller(palette = "PiYG", direction = 1)
    
  }
  if (!is.null(x_title)) {
    
    pathway_figure <- pathway_figure + xlab(x_title)
    
  }
  if (!is.null(legend_title)) {
    
    pathway_figure <- pathway_figure + labs(fill=legend_title)
    
  }
  
  return(pathway_figure)
  
}

# Diagnostics of counts prior to voom transformation
count_diagnostics <- function(filtered_dge=NULL, unfiltered_gse=NULL, plot_norm_factors=F) {
  
  plot_list <- list()
  if (!is.null(unfiltered_gse)) {
    
    gse <- as_tibble(rownames_to_column(as.data.frame(cpm(makeDGEList(unfiltered_gse), log=T)), "gene"))
    unfiltered_plot <- gse %>%
      pivot_longer(where(is.double), names_to = "sample", values_to = "cpm") %>%
      ggplot(aes(x=cpm,  fill = sample)) +
      geom_density(alpha=0.8, color="black") +
      scale_fill_viridis(discrete=T, option = "F", begin =0.1, end = 0.85, direction=1) +
      xlab("Log cpm") +
      ylab("KDE density") +
      ggtitle(paste0("Pre-filtering (", nrow(gse), " genes)")) +
      theme(axis.text = element_text(size = 12),
            axis.title = element_text(size = 14),
            plot.title = element_text(face="bold"))
    
    plot_list$unfiltered_plot <- unfiltered_plot
  }
  if (!is.null(filtered_dge)) {
    
    dge <- as_tibble(rownames_to_column(as.data.frame(cpm(filtered_dge, log=T)), "gene"))
    filtered_plot <- dge %>%
      pivot_longer(where(is.double), names_to = "sample", values_to = "cpm") %>%
      ggplot(aes(x=cpm,  fill = sample)) +
      geom_density(alpha=0.8, color="black") +
      scale_fill_viridis(discrete=T, option = "F", begin =0.1, end = 0.85, direction=1) +
      xlab("Log cpm") +
      ylab("KDE density") +
      ggtitle(paste0("Post-filtering (", nrow(dge), " genes)")) +
      theme(axis.text = element_text(size = 12),
            axis.title = element_text(size = 14),
            plot.title = element_text(face="bold"))
    
    plot_list$filtered_plot <- filtered_plot
  }
  if (plot_norm_factors & !is.null(filtered_dge)) {
    
    norm_factors_plot <- as_tibble(filtered_dge$samples) %>%
      rename("sample" = "names") %>%
      ggplot(aes(x=sample, y=norm.factors, fill=sample)) +
      geom_col(color="black") +
      geom_hline(yintercept = 1, color = "red", linetype = "dashed") +
      scale_fill_viridis(discrete=T, option = "F", begin =0.1, end = 0.85, direction=1) +
      xlab("Sample") +
      ylab("TMM normalization factor") +
      theme(axis.text.x = element_text(size = 12, angle = 90, hjust=0, vjust=0.5),
            axis.text.y = element_text(size= 12),
            axis.title = element_text(size = 14))
    
    plot_list$norm_factors_plot <- norm_factors_plot
    plot_list$filtered_plot <- filtered_plot + guides(fill="none")
    plot_list$unfiltered_plot <- unfiltered_plot + guides(fill="none")
    
  }
  
  wrap_plots(plot_list, guides="collect", nrow = 1) +
    plot_layout(axes = "collect")
  
}

# Limma diagnostics plots
limma_diagnostics <- function(dge=NULL, 
                              elist=NULL, 
                              plot_weights=F, 
                              plot_voom=F, 
                              plot_ebayes=F,
                              plot_ma=F) {
  
  plot_list <- list()
  
  # Voom Mean-Variance trend
  if (plot_voom) {
    
    mv_voom <- tibble(genes = names(dge$voom.xy$x),
                      mean_count = dge$voom.xy$x,
                      sqrt_sd = dge$voom.xy$y,
                      trend_mean_count = dge$voom.line$x,
                      trend_sqrt_sd = dge$voom.line$y) %>%
      ggplot(aes(x = mean_count, y = sqrt_sd)) +
      geom_point(size = 0.1) +
      geom_smooth(aes(x=trend_mean_count, y =trend_sqrt_sd), color = "red", linewidth = 0.8) +
      xlab(dge$voom.xy$xlab) +
      ylab(dge$voom.xy$ylab) +
      ggtitle("Voom mean-variance trend") +
      theme(plot.title = element_text(face="bold"))
    
    plot_list$mv_voom <- mv_voom
    
  }
  
  # eBayes Mean-Variance trend
  if(plot_ebayes) {
    
    mv_ebayes <- tibble(genes = names(efit$Amean),
                        mean_count = efit$Amean,
                        sigma = efit$sigma) %>%
      ggplot(aes(x = mean_count, y = sqrt(sigma))) +
      geom_point(size = 0.1) +
      geom_hline(yintercept = efit$s2.prior^(1/4), color = "blue") +
      xlab(expression(Average~Log[2]~expression)) +
      ylab(expression(sqrt(Standard~deviation))) +
      ggtitle("eBayes mean-variance trend") +
      theme(plot.title = element_text(face="bold"))
    
    plot_list$mv_ebayes <- mv_ebayes
    
  }
  
  
  # MA plots for all contrasts
  if (plot_ma) {
    
    lfc <- rownames_to_column(as.data.frame(efit$coefficients), "gene_id") %>%
      pivot_longer(where(is.numeric), names_to = "contrast_label", values_to = "log_fc") %>%
      mutate(contrast_label = str_replace(contrast_label, "\\.IN\\.", "\n"))
    
    amean <- rownames_to_column(as.data.frame(efit$Amean), "gene_id") %>%
      rename_with(.cols = contains("Amean"), ~"ave_expr")
    
    ma_plot <- full_join(lfc, amean, by = "gene_id") %>%
      ggplot(aes(x=ave_expr, y = log_fc)) +
      geom_hex() + 
      facet_wrap(~contrast_label, labeller = label_wrap_gen()) +
      scale_fill_viridis(option="A", name="Gene count") +
      xlab("Average expression") +
      ylab(expression(Log[2]~Fold~Change)) +
      scale_y_continuous(n.breaks = 3) +
      ggtitle("Contrast MA plots") +
      theme(plot.title = element_text(face="bold"),
            strip.text = element_text(size=7))
    
    plot_list$ma_plot <- ma_plot
  }
  
  # Sample weights
  if (plot_weights) {
    sample_weights <- tibble(samples = rownames(dge$targets),
                             weights = dge$targets$sample.weights) %>%
      ggplot(aes(x = samples, y = weights)) +
      geom_col(color = "black") +
      geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
      xlab("Sample") +
      ylab("Weight") +
      ggtitle("Sample weights") +
      theme(plot.title = element_text(face="bold"),
            axis.text.x = element_text(angle = 90, hjust=0, vjust=0.5))
    
    plot_list$sample_weights <- sample_weights
    
  }
  
  # Return plot list
  if (length(plot_list) > 1) {
    
    wrap_plots(plot_list, ncol = 2, heights = c(0.5,1)) +
      plot_layout(guides = "collect")
    
  } else (return(plot_list))
  
}

# P-value distribution inspection plot
pval_plot <- function(dea_result=NULL,
                      p_val_column=p_value,
                      grouping_col=NULL,
                      facet_cols=NULL) {
  
  set.seed(1234)
  p_val_df <- dea_result %>%
    select({{grouping_col}}, all_of(facet_cols), {{p_val_column}}) %>%
    rename("obs_pval" = {{p_val_column}}) %>%
    nest(.by = c({{grouping_col}}, facet_cols), .key = "p_vals") %>%
    nest_mutate(p_vals, null_pval = runif(n(), min=0, max=1)) %>%
    unnest(p_vals) %>%
    pivot_longer(c("obs_pval", "null_pval"), names_to = "p_val_type", values_to = "p_vals")
  
  p_val_plot <- p_val_df %>%
    ggplot(aes(x=p_vals, y=after_stat(scaled), fill=factor(p_val_type, 
                                                           levels = c("null_pval", "obs_pval"),
                                                           labels = c("Simulated","Observed")))) +
    geom_density(alpha=0.8) +
    facet_nested_wrap(facets=facet_cols, scales="free") +
    scale_fill_viridis(discrete=T, 
                       option = "A", 
                       begin = 0.2, end = 0.9, 
                       name = "P-values") +
    xlab("P-value") +
    ylab("Scaled KDE density") +
    theme(legend.text = element_text(size=11),
          legend.title = element_blank(),
          strip.text = element_text(size=8))
  
  return(p_val_plot)
}

# PCA plot with MixOmics
pca_plot <- function(df=NULL,
                     metadata_table=NULL,
                     n_comp=2,
                     comp_x=1,
                     comp_y=2,
                     center=T,
                     scale=T,
                     plot_pca=F,
                     plot_vareplx=F,
                     fill_by=NULL,
                     display_sample_id=F,
                     plot_title=NULL,
                     plot_loadings=F,
                     loading_comps=c(1,2),
                     top_n_features=10,
                     feature_symbol_df=NULL,
                     symbol_col=NULL){
  
  # Run PCA with MixOmics
  df <- as.matrix(df)
  pca_results <- pca(df, center=center, scale=scale, ncomp = n_comp)
  
  # Extract desired components
  comp_1 <- paste0("PC", comp_x)
  comp_2 <- paste0("PC", comp_y)
  
  # Initialize empty plot list
  plot_list <- list()
  
  # Main PCA plot
  if (plot_pca) {
    
    assert_that(has_name(metadata_table, "sample"), msg="metadata_table must contain column 'sample'")
    
    pca_figure <- rownames_to_column(as.data.frame(pca_results$loadings$X), var = "sample") %>% 
      as_tibble() %>%
      inner_join(metadata_table, by = "sample") %>%
      ggplot(aes(x = .data[[comp_1]], 
                 y = .data[[comp_2]], 
                 fill = {{fill_by}})) + 
      stat_ellipse(type = "norm", geom = "polygon", alpha = 0.2) +
      geom_point(shape=21, size = 5, alpha = 0.85) + 
      scale_fill_viridis(discrete = T, option = "B", begin = 0, end = 0.8) +
      xlab(paste0("Component ",comp_x, " (", round(pca_results$prop_expl_var$X[comp_x]*100,0), "%)")) +
      ylab(paste0("Component ",comp_y, " (", round(pca_results$prop_expl_var$X[comp_y]*100,0), "%)")) +
      theme(axis.text = element_text(size = 14),
            axis.title = element_text(size = 15),
            legend.key.size = unit(0.8, "cm"),
            legend.text = element_text(size = 12),
            legend.title = element_blank())
    
    # Add sample labels
    if (display_sample_id & plot_pca) {
      
      pca_figure <- pca_figure +
        geom_text_repel(aes(label=sample))
      
    }
    
    # Add PCA plot to list
    plot_list$pca_figure <- pca_figure
  }
  
  # Plot variance explained by each components
  if (plot_vareplx) {
    
    var_expl_fig <- tibble(comp = names(pca_results$prop_expl_var$X),
                           prop_var_expl = pca_results$prop_expl_var$X) %>%
      ggplot(aes(x=reorder(comp, desc(prop_var_expl)), y=prop_var_expl*100)) +
      geom_col(color="black") +
      xlab("Principal component") +
      ylab("% Variance explained") +
      theme(axis.text = element_text(size = 14),
            axis.title = element_text(size = 15))
    
    plot_list$var_expl_fig <- var_expl_fig
    
  }
  
  # Plot feature loadings on select components
  if (plot_loadings) {
    
    loading_comps <- paste0("PC", loading_comps)
    
    loadings_df <- rownames_to_column(as.data.frame(pca_results$variates$X), "feature") %>%
      as_tibble() %>% 
      pivot_longer(where(is.numeric), names_to = "comp", values_to = "loading") %>%
      group_by(comp) %>%
      slice_max(abs(loading), n=top_n_features) %>%
      filter(comp %in% loading_comps) 
    
    if (!is.null(feature_symbol_df)) {
      
      assert_that(has_name(feature_symbol_df, "feature"), 
                  msg="feature_symbol_df must contain variable 'feature' to join on")
      
      loadings_df <- loadings_df %>%
        left_join(feature_symbol_df, by = "feature")
      
      loading_plot <- loadings_df %>% 
        ggplot(aes(x = loading, 
                   y = reorder_within({{symbol_col}}, by=abs(loading), within=comp),
                   fill = loading))
    } else({
      loading_plot <- loadings_df %>% 
        ggplot(aes(x = loading, 
                   y = reorder_within(feature, by=abs(loading), within=comp),
                   fill = loading))
    })
    
    loading_plot <- loading_plot + 
      geom_col(color="black") +
      geom_vline(xintercept = 0, color="black") +
      facet_wrap(~comp, scales="free_y") +
      scale_y_reordered() +
      scale_fill_distiller(palette="PiYG", direction=1) +
      xlab("Feature loading") +
      guides(fill="none")+
      theme(axis.title.y = element_blank(),
            axis.text.x = element_text(size = 11),
            axis.title.x = element_text(size = 12))
    
    plot_list$loading_plot <- loading_plot
    
  }
  
  # Return plot list
  if (length(plot_list) > 1) {
    
    plot_list <- wrap_plots(plot_list)
    
    if (!is.null(plot_title)) {
      
      plot_list <- plot_list + 
        plot_annotation(title=plot_title, 
                        theme = theme(plot.title = element_text(size = 15, face = "bold")))
      
    }
    
    return(plot_list)
    
  } else ({
    
    plot_list <- plot_list[[1]]
    
    if (!is.null(plot_title)) {
      
      plot_list <- plot_list +
        labs(title=plot_title) +
        theme(plot.title = element_text(size = 15, face = "bold"))
      
    }
    return(plot_list)
    
  })
}

# Plot with alignment/mapping metadata
alignment_plot <- function(se) {
  
  samples <- colnames(se)
  meta <- metadata(se)
  
  align_plot <- tibble(meta_variable = names(meta$quant),
                       data = map(meta_variable, ~tibble(value = meta$quant[[.x]]))) %>%
    filter(str_detect(tolower(meta_variable), "processed|percent|fragments")) %>%
    nest_mutate(data, sample = samples) %>%
    nest_mutate(data, sample_rank = rank(value)) %>%
    unnest(data) %>%
    ggplot(aes(x=reorder_within(sample, by=value, within=meta_variable), 
               y=value, 
               fill = sample_rank)) +
    geom_col(color="black") +
    scale_x_reordered() +
    facet_wrap(~meta_variable, scales="free") +
    xlab("Sample") +
    guides(fill="none") +
    theme(axis.text.x = element_text(size=10),
          axis.text.y = element_text(size=12),
          axis.title.x = element_text(size=14),
          axis.title.y = element_blank(),
          strip.text = element_text(size = 12))
  
  return(align_plot)
}


