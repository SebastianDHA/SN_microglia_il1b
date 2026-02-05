source("scripts/SN_microglia_il1b_072024_common_functions.R")
##=========================================================================
# Set tximeta cache directory
setTximetaBFC("output/salmon/tximeta")

# make linked transcriptome for tximeta based on GTF/FASTA files from refgenie partial SA Salmon index used during mapping, see
# http://refgenomes.databio.org/v3/assets/splash/79168fd950d561cf5ce454dd27593c0af429b32cddce5ce9/salmon_partial_sa_index?tag=default
makeLinkedTxome(indexDir = "output/salmon/default/",
                source = "Ensembl",
                organism = "Rattus norvegicus",
                genome = "Rnor_6.0",
                release = "6.0",
                fasta = c("http://awspds.refgenie.databio.org/refgenomes.databio.org/79168fd950d561cf5ce454dd27593c0af429b32cddce5ce9/fasta_txome__default/79168fd950d561cf5ce454dd27593c0af429b32cddce5ce9.fa",
                          "http://awspds.refgenie.databio.org/refgenomes.databio.org/79168fd950d561cf5ce454dd27593c0af429b32cddce5ce9/fasta__default/79168fd950d561cf5ce454dd27593c0af429b32cddce5ce9.fa"),
                gtf = "http://awspds.refgenie.databio.org/refgenomes.databio.org/79168fd950d561cf5ce454dd27593c0af429b32cddce5ce9/ensembl_gtf__default/79168fd950d561cf5ce454dd27593c0af429b32cddce5ce9.gtf.gz"
)

##=========================================================================
# Source cleaned experimental metadata
source("scripts/SN_microglia_il1b_072024_experimental_metadata.R")

# Construct coldata data frame for tximeta with required columns names (sample ID) & files (path to quant.sf file)
coldata <- tibble(names = str_extract(dir("output/salmon/mapped_reads/"), "[0-9]+"),
           files = file.path("output/salmon/mapped_reads", dir("output/salmon/mapped_reads/"), "quant.sf")) %>%
  left_join(exp_design, by = c("names" = "sample"))

##=========================================================================
# Quantified transcript import with automatic metadata with tximeta (useHub = F to use linked GTF of txome above)
gse <- tximeta(coldata = coldata, type = "salmon", useHub = F)

# Summarize transcript level abundance/count data to the gene-level for DEA
# NB: the function produces two identical columns symbol & gene_name
gse <- summarizeToGene(gse, countsFromAbundance="lengthScaledTPM")

# Add additional RefSeq, NCBI Entrez ID, & Ensembl ID identifiers using org.Rn.eg.db
gse <- addIds(gse, "REFSEQ", gene=TRUE)
gse <- addIds(gse, "ENTREZID", gene=TRUE)
gse <- addIds(gse, "ENSEMBL", gene=TRUE)

##=========================================================================
# Create DGEList object for DEA using EdgeR
dge <- DGEList(assays(gse)[["counts"]], samples = colData(gse), genes = rowData(gse))

# Create Limma design & Contrasts using custom create_design_contrasts function
design_contrasts <- create_design_contrasts(exp_design,
                                 sample_names="sample",
                                 experimental_covariates=c("virus", "intervention"),
                                 technical_covariates = c("study", "low_quantity"),
                                 make_pairwise_contrasts=T,
                                 main_effect_contrasts = c("virus", "intervention"),
                                 technical_contrasts = c("study", "low_quantity"))
design <- design_contrasts$design
contr.matrix <- design_contrasts$contrasts

# Filter out pseudogenes based on biotype
# Filters out 1620
dge <- dge[!str_detect(dge$genes$gene_biotype, "pseudogene"),,
           keep.lib.sizes=FALSE]

# Filter for genes with CPM >= min.count in n samples (>=min.prop of the smallest group) & >= min.total.count across all samples
# Filters out a further 6877 genes (check dim(dge) before and after filtering)
dge <- dge[filterByExpr(dge, 
                        design, 
                        min.count = 10, 
                        min.total.count = 15,
                        min.prop = 0.7),, 
           keep.lib.sizes=FALSE]

# Compute effective library sizes using edgeR TMM method for use with Voom
# Run voomWithQualityWeights to get additional sample-specific weights to account for outlier samples
dge <- calcNormFactors(dge, method = "TMM")
dge <- voomWithQualityWeights(dge, design=design, save.plot = T)

# Fit model with "robust=TRUE" to account for outlier gene variances
vfit <- lmFit(dge, design)
vfit <- contrasts.fit(vfit, contrasts=contr.matrix)
efit <- eBayes(vfit, robust = T)

# Additional reading regarding means of protecting against outlier samples
# lmFit(method="robust") motivation:
# https://stat.ethz.ch/pipermail/bioconductor/2014-June/059977.html
# https://support.bioconductor.org/p/39631/
# voomWithQualityWeights motivation:
# https://support.bioconductor.org/p/9144131/

##=========================================================================
# Extract DEA results into nested tibble
# Remove empty columns, clean column names, & drop redundant column "symbol"; sort by FDR
# Add global FDR adjusting for the number of contrasts (excl. technical contrasts), join with contrasts table
dea_results_master <- tibble(contrast_label = colnames(efit$contrasts),
                             results = map(contrast_label, 
                                           function(.x) 
                                             as_tibble(
                                               topTable(efit, 
                                                        coef = .x, 
                                                        number = Inf)))) %>%
  mutate(results = map(results, function(.x) remove_empty(.x, "cols"))) %>%
  mutate(results = map(results, function(.x) select(.x, -symbol))) %>%
  mutate(results = map(results, function(.x) clean_names(.x))) %>%
  mutate(results = map(results, function(.x) arrange(.x, adj_p_val))) %>%
  full_join(design_contrasts$contrasts_table, by = "contrast_label") %>%
  group_by(contrast_type == "technical_covariate") %>%
  group_split(.keep=F) %>%
  map(function(df) {
    
    if (!any(df$contrast_type == "technical_covariate")) {
      
    unnest(df, results) %>%
      mutate(global_adj_p_val = p.adjust(p_value, method="fdr"), .after = adj_p_val) %>%
      nest(.by = colnames(design_contrasts$contrasts_table), .key="results")
      
    } else {nest_mutate(df, results, global_adj_p_val = NA)}
    
  }) %>%
  list_rbind() %>%
  relocate(c(contrast_label, results))

##=========================================================================
# Pathway analyses
# GSEA with species-specific (R nor.) ENSEMBL ID & log FCs weighted by -log p-value for each contrast
# Gene Ontology (GO)
gsea_results_master <- dea_results_master %>%
  select(contrast_label, results) %>%
  nest_select(results, ensembl, refseq, log_fc, p_value) %>%
  nest_filter(results, !str_detect(refseq, "XM")) %>%
  nest_mutate(results, weighted_fc = log_fc*-log10(p_value)) %>%
  nest_select(results, -log_fc, -p_value, -refseq) %>%
  nest_arrange(results, desc(weighted_fc)) %>%
  filter(!contrast_label %in%
           filter(dea_results_master, contrast_type == "technical_covariate")$contrast_label) %>%
  mutate(results = map(results, ~deframe(.x))) %>%
  mutate(results = map(results, function(ls)
  {gseGO(geneList=ls,
         ont ="ALL",
         keyType = "ENSEMBL",
         minGSSize = 20,
         maxGSSize = 500,
         pvalueCutoff = 0.05,
         verbose = TRUE,
         OrgDb = "org.Rn.eg.db",
         pAdjustMethod = "BH",
         eps = 1e-100,
         seed = T,
         nPermSimple = length(ls))}))

# Extract results data frame from gseaResult objects by contrast
# Add new column with gene symbols mapped to core_enrichment feature strings using gene metadata
gsea_results_df <- gsea_results_master %>%
  mutate(results = map(results, ~as_tibble(.x))) %>%
  unnest(results) %>%
  add_symbol_to_path(.,
                   path_feature_col = core_enrichment,
                   path_id = Description,
                   symbol_df = as_tibble(rowData(gse)),
                   feature_id_col = gene_id,
                   feature_symbol_col = gene_name) %>%
  nest(.by = "contrast_label", .key = "results")

##=========================================================================
# Write results to output directory
# Create directory to store results if not exists
if (!file.exists("output/R/results")) {
  dir.create("output/R/results", recursive = T)
}

# Query whether to write DEA results to file
if (menu(c("Yes", "No"), title="Write DEA results & metadata to file?") == 1) {
  
  # Write individual result tibbles to csv
  dea_results_master %>%
    mutate(filepath = paste0("output/R/results/DEAresults_", contrast_label, ".csv")) %>%
    select(results, filepath) %>%
    group_by(filepath) %>%
    unnest(results) %>%
    group_split() %>%
    map(function(df) write_csv(select(df, -filepath), file = unique(df$filepath)))
  
  # Write contrast table & cleaned experimental design
  write_csv(design_contrasts$contrasts_table, file = "output/R/results/contrasts_table.csv")
  write_csv(exp_design, file = "output/R/results/exp_design.csv")
  
  # Write loaded packages to csv in alphabetical order
  tibble(package = names(sessionInfo()$otherPkgs),
         version = map(package, ~packageVersion(.x))) %>%
    unnest(version) %>%
    arrange(tolower(package)) %>%
    gt() %>%
    gtsave("output/R/results/loaded_packages.docx")
  
}

# Query whether to write GSEA results to file
if (menu(c("Yes", "No"), title="Write GSEA results to file?") == 1) {
  
  # Write individual result tibbles to csv
  gsea_results_df %>%
    unnest(results) %>%
    mutate(filepath = paste0("output/R/results/GSEAresults_", contrast_label, ".csv")) %>%
    group_by(filepath) %>%
    group_split() %>%
    map(function(df) write_csv(select(df, -filepath), file = unique(df$filepath)))
  
}

