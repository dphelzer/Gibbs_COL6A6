dir.create("Figures", showWarnings = FALSE)
library(readxl)
library(dplyr)
library(stringr)
library(tibble)
library(ggplot2)
library(tidyr)
library(proDA)
library(EnhancedVolcano)
library(pheatmap)
library(ComplexHeatmap)
library(circlize)
library(matrixStats)

# load in data ------------------------------------------------------------
## load in, select fetal, replace 0 with NA, log2

total <- read_xlsx("all fractions summed.xlsx", sheet = 4) |> 
  select(c(Gene, ID, s1_11:s4_45)) |> 
  mutate(across(where(is.numeric), ~na_if(., 0))) |> 
  mutate(across(where(is.numeric), log2))

print(total, width = Inf)

# prepare data ------------------------------------------------------------
## filter out excessive missingness by removing
## genes in <3 samples in at least 1 group
stage_cols <- list(
  s1 = c("s1_11","s1_12","s1_13","s1_14","s1_15","s1_16"),
  s2 = c("s2_21","s2_22","s2_23"),
  s3 = c("s3_31","s3_32","s3_33"),
  s4 = c("s4_41","s4_42","s4_43","s4_44","s4_45")
)

## Count non-NA (i.e., detected) values per stage, per row
presence_counts <- total |> 
  mutate(
    n_s1 = rowSums(!is.na(across(all_of(stage_cols$s1)))),
    n_s2 = rowSums(!is.na(across(all_of(stage_cols$s2)))),
    n_s3 = rowSums(!is.na(across(all_of(stage_cols$s3)))),
    n_s4 = rowSums(!is.na(across(all_of(stage_cols$s4))))
  )

## Filter keep proteins with >=3 detected in at least one stage
total_filt <- presence_counts |> 
  filter(n_s1 >= 3 | n_s2 >= 3 | n_s3 >= 3 | n_s4 >= 3)

## diagnostics
cat("Total proteins before filter:", nrow(total), "\n")
cat("Total proteins after filter:", nrow(total_filt), "\n")
cat("Removed:", nrow(total) - nrow(total_filt), "\n\n")

## Check whether removal is skewed toward small-n stages
presence_counts |> 
  filter(!(n_s1 >= 3 | n_s2 >= 3 | n_s3 >= 3 | n_s4 >= 3)) |> 
  summarise(
    mean_n_s1 = mean(n_s1), mean_n_s2 = mean(n_s2),
    mean_n_s3 = mean(n_s3), mean_n_s4 = mean(n_s4)
  )

## For each retained protein, identify which stage(s) it passed 
## the >=3 threshold
pass_breakdown <- presence_counts |> 
  filter(n_s1 >= 3 | n_s2 >= 3 | n_s3 >= 3 | n_s4 >= 3) |> 
  mutate(
    pass_s1 = n_s1 >= 3,
    pass_s2 = n_s2 >= 3,
    pass_s3 = n_s3 >= 3,
    pass_s4 = n_s4 >= 3
  )

# How many proteins pass each stage
pass_breakdown |> 
  summarise(
    via_s1 = sum(pass_s1),
    via_s2 = sum(pass_s2),
    via_s3 = sum(pass_s3),
    via_s4 = sum(pass_s4),
    total = n()
  )

## how many proteins pass ONLY via s1/s4 (larger groups) 
## vs proteins that pass via s2 and/or s3 (smaller groups) at all
pass_breakdown  |> 
  mutate(
    passes_small_group = pass_s2 | pass_s3,
    passes_large_group_only = (pass_s1 | pass_s4) & !passes_small_group
  ) %>%
  summarise(
    n_passes_via_small_group_s2_or_s3 = sum(passes_small_group),
    n_passes_large_group_only = sum(passes_large_group_only),
    total = n()
  )

## Full breakdown by combination pattern, sorted by frequency
pass_breakdown |> 
  count(pass_s1, pass_s2, pass_s3, pass_s4, sort = TRUE)


# proDA analysis ----------------------------------------------------------
## Drop unnecessary columns before proDA
total_mat <- total_filt |> 
  select(-n_s1, -n_s2, -n_s3, -n_s4)

openxlsx::write.xlsx(total_mat, "log2_total.xlsx")

total_mat <- total_mat |> 
  column_to_rownames("ID") |> 
  select(-Gene) |>
  as.matrix()


## data checking ----
barplot(colSums(is.na(total_mat)),
        ylab = "# missing values",
        xlab = "Sample")

# s1-5 has a ton missing

boxplot(total_mat,
        ylab = "Intensity Distribution",
        xlab = "Sample")

da <- dist_approx(total_mat, by_sample = TRUE, blind = TRUE)

## only works if pheatmap is installed
sel <- c(1:6,   # s1
         7:9,   # s2
         10:12, # s3
         13:17) # s4

plot_mat <- as.matrix(da$mean)[sel, sel]

## Remove diagonal elements
plot_mat[diag(17) == 1] <- NA

## 95% conf interval is approx `sd * 1.96`
uncertainty <- matrix(
  paste0(" ± ",round(as.matrix(da$sd * 1.96)[sel, sel], 1)), 
  nrow=17
  )

pheatmap::pheatmap(plot_mat, 
                   cluster_rows = FALSE, cluster_cols = FALSE,
                   display_numbers= uncertainty,
                   number_color = "black")

saveRDS(da, "distance_res.rds")

## run proDA ----
protein_lookup <- total_filt |> select(ID, Gene)

sample_names <- colnames(total_mat)

stage_map <- case_when(
  str_starts(sample_names, "s1_") ~ 1,
  str_starts(sample_names, "s2_") ~ 2,
  str_starts(sample_names, "s3_") ~ 3,
  str_starts(sample_names, "s4_") ~ 4
)

## each sample as numeric for slope
col_data <- data.frame(
  sample = sample_names,
  stage = stage_map
)

## looks ok?
print(col_data)

## Fit proDA model with stage as numeric covariate
fit <- proDA(
  total_mat,              # intensity data
  design = ~ stage,       # test stage
  col_data = col_data,    # meta data
  reference_level = NULL  # no reference level, 
)                         # look at slope

## check coef for slope
res <- test_diff(fit, contrast = "stage") |>
  as_tibble() |> 
  rename(ID = name) |> 
  left_join(protein_lookup, by = "ID") |> 
  relocate(Gene, ID)

# 5. Inspect results
res <- res |> 
  arrange(adj_pval)

head(res, 20)

## check results
cat("number of significant proteins:", 
  sum(res$adj_pval < 0.05, na.rm = TRUE))
cat("number of significant increasing:", 
    sum(res$adj_pval < 0.05 & res$diff > 0, na.rm = TRUE))
cat("number of significant decreasing:",
    sum(res$adj_pval < 0.05 & res$diff < 0, na.rm = TRUE))

cat("fraction significant:",
    sum(res$adj_pval < 0.05, na.rm = TRUE)/nrow(res)*100)
cat("fraction increasing:", 
    sum(res$adj_pval < 0.05 & res$diff > 0, 
        na.rm = TRUE)/nrow(res)*100)
cat("fraction decreasing:",
    sum(res$adj_pval < 0.05 & res$diff < 0,
        na.rm = TRUE)/nrow(res)*100)

sum(is.na(res$adj_pval))

## save reults ----
saveRDS(fit, "proDA_fit.rds")
openxlsx::write.xlsx(res, "proDA_res.xlsx")

# proDA as factor for pairwise contrasts ----------------------------------
## use stage 1 as reference
col_data <- col_data |> 
  mutate(stage_factor = factor(stage, levels = c(1,2,3,4)))

fit_factor <- proDA(
  total_mat,
  design = ~ stage_factor,
  col_data = col_data
)

result_names(fit_factor)
## intercept is stage 1

## pairwise contrasts ----
res_2v1 <- test_diff(fit_factor, contrast = "stage_factor2")
res_3v1 <- test_diff(fit_factor, contrast = "stage_factor3")
res_4v1 <- test_diff(fit_factor, contrast = "stage_factor4")

res_3v2 <- test_diff(fit_factor, contrast = "stage_factor3 - stage_factor2")
res_4v3 <- test_diff(fit_factor, contrast = "stage_factor4 - stage_factor3")
res_4v2 <- test_diff(fit_factor, contrast = "stage_factor4 - stage_factor2")

## save
add_gene_info <- function(res_df) {
  res_df %>%
    as_tibble() %>%
    rename(ID = name) %>%
    left_join(protein_lookup, by = "ID") %>%
    relocate(Gene, ID) %>%
    arrange(adj_pval)
}

res_2v1 <- add_gene_info(res_2v1)
res_3v1 <- add_gene_info(res_3v1)
res_4v1 <- add_gene_info(res_4v1)
res_3v2 <- add_gene_info(res_3v2)
res_4v3 <- add_gene_info(res_4v3)
res_4v2 <- add_gene_info(res_4v2)

# write all to one Excel file, one tab per comparison
openxlsx::write.xlsx(
  list(
    "Stage2_vs_1" = res_2v1,
    "Stage3_vs_1" = res_3v1,
    "Stage4_vs_1" = res_4v1,
    "Stage3_vs_2" = res_3v2,
    "Stage4_vs_3" = res_4v3,
    "Stage4_vs_2" = res_4v2
  ),
  file = "pairwise_contrasts.xlsx"
)

# plot results ------------------------------------------------------------
res <- read_xlsx("proDA_res.xlsx")

## volcano plot ----

## ECM annotations
ECM_annotation <- read_xlsx(
  "Hansen lab protein annotations with notes.xlsx",
  sheet = 1
  ) |> select(`Gene Name`) |> 
  deframe()

keyvals <- ifelse(res$Gene %in% ECM_annotation, "firebrick", "grey90")
names(keyvals) <- ifelse(res$Gene %in% ECM_annotation, "ECM", "Other")

# genes to label
genes_to_label <- c("COL6A6")

p <- EnhancedVolcano(
  res,
  x = "diff",
  y = "adj_pval",
  lab = res$Gene,
  selectLab = genes_to_label,
  colCustom = keyvals,
  colAlpha = 0.5,
  pCutoff = 0.05,
  FCcutoff = 0,  
  cutoffLineType = "dashed",
  cutoffLineWidth = 0.35,
  labSize = 2,
  title = NULL,
  subtitle = NULL,
  pointSize = 0.1,
  caption = NULL,
  drawConnectors = FALSE,
  boxedLabels = FALSE,
  gridlines.major = FALSE,
  gridlines.minor = FALSE,
  ylim = c(0,max(-log10(res$adj_pval))),
  xlim = c(-max(abs(res$diff)), max(res$diff)),
  shape = 16,
  xlab = "Slope",
  ylab = bquote(~-log[10] ~ italic(P)),
  axisLabSize = 8,
  raster = FALSE # manually set for higher resolution below
) +
  theme(
    panel.background = element_blank(),
    panel.grid = element_blank(),
    axis.text = element_text(size = 8, colour = "black", face = "bold"),
    axis.title = element_text(size = 8, colour = "black", face = "bold"),
    axis.ticks = element_line(linewidth = 0.35, colour = "black"),
    axis.line = element_line(linewidth = 0.35, colour = "black"),
    axis.ticks.length = unit(0.1, "cm"),
    legend.position = "none"
  )


## rasterize points at high resolution
point_layer_idx <- which(sapply(p$layers, function(l) "GeomPoint" %in% class(l$geom)))
p$layers[[point_layer_idx]] <- ggrastr::rasterise(p$layers[[point_layer_idx]], dpi = 1200)

ggsave(
  "volcano_plot.svg",
  plot = p,
  width = 5, height = 5,      
  dpi = 600,
  units = "cm"
)

## distance on stages ----
d <- readRDS("distance_res.rds")

mds <- cmdscale(d$mean, k = 2)
mds_df <- data.frame(mds, sample = rownames(mds)) |> 
  mutate(stage = as.numeric(substr(sample, 2, 2)))

## dim red plot
ggplot(
  mds_df, 
  aes(x = X1, y = X2, color = factor(stage))
  ) +
  geom_point(size = 2, shape = 19) +
  labs(x = "MDS1", y = "MDS2", color = "Stage") +
  theme(
    panel.background = element_blank(),
    panel.grid = element_blank(),
    axis.text = element_text(size = 8, face = "bold", colour = "black"),
    axis.title = element_text(size = 8, face = "bold", colour = "black"),
    axis.line = element_line(linewidth = 0.35, colour = "black"),
    axis.ticks = element_line(linewidth = 0.35, colour = "black"),
    axis.ticks.length = unit(0.1, "cm"),
    legend.position = "none",
    aspect.ratio = 1
  )

ggsave("Figures/mds.svg", height = 5.5, width = 5.5, units = "cm")

## heatmap of top genes ----
## load DE results
res_2v1 <- read_excel("pairwise_contrasts.xlsx",
                      sheet = 1)
res_3v1 <- read_excel("pairwise_contrasts.xlsx",
                      sheet = 2)
res_4v1 <- read_excel("pairwise_contrasts.xlsx",
                      sheet = 3)
res_3v2 <- read_excel("pairwise_contrasts.xlsx",
                      sheet = 4)
res_4v3 <- read_excel("pairwise_contrasts.xlsx",
                      sheet = 5)
res_4v2 <- read_excel("pairwise_contrasts.xlsx",
                      sheet = 6)

## top 20 proteins per stage based on pairwise contrasts
get_stage_markers <- function(contrast_list, directions, n = 20) {
  
  filtered <- purrr::map2(contrast_list, directions, function(df, dir) {
    df %>%
      filter(if (dir == "up") diff > 0 else diff < 0) %>%
      select(Gene, ID, diff, adj_pval)
  })
  
  merged <- filtered[[1]] %>%
    inner_join(filtered[[2]], by = c("Gene","ID"), suffix = c("_1","_2")) %>%
    inner_join(filtered[[3]] %>% rename(diff_3 = diff, adj_pval_3 = adj_pval), by = c("Gene","ID"))
  
  merged %>%
    mutate(mean_padj = (adj_pval_1 + adj_pval_2 + adj_pval_3) / 3) %>%
    arrange(mean_padj) %>%
    slice_head(n = n)
}

stage1_top <- get_stage_markers(
  list(res_2v1, res_3v1, res_4v1),
  directions = c("down", "down", "down")
) %>% mutate(marker_stage = "Stage 1")

stage2_top <- get_stage_markers(
  list(res_2v1, res_3v2, res_4v2),
  directions = c("up", "down", "down")
) %>% mutate(marker_stage = "Stage 2")

stage3_top <- get_stage_markers(
  list(res_3v1, res_3v2, res_4v3),
  directions = c("up", "up", "down")
) %>% mutate(marker_stage = "Stage 3")

stage4_top <- get_stage_markers(
  list(res_4v1, res_4v2, res_4v3),
  directions = c("up", "up", "up")
) %>% mutate(marker_stage = "Stage 4")

all_markers <- bind_rows(stage1_top, stage2_top, stage3_top, stage4_top) %>%
  distinct(Gene, ID, .keep_all = TRUE) %>%
  arrange(marker_stage)

table(all_markers$marker_stage) 

## build heatmap
stage_order <- c(
  "s1_11","s1_12","s1_13","s1_14","s1_15","s1_16",
  "s2_21","s2_22","s2_23",
  "s3_31","s3_32","s3_33",
  "s4_41","s4_42","s4_43","s4_44","s4_45"
)

annotation_col <- data.frame(
  Stage = factor(as.numeric(substr(stage_order, 2, 2))),
  row.names = stage_order
)

# check duplicates first
sum(duplicated(all_markers$Gene))

# none

# build intensity matrix
mat <- total_filt %>%
  filter(ID %in% all_markers$ID) %>%
  column_to_rownames("ID") %>%
  select(-Gene) %>%
  as.matrix()

# reorder rows to match all_markers order
mat <- mat[all_markers$ID, ]
rownames(mat) <- all_markers$Gene

# order columns by stage
mat <- mat[, stage_order]

mat_scaled <- t(scale(t(mat)))

rdbu_colors <- rev(RColorBrewer::brewer.pal(9, "RdBu"))
col_fun <- colorRamp2(seq(-2, 2, length.out = 9), rdbu_colors)

row_split <- factor(all_markers$marker_stage, levels = c("Stage 1","Stage 2","Stage 3","Stage 4"))
col_split <- factor(annotation_col$Stage, levels = c(1,2,3,4))

ht <- Heatmap(
  mat_scaled,
  col = col_fun,
  name = "z-score",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_split = row_split,
  column_split = col_split,
  row_gap = unit(1, "mm"),
  column_gap = unit(1, "mm"),
  show_column_names = FALSE,
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 5),
  rect_gp = gpar(col = "black", lwd = 0.35),
  border = TRUE,
  na_col = "grey80",
  use_raster = TRUE,
  raster_quality = 5,
  raster_device = "png",
  row_title = NULL,
  column_title = NULL,
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 8, fontface = "bold"),
    labels_gp = gpar(fontsize = 8)
  )
)

pdf("Figures/heatmap_complexheatmap.pdf", 
    width = 2.5, 
    height = 4.7)
draw(ht)
dev.off()

## heatmap only ECM proteins ----

# filter each contrast result to ECM genes only, before ranking
res_2v1_ecm <- res_2v1 %>% filter(Gene %in% ECM_annotation)
res_3v1_ecm <- res_3v1 %>% filter(Gene %in% ECM_annotation)
res_4v1_ecm <- res_4v1 %>% filter(Gene %in% ECM_annotation)
res_3v2_ecm <- res_3v2 %>% filter(Gene %in% ECM_annotation)
res_4v3_ecm <- res_4v3 %>% filter(Gene %in% ECM_annotation)
res_4v2_ecm <- res_4v2 %>% filter(Gene %in% ECM_annotation)

# same marker logic, now on ECM-only subset
stage1_top_ecm <- get_stage_markers(
  list(res_2v1_ecm, res_3v1_ecm, res_4v1_ecm),
  directions = c("down", "down", "down")
) %>% mutate(marker_stage = "Stage 1")

stage2_top_ecm <- get_stage_markers(
  list(res_2v1_ecm, res_3v2_ecm, res_4v2_ecm),
  directions = c("up", "down", "down")
) %>% mutate(marker_stage = "Stage 2")

stage3_top_ecm <- get_stage_markers(
  list(res_3v1_ecm, res_3v2_ecm, res_4v3_ecm),
  directions = c("up", "up", "down")
) %>% mutate(marker_stage = "Stage 3")

stage4_top_ecm <- get_stage_markers(
  list(res_4v1_ecm, res_4v2_ecm, res_4v3_ecm),
  directions = c("up", "up", "up")
) %>% mutate(marker_stage = "Stage 4")

all_markers_ecm <- bind_rows(stage1_top_ecm, stage2_top_ecm, stage3_top_ecm, stage4_top_ecm) %>%
  distinct(Gene, ID, .keep_all = TRUE) %>%
  arrange(marker_stage)

table(all_markers_ecm$marker_stage)

# check duplicates before using Gene as rowname
sum(duplicated(all_markers_ecm$Gene))

# build intensity matrix (ECM markers only)
mat_ecm <- total_filt %>%
  filter(ID %in% all_markers_ecm$ID) %>%
  column_to_rownames("ID") %>%
  select(-Gene) %>%
  as.matrix()

mat_ecm <- mat_ecm[all_markers_ecm$ID, ]
rownames(mat_ecm) <- all_markers_ecm$Gene
mat_ecm <- mat_ecm[, stage_order]

mat_ecm_scaled <- t(scale(t(mat_ecm)))

row_split_ecm <- factor(all_markers_ecm$marker_stage, levels = c("Stage 1","Stage 2","Stage 3","Stage 4"))

ht_ecm <- Heatmap(
  mat_ecm_scaled,
  col = col_fun,
  name = "z-score",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_split = row_split_ecm,
  column_split = col_split,
  row_gap = unit(0.5, "mm"),
  column_gap = unit(0.5, "mm"),
  show_column_names = FALSE,
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 5),
  rect_gp = gpar(col = "black", lwd = 0.35),
  border = TRUE,
  na_col = "grey80",
  use_raster = TRUE,
  raster_quality = 30,
  raster_device = "CairoPNG",
  row_title = NULL,
  column_title = NULL,
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 8, fontface = "bold"),
    labels_gp = gpar(fontsize = 8)
  )
)

pdf("Figures/heatmap_complexheatmap_ECM.pdf", 
    width = 2.3, 
    height = 4.5)
draw(ht_ecm)
dev.off()
