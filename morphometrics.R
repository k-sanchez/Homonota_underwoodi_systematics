##########################
# Phenotypic analyzes ----
##########################

setwd("~/proj/Hund_spnov/analisis/morfo/")
# remotes::install_github("phytomosaic/ecole")
# devtools::install_github("chankinonn/GroupStruct")
library(dplyr)
library(ggplot2)
library(GroupStruct)
library(ggfortify)
library(ecole)
library(cowplot)
library(ggplotify)

# Data formatting

pheno_raw <- read.csv("~/proj/Hund_spnov/data_proc/pheno_raw.csv")
linear_raw <- pheno_raw[, 1:15]
merist_raw <- pheno_raw[, c(1,2, 16:20)]
# explore variability with boxplot
ggplot(pheno_raw, aes(x = sp, y = DIO)) + geom_violin() + geom_boxplot(width = 0.1, outlier.shape = NA)


#### Allometric body size correction ####
# remove any columns other than species/population and morphological variables

linear_allom <- allom(linear_raw[, -1], type = "species") # rename before running the next line to avoid overwriting
# function to normalize the meristic dataset
min_max_norm <- function(x) {
  (x - min(x)) / (max(x) - min(x))
  }
merist_norm <- as.data.frame(lapply(merist_raw[, -(1:2)], min_max_norm))


######################################################
#### PCA + PC pairwise biplots + contributions #######
######################################################

library(ggplot2)
library(ggfortify)
library(factoextra)
library(patchwork)
library(vegan)

# Colors and fonts
color_vals <- c("horrida" = "#4daf4a",
                "underwoodi_spnov" = "#e41a1c",
                "underwoodi" = "#377eb8")
base_font <- "CMU Sans Serif"

# Load allometric-corrected linear data
linear_allom <- read.csv("~/proj/Hund_spnov/analisis/morfo/allom_all.csv")

# Combine with normalized meristic data
combined_data <- cbind(linear_allom[, -1], merist_norm)

# Run PCA
pca_comb <- prcomp(combined_data, scale. = TRUE)
var_comb <- summary(pca_comb)$importance
pcs_over5 <- which(var_comb["Proportion of Variance", ] > 0.05)

# Create dataframe of selected PCs
df_pca_comb <- data.frame(sp = linear_raw[, 2], pca_comb$x[, pcs_over5])

# Generate all pairwise PC combinations
pc_pairs <- combn(pcs_over5, 2, simplify = FALSE)

# Create biplots for each pair
biplots <- lapply(pc_pairs, function(pair) {
  autoplot(pca_comb,
           data = df_pca_comb,
           colour = "sp",
           frame = TRUE,
           frame.alpha = 0,
           x = pair[1],
           y = pair[2]) +
    theme_classic(base_family = base_font) +
    scale_color_manual(values = color_vals) +
    theme(legend.position = "none")
})

# Create fviz_contrib plots for each retained PC
# Trait origin: linear (first N), meristic (remaining)
n_linear <- ncol(linear_allom[, -1])
var_names <- colnames(combined_data)
trait_type <- c(rep("linear", n_linear), rep("meristic", ncol(combined_data) - n_linear))
names(trait_type) <- var_names
# Custom colors
fill_colors <- c("linear" = "grey60", "meristic" = "grey20")
# Create vertically oriented, sorted contrib barplots
contrib_plots <- lapply(pcs_over5, function(pc) {
  contrib_df <- get_pca_var(pca_comb)$contrib[, pc, drop = FALSE]
  contrib_df <- as.data.frame(contrib_df)
  contrib_df$variable <- rownames(contrib_df)
  contrib_df$trait_type <- trait_type[contrib_df$variable]

  top_vars <- contrib_df %>%
    arrange(desc(!!sym(colnames(contrib_df)[1]))) %>%
    slice_head(n = 10)

  # Order variables by descending contribution
  top_vars$variable <- factor(top_vars$variable, levels = top_vars$variable)

  ggplot(top_vars, aes(x = variable, y = !!sym(colnames(top_vars)[1]), fill = trait_type)) +
    geom_col(width = 0.7) +
    scale_fill_manual(values = fill_colors) +
    theme_classic(base_family = base_font) +
    labs(title = paste("Top 10 contributors to PC", pc),
         y = "contribution (%)", x = NULL) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "none"
    )
})

# Stack contribution plots vertically
contrib_stack <- wrap_plots(contrib_plots, ncol = 1)

# Wrap biplots in a 2-column grid
biplot_grid <- wrap_plots(biplots, ncol = 2)

# Stack contribution plots vertically
contrib_stack <- wrap_plots(contrib_plots, ncol = 1)

# Combine: biplot grid (left) | contribs stacked (right)
(biplot_grid | contrib_stack) + plot_layout(widths = c(2, 1)) # PDF 800 x 600


######################################################
###################
#### PERMANOVA ####
###################

# Helper function to select PCs > 5% and return the data frame
select_pcs_over5 <- function(pca_obj, group_vector) {
  importance <- summary(pca_obj)$importance
  pcs_to_keep <- which(importance["Proportion of Variance", ] > 0.05)
  df <- data.frame(sp = group_vector, pca_obj$x[, pcs_to_keep, drop = FALSE])
  return(df)
}

# Recalculate and select >5% PCs for each dataset

## LINEAR
pca_lin <- prcomp(linear_allom[, -1], scale. = TRUE)
df_pca_lin <- select_pcs_over5(pca_lin, linear_raw[, 2])
permanova_pairwise(vegdist(df_pca_lin[, -1], method = "euclidean"), df_pca_lin$sp, permutations = 9999)
#                            pairs  SumOfSqs   F.Model         R2   pval  p.adj
# 1 underwoodi vs underwoodi_spnov  13.34327  2.652675 0.08945819 0.0878 0.2634
# 2          underwoodi vs horrida  90.38590 11.040372 0.33414793 0.0014 0.0042
# 3    underwoodi_spnov vs horrida 143.78638 12.189402 0.39081871 0.0020 0.0060
## MERISTIC
pca_mer <- prcomp(merist_norm, scale. = TRUE)
df_pca_mer <- select_pcs_over5(pca_mer, merist_raw$sp)
permanova_pairwise(vegdist(df_pca_mer[, -1], method = "euclidean"), df_pca_mer$sp, permutations = 9999)
#                            pairs  SumOfSqs  F.Model         R2   pval  p.adj
# 1 underwoodi vs underwoodi_spnov  5.160566 1.129706 0.04016059 0.3296 0.9888
# 2          underwoodi vs horrida 20.921747 5.658089 0.20457268 0.0003 0.0009
# 3    underwoodi_spnov vs horrida 14.570750 2.673725 0.12336250 0.0397 0.1191
## COMBINED
# Already defined earlier as df_pca_comb from >5% PCs
permanova_pairwise(vegdist(df_pca_comb[, -1], method = "euclidean"), df_pca_comb$sp, permutations = 9999)
#                            pairs  SumOfSqs  F.Model         R2   pval  p.adj
# 1 underwoodi vs underwoodi_spnov  14.60219  1.81774 0.06307711 0.1533 0.4599
# 2          underwoodi vs horrida 109.00593 10.78248 0.32890991 0.0010 0.0030
# 3    underwoodi_spnov vs horrida 155.21982 10.19768 0.34926341 0.0011 0.0033