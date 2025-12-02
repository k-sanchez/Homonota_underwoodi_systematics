library(ape)
library(geodist)
library(dplyr) 
library(tibble) 
library(terra)
library(algatr)
library(readr)

#########################
# MMRR: genetic data ----
#########################

# genetic data
cytb <- read.dna("~/proj/Hund_spnov/data_proc/grupo_horrida/cytb_horgroup_al.phy", format = "sequential")
cytb <- cytb[grep("^Hund", rownames(cytb)), ]
# geographic data, filter coords to include only individuals present in cytb
coords <- read_csv("~/proj/Hund_spnov/analisis/landscape/coords.csv") %>% filter(ind %in% rownames(cytb))
# for each locality (unique x, y), keep one random sample
coords_unique <- coords %>% group_by(x, y) %>% slice_sample(n = 1) %>% ungroup()
# filter cytb to keep only those selected individuals
cytb_unique <- cytb[rownames(cytb) %in% coords_unique$ind, ]
# match order between cytb and coords
coords_unique <- coords_unique %>% filter(ind %in% rownames(cytb_unique)) %>% arrange(match(ind, rownames(cytb_unique)))
all(rownames(cytb_unique) == coords_unique$ind) # TRUE?
# genetic distances
dist_cytb <- dist.dna(cytb_unique, model = "TN93") %>% as.matrix()

# Environmental variables
# define bounding box for cropping
bbox <- ext(min(coords_unique$x), max(coords_unique$x), min(coords_unique$y), max(coords_unique$y))
expanded_bbox <- ext(bbox$xmin - 1, bbox$xmax + 1, bbox$ymin - 1, bbox$ymax + 1)
# environmental data
folder <- "~/OneDrive/GIS/capas/WorldClim/wc2.1_30s_bio"
rast_files <- list.files(folder, pattern = "\\.tif$", full.names = TRUE)
clim <- rast(rast_files)
clim_crop <- crop(clim, expanded_bbox)
# reproject to same CRS
clim_proj <- project(clim_crop, "EPSG:4326")
# process
points_spat <- vect(coords_unique, geom = c("x", "y"), crs = "EPSG:4326")
points_env <- terra::extract(clim_proj, points_spat, ID = FALSE)
sum(is.na(points_env)) # missing data?
names(points_env) <- gsub("wc2.1_30s_", "", names(points_env))
# pairwise correlations:
corr <- cor(points_env)
rmv_cor <- caret::findCorrelation(corr, cutoff = 0.8, verbose = FALSE, names = FALSE, exact = TRUE)
points_env <- points_env[, -rmv_cor]
# scale
points_env <- scale(points_env, center = TRUE, scale = TRUE)

# elevation data
dem <- rast("~/OneDrive/GIS/capas/WorldClim/wc2.1_30s_elev.tif")
dem_crop <- crop(dem, expanded_bbox)


#### MMRR analysis ####

# dependent variable:
Y <- dist_cytb
# independent variables:
X <- env_dist(points_env) # env
X[["geodist"]] <- geo_dist(coords_unique[, 2:3], type = "Euclidean") # geo
X[["topodist"]] <- geo_dist(coords_unique[, 2:3], type = "topographic", lyr = dem_crop) # topo

mmrr_gen <- mmrr_run(Y = Y, X = X, nperm = 9999, stdz = TRUE, model = "full")
mmrr_plot(Y, X, mod = mmrr_gen$mod, plot_type = "all", stdz = TRUE) # pdf: 400 * 400 (vars y cov), 300 * 300 (fit) 
mmrr_gen$coeff_df %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>% arrange(desc(abs(estimate)))
#         var estimate     p 95% Lower 95% Upper
# 1  topodist    6.643 0.051     2.348    10.938
# 2   geodist   -6.309 0.057   -10.560    -2.059
# 3     bio_2    0.449 0.006     0.303     0.595
# 4     bio_6   -0.354 0.018    -0.514    -0.193
# 5    bio_12    0.128 0.259    -0.033     0.289
# 6     bio_9   -0.072 0.712    -0.352     0.208
# 7    bio_19   -0.032 0.865    -0.387     0.324
# 8     bio_7    0.022 0.827    -0.104     0.148
# 9 Intercept    0.000 0.050    -0.116     0.116



############################
# MMRR: phenotypic data ----
############################

morpho <- read_csv("~/proj/Hund_spnov/analisis/morfo/allom_outfile.csv") %>% filter(sp != "horrida")
# filter coords to keep only individuals present in both datasets
coords_filt <- coords %>% filter(ind %in% morpho$ind & ind %in% rownames(cytb))
# keep one random sample per locality (unique x, y)
coords_unique <- coords_filt %>% group_by(x, y) %>% slice_sample(n = 1) %>% ungroup()
# subset morpho and cytb to those retained individuals
morpho_unique <- morpho %>% filter(ind %in% coords_unique$ind) %>% arrange(match(ind, coords_unique$ind))
cytb_unique <- cytb[match(coords_unique$ind, rownames(cytb)), ]
# verify that sample order matches between the two matrices
all(rownames(cytb_unique) == morpho_unique$ind) # TRUE?
# morphometric distances (Euclidean)
dist_morpho <- dist(morpho_unique[, -(1:2)]) %>% as.matrix()
# genetic distances
dist_cytb <- dist.dna(cytb_unique, model = "TN93") %>% as.matrix()

# define bounding box for cropping
bbox <- ext(min(coords_filt$x), max(coords_filt$x), min(coords_filt$y), max(coords_filt$y))
expanded_bbox <- ext(bbox$xmin - 1, bbox$xmax + 1, bbox$ymin - 1, bbox$ymax + 1)
# environmental data
clim_crop <- crop(clim, expanded_bbox)
clim_proj <- project(clim_crop, "EPSG:4326")
points_spat <- vect(coords_unique, geom = c("x", "y"), crs = target_crs)
points_env <- terra::extract(clim_proj, points_spat, ID = FALSE)
names(points_env) <- gsub("wc2.1_30s_", "", names(points_env))
points_env <- points_env[, -rmv_cor]
# scale
points_env <- scale(points_env, center = TRUE, scale = TRUE)

# elevation
dem_crop <- crop(dem, expanded_bbox)

#### MMRR analysis ####

# dependent variable:
Y2 <- dist_morpho
# independent variables:
X2 <- env_dist(points_env) # env
X2[["gendist"]] <- dist_cytb # gen
X2[["geodist"]] <- geo_dist(coords_unique[, 2:3], type = "Euclidean") # geo
X2[["topodist"]] <- geo_dist(coords_unique[, 2:3], type = "topographic", lyr = dem_crop) # topo

mmrr_morpho <- mmrr_run(Y = Y2, X = X2, nperm = 9999, stdz = TRUE, model = "full")
mmrr_plot(Y2, X2, mod = mmrr_morpho$mod, plot_type = "all", stdz = TRUE)
mmrr_morpho$coeff_df %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>% arrange(desc(abs(estimate)))
#          var estimate     p 95% Lower 95% Upper
# 1    geodist   -9.815 0.165   -16.286    -3.344
# 2   topodist    9.566 0.188     2.928    16.203
# 3     bio_19    0.308 0.511    -0.386     1.001
# 4      bio_7   -0.266 0.302    -0.472    -0.061
# 5      bio_9   -0.264 0.518    -0.836     0.308
# 6      bio_6   -0.251 0.374    -0.496    -0.006
# 7    gendist    0.069 0.786    -0.172     0.310
# 8      bio_2   -0.049 0.787    -0.250     0.151
# 9     bio_12    0.022 0.843    -0.169     0.214
# 10 Intercept    0.000 0.340    -0.180     0.180