###########
# Maps ----
###########

library(elevatr)
library(reshape)
library(grDevices)
library(rnaturalearth)
library(sf)
library(terra)
library(ggplot2)
library(ggpubfigs)
library(cowplot)
setwd("~/proj/Hund_spnov/")

# coords
data <- read.csv("coords.csv")
data_und <- data[data$sp %in% c("H_underwoodi", "H_underwoodi_spnov"), ]
biblio <- read.delim("coords_Hund_biblio.csv", sep = "\t", header = TRUE) # additional locality data (taken from Sánchez et al. 2020, Cuad Herpetol)
countries <- ne_countries(scale = "medium", returnclass = "sf")
prov_arg <- ne_states(country = "Argentina", returnclass = "sf")

bbox <- st_bbox(st_as_sf(data_und, coords = c("lon", "lat"), crs = 4326))
expanded_bbox <- bbox
expanded_bbox["xmin"] <- bbox["xmin"] - 1.5
expanded_bbox["xmax"] <- bbox["xmax"] + 1.5
expanded_bbox["ymin"] <- bbox["ymin"] - 1.5
expanded_bbox["ymax"] <- bbox["ymax"] + 1.5
map <- st_crop(countries, expanded_bbox)

bbox_coords <- matrix(c(
  expanded_bbox["xmin"], expanded_bbox["ymin"],
  expanded_bbox["xmin"], expanded_bbox["ymax"],
  expanded_bbox["xmax"], expanded_bbox["ymax"],
  expanded_bbox["xmax"], expanded_bbox["ymin"],
  expanded_bbox["xmin"], expanded_bbox["ymin"]
  ), ncol = 2, byrow = TRUE)
bbox_polygon <- st_as_sf(st_sfc(st_polygon(list(bbox_coords)), crs = st_crs(4326)))
# get elevation data
elev <- get_elev_raster(locations = bbox_polygon, z = 7, prj = st_crs(4326)$proj4string)
elev_terra <- rast(elev)
elev_clipped <- mask(elev_terra, vect(map))
elevation_df <- as.data.frame(elev_clipped, xy = TRUE, na.rm = TRUE)
colnames(elevation_df) <- c("lon", "lat", "elevation")

elevation_breaks <- quantile(elevation_df$elevation, probs = seq(0, 1, length.out = 6))
elevation_cols <- c("#AAD7A0", "#8CBE7D", "#F5E6B9", "#DCB48C", "#9B7D64")
elevation_df$elevation_cat <- cut(
  elevation_df$elevation,
  breaks = elevation_breaks,
  include.lowest = TRUE
  )

# Plot
map_plot <- ggplot() +
  # alt
  geom_raster(data = elevation_df, aes(x = lon, y = lat, fill = elevation_cat)) +
  scale_fill_manual(values = elevation_cols) +
  # arg
  geom_sf(data = countries, fill = NA, linewidth = 1) +
  # prov
  geom_sf(data = prov_arg, fill = NA, linetype = "dashed", linewidth = 0.5) +
  # crop the map to bounding box
  coord_sf(xlim = c(expanded_bbox["xmin"], expanded_bbox["xmax"]),
           ylim = c(expanded_bbox["ymin"], expanded_bbox["ymax"]),
           expand = FALSE) +
  # add biblio points behind data
  geom_point(
    data = biblio,
    aes(x = lon, y = lat),
    shape = 21,
    fill = "darkgray",
    color = "black",
    size = 1.5
  ) +
  # add data points
  geom_point(data = data_und, aes(x = lon, y = lat, color = factor(sp)), size = 3) +
  scale_color_manual(values = c("#004488", "#BB5566"), name = "lineage") +
  theme(
    axis.text = element_text(family = "CMU Sans Serif", colour="black", size = 12),
    axis.title = element_text(family = "CMU Sans Serif", colour="black", size = 14),
    panel.background = element_rect(fill = "lightsteelblue2"),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.5),
    panel.grid.minor = element_line(colour="grey90", linewidth = 0.5),
    panel.grid.major = element_line(colour="grey90", linewidth = 0.5),
    legend.text = element_text(family = "CMU Sans Serif", size = 12),
    legend.title = element_blank(),
    legend.key.size = unit(0.7, "cm"),
    legend.position = "right"
  )

map_plot # SVG: 500 * 500


#### Subset map

library(dplyr)

und <- sf::st_read("~/OneDrive/GIS/capas/IUCN_shapefiles/Homonota/underwoodi/data_0.shp")
fas <- sf::st_read("~/OneDrive/GIS/capas/IUCN_shapefiles/Homonota/fasciata/data_0.shp")
outline <- st_union(countries)
# get individual bounding boxes
bb_und <- st_bbox(und)
bb_fas <- st_bbox(fas)
# combine into one bounding box
bb <- sf::st_bbox(c(
  xmin = min(bb_und["xmin"], bb_fas["xmin"]),
  ymin = min(bb_und["ymin"], bb_fas["ymin"]),
  xmax = max(bb_und["xmax"], bb_fas["xmax"]),
  ymax = max(bb_und["ymax"], bb_fas["ymax"])
  ), crs = st_crs(und))

# add additional type localities to data
data <- data %>%
  add_row(sp = "H_undTL", lon = -68.054820, lat = -30.110290) %>%
  add_row(sp = "H_itambere", lon = -57.29668, lat = -26.24884) %>%
  add_row(sp = "H_horridaTL", lon = -68.89579827082056, lat = -32.85253822799826)

inset_plot <- ggplot() +
  geom_sf(data = outline, fill = "#f0f0f0", linewidth = 1) +
  geom_sf(data = und, fill = NA, color = "black", linewidth = 0.6) +
  geom_sf(data = fas, fill = NA, color = "black", linewidth = 0.6) +
  # add sample points with species-specific shapes
  geom_point(data = data, aes(x = lon, y = lat, shape = sp), size = 5, color = "black", fill = "white") +
  scale_shape_manual(values = c(
    H_itambere = 0,
    H_undTL = 1,
    H_horridaTL = 1,
    H_marthae = 2,
    H_septentrionalis = 5
    )) +
  coord_sf(
    xlim = c(bb["xmin"] - 2, bb["xmax"] + 2),
    ylim = c(bb["ymin"] - 2, bb["ymax"] + 2),
    expand = FALSE
    ) +
  theme(
    axis.text = element_text(family = "CMU Sans Serif", colour="black", size = 12),
    axis.title = element_text(family = "CMU Sans Serif", colour="black", size = 14),
    panel.background = element_rect(fill = "lightsteelblue2"),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.5),
    panel.grid.minor = element_line(colour="grey90", linewidth = 0.5),
    panel.grid.major = element_line(colour="grey90", linewidth = 0.5),
    legend.text = element_text(family = "CMU Sans Serif", size = 12),
    legend.title = element_blank(),
    legend.key.size = unit(0.7, "cm"),
    legend.position = "right"
    )
inset_plot

#### Interactive map ####

library(leaflet)
library(sf)
data <- read.csv("coords_under.csv")
localities <- st_as_sf(data, coords = c("lon", "lat"), crs = 4326)
m <- leaflet(localities) %>%
        addProviderTiles(providers$Esri.WorldStreetMap) %>%
        addCircleMarkers(
                radius = 5,
                color = "blue",
                fillColor = "yellow",
                fillOpacity = 0.7,
                label = ~as.character(data$voucher),
                clusterOptions = markerClusterOptions())
htmlwidgets::saveWidget(m, file = "~/proj/Hund_spnov/map.html")
