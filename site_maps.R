# install.packages(c("sf","dplyr","ggplot2","maptiles","tidyterra","ggspatial"))
library(sf)
library(dplyr)
library(ggplot2)
library(maptiles)
library(tidyterra)
library(ggspatial)

# --- 0) Prepare your data ------------------------------------------------------
# If your columns are named differently, uncomment and edit this line:
# plots_df <- plots_df %>% rename(lon = Longitude, lat = Latitude)

plots_df <- plots_df %>%
  mutate(
    site = trimws(site),
    lon  = as.numeric(lon),
    lat  = as.numeric(lat)
  )

# Auto-fix any swapped coords (prevents "invalid longlat bbox" warnings)
swap_idx <- which((plots_df$lat > 90 | plots_df$lat < -90) & abs(plots_df$lon) <= 90)
if (length(swap_idx)) {
  tmp <- plots_df$lon[swap_idx]
  plots_df$lon[swap_idx] <- plots_df$lat[swap_idx]
  plots_df$lat[swap_idx] <- tmp
}
stopifnot(all(plots_df$lat >= -90 & plots_df$lat <= 90),
          all(plots_df$lon >= -180 & plots_df$lon <= 180))

# --- 1) sf objects --------------------------------------------------------------
plots_sf  <- st_as_sf(plots_df, coords = c("lon","lat"), crs = 4326)

# Compute one point per site (centroid) in a projected CRS; then back to 4326
plots_utm <- st_transform(plots_sf, 32646)  # UTM 46N fits Mizoram
site_pts  <- plots_utm %>%
  group_by(site) %>%
  summarise(geometry = st_centroid(st_union(geometry)), .groups = "drop") %>%
  st_transform(4326)

# --- 2) Overview extent + basemap ----------------------------------------------
bbox_km <- function(sfobj, km = 200) {
  bb <- sfobj %>%
    st_transform(32646) %>%
    st_union() %>%
    st_buffer(km * 1000) %>%
    st_transform(4326) %>%
    st_bbox() %>%
    st_as_sfc()
  bb
}
bbox_A <- bbox_km(plots_sf, km = 200)  # adjust buffer if you want tighter/looser framing
bm_A   <- get_tiles(bbox_A, provider = "Esri.WorldImagery", crop = TRUE)

# --- 3) Plot Panel A ------------------------------------------------------------
site_cols <- c(Murlen = "#F39C12", Dampa = "#4AA3DF")

pA <- ggplot() +
  # RGB satellite basemap (no legend, no discrete fill)
  geom_spatraster_rgb(data = bm_A, maxcell = 5e6, interpolate = TRUE, show.legend = FALSE) +
  # Site points colored by site (use color, not fill, to avoid scale conflict)
  geom_sf(data = site_pts, aes(color = site), size = 3.6) +
  scale_color_manual(values = site_cols, name = "Site") +
  coord_sf(
    xlim = st_bbox(bbox_A)[c("xmin","xmax")],
    ylim = st_bbox(bbox_A)[c("ymin","ymax")],
    expand = FALSE
  ) +
  labs(x = "Longitude (°E)", y = "Latitude (°N)") +
  annotation_scale(location = "bl", width_hint = 0.2) +
  theme_minimal(base_size = 15) +
  theme(panel.grid = element_blank(), legend.position = "bottom")

pA



# helpers/colors (if not already defined)
if (!exists("bbox_km")) {
  bbox_km <- function(sfobj, km = 10) {
    sfobj |>
      st_transform(32646) |>
      st_union() |>
      st_buffer(km * 1000) |>
      st_transform(4326) |>
      st_bbox() |>
      st_as_sfc()
  }
}
if (!exists("site_cols")) {
  site_cols <- c(Murlen = "#F39C12", Dampa = "#4AA3DF")
}

# ensure site names are clean
plots_sf$site <- trimws(plots_sf$site)

m_plots <- plots_sf |> filter(site == "Murlen")
d_plots <- plots_sf |> filter(site == "Dampa")

# extents
bbox_M <- bbox_km(m_plots, km = 10)  # tweak km for zoom
bbox_D <- bbox_km(d_plots, km = 10)

# basemaps
bm_M <- get_tiles(bbox_M, provider = "Esri.WorldImagery", crop = TRUE)
bm_D <- get_tiles(bbox_D, provider = "Esri.WorldImagery", crop = TRUE)

# Panel B: Murlen plots
pM <- ggplot() +
  geom_spatraster_rgb(data = bm_M, interpolate = TRUE) +
  geom_sf(
    data = m_plots,
    shape = 21, size = 3.6, stroke = 0.5,
    color = "black",
    fill  = site_cols["Murlen"]
  ) +
  coord_sf(
    xlim = st_bbox(bbox_M)[c("xmin","xmax")],
    ylim = st_bbox(bbox_M)[c("ymin","ymax")],
    expand = FALSE
  ) +
  labs(x = "Longitude (°E)", y = "Latitude (°N)") +
  annotation_scale(location = "bl", width_hint = 0.2) +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), legend.position = "none")

# Panel C: Dampa plots
pD <- ggplot() +
  geom_spatraster_rgb(data = bm_D, interpolate = TRUE) +
  geom_sf(
    data = d_plots,
    shape = 21, size = 3.6, stroke = 0.5,
    color = "black",
    fill  = site_cols["Dampa"]
  ) +
  coord_sf(
    xlim = st_bbox(bbox_D)[c("xmin","xmax")],
    ylim = st_bbox(bbox_D)[c("ymin","ymax")],
    expand = FALSE
  ) +
  labs(x = "Longitude (°E)", y = "Latitude (°N)") +
  annotation_scale(location = "bl", width_hint = 0.2) +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), legend.position = "none")

# Example inside your plot:
pM <- pM +
  annotation_scale(
    location   = "bl",
    width_hint = 0.2,
    text_col   = "white",                 # <- label colour
    bar_cols   = c("white", "grey25"),    # <- alternating bar fills
    line_width = 0.5
  )

pD <- pD +
  annotation_scale(
    location   = "bl",
    width_hint = 0.2,
    text_col   = "white",
    bar_cols   = c("white", "grey25"),
    line_width = 0.5
  )

pA <- pA +
  annotation_scale(
    location   = "bl",
    width_hint = 0.2,
    text_col   = "white",
    bar_cols   = c("white", "grey25"),
    line_width = 0.5
  ) 

pM / pD

pA
