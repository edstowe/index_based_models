# =============================================================================
# NWI x NLCD overlay: do combined classes reveal useful habitat distinctions?
#
# Requires objects from the main script: nlcd_masked, nlcd_labels, dtw_footprint,
# depth_bf / depth_fyr / depth_tyr / depth_tyfr, inund_levels
# (and cache_dir, which is created below if missing).
#
# DTW sign convention assumed: negative = surface water, positive = depth to
# groundwater (m). If dtw_footprint is still in feet / original sign, convert first.
# =============================================================================

library(tidyverse)
library(sf)
library(terra)
library(ggrepel)

if (!exists("cache_dir")) cache_dir <- "cache"
dir.create(cache_dir, showWarnings = FALSE)
dir.create("output", showWarnings = FALSE)

# ── Settings ──────────────────────────────────────────────────────────────────
nwi_path     <- "data/nwi/HU8_07060005_Watershed/HU8_07060005_Wetlands.shp"
min_poly_m2  <- 100    # drop NWI polygons smaller than one 10 m cell
fine_fact    <- 3      # rasterize NWI at 10 m (30 m / 3), then take majority at 30 m
min_combo_ha <- 25     # NLCD x NWI combinations smaller than this are lumped
altered_label <- "Altered palustrine vegetation (ditched/farmed/impounded)"

# Collapse NLCD codes into broad groups (used for combined class names)
broad_nlcd <- function(code) {
  case_when(
    code == 11           ~ "Open water",
    code %in% 21:24      ~ "Developed",
    code == 31           ~ "Barren",
    code %in% 41:43      ~ "Forest",
    code %in% c(52, 71)  ~ "Shrub/grass",
    code %in% c(81, 82)  ~ "Agriculture",
    code == 90           ~ "Woody wetland",
    code == 95           ~ "Emergent wetland",
    TRUE                 ~ "Other"
  )
}

# =============================================================================
# 1. Read NWI, project the vector to the NLCD grid, and parse Cowardin codes
# =============================================================================

# Work with plain numeric NLCD codes (FedData rasters can carry class names)
nlcd_num <- nlcd_masked
if (is.factor(nlcd_num)) levels(nlcd_num) <- NULL
names(nlcd_num) <- "nlcd_code"
cell_ha <- prod(res(nlcd_num)) / 1e4

nwi_raw <- st_read(nwi_path, quiet = TRUE)
cat("NWI columns:", names(nwi_raw), "\n")
stopifnot("ATTRIBUTE" %in% names(nwi_raw))   # Cowardin code, e.g. PEM1Cx

# st_make_valid first: NWI often has self-intersections that break later steps
nwi <- nwi_raw %>%
  st_make_valid() %>%
  st_transform(crs(nlcd_num))

# Crop NLCD to the HUC8 extent (NLCD is already masked to the hydraulic footprint,
# so NWI outside the footprint drops out when we mask below)
nwi_bb  <- st_bbox(nwi)
nwi_ext <- ext(as.numeric(nwi_bb[c("xmin", "xmax", "ymin", "ymax")]))
nlcd_c  <- tryCatch(crop(nlcd_num, nwi_ext),
                    error = function(e) stop("NWI and NLCD extents do not overlap: ", e$message))
cat("NLCD cells in HUC8 extent with data:", global(nlcd_c, "notNA")[[1]], "\n")

# ── Parse Cowardin code: System / Class / Water regime / Modifiers ────────────
# Examples: PEM1Cx  = Palustrine Emergent, seasonally flooded, excavated
#           PFO1A   = Palustrine Forested, temporarily flooded
#           L1UBHh  = Lacustrine limnetic unconsolidated bottom, permanent, diked
nwi <- nwi %>%
  mutate(
    code1   = str_extract(ATTRIBUTE, "^[^/]+"),            # first code if mixed (A/B)
    system  = str_sub(code1, 1, 1),
    rest    = if_else(system == "P", str_sub(code1, 2), str_sub(code1, 3)),
    class   = str_sub(rest, 1, 2),
    regime  = str_match(str_sub(rest, 3), "^[0-9]*([A-Z])")[, 2],
    mods    = str_extract(rest, "[a-z]+$"),
    altered = !is.na(mods) & str_detect(mods, "[dfhxs]"),  # drained, farmed, diked, excavated, spoil
    regime_grp = case_when(
      regime %in% c("F", "G", "H") ~ "long hydroperiod",
      regime %in% c("C", "E")      ~ "seasonal",
      regime %in% c("A", "B", "D") ~ "temporary/saturated",
      regime %in% c("J", "K")      ~ "intermittent/artificial",
      TRUE                         ~ "regime unspecified"
    ),
    nwi_group = case_when(
      altered & system == "P" & class %in% c("FO", "SS", "EM") ~ altered_label,
      system == "R"                                ~ "Riverine",
      system == "L"                                ~ "Lacustrine",
      system == "P" & class == "FO"                ~ paste("Forested wetland -", regime_grp),
      system == "P" & class == "SS"                ~ paste("Shrub wetland -",    regime_grp),
      system == "P" & class == "EM"                ~ paste("Emergent wetland -", regime_grp),
      system == "P" & class == "AB"                ~ "Aquatic bed (PAB)",
      system == "P" & class %in% c("UB", "OW")     ~ "Pond / open water (PUB)",
      TRUE                                         ~ "Other wetland"
    ),
    area_m2 = as.numeric(st_area(geometry))
  )

cat("\nNWI polygons by group:\n")
print(sort(table(nwi$nwi_group), decreasing = TRUE))

# =============================================================================
# 2. Slivers: filter tiny polygons, then rasterize finely and take the majority
# =============================================================================
# Cell-center rasterization at 30 m would keep or drop thin polygons by chance.
# Rasterizing at 10 m with upland = 0 and taking the modal value per 30 m cell
# means a class only wins a cell if it covers most of it, so slivers and thin
# edges vanish without hand-cleaning polygons.

n_small <- sum(nwi$area_m2 < 900)
cat(sprintf(
  "\nPolygons smaller than one NLCD cell (900 m2): %d (%.1f%% of polygons, %.2f%% of mapped area)\n",
  n_small, 100 * n_small / nrow(nwi),
  100 * sum(nwi$area_m2[nwi$area_m2 < 900]) / sum(nwi$area_m2)))

nwi <- filter(nwi, area_m2 >= min_poly_m2)

nwi_lut <- tibble(nwi_group = sort(unique(nwi$nwi_group))) %>%
  mutate(nwi_code = row_number())
nwi <- left_join(nwi, nwi_lut, by = "nwi_group")

nwi30_path <- file.path(cache_dir, "nwi_30m_modal.tif")
if (file.exists(nwi30_path)) {
  cat("[cache] Loading", basename(nwi30_path), "\n")
  nwi_30 <- rast(nwi30_path)
} else {
  fine_tmpl <- rast(ext(nlcd_c), resolution = res(nlcd_c) / fine_fact,
                    crs = crs(nlcd_c))
  nwi_fine  <- rasterize(vect(select(nwi, nwi_code)), fine_tmpl,
                         field = "nwi_code", background = 0)
  nwi_30    <- aggregate(nwi_fine, fact = fine_fact, fun = "modal", na.rm = TRUE)
  rm(nwi_fine); gc()
  if (!compareGeom(nwi_30, nlcd_c, stopOnError = FALSE))
    nwi_30 <- resample(nwi_30, nlcd_c, method = "near")
  nwi_30 <- mask(nwi_30, nlcd_c)           # keep only the hydraulic footprint
  names(nwi_30) <- "nwi_code"
  writeRaster(nwi_30, nwi30_path, datatype = "INT1U", overwrite = TRUE)
}

# =============================================================================
# 3. Cross-tabulate NLCD x NWI over every cell (no sampling needed)
# =============================================================================

xt <- crosstab(c(nlcd_c, nwi_30), long = TRUE) %>%
  as_tibble() %>%
  rename(nlcd_code = 1, nwi_code = 2, n = last_col()) %>%
  mutate(nlcd_code = as.numeric(as.character(nlcd_code)),
         nwi_code  = as.numeric(as.character(nwi_code))) %>%
  left_join(nlcd_labels, by = "nlcd_code") %>%
  left_join(nwi_lut,     by = "nwi_code") %>%
  mutate(
    nwi_group  = replace_na(nwi_group, "No NWI wetland"),
    nlcd_broad = broad_nlcd(nlcd_code),
    area_ha    = n * cell_ha,
    combo      = paste(nlcd_broad, nwi_group, sep = " | ")
  )

cat("\nTotal area in footprint (ha):", round(sum(xt$area_ha)), "\n")

# Where do the two products agree and disagree?
xt <- xt %>%
  mutate(flag = case_when(
    nlcd_broad %in% c("Agriculture", "Shrub/grass") & nwi_group == altered_label
    ~ "Altered wetland under crop/grass (restoration candidate)",
    nlcd_broad %in% c("Agriculture", "Shrub/grass") & nwi_group != "No NWI wetland"
    ~ "NWI wetland under crop/grass",
    nlcd_broad %in% c("Woody wetland", "Emergent wetland") & nwi_group == "No NWI wetland"
    ~ "NLCD wetland, no NWI wetland",
    nlcd_broad == "Forest" & str_detect(nwi_group, "^Forested wetland")
    ~ "Forest split by NWI hydroperiod",
    nlcd_broad == "Open water" & nwi_group %in% c("Riverine", "Lacustrine",
                                                  "Pond / open water (PUB)", "Aquatic bed (PAB)")
    ~ "Open water split by NWI system",
    TRUE ~ "Other"
  ))

cat("\nArea by agreement flag (ha):\n")
xt %>% group_by(flag) %>% summarize(area_ha = round(sum(area_ha)), .groups = "drop") %>%
  arrange(desc(area_ha)) %>% print()

cat("\nTop 25 NLCD x NWI combinations by area:\n")
xt %>% filter(!nlcd_broad %in% c("Developed", "Barren", "Other")) %>%
  arrange(desc(area_ha)) %>% select(combo, area_ha, flag) %>% head(25) %>% print(n = 25)

# ── Heatmap: how each NLCD class is subdivided by NWI ────────────────────────
xt_heat <- xt %>%
  filter(!nlcd_broad %in% c("Developed", "Barren", "Other")) %>%
  group_by(nlcd_label) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup()

p_heat <- ggplot(xt_heat, aes(x = nwi_group, y = nlcd_label, fill = pct)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = if_else(pct >= 3, paste0(round(pct), "%"), "")),
            size = 2.8, color = "white", fontface = "bold") +
  scale_fill_distiller(palette = "YlGnBu", direction = 1, limits = c(0, 100),
                       name = "% of NLCD\nclass area") +
  labs(title = "How NWI subdivides each NLCD class", x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 8),
        panel.grid = element_blank())
#ggsave("output/nwi_nlcd_crosstab.png", p_heat, width = 12, height = 7, dpi = 150)

# =============================================================================
# 4. Candidate combined classes (small combinations lumped)
# =============================================================================

combo_lut <- xt %>%
  filter(!nlcd_broad %in% c("Developed", "Barren", "Other")) %>%
  group_by(combo) %>%
  summarize(area_ha = sum(area_ha), .groups = "drop") %>%
  mutate(combo_class = if_else(area_ha >= min_combo_ha, combo,
                               "Other combination (small)")) %>%
  distinct(combo, combo_class) %>%
  mutate(combo_id = as.integer(factor(combo_class)))

xt_ids <- xt %>%
  inner_join(combo_lut, by = "combo") %>%
  mutate(pair_code = nlcd_code * 1000 + nwi_code)

pair_r  <- nlcd_c * 1000 + nwi_30
rcl     <- as.matrix(distinct(xt_ids, pair_code, combo_id))
combo_r <- classify(pair_r, rcl, others = NA)
names(combo_r) <- "combo_id"
writeRaster(combo_r, file.path(cache_dir, "nlcd_nwi_combo.tif"),
            datatype = "INT2U", overwrite = TRUE)
write_csv(distinct(combo_lut, combo_class, combo_id), "output/nlcd_nwi_combo_lookup.csv")

# =============================================================================
# 5. Do the combined classes separate hydrologic space better than NLCD alone?
# =============================================================================
# The depth_* layers from the main script are already aggregated to ~20 m,
# so they are used directly as the template (no second aggregation).

stopifnot(exists("depth_bf"), exists("dtw_footprint"), exists("inund_levels"))

tmpl <- depth_tyfr
to_tmpl <- function(r, method = "near") {
  project(r, crs(tmpl), method = method) %>% resample(tmpl, method = method)
}

hyd_stack <- c(
  to_tmpl(combo_r),
  to_tmpl(nlcd_c),
  resample(dtw_footprint, tmpl, method = "bilinear"),
  depth_bf, depth_fyr, depth_tyr, depth_tyfr
)
names(hyd_stack) <- c("combo_id", "nlcd_code", "dtw",
                      "d_bf", "d_fyr", "d_tyr", "d_tyfr")

set.seed(42)
hyd_sample <- spatSample(hyd_stack, size = 3000000, method = "random",
                         na.rm = FALSE) %>%
  as_tibble() %>%
  filter(!is.na(combo_id), !is.na(dtw)) %>%
  mutate(
    inund_class = factor(case_when(
      !is.na(d_bf)                 ~ "Permanent / baseflow",
      !is.na(d_fyr)                ~ "5-yr event",
      !is.na(d_tyr)                ~ "10-yr event",
      !is.na(d_tyfr)               ~ "25-yr event",
      TRUE                         ~ "Not inundated (>25-yr)"
    ), levels = inund_levels),
    inund_score = as.numeric(inund_class),
    nlcd_broad  = broad_nlcd(nlcd_code)
  ) %>%
  left_join(distinct(combo_lut, combo_class, combo_id), by = "combo_id")

# Kruskal-Wallis eta-squared (penalizes the number of groups, so a classification
# does not win just by having more classes)
kw_eta <- function(data, var, group) {
  d  <- data %>% filter(!is.na(.data[[var]]), !is.na(.data[[group]]))
  kw <- kruskal.test(d[[var]] ~ factor(d[[group]]))
  k  <- n_distinct(d[[group]]); n <- nrow(d)
  tibble(classes = k, eta_sq = round(as.numeric((kw$statistic - k + 1) / (n - k)), 3))
}

comparison <- bind_rows(
  kw_eta(hyd_sample, "dtw",         "nlcd_code")  %>% mutate(response = "DTW",         classification = "NLCD (detailed)"),
  kw_eta(hyd_sample, "dtw",         "combo_id")   %>% mutate(response = "DTW",         classification = "NLCD x NWI"),
  kw_eta(hyd_sample, "inund_score", "nlcd_code")  %>% mutate(response = "Inundation",  classification = "NLCD (detailed)"),
  kw_eta(hyd_sample, "inund_score", "combo_id")   %>% mutate(response = "Inundation",  classification = "NLCD x NWI")
) %>% select(response, classification, classes, eta_sq)

cat("\nHydrologic separation (eta-squared) - NLCD vs NLCD x NWI:\n")
print(comparison)

# ── Combined classes in DTW x inundation space ───────────────────────────────
combo_space <- hyd_sample %>%
  filter(combo_class != "Other combination (small)") %>%
  group_by(combo_class) %>%
  summarize(n = n(),
            dtw_median   = median(dtw),
            inund_median = median(inund_score),
            .groups = "drop") %>%
  filter(n >= 500)

p_space <- ggplot(combo_space,
                  aes(x = inund_median, y = dtw_median, size = n)) +
  geom_point(alpha = 0.6, color = "#2A7D6F") +
  geom_text_repel(aes(label = str_wrap(combo_class, 28)),
                  size = 2.6, max.overlaps = 30, box.padding = 0.4,
                  segment.color = "grey60") +
  scale_x_continuous(breaks = 1:5,
                     labels = c("Permanent", "5-yr", "10-yr", "25-yr", ">25-yr"),
                     name = "Wetter  <-  inundation frequency  ->  drier") +
  scale_y_reverse(name = "Depth to groundwater (m); shallow at top") +
  scale_size_continuous(range = c(1.5, 9), name = "Sampled cells") +
  labs(title = "NLCD x NWI classes in hydrologic space") +
  theme_minimal(base_size = 11)

p_space

ggsave("output/nlcd_nwi_hydrologic_space.png", p_space, width = 12, height = 8, dpi = 170)

write_csv(xt,         "output/nlcd_nwi_crosstab.csv")
write_csv(comparison, "output/nlcd_nwi_hydrologic_comparison.csv")
cat("\nDone.\n")

# Reproject to WGS84 (lon/lat)
twi_preview <- project(twi_agg, "+proj=longlat +datum=WGS84")

pools <- st_read("data/umr_pools/UMRR_Pools.shp") %>%
  st_transform(st_crs(twi_preview)) %>%
  filter(POOL %in% paste("Pool", 12:12)) %>%
  vect()

# Crop to the rectangular bounding box
raster_cropped <- crop(twi_preview, pools)

# Mask to the precise polygon boundaries
raster_final <- mask(raster_cropped, pools)

twi_range <- terra::global(raster_final, fun = c("min", "max"), na.rm = TRUE)

twi_range

pal <- colorNumeric(
  palette = rev(topo.colors(25)), 
  domain = c(twi_range$min, twi_range$max), 
  na.color = "transparent"
)

# 4. Generate the interactive Leaflet map
#library(leaflet)

# 1. Define your map
leaflet() %>%
  #addTiles(group = "Base Map", ) %>%  # Label your background map group
  addProviderTiles(providers$Esri.WorldImagery, group = "Base Map") %>%
  # 2. Add your raster and assign it to a "group"
  addRasterImage(
    raster_final,            # Use a downsampled raster to prevent a web-browser crash
    colors = pal, 
    opacity = 1,
    group = "TWI Raster"    # <-- THIS IS CRITICAL
  ) %>%
  
  # 3. Add the toggle control menu
  addLayersControl(
    baseGroups = c("Base Map"),
    overlayGroups = c("TWI Raster"), # <-- Tells Leaflet this can be toggled on/off
    options = layersControlOptions(collapsed = FALSE) # Keeps the menu open by default
  ) %>%
  addLegend(
    pal = pal, 
    values = c(twi_range$min, twi_range$max), 
    #values = values(r), 
    title = "Elevation (m)", 
    position = "bottomright"
  )



#Reclassify to use names
#pair_r  <- nlcd_c * 1000 + nwi_30
rcl     <- as.matrix(distinct(xt_ids, pair_code, combo_id))
combo_r <- classify(pair_r, rcl, others = NA)

lookup_table <- distinct(xt_ids, combo_id, combo_class) %>%
  mutate(combo_class = as.factor(combo_class))

levels(combo_r) <- lookup_table

names(combo_r) <- "combo_class"

# Reproject to WGS84 (lon/lat)
combo_preview <- project(combo_r, "+proj=longlat +datum=WGS84")

# 1. Extract BOTH the IDs and the Labels
raster_levels <- cats(combo_preview)[[1]]
fact_ids     <- raster_levels$combo_id     # <-- Numeric IDs (e.g., 1, 2, 3...)
fact_labels  <- raster_levels$combo_class  # <-- Text categories

library(viridis)
# 2. Generate 36 distinct colors
my_colors <- viridis(length(fact_ids), option = "turbo") 

# 3. FIX: Bind the color palette to the NUMERIC IDs, not the text labels
combo_pal <- colorFactor(
  palette = my_colors,
  domain  = fact_ids,       # <-- Map colors to the actual cell values (IDs)
  na.color = "transparent"
)

library(leafpop)

# Your map setup from before
map <- leaflet() %>%
  addProviderTiles(providers$Esri.WorldImagery, group = "Base Map") %>%
  addRasterImage(
    combo_preview,            
    colors  = combo_pal,     
    opacity = 1,
    method  = "ngb",
    group   = "TWI Raster"    
  ) %>%
  addLayersControl(
    baseGroups = c("Base Map"),
    overlayGroups = c("TWI Raster"), 
    options = layersControlOptions(collapsed = FALSE) 
  ) %>%
  addLegend(
    pal      = combo_pal, 
    values   = fact_ids,     
    labFormat = labelFormat(transform = function(x) {
      fact_labels[match(x, fact_ids)]
    }),
    title    = "Combo Class", 
    position = "bottomright"
  )

library(mapview)

# mapview automatically reads your 'combo_preview' levels!
mapview(
  combo_preview, 
  zcol = "combo_class",        # <-- Focuses mapview on the text factor strings
  col.regions = my_colors, 
  method = "ngb", 
  query.type = "click", 
  layer.name = "Combo Class",
)








