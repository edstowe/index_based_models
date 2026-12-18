# =============================================================================
# LULC vs. Hydraulic Variables — Pools 11–19
# Four flow scenarios: baseflow (60k), 5-yr (167k), 10-yr (190k), 25-yr (241k)
# Hydraulic variables: depth, velocity, froude
# Includes: inundation frequency analysis by land cover class
# =============================================================================

library(tidyverse)
library(sf)
library(terra)
library(ggdist)
library(patchwork)
library(dunn.test)

# =============================================================================
# USER SETTINGS — change here only
# =============================================================================

# Land cover class column — update if using a different classification
lc_col <- "CLASS_15_N"

# Pools to load
pools <- 11:19

# Raster aggregation factor (10 = 2m → 20m; reduces extraction time ~100x)
agg_factor <- 10

# Minimum fraction of polygon with valid hydraulic data to retain
min_coverage <- 0.10

# =============================================================================
# SECTION 1: Raster paths
# =============================================================================

bf_dir   <- "data/hydraulic/PhaseII_Baseflow_60kcfs"
fyr_dir  <- "data/hydraulic/PhaseII_5YR_167kCFS"
tyr_dir  <- "data/hydraulic/PhaseII_10Y_190kcfs"
tyfr_dir <- "data/hydraulic/PhaseII_25Y_241kcfs"

rast_paths <- list(
  bf = list(
    depth    = file.path(bf_dir,
                         "Depth_60k.Mississippi_UMR_Ph2_2m_Export_Terrain.Mississippi_UMR_Ph2_2m_Export_Terrain.tif"),
    velocity = file.path(bf_dir,
                         "Velocity.Mississippi_UMR_Ph2_2m_Export_Terrain.Mississippi_UMR_Ph2_2m_Export_Terrain.tif"),
    froude   = file.path(bf_dir,
                         "Froude.Mississippi_UMR_Ph2_2m_Export_Terrain.Mississippi_UMR_Ph2_2m_Export_Terrain.tif")
  ),
  fyr = list(
    depth    = file.path(fyr_dir,
                         "Depth_5Y.Mississippi_UMR_Ph2_2m_Export_Terrain.Mississippi_UMR_Ph2_2m_Export_Terrain.tif"),
    velocity = file.path(fyr_dir,
                         "Velocity_5Y.Mississippi_UMR_Ph2_2m_Export_Terrain.Mississippi_UMR_Ph2_2m_Export_Terrain.tif"),
    froude   = file.path(fyr_dir,
                         "Froude_5Y.Mississippi_UMR_Ph2_2m_Export_Terrain.Mississippi_UMR_Ph2_2m_Export_Terrain.tif")
  ),
  tyr = list(
    depth    = file.path(tyr_dir,
                         "Depth_10Y.Mississippi_UMR_Ph2_2m_Export_Terrain.Mississippi_UMR_Ph2_2m_Export_Terrain.tif"),
    velocity = file.path(tyr_dir,
                         "Velocity_10Y.Mississippi_UMR_Ph2_2m_Export_Terrain.Mississippi_UMR_Ph2_2m_Export_Terrain.tif"),
    froude   = file.path(tyr_dir,
                         "Froude_10Y.Mississippi_UMR_Ph2_2m_Export_Terrain.Mississippi_UMR_Ph2_2m_Export_Terrain.tif")
  ),
  tyfr = list(
    depth    = file.path(tyfr_dir,
                         "Depth_25Y.Mississippi_UMR_Ph2_2m_Export_Terrain.Mississippi_UMR_Ph2_2m_Export_Terrain.tif"),
    velocity = file.path(tyfr_dir,
                         "Velocity_25Y.Mississippi_UMR_Ph2_2m_Export_Terrain.Mississippi_UMR_Ph2_2m_Export_Terrain.tif"),
    froude   = file.path(tyfr_dir,
                         "Froude_25Y.Mississippi_UMR_Ph2_2m_Export_Terrain.Mississippi_UMR_Ph2_2m_Export_Terrain.tif")
  )
)

scenario_labels <- c(
  bf   = "Baseflow (60k cfs)",
  fyr  = "5-yr (167k cfs)",
  tyr  = "10-yr (190k cfs)",
  tyfr = "25-yr (241k cfs)"
)

# =============================================================================
# SECTION 2: Load and aggregate rasters (no reprojection)
# =============================================================================
# Vectors will be reprojected to raster CRS instead — much faster.
# Aggregate from 2m to ~20m before extraction to reduce memory/time.

load_and_agg <- function(path, label, fact = agg_factor) {
  cat("  Loading and aggregating", label, "...\n")
  r     <- rast(path)
  r_agg <- aggregate(r, fact = fact, fun = "mean", na.rm = TRUE)
  rm(r); gc()
  r_agg
}

cat("Loading baseflow rasters...\n")
bf_stack <- c(
  load_and_agg(rast_paths$bf$depth,    "BF depth"),
  load_and_agg(rast_paths$bf$velocity, "BF velocity"),
  load_and_agg(rast_paths$bf$froude,   "BF froude")
)
names(bf_stack) <- c("depth", "velocity", "froude")

cat("Loading 5-yr rasters...\n")
fyr_stack <- c(
  load_and_agg(rast_paths$fyr$depth,    "5YR depth"),
  load_and_agg(rast_paths$fyr$velocity, "5YR velocity"),
  load_and_agg(rast_paths$fyr$froude,   "5YR froude")
)
names(fyr_stack) <- c("depth", "velocity", "froude")

cat("Loading 10-yr rasters...\n")
tyr_stack <- c(
  load_and_agg(rast_paths$tyr$depth,    "10YR depth"),
  load_and_agg(rast_paths$tyr$velocity, "10YR velocity"),
  load_and_agg(rast_paths$tyr$froude,   "10YR froude")
)
names(tyr_stack) <- c("depth", "velocity", "froude")

cat("Loading 25-yr rasters...\n")
tyfr_stack <- c(
  load_and_agg(rast_paths$tyfr$depth,    "25YR depth"),
  load_and_agg(rast_paths$tyfr$velocity, "25YR velocity"),
  load_and_agg(rast_paths$tyfr$froude,   "25YR froude")
)
names(tyfr_stack) <- c("depth", "velocity", "froude")

# Grab raster CRS from one raster — all share the same CRS
rast_crs <- crs(bf_stack)
cat("\nRaster CRS:\n"); print(crs(bf_stack, describe = TRUE))

# =============================================================================
# SECTION 3: Load LULC shapefiles
# =============================================================================
# Reproject each pool to raster CRS BEFORE binding to avoid CRS mismatch error

cat("\nLoading LULC shapefiles...\n")

lulc_raw <- map(pools, function(p) {
  pool_str <- sprintf("%02d", p)
  path     <- sprintf("data/lulc/2020_LCU_Pool_%s/lc_2020_p%s.shp",
                      pool_str, pool_str)
  if (!file.exists(path)) {
    cat("  File not found:", path, "\n"); return(NULL)
  }
  cat("  Loading pool", p, "...\n")
  st_read(path, quiet = TRUE) %>%
    st_transform(crs = rast_crs) %>%   # reproject before binding
    mutate(pool = p)
}) %>%
  compact() %>%
  bind_rows()

cat("\nLULC columns:", names(lulc_raw), "\n")
cat("Land cover classes (", lc_col, "):\n")
print(table(lulc_raw[[lc_col]]))

# =============================================================================
# SECTION 4: Clip LULC to raster extent using coordinate filter
# =============================================================================
# Avoids CRS object mismatch from st_bbox; adds poly_id for later pivoting

rast_xmin <- ext(bf_stack)$xmin
rast_xmax <- ext(bf_stack)$xmax
rast_ymin <- ext(bf_stack)$ymin
rast_ymax <- ext(bf_stack)$ymax

lulc_centroids_xy <- st_coordinates(st_centroid(lulc_raw$geometry))

lulc_clip <- lulc_raw %>%
  mutate(
    cx = lulc_centroids_xy[, 1],
    cy = lulc_centroids_xy[, 2]
  ) %>%
  filter(cx >= rast_xmin, cx <= rast_xmax,
         cy >= rast_ymin, cy <= rast_ymax) %>%
  select(-cx, -cy) %>%
  mutate(
    poly_id  = row_number(),            # unique ID for pivot_wider later
    lc_class = .data[[lc_col]]
  )

cat("\nPolygons overlapping raster extent:", nrow(lulc_clip), "\n")
cat("By pool:\n"); print(table(lulc_clip$pool))
cat("By land cover class:\n"); print(table(lulc_clip$lc_class))

# =============================================================================
# SECTION 5: Extraction function
# =============================================================================

extract_by_pool <- function(lulc_pool, stack, scenario_label, pool_id) {
  cat("  Extracting pool", pool_id, scenario_label, "...\n")
  v  <- vect(lulc_pool)
  ex <- terra::extract(stack, v, fun = mean, na.rm = TRUE, bind = FALSE)
  
  # Coverage computed from the scenario's own depth layer, not hardcoded bf
  ex_cov <- terra::extract(stack[["depth"]], v,
                           fun = function(x, ...) mean(!is.na(x)),
                           bind = FALSE)
  
  lulc_pool %>%
    st_drop_geometry() %>%
    mutate(
      depth_mean    = ex[, 2],
      velocity_mean = ex[, 3],
      froude_mean   = ex[, 4],
      pct_covered   = ex_cov[, 2],
      scenario      = scenario_label
    )
}

# =============================================================================
# SECTION 6: Run extraction — all scenarios, all pools
# =============================================================================

lulc_hydro <- map_dfr(unique(lulc_clip$pool), function(p) {
  pool_lulc <- filter(lulc_clip, pool == p)
  bind_rows(
    extract_by_pool(pool_lulc, bf_stack,   scenario_labels["bf"],   p),
    extract_by_pool(pool_lulc, fyr_stack,  scenario_labels["fyr"],  p),
    extract_by_pool(pool_lulc, tyr_stack,  scenario_labels["tyr"],  p),
    extract_by_pool(pool_lulc, tyfr_stack, scenario_labels["tyfr"], p)
  )
})

gc()

# =============================================================================
# SECTION 7: Coverage summary and filtering
# =============================================================================

cat("\nCoverage by land cover class (baseflow):\n")
lulc_hydro %>%
  filter(scenario == scenario_labels["bf"]) %>%
  group_by(lc_class) %>%
  summarize(
    n_polygons   = n(),
    mean_pct_cov = round(mean(pct_covered, na.rm = TRUE) * 100, 1),
    n_any_cov    = sum(pct_covered > 0, na.rm = TRUE),
    .groups      = "drop"
  ) %>%
  arrange(desc(mean_pct_cov)) %>%
  print()

# Mask hydraulic values where coverage is below threshold
lulc_hydro <- lulc_hydro %>%
  mutate(
    depth_mean    = if_else(pct_covered < min_coverage, NA_real_, depth_mean),
    velocity_mean = if_else(pct_covered < min_coverage, NA_real_, velocity_mean),
    froude_mean   = if_else(pct_covered < min_coverage, NA_real_, froude_mean)
  )

# Rebuild clean dataset and inundation classification from corrected lulc_hydro
lulc_hydro_clean <- lulc_hydro %>%
  mutate(scenario = factor(scenario, levels = unname(scenario_labels)),
         lc_class = factor(lc_class, levels = class_order))

inundation <- lulc_hydro %>%
  select(poly_id, lc_class, pool, scenario, pct_covered) %>%
  mutate(
    inundated = pct_covered >= min_coverage,
    scenario  = factor(scenario, levels = unname(scenario_labels))
  ) %>%
  group_by(poly_id, lc_class, pool) %>%
  summarize(
    inund_bf   = any(inundated[scenario == scenario_labels["bf"]],   na.rm = TRUE),
    inund_fyr  = any(inundated[scenario == scenario_labels["fyr"]],  na.rm = TRUE),
    inund_tyr  = any(inundated[scenario == scenario_labels["tyr"]],  na.rm = TRUE),
    inund_tyfr = any(inundated[scenario == scenario_labels["tyfr"]], na.rm = TRUE),
    .groups    = "drop"
  ) %>%
  mutate(
    inund_class = case_when(
      inund_bf                  ~ "Permanent / baseflow",
      !inund_bf  & inund_fyr   ~ "5-yr event",
      !inund_fyr & inund_tyr   ~ "10-yr event",
      !inund_tyr & inund_tyfr  ~ "25-yr event",
      TRUE                      ~ "Not inundated (>25-yr)"
    ),
    inund_class = factor(inund_class, levels = inund_levels),
    lc_class    = factor(lc_class,    levels = class_order)
  )

# Verify fix
lulc_hydro_clean %>%
  left_join(select(inundation, poly_id, inund_class), by = "poly_id") %>%
  filter(inund_class == "Not inundated (>25-yr)") %>%
  summarize(n_nonNA_depth = sum(!is.na(depth_mean)))
# Should return 0

# =============================================================================
# SECTION 8: Summary statistics
# =============================================================================

lulc_summary <- lulc_hydro_clean %>%
  group_by(lc_class, scenario) %>%
  summarize(
    n               = n(),
    depth_median    = round(median(depth_mean,    na.rm = TRUE), 2),
    depth_iqr       = round(IQR(depth_mean,       na.rm = TRUE), 2),
    velocity_median = round(median(velocity_mean, na.rm = TRUE), 3),
    velocity_iqr    = round(IQR(velocity_mean,    na.rm = TRUE), 3),
    froude_median   = round(median(froude_mean,   na.rm = TRUE), 3),
    .groups         = "drop"
  )

cat("\nSummary by class and scenario:\n")
print(lulc_summary)

# =============================================================================
# SECTION 9: Inundation frequency analysis
# =============================================================================
# For each polygon, determine the lowest flow scenario at which it is inundated
# (pct_covered >= min_coverage). This gives a coarse inundation frequency class.
# Scenarios are ordered by increasing discharge:
#   baseflow < 5-yr < 10-yr < 25-yr
# A polygon inundated only at 25-yr is rarely flooded; one inundated at
# baseflow is permanently or frequently inundated.

# inund_levels <- c(
#   "Permanent / baseflow",    # inundated at baseflow
#   "5-yr event",              # first inundated at 5-yr
#   "10-yr event",             # first inundated at 10-yr
#   "25-yr event",             # first inundated at 25-yr
#   "Not inundated (>25-yr)"   # never inundated across all scenarios
# )
# 
# inundation <- lulc_hydro %>%
#   filter(poly_id %in% lulc_clip$poly_id) %>%   # all polygons, not just covered
#   select(poly_id, lc_class, pool, scenario, pct_covered) %>%
#   mutate(
#     inundated = pct_covered >= min_coverage,
#     scenario  = factor(scenario, levels = unname(scenario_labels))
#   ) %>%
#   group_by(poly_id, lc_class, pool) %>%
#   summarize(
#     inund_bf   = any(inundated[scenario == scenario_labels["bf"]],   na.rm = TRUE),
#     inund_fyr  = any(inundated[scenario == scenario_labels["fyr"]],  na.rm = TRUE),
#     inund_tyr  = any(inundated[scenario == scenario_labels["tyr"]],  na.rm = TRUE),
#     inund_tyfr = any(inundated[scenario == scenario_labels["tyfr"]], na.rm = TRUE),
#     .groups    = "drop"
#   ) %>%
#   mutate(
#     inund_class = case_when(
#       inund_bf              ~ "Permanent / baseflow",
#       !inund_bf & inund_fyr ~ "5-yr event",
#       !inund_fyr & inund_tyr  ~ "10-yr event",
#       !inund_tyr & inund_tyfr ~ "25-yr event",
#       TRUE                  ~ "Not inundated (>25-yr)"
#     ),
#     inund_class = factor(inund_class, levels = inund_levels),
#     lc_class    = factor(lc_class,    levels = class_order)
#   )

cat("\nInundation frequency by land cover class:\n")
print(table(inundation$lc_class, inundation$inund_class))

# Proportion of each land cover class in each inundation frequency category
inund_props <- inundation %>%
  group_by(lc_class, inund_class) %>%
  summarize(n = n(), .groups = "drop") %>%
  group_by(lc_class) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup()

inundation <- lulc_hydro %>%
  select(poly_id, lc_class = CLASS_15_N, pool, scenario, pct_covered) %>%
  mutate(
    inundated = pct_covered >= min_coverage,
    scenario  = factor(scenario, levels = unname(scenario_labels))
  ) %>%
  group_by(poly_id, lc_class, pool) %>%
  summarize(
    inund_bf   = any(inundated[scenario == scenario_labels["bf"]],   na.rm = TRUE),
    inund_fyr  = any(inundated[scenario == scenario_labels["fyr"]],  na.rm = TRUE),
    inund_tyr  = any(inundated[scenario == scenario_labels["tyr"]],  na.rm = TRUE),
    inund_tyfr = any(inundated[scenario == scenario_labels["tyfr"]], na.rm = TRUE),
    .groups    = "drop"
  ) %>%
  mutate(
    inund_class = case_when(
      inund_bf                  ~ "Permanent / baseflow",
      !inund_bf  & inund_fyr   ~ "5-yr event",
      !inund_fyr & inund_tyr   ~ "10-yr event",
      !inund_tyr & inund_tyfr  ~ "25-yr event",
      TRUE                      ~ "Not inundated (>25-yr)"
    ),
    inund_class = factor(inund_class, levels = inund_levels),
    #lc_class    = factor(lc_class,    levels = class_order)
  )


inund_props <- inundation %>%
  group_by(lc_class, inund_class) %>%
  summarize(n = n(), .groups = "drop") %>%
  group_by(lc_class) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup()

order <- inund_props %>%
  filter(inund_class == "Not inundated (>25-yr)") %>%
  arrange(pct) %>%
  pull(lc_class)

order <- c(order,
               setdiff(unique(inund_props$lc_class), order))

inund_props <- mutate(inund_props,
                          lc_class = factor(lc_class, levels = rev(order)))

#evt_grp_nums <- evt_inund_props %>% group_by(EVT_GP_N) %>% summarize(n = mean(n)) %>%
 # filter(n > 20)

inund_props2 <- filter(inund_props, 
                          !str_detect(lc_class, "Developed|Road")
                       )

ggplot(inund_props2, aes(x = lc_class, y = pct, fill = inund_class)) +
  geom_col(width = 0.7, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = inund_colors, name = "Inundation frequency") +
  scale_y_continuous(labels = scales::label_number(suffix = "%")) +
  coord_flip() +
  labs(
    title    = "Inundation frequency by LTRM vegetation group",
    #subtitle = "EVT physiognomic groups  |  Hydraulic model footprint  |  2023 LANDFIRE",
    x        = NULL,
    y        = "Percent cover (%)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position    = "bottom",
    panel.grid.major.y = element_blank(),
    legend.text        = element_text(size = 8)
  ) +
  guides(fill = guide_legend(nrow = 2))




# =============================================================================
# SECTION 10: Plots
# =============================================================================

scenario_colors <- c(
  "Baseflow (60k cfs)"  = "#2A7D6F",
  "5-yr (167k cfs)"     = "#D4850A",
  "10-yr (190k cfs)"    = "#7B3F9E",
  "25-yr (241k cfs)"    = "#C0392B"
)

inund_colors <- c(
  "Permanent / baseflow"  = "#1B6B3A",
  "5-yr event"            = "#2A7D6F",
  "10-yr event"           = "#D4850A",
  "25-yr event"           = "#C0392B",
  "Not inundated (>25-yr)"= "#B0BAC5"
)

# ── Plot 1: Depth by land cover class × scenario ─────────────────────────────

p_depth <- ggplot(lulc_hydro_clean,
                  aes(x = lc_class, y = depth_mean, fill = scenario)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.65,
               position = position_dodge(0.75)) +
  scale_fill_manual(values = scenario_colors, name = "Flow scenario") +
  scale_y_log10(labels = scales::label_number(accuracy = 0.1)) +
  coord_flip() +
  labs(title    = "Mean polygon depth by land cover class",
       subtitle = "Four flow scenarios  |  Log scale",
       x = NULL, y = "Mean depth (m, log scale)") +
  theme_minimal(base_size = 12) +
  theme(legend.position    = "bottom",
        panel.grid.major.y = element_blank())

# ── Plot 2: Velocity by land cover class × scenario ──────────────────────────

p_vel <- ggplot(lulc_hydro_clean,
                aes(x = lc_class, y = velocity_mean, fill = scenario)) +
  geom_boxplot(outliers = F, alpha = 0.8, width = 0.65,
               position = position_dodge(0.75)) +
  scale_fill_manual(values = scenario_colors, name = "Flow scenario") +
  scale_y_log10(labels = scales::label_number(accuracy = 0.001)) +
  coord_flip() +
  labs(title    = "Mean polygon velocity by land cover class",
       subtitle = "Four flow scenarios  |  Log scale",
       x = NULL, y = "Mean velocity (m/s, log scale)") +
  theme_minimal(base_size = 12) +
  theme(legend.position    = "bottom",
        panel.grid.major.y = element_blank())

# ── Plot 3: Depth increase from baseflow across scenarios ─────────────────────

p_delta <- lulc_hydro_clean %>%
  select(poly_id, lc_class, scenario, depth_mean) %>%
  group_by(lc_class, scenario) %>%
  mutate(within_group_id = row_number()) %>%
  ungroup() %>%
  pivot_wider(names_from  = scenario,
              values_from = depth_mean,
              id_cols     = c(poly_id, lc_class, within_group_id)) %>%
  pivot_longer(
    cols      = all_of(unname(scenario_labels[-1])),  # all except baseflow
    names_to  = "scenario",
    values_to = "depth_event"
  ) %>%
  rename(depth_bf = all_of(unname(scenario_labels["bf"]))) %>%
  filter(!is.na(depth_bf), !is.na(depth_event)) %>%
  mutate(
    depth_increase = depth_event - depth_bf,
    scenario       = factor(scenario, levels = unname(scenario_labels[-1]))
  ) %>%
  ggplot(aes(x = lc_class, y = depth_increase, fill = scenario)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.65,
               position = position_dodge(0.75)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  scale_fill_manual(
    values = scenario_colors[unname(scenario_labels[-1])],
    name   = "Event scenario"
  ) +
  coord_flip() +
  labs(title    = "Depth increase above baseflow by event scenario",
       subtitle = "Positive = deeper at higher flow  |  Classes ordered by baseflow depth",
       x = NULL, y = "Δ depth above baseflow (m)") +
  theme_minimal(base_size = 12) +
  theme(legend.position    = "bottom",
        panel.grid.major.y = element_blank())

# ── Plot 4: Inundation frequency by land cover class (stacked bar) ────────────

p_inund_stack <- ggplot(inund_props,
                        aes(x = lc_class, y = pct, fill = inund_class)) +
  geom_col(width = 0.7, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = inund_colors, name = "Inundation frequency") +
  scale_y_continuous(labels = scales::label_number(suffix = "%")) +
  coord_flip() +
  labs(title    = "Inundation frequency class by land cover type",
       #subtitle = paste0("Based on ", min_coverage * 100,
                         #"% polygon coverage threshold across four flow scenarios"),
       x = NULL, y = "Proportion of polygons (%)") +
  theme_minimal(base_size = 12) +
  theme(legend.position    = "bottom",
        panel.grid.major.y = element_blank(),
        legend.text        = element_text(size = 8))

# ── Plot 5: Inundation frequency × depth (hydraulic profile at each freq) ─────

lulc_hydro_clean %>%
  filter(scenario == scenario_labels["bf"]) %>%
  left_join(select(inundation, poly_id, inund_class), by = "poly_id") %>%
  group_by(inund_class) %>% summarize(mean_depth = mean(depth_mean, na.rm = T),
                                      quant25 = quantile(depth_mean, .25, na.rm = T),
                                      quant75 = quantile(depth_mean, .75, na.rm = T))


p_inund_depth <- lulc_hydro_clean %>%
  filter(scenario == scenario_labels["bf"]) %>%
  left_join(select(inundation, poly_id, inund_class), by = "poly_id") %>%
  filter(!is.na(inund_class)) %>%
  ggplot(aes(x = inund_class, y = depth_mean, fill = inund_class)) +
  stat_halfeye(adjust = 0.6, width = 0.5, .width = 0,
               justification = -0.2, point_colour = NA, alpha = 0.8) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.6,
               color = "grey30") +
  scale_fill_manual(values = inund_colors, guide = "none") +
  scale_y_log10(labels = scales::label_number(accuracy = 0.1)) +
  coord_flip() +
  labs(title    = "Baseflow depth by inundation frequency class",
       #subtitle = "Log scale  |  Shows hydraulic profile of each inundation class",
       x = NULL, y = "Mean baseflow depth (m, log scale)") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.major.y = element_blank())

# Show each inundation class at the flow scenario that first inundates it
inund_at_threshold <- lulc_hydro_clean %>%
  left_join(select(inundation, poly_id, inund_class), by = "poly_id") %>%
  filter(
    (inund_class == "Permanent / baseflow"  & scenario == scenario_labels["bf"])  |
      (inund_class == "5-yr event"            & scenario == scenario_labels["fyr"]) |
      (inund_class == "10-yr event"           & scenario == scenario_labels["tyr"]) |
      (inund_class == "25-yr event"           & scenario == scenario_labels["tyfr"])
  ) %>%
  group_by(inund_class) %>%
  summarize(
    n          = n(),
    mean_depth = mean(depth_mean, na.rm = TRUE),
    quant25    = quantile(depth_mean, 0.25, na.rm = TRUE),
    quant75    = quantile(depth_mean, 0.75, na.rm = TRUE),
    .groups    = "drop"
  )

print(inund_at_threshold)


# ── Assemble and save ─────────────────────────────────────────────────────────

# Main hydraulic panels
(p_depth / p_vel) | p_delta
ggsave("output/lulc_hydraulics_by_scenario.png",
       width = 15, height = 10, dpi = 150)

# Inundation panels
p_inund_stack / p_inund_depth
ggsave("output/lulc_inundation_frequency.png",
       width = 10, height = 10, dpi = 150)

# =============================================================================
# SECTION 11: Statistical tests
# =============================================================================

for (sc in levels(lulc_hydro_clean$scenario)) {
  dat_sc <- filter(lulc_hydro_clean, scenario == sc, !is.na(depth_mean))
  cat("\n=== Kruskal-Wallis:", sc, "===\n")
  kw_d <- kruskal.test(depth_mean    ~ lc_class, data = dat_sc)
  kw_v <- kruskal.test(velocity_mean ~ lc_class, data = dat_sc)
  cat("  Depth    p =", signif(kw_d$p.value, 3), "\n")
  cat("  Velocity p =", signif(kw_v$p.value, 3), "\n")
}

# Inundation frequency × land cover: chi-square test
cat("\nChi-square: inundation class ~ land cover class\n")
print(chisq.test(table(inundation$lc_class, inundation$inund_class)))

# Eta-squared for Kruskal-Wallis (effect size)
# eta^2 = (H - k + 1) / (n - k) where H = KW statistic, k = n groups

kw_effect_size <- function(data, var, group) {
  kw   <- kruskal.test(as.formula(paste(var, "~", group)), data = data)
  k    <- n_distinct(data[[group]], na.rm = TRUE)
  n    <- sum(!is.na(data[[var]]))
  eta2 <- (kw$statistic - k + 1) / (n - k)
  tibble(variable = var, H = round(kw$statistic, 1),
         k = k, n = n, eta_squared = round(eta2, 3))
}

map_dfr(levels(lulc_hydro_clean$scenario), function(sc) {
  dat <- filter(lulc_hydro_clean, scenario == sc, !is.na(depth_mean))
  bind_rows(
    kw_effect_size(dat, "depth_mean",    "lc_class"),
    kw_effect_size(dat, "velocity_mean", "lc_class")
  ) %>% mutate(scenario = sc)
}) %>%
  select(scenario, variable, eta_squared, H, n) %>%
  print()

# Visualize effect size progression across scenarios
tibble(
  scenario    = factor(c("Baseflow\n(60k)", "5-yr\n(167k)",
                         "10-yr\n(190k)", "25-yr\n(241k)"),
                       levels = c("Baseflow\n(60k)", "5-yr\n(167k)",
                                  "10-yr\n(190k)", "25-yr\n(241k)")),
  depth_eta2    = c(0.117, 0.292, 0.358, 0.400),
  velocity_eta2 = c(0.071, 0.071, 0.070, 0.074)
) %>%
  pivot_longer(-scenario, names_to = "variable", values_to = "eta2") %>%
  mutate(variable = recode(variable,
                           depth_eta2    = "Depth",
                           velocity_eta2 = "Velocity")) %>%
  ggplot(aes(x = scenario, y = eta2, color = variable, group = variable)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  scale_color_manual(values = c(Depth = "#1B3A5C", Velocity = "#D4850A"),
                     name = NULL) +
  scale_y_continuous(limits = c(0, 0.45),
                     labels = scales::label_number(accuracy = 0.01)) +
  labs(title    = "Hydraulic discrimination of land cover classes across flow scenarios",
       subtitle = "Kruskal-Wallis eta-squared  |  Higher = greater among-class separation",
       x = "Flow scenario", y = "Eta-squared effect size") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom")

ggsave("output/eta_squared_by_scenario.png", width = 7, height = 5, dpi = 150)

# =============================================================================
# SECTION 12: Export
# =============================================================================

write_csv(lulc_hydro_clean, "output/lulc_hydraulic_extracted.csv")
write_csv(lulc_summary,     "output/lulc_hydraulic_summary.csv")
write_csv(inundation,       "output/lulc_inundation_frequency.csv")
write_csv(inund_props,      "output/lulc_inundation_proportions.csv")

cat("\nDone.\n")
#######################################################################################

# ── 1. Load lazily — terra reads metadata only, not the full raster ───────────
dtw <- rast("data/hydraulic/dtw_v3/base/LZW_DTW_base.tif")
#dtw <- rast("data/hydraulic/test/dtw_10_yr/dtw_10_filt.tif")
print(dtw)          # safe — just reads header
cat("Resolution:", res(dtw), "\n")
cat("Dimensions:", dim(dtw), "\n")
cat("CRS:", crs(dtw, describe = TRUE)$name, "\n")
cat("Value range (may take a moment):\n")
print(global(dtw, "range", na.rm = TRUE))   # reads full raster but streams it

hist(dtw)

# ── 2. Check if it's actually 37GB of data or mostly NoData ──────────────────
cat("Non-NA cells:", global(dtw, "notNA")[[1]], "\n")
cat("Total cells: ", ncell(dtw), "\n")
cat("% valid:     ", round(global(dtw, "notNA")[[1]] / ncell(dtw) * 100, 1), "%\n")


# Mostly NAs so trim to valid extent
# ── Crop directly to the bounding box of valid cells ─────────────────────────
# trim() removes all-NA rows and columns — fastest way to get to valid extent

dtw_trim <- trim(dtw)
cat("Trimmed extent:", as.vector(ext(dtw_trim)), "\n")
cat("Trimmed dimensions:", dim(dtw_trim), "\n")
cat("Trimmed non-NA cells:", global(dtw_trim, "notNA")[[1]], "\n")

# Save trimmed version — should be a few MB rather than 37GB
writeRaster(dtw_trim,
            "data/hydraulic/dtw_v3/base/dtw_base_trim.tif",
            gdal      = c("COMPRESS=LZW", "PREDICTOR=2",
                          "TILED=YES", "BIGTIFF=IF_NEEDED"),
            overwrite = TRUE)

cat("Saved trimmed raster\n")
cat("File size:", 
    round(file.size("data/hydraulic/DTW_10052026/dtw_trimmed.tif") / 1e6, 1),
    "MB\n")

# Quick plot to verify
plot(dtw_trim,
     main = "Depth to groundwater (trimmed)",
     col  = hcl.colors(100, "Blues", rev = TRUE))

# ── 3. Aggregate to a workable resolution before doing anything else ──────────
# At 1000' x 1000' native resolution this seems large — check actual resolution
# If it somehow got exported at a finer resolution, aggregate first

# Aggregate by factor 4 (reduces file size 16x) for exploratory analysis
dtw_agg <- aggregate(dtw_trim, fact = 4, fun = "mean", na.rm = TRUE)
cat("Aggregated size:", format(object.size(dtw_agg), units = "Mb"), "\n")

# Save aggregated version for faster repeated use
writeRaster(dtw_agg,
            "data/hydraulic/DTW_10052026/dtw_aggregated.tif",
            gdal      = c("COMPRESS=LZW", "BIGTIFF=IF_NEEDED",
                          "TILED=YES", "PREDICTOR=2"),
            overwrite = TRUE)

# ── 4. Crop to hydraulic model footprint before any analysis ──────────────────
# This will dramatically reduce the working size

depth_tyfr <- tyfr_stack[["depth"]]

# Added footprint code back to script
footprint <- ifel(!is.na(depth_tyfr), 1, NA)

# Reproject footprint to DTW CRS (reproject small vector, not big raster)
footprint_dtw_crs <- project(footprint, crs(dtw), method = "near")

# Crop — terra streams this without loading full raster
# Crop DTW to footprint extent first
dtw_crop <- crop(dtw, project(footprint, crs(dtw)))

# Then resample footprint to exactly match the cropped DTW grid
footprint_dtw_aligned <- resample(
  project(footprint, crs(dtw), method = "near"),
  dtw_crop,
  method = "near"
)

# Now mask will work — grids are identical
dtw_masked <- mask(dtw_crop, footprint_dtw_aligned)

cat("DTW masked non-NA cells:", global(dtw_masked, "notNA")[[1]], "\n")
plot(dtw_masked,
     main = "DTW masked to hydraulic footprint",
     col  = hcl.colors(100, "Blues", rev = TRUE))

cat("Cropped raster size:", format(object.size(dtw_masked), units = "Mb"), "\n")
cat("Cropped non-NA cells:", global(dtw_masked, "notNA")[[1]], "\n")

# Save the cropped version — this is your working file going forward
writeRaster(dtw_masked,
            "data/hydraulic/dtw_v3/base/dtw_footprint.tif",
            gdal      = c("COMPRESS=LZW", "BIGTIFF=IF_NEEDED",
                          "TILED=YES", "PREDICTOR=2"),
            overwrite = TRUE)

# ── 5. Quick plot of cropped version to verify it looks right ─────────────────
plot(dtw_masked,
     main    = "Depth to groundwater — hydraulic model footprint",
     col     = hcl.colors(100, "Blues", rev = TRUE),
     maxcell = 500000)   # downsample for plotting without loading full raster


# =============================================================================
# Depth-to-groundwater × LANDFIRE EVT
# =============================================================================

# ── 1. Inspect both rasters before aligning ───────────────────────────────────

cat("DTW CRS:\n");  print(crs(dtw_trim, describe = TRUE))
cat("DTW extent:\n"); print(ext(dtw_trim))
cat("DTW resolution:", res(dtw_trim), "\n")

cat("\nEVT CRS:\n");  print(crs(evt_raster, describe = TRUE))
cat("EVT extent:\n"); print(ext(evt_raster))
cat("EVT resolution:", res(evt_raster), "\n")

# ── 2. Check spatial overlap ──────────────────────────────────────────────────

# Reproject DTW extent to EVT CRS to compare directly
dtw_ext_evt_crs <- project(as.polygons(ext(dtw_trim), crs = crs(dtw_trim)),
                           crs(evt_masked))
cat("\nDTW extent in EVT CRS:\n"); print(ext(dtw_ext_evt_crs))

# ── 3. Align to common grid ───────────────────────────────────────────────────
# Reproject the smaller raster (DTW) to EVT CRS — EVT is 30m, DTW is ~7m
# Aggregate DTW to 30m first to avoid massive upsampling of EVT

dtw_30m <- aggregate(dtw_trim,
                     fact = round(30 / res(dtw_trim)[1]),
                     fun  = "mean", na.rm = TRUE)
cat("\nDTW aggregated to ~30m:", res(dtw_30m), "\n")

# Reproject aggregated DTW to EVT CRS
dtw_evt_crs <- project(dtw_30m, crs(evt_masked),
                       method = "bilinear", threads = TRUE)

# Crop EVT to DTW extent (smaller area) and resample to exact same grid
evt_crop <- crop(evt_masked, ext(dtw_evt_crs))
evt_aligned <- resample(evt_crop, dtw_evt_crs, method = "near")

cat("\nAligned dimensions match:",
    all(dim(dtw_evt_crs) == dim(evt_aligned)), "\n")

# ── 4. Stack and sample ───────────────────────────────────────────────────────

dtw_evt_stack <- c(dtw_evt_crs, evt_aligned)
names(dtw_evt_stack) <- c("dtw", "evt_code")

set.seed(42)
dtw_sample1 <- spatSample(dtw_evt_stack,
                         size   = 100000,
                         method = "random",
                         na.rm  = TRUE) %>%   # only cells with both layers
  as_tibble()

cat("Sampled cells with both DTW and EVT:", nrow(dtw_sample), "\n")

# ── 5. Join EVT labels ────────────────────────────────────────────────────────

# Get attribute table from EVT raster
# evt_attrs <- cats(evt_raster)[[1]] %>%
#   as_tibble() %>%
#   mutate(evt_code = as.factor(EVT_PHYS))

cat("EVT attribute columns:\n"); print(names(evt_attrs))

# Join — use EVT_PHYS for physiognomic groups (15-20 classes)
# or EVT_NAME for detailed types (600+ classes)
dtw_sample <- dtw_sample1 %>%
  filter(evt_code != "Quarries-Strip Mines-Gravel Pits-Well and Wind Pads") %>%
  #left_join(
   # evt_attrs %>% select(
    #                     evt_group = EVT_PHYS,   # broad group
     #                    evt_name  = EVT_NAME),  # detailed type
    #by = "evt_code"
  #) %>%
  #filter(!is.na(evt_group), evt_group != "N/A", evt_group != "") %>%
  # Flag negative DTW as groundwater above surface
  mutate(
    dtw_orig = dtw,
    dtw = -1*dtw_orig,
    dtw_class = case_when(
      dtw < 0              ~ "Above surface",
      dtw <= 1           ~ "0–1 ft",
      dtw <= 2             ~ "1–2 ft",
      dtw <= 3             ~ "2–3 ft",
      dtw <= 4             ~ "3–4 ft",
      dtw <= 5             ~ "4–5 ft",
      dtw <= 6             ~ "5–6 ft",
      TRUE                 ~ "> 6 ft"
    ),
    dtw_class = factor(dtw_class,
                       levels = c("Above surface",
                                  "0–1 ft",
                                  "1–2 ft",   "2–3 ft", 
                                  "3–4 ft",   "4–5 ft",
                                  "5-6 ft",
                                  "> 6 ft"))
  )

cat("\nSampled cells by EVT group:\n")
print(sort(table(dtw_sample$evt_code), decreasing = TRUE))
cat("\nDTW distribution:\n")
print(summary(dtw_sample$dtw))

# ── 6. Summary statistics: DTW by EVT group ───────────────────────────────────

dtw_evt_summary <- dtw_sample %>%
  group_by(evt_code) %>%
  summarize(
    n           = n(),
    dtw_median  = round(median(dtw, na.rm = TRUE), 2),
    dtw_mean    = round(mean(dtw,   na.rm = TRUE), 2),
    dtw_q25     = round(quantile(dtw, 0.25, na.rm = TRUE), 2),
    dtw_q75     = round(quantile(dtw, 0.75, na.rm = TRUE), 2),
    pct_shallow = round(mean(dtw <= 1, na.rm = TRUE) * 100, 1),
    pct_saturated = round(mean(dtw < 0, na.rm = TRUE) * 100, 1),
    .groups     = "drop"
  ) %>%
  arrange(dtw_median)

cat("\nDTW summary by EVT group (ordered shallow to deep):\n")
print(dtw_evt_summary)

# ── 7. Order EVT groups by median DTW for plots ───────────────────────────────

evt_order_dtw <- dtw_evt_summary %>%
  arrange(desc(dtw_median)) %>%   # shallow at top after coord_flip
  pull(evt_code)

dtw_sample <- dtw_sample %>%
  mutate(evt_code = factor(evt_code, levels = evt_order_dtw)) %>%
  filter(!str_detect(evt_code, "Develop"),
         !str_detect(evt_code, "Crop"),
         !str_detect(evt_code, "Urban"))

# ── 8. Plots ──────────────────────────────────────────────────────────────────

# Num classes
dtw_common <- dtw_sample %>%
  group_by(evt_code) %>%
  tally() %>%
  filter(n > 50)

# Raincloud plot: DTW distribution by EVT group
p_dtw_evt <- ggplot(filter(dtw_sample, evt_code %in% dtw_common$evt_code),
                    aes(x = evt_code, y = dtw, fill = evt_code)) +
  #stat_halfeye(adjust = 0.5, width = 0.5, .width = 0,
   #            justification = -0.2, point_colour = NA, alpha = 0.8) +
  geom_boxplot(width = 0.12, #outlier.shape = NA,
               outliers = F,
               alpha = 0.6, color = "grey30") +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "firebrick", linewidth = 0.7) +
  scale_fill_brewer(palette = "Set2", guide = "none") +
  coord_flip() +
  labs(title    = "Depth to groundwater by LANDFIRE vegetation group",
       subtitle = "Red dashed line = ground surface  |  Negative = saturated",
       x        = NULL,
       y        = "Depth to groundwater (m)") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.major.y = element_blank())

ggplot(filter(dtw_sample, evt_code %in% dtw_common$evt_code), 
       aes(x = dtw, y = evt_code)) + 
  ggridges::geom_density_ridges() +
  scale_x_continuous(limits = c(-50, 50)) + 
  geom_vline(xintercept = 0, linetype = "dashed",
             color = "firebrick", linewidth = 0.7) +
  labs(title    = "Depth to groundwater by LANDFIRE vegetation group",
       subtitle = "Red dashed line = ground surface  |  Negative = saturated",
       y        = NULL,
       x        = "Depth to groundwater (m)") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.major.y = element_blank())

ggsave("output/dtw_by_evt_group.png",
       plot = p_dtw_evt, width = 10, height = 7, dpi = 150)

# Stacked bar: DTW class proportions by EVT group
dtw_evt_props <- dtw_sample %>%
  filter(evt_code %in% dtw_common$evt_code) %>%
  group_by(evt_code, dtw_class) %>%
  summarize(n = n(), .groups = "drop") %>%
  group_by(evt_code) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup() %>%
  mutate(evt_code = factor(evt_code, levels = evt_order_dtw))

dtw_colors <- c(
  "Above surface" = "#1B6B3A", 
  "0–1 ft"                    = "#2A7D6F", 
  "1–2 ft"                    = "#7BC67E", 
  "2–3 ft"                    = "#E6C143", # New: Soft Yellow-Gold
  "3–4 ft"                    = "#F5A623", # Shifted original
  "4–5 ft"                    = "#D4850A", # Shifted original
  "5–6 ft"                    = "#A65B0A", # Reddish-Brown bridge
  "> 6 ft"                    = "#8B4513"  
)

p_dtw_stack <- ggplot(dtw_evt_props,
                      aes(x = evt_code, y = pct, fill = dtw_class)) +
  geom_col(width = 0.7, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = dtw_colors, name = "Depth to groundwater") +
  scale_y_continuous(labels = scales::label_number(suffix = "%")) +
  coord_flip() +
  labs(title    = "Depth-to-groundwater class", # by LANDFIRE vegetation group",
       #subtitle = "Proportion of sampled pixels",
       x        = NULL,
       y        = "Proportion of pixels (%)") +
  theme_minimal(base_size = 14) +
  theme(legend.position    = "bottom",
        panel.grid.major.y = element_blank(),
        legend.text        = element_text(size = 8)) +
  guides(fill = guide_legend(nrow = 2))

ggsave("output/dtw_stacked_by_evt.png",
       plot = p_dtw_stack, width = 9, height = 7, dpi = 150)

# Scatter: DTW vs continuous relationship (if useful)
p_dtw_scatter <- dtw_sample %>%
  filter(dtw >= -5, dtw <= 20) %>%   # trim extreme outliers for readability
  ggplot(aes(x = evt_code, y = dtw, color = evt_code)) +
  geom_jitter(width = 0.25, alpha = 0.15, size = 0.4) +
  geom_boxplot(width = 0.4, outlier.shape = NA,
               fill = NA, color = "grey20", linewidth = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "firebrick", linewidth = 0.7) +
  scale_color_brewer(palette = "Set2", guide = "none") +
  coord_flip() +
  labs(title    = "Depth to groundwater by vegetation group",
       subtitle = "Trimmed to –5 to +20 m range",
       x = NULL, y = "Depth to groundwater (m)") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.major.y = element_blank())

ggsave("output/dtw_scatter_evt.png",
       plot = p_dtw_scatter, width = 9, height = 7, dpi = 150)

# ── 9. Kruskal-Wallis ─────────────────────────────────────────────────────────

kw_dtw <- kruskal.test(dtw ~ evt_code, data = dtw_sample)
cat("\nKruskal-Wallis: DTW ~ EVT group\n")
cat("H =", round(kw_dtw$statistic, 1),
    "  df =", kw_dtw$parameter,
    "  p =", signif(kw_dtw$p.value, 3), "\n")

k    <- n_distinct(dtw_sample$evt_code)
n    <- nrow(dtw_sample)
eta2 <- (kw_dtw$statistic - k + 1) / (n - k)
cat("Eta-squared:", round(eta2, 3), "\n")

# ── 10. Export ────────────────────────────────────────────────────────────────

write_csv(dtw_evt_summary, "output/dtw_evt_summary.csv")
write_csv(dtw_evt_props,   "output/dtw_evt_proportions.csv")

cat("\nDone.\n")







##############################################################################
# NLCD

library(FedData)
library(terra)

# Load your existing study area raster
template <- tyfr_stack

# Download and crop NLCD data using the raster as the template
nlcd_raster <- get_nlcd(
  template = template,
  label = "hydraulic_nlcd",
  year = 2021
)

class_freq <- freq(nlcd_raster)
res(nlcd_raster)

nlcd_agg <- aggregate(nlcd_raster, fact = 10)
plot(nlcd_agg)

tyfr_agg <- aggregate(tyfr_stack, fact = 10)
plot(tyfr_agg)

######CLAUDE
library(FedData)
library(terra)

# ── 1. Download NLCD using bounding box template ──────────────────────────────
nlcd_raster <- get_nlcd(
  template = tyfr_stack,
  label    = "hydraulic_nlcd",
  year     = 2021
)

# ── 2. Create hydraulic model footprint mask ──────────────────────────────────
# Use the 25-yr depth raster — largest inundation extent, best footprint proxy.
# Any cell with a valid depth value at ANY flow scenario is "in the domain."
# Combine all four depth layers to capture the full wet footprint.

# Load depth rasters (or use already-loaded stacks)
depth_bf   <- bf_stack[["depth"]]
depth_fyr  <- fyr_stack[["depth"]]
depth_tyr  <- tyr_stack[["depth"]]
depth_tyfr <- tyfr_stack[["depth"]]

# Create a single footprint raster: 1 where any scenario has valid depth, NA elsewhere
footprint <- app(c(depth_bf, depth_fyr, depth_tyr, depth_tyfr),
                 fun = function(x) if_else(any(!is.na(x)), 1, NA_real_))

cat("Footprint non-NA cells:", global(footprint, "notNA")[[1]], "\n")

# ── 3. Reproject footprint to NLCD CRS ───────────────────────────────────────
# NLCD is typically in Albers (EPSG:5070); reproject the footprint to match
# rather than reprojecting the large NLCD raster

nlcd_crs <- crs(nlcd_raster)
cat("NLCD CRS:\n"); print(crs(nlcd_raster, describe = TRUE))

footprint_nlcd_crs <- project(footprint, nlcd_crs,
                              method = "near",    # nearest neighbour for mask
                              threads = TRUE)

# ── 4. Resample footprint to NLCD resolution if needed ───────────────────────
# NLCD is 30m; hydraulic model is 2m (or 20m after aggregation).
# Resample footprint to match NLCD cell size exactly before masking.

footprint_resampled <- resample(footprint_nlcd_crs, nlcd_raster,
                                method = "near")

# ── 5. Mask NLCD to hydraulic footprint ──────────────────────────────────────
nlcd_masked <- mask(nlcd_raster, footprint_resampled)

cat("NLCD cells in footprint:", global(nlcd_masked, "notNA")[[1]], "\n")
cat("NLCD cells in bounding box:", global(nlcd_raster, "notNA")[[1]], "\n")

# ── 6. Save masked NLCD ──────────────────────────────────────────────────────
writeRaster(nlcd_masked,
            "data/nlcd/nlcd_2021_hydraulic_footprint.tif",
            datatype  = "INT1U",    # NLCD class codes fit in unsigned 8-bit
            gdal      = c("COMPRESS=LZW", "BIGTIFF=IF_NEEDED"),
            overwrite = TRUE)

# ── 7. Quick visual check ─────────────────────────────────────────────────────
#cols <- pal_nlcd() %>% 
 # filter(Class %in% unique(nlcd_masked$Class))

plot(nlcd_masked, main = "NLCD 2021 — Hydraulic model footprint only",
     #col = nlcd_colors()
     )   # FedData provides NLCD color palette

# ── 8. Extract NLCD class for each hydraulic raster cell ─────────────────────
# For the inundation frequency analysis: resample NLCD to hydraulic raster CRS
# and resolution so you can do cell-by-cell comparison

# Reproject NLCD masked back to hydraulic raster CRS for extraction
nlcd_hydro_crs <- project(nlcd_masked,
                          crs(depth_tyfr),
                          method  = "near",      # nearest for categorical
                          threads = TRUE)

# Resample to match aggregated hydraulic raster resolution
nlcd_resampled <- resample(nlcd_hydro_crs,
                           aggregate(depth_tyfr, fact = agg_factor),
                           method = "near")

# Stack with depth layers for cell-level comparison
nlcd_depth_stack <- c(
  nlcd_resampled,
  aggregate(depth_bf,   fact = agg_factor, fun = "mean"),
  aggregate(depth_fyr,  fact = agg_factor, fun = "mean"),
  aggregate(depth_tyr,  fact = agg_factor, fun = "mean"),
  aggregate(depth_tyfr, fact = agg_factor, fun = "mean")
)
names(nlcd_depth_stack) <- c("nlcd", "depth_bf", "depth_fyr",
                             "depth_tyr", "depth_tyfr")

# Sample cells for analysis (full raster may be millions of cells)
set.seed(42)
nlcd_sample <- spatSample(nlcd_depth_stack,
                          size   = 1000000,
                          method = "random",
                          na.rm  = FALSE) %>%   # keep NAs to assess coverage
  as_tibble() %>%
  filter(!is.na(nlcd)) %>%                        # must have NLCD class
  mutate(
    # Inundation flags per scenario
    inund_bf   = !is.na(depth_bf),
    inund_fyr  = !is.na(depth_fyr),
    inund_tyr  = !is.na(depth_tyr),
    inund_tyfr = !is.na(depth_tyfr),
    # Inundation frequency class
    inund_class = case_when(
      inund_bf                    ~ "Permanent / baseflow",
      !inund_bf  & inund_fyr      ~ "5-yr event",
      !inund_fyr & inund_tyr      ~ "10-yr event",
      !inund_tyr & inund_tyfr     ~ "25-yr event",
      TRUE                        ~ "Not inundated (>25-yr)"
    ),
    inund_class = factor(inund_class, levels = inund_levels),
    # NLCD class labels (add more as needed for your domain)
    nlcd_label = case_when(
      nlcd == 11  ~ "Open Water",
      nlcd == 21  ~ "Developed, Open Space",
      nlcd == 22  ~ "Developed, Low Intensity",
      nlcd == 23  ~ "Developed, Medium Intensity",
      nlcd == 24  ~ "Developed, High Intensity",
      nlcd == 31  ~ "Barren Land",
      nlcd == 41  ~ "Deciduous Forest",
      nlcd == 42  ~ "Evergreen Forest",
      nlcd == 43  ~ "Mixed Forest",
      nlcd == 52  ~ "Shrub/Scrub",
      nlcd == 71  ~ "Grassland/Herbaceous",
      nlcd == 81  ~ "Pasture/Hay",
      nlcd == 82  ~ "Cultivated Crops",
      nlcd == 90  ~ "Woody Wetlands",
      nlcd == 95  ~ "Emergent Herbaceous Wetlands",
      TRUE        ~ paste0("Class ", nlcd)
    )
  )

cat("\nNLCD classes in sample:\n")
print(table(nlcd_sample$nlcd_label))

cat("\nInundation class distribution:\n")
print(table(nlcd_sample$nlcd_label, nlcd_sample$inund_class))

# Inundation frequency proportions by NLCD class
nlcd_inund_props <- nlcd_sample %>%
  filter(!is.na(nlcd_label)) %>%
  group_by(nlcd_label, inund_class) %>%
  summarize(n = n(), .groups = "drop") %>%
  group_by(nlcd_label) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup()

# Order NLCD classes by proportion permanently inundated (most to least)
nlcd_order <- nlcd_inund_props %>%
  filter(inund_class == "Not inundated (>25-yr)") %>%
  arrange(pct) %>%
  pull(nlcd_label)

# Include any classes with zero permanent inundation at the bottom
nlcd_order <- c(
  nlcd_order,
  setdiff(unique(nlcd_inund_props$nlcd_label), nlcd_order)
)

nlcd_inund_props <- nlcd_inund_props %>%
  mutate(nlcd_label = factor(nlcd_label, levels = rev(nlcd_order))) %>%
  filter(!str_detect(nlcd_label, "Developed"))

# Plot
ggplot(nlcd_inund_props, aes(x = nlcd_label, y = pct, fill = inund_class)) +
  geom_col(width = 0.7, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = inund_colors, name = "Inundation frequency") +
  scale_y_continuous(labels = scales::label_number(suffix = "%")) +
  coord_flip() +
  labs(
    title    = "Inundation frequency by NLCD land cover class",
    #subtitle = "Proportion of sampled pixels by inundation class  |  Hydraulic model footprint only",
    x        = NULL,
    y        = "Percent cover"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position    = "bottom",
    panel.grid.major.y = element_blank(),
    legend.text        = element_text(size = 8)
  ) +
  guides(fill = guide_legend(nrow = 2))

ggsave("output/nlcd_inundation_frequency.png",
       width = 9, height = 6, dpi = 150)

library(rlandfire)
library(terra)

# ── 1. Download LANDFIRE EVT ──────────────────────────────────────────────────
# rlandfire::landfireAPI() is the main download function
# Requires free API key from https://lfps.usgs.gov/helpdocs/productslist.html

# Get bounding box from hydraulic raster in lat/lon (LANDFIRE needs WGS84)
bbox_wgs84 <- tyfr_stack %>%
  project("EPSG:4326") %>%
  ext()

aoi <- c(
  as.character(bbox_wgs84$xmin),
  as.character(bbox_wgs84$ymin),
  as.character(bbox_wgs84$xmax),
  as.character(bbox_wgs84$ymax)
)

cat("AOI:", aoi, "\n")  # verify before submitting

lf_evt <- rlandfire::landfireAPIv2(
  products   = "LF2024_EVT",
  aoi        = aoi,
  projection = 5070,
  resolution = 30,
  path       = "data/landfire",
  email      = "stowe.edward@gmail.com"
)

lf_dir <- file.path(tempdir(), "lf")
utils::unzip(path, exdir = lf_dir)

evt_raster <- terra::rast(list.files(lf_dir, pattern = ".tif$", 
                             full.names = TRUE, 
                             recursive = TRUE))

# rlandfire returns file paths — load with terra
#evt_raster <- rast(lf_evt)
cat("EVT raster loaded:\n"); print(lf)

# ── 2. Mask to hydraulic footprint (same as NLCD workflow) ───────────────────

footprint_lf_crs <- project(footprint, crs(evt_raster),
                            method = "near", threads = TRUE)
footprint_resampled_lf <- resample(footprint_lf_crs, evt_raster,
                                   method = "near")
evt_masked <- mask(evt_raster, footprint_resampled_lf)

writeRaster(evt_masked,filename = "data/landfire_out/evt_2023_hydraulic_footprint.tif",
            datatype  = "INT2U",
            gdal      = c("COMPRESS=LZW", "BIGTIFF=IF_NEEDED"),
            overwrite = TRUE)

# ── 3. Get EVT class labels from the raster attribute table ──────────────────
# LANDFIRE EVT codes have a lookup table built into the raster
evt_levels <- cats(evt_masked)[[1]]
cat("\nEVT attribute table columns:\n"); print(names(evt_levels))
cat("\nFirst 20 EVT classes:\n"); print(head(evt_levels, 20))

# ── 4. Reproject and resample to hydraulic raster CRS ────────────────────────

evt_hydro_crs <- project(evt_masked, crs(depth_tyfr),
                         method = "near", threads = TRUE)

evt_resampled <- resample(
  evt_hydro_crs,
  aggregate(depth_tyfr, fact = agg_factor),
  method = "near"
)

# ── 5. Stack with depth layers and sample ────────────────────────────────────

evt_depth_stack <- c(
  evt_resampled,
  aggregate(depth_bf,   fact = agg_factor, fun = "mean"),
  aggregate(depth_fyr,  fact = agg_factor, fun = "mean"),
  aggregate(depth_tyr,  fact = agg_factor, fun = "mean"),
  aggregate(depth_tyfr, fact = agg_factor, fun = "mean")
)
names(evt_depth_stack) <- c("evt", "depth_bf", "depth_fyr",
                            "depth_tyr", "depth_tyfr")

set.seed(42)
evt_sample <- spatSample(evt_depth_stack,
                         size   = 1000000,
                         method = "random",
                         na.rm  = FALSE) %>%
  as_tibble() %>%
  filter(!is.na(evt)) %>%
  mutate(
    inund_bf   = !is.na(depth_bf),
    inund_fyr  = !is.na(depth_fyr),
    inund_tyr  = !is.na(depth_tyr),
    inund_tyfr = !is.na(depth_tyfr),
    inund_class = case_when(
      inund_bf                ~ "Permanent / baseflow",
      !inund_bf  & inund_fyr  ~ "5-yr event",
      !inund_fyr & inund_tyr  ~ "10-yr event",
      !inund_tyr & inund_tyfr ~ "25-yr event",
      TRUE                    ~ "Not inundated (>25-yr)"
    ),
    inund_class = factor(inund_class, levels = inund_levels)
  ) %>%
  # Join EVT labels from attribute table
  left_join(
    evt_levels, #%>% select(value = Value, evt_label = EVT_NAME),
    by = c("evt" = "EVT_NAME")
  )

cat("\nEVT classes in sample:\n")
print(sort(table(evt_sample$evt), decreasing = TRUE))

# ── 6. Option: aggregate to EVT groups for cleaner plot ──────────────────────
# EVT has 600+ classes — too many for a stacked bar.
# EVT_GROUP or EVT_PHYS (physiognomic group) gives 15-20 meaningful categories.
# Check if these columns exist in the attribute table:
cat("\nAttribute table columns:\n"); print(names(evt_levels))

# If EVT_PHYS exists, use it as the grouping variable
#evt_sample <- evt_sample %>%
 # left_join(
  #  evt_levels %>% select(value = Value, evt_group = EVT_PHYS),
  #  by = c("evt" = "value")
  #) %>%
  #mutate(evt_group = if_else(is.na(evt_group), "Unknown", evt_group))

# ── 7. Stacked bar chart ──────────────────────────────────────────────────────

evt_inund_props <- evt_sample %>%
  #filter(!is.na(evt_group), evt_group != "Unknown") %>%
  #group_by(evt_group, inund_class) %>%
  group_by(EVT_GP_N, inund_class) %>%
  summarize(n = n(), .groups = "drop") %>%
  group_by(EVT_GP_N) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup()

evt_order <- evt_inund_props %>%
  filter(inund_class == "Not inundated (>25-yr)") %>%
  arrange(pct) %>%
  pull(EVT_GP_N)

evt_order <- c(evt_order,
               setdiff(unique(evt_inund_props$EVT_GP_N), evt_order))

evt_inund_props <- mutate(evt_inund_props,
                          EVT_GP_N = factor(EVT_GP_N, levels = rev(evt_order)))

evt_grp_nums <- evt_inund_props %>% group_by(EVT_GP_N) %>% summarize(n = mean(n)) %>%
  filter(n > 20)

evt_inund_props2 <- filter(evt_inund_props, 
                           EVT_GP_N %in% evt_grp_nums$EVT_GP_N,
                           !str_detect(EVT_GP_N, "Developed"))

ggplot(evt_inund_props2, aes(x = EVT_GP_N, y = pct, fill = inund_class)) +
  geom_col(width = 0.7, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = inund_colors, name = "Inundation frequency") +
  scale_y_continuous(labels = scales::label_number(suffix = "%")) +
  coord_flip() +
  labs(
    title    = "Inundation frequency by LANDFIRE vegetation group",
    #subtitle = "EVT physiognomic groups  |  Hydraulic model footprint  |  2023 LANDFIRE",
    x        = NULL,
    y        = "Percent cover"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position    = "bottom",
    panel.grid.major.y = element_blank(),
    legend.text        = element_text(size = 8)
  ) +
  guides(fill = guide_legend(nrow = 2))

ggsave("output/evt_inundation_frequency.png",
       width = 9, height = 7, dpi = 150)

# =============================================================================
# Cross-classification: LTRM LULC × NLCD × LANDFIRE EVT
# =============================================================================

library(tidyverse)
library(terra)
library(sf)

# ── 1. Rasterize LTRM LULC polygons to match NLCD grid ───────────────────────
# NLCD at 30m is the coarsest — use as the common reference grid
# so all three systems are on the same cells

# lulc_clip is already in raster CRS from earlier work
# Project to NLCD CRS first
lulc_nlcd_crs <- st_transform(lulc_clip, crs = crs(nlcd_masked))

# Rasterize using the lc_class field
# terra needs a numeric field — create a numeric code
lc_levels <- tibble(
  lc_class = sort(unique(lulc_nlcd_crs$lc_class))
) %>%
  mutate(lc_code = row_number())

lulc_nlcd_crs <- lulc_nlcd_crs %>%
  left_join(lc_levels, by = "lc_class")

lulc_rast <- rasterize(vect(lulc_nlcd_crs),
                       nlcd_masked,          # use as template grid
                       field = "lc_code",
                       fun   = "max")      # majority would be better but slower
names(lulc_rast) <- "ltrm_code"

cat("LTRM rasterized:", global(lulc_rast, "notNA")[[1]], "cells\n")

# ── 2. Align all three rasters to the same grid ───────────────────────────────
# NLCD and LTRM are already on the same grid.
# Resample EVT to match (nearest neighbour for categorical).

evt_aligned <- resample(evt_raster, nlcd_masked, method = "near")
names(evt_aligned)  <- "evt_code"
names(nlcd_masked)  <- "nlcd_code"

# ── 3. Stack and sample ───────────────────────────────────────────────────────

lc_stack <- c(lulc_rast, nlcd_masked, evt_aligned)

set.seed(42)
lc_sample <- spatSample(lc_stack,
                        size   = 2000000,
                        method = "random",
                        na.rm  = FALSE) %>%
  as_tibble() %>%
  filter(!is.na(ltrm_code) | !is.na(nlcd_code) | !is.na(evt_code))

cat("Sampled cells:", nrow(lc_sample), "\n")
cat("Cells with all three:", sum(complete.cases(lc_sample)), "\n")

# ── 4. Join labels ────────────────────────────────────────────────────────────

# LTRM labels
lc_sample <- lc_sample %>%
  left_join(lc_levels, by = c("ltrm_code" = "lc_code"))

# NLCD labels (reuse from earlier)
nlcd_labels <- tribble(
  ~nlcd_code, ~nlcd_label,
  11,  "Open Water",
  21,  "Developed, Open Space",
  22,  "Developed, Low Intensity",
  23,  "Developed, Medium Intensity",
  24,  "Developed, High Intensity",
  31,  "Barren Land",
  41,  "Deciduous Forest",
  42,  "Evergreen Forest",
  43,  "Mixed Forest",
  52,  "Shrub/Scrub",
  71,  "Grassland/Herbaceous",
  81,  "Pasture/Hay",
  82,  "Cultivated Crops",
  90,  "Woody Wetlands",
  95,  "Emergent Herbaceous Wetlands"
) %>%
  mutate(nlcd_code = as.factor(nlcd_code))

# EVT physiognomic group labels from attribute table
evt_label_lookup <- cats(evt_raster)[[1]] %>%
  as_tibble() %>%
  select(evt_code = Value, evt_label = EVT_PHYS) %>%  # or EVT_NAME for detailed
  mutate(evt_code = as.factor(evt_code))

lc_sample <- lc_sample %>%
  left_join(nlcd_labels,      by = "nlcd_code") %>%
  left_join(evt_label_lookup, by = "evt_code")

# ── 5. Pairwise cross-tabs ────────────────────────────────────────────────────

# LTRM × NLCD
ltrm_nlcd <- lc_sample %>%
  filter(!is.na(lc_class), !is.na(nlcd_code)) %>%
  count(lc_class, nlcd_code) %>%
  group_by(lc_class) %>%
  mutate(pct_of_ltrm = n / sum(n) * 100) %>%
  ungroup() %>%
  arrange(lc_class, desc(pct_of_ltrm))

cat("\nTop NLCD class within each LTRM class:\n")
ltrm_nlcd %>%
  group_by(lc_class) %>%
  slice_max(pct_of_ltrm, n = 3) %>%
  print(n = 100)

ltrm_nlcd %>%
  group_by(lc_class) %>%
  slice_max(pct_of_ltrm, n = 1)

# LTRM × EVT
ltrm_evt <- lc_sample %>%
  filter(!is.na(lc_class), !is.na(evt_code)) %>%
  count(lc_class, evt_code) %>%
  group_by(lc_class) %>%
  mutate(pct_of_ltrm = n / sum(n) * 100) %>%
  ungroup() %>%
  arrange(lc_class, desc(pct_of_ltrm))

cat("\nTop EVT class within each LTRM class:\n")
ltrm_evt %>%
  group_by(lc_class) %>%
  slice_max(pct_of_ltrm, n = 3) %>%
  print(n = 100)

ltrm_evt %>%
  group_by(lc_class) %>%
  slice_max(pct_of_ltrm, n = 1)

# NLCD × EVT
nlcd_evt <- lc_sample %>%
  filter(!is.na(nlcd_code), !is.na(evt_code)) %>%
  count(nlcd_code, evt_code) %>%
  group_by(nlcd_code) %>%
  mutate(pct_of_nlcd = n / sum(n) * 100) %>%
  ungroup() %>%
  arrange(nlcd_code, desc(pct_of_nlcd))

cat("\nTop EVT class within each NLCD class:\n")
nlcd_evt %>%
  group_by(nlcd_code) %>%
  slice_max(pct_of_nlcd, n = 3) %>%
  print(n = 100)

nlcd_evt %>%
  group_by(nlcd_code) %>%
  slice_max(pct_of_nlcd, n = 1) 
# ── 6. Visualize: LTRM × NLCD heatmap ────────────────────────────────────────

# Normalize within LTRM class (rows sum to 100%)
ltrm_nlcd_mat <- ltrm_nlcd %>%
  mutate(lc_class   = str_wrap(lc_class,   20),
         nlcd_code = str_wrap(nlcd_code, 20)) %>%
  filter(!str_detect(lc_class, "Develop"),
         !str_detect(lc_class, "Road"),
         !str_detect(lc_class, "Agriculture"),
         !str_detect(nlcd_code, "Develop|Crop|Hay"))

ggplot(ltrm_nlcd_mat, aes(x = nlcd_code, y = lc_class, fill = pct_of_ltrm)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = if_else(pct_of_ltrm >= 5,
                                paste0(round(pct_of_ltrm), "%"), "")),
            size = 2.8, color = "white", fontface = "bold") +
  scale_fill_distiller(palette  = "YlGnBu", direction = 1,
                       name    = "% of LTRM\nclass pixels",
                       limits  = c(0, 100)) +
  labs(title    = "LTRM Land Cover × NLCD Cross-classification",
       #subtitle = "% of each LTRM class falling in each NLCD class",
       x = "NLCD class", y = "LTRM class") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x  = element_text(angle = 40, hjust = 1, size = 8),
        axis.text.y  = element_text(size = 8),
        panel.grid   = element_blank(),
        legend.position = "right")

ggsave("output/ltrm_nlcd_crossclass.png", width = 11, height = 8, dpi = 150)

# LTRM × EVT heatmap
ltrm_evt_mat <- ltrm_evt %>%
  mutate(lc_class  = str_wrap(lc_class,  20),
         #evt_code = str_wrap(evt_code, 20)
  ) %>%
  filter(!str_detect(evt_code, "Develop"),
         !str_detect(lc_class, "Develop"),
         !str_detect(lc_class, "Road"),
         !str_detect(lc_class, "Agriculture"),
         !str_detect(evt_code, "Crop"))

ggplot(ltrm_evt_mat, aes(x = evt_code, y = lc_class, fill = pct_of_ltrm)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = if_else(pct_of_ltrm >= 5,
                                paste0(round(pct_of_ltrm), "%"), "")),
            size = 2.8, color = "white", fontface = "bold") +
  scale_fill_distiller(palette  = "YlOrRd", direction = 1,
                       name    = "% of LTRM\nclass pixels",
                       limits  = c(0, 100)) +
  labs(title    = "LTRM Land Cover × LANDFIRE EVT Cross-classification",
       #subtitle = "% of each LTRM class falling in each EVT physiognomic group",
       x = "LANDFIRE EVT group", y = "LTRM class") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x  = element_text(angle = 60, hjust = 1, size = 8),
        axis.text.y  = element_text(size = 8),
        panel.grid   = element_blank(),
        legend.position = "right")

ggsave("output/ltrm_evt_crossclass.png", width = 11, height = 8, dpi = 150)

# NLCD × EVT heatmap
nlcd_evt_mat <- nlcd_evt %>%
  #mutate(lc_class  = str_wrap(lc_class,  20),
  #evt_code = str_wrap(evt_code, 20)
  #) %>%
  filter(!str_detect(evt_code, "Develop"),
         !str_detect(evt_code, "Crop"),
         !str_detect(nlcd_code, "Develop|Crop|Hay"))

ggplot(nlcd_evt_mat, aes(x = evt_code, y = nlcd_code, fill = pct_of_nlcd)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = if_else(pct_of_nlcd >= 5,
                                paste0(round(pct_of_nlcd), "%"), "")),
            size = 2.8, color = "white", fontface = "bold") +
  scale_fill_distiller(palette  = "YlOrRd", direction = 1,
                       name    = "% of NLCD\nclass pixels",
                       limits  = c(0, 100)) +
  labs(title    = "NLCD Land Cover × LANDFIRE EVT Cross-classification",
       #subtitle = "% of each LTRM class falling in each EVT physiognomic group",
       x = "LANDFIRE EVT group", y = "NLCD class") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x  = element_text(angle = 60, hjust = 1, size = 8),
        axis.text.y  = element_text(size = 8),
        panel.grid   = element_blank(),
        legend.position = "right")

ggsave("output/ltrm_evt_crossclass.png", width = 11, height = 8, dpi = 150)

# ── 7. Three-way summary: dominant combo per cell ─────────────────────────────
# For each unique combination of all three systems, count cells

three_way <- lc_sample %>%
  filter(complete.cases(lc_class, nlcd_code, evt_code)) %>%
  count(lc_class, nlcd_label, evt_label, sort = TRUE) %>%
  mutate(pct_total = n / sum(n) * 100)

cat("\nTop 30 three-way land cover combinations:\n")
print(head(three_way, 30))

write_csv(three_way, "output/three_way_landcover_crossclass.csv")

# ── 8. Export all pairwise tables ─────────────────────────────────────────────

write_csv(ltrm_nlcd, "output/ltrm_nlcd_crossclass.csv")
write_csv(ltrm_evt,  "output/ltrm_evt_crossclass.csv")
write_csv(nlcd_evt,  "output/nlcd_evt_crossclass.csv")

cat("\nDone.\n")

