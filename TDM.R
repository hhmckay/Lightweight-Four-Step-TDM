# ============================================================
# Lightweight 4-step travel demand model (R)
# TAZs: Census tracts
# Trip gen: ACS households + LEHD/LODES WAC jobs
# Trip dist: gravity (exp impedance on free-flow skim)
# Mode choice: auto only
# Assignment: stochastic (NOT all-or-nothing) using
#             Monte Carlo stochastic shortest paths (positive weights)
#             + MSA + BPR
# Network: OSM major roads only
# ============================================================

# ---- packages ----
pkgs <- c(
  "sf", "dplyr", "tidyr", "purrr", "stringr", "units",
  "tigris", "tidycensus", "lehdr", "osmdata",
  "igraph", "data.table"
)
to_install <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
if (length(to_install) > 0) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))

options(tigris_use_cache = TRUE)
sf::sf_use_s2(FALSE)

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ============================================================
# 0) USER INPUTS
# ============================================================

# Geography (start small: one county)
state_abbr  <- "CA"
county_name <- "Tulare"

# Data years
acs_year   <- 2023
lodes_year <- 2021  # adjust if unavailable for your state/year

# Census API key (run once per machine)
# tidycensus::census_api_key("YOUR_KEY_HERE", install = TRUE, overwrite = TRUE)

# Trip generation (toy defaults)
trips_per_hh <- 3.0  # daily productions per household (simple)
attr_balancing <- TRUE

# Gravity / friction
lambda <- 0.08  # 1/min

# OSM major roads
major_highways <- c("motorway", "trunk", "primary", "secondary")

# BPR
bpr_alpha <- 0.15
bpr_beta  <- 4

# Assignment controls
msa_iters <- 7                 # iterations
theta     <- 0.12               # higher => less randomness
mc_draws  <- 6                  # stochastic shortest-path draws per OD per iter
skim_max_minutes <- 30          # ignore OD pairs with skim > this
min_speed_kmh <- 5              # avoid divide-by-zero
min_weight_min <- 1e-3          # ensure strictly positive weights

set.seed(1)

# ============================================================
# helpers
# ============================================================

parse_num <- function(x) suppressWarnings(as.numeric(stringr::str_extract(x, "[0-9]+")))
mph_to_kmh <- function(mph) mph * 1.60934

speed_kmh_default <- function(hwy) {
  dplyr::case_when(
    hwy == "motorway"  ~ 105,
    hwy == "trunk"     ~ 90,
    hwy == "primary"   ~ 70,
    hwy == "secondary" ~ 55,
    hwy == "tertiary"  ~ 40,
    TRUE ~ 35
  )
}

lanes_default <- function(hwy) {
  dplyr::case_when(
    hwy %in% c("motorway", "trunk") ~ 3,
    hwy == "primary"               ~ 2,
    TRUE                           ~ 1
  )
}

cap_per_lane_vph <- function(hwy) {
  dplyr::case_when(
    hwy %in% c("motorway", "trunk") ~ 2000,
    hwy == "primary"               ~ 1600,
    hwy == "secondary"             ~ 1200,
    TRUE                           ~ 900
  )
}

bpr_time <- function(t0, v, cap, alpha = bpr_alpha, beta = bpr_beta) {
  t0 * (1 + alpha * (pmax(v, 0) / pmax(cap, 1e-6))^beta)
}

# ============================================================
# 1) BUILD TAZs (tracts)
# ============================================================

tracts_sf <- tigris::tracts(
  state  = state_abbr,
  county = county_name,
  year   = 2020,
  cb     = TRUE,
  class  = "sf"
) %>%
  st_transform(4326) %>%
  dplyr::select(GEOID, NAME, geometry)

centroids <- tracts_sf %>%
  st_centroid() %>%
  dplyr::select(GEOID) %>%
  dplyr::mutate(
    x = st_coordinates(geometry)[, 1],
    y = st_coordinates(geometry)[, 2]
  ) %>%
  st_drop_geometry()

# ============================================================
# 2) TRIP GENERATION: ACS households + LODES WAC jobs
# ============================================================

acs_vars <- c(hh = "B11001_001") # total households

hh_df <- tidycensus::get_acs(
  geography = "tract",
  variables = acs_vars,
  year      = acs_year,
  state     = state_abbr,
  county    = county_name,
  geometry  = FALSE
) %>%
  dplyr::select(GEOID, estimate) %>%
  dplyr::rename(households = estimate)

wac <- lehdr::grab_lodes(
  state      = state_abbr,
  year       = lodes_year,
  lodes_type = "wac",
  job_type   = "JT00",   # all jobs
  segment    = "S000",   # all sectors
  agg_geo    = "tract"
)

wac_cols <- names(wac)
tract_col <- dplyr::case_when(
  "w_tract" %in% wac_cols ~ "w_tract",
  "h_tract" %in% wac_cols ~ "h_tract",
  "tract"   %in% wac_cols ~ "tract",
  TRUE ~ NA_character_
)
if (is.na(tract_col)) stop("Couldn't find tract id column in WAC output. Check names(wac).")

jobs_df <- wac %>%
  dplyr::rename(GEOID = !!tract_col) %>%
  dplyr::group_by(GEOID) %>%
  dplyr::summarise(jobs = sum(.data$C000, na.rm = TRUE), .groups = "drop")

taz <- tracts_sf %>%
  st_drop_geometry() %>%
  dplyr::left_join(hh_df, by = "GEOID") %>%
  dplyr::left_join(jobs_df, by = "GEOID") %>%
  dplyr::mutate(
    households = dplyr::coalesce(households, 0),
    jobs       = dplyr::coalesce(jobs, 0),
    P = households * trips_per_hh,
    A = jobs
  )

if (attr_balancing) {
  if (sum(taz$A) > 0) taz$A <- taz$A * (sum(taz$P) / sum(taz$A))
}

# ============================================================
# 3) ROAD NETWORK (OSM major roads) -> simple directed graph
# ============================================================

bbox <- st_bbox(tracts_sf)

q <- osmdata::opq(bbox = bbox) %>%
  osmdata::add_osm_feature(key = "highway", value = major_highways)

osm <- osmdata::osmdata_sf(q)

roads <- osm$osm_lines
if (is.null(roads) || nrow(roads) == 0) stop("No OSM roads returned. Try expanding bbox or changing highway filter.")

roads <- roads %>%
  dplyr::filter(.data$highway %in% major_highways) %>%
  st_transform(3857) %>%
  dplyr::mutate(
    length_m  = as.numeric(st_length(geometry)),
    length_km = length_m / 1000
  ) %>%
  dplyr::mutate(
    lanes = dplyr::coalesce(parse_num(.data$lanes), lanes_default(.data$highway)),
    speed_kmh = dplyr::case_when(
      "maxspeed" %in% names(.) & !is.na(parse_num(.data$maxspeed)) &
        (stringr::str_detect(.data$maxspeed, "mph") | parse_num(.data$maxspeed) <= 85) ~
        mph_to_kmh(parse_num(.data$maxspeed)),
      "maxspeed" %in% names(.) & !is.na(parse_num(.data$maxspeed)) ~
        parse_num(.data$maxspeed),
      TRUE ~ speed_kmh_default(.data$highway)
    ),
    t0_min = (length_km / pmax(speed_kmh, min_speed_kmh)) * 60,
    cap_vph = lanes * cap_per_lane_vph(.data$highway)
  )

# ---- endpoints -> nodes (lightweight topology) ----
get_endpoints <- function(lines_sf) {
  coords <- st_coordinates(lines_sf)
  dt <- data.table::as.data.table(coords)
  dt[, idx := seq_len(.N), by = .(L1)]
  dt[, n := .N, by = .(L1)]
  dt[idx %in% c(1, n), .(L1, X, Y, idx)]
}

ends <- get_endpoints(roads)

# snap coords to reduce duplicates; tweak rounding if disconnected/overmerged
ends[, Xr := round(X, 1)]
ends[, Yr := round(Y, 1)]
nodes <- unique(ends[, .(Xr, Yr)])
nodes[, node_id := .I]

ends <- merge(ends, nodes, by = c("Xr", "Yr"))
edge_nodes <- ends[order(L1, idx), .(from = node_id[1], to = node_id[.N]), by = L1]

roads_dt <- data.table::as.data.table(roads)
roads_dt[, road_row := .I]
edge_nodes[, road_row := L1]

edges <- merge(
  edge_nodes[, .(road_row, from, to)],
  roads_dt[, .(road_row, highway, t0_min, cap_vph)],
  by = "road_row",
  all.x = TRUE
)

# assume bidirectional (lightweight)
edges_dir <- rbind(
  edges[, .(from, to, highway, t0_min, cap_vph)],
  edges[, .(from = to, to = from, highway, t0_min, cap_vph)]
)

# ---- de-duplicate parallel edges (fixes "condition has length > 1") ----
edges_dir_dt <- data.table::as.data.table(edges_dir)
edges_dir_dt <- edges_dir_dt[
  ,
  .(
    highway = highway[which.min(t0_min)],
    t0_min  = min(t0_min, na.rm = TRUE),
    cap_vph = sum(cap_vph, na.rm = TRUE)
  ),
  by = .(from, to)
]
edges_dir <- as.data.frame(edges_dir_dt)

# build igraph
g_ig <- igraph::graph_from_data_frame(
  edges_dir,
  directed = TRUE,
  vertices = nodes[, .(node_id)]
)
E(g_ig)$t0_min  <- edges_dir$t0_min
E(g_ig)$cap_vph <- edges_dir$cap_vph
E(g_ig)$time    <- edges_dir$t0_min  # current time weight (updated during assignment)
V(g_ig)$name <- as.character(V(g_ig)$name)

# edge lookup (from,to) -> row index in edges_dir (now unique)
edge_key <- data.table::data.table(from = edges_dir$from, to = edges_dir$to, eidx = seq_len(nrow(edges_dir)))
data.table::setkey(edge_key, from, to)

# ============================================================
# 4) SNAP TRACT CENTROIDS TO NETWORK + BUILD FREE-FLOW SKIMS
# ============================================================

nodes_sf <- sf::st_as_sf(nodes, coords = c("Xr", "Yr"), crs = 3857)
cent_sf  <- st_as_sf(centroids, coords = c("x", "y"), crs = 4326) %>% st_transform(3857)

nearest_node <- function(pt, nodes_sf, nodes_tbl) {
  idx <- st_nearest_feature(pt, nodes_sf)
  nodes_tbl$node_id[idx]
}

centroids$node_id <- vapply(
  seq_len(nrow(cent_sf)),
  function(i) nearest_node(cent_sf[i, ], nodes_sf, nodes),
  integer(1)
)

# robust skim: compute on unique valid snapped nodes then expand to tract x tract
geo <- centroids$GEOID
nid <- as.character(centroids$node_id)
valid <- !is.na(nid) & nid %in% V(g_ig)$name
u_nodes <- unique(nid[valid])

D <- igraph::distances(
  g_ig,
  v  = u_nodes,
  to = u_nodes,
  weights = E(g_ig)$t0_min,
  mode = "out"
)
D[is.infinite(D)] <- NA_real_

skim <- matrix(NA_real_, nrow = length(geo), ncol = length(geo),
               dimnames = list(geo, geo))
idx <- match(nid[valid], u_nodes)
skim[valid, valid] <- D[idx, idx]
skim[skim > skim_max_minutes] <- NA_real_

# ============================================================
# 5) TRIP DISTRIBUTION (gravity)
# ============================================================

G <- as.data.table(skim, keep.rownames = "i")
G <- data.table::melt(G, id.vars = "i", variable.name = "j", value.name = "cmin", na.rm = TRUE)

taz_dt <- as.data.table(taz[, c("GEOID", "P", "A")])
data.table::setnames(taz_dt, "GEOID", "i")
G <- merge(G, taz_dt, by = "i", all.x = TRUE)

taz_dt_j <- copy(taz_dt)
data.table::setnames(taz_dt_j, c("i", "P", "A"), c("j", "Pj", "Aj"))
G <- merge(G, taz_dt_j[, .(j, Aj)], by = "j", all.x = TRUE)

G[, f := exp(-lambda * cmin)]
G[, numer := Aj * f]
G[, denom := sum(numer, na.rm = TRUE), by = i]
G[, Tij := data.table::fifelse(denom > 0, P * numer / denom, 0)]

# OD list with node ids
od <- G[Tij > 0, .(
  i, j,
  from_node = centroids$node_id[match(i, centroids$GEOID)],
  to_node   = centroids$node_id[match(j, centroids$GEOID)],
  q = Tij
)]
od <- od[!is.na(from_node) & !is.na(to_node) & from_node != to_node]
od <- od[as.character(from_node) %in% V(g_ig)$name & as.character(to_node) %in% V(g_ig)$name]

# ============================================================
# 6) STOCHASTIC ASSIGNMENT (NOT all-or-nothing)
#    Positive stochasticity: multiplicative lognormal noise on edge times
#    MSA averaging + BPR updating
# ============================================================

v <- rep(0, nrow(edges_dir))
t_cur <- edges_dir$t0_min

for (it in seq_len(msa_iters)) {
  
  # update current edge times on igraph
  E(g_ig)$time <- t_cur
  
  v_new <- rep(0, nrow(edges_dir))
  
  # lognormal noise spread: higher theta => less randomness
  sd_ln <- 1 / pmax(theta, 1e-9)
  
  for (r in seq_len(nrow(od))) {
    o <- as.character(od$from_node[r])
    d <- as.character(od$to_node[r])
    q <- od$q[r]
    
    path_counts <- list()
    
    for (m in seq_len(mc_draws)) {
      # multiplicative positive noise => weights stay > 0 (no negative cycles)
      w <- E(g_ig)$time * exp(stats::rnorm(igraph::ecount(g_ig), mean = 0, sd = sd_ln))
      w <- pmax(w, min_weight_min)
      
      sp <- igraph::shortest_paths(g_ig, from = o, to = d, weights = w)$vpath[[1]]
      if (length(sp) < 2) next
      
      key <- paste(as.integer(sp), collapse = "-")
      path_counts[[key]] <- (path_counts[[key]] %||% 0L) + 1L
    }
    
    if (length(path_counts) == 0) next
    
    keys <- names(path_counts)
    counts <- as.numeric(unlist(path_counts))
    shares <- counts / sum(counts)
    
    for (k in seq_along(keys)) {
      flow_k <- q * shares[k]
      pnodes <- as.integer(strsplit(keys[k], "-", fixed = TRUE)[[1]])
      
      for (s in seq_len(length(pnodes) - 1)) {
        a <- pnodes[s]
        b <- pnodes[s + 1]
        
        e <- edge_key[list(a, b), eidx]  # should be length 1 after dedupe, but keep robust
        if (length(e) > 0 && !all(is.na(e))) {
          e <- e[!is.na(e)]
          v_new[e] <- v_new[e] + flow_k
        }
      }
    }
  }
  
  # MSA update
  step <- 1 / it
  v <- v + step * (v_new - v)
  
  # BPR update
  t_cur <- bpr_time(edges_dir$t0_min, v, edges_dir$cap_vph, bpr_alpha, bpr_beta)
  
  # ---- REQUIRED: print completed iteration ----
  cat(sprintf(
    "Completed assignment iteration %02d/%02d | total flow %.0f | mean time %.2f min | nonzero links %.3f\n",
    it, msa_iters, sum(v), mean(t_cur), mean(v > 0)
  ))
}

# ============================================================
# OUTPUTS
# ============================================================

link_results <- edges_dir %>%
  dplyr::mutate(
    volume   = v,
    time_min = t_cur,
    vc       = volume / pmax(cap_vph, 1e-6)
  )

taz_out <- taz %>%
  dplyr::select(GEOID, NAME, households, jobs, P, A)

print(head(taz_out))
print(head(link_results))

# write.csv(taz_out, "taz_inputs.csv", row.names = FALSE)
# write.csv(link_results, "assigned_links.csv", row.names = FALSE)



# ============================================================
# MAP: modeled speed + volume per link (leaflet)
# Requires objects already in your workspace:
#   edges_dir, link_results, nodes, speed_kmh_default()
# ============================================================

library(sf)
library(dplyr)
library(leaflet)

# 1) Join results to edge table (ensure row alignment)
edges_out <- edges_dir %>%
  mutate(edge_id = row_number()) %>%
  left_join(
    link_results %>% mutate(edge_id = row_number()),
    by = "edge_id",
    suffix = c("", "_res")
  )

# 2) Attach node coordinates for from/to
nodes_tbl <- nodes %>% select(node_id, Xr, Yr)

edges_out <- edges_out %>%
  left_join(nodes_tbl, by = c("from" = "node_id")) %>%
  rename(x_from = Xr, y_from = Yr) %>%
  left_join(nodes_tbl, by = c("to" = "node_id")) %>%
  rename(x_to = Xr, y_to = Yr)

# 3) Build LINESTRING geometries (in EPSG:3857 because nodes are 3857)
make_linestring <- function(x1, y1, x2, y2) {
  st_linestring(matrix(c(x1, y1, x2, y2), ncol = 2, byrow = TRUE))
}

geom <- mapply(
  make_linestring,
  edges_out$x_from, edges_out$y_from,
  edges_out$x_to,   edges_out$y_to,
  SIMPLIFY = FALSE
)

links_sf <- st_sf(
  edges_out %>%
    # 4) Compute modeled speed (km/h)
    # We don't have true link length after deduping, so compute speed by scaling
    # assumed free-flow speed by the congestion factor (t0/time).
    mutate(
      ff_speed_kmh = speed_kmh_default(highway),
      speed_kmh_model = ff_speed_kmh * pmin(1, t0_min / pmax(time_min, 1e-6))
    ) %>%
    # keep useful fields
    select(from, to, highway, t0_min, time_min, speed_kmh_model, volume, vc),
  geometry = st_sfc(geom, crs = 3857)
) %>%
  st_transform(4326)

# 5) Leaflet map with 2 toggle layers
pal_speed <- colorNumeric("viridis", domain = links_sf$speed_kmh_model, na.color = "#00000000")
pal_vol   <- colorNumeric("magma",   domain = links_sf$volume,          na.color = "#00000000")

lbl <- sprintf(
  "<b>%s</b><br/>Vol: %.1f<br/>Speed: %.1f km/h<br/>t0: %.2f min<br/>t: %.2f min<br/>v/c: %.2f",
  links_sf$highway,
  links_sf$volume,
  links_sf$speed_kmh_model,
  links_sf$t0_min,
  links_sf$time_min,
  links_sf$vc
) %>% lapply(htmltools::HTML)

leaflet(options = leafletOptions(preferCanvas = TRUE)) %>%
  addProviderTiles("CartoDB.Positron") %>%
  addPolylines(
    data = links_sf,
    color = ~pal_speed(speed_kmh_model),
    weight = 3,
    opacity = 0.9,
    label = lbl,
    group = "Modeled speed (km/h)"
  ) %>%
  addPolylines(
    data = links_sf,
    color = ~pal_vol(volume),
    weight = 3,
    opacity = 0.9,
    label = lbl,
    group = "Volume"
  ) %>%
  addLayersControl(
    overlayGroups = c("Modeled speed (km/h)", "Volume"),
    options = layersControlOptions(collapsed = FALSE)
  ) %>%
  addLegend(
    position = "bottomright",
    pal = pal_speed,
    values = links_sf$speed_kmh_model,
    title = "Modeled speed (km/h)",
    group = "Modeled speed (km/h)"
  ) %>%
  addLegend(
    position = "bottomleft",
    pal = pal_vol,
    values = links_sf$volume,
    title = "Volume",
    group = "Volume"
  )

# ============================================================
# MAP: TAZ (tract) productions and attractions (leaflet)
# Requires: tracts_sf (sf), taz (df with GEOID, P, A)
# ============================================================

library(sf)
library(dplyr)
library(leaflet)

taz_map <- tracts_sf %>%
  left_join(taz %>% select(GEOID, P, A), by = "GEOID") %>%
  mutate(
    P = coalesce(P, 0),
    A = coalesce(A, 0)
  ) %>%
  st_transform(4326)

palP <- colorNumeric("viridis", domain = taz_map$P, na.color = "#00000000")
palA <- colorNumeric("magma",   domain = taz_map$A, na.color = "#00000000")

lbl <- sprintf(
  "<b>Tract %s</b><br/>P (Productions): %.1f<br/>A (Attractions): %.1f",
  taz_map$GEOID, taz_map$P, taz_map$A
) %>% lapply(htmltools::HTML)

leaflet(options = leafletOptions(preferCanvas = TRUE)) %>%
  addProviderTiles("CartoDB.Positron") %>%
  addPolygons(
    data = taz_map,
    fillColor = ~palP(P),
    fillOpacity = 0.7,
    color = "#333333",
    weight = 0.5,
    opacity = 0.7,
    label = lbl,
    group = "Productions (P)"
  ) %>%
  addPolygons(
    data = taz_map,
    fillColor = ~palA(A),
    fillOpacity = 0.7,
    color = "#333333",
    weight = 0.5,
    opacity = 0.7,
    label = lbl,
    group = "Attractions (A)"
  ) %>%
  addLayersControl(
    overlayGroups = c("Productions (P)", "Attractions (A)"),
    options = layersControlOptions(collapsed = FALSE)
  ) %>%
  addLegend(
    position = "bottomright",
    pal = palP,
    values = taz_map$P,
    title = "Productions (P)",
    group = "Productions (P)"
  ) %>%
  addLegend(
    position = "bottomleft",
    pal = palA,
    values = taz_map$A,
    title = "Attractions (A)",
    group = "Attractions (A)"
  )
