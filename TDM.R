# ============================================================
# Lightweight 4-step travel demand model (R) — FULL DODGR VERSION
# - LOCAL PBF: C:/Users/S152973/Downloads/norcal-260224.osm.pbf
# - TAZs: Census tracts
# - Trip gen: ACS households + LEHD/LODES WAC jobs
# - Trip dist: gravity (exp impedance on auto skim)
# - Mode choice: auto only
# - Assignment: NOT all-or-nothing (stochastic/dispersed) + MSA + BPR
# - Network: OSM lines from osmextract, then proper noding + routing via dodgr
# ============================================================

# ---- packages ----
pkgs <- c(
  "sf", "dplyr", "tidyr", "stringr",
  "tigris", "tidycensus", "lehdr",
  "osmextract",
  "dodgr",
  "data.table"
)
to_install <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
if (length(to_install) > 0) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))

options(tigris_use_cache = TRUE)
sf::sf_use_s2(FALSE)

`%||%` <- function(x, y) if (!is.null(x)) x else y

# ============================================================
# 0) USER INPUTS
# ============================================================

state_abbr  <- "CA"
county_name <- "Lake"

acs_year   <- 2023
lodes_year <- 2021

trips_per_hh <- 3.0
attr_balancing <- TRUE

# Gravity impedance: exp(-lambda * minutes)
lambda <- 0.08
skim_max_minutes <- 90

# BPR
bpr_alpha <- 0.15
bpr_beta  <- 4

# Assignment controls
msa_iters <- 5
# dispersed routing controls (NOT all-or-nothing)
# increasing "dispersion" spreads flow across more alternatives.
# Start small and increase if too peaky.
dispersion <- 0.20

# Local PBF (required)
local_pbf <- "C:/Users/S152973/Downloads/norcal-260224.osm.pbf"

# If oe_get_network fails or returns non-sf, we fall back to GPKG lines.
fallback_gpkg <- file.path(dirname(local_pbf), "norcal-260224_lines.gpkg")
fallback_layer <- "lines" # if this differs on your machine, run sf::st_layers(fallback_gpkg)

# Road classes to keep (start broad to avoid disconnects)
highway_keep <- c(
  "motorway","motorway_link",
  "trunk","trunk_link",
  "primary","primary_link",
  "secondary","secondary_link",
  "tertiary","tertiary_link"
)

set.seed(1)

# ============================================================
# helpers
# ============================================================

parse_num <- function(x) suppressWarnings(as.numeric(stringr::str_extract(x, "[0-9]+")))
mph_to_kmh <- function(mph) mph * 1.60934

# Defaults for capacity and lanes if missing
lanes_default <- function(hwy) {
  dplyr::case_when(
    hwy %in% c("motorway","trunk") ~ 3,
    hwy %in% c("primary","secondary") ~ 2,
    hwy %in% c("motorway_link","trunk_link","primary_link","secondary_link") ~ 1,
    TRUE ~ 1
  )
}

cap_per_lane_vph <- function(hwy) {
  dplyr::case_when(
    hwy %in% c("motorway","trunk") ~ 2000,
    hwy %in% c("primary")          ~ 1600,
    hwy %in% c("secondary")        ~ 1200,
    hwy %in% c("tertiary")         ~ 1000,
    TRUE ~ 900
  )
}

bpr_time <- function(t0, v, cap, alpha = bpr_alpha, beta = bpr_beta) {
  t0 * (1 + alpha * (pmax(v, 0) / pmax(cap, 1e-6))^beta)
}

has_sfc <- function(x) inherits(x, "sf") && any(vapply(x, inherits, logical(1), "sfc"))

# ============================================================
# 1) TAZs: Census tracts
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

centroids_sf <- tracts_sf %>% st_centroid() %>% dplyr::select(GEOID, geometry)

# ============================================================
# 2) Trip generation: ACS households + LODES WAC jobs
# ============================================================

hh_df <- tidycensus::get_acs(
  geography = "tract",
  variables = c(hh = "B11001_001"),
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
  job_type   = "JT00",
  segment    = "S000",
  agg_geo    = "tract"
)

tract_col <- dplyr::case_when(
  "w_tract" %in% names(wac) ~ "w_tract",
  "h_tract" %in% names(wac) ~ "h_tract",
  "tract"   %in% names(wac) ~ "tract",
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

if (attr_balancing && sum(taz$A) > 0) {
  taz$A <- taz$A * (sum(taz$P) / sum(taz$A))
}

# ============================================================
# 3) Road lines from LOCAL PBF (osmextract) -> dodgr graph
# ============================================================

if (!file.exists(local_pbf)) stop(paste0("Missing local PBF: ", local_pbf))

boundary <- sf::st_union(sf::st_make_valid(tracts_sf)) %>% sf::st_transform(4326)

roads_sf <- tryCatch(
  osmextract::oe_get_network(
    place = boundary,
    file  = local_pbf,
    mode  = "driving",
    boundary = boundary,
    quiet = FALSE
  ),
  error = function(e) NULL
)

if (is.null(roads_sf) || !has_sfc(roads_sf)) {
  message("oe_get_network failed or returned non-sf. Falling back to oe_vectortranslate() -> GPKG -> st_read(lines).")
  
  if (!file.exists(fallback_gpkg)) {
    gpkg_out <- osmextract::oe_vectortranslate(file = local_pbf, boundary = boundary, quiet = FALSE)
    if (!is.null(gpkg_out) && file.exists(gpkg_out)) {
      file.copy(gpkg_out, fallback_gpkg, overwrite = TRUE)
    }
  }
  
  roads_sf <- sf::st_read(fallback_gpkg, layer = fallback_layer, quiet = TRUE)
  if (!has_sfc(roads_sf)) stop("Fallback st_read() produced no geometry. Run st_layers(fallback_gpkg) and set fallback_layer.")
}

# Keep usable road classes (broad, to avoid disconnects)
if ("highway" %in% names(roads_sf)) {
  roads_sf <- roads_sf %>%
    dplyr::mutate(highway = as.character(.data$highway)) %>%
    dplyr::filter(.data$highway %in% highway_keep)
}

roads_sf <- sf::st_make_valid(roads_sf) %>% sf::st_transform(4326)
if (nrow(roads_sf) == 0) stop("No roads after clip/filter.")

# Build properly noded graph (THIS is the key change)
# weight_streetnet returns a data.frame edge list with from_id/to_id + weights
g <- dodgr::weight_streetnet(roads_sf, wt_profile = "motorcar")

# Ensure we have basic fields
# "time" is typically seconds; "d" is meters; "w" is default weight (often time)
if (!all(c("from_id","to_id","d","time") %in% names(g))) {
  stop("dodgr graph missing expected columns. Inspect names(g).")
}

# Add lane/capacity defaults
# Some OSM tags may appear as "lanes" and "highway" in g; if absent, use NA and default.
g$highway <- if ("highway" %in% names(g)) as.character(g$highway) else NA_character_
g$lanes   <- if ("lanes" %in% names(g)) as.character(g$lanes) else NA_character_

lanes_num <- dplyr::coalesce(parse_num(g$lanes), lanes_default(g$highway %||% "road"))
cap_vph   <- lanes_num * cap_per_lane_vph(g$highway %||% "road")

g$lanes_num <- lanes_num
g$cap_vph   <- cap_vph

# Free-flow time in minutes (t0)
g$t0_min <- as.numeric(g$time) / 60
g$t0_min[!is.finite(g$t0_min) | g$t0_min <= 0] <- NA_real_

# Drop edges with bad weights
g <- g[is.finite(g$t0_min) & g$t0_min > 0, ]
if (nrow(g) == 0) stop("All edges removed after filtering invalid travel times.")

# We'll store the current congested time in minutes in g$w (the weight used by dodgr)
g$w <- g$t0_min

# ============================================================
# 4) Snap tract centroids to dodgr graph vertices + initial skim
# ============================================================

# dodgr needs points as a matrix (lon/lat) or sf points in 4326.
centroids_ll <- centroids_sf %>% sf::st_transform(4326)
cent_xy <- sf::st_coordinates(centroids_ll) # lon, lat

# Match each centroid to nearest dodgr vertex
# Returns vertex IDs (character) in same order as points
v_match <- dodgr::match_pts_to_graph(g, pts = cent_xy)

# If match_pts_to_graph returns a data.frame in your version, normalize:
if (is.data.frame(v_match)) {
  # common columns are "vertex_id" or "id"
  if ("vertex_id" %in% names(v_match)) v_match <- v_match$vertex_id
  else if ("id" %in% names(v_match)) v_match <- v_match$id
  else v_match <- v_match[[1]]
}

taz_nodes <- data.frame(
  GEOID = centroids_ll$GEOID,
  v = as.character(v_match),
  stringsAsFactors = FALSE
)

# Remove NAs (should be rare)
taz_nodes <- taz_nodes[!is.na(taz_nodes$v) & nzchar(taz_nodes$v), ]
if (nrow(taz_nodes) == 0) stop("No centroids matched to the road graph. Check CRS and graph build.")

# Helper to build skim matrix (minutes) for current g$w
build_skim <- function(g, taz_nodes, skim_max_minutes) {
  verts <- taz_nodes$v
  D <- dodgr::dodgr_dists(g, from = verts, to = verts) # returns matrix
  D <- as.matrix(D)
  D[!is.finite(D)] <- NA_real_
  D[D > skim_max_minutes] <- NA_real_
  dimnames(D) <- list(taz_nodes$GEOID, taz_nodes$GEOID)
  D
}

skim <- build_skim(g, taz_nodes, skim_max_minutes)

# ============================================================
# 5) Trip distribution (gravity)
# ============================================================

G <- data.table::as.data.table(skim, keep.rownames = "i")
G <- data.table::melt(G, id.vars = "i", variable.name = "j", value.name = "cmin", na.rm = TRUE)

taz_dt <- data.table::as.data.table(taz[, c("GEOID","P","A")])
data.table::setnames(taz_dt, "GEOID", "i")
G <- merge(G, taz_dt, by = "i", all.x = TRUE)

taz_dt_j <- data.table::copy(taz_dt)
data.table::setnames(taz_dt_j, c("i","P","A"), c("j","Pj","Aj"))
G <- merge(G, taz_dt_j[, .(j, Aj)], by = "j", all.x = TRUE)

G[, f := exp(-lambda * cmin)]
G[, numer := Aj * f]
G[, denom := sum(numer, na.rm = TRUE), by = i]
G[, Tij := data.table::fifelse(denom > 0, P * numer / denom, 0)]

od <- G[Tij > 0, .(i, j, q = Tij)]
if (nrow(od) == 0) stop("OD table is empty after gravity. Likely skim is too sparse (disconnected or skim_max too low).")

# Map OD GEOIDs to dodgr vertex IDs
taz_v <- data.table::as.data.table(taz_nodes)
data.table::setkey(taz_v, GEOID)

od <- merge(od, taz_v, by.x = "i", by.y = "GEOID", all.x = TRUE)
data.table::setnames(od, "v", "from_v")
od <- merge(od, taz_v, by.x = "j", by.y = "GEOID", all.x = TRUE)
data.table::setnames(od, "v", "to_v")
od <- od[!is.na(from_v) & !is.na(to_v) & from_v != to_v]

if (nrow(od) == 0) stop("OD table became empty after mapping to graph vertices.")

# Convert to matrix for dodgr flow routines
# dodgr wants an OD matrix with row/col names = vertex ids
make_od_mat <- function(od_dt) {
  verts <- sort(unique(c(od_dt$from_v, od_dt$to_v)))
  M <- matrix(0, nrow = length(verts), ncol = length(verts),
              dimnames = list(verts, verts))
  idx_i <- match(od_dt$from_v, verts)
  idx_j <- match(od_dt$to_v, verts)
  for (k in seq_len(nrow(od_dt))) {
    M[idx_i[k], idx_j[k]] <- M[idx_i[k], idx_j[k]] + od_dt$q[k]
  }
  M
}

ODmat <- make_od_mat(od)

# ============================================================
# 6) Assignment: dispersed (not all-or-nothing) + MSA + BPR
# ============================================================

# Initialize volumes on edges
g$vol <- 0
t_cur <- g$t0_min

# Assignment function:
# - dodgr_flows_disperse spreads flow across alternatives (stochastic/dispersed)
# - It returns a graph-like data.frame with a "flow" column in most versions.
assign_disperse <- function(g, ODmat, dispersion) {
  # make sure g$w exists
  g$w <- as.numeric(g$w)
  g$w[!is.finite(g$w) | g$w <= 0] <- 1e-6
  
  out <- dodgr::dodgr_flows_disperse(g, ODmat, dispersion = dispersion)
  
  # normalize return: we want a numeric vector of edge flows aligned to g rows
  if (is.data.frame(out) && "flow" %in% names(out)) {
    return(out$flow)
  }
  
  # Some versions return a numeric vector already:
  if (is.numeric(out) && length(out) == nrow(g)) return(out)
  
  stop("Unexpected return from dodgr_flows_disperse(). Inspect str(out).")
}

for (it in seq_len(msa_iters)) {
  
  # set weights to current congested travel time (minutes)
  g$w <- t_cur
  
  # stochastic/dispersed assignment (NOT AON)
  v_new <- assign_disperse(g, ODmat, dispersion = dispersion)
  
  # MSA averaging
  step <- 1 / it
  g$vol <- g$vol + step * (v_new - g$vol)
  
  # BPR update
  t_cur <- bpr_time(g$t0_min, g$vol, g$cap_vph, bpr_alpha, bpr_beta)
  
  message(sprintf(
    "Iter %02d | total flow %.0f | mean time %.2f min | nonzero links %.3f",
    it, sum(g$vol, na.rm = TRUE), mean(t_cur, na.rm = TRUE), mean(g$vol > 0, na.rm = TRUE)
  ))
}

# ============================================================
# OUTPUTS
# ============================================================

taz_out <- taz %>% dplyr::select(GEOID, NAME, households, jobs, P, A)

link_results <- g %>%
  dplyr::mutate(
    time_min = t_cur,
    vc = vol / pmax(cap_vph, 1e-6)
  ) %>%
  dplyr::select(from_id, to_id, highway, d, t0_min, cap_vph, lanes_num, vol, time_min, vc)

cat("\n--- SUMMARY ---\n")
cat("TAZ:", nrow(taz_out), "\n")
cat("Edges:", nrow(link_results), "\n")
cat("Total assigned flow:", sum(link_results$vol, na.rm = TRUE), "\n")
cat("Nonzero edges:", sum(link_results$vol > 0, na.rm = TRUE), "\n")

print(head(taz_out))
print(head(link_results))
