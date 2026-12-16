
# ============================================================
# GEOG 576 - FINAL PROJECT
# Austin Creek Watershed
# Phase 5A-D: Network Preparation and Drainage Distance
# ============================================================


# ============================================================
# 1. PROJECT SETUP
# ============================================================

# Close any previously opened graphics devices
graphics.off()

# Set working directory
# Run from the project root directory.

# Install required packages only if missing
packages <- c("sf", "igraph")

missing_packages <- packages[
  !vapply(packages, requireNamespace,
          logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  install.packages(missing_packages)
}

library(sf)
library(igraph)

# Create output directories
dir.create("outputs", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

# Define input files
event_file <- "event_with_effective_precipitation.csv"
network_file <- "Austin_creek_network.gpkg"

# Verify input files exist
stopifnot(
  file.exists(event_file),
  file.exists(network_file)
)


# ============================================================
# 2. IMPORT PROJECT DATA
# ============================================================

event <- read.csv(event_file)

reaches <- st_read(
  network_file,
  layer = "stream_reaches",
  quiet = TRUE
)

reach_table <- st_drop_geometry(reaches)

# Required network fields
required_fields <- c(
  "reach_id",
  "from_node",
  "to_node",
  "strahler_order",
  "length_m",
  "elev_up_m",
  "elev_dn_m",
  "slope_dec",
  "slope_pct"
)

# Required event fields
required_event_fields <- c(
  "time",
  "precip_mm",
  "discharge_m3s",
  "runoff_coefficient",
  "effective_precipitation_mm"
)

# Verify required fields
stopifnot(
  all(required_fields %in% names(reaches)),
  all(required_event_fields %in% names(event))
)

# Verify effective precipitation calculations
stopifnot(
  nrow(event) > 0,
  all(is.finite(event$precip_mm)),
  all(event$precip_mm >= 0),
  all(event$runoff_coefficient == 0.38),
  all(is.finite(event$effective_precipitation_mm)),
  all(abs(
    event$effective_precipitation_mm -
      event$precip_mm * 0.38
  ) < 1e-8)
)

cat("\n--- PROJECT DATA IMPORTED ---\n")

cat("Event records:", nrow(event), "\n")
cat("Stream reaches:", nrow(reaches), "\n")
cat("CRS:", st_crs(reaches)$input, "\n")


# ============================================================
# 3. NETWORK ATTRIBUTE QUALITY CONTROL
# ============================================================

network_qc <- data.frame(
  total_reaches = nrow(reaches),
  
  unique_reach_ids =
    length(unique(reaches$reach_id)),
  
  missing_reach_ids =
    sum(is.na(reaches$reach_id)),
  
  missing_from_nodes =
    sum(is.na(reaches$from_node)),
  
  missing_to_nodes =
    sum(is.na(reaches$to_node)),
  
  missing_lengths =
    sum(is.na(reaches$length_m)),
  
  invalid_lengths =
    sum(!is.finite(reaches$length_m) |
          reaches$length_m <= 0),
  
  missing_strahler_orders =
    sum(is.na(reaches$strahler_order)),
  
  missing_slopes =
    sum(!is.finite(reaches$slope_dec)),
  
  negative_slopes =
    sum(reaches$slope_dec < 0, na.rm = TRUE),
  
  zero_slopes =
    sum(reaches$slope_dec == 0, na.rm = TRUE),
  
  slopes_above_100_pct =
    sum(reaches$slope_pct > 100, na.rm = TRUE)
)

cat("\n--- NETWORK ATTRIBUTE QUALITY CONTROL ---\n")

print(network_qc)

# Stop if critical network attributes are invalid
stopifnot(
  network_qc$total_reaches > 0,
  
  network_qc$total_reaches ==
    network_qc$unique_reach_ids,
  
  network_qc$missing_reach_ids == 0,
  network_qc$missing_from_nodes == 0,
  network_qc$missing_to_nodes == 0,
  network_qc$missing_lengths == 0,
  network_qc$invalid_lengths == 0,
  network_qc$missing_strahler_orders == 0,
  
  all(reaches$strahler_order >= 1),
  all(reaches$strahler_order %% 1 == 0),
  
  isFALSE(st_is_longlat(reaches)),
  !any(st_is_empty(reaches))
)

# Retain unusual slopes for documentation
# Original slope values are not modified
slope_flags <- reach_table[
  which(
    !is.finite(reach_table$slope_dec) |
      !is.finite(reach_table$slope_pct) |
      reach_table$slope_dec <= 0 |
      reach_table$slope_pct > 100
  ),
]

# Calculate Strahler order distribution
strahler_distribution <- as.data.frame(
  table(reaches$strahler_order)
)

names(strahler_distribution) <- c(
  "strahler_order",
  "reach_count"
)

strahler_distribution$percent <-
  100 * strahler_distribution$reach_count /
  nrow(reaches)

cat("\n--- STRAHLER ORDER DISTRIBUTION ---\n")

print(strahler_distribution)

cat("\n--- REACH LENGTH SUMMARY (m) ---\n")

print(summary(reaches$length_m))

cat("\n--- SLOPE SUMMARY (%) ---\n")

print(summary(reaches$slope_pct))


# ============================================================
# 4. CONSTRUCT DIRECTED NETWORK GRAPH
# ============================================================

network_graph <- graph_from_data_frame(
  reach_table[, c(
    "from_node",
    "to_node",
    "reach_id",
    "length_m"
  )],
  directed = TRUE
)

# Calculate upstream and downstream node degrees
in_degree <- degree(network_graph, mode = "in")
out_degree <- degree(network_graph, mode = "out")

# Identify important network nodes
headwater_nodes <- names(
  in_degree[in_degree == 0]
)

outlet_nodes <- names(
  out_degree[out_degree == 0]
)

branching_nodes <- names(
  out_degree[out_degree > 1]
)

# Identify headwater reaches
headwater_reaches <- reaches[
  reaches$from_node %in% headwater_nodes,
]

# Identify outlet reaches
outlet_reaches <- reaches[
  reaches$to_node %in% outlet_nodes,
]

# Verify that the network has one outlet
stopifnot(length(outlet_nodes) == 1)

# Automatically identify outlet node
outlet_node <- outlet_nodes[1]

# Create connectivity quality-control table
connectivity_qc <- data.frame(
  
  total_nodes = vcount(network_graph),
  
  total_reaches = ecount(network_graph),
  
  connected_components = components(
    network_graph,
    mode = "weak"
  )$no,
  
  no_cycles = is_dag(network_graph),
  
  headwater_nodes = length(headwater_nodes),
  
  headwater_reaches = nrow(headwater_reaches),
  
  outlet_nodes = length(outlet_nodes),
  
  outlet_reaches = nrow(outlet_reaches),
  
  branching_nodes = length(branching_nodes),
  
  nodes_reaching_outlet = length(
    subcomponent(
      network_graph,
      outlet_node,
      mode = "in"
    )
  )
)

cat("\n--- DIRECTED NETWORK CONNECTIVITY ---\n")

print(connectivity_qc)

# Stop if network connectivity fails
stopifnot(
  connectivity_qc$connected_components == 1,
  
  connectivity_qc$no_cycles,
  
  connectivity_qc$branching_nodes == 0,
  
  connectivity_qc$outlet_reaches == 1,
  
  connectivity_qc$nodes_reaching_outlet ==
    connectivity_qc$total_nodes
)

cat("\n--- OUTLET REACH ATTRIBUTES ---\n")

print(st_drop_geometry(outlet_reaches))


# ============================================================
# 5. OPTIMIZED CUMULATIVE DRAINAGE DISTANCE
# ============================================================

# Order nodes from upstream to downstream
node_order <- as.integer(
  topo_sort(network_graph, mode = "out")
)

# Extract edge endpoints once
edge_nodes <- ends(
  network_graph,
  E(network_graph),
  names = FALSE
)

# Extract edge lengths once
edge_lengths <- E(network_graph)$length_m

# Map each node to its downstream edge
# Valid because downstream branching has been ruled out
outgoing_edge <- integer(vcount(network_graph))

outgoing_edge[edge_nodes[, 1]] <-
  seq_len(ecount(network_graph))

# Initialize cumulative drainage distances
node_distance <- numeric(vcount(network_graph))

# Process nodes in upstream-to-downstream order
for (node in node_order) {
  
  edge <- outgoing_edge[node]
  
  # Outlet nodes have no downstream edge
  if (edge == 0L) next
  
  downstream_node <- edge_nodes[edge, 2]
  
  candidate_distance <-
    node_distance[node] + edge_lengths[edge]
  
  node_distance[downstream_node] <- max(
    node_distance[downstream_node],
    candidate_distance
  )
}

# Assign node names
names(node_distance) <- V(network_graph)$name

# Calculate cumulative distance for each reach
# Longest upstream distance plus the reach's own length
reaches$cumulative_length_m <- unname(
  node_distance[as.character(reaches$from_node)]
) + reaches$length_m

# Calculate longest drainage path
longest_path_m <- unname(
  node_distance[outlet_node]
)

longest_path_km <- longest_path_m / 1000

# Calculate total network length
total_network_km <- sum(reaches$length_m) / 1000

# Validate cumulative drainage distances
stopifnot(
  all(is.finite(reaches$cumulative_length_m)),
  
  all(reaches$cumulative_length_m >= reaches$length_m),
  
  longest_path_m > 0,
  
  isTRUE(all.equal(
    longest_path_m,
    max(reaches$cumulative_length_m)
  ))
)

# Identify headwater and outlet reaches
reaches$is_headwater <-
  reaches$from_node %in% headwater_nodes

reaches$is_outlet <-
  reaches$to_node %in% outlet_nodes


# ============================================================
# 6. CONSOLIDATED NETWORK METRICS
# ============================================================

network_metrics <- data.frame(
  
  metric = c(
    "Total reaches",
    "Total nodes",
    "Headwater reaches",
    "Minimum Strahler order",
    "Maximum Strahler order",
    "Minimum reach length",
    "Mean reach length",
    "Maximum reach length",
    "Total network length",
    "Longest drainage path",
    "Outlet reach ID",
    "Outlet node ID",
    "Connected components",
    "Nodes reaching outlet",
    "Negative slopes",
    "Zero slopes",
    "Slopes above 100 percent"
  ),
  
  value = c(
    nrow(reaches),
    vcount(network_graph),
    nrow(headwater_reaches),
    min(reaches$strahler_order),
    max(reaches$strahler_order),
    min(reaches$length_m),
    mean(reaches$length_m),
    max(reaches$length_m),
    total_network_km,
    longest_path_km,
    outlet_reaches$reach_id,
    outlet_node,
    connectivity_qc$connected_components,
    connectivity_qc$nodes_reaching_outlet,
    network_qc$negative_slopes,
    network_qc$zero_slopes,
    network_qc$slopes_above_100_pct
  ),
  
  units = c(
    "count", "count", "count",
    "order", "order",
    "m", "m", "m",
    "km", "km",
    "ID", "ID",
    "count", "count",
    "count", "count", "count"
  )
)

cat("\n--- FINAL NETWORK METRICS ---\n")

print(network_metrics, row.names = FALSE)

cat("\n--- CUMULATIVE DRAINAGE DISTANCE (m) ---\n")

print(summary(reaches$cumulative_length_m))


# ============================================================
# 7. EXPORT NETWORK DATA AND METRICS
# ============================================================

# Export data before plotting so that a graphics error
# does not prevent the calculated results from being saved

write.csv(
  network_qc,
  "outputs/network_quality_control.csv",
  row.names = FALSE
)

write.csv(
  connectivity_qc,
  "outputs/connectivity_quality_control.csv",
  row.names = FALSE
)

write.csv(
  strahler_distribution,
  "outputs/strahler_distribution.csv",
  row.names = FALSE
)

write.csv(
  network_metrics,
  "outputs/network_metrics.csv",
  row.names = FALSE
)

write.csv(
  slope_flags,
  "outputs/slope_quality_flags.csv",
  row.names = FALSE
)

write.csv(
  st_drop_geometry(reaches),
  "outputs/reach_cumulative_distances.csv",
  row.names = FALSE
)

# Export enhanced spatial network
# Original GeoPackage remains unchanged
st_write(
  reaches,
  "outputs/Austin_creek_routing.gpkg",
  layer = "stream_reaches",
  delete_layer = TRUE,
  quiet = TRUE
)

cat("\n--- NETWORK DATA EXPORTED ---\n")


# ============================================================
# 8. STATIC NETWORK MAPS
# ============================================================

# ------------------------------------------------------------
# Map 1: Strahler stream order
# ------------------------------------------------------------

plot_strahler <- function() {
  
  plot(
    st_geometry(reaches),
    col = "steelblue",
    lwd = 0.3 + reaches$strahler_order * 0.35,
    main = "Austin Creek - Strahler Stream Order"
  )
  
  orders <- sort(unique(reaches$strahler_order))
  
  legend(
    "bottomleft",
    legend = paste("Order", orders),
    col = "steelblue",
    lwd = 0.3 + orders * 0.35,
    bty = "n",
    cex = 0.8
  )
}


# ------------------------------------------------------------
# Map 2: Candidate outlet reach
# ------------------------------------------------------------

plot_outlet <- function() {
  
  plot(
    st_geometry(reaches),
    col = "steelblue",
    lwd = 0.6,
    main = "Austin Creek - Network Outlet"
  )
  
  plot(
    st_geometry(outlet_reaches),
    col = "red",
    lwd = 4,
    add = TRUE
  )
  
  legend(
    "bottomleft",
    legend = c(
      "Stream network",
      "Candidate gage reach"
    ),
    col = c("steelblue", "red"),
    lwd = c(1, 4),
    bty = "n"
  )
}


# ------------------------------------------------------------
# Map 3: Cumulative drainage distance
# Corrected color classification and legend
# ------------------------------------------------------------

plot_distance <- function() {
  
  # Convert cumulative distance to kilometers for display
  distance_km <- reaches$cumulative_length_m / 1000
  
  # Define exactly 20 classes and 21 class boundaries
  n_classes <- 20
  
  distance_breaks <- seq(
    0,
    max(distance_km),
    length.out = n_classes + 1
  )
  
  # Generate exactly 20 colors
  distance_colors <- hcl.colors(
    n_classes,
    palette = "Viridis"
  )
  
  # Assign each reach to a distance class
  distance_class <- cut(
    distance_km,
    breaks = distance_breaks,
    include.lowest = TRUE,
    labels = FALSE
  )
  
  # Assign a color to each individual reach
  reach_colors <- distance_colors[distance_class]
  
  # Plot geometry directly to avoid sf color-break errors
  plot(
    st_geometry(reaches),
    col = reach_colors,
    lwd = 0.8,
    main = "Austin Creek - Cumulative Drainage Distance"
  )
  
  # Select representative legend classes
  legend_classes <- c(1, 5, 10, 15, 20)
  
  legend_labels <- paste0(
    sprintf("%.2f", distance_breaks[legend_classes]),
    " - ",
    sprintf("%.2f", distance_breaks[legend_classes + 1]),
    " km"
  )
  
  legend(
    "bottomleft",
    title = "Upstream distance",
    legend = legend_labels,
    col = distance_colors[legend_classes],
    lwd = 3,
    bty = "n",
    cex = 0.8
  )
}


# ============================================================
# 9. SAVE STATIC MAPS
# ============================================================

# Helper function to save maps and close graphics devices
save_map <- function(filename, plot_function) {
  
  png(
    filename,
    width = 1800,
    height = 1500,
    res = 200
  )
  
  on.exit(dev.off(), add = TRUE)
  
  plot_function()
}

# Save Strahler stream order map
save_map(
  "figures/strahler_network.png",
  plot_strahler
)

# Save outlet verification map
save_map(
  "figures/network_outlet.png",
  plot_outlet
)

# Save cumulative drainage distance map
save_map(
  "figures/cumulative_drainage_distance.png",
  plot_distance
)

# Display final map in RStudio
plot_distance()


# ============================================================
# 10. VERIFY OUTPUT FILES
# ============================================================

expected_outputs <- c(
  "outputs/network_quality_control.csv",
  "outputs/connectivity_quality_control.csv",
  "outputs/strahler_distribution.csv",
  "outputs/network_metrics.csv",
  "outputs/slope_quality_flags.csv",
  "outputs/reach_cumulative_distances.csv",
  "outputs/Austin_creek_routing.gpkg",
  "figures/strahler_network.png",
  "figures/network_outlet.png",
  "figures/cumulative_drainage_distance.png"
)

output_verification <- data.frame(
  file = expected_outputs,
  exists = file.exists(expected_outputs)
)

cat("\n--- OUTPUT FILE VERIFICATION ---\n")

print(output_verification, row.names = FALSE)

stopifnot(all(output_verification$exists))


# ============================================================
# 11. FINAL PROJECT CHECKPOINT
# ============================================================

cat("\n========================================\n")
cat("PHASE 5A-D COMPLETED SUCCESSFULLY\n")
cat("========================================\n")

cat("Event records:",
    nrow(event), "\n")

cat("Runoff coefficient:",
    unique(event$runoff_coefficient), "\n")

cat("Stream reaches:",
    nrow(reaches), "\n")

cat("Network nodes:",
    vcount(network_graph), "\n")

cat("Headwater reaches:",
    nrow(headwater_reaches), "\n")

cat("Maximum Strahler order:",
    max(reaches$strahler_order), "\n")

cat("Outlet reach ID:",
    outlet_reaches$reach_id, "\n")

cat("Outlet node:",
    outlet_node, "\n")

cat("Total network length:",
    round(total_network_km, 3), "km\n")

cat("Longest drainage path:",
    round(longest_path_km, 3), "km\n")

cat("Connected components:",
    connectivity_qc$connected_components, "\n")

cat("No circular flow paths:",
    connectivity_qc$no_cycles, "\n")

cat("Nodes reaching outlet:",
    connectivity_qc$nodes_reaching_outlet, "\n")

cat("All output files created:",
    all(output_verification$exists), "\n")

cat("\nProject directory:\n")
print(getwd())

cat("\nOutput files:\n")
print(list.files("outputs"))

cat("\nFigure files:\n")
print(list.files("figures"))

cat("\nNEXT STEP: Effective travel-time coefficient\n")

# ============================================================
# END OF PHASE 5A-D
# ============================================================

# ============================================================
# 12. OBSERVED STORM TIMING
# Phase 5E - Effective Travel-Time Coefficient
# ============================================================

# Preserve original timestamp strings
event$time_original <- as.character(event$time)

# Add midnight time to date-only timestamps
date_only <- !grepl(":", event$time_original)

time_text <- event$time_original

time_text[date_only] <- paste(
  time_text[date_only],
  "00:00"
)

# Parse timestamps using a temporary UTC reference
# This does NOT establish the original data time zone.
# Confirm the source time zone before final publication.

event$time <- as.POSIXct(
  time_text,
  format = "%m/%d/%Y %H:%M",
  tz = "UTC"
)

# Verify timestamp parsing
stopifnot(!anyNA(event$time))

# Sort event chronologically
event <- event[order(event$time), ]

# Verify hourly time intervals
time_steps <- as.numeric(
  diff(event$time),
  units = "hours"
)

stopifnot(
  !anyDuplicated(event$time),
  all(time_steps == 1),
  all(is.finite(event$discharge_m3s)),
  all(event$discharge_m3s >= 0)
)

# Identify rainfall and discharge peaks
rain_peak_index <- which.max(event$precip_mm)

discharge_peak_index <- which.max(
  event$discharge_m3s
)

rain_peak_time <- event$time[rain_peak_index]

discharge_peak_time <-
  event$time[discharge_peak_index]

peak_precip_mm <- max(event$precip_mm)

peak_discharge_m3s <- max(event$discharge_m3s)

# Calculate observed rainfall-to-discharge peak lag
observed_lag_hr <- as.numeric(
  difftime(
    discharge_peak_time,
    rain_peak_time,
    units = "hours"
  )
)

stopifnot(
  is.finite(observed_lag_hr),
  observed_lag_hr > 0
)

cat("\n--- OBSERVED STORM TIMING ---\n")

cat("Peak precipitation:",
    peak_precip_mm, "mm\n")

cat("Rainfall peak time:",
    format(rain_peak_time), "\n")

cat("Peak observed discharge:",
    peak_discharge_m3s, "m3/s\n")

cat("Discharge peak time:",
    format(discharge_peak_time), "\n")

cat("Observed peak-to-peak lag:",
    observed_lag_hr, "hours\n")


# ============================================================
# 13. EFFECTIVE TRAVEL-TIME COEFFICIENT
# ============================================================

# Modeling assumption:
# Set the longest cumulative network travel time
# equal to the observed rainfall-discharge peak lag.

assumed_outlet_travel_hr <- observed_lag_hr

# Calculate effective travel-time coefficient
alpha <- assumed_outlet_travel_hr / longest_path_m

stopifnot(
  is.finite(alpha),
  alpha > 0
)

# Calculate individual reach travel time
reaches$travel_time_hr <-
  alpha * reaches$length_m

# Calculate cumulative travel time
reaches$cumulative_travel_time_hr <-
  alpha * reaches$cumulative_length_m

# Convert individual reach travel time to minutes
reaches$travel_time_min <-
  reaches$travel_time_hr * 60

# Round cumulative travel time to hourly timesteps
# Round AFTER accumulating travel time to avoid
# losing the travel times of short reaches.

reaches$lag_hours <- as.integer(
  round(reaches$cumulative_travel_time_hr)
)

# Maximum cumulative travel time
max_travel_time_hr <- max(
  reaches$cumulative_travel_time_hr
)

# Validate travel-time calculations
stopifnot(
  all(is.finite(reaches$travel_time_hr)),
  all(reaches$travel_time_hr > 0),
  all(reaches$lag_hours >= 0),
  
  all(
    reaches$cumulative_travel_time_hr >=
      reaches$travel_time_hr - 1e-10
  ),
  
  isTRUE(all.equal(
    max_travel_time_hr,
    assumed_outlet_travel_hr
  ))
)

cat("\n--- EFFECTIVE TRAVEL-TIME RESULTS ---\n")

cat("Longest drainage path:",
    round(longest_path_km, 3), "km\n")

cat("Assumed maximum travel time:",
    assumed_outlet_travel_hr, "hours\n")

cat("Alpha:",
    format(alpha, digits = 10), "hr/m\n")

cat("Maximum cumulative travel time:",
    max_travel_time_hr, "hours\n")

cat("\nIndividual reach travel times (minutes):\n")

print(summary(reaches$travel_time_min))

cat("\nCumulative travel times (hours):\n")

print(summary(reaches$cumulative_travel_time_hr))

cat("\nNumber of reaches by hourly lag:\n")

print(table(reaches$lag_hours))


# ============================================================
# 14. TRAVEL-TIME MAP
# ============================================================

plot_travel_time <- function() {
  
  # Create color classes
  n_classes <- 20
  
  travel_breaks <- seq(
    0,
    max_travel_time_hr,
    length.out = n_classes + 1
  )
  
  travel_colors <- hcl.colors(
    n_classes,
    palette = "Viridis"
  )
  
  travel_class <- cut(
    reaches$cumulative_travel_time_hr,
    breaks = travel_breaks,
    include.lowest = TRUE,
    labels = FALSE
  )
  
  reach_colors <- travel_colors[travel_class]
  
  # Plot network
  plot(
    st_geometry(reaches),
    col = reach_colors,
    lwd = 0.4 + reaches$strahler_order * 0.25,
    main = "Austin Creek - Cumulative Travel Time"
  )
  
  # Highlight candidate outlet
  plot(
    st_geometry(reaches[reaches$is_outlet, ]),
    col = "red",
    lwd = 3,
    add = TRUE
  )
  
  # Select representative legend classes
  legend_classes <- c(1, 5, 10, 15, 20)
  
  legend_labels <- paste0(
    sprintf("%.1f", travel_breaks[legend_classes]),
    " - ",
    sprintf("%.1f", travel_breaks[legend_classes + 1]),
    " hr"
  )
  
  legend(
    "bottomleft",
    title = "Modeled cumulative travel time",
    legend = c(
      legend_labels,
      "Candidate gage reach"
    ),
    col = c(
      travel_colors[legend_classes],
      "red"
    ),
    lwd = 3,
    bty = "n",
    cex = 0.8
  )
}

# Save travel-time map
save_map(
  "figures/cumulative_travel_time.png",
  plot_travel_time
)

# Display map in RStudio
plot_travel_time()


# ============================================================
# 15. OBSERVED STORM TIMING PLOTS
# ============================================================

plot_storm_timing <- function() {
  
  old_par <- par(no.readonly = TRUE)
  
  on.exit(par(old_par), add = TRUE)
  
  par(
    mfrow = c(2, 1),
    mar = c(4, 5, 3, 2)
  )
  
  # Observed discharge hydrograph
  plot(
    event$time,
    event$discharge_m3s,
    type = "l",
    col = "steelblue4",
    lwd = 2,
    xlab = "Event time (source zone unconfirmed)",
    ylab = expression(Discharge~(m^3/s)),
    main = "Austin Creek - Observed Discharge"
  )
  
  abline(
    v = rain_peak_time,
    col = "darkorange",
    lty = 2,
    lwd = 2
  )
  
  abline(
    v = discharge_peak_time,
    col = "red",
    lty = 2,
    lwd = 2
  )
  
  points(
    discharge_peak_time,
    peak_discharge_m3s,
    pch = 19,
    col = "red"
  )
  
  legend(
    "topright",
    legend = c(
      "Observed discharge",
      "Rainfall peak",
      "Discharge peak"
    ),
    col = c(
      "steelblue4",
      "darkorange",
      "red"
    ),
    lty = c(1, 2, 2),
    lwd = 2,
    bty = "n",
    cex = 0.8
  )
  
  # Hourly precipitation
  plot(
    event$time,
    event$precip_mm,
    type = "h",
    col = "steelblue",
    lwd = 3,
    xlab = "Event time (source zone unconfirmed)",
    ylab = "Precipitation (mm)",
    main = paste(
      "Hourly Precipitation - Peak Lag:",
      observed_lag_hr,
      "hours"
    )
  )
  
  abline(
    v = rain_peak_time,
    col = "darkorange",
    lty = 2,
    lwd = 2
  )
  
  abline(
    v = discharge_peak_time,
    col = "red",
    lty = 2,
    lwd = 2
  )
}

# Save storm timing figure
save_map(
  "figures/storm_peak_timing.png",
  plot_storm_timing
)


# ============================================================
# 16. EXPORT TRAVEL-TIME RESULTS
# ============================================================

# Create travel-time metrics table
travel_time_metrics <- data.frame(
  
  metric = c(
    "Longest drainage path",
    "Observed peak precipitation",
    "Observed peak discharge",
    "Rainfall peak time",
    "Discharge peak time",
    "Observed rainfall-discharge lag",
    "Assumed outlet travel time",
    "Effective travel-time coefficient",
    "Maximum cumulative travel time",
    "Maximum rounded hourly lag"
  ),
  
  value = c(
    longest_path_km,
    peak_precip_mm,
    peak_discharge_m3s,
    format(rain_peak_time),
    format(discharge_peak_time),
    observed_lag_hr,
    assumed_outlet_travel_hr,
    alpha,
    max_travel_time_hr,
    max(reaches$lag_hours)
  ),
  
  units = c(
    "km",
    "mm",
    "m3/s",
    "Source time zone unconfirmed",
    "Source time zone unconfirmed",
    "hours",
    "hours",
    "hr/m",
    "hours",
    "hours"
  )
)

# Export travel-time metrics
write.csv(
  travel_time_metrics,
  "outputs/travel_time_metrics.csv",
  row.names = FALSE
)

# Export reach-level travel times
write.csv(
  st_drop_geometry(reaches),
  "outputs/reach_travel_times.csv",
  row.names = FALSE
)

# Export network with travel-time attributes
st_write(
  reaches,
  "outputs/Austin_creek_travel_times.gpkg",
  layer = "stream_reaches",
  delete_layer = TRUE,
  quiet = TRUE
)

# Verify new output files
travel_outputs <- c(
  "outputs/travel_time_metrics.csv",
  "outputs/reach_travel_times.csv",
  "outputs/Austin_creek_travel_times.gpkg",
  "figures/cumulative_travel_time.png",
  "figures/storm_peak_timing.png"
)

stopifnot(all(file.exists(travel_outputs)))


# ============================================================
# 17. PHASE 5E CHECKPOINT
# ============================================================

cat("\n========================================\n")
cat("PHASE 5E COMPLETED SUCCESSFULLY\n")
cat("========================================\n")

cat("Longest drainage path:",
    round(longest_path_km, 3), "km\n")

cat("Observed peak lag:",
    observed_lag_hr, "hours\n")

cat("Effective travel-time coefficient:",
    format(alpha, digits = 10), "hr/m\n")

cat("Maximum cumulative travel time:",
    max_travel_time_hr, "hours\n")

cat("Maximum hourly lag:",
    max(reaches$lag_hours), "hours\n")

cat("Reaches assigned travel times:",
    nrow(reaches), "\n")

cat("All output files created:",
    all(file.exists(travel_outputs)), "\n")

cat("\nNEXT STEP: Route effective precipitation\n")
cat("through the network at hourly timesteps.\n")

# ============================================================
# END OF PHASE 5E
# ============================================================

# ============================================================
# 18. HOURLY STORM PULSE ROUTING
# Phase 5F - Austin Creek Watershed
# ============================================================

# Verify that previous calculations exist
stopifnot(
  nrow(event) > 0,
  nrow(reaches) > 0,
  all(is.finite(reaches$lag_hours)),
  all(reaches$lag_hours >= 0),
  all(reaches$lag_hours %% 1 == 0),
  all(is.finite(event$effective_precipitation_mm)),
  all(event$effective_precipitation_mm >= 0),
  all(as.numeric(diff(event$time), units = "hours") == 1)
)

# Number of reaches
n_reaches <- nrow(reaches)

# Number of observed hourly records
n_event_hours <- nrow(event)

# Maximum rounded network travel time
max_lag_hours <- max(reaches$lag_hours)

# Extend simulation beyond observed event
# to allow the final storm input to reach the outlet

simulation_times <- seq(
  from = min(event$time),
  to = max(event$time) + max_lag_hours * 3600,
  by = "hour"
)

n_frames <- length(simulation_times)

cat("\n--- STORM SIMULATION SETUP ---\n")

cat("Number of reaches:", n_reaches, "\n")

cat("Observed hourly records:",
    n_event_hours, "\n")

cat("Additional routing hours:",
    max_lag_hours, "\n")

cat("Total simulation frames:",
    n_frames, "\n")

cat("Total reach-time combinations:",
    n_reaches * n_frames, "\n")


# ============================================================
# 19. VECTORIZED PULSE CALCULATION
# ============================================================

# The pulse matrix contains:
# Rows = stream reaches
# Columns = hourly simulation times

# Calculate source-time indices
source_index <- outer(
  reaches$lag_hours,
  seq_len(n_frames),
  FUN = function(lag, frame) frame - lag
)

# Identify indices inside the observed storm window
valid_source <- (
  source_index >= 1 &
    source_index <= n_event_hours
)

# Initialize pulse values to zero
# Outside the selected event window, the model
# assumes no additional storm input.

pulse_matrix <- matrix(
  0,
  nrow = n_reaches,
  ncol = n_frames
)

# Assign lagged effective precipitation
pulse_matrix[valid_source] <-
  event$effective_precipitation_mm[
    source_index[valid_source]
  ]

# Assign row and column names
rownames(pulse_matrix) <-
  as.character(reaches$reach_id)

colnames(pulse_matrix) <-
  format(
    simulation_times,
    "%Y-%m-%d %H:%M:%S"
  )

# Verify pulse calculations
stopifnot(
  all(is.finite(pulse_matrix)),
  all(pulse_matrix >= 0),
  
  max(pulse_matrix) <=
    max(event$effective_precipitation_mm) + 1e-10
)

cat("\n--- PULSE MATRIX CREATED ---\n")

cat("Matrix dimensions:",
    dim(pulse_matrix), "\n")

cat("Maximum pulse intensity:",
    max(pulse_matrix), "mm\n")

cat("Pulse matrix memory usage:",
    format(object.size(pulse_matrix), units = "MB"),
    "\n")


# ============================================================
# 20. IDENTIFY ACTIVE STREAM REACHES
# ============================================================

# Active reach:
# A reach with positive lagged effective precipitation

active_matrix <- pulse_matrix > 0

# Number of active reaches per hourly frame
active_reach_count <- colSums(active_matrix)

# Percentage of active network reaches
active_reach_percent <-
  100 * active_reach_count / n_reaches

# Mean pulse intensity across all reaches
# This is a descriptive visualization metric,
# not watershed runoff depth or discharge.

mean_pulse_mm <- colMeans(pulse_matrix)

# Identify frame with greatest network activation
peak_activity_index <- which.max(
  active_reach_count
)

peak_activity_time <-
  simulation_times[peak_activity_index]

cat("\n--- NETWORK ACTIVATION RESULTS ---\n")

cat("Maximum active reaches:",
    max(active_reach_count), "\n")

cat("Maximum active network percentage:",
    round(max(active_reach_percent), 2),
    "%\n")

cat("Time of maximum network activation:",
    format(peak_activity_time), "\n")


# ============================================================
# 21. VERIFY OUTLET PULSE TIMING
# ============================================================

# Identify the terminal outlet reach
outlet_index <- which(reaches$is_outlet)

stopifnot(length(outlet_index) == 1)

# Extract modeled pulse at the outlet
outlet_pulse <- pulse_matrix[outlet_index, ]

# Identify maximum outlet pulse
outlet_peak_index <- which.max(outlet_pulse)

outlet_peak_time <-
  simulation_times[outlet_peak_index]

outlet_peak_mm <- max(outlet_pulse)

# Calculate modeled peak lag
modeled_peak_lag_hr <- as.numeric(
  difftime(
    outlet_peak_time,
    rain_peak_time,
    units = "hours"
  )
)

# Expected lag based on the outlet reach
expected_outlet_lag <-
  reaches$lag_hours[outlet_index]

# Validate outlet timing and signal translation
stopifnot(
  modeled_peak_lag_hr == expected_outlet_lag,
  
  isTRUE(all.equal(
    outlet_peak_mm,
    max(event$effective_precipitation_mm)
  ))
)

# Verify that each reach receives the complete
# translated event signal.

signal_total <- sum(
  event$effective_precipitation_mm
)

stopifnot(
  all(abs(
    rowSums(pulse_matrix) - signal_total
  ) < 1e-7)
)

cat("\n--- OUTLET PULSE VERIFICATION ---\n")

cat("Outlet reach ID:",
    reaches$reach_id[outlet_index], "\n")

cat("Modeled outlet pulse peak:",
    outlet_peak_mm, "mm\n")

cat("Modeled outlet pulse peak time:",
    format(outlet_peak_time), "\n")

cat("Observed discharge peak time:",
    format(discharge_peak_time), "\n")

cat("Modeled peak lag:",
    modeled_peak_lag_hr, "hours\n")

cat("Outlet pulse timing check: PASSED\n")


# ============================================================
# 22. CREATE REACH-BY-HOUR ROUTING TABLE
# ============================================================

# Store reach attributes without duplicating geometry

reach_indices <- rep(
  seq_len(n_reaches),
  times = n_frames
)

frame_indices <- rep(
  seq_len(n_frames),
  each = n_reaches
)

# Create source times
source_times <-
  simulation_times[frame_indices] -
  reaches$lag_hours[reach_indices] * 3600

# Create complete routing table
pulse_state <- data.frame(
  
  time = simulation_times[frame_indices],
  
  frame_id = frame_indices,
  
  reach_id = reaches$reach_id[reach_indices],
  
  strahler_order =
    reaches$strahler_order[reach_indices],
  
  cumulative_travel_time_hr =
    reaches$cumulative_travel_time_hr[
      reach_indices
    ],
  
  lag_hours =
    reaches$lag_hours[reach_indices],
  
  source_time = source_times,
  
  source_in_event = as.vector(valid_source),
  
  pulse_value_mm = as.vector(pulse_matrix),
  
  pulse_active = as.vector(active_matrix)
)

# Validate routing table
stopifnot(
  nrow(pulse_state) == n_reaches * n_frames,
  !anyNA(pulse_state$pulse_value_mm)
)

cat("\n--- ROUTING TABLE CREATED ---\n")

cat("Total rows:", nrow(pulse_state), "\n")

cat("Total columns:", ncol(pulse_state), "\n")

print(head(pulse_state))


# ============================================================
# 23. CREATE HOURLY SIMULATION SUMMARY
# ============================================================

# Match simulation times with observed event times
event_match <- match(
  simulation_times,
  event$time
)

# Observed precipitation and discharge remain NA
# outside the original observation window.

simulation_summary <- data.frame(
  
  time = simulation_times,
  
  frame_id = seq_len(n_frames),
  
  observed_precip_mm =
    event$precip_mm[event_match],
  
  observed_discharge_m3s =
    event$discharge_m3s[event_match],
  
  effective_precipitation_mm =
    event$effective_precipitation_mm[event_match],
  
  active_reaches = active_reach_count,
  
  active_network_percent = active_reach_percent,
  
  mean_reach_pulse_mm = mean_pulse_mm,
  
  outlet_pulse_mm = as.numeric(outlet_pulse)
)

cat("\n--- HOURLY SIMULATION SUMMARY ---\n")

print(head(simulation_summary))


# ============================================================
# 24. DEFINE STORM PULSE MAP FUNCTION
# ============================================================

# Use a fixed color scale for all frames.
# This prevents the meaning of colors from
# changing throughout the animation.

pulse_max <- max(event$effective_precipitation_mm)

stopifnot(pulse_max > 0)

n_pulse_classes <- 10

pulse_breaks <- seq(
  0,
  pulse_max,
  length.out = n_pulse_classes + 1
)

pulse_colors <- hcl.colors(
  n_pulse_classes,
  palette = "Blues",
  rev = TRUE
)

# Function to plot the network at any hourly frame

plot_pulse_frame <- function(frame_id) {
  
  stopifnot(
    length(frame_id) == 1,
    frame_id >= 1,
    frame_id <= n_frames
  )
  
  # Extract pulse values for selected hour
  frame_pulse <- pulse_matrix[, frame_id]
  
  # Assign colors
  frame_classes <- cut(
    frame_pulse,
    breaks = pulse_breaks,
    include.lowest = TRUE,
    labels = FALSE
  )
  
  frame_colors <- pulse_colors[frame_classes]
  
  # Inactive reaches remain muted
  frame_colors[frame_pulse == 0] <- "grey85"
  
  # Strahler order controls line width
  frame_width <-
    0.3 + reaches$strahler_order * 0.35
  
  # Plot network
  plot(
    st_geometry(reaches),
    col = frame_colors,
    lwd = frame_width,
    main = paste0(
      "Austin Creek - Modeled Storm Pulse\n",
      format(
        simulation_times[frame_id],
        "%Y-%m-%d %H:%M"
      )
    )
  )
  
  # Mark candidate outlet reach
  plot(
    st_geometry(reaches[outlet_index, ]),
    col = "darkorange",
    lwd = 3,
    add = TRUE
  )
  
  # Create representative pulse legend
  legend_classes <- c(1, 3, 5, 7, 10)
  
  legend_labels <- paste0(
    sprintf("%.2f", pulse_breaks[legend_classes]),
    " - ",
    sprintf("%.2f", pulse_breaks[legend_classes + 1]),
    " mm"
  )
  
  legend(
    "bottomleft",
    title = "Lagged effective precipitation",
    legend = c(
      "Inactive",
      legend_labels,
      "Candidate outlet"
    ),
    col = c(
      "grey85",
      pulse_colors[legend_classes],
      "darkorange"
    ),
    lwd = 3,
    bty = "n",
    cex = 0.75
  )
  
  mtext(
    paste(
      "Active reaches:",
      format(
        active_reach_count[frame_id],
        big.mark = ","
      ),
      "/",
      format(n_reaches, big.mark = ","),
      "| Time zone unconfirmed"
    ),
    side = 1,
    line = 0.5,
    cex = 0.8
  )
}


# ============================================================
# 25. CREATE STATIC STORM PULSE TEST MAPS
# ============================================================

# Frame corresponding to rainfall peak
rain_peak_frame <- match(
  rain_peak_time,
  simulation_times
)

# Frame approximately halfway through outlet lag
mid_pulse_frame <- min(
  n_frames,
  rain_peak_frame + round(max_lag_hours / 2)
)

# Frame corresponding to outlet pulse peak
late_pulse_frame <- outlet_peak_index

# Save early storm pulse map
save_map(
  "figures/pulse_01_rainfall_peak.png",
  function() plot_pulse_frame(rain_peak_frame)
)

# Save intermediate storm pulse map
save_map(
  "figures/pulse_02_mid_routing.png",
  function() plot_pulse_frame(mid_pulse_frame)
)

# Save outlet peak pulse map
save_map(
  "figures/pulse_03_outlet_peak.png",
  function() plot_pulse_frame(late_pulse_frame)
)

# Display outlet peak map in RStudio
plot_pulse_frame(late_pulse_frame)


# ============================================================
# 26. PLOT OBSERVED DISCHARGE AND ROUTED OUTLET SIGNAL
# ============================================================

plot_outlet_pulse <- function() {
  
  old_par <- par(no.readonly = TRUE)
  
  on.exit(par(old_par), add = TRUE)
  
  par(
    mfrow = c(3, 1),
    mar = c(4, 5, 3, 2)
  )
  
  # Panel 1: Observed precipitation
  plot(
    simulation_times,
    simulation_summary$observed_precip_mm,
    type = "h",
    col = "steelblue",
    lwd = 3,
    xlab = "",
    ylab = "Precipitation (mm)",
    main = "Observed Hourly Precipitation"
  )
  
  abline(
    v = rain_peak_time,
    col = "darkorange",
    lty = 2,
    lwd = 2
  )
  
  # Panel 2: Modeled outlet pulse
  plot(
    simulation_times,
    outlet_pulse,
    type = "h",
    col = "deepskyblue3",
    lwd = 3,
    xlab = "",
    ylab = "Pulse intensity (mm)",
    main = "Modeled Outlet Pulse - Not Discharge"
  )
  
  abline(
    v = outlet_peak_time,
    col = "darkorange",
    lty = 2,
    lwd = 2
  )
  
  # Panel 3: Observed discharge
  plot(
    simulation_times,
    simulation_summary$observed_discharge_m3s,
    type = "l",
    col = "steelblue4",
    lwd = 2,
    xlab = "Event time (source zone unconfirmed)",
    ylab = expression(Discharge~(m^3/s)),
    main = "Observed Discharge Hydrograph"
  )
  
  abline(
    v = discharge_peak_time,
    col = "red",
    lty = 2,
    lwd = 2
  )
}

save_map(
  "figures/outlet_pulse_comparison.png",
  plot_outlet_pulse
)


# ============================================================
# 27. EXPORT STORM ROUTING RESULTS
# ============================================================

# Save full reach-by-hour routing table
write.csv(
  pulse_state,
  "outputs/storm_pulse_state.csv",
  row.names = FALSE
)

# Save hourly simulation summary
write.csv(
  simulation_summary,
  "outputs/hourly_simulation_summary.csv",
  row.names = FALSE
)

# Save compact R object for fast animation access
# This avoids repeatedly importing the large CSV.

saveRDS(
  list(
    reaches = reaches,
    event = event,
    simulation_times = simulation_times,
    simulation_summary = simulation_summary,
    pulse_matrix = pulse_matrix,
    active_reach_count = active_reach_count,
    alpha = alpha,
    observed_lag_hr = observed_lag_hr,
    outlet_index = outlet_index,
    rain_peak_time = rain_peak_time,
    discharge_peak_time = discharge_peak_time,
    outlet_peak_time = outlet_peak_time,
    pulse_max = pulse_max,
    time_zone_status = "Source time zone unconfirmed"
  ),
  "outputs/storm_routing_model.rds",
  compress = TRUE
)


# ============================================================
# 28. EXPORT ROUTING METRICS
# ============================================================

routing_metrics <- data.frame(
  
  metric = c(
    "Number of reaches",
    "Observed hourly records",
    "Additional routing hours",
    "Total simulation frames",
    "Total reach-time combinations",
    "Runoff coefficient",
    "Effective travel-time coefficient",
    "Maximum cumulative travel time",
    "Maximum effective precipitation",
    "Maximum outlet pulse",
    "Modeled outlet peak lag",
    "Maximum active reaches",
    "Maximum active network percentage"
  ),
  
  value = c(
    n_reaches,
    n_event_hours,
    max_lag_hours,
    n_frames,
    nrow(pulse_state),
    unique(event$runoff_coefficient),
    alpha,
    max_travel_time_hr,
    pulse_max,
    outlet_peak_mm,
    modeled_peak_lag_hr,
    max(active_reach_count),
    max(active_reach_percent)
  ),
  
  units = c(
    "count",
    "count",
    "hours",
    "count",
    "count",
    "fraction",
    "hr/m",
    "hours",
    "mm",
    "mm",
    "hours",
    "count",
    "percent"
  )
)

write.csv(
  routing_metrics,
  "outputs/routing_metrics.csv",
  row.names = FALSE
)


# ============================================================
# 29. VERIFY ROUTING OUTPUT FILES
# ============================================================

routing_outputs <- c(
  "outputs/storm_pulse_state.csv",
  "outputs/hourly_simulation_summary.csv",
  "outputs/storm_routing_model.rds",
  "outputs/routing_metrics.csv",
  "figures/pulse_01_rainfall_peak.png",
  "figures/pulse_02_mid_routing.png",
  "figures/pulse_03_outlet_peak.png",
  "figures/outlet_pulse_comparison.png"
)

routing_verification <- data.frame(
  file = routing_outputs,
  exists = file.exists(routing_outputs),
  size_MB = round(
    file.info(routing_outputs)$size / 1024^2,
    3
  )
)

print(routing_verification, row.names = FALSE)

stopifnot(
  all(routing_verification$exists),
  all(routing_verification$size_MB >= 0),
  all(file.info(routing_outputs)$size > 0)
)


# ============================================================
# 30. FINAL PHASE 5 CHECKPOINT
# ============================================================

cat("\n========================================\n")
cat("PHASE 5F COMPLETED SUCCESSFULLY\n")
cat("========================================\n")

cat("Stream reaches:", n_reaches, "\n")

cat("Observed event hours:",
    n_event_hours, "\n")

cat("Additional routing hours:",
    max_lag_hours, "\n")

cat("Simulation frames:",
    n_frames, "\n")

cat("Total modeled reach-time combinations:",
    format(nrow(pulse_state), big.mark = ","),
    "\n")

cat("Effective travel-time coefficient:",
    format(alpha, digits = 10), "hr/m\n")

cat("Maximum cumulative travel time:",
    max_travel_time_hr, "hours\n")

cat("Maximum pulse intensity:",
    pulse_max, "mm\n")

cat("Outlet pulse peak:",
    format(outlet_peak_time), "\n")

cat("Observed discharge peak:",
    format(discharge_peak_time), "\n")

cat("All routing outputs created:",
    all(routing_verification$exists), "\n")

cat("\nNEXT STEP: PHASE 6\n")
cat("Create synchronized three-panel animation.\n")

# ============================================================
# END OF PHASE 5 - NETWORK PULSE ROUTING
# ============================================================

# ============================================================
# PHASE 6 - SYNCHRONIZED THREE-PANEL STORM ANIMATION
# GEOG 576 - FINAL PROJECT
# Austin Creek Watershed
# ============================================================


# ============================================================
# 31. ANIMATION SETUP
# ============================================================

# Run from the project root directory.

# Install animation package if necessary
if (!requireNamespace("gifski", quietly = TRUE)) {
  install.packages("gifski")
}

library(sf)
library(gifski)

# Create animation directories
dir.create("outputs", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

dir.create(
  "outputs/animation_frames",
  showWarnings = FALSE
)

# Load completed storm routing model
model <- readRDS(
  "outputs/storm_routing_model.rds"
)

# Extract model objects
reaches <- model$reaches
event <- model$event

simulation_times <- model$simulation_times

simulation_summary <- model$simulation_summary

pulse_matrix <- model$pulse_matrix

active_reach_count <- model$active_reach_count

alpha <- model$alpha

observed_lag_hr <- model$observed_lag_hr

outlet_index <- model$outlet_index

rain_peak_time <- model$rain_peak_time

discharge_peak_time <- model$discharge_peak_time

outlet_peak_time <- model$outlet_peak_time

pulse_max <- model$pulse_max

# Animation settings
n_frames <- length(simulation_times)

n_reaches <- nrow(reaches)

fps <- 5

frame_width_px <- 1600

frame_height_px <- 1000

frame_resolution <- 120

# Verify model dimensions
stopifnot(
  nrow(pulse_matrix) == n_reaches,
  ncol(pulse_matrix) == n_frames,
  length(active_reach_count) == n_frames,
  length(outlet_index) == 1,
  pulse_max > 0,
  identical(
    rownames(pulse_matrix),
    as.character(reaches$reach_id)
  )
)

cat("\n--- ANIMATION SETUP ---\n")

cat("Stream reaches:", n_reaches, "\n")
cat("Animation frames:", n_frames, "\n")
cat("Frames per second:", fps, "\n")

cat("Animation duration:",
    n_frames / fps, "seconds\n")


# ============================================================
# 32. PRECOMPUTE ANIMATION ATTRIBUTES
# ============================================================

# Extract geometry once
network_geometry <- st_geometry(reaches)

# Fixed Strahler-based line widths
network_linewidth <-
  0.35 + reaches$strahler_order * 0.35

# Draw higher-order streams last
draw_order <- order(reaches$strahler_order)

# Fixed pulse color scale
n_pulse_classes <- 5

pulse_breaks <- seq(
  0,
  pulse_max,
  length.out = n_pulse_classes + 1
)

pulse_colors <- c(
  "#BBD9ED",
  "#80B6D8",
  "#4292C6",
  "#2171B5",
  "#08306B"
)

inactive_color <- "#D1D5DB"

outlet_color <- "#D97706"

cursor_color <- "#D97706"

discharge_color <- "#24577A"

precip_color <- "#4292C6"

# Classify all pulse values in advance
pulse_classes <- matrix(
  findInterval(
    as.vector(pulse_matrix),
    pulse_breaks,
    rightmost.closed = TRUE,
    all.inside = TRUE
  ),
  nrow = n_reaches,
  ncol = n_frames
)

# Fixed time range for both time-series panels
time_limits <- range(simulation_times)

# Fixed vertical axis limits
discharge_limits <- c(
  0,
  max(event$discharge_m3s) * 1.12
)

precip_limits <- c(
  0,
  max(event$precip_mm) * 1.12
)

# Daily time-axis labels
time_ticks <- seq(
  from = as.POSIXct(
    format(
      min(simulation_times),
      "%Y-%m-%d 00:00:00"
    ),
    tz = "UTC"
  ),
  to = max(simulation_times),
  by = "day"
)

time_ticks <- time_ticks[
  time_ticks >= min(simulation_times)
]

# Fixed peak values
peak_discharge_m3s <- max(
  event$discharge_m3s
)

peak_precip_mm <- max(
  event$precip_mm
)

# Last observed timestamp
observation_end <- max(event$time)

# Identify downstream endpoint of candidate outlet
# Assumes geometry is oriented upstream to downstream
outlet_coordinates <- st_coordinates(
  network_geometry[outlet_index]
)

outlet_xy <- tail(
  outlet_coordinates[, c("X", "Y"), drop = FALSE],
  1
)


# ============================================================
# 33. NETWORK ANIMATION PANEL
# ============================================================

draw_network_panel <- function(frame_id) {
  
  frame_pulse <- pulse_matrix[, frame_id]
  
  frame_colors <- pulse_colors[
    pulse_classes[, frame_id]
  ]
  
  # Keep zero-pulse reaches muted
  frame_colors[frame_pulse == 0] <-
    inactive_color
  
  par(mar = c(7, 1, 3, 1))
  
  # Draw network using fixed spatial extent
  plot(
    network_geometry[draw_order],
    col = frame_colors[draw_order],
    lwd = network_linewidth[draw_order],
    axes = FALSE,
    main = "A | Modeled storm pulse",
    cex.main = 1.15
  )
  
  # Mark candidate outlet with a point
  # Do not overwrite its pulse color
  points(
    outlet_xy[1, 1],
    outlet_xy[1, 2],
    pch = 21,
    bg = outlet_color,
    col = "#FFFFFF",
    cex = 1.5,
    lwd = 1.2
  )
  
  # Complete pulse intensity legend
  pulse_labels <- paste0(
    sprintf("%.2f", head(pulse_breaks, -1)),
    " - ",
    sprintf("%.2f", tail(pulse_breaks, -1)),
    " mm"
  )
  
  legend(
    "bottomleft",
    inset = c(0.01, -0.17),
    xpd = NA,
    title = "Lagged effective precipitation",
    legend = c(
      "Inactive",
      pulse_labels
    ),
    col = c(
      inactive_color,
      pulse_colors
    ),
    lwd = 3,
    bty = "n",
    cex = 0.78
  )
  
  # Strahler order legend
  orders <- c(1, 4, 7)
  
  legend(
    "bottomright",
    inset = c(0.01, -0.17),
    xpd = NA,
    title = "Strahler order",
    legend = paste("Order", orders),
    col = "#475569",
    lwd = 0.35 + orders * 0.35,
    bty = "n",
    cex = 0.78
  )
  
  mtext(
    paste0(
      "Active reaches: ",
      format(
        active_reach_count[frame_id],
        big.mark = ","
      ),
      " / ",
      format(n_reaches, big.mark = ","),
      " (",
      round(
        100 * active_reach_count[frame_id] /
          n_reaches,
        1
      ),
      "%)"
    ),
    side = 1,
    line = 5.5,
    cex = 0.85
  )
}


# ============================================================
# 34. OBSERVED DISCHARGE PANEL
# ============================================================

draw_discharge_panel <- function(frame_id) {
  
  current_time <- simulation_times[frame_id]
  
  par(mar = c(3.5, 5, 3, 2))
  
  plot(
    simulation_times,
    simulation_summary$observed_discharge_m3s,
    type = "n",
    xlim = time_limits,
    ylim = discharge_limits,
    xaxt = "n",
    xlab = "",
    ylab = expression(Discharge~(m^3/s)),
    main = "B | Observed discharge",
    cex.main = 1.1,
    xaxs = "i"
  )
  
  # Shade the extended routing window
  rect(
    as.numeric(observation_end),
    discharge_limits[1],
    as.numeric(max(simulation_times)),
    discharge_limits[2],
    col = "#F1F5F9",
    border = NA
  )
  
  grid(
    nx = NA,
    ny = NULL,
    col = "#E2E8F0",
    lty = 1
  )
  
  # Observed hydrograph
  lines(
    simulation_times,
    simulation_summary$observed_discharge_m3s,
    col = discharge_color,
    lwd = 2.3
  )
  
  # Rainfall peak marker
  abline(
    v = as.numeric(rain_peak_time),
    col = "#94A3B8",
    lty = 3,
    lwd = 1.3
  )
  
  # Observed discharge peak marker
  points(
    discharge_peak_time,
    peak_discharge_m3s,
    pch = 19,
    col = "#B91C1C",
    cex = 1.1
  )
  
  # Moving synchronized time cursor
  abline(
    v = as.numeric(current_time),
    col = cursor_color,
    lwd = 2
  )
  
  current_discharge <-
    simulation_summary$observed_discharge_m3s[
      frame_id
    ]
  
  # Current discharge point, only if observed
  if (is.finite(current_discharge)) {
    
    points(
      current_time,
      current_discharge,
      pch = 21,
      bg = cursor_color,
      col = "#FFFFFF",
      cex = 1.4,
      lwd = 1.2
    )
  }
  
  axis.POSIXct(
    side = 1,
    x = time_ticks,
    at = time_ticks,
    format = "%b %d",
    cex.axis = 0.8
  )
  
  legend(
    "topright",
    legend = c(
      paste0(
        "Peak: ",
        round(peak_discharge_m3s, 1),
        " m3/s"
      ),
      paste0(
        "Peak lag: ",
        observed_lag_hr,
        " hr"
      ),
      "Current time"
    ),
    col = c(
      "#B91C1C",
      "#94A3B8",
      cursor_color
    ),
    pch = c(19, NA, NA),
    lty = c(NA, 3, 1),
    lwd = c(NA, 1.3, 2),
    bty = "n",
    cex = 0.8
  )
  
  if (is.finite(current_discharge)) {
    
    current_label <- paste0(
      "Current discharge: ",
      round(current_discharge, 2),
      " m3/s"
    )
    
  } else {
    
    current_label <- "Outside observation window"
  }
  
  mtext(
    current_label,
    side = 3,
    line = 0.1,
    adj = 0,
    cex = 0.75,
    col = "#475569"
  )
}


# ============================================================
# 35. HOURLY PRECIPITATION PANEL
# ============================================================

draw_precipitation_panel <- function(frame_id) {
  
  current_time <- simulation_times[frame_id]
  
  par(mar = c(4.5, 5, 3, 2))
  
  plot(
    simulation_times,
    simulation_summary$observed_precip_mm,
    type = "n",
    xlim = time_limits,
    ylim = precip_limits,
    xaxt = "n",
    xlab = "Event time",
    ylab = "Precipitation (mm)",
    main = "C | Observed hourly precipitation",
    cex.main = 1.1,
    xaxs = "i"
  )
  
  # Shade extended routing window
  rect(
    as.numeric(observation_end),
    precip_limits[1],
    as.numeric(max(simulation_times)),
    precip_limits[2],
    col = "#F1F5F9",
    border = NA
  )
  
  grid(
    nx = NA,
    ny = NULL,
    col = "#E2E8F0",
    lty = 1
  )
  
  # Identify observed precipitation records
  valid_precip <- is.finite(
    simulation_summary$observed_precip_mm
  )
  
  # Draw actual hourly precipitation bars
  rect(
    xleft =
      as.numeric(simulation_times[valid_precip]) -
      1500,
    
    ybottom = 0,
    
    xright =
      as.numeric(simulation_times[valid_precip]) +
      1500,
    
    ytop =
      simulation_summary$observed_precip_mm[
        valid_precip
      ],
    
    col = precip_color,
    border = NA
  )
  
  # Mark maximum hourly precipitation
  points(
    rain_peak_time,
    peak_precip_mm,
    pch = 19,
    col = "#B91C1C",
    cex = 1
  )
  
  # Moving synchronized time cursor
  abline(
    v = as.numeric(current_time),
    col = cursor_color,
    lwd = 2
  )
  
  # Highlight current precipitation bar
  current_precip <-
    simulation_summary$observed_precip_mm[
      frame_id
    ]
  
  if (is.finite(current_precip)) {
    
    rect(
      as.numeric(current_time) - 1500,
      0,
      as.numeric(current_time) + 1500,
      current_precip,
      col = cursor_color,
      border = NA
    )
  }
  
  axis.POSIXct(
    side = 1,
    x = time_ticks,
    at = time_ticks,
    format = "%b %d",
    cex.axis = 0.8
  )
  
  legend(
    "topright",
    legend = c(
      paste0(
        "Peak: ",
        round(peak_precip_mm, 2),
        " mm"
      ),
      "Current time",
      "Routing-only window"
    ),
    col = c(
      "#B91C1C",
      cursor_color,
      "#CBD5E1"
    ),
    pch = c(19, NA, 15),
    lty = c(NA, 1, NA),
    lwd = c(NA, 2, NA),
    bty = "n",
    cex = 0.8
  )
  
  if (is.finite(current_precip)) {
    
    current_label <- paste0(
      "Current precipitation: ",
      round(current_precip, 2),
      " mm"
    )
    
  } else {
    
    current_label <- "Outside observation window"
  }
  
  mtext(
    current_label,
    side = 3,
    line = 0.1,
    adj = 0,
    cex = 0.75,
    col = "#475569"
  )
}


# ============================================================
# 36. COMBINE THREE SYNCHRONIZED PANELS
# ============================================================

draw_animation_frame <- function(frame_id) {
  
  stopifnot(
    length(frame_id) == 1,
    frame_id >= 1,
    frame_id <= n_frames
  )
  
  old_par <- par(no.readonly = TRUE)
  
  on.exit({
    layout(1)
    par(old_par)
  }, add = TRUE)
  
  # Network on left, time series on right
  layout(
    matrix(
      c(1, 2,
        1, 3),
      nrow = 2,
      byrow = TRUE
    ),
    widths = c(1.1, 1),
    heights = c(1, 1)
  )
  
  par(
    oma = c(3.5, 1, 5, 1),
    family = "sans",
    bg = "white",
    col.axis = "#334155",
    col.lab = "#334155",
    col.main = "#172B40"
  )
  
  # Draw all three panels for the same hour
  draw_network_panel(frame_id)
  
  draw_discharge_panel(frame_id)
  
  draw_precipitation_panel(frame_id)
  
  # Main animation title
  mtext(
    "AUSTIN CREEK | STORM PULSE ROUTING",
    outer = TRUE,
    side = 3,
    line = 2.8,
    cex = 1.6,
    font = 2,
    col = "#172B40"
  )
  
  # Current simulation timestamp
  mtext(
    paste0(
      format(
        simulation_times[frame_id],
        "%B %d, %Y | %H:%M"
      ),
      "     |     Hour ",
      frame_id - 1,
      " of ",
      n_frames - 1
    ),
    outer = TRUE,
    side = 3,
    line = 1.1,
    cex = 1.05,
    col = "#475569"
  )
  
  # Model information footer
  mtext(
    paste0(
      "Runoff coefficient: 0.38",
      "   |   Maximum modeled lag: ",
      max(reaches$lag_hours),
      " hours",
      "   |   Orange point: candidate outlet"
    ),
    outer = TRUE,
    side = 1,
    line = 1.5,
    cex = 0.85,
    col = "#334155"
  )
  
  mtext(
    paste(
      "Length-based pulse visualization;",
      "not measured reach discharge or velocity.",
      "Source time zone unconfirmed."
    ),
    outer = TRUE,
    side = 1,
    line = 0.2,
    cex = 0.75,
    col = "#64748B"
  )
}


# ============================================================
# 37. CREATE STATIC ANIMATION PREVIEW
# ============================================================

# Select observed discharge peak frame
preview_frame <- match(
  discharge_peak_time,
  simulation_times
)

stopifnot(!is.na(preview_frame))

# Helper function to safely save each frame
save_animation_frame <- function(
    filename,
    frame_id
) {
  
  png(
    filename = filename,
    width = frame_width_px,
    height = frame_height_px,
    res = frame_resolution,
    bg = "white"
  )
  
  on.exit(dev.off(), add = TRUE)
  
  draw_animation_frame(frame_id)
}

# Export static fallback image
save_animation_frame(
  "figures/storm_animation_preview.png",
  preview_frame
)

cat("\n--- STATIC PREVIEW CREATED ---\n")

cat("Preview frame:", preview_frame, "\n")

cat(
  "Preview saved to:",
  "figures/storm_animation_preview.png",
  "\n"
)


# ============================================================
# 38. GENERATE ALL HOURLY ANIMATION FRAMES
# ============================================================

cat("\n--- GENERATING ANIMATION FRAMES ---\n")

# Define filenames in chronological order
frame_files <- file.path(
  "outputs/animation_frames",
  sprintf(
    "frame_%04d.png",
    seq_len(n_frames)
  )
)

# Generate each hourly composite frame
for (i in seq_len(n_frames)) {
  
  save_animation_frame(
    filename = frame_files[i],
    frame_id = i
  )
  
  # Print progress every 10 frames
  if (
    i == 1 ||
    i %% 10 == 0 ||
    i == n_frames
  ) {
    
    cat(
      "Rendered",
      i,
      "of",
      n_frames,
      "frames (",
      round(100 * i / n_frames, 1),
      "%)\n"
    )
  }
}

# Verify every frame exists
stopifnot(
  all(file.exists(frame_files)),
  all(file.info(frame_files)$size > 0)
)

cat("\nAll hourly frames rendered successfully.\n")


# ============================================================
# 39. ASSEMBLE ANIMATED GIF
# ============================================================

cat("\n--- ASSEMBLING ANIMATED GIF ---\n")

gif_file <- "outputs/storm_animation.gif"

gifski::gifski(
  png_files = frame_files,
  gif_file = gif_file,
  width = frame_width_px,
  height = frame_height_px,
  delay = 1 / fps,
  loop = TRUE,
  progress = TRUE
)

# Verify GIF creation
stopifnot(
  file.exists(gif_file),
  file.info(gif_file)$size > 0
)

cat("\nAnimated GIF created successfully.\n")


# ============================================================
# 40. EXPORT ANIMATION METADATA
# ============================================================

animation_metadata <- data.frame(
  
  metric = c(
    "Total frames",
    "Frames per second",
    "Playback duration",
    "Width",
    "Height",
    "Simulation timestep",
    "Stream reaches",
    "Runoff coefficient",
    "Effective travel-time coefficient",
    "Maximum modeled travel time",
    "GIF file size"
  ),
  
  value = c(
    n_frames,
    fps,
    n_frames / fps,
    frame_width_px,
    frame_height_px,
    1,
    n_reaches,
    0.38,
    alpha,
    max(reaches$lag_hours),
    file.info(gif_file)$size / 1024^2
  ),
  
  units = c(
    "count",
    "frames/s",
    "seconds",
    "pixels",
    "pixels",
    "hours",
    "count",
    "fraction",
    "hr/m",
    "hours",
    "MB"
  )
)

write.csv(
  animation_metadata,
  "outputs/animation_metadata.csv",
  row.names = FALSE
)


# ============================================================
# 41. FINAL ANIMATION CHECKPOINT
# ============================================================

cat("\n========================================\n")
cat("PHASE 6 COMPLETED SUCCESSFULLY\n")
cat("========================================\n")

cat("Animation frames:", n_frames, "\n")

cat("Frames per second:", fps, "\n")

cat("Playback duration:",
    n_frames / fps, "seconds\n")

cat("GIF resolution:",
    frame_width_px, "x",
    frame_height_px, "pixels\n")

cat("GIF size:",
    round(
      file.info(gif_file)$size / 1024^2,
      2
    ),
    "MB\n")

cat("\nAnimation location:\n")

print(normalizePath(gif_file))

cat("\nStatic preview location:\n")

print(normalizePath(
  "figures/storm_animation_preview.png"
))

cat("\nAnimation metadata:\n")

print(animation_metadata, row.names = FALSE)

cat("\nNEXT STEP: PHASE 7 - QUARTO REPORT\n")

# Open animation in default browser
browseURL(normalizePath(gif_file))

# ============================================================
# END OF PHASE 6 - STORM ANIMATION
# ============================================================
