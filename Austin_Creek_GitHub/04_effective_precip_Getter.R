
# ==================================================
# PHASE 4 - CALCULATE EFFECTIVE PRECIPITATION
# Austin Creek Watershed
# GEOG 576 - Final Project
# ==================================================

# 1. Set working directory
# Run from the project root directory.

# Confirm working directory
getwd()

# 2. Import single storm event
event <- read.csv("Singleevent.csv")

# Inspect the data
head(event)
str(event)

# 3. Set basin-wide runoff coefficient
runoff_coefficient <- 0.38

# 4. Check precipitation data
stopifnot(!anyNA(event$precip_mm))
stopifnot(all(event$precip_mm >= 0))

# 5. Calculate effective precipitation
event$runoff_coefficient <- runoff_coefficient

event$effective_precipitation_mm <-
  event$precip_mm * runoff_coefficient

# 6. Validate effective precipitation
stopifnot(all(event$effective_precipitation_mm >= 0))

stopifnot(all(
  event$effective_precipitation_mm <= event$precip_mm
))

# 7. Calculate storm metrics
total_precip <- sum(event$precip_mm)

total_effective <- sum(event$effective_precipitation_mm)

max_effective <- max(event$effective_precipitation_mm)

peak_time <- event$time[
  which.max(event$effective_precipitation_mm)
]

# 8. Display results
cat("\n--- EFFECTIVE PRECIPITATION RESULTS ---\n")

cat("Runoff coefficient:", runoff_coefficient, "\n")

cat("Total precipitation (mm):", total_precip, "\n")

cat("Total effective precipitation (mm):", total_effective, "\n")

cat("Maximum effective precipitation (mm):", max_effective, "\n")

cat("Peak effective precipitation time:", peak_time, "\n")

cat("Percentage of effective precipitation:",
    runoff_coefficient * 100, "%\n")

# 9. Inspect the resulting table
head(event)

# 10. Export the new event table
write.csv(
  event,
  "event_with_effective_precipitation.csv",
  row.names = FALSE
)

# 11. Verify that the output file was created
cat("\n--- FILE VERIFICATION ---\n")

cat("Output file created:",
    file.exists("event_with_effective_precipitation.csv"),
    "\n")

cat("Output folder:", getwd(), "\n")

# ==================================================
# END OF PHASE 4
# ==================================================
