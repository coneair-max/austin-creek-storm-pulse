
# Austin Creek Storm Pulse

### Spatial Hydrological Modeling and Storm Event Visualization

**Author:** Connor Kreizenbeck  
**Course:** GEOG 576 – Graduate Hydrology GIS  
**Study Area:** Austin Creek Watershed, Sonoma County, California  
**Completed:** December 2026

[View the Full Scientific Report](https://coneair-max.github.io/austin-creek-storm-pulse/)

---

## Project Overview

This project investigates the downstream propagation of a major precipitation event through the Austin Creek watershed using a DEM-derived synthetic stream network, historical hydrological observations, and a simplified length-based storm-pulse routing model.

The project integrates geographic information systems (GIS), hydrological event analysis, directed network analysis, and scientific visualization to explore the relationship between precipitation, watershed structure, and streamflow response.

Spatial data preparation was conducted in ArcGIS Pro, while hydrological calculations, network analysis, and animation were performed in RStudio. The final scientific report was developed using Quarto.

## Storm Pulse Animation

![Austin Creek Storm Pulse Animation](outputs/storm_animation.gif)

The synchronized animation illustrates three components of the November 2024 storm:

- Spatial propagation of modeled effective precipitation through the synthetic stream network.
- Observed discharge at USGS streamgage 11467200.
- Hourly observed precipitation.

Stream widths represent Strahler stream order, while changing colors represent the intensity of lagged effective precipitation. A synchronized time cursor connects the spatial visualization with the observed hydrological time series.

## Study Area

Austin Creek is located in Sonoma County, California, within the Russian River drainage system.

The study focuses on the watershed associated with USGS streamgage **11467200 – Austin Creek near Cazadero**.

The adopted drainage area is approximately 162.65 square kilometers (62.8 square miles).

## Key Results

| Parameter | Result |
|---|---:|
| Selected storm | November 20–26, 2024 |
| Time system | UTC |
| Watershed area used | 162.65 km² |
| Total storm precipitation | 609.092 mm |
| Basin-wide runoff coefficient | 0.38 |
| Total effective precipitation | 231.455 mm |
| Maximum hourly precipitation | 17.018 mm |
| Maximum hourly effective precipitation | 6.467 mm |
| Peak observed discharge | 222.641 m³/s |
| Rainfall-to-discharge peak lag | 29 hours |
| Synthetic stream reaches | 9,466 |
| Network nodes | 9,467 |
| Headwater reaches | 4,735 |
| Maximum Strahler order | 7 |
| Total stream network length | 1,203.11 km |
| Longest cumulative drainage path | 27.789 km |
| Network connectivity | 100% |
| Effective travel-time coefficient | 0.001043562 hr/m |
| Maximum modeled travel time | 29 hours |
| Animation frames | 173 |
| Modeled reach-time combinations | 1,637,618 |

## Methodology

### 1. Historical Hydrological Analysis

Historical precipitation and discharge observations were cleaned, converted to metric units, and aligned to a common hourly UTC time system.

Independent precipitation events were identified and evaluated using data completeness, event isolation, antecedent dry conditions, baseflow separation, and rainfall-to-discharge timing.

The November 2024 storm was selected because it had the largest precipitation accumulation in the original historical event-ranking analysis.

### 2. Runoff Coefficient Estimation

A basin-wide runoff coefficient was estimated using historical precipitation and direct-runoff volumes.

The historical analysis incorporated a varying-baseflow separation method and quality-control screening of qualifying storm events.

Following methodological corrections, the final historical analysis reportedly produced a median runoff coefficient of 0.3811 among the 20 largest qualifying events.

This value was rounded to 0.38 for the storm-pulse model.

Effective precipitation was calculated by multiplying each hourly precipitation observation by the adopted runoff coefficient.

The final historical calibration files were not retained, so the coefficient calculation cannot currently be independently reproduced from this repository.

### 3. Synthetic Stream Network Development

A DEM-derived synthetic stream network was prepared in ArcGIS Pro and exported as a GeoPackage.

Network attributes include:

- Unique reach identifiers
- Upstream and downstream node identifiers
- Strahler stream order
- Reach length
- Upstream and downstream elevations
- Directed reach slope

![Austin Creek Strahler Stream Network](figures/strahler_network.png)

### 4. Directed Network Analysis

The stream network was represented as a directed graph using the R package `igraph`.

Network quality-control procedures evaluated reach identifiers, missing attributes, connected components, circular flow paths, headwater reaches, and terminal outlets.

The resulting network contains one connected drainage component with no circular flow paths or downstream branching. Every network node has a directed path to the terminal outlet.

### 5. Cumulative Drainage Distance

Cumulative drainage distance was calculated by processing stream reaches in upstream-to-downstream topological order.

At each stream junction, the longest upstream cumulative distance was retained and combined with the downstream reach length.

![Cumulative Drainage Distance](figures/cumulative_drainage_distance.png)

### 6. Effective Travel-Time Modeling

Individual reach travel times were calculated using reach length and an effective travel-time coefficient.

The coefficient was established by dividing the observed rainfall-to-discharge peak lag by the longest connected drainage path.

Fractional travel times were preserved during accumulation and rounded to hourly intervals only after cumulative travel times were calculated.

![Cumulative Travel Time](figures/cumulative_travel_time.png)

### 7. Storm Pulse Routing

The hourly effective precipitation signal was shifted according to the cumulative travel time assigned to each stream reach.

The simulation generated approximately 1.64 million reach-time combinations across 173 hourly timesteps.

The simulation was extended beyond the original observation window to allow the final recorded precipitation signal to propagate through the network.

## Observed Hydrological Response

![Observed Storm Timing](figures/storm_peak_timing.png)

The selected storm produced a peak observed discharge of approximately 222.64 cubic meters per second, occurring 29 hours after the maximum hourly precipitation.

The observed peak lag was used to parameterize the effective travel-time model.

## Data Sources

| Dataset | Source |
|---|---|
| Historical precipitation | California Data Exchange Center (CDEC) |
| Precipitation station | VEN, Sensor 16, RAINTIP |
| Observed discharge | United States Geological Survey (USGS) |
| Streamgage | 11467200 – Austin Creek near Cazadero |
| Synthetic stream network | DEM-derived hydrological processing in ArcGIS Pro |
| Effective precipitation | Calculated in R |
| Storm pulse routing | Calculated in R |

### Source Websites

- [California Data Exchange Center](https://cdec.water.ca.gov/)
- [USGS Water Data](https://waterdata.usgs.gov/)
- [USGS Streamgage 11467200](https://waterdata.usgs.gov/monitoring-location/11467200/)

## Software and Technical Skills

### Geographic Information Systems

- ArcGIS Pro
- DEM-based hydrological processing
- Synthetic stream network extraction
- Watershed analysis
- Strahler stream ordering
- Projected coordinate systems
- GeoPackage spatial data management

### Programming and Data Analysis

- R
- RStudio
- Spatial data analysis with `sf`
- Directed graph analysis with `igraph`
- Vectorized numerical calculations
- Hydrological time-series analysis
- Data cleaning and quality control

### Scientific Visualization and Publication

- R graphics
- Animated GIF generation with `gifski`
- Reproducible reporting with Quarto
- GitHub
- GitHub Pages

## Repository Structure

```text
austin-creek-storm-pulse/
├── README.md
├── index.html
├── index.qmd
├── 04_effective_precip_Getter.R
├── 0506_AnimationMaker.R
├── Singleevent.csv
├── event_with_effective_precipitation.csv
├── Austin_creek_network.gpkg
├── figures/
│   ├── strahler_network.png
│   ├── cumulative_drainage_distance.png
│   ├── cumulative_travel_time.png
│   ├── storm_peak_timing.png
│   ├── outlet_pulse_comparison.png
│   └── storm_animation_preview.png
└── outputs/
    ├── animation_metadata.csv
    ├── connectivity_quality_control.csv
    ├── network_metrics.csv
    ├── network_quality_control.csv
    ├── routing_metrics.csv
    ├── strahler_distribution.csv
    ├── travel_time_metrics.csv
    ├── storm_routing_model.rds
    └── storm_animation.gif
```

## Reproducing the Analysis

Download or clone this repository and open the project directory in RStudio.

Install the required R packages:

```r
install.packages(c(
  "sf",
  "igraph",
  "gifski",
  "knitr",
  "rmarkdown"
))
```

Quarto must also be installed to render the scientific report.

Set the RStudio working directory to the repository root. Check that the analysis scripts use relative file paths rather than machine-specific directories.

Run the scripts in the following order:

1. `04_effective_precip_Getter.R`
2. `0506_AnimationMaker.R`
3. Open `index.qmd` and select **Render**.

Alternatively, the report can be rendered using the included routing model and summary tables without regenerating the complete animation.

Large intermediate datasets and individual animation frames are excluded from the repository because they can be regenerated.

## Assumptions and Limitations

- Precipitation measured at station VEN is assumed to represent basin-wide rainfall.
- Spatial variability in precipitation is not explicitly modeled.
- The runoff coefficient is constant throughout the selected storm.
- Travel times are determined by reach length rather than physical channel hydraulics.
- The synthetic stream network represents potential drainage pathways rather than field-surveyed channels.
- Modeled pulse intensity represents lagged effective precipitation, not measured stream discharge.
- The model does not estimate flood depth, inundation extent, or physical water velocity.
- Agreement between modeled outlet peak timing and observed discharge peak timing is a consequence of parameterization rather than independent model validation.
- The final historical runoff-coefficient calibration could not be independently reproduced from the retained files.

## Future Applications

Potential extensions of this project include:

- Spatially distributed precipitation inputs.
- Variable runoff coefficients.
- Slope-dependent travel-time calculations.
- Channel roughness and hydraulic routing.
- Independent storm-event validation.
- Comparison with observed streamflow responses.
- Flood forecasting and watershed response visualization.

## Citation

Kreizenbeck, C. (2026). *Storm Pulse Through the Austin Creek Watershed: Length-Based Hydrological Routing Through a Synthetic Stream Network*. Version 1.0.0. Zenodo. https://doi.org/10.5281/zenodo.25265581

GitHub repository:
https://github.com/coneair-max/austin-creek-storm-pulse

Zenodo DOI:
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25265581.svg)](https://doi.org/10.5281/zenodo.25265581)


## Acknowledgments

This project was completed as part of graduate coursework in hydrology and geographic information systems.

AI-assisted tools, including ChatGPT and Claude, supported code development, troubleshooting, workflow optimization, and scientific documentation.

## Author

**Connor Kreizenbeck**

Graduate GIS and hydrological analysis project.

[GitHub Profile](https://github.com/coneair-max)
