# MR-SNWTP Sustainability SOM
R code for SOM-based classification of sustainability response patterns in the Middle Route South-to-North Water Transfer Project (MR-SNWTP) recipient region.

## Analysis
The analysis uses three response-coefficient indicators: ecological risk index (ERI), grain production (GP), and gross domestic product (GDP).
Separate SOM models are developed for 2010, 2015, and 2020 using 1-km spatial data. The SOM uses an 8 × 8 hexagonal grid, followed by K-means clustering with K = 6.

## Requirements
R and the following packages:
install.packages(c("terra", "kohonen", "cluster"))

## Input data
Nine single-band GeoTIFF files are required:

| Year | ERI | GP | GDP |
|---|---|---|---|
| 2010 | `wyeri10.tif` | `wyls10.tif` | `wygdp10.tif` |
| 2015 | `wyeri15.tif` | `wyls15.tif` | `wygdp15.tif` |
| 2020 | `wyeri20.tif` | `wyls20.tif` | `wygdp20.tif` |

Place the nine input GeoTIFF files in the data/input/ directory relative to the repository root.

## Run

Set the working directory to the repository root and run:
source("SOM_Yearwise_1km.R")


## Outputs

The script saves annual cluster maps, response profiles, and classification diagnostics in `SOM_outputs_1km/`.

Additional multinomial logistic regression scripts are provided in `MNL_analysis/`.
