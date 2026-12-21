# Dune classification model

This repository provides a trained a probabilistic Random Forest (RF) classification model and a complete script for mapping coastal dune habitats of European conservation interest under the Habitats Directive (92/43/EEC) across the Atlantic biogeographic region. We target embryonic dunes (2110), white dunes (2120), and grey dunes (2130), which support coastal biodiversity, while foredune habitats (2110 and 2120) additionally contribute to coastal protection through sand capture and dune formation. The model was developed using aerial imagery with a spatial resolution of approximately 20 cm, including at least three spectral bands (RGB), with an optional Near-Infrared (NIR) band, and elevation data (preferably a Digital Terrain Model, DTM).

## The complete dataset, including all required ancillary data, is available from Zenodo. These data must be downloaded before running the model.

This script was primarily developed and tested on Linux.


Linux: Parallel processing is supported through the parallel::mclapply() function.


Windows: Parallel processing using mclapply() is not supported. Set n_cores <- 1 to run the script sequentially (without parallel processing).


# R version: R 4.3.x is required.
Some R packages require compilation from source (Rtools / Xcode). 
Windows: Install Rtools43 before installing the required packages. Note for Windows users: Smart App Control may block DLL files associated for package downloading.
Linux: A C/C++ compiler and the relevant system development libraries may be required.

# File input
Processing large raster extents may require substantial RAM. To reduce memory usage, input rasters should preferably cover relatively small areas (typically 200 × 200 m).

General requirements:
File format: GeoTIFF (.tif).
All input rasters must have a valid Coordinate Reference System (CRS). The CRS must use a projected coordinate system with metre-based units.

RGB raster:
- Band 1: Red.
- Band 2: Green.
- Band 3: Blue.
Data type: 8-bit unsigned integer (UInt8, values from 0 to 255).

Elevation raster:
- Preferably a Digital Terrain Model (DTM).
- Elevation values must be expressed in metres.
- Elevation data must be stored in the first band.

NIR raster (optional):
- Band 1: Near-Infrared (NIR).
Data type: 8-bit unsigned integer (UInt8, values from 0 to 255).

The model was trained using aerial imagery with a spatial resolution of approximately 20 cm. Model performance may vary when using imagery with different spatial resolutions.


# Ancillary data / External dataset (unzip download file):
The following dataset (download on https://doi.org/10.5281/zenodo.25484225) should be in the same folder than spectral and elevation dataset.

1. Copernicus LCLU (source: https://land.copernicus.eu/en/products/coastal-zones/coastal-zones-change-2012-2018)

2. Global Coastal Characteristics (source: https://doi.org/10.5194/essd-16-3433-2024)

3. Physical boundary condition -dataset compilation- (source: https://zenodo.org/records/14525766)

4. Coastline derived from "Physical boundary condition" dataset

# Citation
Associated pre-print publication: MORDACQ, O. et al. (2026). Using eco-geomorphological signatures for fine-scale probabilistic mapping: automated classification of Annex I  coastal dune habitats across the Atlantic biogeographic region. bioRxiv:2026.775749. Version 1.

Associated resources:
GitHub repository: https://github.com/OraneM31/Dune_classification_model

Mordacq, O., Dahirel, M., & Bonte, D. (2026). Dune_classification_model [Dataset]. Zenodo. https://doi.org/10.5281/zenodo.25484225
