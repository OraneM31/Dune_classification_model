# HEADER ============================================================
# Date : 12/2026
# Purpose : Apply the dune habitat classification model
# R version : 4.3.3
# Author : Orane Mordacq
# Last update : 12/2026
# Code description : Apply a Random Forest (RF) classification model using spectral and elevation data as input. A minimum of three RGB bands is required, while an additional NIR band is optional.
# Model and data available from:
# https://github.com/OraneM31/Dune_classification_model
# https://doi.org/10.5281/zenodo.25484225

# READ ME ============================================================
# This script was primarily developed and tested on Linux.
# Linux: Parallel processing is supported through the parallel::mclapply() function.
# Windows: Parallel processing using mclapply() is not supported. Set n_cores <- 1 to run the script sequentially (without parallel processing).

# R version: R 4.3.x is required.
# Some R packages require compilation from source (Rtools / Xcode). 
# Windows: Install Rtools43 before installing the required packages.
# Linux: A C/C++ compiler and the relevant system development libraries may be required.
# Note for Windows users: Smart App Control may block DLL files associated.

# Search for [TO COMPLETE] in comments for part needing input 

# File input
# Processing large raster extents may require substantial RAM. To reduce RAM usage, input rasters should preferably cover relatively small areas (200 x 200 m). CRS should have a meter base.
# Requirements:- File format: GeoTIFF (.tif)- Spectral data: 8-bit unsigned integer (0-255)
# RGB raster: Band 1: Red / Band 2: Green / Band 3: Blue
# Elevation raster:
# - Preferably a Digital Terrain Model (DTM).
# - Elevation values must be expressed in metres.
# - Elevation data should be stored in the first band.
# NIR raster (optional): - Band 1: Near-Infrared (NIR).
# The model was trained using imagery with a spatial resolution # of approximately 20 cm.

# Ancillary data / External dataset (unzip download file):
# The 4 following dataset (download on https://doi.org/10.5281/zenodo.25484225) should be in the same folder than spectral and elevation dataset.
# Copernicus LCLU (source: https://land.copernicus.eu/en/products/coastal-zones/coastal-zones-change-2012-2018)
# Global Coastal Characteristics (source: https://doi.org/10.5194/essd-16-3433-2024)
# Physical boundary condition -dataset compilation- (source: https://zenodo.org/records/14525766)
# Coastline derived from "Physical boundary condition" dataset

# CITATION ==========================================================
# Associated publication: MORDACQ, O. et al. (2026). Using eco-geomorphological signatures for fine-scale probabilistic mapping: automated classification of Annex I  coastal dune habitats across the Atlantic biogeographic region. bioRxiv:2026.775749. Version 1.
# Associated resources:
# GitHub repository: https://github.com/OraneM31/Dune_classification_model
# Dataset: MORDACQ, O. (2026). Dune_classification_model [Dataset]. Zenodo. https://doi.org/10.5281/zenodo.25484225

# Working directory ============================================================
folder <- "/home/" #[TO COMPLETE] # Working direction
setwd(folder)

# This project uses renv to manage R package dependencies and ensure reproducibility. To install the required packages, open the project in R and run:
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
source("renv/activate.R")
renv::restore(prompt = FALSE) # This will install the package versions recorded in renv.lock.
status <- renv::status()

# Package ============================================================
library(terra)
library(glcm)
library(raster)
library(sf)
library(parallel)
library(Rcpp)
library(spatialEco)
library(ranger)
library(dplyr)

# Parameter ============================================================
# /!\IMPORTANT !!
n_cores <-  #[TO COMPLETE]  # Cores number for parallel work 
terraOptions(threads = n_cores)
options(ranger.num.threads = n_cores)

# Define all project CRS # the CRS should be in meter for a resolution in the same scale
expected_crs <- "EPSG:3035" #[TO COMPLETE] 

# Neighboring pixels conditions :
radius_cell <- 12 # Radius in pixel, 12 for 2.5 m radius, 5 for 1 m radius
transect_width <- 4 # Transect width & transect length in pixel
transect_length <- 2 * radius_cell + 1
if (transect_length %% 2 == 0) transect_length <- transect_length + 1 # Necessary for GLCM
radius_m <- 2.5 # meter

# Function ============================================================
# Generate oriented transect
generate_oriented_transect <- function(angle_deg) {
    angle_rad <- angle_deg * pi / 180
    size <- transect_length
    mask <- matrix(0, nrow = size, ncol = size)
    center <- radius_cell + 1
    for (i in seq_len(size)) {
        for (j in seq_len(size)) {
            x <- j - center
            y <- i - center
            proj <- x * cos(angle_rad) + y * sin(angle_rad)
            ortho <- -x * sin(angle_rad) + y * cos(angle_rad)
            if (abs(proj) <= radius_cell && abs(ortho) <= transect_width / 2) {
                mask[i, j] <- 1
            }
        }
    }
    mask
}

# Compute coefficient variation
calculate_sd_mean_ratio <- function(sd_raster, mean_raster, layer_name, stat_name) {
    ratio_raster <- sd_raster / mean_raster
    out_path <- file.path(tmp_output_dir, paste0(layer_name, "_", stat_name, "_sd_mean_ratio.tif"))
    writeRaster(ratio_raster, out_path, overwrite = TRUE)
    paste(layer_name, stat_name, "sd/mean ratio computed")
}

# Check minimum distance 
nearest_with_threshold <- function(pt, layer, max_dist_m, label) {
    idx <- st_nearest_feature(pt, layer)
    d <- as.numeric(st_distance(pt, layer[idx, ], by_element = TRUE))
    if (d > max_dist_m) {
        warning(label, " : neighbors at", round(d), " m (> ", max_dist_m, " m)")
        return(NULL)
    }
    layer[idx, ]
}

# compilation ============================================================
Rcpp::sourceCpp(file.path(folder, "dataset_import/focal_quantile.cpp"))

# Dataset import ============================================================
file_list <- list( # spectral and elevation data, can be multiples
    site_name = list( #[TO COMPLETE] 
        dtm_files = c("/DTM.tif"), #[TO COMPLETE] 
        rgb_files = c("/RGB.tif"), #[TO COMPLETE] 
        nir_files = c("/NIR_CIR.tif") # Or NULL #[TO COMPLETE] 
    )
)

# Copernicus LCLU mask already subsampled # https://land.copernicus.eu/en/products/coastal-zones/coastal-zones-change-2012-2018
mask_vect <- vect(paste0(folder, "dataset_import/CZ_2018_DU004_3035_V010.gpkg"))

# Coastal orientation subsampled and tranformed for our CRS https://zenodo.org/records/14525766
Orientation <- st_read(paste0(folder, "dataset_import/DuneFront_D4.1_papier_ETRS89.gpkg")) 

# Coastline for coastal distance
coast <- vect(paste0(folder, "dataset_import/DuneFront_coastline.gpkg"), layer = "coastline") 
coast <- project(coast, crs(expected_crs))

# Relative to Width of treansition zone #https://doi.org/10.5194/essd-16-3433-2024
Geophysical <- st_read(paste0(folder, "dataset_import/GCC_Geophysique.shp"))

# Random Forest
model_rf <- readRDS(paste0(folder, "Model/model_rf.rds"))$model
model_rfNIR <- readRDS(paste0(folder, "Model/model_rfNIR.rds"))$model

# Step 1 : Raster extract ============================================================
# No dune mask : filter for polygone exclusion
mask_vect <- subset(mask_vect, !(mask_vect$CODE_1_18 %in% c(1, 2, 3)) &
    !(mask_vect$CODE_2_18 %in% c(52, 82, 83)) & !(mask_vect$CODE_5_18 %in% c(84100)))

for (site_name in names(file_list)) {
    file_open <- file_list[[site_name]]
    rgb_list <- lapply(file.path(folder, file_open$rgb), rast)
    dtm_list <- lapply(file.path(folder, file_open$dtm), rast)

    if (!is.null(file_open$nir)) nir_list <- lapply(file.path(folder, file_open$nir), rast)

    # If multiples dtm option
    for (i_dtm in seq_along(dtm_list)) {
        # if multiples rgb option
        for (i_rgb in seq_along(rgb_list)) {
            # Final file
            if (!is.null(file_open$nir)) {
                obj_name <- sprintf("raster_combined_%s_RGB%d_DTM%d_NIR", site_name, i_rgb, i_dtm)
            } else {
                obj_name <- sprintf("raster_combined_%s_RGB%d_DTM%d", site_name, i_rgb, i_dtm)
            }
            out_file <- file.path(folder, paste0(obj_name, ".tif"))

            # Checking if file is already done
            if (file.exists(out_file)) {
                message("Already exists: ", basename(out_file), " -> skipping")
                next
            }

            rDTM <- dtm_list[[i_dtm]]
            rRGB <- rgb_list[[i_rgb]]

            # Keep only 3 first layers
            if (nlyr(rRGB) > 3) rRGB <- rRGB[[1:3]]
            if (nlyr(rDTM) > 1) rDTM <- rDTM[[1]]

            # CRS check and crop
            # if (crs(rRGB) != expected_crs) {rRGB <- project(rRGB, expected_crs)}
            if (!same.crs(rRGB, expected_crs)) rRGB <- project(rRGB, expected_crs)
            if (!same.crs(rDTM, expected_crs)) rDTM <- project(rDTM, expected_crs)

            # Check whether plot_area is entirely inside coastline
            if (!same.crs(rDTM, coast)) coastline <- project(coast, crs(rDTM)) else coastline <- coast
            if (is.null(terra::intersect(ext(rDTM), ext(coastline)))) stop("ERROR: dataset extends outside DuneFront_coastline.gpkg!")

            # Calculate and apply common extent
            extent <- terra::intersect(ext(rRGB), ext(rDTM))
            rRGB <- crop(rRGB, extent)
            rDTM <- crop(rDTM, extent)

            reprojextent <- project(extent, crs(mask_vect))
            mask_vect_sub <- crop(mask_vect, reprojextent)
            mask_vect_sub <- project(mask_vect_sub, crs(rRGB))

            # Mask no-dune area area
            rRGB <- mask(rRGB, mask_vect_sub)
            remove(mask_vect_sub, reprojextent)

            # Uniform pixel dimension for indices computation
            if(round(res(rRGB)[1], 2) != 0.20 || round(res(rRGB)[2], 2) != 0.20) {
                r <- rast(ext(rRGB), resolution = 0.2, crs = crs(rRGB))
                rRGB <- resample(rRGB, r, method = "bilinear")
                remove(r)
            }
            
            rDTM <- resample(rDTM, rRGB, "bilinear") # Resample for matching pixel

            # If data missing
            rRGB <- mask(rRGB, rDTM)
            rDTM <- mask(rDTM, rRGB[[1]])

            # Avoid too much precision
            rDTM <- round(rDTM, 2)

            raster_combined <- c(rRGB, rDTM)
            names(raster_combined) <- c("Red", "Green_c", "Blue", "DTM")

            if (!is.null(file_open$nir)) {
                rNIR <- nir_list[[i_rgb]]

                # First layer, CRS and extent
                if (nlyr(rNIR) > 1) rNIR <- rNIR[[1]]

                if (same.crs(rNIR, expected_crs)) {
                    rNIR <- crop(rNIR, extent)
                    } else {
                    rNIR <- project(rNIR, expected_crs)
                    rNIR <- crop(rNIR, extent)
                }

                rNIR <- resample(rNIR, rDTM, "bilinear")
                rNIR <- mask(rNIR, rDTM)

                raster_combined <- c(raster_combined, rNIR)
                names(raster_combined) <- c("Red", "Green_c", "Blue", "DTM", "NIR")

                writeRaster(raster_combined, out_file, overwrite = TRUE, gdal = c("COMPRESS=DEFLATE"))
                remove(rNIR, rRGB, rDTM, file_open, extent)
                gc()
            } else {
                writeRaster(raster_combined, out_file, overwrite = FALSE, gdal = c("COMPRESS=DEFLATE"))
                remove(rRGB, rDTM, file_open, extent)
                gc()
            }
        }
    }
}
remove(file_list, dtm_list, i_dtm, i_rgb, rgb_list, site_name, out_file, obj_name, mask_vect, coastline)

# Step 2 : Indices computation ============================================================
# Collected combined files created in Step 1.
tif_files <- list.files(folder, pattern = "^raster_combined_.*\\.tif$", full.names = TRUE, recursive = FALSE)
# Do not collecte file with indices computation already collected
tif_files <- tif_files[!grepl("indice\\.tif$", tif_files)]

# As this function calculates a large number of indices, we create a temporary folder (TEMP) in the same working folder to reduce the RAM load
for (file in seq_along(tif_files)) {
    path_file <- tif_files[file]
    plot_area <- terra::rast(path_file)

    tmp_output_dir <- paste0(folder, "/TEMP")
    unlink(tmp_output_dir,  recursive = TRUE)

    if (!file.exists(file.path(folder, paste0(basename(path_file), "_indice.tif")))) {

        #### Spectral indices
        B <- plot_area$Blue
        R <- plot_area$Red
        G <- plot_area$Green_c

        plot_area$BGI <- B / G
        plot_area$Green <- G / R
        plot_area$ExB <- 1.4 * B - G
        plot_area$ExR <- 1.4 * R - G
        plot_area$GLA <- (2 * G - R - B) / (2 * G + R + B)

        if ("NIR" %in% names(plot_area)) {
            NIR <- plot_area$NIR
            plot_area$EVI2 <- 2.5 * (NIR - R) / (NIR + (2.4 * R) + 1)
            plot_area$MSAVi2 <- (2 * NIR + 1 - sqrt((2 * NIR + 1)^2 - 8 * (NIR - R))) / 2 
            plot_area$NDVI <- (NIR - R) / (NIR + R) 
            plot_area$BI <- (NIR + R + G) / sqrt(3) 
            plot_area$MCARI1 <- 1.2 * ((2.5 * (NIR - R) - (1.3 * (NIR - G))))
            plot_area$OSAVI <- 1.16 * ((NIR - R) / (NIR + R + 0.16))
            plot_area$Rre <- (R + NIR) / 2
            remove(NIR)
        }

        remove(R, B, G)
        gc()

        #### HSV and LAS indices
        rgb_layers <- plot_area[[c("Red", "Green_c", "Blue")]]
        rgb_layers <- subst(rgb_layers, NA, 0)

        rgb_matrix <- as.matrix(rgb_layers) / 255 # Normalisation for sRGB
        hsv_result <- t(rgb2hsv(t(rgb_matrix)))[, 2:3, drop = FALSE]
        lab_result <- convertColor(rgb_matrix, from = "sRGB", to = "Lab")[, 1:2, drop = FALSE]

        SV_Raster <- c(rast(rgb_layers[[1]]), rast(rgb_layers[[1]]))
        values(SV_Raster) <- hsv_result
        names(SV_Raster) <- c("Saturation", "Value")

        LA_Raster <- c(rast(rgb_layers[[1]]), rast(rgb_layers[[1]]))
        values(LA_Raster) <- lab_result
        names(LA_Raster) <- c("L", "A")

        # Keep NA zones
        SV_Raster[SV_Raster == 0] <- NA
        LA_Raster[LA_Raster == 0] <- NA

        # Collect HSV and LAS data
        plot_area <- c(plot_area, SV_Raster, LA_Raster)

        # Clean
        rm(SV_Raster, LA_Raster, rgb_layers, rgb_matrix, hsv_result, lab_result)
        gc()

        print(paste0("HSV/LAS Done"))

        #### Neighboring indices
        if ("NIR" %in% names(plot_area)) {
            colmodel <- c(
                "BI_circ_sd_mean_ratio", "ExR_q05_circ", "Rre_circ_sd_mean_ratio", "ExB_sd_circ", "Saturation_circ_sd_mean_ratio", "Red_mean_circ",
                "NIR_sd_circ", "ExR_q95_circ", "Value_q05_circ", "ExR_mean_circ", "ExR_mean_t100", "Value_mean_circ", "DTM_q95_t100", "distance_correct",
                "DTM_q05_t10", "glcm_E_variance", "BI_mean_circ", "Rre_sd_circ", "BI_t10_sd_mean_ratio", "DTM_sd_circ", "L_sd_circ", "slope",
                "OSAVI_q95_t10", "Rre_sd_t10", "BI_q95_circ", "mcnab", "Green_c_mean_circ", "DTM_sd_t100", "Red_circ_sd_mean_ratio", "BI_sd_circ", "DTM_mean_circ",
                "DTM_q95_t10", "Distance", "NIR_t100_sd_mean_ratio", "BI_sd_t10", "Rre_mean_t10", "Longitude", "Value_t10_sd_mean_ratio", "NDVI_q95_t10",
                "OSAVI_q95_t100", "MSAVi2_q95_circ", "Rre_q05_circ", "Green_sd_circ", "glcm_E_mean", "L_sd_t10", "EVI2_circ_sd_mean_ratio", "BI_mean_t10",
                "BI_q05_circ", "Latitude", "MCARI1_q95_circ"
            )
            colmodel <- c(colmodel, c(
                "ExR_q05_circ", "ExR_mean_circ", "ExR_q95_circ", "ExB_sd_circ", "moran", "glcm_E_variance", "L_sd_t10", "Value_mean_circ", "DTM_sd_t100", "L_sd_circ", "ExR_mean_t10", "glcm_E_mean", "DTM_q95_t10", "Value_q05_circ", "mcnab", "Red_mean_circ", "DTM_mean_circ", "ExB_sd_t10",
                "DTM_sd_circ", "DTM_t100_sd_mean_ratio", "DTM_q95_t100", "ExR_mean_t100", "distance_correct", "Green_c_sd_circ", "Distance", "Longitude", "Green_sd_circ", "DTM_q05_t10", "slope", "Red_sd_t10", "Red_circ_sd_mean_ratio", "Saturation_circ_sd_mean_ratio", "glcm_B_contrast",
                "BGI_sd_circ", "Value_t10_sd_mean_ratio", "glcm_R_homogeneity", "Green_c_mean_circ", "A_sd_circ", "Red_q05_t100", "GLA_sd_circ", "glcm_V_mean", "Latitude"
            ))
            colmodel <- unique(colmodel) # To be able to apply both models
        } else {
            colmodel <- c(
                "ExR_q05_circ", "ExR_mean_circ", "ExR_q95_circ", "ExB_sd_circ", "moran", "glcm_E_variance", "L_sd_t10", "Value_mean_circ", "DTM_sd_t100", "L_sd_circ", "ExR_mean_t10", "glcm_E_mean", "DTM_q95_t10", "Value_q05_circ", "mcnab", "Red_mean_circ", "DTM_mean_circ", "ExB_sd_t10",
                "DTM_sd_circ", "DTM_t100_sd_mean_ratio", "DTM_q95_t100", "ExR_mean_t100", "distance_correct", "Green_c_sd_circ", "Distance", "Longitude", "Green_sd_circ", "DTM_q05_t10", "slope", "Red_sd_t10", "Red_circ_sd_mean_ratio", "Saturation_circ_sd_mean_ratio", "glcm_B_contrast",
                "BGI_sd_circ", "Value_t10_sd_mean_ratio", "glcm_R_homogeneity", "Green_c_mean_circ", "A_sd_circ", "Red_q05_t100", "GLA_sd_circ", "glcm_V_mean", "Latitude"
            )
        }

        # Raster center to find the cloasest attribute in coastal orientation
        raster_center <- st_sfc(st_point(c(
            x = ext(plot_area)[1] + (ext(plot_area)[2] - ext(plot_area)[1]) / 2,
            y = ext(plot_area)[3] + (ext(plot_area)[4] - ext(plot_area)[3]) / 2
        )), crs = st_crs(plot_area))
        
        raster_center <- st_transform(raster_center, st_crs(Orientation))

        attributes <- nearest_with_threshold(raster_center, Orientation, 1500, "Orientation")
        if (is.null(attributes)) next
        angle_deg <- attributes$coastline_orientation
        remove(raster_center, attributes)
        gc()

        # Create a circular window focal matice
        circular_window <- focalMat(plot_area, radius_m, type = "circle", fillNA = TRUE)
        if (nrow(circular_window) %% 2 == 0) circular_window <- circular_window[-nrow(circular_window), ] # Should not be paire
        if (ncol(circular_window) %% 2 == 0) circular_window <- circular_window[, -ncol(circular_window)]
        circular_window[!is.na(circular_window)] <- 1

        # Oriented transect generate
        transect_10 <- generate_oriented_transect(angle_deg)
        transect_100 <- generate_oriented_transect(angle_deg + 90)
        # Window values are typically 1 or NA to indicate whether a value is used or ignored in computations, respectively.
        transect_10[transect_10 == 0] <- NA
        transect_100[transect_100 == 0] <- NA

        # All statistics to be computer
        stat_list <- list(
            list(name = "mean_circ", win = circular_window, fun = "mean"),
            list(name = "sd_circ", win = circular_window, fun = "sd"),
            list(name = "mean_t10", win = transect_10, fun = "mean"),
            list(name = "sd_t10", win = transect_10, fun = "sd"),
            list(name = "mean_t100", win = transect_100, fun = "mean"),
            list(name = "sd_t100", win = transect_100, fun = "sd") 
        )

        layer_names <- names(plot_area)
        all_stats <- c("mean_circ", "sd_circ", "mean_t10", "sd_t10", "mean_t100", "sd_t100", "q05_circ", "q95_circ", "q05_t10", "q95_t10",            "q05_t100", "q95_t100")
        required_jobs <- expand.grid(layer_name = layer_names, stat_name = all_stats, stringsAsFactors = FALSE)

        # Match each combination against colmodel
        required_jobs <- required_jobs[mapply(function(layer, stat) {
            standard_name <- paste0(layer, "_", stat)
            # Check whether the corresponding ratio is required
            window <- sub("^(mean|sd)_", "", stat)
            ratio_name <- paste0(layer, "_", window, "_sd_mean_ratio")
            # A ratio requires BOTH mean and sd
            ratio_required <- ratio_name %in% colmodel && stat %in% c(paste0("mean_", window), paste0("sd_", window))
            standard_name %in% colmodel || ratio_required
            }, required_jobs$layer_name, required_jobs$stat_name),]

        jobs <- expand.grid(layer_index = 1:nlyr(plot_area), stat_index = seq_along(stat_list), stringsAsFactors = FALSE)
        jobs <- jobs[mapply(function(i, j) {any(required_jobs$layer_name == names(plot_area)[i] & required_jobs$stat_name == stat_list[[j]]$name)}, jobs$layer_index, jobs$stat_index),]

        if (dir.exists(tmp_output_dir)) unlink(tmp_output_dir, recursive = TRUE)
        dir.create(tmp_output_dir, recursive = TRUE, showWarnings = FALSE)

        matrices_dir <- file.path(tmp_output_dir, "matrices_tmp")
        dir.create(matrices_dir, showWarnings = FALSE)

        # Local copy of each spectral layers
        for (i in 1:nlyr(plot_area)) saveRDS(as.matrix(plot_area[[i]], wide = TRUE), file.path(matrices_dir, paste0("layer_", i, ".rds")))
        gc()

        local_matrices_dir <- as.character(matrices_dir)
        local_tmp_output_dir <- as.character(tmp_output_dir)
        local_layer_names <- names(plot_area)
        local_ref_ext <- ext(plot_area)
        local_ref_crs <- crs(plot_area)

        jobs_todo <- jobs
        cat("Jobs:", nrow(jobs_todo), "\n")

        # Parallel work
        results <- mclapply(1:nrow(jobs_todo), function(k) {
            library(terra)
            terraOptions(threads = 1)

            i <- jobs_todo$layer_index[k]
            j <- jobs_todo$stat_index[k]
            stat <- stat_list[[j]]

            tryCatch(
                {
                    m <- readRDS(file.path(local_matrices_dir, paste0("layer_", i, ".rds")))
                    lyr <- rast(m)
                    ext(lyr) <- local_ref_ext
                    crs(lyr) <- local_ref_crs

                    res <- focal(lyr, w = stat$win, fun = stat$fun, na.rm = TRUE, na.policy = "omit")
                    writeRaster(res, file.path(local_tmp_output_dir, paste0(local_layer_names[i], "_", stat$name, ".tif")), overwrite = TRUE)
                },
                error = function(e) {
                    message("Error job ", k, " : ", e$message)
                }
            )

            gc()
            paste("Job", k, "-", local_layer_names[i], stat$name, "done")
        }, mc.cores = n_cores)

        cat(unlist(results), sep = "\n")

        quant_jobs <- list(
            list(name = "q95_circ",  kernel = circular_window, quantile = 0.95),
            list(name = "q05_circ",  kernel = circular_window, quantile = 0.05),
            list(name = "q05_t10",   kernel = transect_10,     quantile = 0.05),
            list(name = "q95_t10",   kernel = transect_10,     quantile = 0.95),
            list(name = "q95_t100",  kernel = transect_100,    quantile = 0.95),
            list(name = "q05_t100",  kernel = transect_100,    quantile = 0.05)
        )
        
        jobs <- expand.grid(layer_index = 1:nlyr(plot_area), stat_index = seq_along(quant_jobs), stringsAsFactors = FALSE)
        jobs <- jobs[mapply(function(i, j) {any(required_jobs$layer_name == names(plot_area)[i] & required_jobs$stat_name == quant_jobs[[j]]$name)}, jobs$layer_index, jobs$stat_index),]

        remove(all_stats, required_jobs, layer_names)

        jobs_todo <- jobs
        
        results <- mclapply(seq_len(nrow(jobs_todo)), function(k) {
            library(terra)   # focal_quantile_cpp est hérité du processus parent (fork)
            terraOptions(threads = 1)

            i   <- jobs_todo$layer_index[k]
            j   <- jobs_todo$stat_index[k]
            job <- quant_jobs[[j]]
        
            tryCatch(
                {
                    m <- readRDS(file.path(local_matrices_dir, paste0("layer_", i, ".rds")))
                    kernel <- job$kernel
                    vals <- focal_quantile_cpp(m, kernel, nrow(m), ncol(m), nrow(kernel), job$quantile)
                    lyr <- terra::rast(m)
                    terra::ext(lyr) <- local_ref_ext
                    terra::crs(lyr) <- local_ref_crs
                    terra::values(lyr) <- vals
        
                    terra::writeRaster(lyr, file.path(local_tmp_output_dir, paste0(local_layer_names[i], "_", job$name, ".tif")), overwrite = TRUE)
                },
                error = function(e) {
                    message("Error job", k, " (", local_layer_names[i], "_", job$name, ") : ", e$message)
                }
            )

            gc()
            paste("Job", k, "-", local_layer_names[i], job$name, "done")
        }, mc.cores = n_cores)
        
        cat(unlist(results), sep = "\n")

        # For each layer, compute ratio sd/mean
        for (layer_index in 1:nlyr(plot_area)) {
            lyr_name <- names(plot_area)[layer_index]
            for (window in c("circ", "t10", "t100")) {
                # Check whether this ratio is required by the model
                ratio_name <- paste0(lyr_name, "_", window, "_sd_mean_ratio")
                if (!ratio_name %in% colmodel) next
                # Load required SD and mean rasters
                sd_file <- file.path(tmp_output_dir, paste0(lyr_name, "_sd_", window, ".tif"))
                mean_file <- file.path(tmp_output_dir, paste0(lyr_name, "_mean_", window, ".tif"))
                sd_lyr <- rast(sd_file)
                mean_lyr <- rast(mean_file)
                calculate_sd_mean_ratio(sd_lyr, mean_lyr, lyr_name, window)
                rm(sd_lyr, mean_lyr)
            }
            gc()
            cat("Layer", layer_index, "done\n")
        }
        remove(circular_window, transect_10, transect_100, lyr_name, results)
        gc()
        cat("Neighbor layers computed\n")

        # List of tempory files
        TEMP <- list.files(tmp_output_dir, pattern = "\\.tif$", full.names = TRUE)

        indice_neigh <- tools::file_path_sans_ext(basename(TEMP))
        indice_neigh_compt <- rast(TEMP)
        names(indice_neigh_compt) <- indice_neigh

        # adding it to the raster
        plot_area <- c(plot_area, indice_neigh_compt)
        remove(indice_neigh, TEMP, indice_neigh_compt)
        gc()

        #### GLCM /!\ on 13 px wide 2.5 m wide windows instead of 5 m (computation time)
        # Same process for all GLCM jobs
        glcm_jobs <- list(
            list(layer = "Green_c", stats = "mean", names = "glcm_V_mean", na_val = -9999),
            list(layer = "DTM", stats = c("mean", "variance"), names = c("glcm_E_mean", "glcm_E_variance"), na_val = -9999),
            list(layer = "Blue", stats = "contrast", names = "glcm_B_contrast", na_val = -9999),
            list(layer = "Red", stats = "homogeneity", names = "glcm_R_homogeneity", na_val = -9999)
        )

        job_matrices <- lapply(glcm_jobs, function(job) {
            as.matrix(plot_area[[job$layer]], wide = TRUE)
            })

        cl <- makeCluster(length(glcm_jobs))
        clusterExport(cl, c("glcm_jobs", "job_matrices", "radius_cell"))
        clusterEvalQ(cl, {
            library(glcm)
            library(raster)
            library(terra)
        })

        glcm_results <- parLapply(cl, seq_along(glcm_jobs), function(k) {
            job <- glcm_jobs[[k]]
            r <- raster(job_matrices[[k]])
            result <- glcm(r, window = c(radius_cell + 1, radius_cell + 1), shift = list(c(0, 1), c(1, 1), c(1, 0), c(1, -1)), statistics = job$stats, na_opt = "center", na_val = job$na_val)
            out <- as.list(brick(result))
            lapply(out, as.matrix)
        })
        stopCluster(cl)

        ref_ext <- ext(plot_area)
        ref_crs <- crs(plot_area)

        for (k in seq_along(glcm_jobs)) {
            job <- glcm_jobs[[k]]

            layers <- lapply(glcm_results[[k]], function(m) {
                r <- terra::rast(m)
                ext(r) <- ref_ext
                crs(r) <- ref_crs
                r[r == -9999] <- NA
                r
            })

            result_rast <- do.call(c, layers)
            names(result_rast) <- job$names
            plot_area <- c(plot_area, result_rast)
        }

        remove(jobs, glcm_jobs, jobs_todo, job_matrices, result_rast, glcm_results, cl)
        remove(i, job, k, layer_index, layers, local_layer_names, local_matrices_dir, local_ref_crs, local_ref_ext, local_tmp_output_dir, matrices_dir, quant_jobs, ref_crs, ref_ext, stat_list, angle_deg)

        gc()

        #### Coastline distance
        grid <- rast(plot_area[[1]]) # Empty grid

        marge <- 3000 # 3 km margin
        plot_area_extent <- project(as.polygons(ext(grid), crs = crs(grid)), expected_crs)
    
        ext_coastline <- extend(ext(plot_area_extent), marge)
        coastline <- project(coast, crs(expected_crs))
        coast_cropped <- crop(coastline, ext_coastline)

        if (nrow(coast_cropped) == 0) {
            warning("No coastline at less than ", marge, " m : Distance = NA")
            distance_coast <- grid
            values(distance_coast) <- NA_real_
        } else {
            values(grid) <- 1
            distance_coast <- round(distance(grid, coast_cropped), 2)
        }
        names(distance_coast) <- "Distance"

        plot_area <- c(plot_area, distance_coast)
        remove(distance_coast, ext_coastline, plot_area_extent, coast_cropped, marge, grid, coastline)
        gc()

        #### Relative distance from the sea
        # Collect plot center, transform in the crs and find nearest feature
        raster_center <- st_sfc(st_point(c(
            x = ext(plot_area)[1] + (ext(plot_area)[2] - ext(plot_area)[1]) / 2,
            y = ext(plot_area)[3] + (ext(plot_area)[4] - ext(plot_area)[3]) / 2
        )), crs = st_crs(plot_area)) 
        raster_center <- st_transform(raster_center, st_crs(Geophysical))
        
        attributes <- nearest_with_threshold(raster_center, Geophysical, 1500, "Geophysical")
        if (is.null(attributes)) next  
        Wideness <- attributes$tr_zone_wi

        plot_area$distance_correct <- plot_area$Distance / Wideness
        remove(raster_center, attributes, Wideness)

        #### Elevation indices
        Elevation <- plot_area$DTM
        names(Elevation[[1]]) <- "DTM"

        #### Slope
        rayon_px <- round(radius_m / res(Elevation[[1]])[1]) # = 13
        if (rayon_px %% 2 == 0) rayon_px <- rayon_px + 1
        win <- 2 * rayon_px + 1 # = 27

        # Smooth DTM around 2.5 m before computation 
        elev_smooth <- focal(Elevation[[1]], w = matrix(1, win, win), fun = "mean", na.rm = TRUE)
        terrain_smooth <- terra::terrain(elev_smooth, v = c("slope"), neighbors = 8)
        Elevation <- c(Elevation, terrain_smooth)

        remove(terrain_smooth, elev_smooth, win, rayon_px)
        gc()

        #### RichDem  /!\ 3 x 3 px without smooth / shoud be smooth
        x4 <- spatialEco::curvature(plot_area$DTM, type = "mcnab")
        names(x4) <- "mcnab"
        Elevation <- c(Elevation, x4)

        remove(x4)
        cat("RichDem Done")

        #### MORANs
        radius_px <- round(radius_m / res(Elevation)[1]) * 2
        if (radius_px == 0) radius_px <- 2
        if (radius_px %% 2 == 0) radius_px <- radius_px + 1 # Not paire dimension for the terra::autocor matrice 

        w <- matrix(1, nrow = radius_px, ncol = radius_px) # Create matrice with 1
        center <- ceiling(radius_px / 2) # Delete pixel center (auto- auto-correlation)
        w[center, center] <- 0

        moran <- terra::autocor(Elevation[[1]], w = w, method = "moran", global = F)
        names(moran) <- "moran"

        Elevation <- c(Elevation, moran)
        remove(moran, w, center, radius_px)
        gc()

        #### Compilation
        Elevation$DTM <- NULL # Already in plot_area

        plot_area <- c(plot_area, Elevation)
        plot_area$Longitude <- init(plot_area, "x")
        plot_area$Latitude <- init(plot_area, "y")

        #### Selected indices for RF : avoiding keeping too much indices not used
        print(setdiff(colmodel, names(plot_area))) # Check for missing column
        plot_area <- plot_area[[colmodel]]

        writeRaster(plot_area, file.path(paste0(tools::file_path_sans_ext(path_file), "_indice.tif")), overwrite = TRUE, gdal = c("COMPRESS=DEFLATE", "TILED=YES", "BIGTIFF=YES"))
        unlink(tmp_output_dir, recursive = TRUE)
        remove(plot_area, colmodel, Elevation)
    }
}
remove(file, focal_quantile_cpp, generate_oriented_transect, calculate_sd_mean_ratio, nearest_with_threshold, path_file, tmp_output_dir, tif_files, radius_cell, radius_m, transect_length, transect_width, Geophysical, Orientation, coast)

# Step 3 : model application  ============================================================
# Import file with computed indices
tif_files <- list.files(folder, pattern = "^raster_combined_.*\\_indice.tif$", full.names = TRUE, recursive = FALSE)

predict_and_export <- function(raster, model, folder, suffix) {
    # 
    names(raster) <- gsub("Red", "Rouge", names(raster))
    names(raster) <- gsub("Green_c", "Vert", names(raster))
    names(raster) <- gsub("Blue", "Bleu", names(raster))

    pred <- terra::predict(raster, model, type = "response", na.rm = TRUE) # Prediction

    class_max <- which.max(pred) # Predicted class (max probability)
    names(class_max) <- "class_max"
    
    prob_max <- terra::app(pred, max) # Collecting probabilities
    names(prob_max) <- "prob_max"

    # Decision rules
    decision_RF <- terra::classify(prob_max, rcl = matrix(c(-Inf, 0.3, 3,  # uncertain
            0.3, 0.7, 2,   # accepted_low_conf
            0.7, Inf, 1    # accepted
        ), ncol = 3, byrow = TRUE))

    names(decision_RF) <- "decision_code_RF"
    decision_RF <- as.factor(decision_RF)
    levels(decision_RF) <- data.frame(value = c(1, 2, 3), decision_RF = c("accepted", "accepted_low_conf", "uncertain"))

    # Final class, removing uncertainty
    final_class_RF <- terra::ifel(decision_RF == 3, NA, class_max)
    names(final_class_RF) <- "final_class_RF"

    combined_num <- c(pred, prob_max)
    names(combined_num) <- c("White.dune", "Water", "Embryonic.dune", "Grey.dune", "Other", "Sandy.beach", "Shrub/tree", "Proba_max")
    combined_class <- c(class_max, decision_RF, final_class_RF)

    writeRaster(combined_num, file.path(folder, paste0(suffix, "_Resultat_prediction_proba.tif")), overwrite = TRUE, gdal = c("COMPRESS=DEFLATE"))
    writeRaster(combined_class, file.path(folder, paste0(suffix, "_Resultat_prediction_class.tif")), overwrite = TRUE, gdal = c("COMPRESS=DEFLATE"))
    gc()
}

for (i in seq_along(tif_files)) {
    raster_combined <- terra::rast(tif_files[i])
    raster_name <- tools::file_path_sans_ext(basename(tif_files[i]))

    predict_and_export(raster = raster_combined, model = model_rf, folder = folder, suffix = raster_name)

    # NIR RF prediction only if NIR bands are available
    if (terra::nlyr(raster_combined) > 42) predict_and_export(raster = raster_combined, model = model_rfNIR, folder = folder, suffix = paste0(raster_name, "_NIR"))

    rm(raster_combined)
    gc()
}
remove(i, predict_and_export)

# Step 4 : Visualisation  ============================================================
pred_file <- list.files(folder, pattern = "prediction_class\\.tif$", full.names = TRUE, recursive = FALSE)
proba_file <- list.files(folder, pattern = "prediction_proba\\.tif", full.names = TRUE, recursive = FALSE)

for (prediction in pred_file) {
    site_data <- rast(prediction)
    raster_name <- tools::file_path_sans_ext(basename(sources(site_data)))

    threshold <- 0.30
    n_alpha <- 2

    palette_custom <- c("White dune" = "#ffffbf", "Water" = "#01665e", "Embryonic dune" = "#d8b365", "Grey dune" = "#558b54", "Other" = "#fea500", "Sandy beach" = "#5ab4ac", "Shrub/tree" = "#8c510a")
    habitats <- c("White dune", "Water", "Embryonic dune", "Grey dune", "Other", "Sandy beach", "Shrub/tree")

    site_data$class_raster <- site_data[[1]]
    levels(site_data$class_raster) <- data.frame(value = 1:7, habitat = habitats)

    proba_file <- file.path(folder, sub("prediction_class", "prediction_proba", raster_name[1]))
    if (!file.exists(paste0(proba_file, ".tif"))) stop("Fichier de probabilité introuvable : ", proba_file)
    proba <- rast(paste0(proba_file, ".tif"))[["Proba_max"]]


    lut <- "#FFFFFF"
    for (col in palette_custom) {
        rgb_col <- col2rgb(col)
        for (a in seq(0.60, 1, length.out = n_alpha)) {
            rgb_new <- round(rgb_col * a + 255 * (1 - a))
            lut <- c(lut, rgb(rgb_new[1], rgb_new[2], rgb_new[3], maxColorValue = 255))
        }
    }
    remove(col, rgb_col, rgb_new, a, palette_custom)

    alpha <- round(clamp((proba - threshold) / (0.70 - threshold), 0, 1) * (n_alpha - 1))
    ind <- (site_data$class_raster - 1) * n_alpha + alpha + 2
    ind[proba < threshold] <- 1
    coltab(ind) <- data.frame(value = 1:length(lut), col = lut)

    # Export
    png(filename = file.path(folder, paste0(raster_name, "_modelvisualisation.png")), width = 3000, height = 3000, res = 300, bg = "white")
    plot(ind, main = raster_name, legend = FALSE, axes = TRUE, box = FALSE)
    dev.off()
}
remove(ind, alpha, proba, lut, prediction, threshold, proba_file, raster_name, n_alpha, habitats, pred_file, tif_files, site_data)
