# This is the R script that run_chess_scape.py uses to run the underlying R model.
# N.b. on the ncdf4 axis-order: <input_nc> declares (n_valid, time), but ncvar_get
# reverses dimension order and returns (time, n_valid).

# To avoid some standard warnings
suppressMessages({
  library(ncdf4)
  library(geosphere)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop(paste0("Usage: Rscript drivers/wheat_driver_scape.R <input_nc> <output_nc> [options...]\n",
              "  Options (any order, all optional):\n",
              "    noco2         run with FCO2 = FALSE (CO2 fertilisation of RUE switched off)\n",
              "    harvest=<N>   override HarvestJday (default 243 = 31 Aug); e.g. harvest=258"))
}
INPUT_NC  <- args[1]
OUTPUT_NC <- args[2]
OPTS <- if (length(args) > 2) args[3:length(args)] else character(0)

FCO2_ON <- TRUE
HARVEST_JDAY <- 243

for (opt in OPTS) {
  if (identical(opt, "noco2")) {
    FCO2_ON <- FALSE
  } else if (grepl("^harvest=", opt)) {
    HARVEST_JDAY <- as.integer(sub("^harvest=", "", opt))
    if (is.na(HARVEST_JDAY) || HARVEST_JDAY < 200 || HARVEST_JDAY > 300) {
      stop(sprintf("harvest=%s is not a plausible harvest Julian day (expected 200-300).",
                   sub("^harvest=", "", opt)))
    }
  } else {
    stop(sprintf("Unrecognised option '%s' — expected 'noco2' or 'harvest=<N>'.", opt))
  }
}

VALID_CELLS_NC <- "data/derived/wheat_valid_cells_chess_scape_1km.nc"
ALBEDO_NC      <- "data/derived/albedo_monthly_scotland_1km.nc"

source("model/cropnet_wheat_model.R")

# Read arrays from <input_nc> files 
nc_in <- ncdf4::nc_open(INPUT_NC)

read_compact_2d <- function(nc, name) {
  arr <- ncdf4::ncvar_get(nc, name)
  t(arr)
}

tas_2d    <- read_compact_2d(nc_in, "tas")
tasmin_2d <- read_compact_2d(nc_in, "tasmin")
tasmax_2d <- read_compact_2d(nc_in, "tasmax")
prec_2d   <- read_compact_2d(nc_in, "prec")
sw_2d     <- read_compact_2d(nc_in, "net_sw")

lats_vec <- ncdf4::ncvar_get(nc_in, "lats")
awc_vec  <- ncdf4::ncvar_get(nc_in, "awc")
dates    <- ncdf4::ncvar_get(nc_in, "dates")
cconc    <- as.numeric(ncdf4::ncvar_get(nc_in, "cconc"))

n_valid_att  <- ncdf4::ncatt_get(nc_in, 0, "n_valid")$value

ncdf4::nc_close(nc_in)

N_valid <- dim(tas_2d)[1]
Tn      <- dim(tas_2d)[2]
stopifnot(
  N_valid == n_valid_att,
  Tn == 360,                     
  length(dates) == Tn,
  dim(tasmin_2d)[1] == N_valid, dim(tasmin_2d)[2] == Tn,
  dim(tasmax_2d)[1] == N_valid, dim(tasmax_2d)[2] == Tn,
  dim(prec_2d)[1]   == N_valid, dim(prec_2d)[2]   == Tn,
  dim(sw_2d)[1]     == N_valid, dim(sw_2d)[2]     == Tn,
  length(lats_vec)  == N_valid,
  length(awc_vec)   == N_valid
)

# I have to reshape the data here to a  fake-2D grid b/c this is what the CropNET model expects
to_compact_3d <- function(mat_2d) array(mat_2d, dim = c(N_valid, 1, Tn))
tmean_c  <- to_compact_3d(tas_2d)
tmin_c   <- to_compact_3d(tasmin_2d)
tmax_c   <- to_compact_3d(tasmax_2d)
prec_c   <- to_compact_3d(prec_2d)
solar_c  <- to_compact_3d(sw_2d)
awc_c    <- array(awc_vec, dim = c(N_valid, 1, Tn))
lats_mat <- matrix(lats_vec, nrow = N_valid, ncol = 1)

X_compact <- 1:N_valid
Y_compact <- 1

#tasmin > tasmax inversions are removed to prevent issues that were originally thrown up when running with CHESS-SCAPE data.
n_tmin_tmax_clipped <- sum(tmin_c > tmax_c, na.rm = TRUE)
if (n_tmin_tmax_clipped > 0) {
  clip_idx <- which(tmin_c > tmax_c)
  tmax_c[clip_idx] <- tmin_c[clip_idx]
}

#Some simple checks on climate data to avoid gross errors before calling GAI() from CropNET model
stopifnot(
  max(tmean_c, na.rm = TRUE) < 60,
  min(tmean_c, na.rm = TRUE) > -60,
  max(solar_c, na.rm = TRUE) < 500
)

# Call GAI() then wheat_yield()
# N.b. in the original CropNET model "chess_and_haduk" multiplies precip by 86400
# so "ukcp18" is current version re units.
DATASETNAME <- "ukcp18"

# Call of GAI() function from the CropNET model.
gai_result <- GAI(
  tmean = tmean_c, tmax = tmax_c, tmin = tmin_c,
  prec = prec_c, solarrad = solar_c,
  X = X_compact, Y = Y_compact, T = dates, lats = lats_mat,
  datasetname = DATASETNAME, HarvestJday = HARVEST_JDAY
)

# Set growing-year assertions on GAI()'s Jarray
Jarray1 <- gai_result$Jarray[1, 1, ]
stopifnot(
  length(Jarray1) == 360,
  Jarray1[1] == 274,     # sowing = 1 Oct
  Jarray1[360] == 273    # last day = 30 Sep
)

# Now call wheat_yield() function from the CropNET model.
yield_result <- wheat_yield(
  GAI = gai_result$GAI, tmean = tmean_c, tmin = tmin_c, tmax = tmax_c,
  prec = prec_c, solarrad = solar_c, AWC = awc_c,
  Jarray = gai_result$Jarray, Cday = gai_result$Cday,
  GSS = gai_result$GSS, HarvestJday = gai_result$HarvestJday,
  CDD = gai_result$CDD, TT = gai_result$TT,
  X = X_compact, Y = Y_compact,
  cconc = cconc, FCO2 = FCO2_ON
)

# Extract the yield output variables & compact to 1D vector for NetCDF output file.
YIELD_VARS <- c("finalyield", "WUyield", "WLyield", "WUHLyield", "WLHLyield")
compact_vals <- lapply(YIELD_VARS, function(v) {
  x <- as.vector(yield_result[[v]])
  stopifnot(length(x) == N_valid)
  x
})
names(compact_vals) <- YIELD_VARS

# harvestCDD - max cumulative thermal time before the harvest cutoff, which GAI() computes internally but discards. 
# Saved so any threshold can be applied afterwards without rerunning.
CDD_arr <- gai_result$CDD
Jarray_full <- gai_result$Jarray
Cday_arr <- gai_result$Cday
HarvestJday <- gai_result$HarvestJday
harvestCDD <- CDD_arr
harvestCDD[Jarray_full > HarvestJday & Cday_arr > 100] <- NA
harvestCDD_max <- apply(harvestCDD, 1:2, max, na.rm = TRUE) 
harvestCDD_vec <- as.vector(harvestCDD_max)
n_neginf <- sum(is.infinite(harvestCDD_vec) & harvestCDD_vec < 0)
if (n_neginf > 0) {
  harvestCDD_vec[is.infinite(harvestCDD_vec) & harvestCDD_vec < 0] <- NA_real_
}

compact_vals[["harvestCDD"]] <- harvestCDD_vec

ALL_OUTPUT_VARS <- c(YIELD_VARS, "harvestCDD")

#Return all five fields to full grid
nc_vc <- ncdf4::nc_open(VALID_CELLS_NC)
easting   <- ncdf4::ncvar_get(nc_vc, "easting")
northing  <- ncdf4::ncvar_get(nc_vc, "northing")
row_index <- ncdf4::ncvar_get(nc_vc, "row_index")
col_index <- ncdf4::ncvar_get(nc_vc, "col_index")
ncdf4::nc_close(nc_vc)

n_northing <- length(northing)
n_easting  <- length(easting)
stopifnot(length(row_index) == N_valid, length(col_index) == N_valid)

to_grid <- function(compact) {
  g <- matrix(NA_real_, nrow = n_northing, ncol = n_easting)
  g[cbind(row_index + 1L, col_index + 1L)] <- compact
  g
}
grids <- lapply(compact_vals, to_grid)
names(grids) <- ALL_OUTPUT_VARS

#Write the output NetCDF
dir.create(dirname(OUTPUT_NC), showWarnings = FALSE, recursive = TRUE)

dim_easting  <- ncdf4::ncdim_def("easting", "meter", easting)
dim_northing <- ncdf4::ncdim_def("northing", "meter", northing)
VAR_UNITS <- c(
  finalyield = "t/ha", WUyield = "t/ha", WLyield = "t/ha",
  WUHLyield = "t/ha", WLHLyield = "t/ha", harvestCDD = "degree days"
)
var_defs <- lapply(ALL_OUTPUT_VARS, function(v) {
  ncdf4::ncvar_def(v, VAR_UNITS[[v]], list(dim_easting, dim_northing), missval = NA)
})
names(var_defs) <- ALL_OUTPUT_VARS

nc_out <- ncdf4::nc_create(OUTPUT_NC, unname(var_defs))
for (v in ALL_OUTPUT_VARS) {
  ncdf4::ncvar_put(nc_out, var_defs[[v]], t(grids[[v]]))
}

ncdf4::nc_close(nc_out)
