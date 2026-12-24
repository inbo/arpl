library(terra)
library(here)

r_ref <- terra::rast(PATHS$ecoregio)
v_pnv <- terra::vect(here("data/input/Vector_Bronnen/Pnveg.shp"))

# Zorg dat PNVCODE numeriek is en rasterize op exact hetzelfde 10m-grid
v_pnv$PNVCODE_NUM <- as.integer(v_pnv$PNVCODE)
f_pnv_tif <- here("data/input/Raster_Vlaanderen/vlaanderen_pnv_10m.tif")

r_pnv_all <- terra::rasterize(v_pnv, r_ref, field = "PNVCODE_NUM",
                              filename = f_pnv_tif, overwrite = TRUE,
                              wopt = list(datatype = "INT1U", gdal = c("COMPRESS=LZW")))
cat("Opgeslagen:", f_pnv_tif, "\n")

# Print even welke PNVCODE bij welke PNV-naam hoort
print(unique(as.data.frame(v_pnv)[, c("PNVCODE", "PNV")])[order(unique(as.data.frame(v_pnv)$PNVCODE)), ])
