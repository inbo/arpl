# ==============================================================================
# Bron: https://download.vlaanderen.be/product/11073-groenkaart-vlaanderen-2024
# Doel: 1) 42 kaartbladen (1x1 m) samenvoegen tot één gecomprimeerde GeoTIFF
#       2) Optioneel: 5-bands 10x10 m fractieraster berekenen op MasterGrid
# ==============================================================================

library(terra)
library(sf)
library(here)

# --- PADEN INSTELLEN ---
# Pas dir_tegels aan naar de map waar de 42 uitgepakte .tif kaartbladen staan:
dir_tegels     <- here::here("data", "input", "ASCI Files", "Groenkaart_2024", "GeoTIFF")
f_master       <- here::here("data", "input", "Raster_Vlaanderen", "Vlaanderen_MasterGrid_10m.tif")

f_out_1m       <- here::here("data", "input", "Raster_Vlaanderen", "Groenkaart_2024_1m.tif")
f_out_5bands   <- here::here("data", "input", "Raster_Vlaanderen", "Groenkaart_2024_Fracties_5Bands_10m.tif")

MAKEN_5BANDS   <- TRUE  # Zet op FALSE als je enkel het 1x1m mozaïek nodig hebt

# --- STAP 1: 42 KAARTBLADEN SAMENVOEGEN VIA VIRTUEEL RASTER (VRT) ---
tegels <- list.files(dir_tegels, pattern = "\\.tif$", full.names = TRUE, recursive = TRUE)
stopifnot("Geen .tif kaartbladen gevonden in dir_tegels!" = length(tegels) > 0)
message(sprintf("Gevonden kaartbladen: %d", length(tegels)))

# Controleer op 1 kaartblad snel de unieke waarden (verwacht: 1, 2, 3, 4 en NA/0/255)
message("Unieke waarden in eerste kaartblad controleren...")
print(terra::unique(terra::rast(tegels[1])))

f_vrt <- tempfile(fileext = ".vrt")
terra::vrt(tegels, filename = f_vrt, overwrite = TRUE)

message("Schrijven van samengevoegd 1x1m raster (Groenkaart_2024_1m.tif) via GDAL...")
sf::gdal_utils(
  util        = "translate",
  source      = f_vrt,
  destination = f_out_1m,
  options     = c(
    "-of", "GTiff",
    "-ot", "Byte",
    "-a_srs", "EPSG:31370",
    "-co", "COMPRESS=LZW",
    "-co", "TILED=YES",
    "-co", "BIGTIFF=YES",
    "-co", "NUM_THREADS=ALL_CPUS"
  )
)
message("✅ 1x1m Groenkaart 2024 opgeslagen: ", f_out_1m)
