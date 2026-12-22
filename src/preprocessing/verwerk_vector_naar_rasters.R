# ==============================================================================
# src/preprocessing/verwerk_vector_naar_rasters.R
# Centraal stuurscript voor standaard vector -> 10m MasterGrid verastering
# Roept rasterize_layer() aan uit src/preprocessing/rasterize_naar_mastergrid.R
# ==============================================================================

library(here)
library(terra)

source(here("src", "preprocessing", "rasterize_naar_mastergrid.R"))

f_master   <- here("data", "input", "Raster_Vlaanderen", "Vlaanderen_MasterGrid_10m.tif")
dir_vec    <- here("data", "input", "Vector_Bronnen")
dir_rast   <- here("data", "input", "Raster_Vlaanderen")

OVERWRITE  <- FALSE  # Zet op TRUE om bestaande .tif-bestanden opnieuw te genereren

# Overzicht van standaard vector -> raster omzettingen
# Let op: Waterlopen (fracties) en Groenkaart (1m + fracties) hebben hun eigen script.
taken <- list(
  list(
    naam   = "GRB Wegverbinding (LBLMORF)",
    f_in   = file.path(dir_vec, "GRB_Wegverbinding.shp"),
    f_out  = file.path(dir_rast, "vlaanderen_wegverbinding_10m.tif"),
    field  = "LBLMORF",
    nodata = 0,
    rat    = TRUE
  ),
  list(
    naam   = "GRB Watergang (binair)",
    f_in   = file.path(dir_vec, "GRB_Watergang.shp"),
    f_out  = file.path(dir_rast, "vlaanderen_grb_water_10m.tif"),
    field  = NULL,
    nodata = 0,
    rat    = FALSE
  ),
  list(
    naam   = "Overstromingsgevaar 2017 (OVSTRGV)",
    f_in   = file.path(dir_vec, "Overstromingsgevaar2017.shp"),
    f_out  = file.path(dir_rast, "vlaanderen_ovstrg_10m.tif"),
    field  = "OVSTRGV",
    nodata = 0,
    rat    = FALSE
  ),
  list(
    naam   = "Huet-viszonering 2009 (HUET)",
    f_in   = file.path(dir_vec, "VHA617_wlasvl_huet_jan2009.shp"),
    f_out  = file.path(dir_rast, "vlaanderen_huetzon_10m.tif"),
    field  = "HUET",
    nodata = 0,
    rat    = TRUE
  ),
  list(
    naam   = "Ecodistricten INBO",
    f_in   = file.path(dir_vec, "hb_ecodis_inbo.shp"),
    f_out  = file.path(dir_rast, "ecodistrict.tif"),
    field  = NULL,
    nodata = 0,
    rat    = FALSE
  ),
  list(
    naam   = "DOV Bodemtype (codeid - o.a. Platte schijfhoren)",
    f_in   = file.path(dir_vec, "Bodemtype.shp"),
    f_out  = file.path(dir_rast, "vlaanderen_bodem_bodemtype_10m.tif"),
    field  = "codeid",
    nodata = 0,
    rat    = FALSE
  )
)

for (t in taken) {
  if (!file.exists(t$f_in)) {
    message("⏭️ Bronbestand ontbreekt, overgeslagen: ", t$f_in)
    next
  }
  if (file.exists(t$f_out) && !OVERWRITE) {
    message("⏭️ Bestaat al (OVERWRITE = FALSE): ", basename(t$f_out))
    next
  }
  message("\n--- Verwerken: ", t$naam, " ---")
  rasterize_layer(
    f_in      = t$f_in,
    f_out     = t$f_out,
    f_master  = f_master,
    field     = t$field,
    nodata    = t$nodata,
    write_rat = t$rat
  )
}
