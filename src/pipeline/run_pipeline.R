# ==============================================================================
# run_pipeline.R - CENTRALE PIPELINE VOOR ALLE SOORTEN (PRODUCTIEVERSIE)
# ==============================================================================

library(here)

# 0. Stabiele temp-directory voor terra opzetten
dir_terra_tmp <- file.path(here::here("data", "cache"), "terra_tmp")
dir.create(dir_terra_tmp, showWarnings = FALSE, recursive = TRUE)

terra::terraOptions(
  tempdir = dir_terra_tmp,
  memfrac = 0.5,
  todisk  = TRUE,
  verbose = FALSE
)

# ------------------------------------------------------------------------------
# 1. Modules inladen
# ------------------------------------------------------------------------------
source(here::here("src", "pipeline", "00_global_setup.R"))
source(here::here("src", "preprocessing", "bouw_scenario_parquet.R"))

# ==============================================================================
# SUBSET TEST SCHAKELAAR VOOR SNELLE RUNS (SHAPEFILE, EXTENT OF XY-COÖRDINAAT)
# ==============================================================================
prepareer_test_grid <- function(master_grid_full, studiegebied_input, buffer_m = 2000) {
  message(sprintf("🔍 [TESTMODE] MasterGrid bijsnijden tot testgebied (buffer: %d m)...", as.integer(buffer_m)))
  
  if (inherits(studiegebied_input, "SpatExtent")) {
    e_sub <- terra::extend(studiegebied_input, buffer_m)
    
  } else if (is.numeric(studiegebied_input) && length(studiegebied_input) == 2) {
    # XY-coördinaten c(x, y): detecteer automatisch WGS84 (lon/lat) vs Lambert 72 (EPSG:31370)
    x_val <- studiegebied_input[1]
    y_val <- studiegebied_input[2]
    is_wgs84 <- (abs(x_val) <= 180 && abs(y_val) <= 90)
    bron_crs <- if (is_wgs84) "EPSG:4326" else "EPSG:31370"
    
    message(sprintf("   -> XY-punt gedetecteerd (%.5f, %.5f) in %s...", x_val, y_val, bron_crs))
    pt <- terra::vect(cbind(x_val, y_val), type = "points", crs = bron_crs)
    pt_proj <- terra::project(pt, terra::crs(master_grid_full))
    
    # Gebruik minstens 5.000 m straal als buffer_m 0 zou zijn voor een los punt
    straal <- if (buffer_m > 0) buffer_m else 5000
    e_sub <- terra::ext(terra::buffer(pt_proj, width = straal))
    
  } else if (is.character(studiegebied_input) && file.exists(studiegebied_input)) {
    v_sub <- terra::vect(studiegebied_input)
    v_sub_proj <- terra::project(v_sub, terra::crs(master_grid_full))
    e_sub <- terra::ext(terra::buffer(v_sub_proj, width = buffer_m))
    
  } else if (inherits(studiegebied_input, "SpatVector")) {
    v_sub_proj <- terra::project(studiegebied_input, terra::crs(master_grid_full))
    e_sub <- terra::ext(terra::buffer(v_sub_proj, width = buffer_m))
    
  } else {
    stop("❌ Ongeldige invoer voor testgebied. Gebruik een shapefile-pad, SpatExtent of c(x, y).")
  }
  
  # Begrens de uitsnede altijd tot de maximale randen van Vlaanderen (master_grid_full)
  e_sub <- terra::intersect(e_sub, terra::ext(master_grid_full))
  if (is.null(e_sub)) {
    stop("❌ Het opgegeven testgebied valt volledig buiten het Vlaanderen MasterGrid!")
  }
  
  master_grid_test <- terra::crop(master_grid_full, e_sub, snap = "near")
  
  message(sprintf("   -> Testgrid afmetingen: %d kolommen x %d rijen (%.2f ha)", 
                  terra::ncol(master_grid_test), terra::nrow(master_grid_test), 
                  (terra::ncell(master_grid_test) * 0.01)))
  
  return(master_grid_test)
}


# ==============================================================================
# ⚙️ CONFIGURATIE VOOR DEZE RUN (MEERDERE GEBIEDEN / SCENARIO'S / SOORTEN)
# ==============================================================================
FORCE_OVERWRITE <- FALSE

# Standaard soortenlijst (handig om te hergebruiken bij meerdere gebieden)
standaard_soorten <- c("woudaap", "roerdomp", "porseleinhoen", "watersnip")

# Definieer hier je uit te voeren taken als een list:
# - gebied_naam   : mapnaam in data/output/<gebied_naam>/...
# - gebied_pad    : NULL voor heel Vlaanderen, of pad naar shapefile/gpkg
# - buffer_m      : 10000 voor maatwerkgebieden, 0 voor Vlaanderen
# - scenario      : NULL voor standaard Vlaanderen-map, of scenarionaam
# - scenario_gpkg : NULL voor gewone BWK, of pad naar scenario-.gpkg
# - soorten       : character vector met soorten voor deze specifieke run
taken_lijst <- list(
  list(
    gebied_naam   = "Turnhouts_Vennegebied",
    gebied_pad    = here::here("data", "input", "Testgebieden", "Turnhouts_Vennegebied.shp"),
    buffer_m      = 10000,
    scenario      = "r2_ss31fix",
    scenario_gpkg = here::here("data", "input", "Scenario_gpkg", "streefbeelden_incl_allocatie_bosbehoudss_ss31fix_kij_nsb_20260107_r2.gpkg"),
    soorten       = c("gentiaanblauwtje")
  )
)
  
  # Heel Vlaanderen (standaard BWK)
#   list(
#     gebied_naam   = "Vlaanderen",
#     gebied_pad    = NULL,
#     buffer_m      = 0,
#     scenario      = NULL,   # NULL -> rechtstreeks in data/output/Vlaanderen/Rasters_Soorten/
#     scenario_gpkg = NULL,
#     soorten       = c("blauwvleugelsprinkhaan", "bontdikkopje", "eikelmuis", "europeseotter", 
#                       "gevlektewitsnuitlibel", "gewonebronlibel", "gladdeslang", "graspieper", 
#                       "grotemodderkruiper", "grutto", "heivlinder", "ijsvogel", "kuifeend_wv", 
#                       "kwartelkoning", "paapje", "porseleinhoen", "roerdomp", "schavertje", 
#                       "sierlijkewitsnuitlibel", "slijkzegge", "smient_wv", "veldkrekel", 
#                       "vermiljoenkever", "vliegendhert", "watersnip", "wespendief", 
#                       "wintertaling_wv", "wulp", "zadelsprinkhaan", "zomertortel", 
#                       "zompsprinkhaan", "zwartespecht")
#   )
# )
# ==============================================================================

# ------------------------------------------------------------------------------
# 2. Globale databronnen eenmalig inladen
# ------------------------------------------------------------------------------
message("Inladen databronnen...")
PATHS$master_grid_vlaanderen <- PATHS$master_grid
master_grid_full <- terra::rast(PATHS$master_grid)[[1]]

ds_parquet   <- arrow::open_dataset(PATHS$bwk_parquet)
df_bwk_codes <- data.table::fread(PATHS$bwk_codes_csv, data.table = FALSE)
df_params    <- readxl::read_excel(PATHS$params_excel)

# ------------------------------------------------------------------------------
# 3. Taak-loop (Gebieden x Scenario's x Soorten)
# ------------------------------------------------------------------------------
resultaten_overzicht <- list()

for (t_idx in seq_along(taken_lijst)) {
  taak <- taken_lijst[[t_idx]]
  
  geb_naam  <- taak$gebied_naam
  scen_naam <- if (is.null(taak$scenario) || taak$scenario == "") "referentie" else taak$scenario
  
  message(sprintf("\n################################################################"))
  message(sprintf("🚀 TAAK %d/%d | Gebied: %s | Scenario: %s | Soorten: %d",
                  t_idx, length(taken_lijst), geb_naam, scen_naam, length(taak$soorten)))
  message(sprintf("################################################################"))
  
  # A. MasterGrid voorbereiden
  if (!is.null(taak$gebied_pad)) {
    master_grid_sub <- prepareer_test_grid(master_grid_full, taak$gebied_pad, buffer_m = taak$buffer_m)
    dir_cache_taak  <- here::here("data", "cache", geb_naam, scen_naam)
    dir.create(dir_cache_taak, showWarnings = FALSE, recursive = TRUE)
    f_grid_taak     <- file.path(dir_cache_taak, sprintf("master_grid_%s.tif", tolower(geb_naam)))
    master_grid     <- terra::writeRaster(master_grid_sub, f_grid_taak, overwrite = TRUE, datatype = "INT1U")
    rm(master_grid_sub)
  } else {
    master_grid     <- master_grid_full
    dir_cache_taak  <- here::here("data", "cache", "Vlaanderen")
    dir.create(dir_cache_taak, showWarnings = FALSE, recursive = TRUE)
  }
  
  # B. Hoofdmap & scenario instellen (verwerk_soort maakt de submappen aan)
  paths_taak               <- PATHS
  paths_taak$dir_cache     <- dir_cache_taak
  paths_taak$dir_output    <- here::here("data", "output", geb_naam, "Rasters_Soorten")
  paths_taak$scenario_naam <- if (geb_naam == "Vlaanderen" && is.null(taak$scenario)) NULL else scen_naam
  paths_taak$gebied_naam   <- geb_naam
  
  # B2. Scenario-Parquet gebruiken indien scenario_gpkg is opgegeven (met cache!)
  if (!is.null(taak$scenario_gpkg) && file.exists(taak$scenario_gpkg)) {
    f_scen_pq <- file.path(dir_cache_taak, sprintf("bwk_%s_%s.parquet", tolower(geb_naam), tolower(scen_naam)))
    ds_taak   <- bouw_scenario_parquet(
      scen_gpkg       = taak$scenario_gpkg,
      gebied_pad      = taak$gebied_pad,
      master_grid_sub = master_grid,
      buffer_m        = taak$buffer_m,
      out_parquet     = f_scen_pq,
      force_overwrite = FORCE_OVERWRITE
    )
  } else {
    ds_taak <- ds_parquet
  }
  
  # C. Soorten-loop voor deze taak
  for (i in seq_along(taak$soorten)) {
    huidige_soort <- tolower(trimws(taak$soorten[i]))
    taak_key      <- sprintf("%s | %s | %s", geb_naam, scen_naam, huidige_soort)
    
    message(sprintf("\n  [%d/%d] %s", i, length(taak$soorten), taak_key))
    
    status <- tryCatch({
      verwerk_soort(
        soort_naam      = huidige_soort,
        params_soort    = df_params %>% dplyr::filter(tolower(trimws(Soort)) == huidige_soort),
        master_grid     = master_grid,
        ds_parquet      = ds_taak,
        df_bwk_codes    = df_bwk_codes,
        paths           = paths_taak,
        force_overwrite = FORCE_OVERWRITE
      )
      "SUCCESS"
    }, error = function(e) {
      message(paste("  ❌ FOUT bij:", taak_key, "\n  Melding:", e$message))
      return("FAILED")
    })
    
    resultaten_overzicht[[taak_key]] <- status
    gc()
    suppressWarnings(terra::tmpFiles(current = FALSE, orphan = TRUE, old = TRUE, remove = TRUE))
  }
}

message("\n==============================================")
message("🏁 Alle taken voltooid!")
print(table(unlist(resultaten_overzicht)))
