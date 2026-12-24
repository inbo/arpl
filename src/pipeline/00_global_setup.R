# ==============================================================================
# src/pipeline/00_global_setup.R
# Centrale configuratie: packages, terra-geheugenbeheer, PATHS & functie-loader
# ==============================================================================

suppressPackageStartupMessages({
  library(terra)
  library(sf)
  library(arrow)
  library(dplyr)
  library(readr)
  library(readxl)
  library(data.table)
  library(qgisprocess)
  library(here)
  library(conflicted)
})

conflicted::conflicts_prefer(
  dplyr::filter,
  dplyr::select,
  dplyr::first,
  terra::intersect,
  .quiet = TRUE
)

# --- CENTRALE PADEN (ALLE INVOER- EN UITVOERBESTANDEN) ---
PATHS <- list(
  # Werk- en cachemap
  dir_cache        = here::here("data", "cache"),
  
  # Referentieraster (10x10 m, EPSG:31370)
  master_grid      = here::here("data", "input", "Raster_Vlaanderen", "Vlaanderen_MasterGrid_10m.tif"),
  
  # Sturingstabellen & BWK-databank
  bwk_parquet      = here::here("data", "input", "Raster_Vlaanderen", "BWK_TidyTabel_Smal_Vlaanderen_2025.parquet"),
  bwk_codes_csv    = here::here("data", "input", "Excel_files", "Resultaten_Totaal_Samengevoegd.csv"),
  params_excel     = here::here("data", "input", "Excel_files", "Soorten_parameters.xlsx"),
  brondata_excel = here::here("data", "input", "references", "Origine_Van_Data_Input.xlsx"),
  
  # Soortpunten (ARPL & validatie)
  dir_waarnemingen = here::here("data", "input", "Waarnemingen_Soorten", "Vlaanderen"),
  dir_territoria   = here::here("data", "input", "Territoria_Soorten", "Vlaanderen"),
  
  # Landsdekkende omgevingsrasters
  groenkaart       = here::here("data", "input", "Raster_Vlaanderen", "Groenkaart_2024_1m.tif"),
  vha_waterlopen   = here::here("data", "input", "Raster_Vlaanderen", "vlaanderen_vha_cat012_fractie_10m.tif"),
  ecoregio         = here::here("data", "input", "Raster_Vlaanderen", "ecodistrict.tif"),
  maas             = here::here("data", "input", "Raster_Vlaanderen", "vlaanderen_maas_10m.tif"),
  drainage         = here::here("data", "input", "Raster_Vlaanderen", "vlaanderen_drainage_n2khab_10m.tif"),
  profiel          = here::here("data", "input", "Raster_Vlaanderen", "Vlaanderen_profiel_10m.tif"),
  textuur          = here::here("data", "input", "Raster_Vlaanderen", "vlaanderen_textuur_10m.tif"),
  overstroming     = here::here("data", "input", "Raster_Vlaanderen", "vlaanderen_ovstrg_10m.tif"),
  grb_water        = here::here("data", "input", "Raster_Vlaanderen", "vlaanderen_grb_water_10m.tif"),
  watervlakken     = here::here("data", "input", "Raster_Vlaanderen", "vlaanderen_watervlakken_2024_10m.tif"),
  huetzon          = here::here("data", "input", "Raster_Vlaanderen", "vlaanderen_huetzon_10m.tif"),
  lgp_landbouw     = here::here("data", "input", "Raster_Vlaanderen", "vlaanderen_lgp_gwscod_2025_10m.tif"),
  grb_wegen        = here::here("data", "input", "Raster_Vlaanderen", "vlaanderen_wegverbinding_10m.tif"),
  bosleeftijd      = here::here("data", "input", "Raster_Vlaanderen", "vlaanderen_bosleeftijd_10m.tif"),
  helling_4gr      = here::here("data", "input", "Raster_Vlaanderen", "vliegend_hert_4gr_DTMVLII_10m_comp.tif"),
  dtm              = here::here("data", "input", "Raster_Vlaanderen", "vlaanderen_dtm_10m.tif"),
  pnv              = here::here("data", "input", "Raster_Vlaanderen", "vlaanderen_pnv_10m.tif"),
  
  # Soortspecifieke aanvullende rasters (voorheen alleen via fallback aangeroepen)
  lgp_hamster_5j    = here::here("data", "input", "Raster_Vlaanderen", "lgp_hamster_min2op5jaar_10m.tif"),
  mas_openheid      = here::here("data", "input", "Raster_Vlaanderen", "openness300m_chm_res25_c300_mean_vlaanderen_classified.tif"),
  lu_continuity     = here::here("data", "input", "Raster_Vlaanderen", "LU continuity_2022_M3.sdat"),
  bodem_bodemtype   = here::here("data", "input", "Raster_Vlaanderen", "vlaanderen_bodem_bodemtype_10m.tif"),     # Optioneel (Platte schijfhoren)
  vmm_waterkwaliteit = here::here("data", "input", "Raster_Vlaanderen", "vlaanderen_vmm_waterkwaliteit_10m.tif"), # Optioneel (Stromend-waterlibellen)
  
  # Vectorbronnen die rechtstreeks door specifieke soorten worden bevraagd
  soilmap_gpkg     = here::here("data", "input", "Vector_Bronnen", "soilmap_simple.gpkg"),
  lgp_shp          = here::here("data", "input", "Vector_Bronnen", "Landbouwgebruikspercelen_2025_-_Voorlopig_(extractie_23-10-2025).shp"),
  dir_testgebieden = here::here("data", "input", "Testgebieden"),
  
  # Standaard uitvoermappen (Vlaanderen)
  dir_output       = here::here("data", "output", "Vlaanderen", "Rasters_Soorten"),
  out_id           = here::here("data", "output", "Vlaanderen", "Rasters_Soorten", "00_ID_Rasters"),
  out_opp          = here::here("data", "output", "Vlaanderen", "Rasters_Soorten", "01_Potentieel_Leefgebied"),
  out_arpl         = here::here("data", "output", "Vlaanderen", "Rasters_Soorten", "02_ARPL")
)

# Maak standaard uitvoermappen aan indien ze nog niet bestaan
dir.create(PATHS$out_id, showWarnings = FALSE, recursive = TRUE)
dir.create(PATHS$out_opp, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(PATHS$out_opp, "Deellagen"), showWarnings = FALSE, recursive = TRUE)
dir.create(PATHS$out_arpl, showWarnings = FALSE, recursive = TRUE)
dir.create(PATHS$dir_cache, showWarnings = FALSE, recursive = TRUE)

# Laad alle modulaire rekenfuncties uit src/pipeline/functies/
functie_files <- list.files(here::here("src", "pipeline", "functies"), pattern = "\\.R$", full.names = TRUE)
for (f in functie_files) {
  source(f, encoding = "UTF-8")
}
