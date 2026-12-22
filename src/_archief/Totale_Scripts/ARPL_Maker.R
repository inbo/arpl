# --- HOOFDLUS (NIEUWE SCENARIO-STRUCTUUR) ---
base_out_dir <- here("data/output")
beschikbare_gebieden <- list.dirs(base_out_dir, full.names = FALSE, recursive = FALSE)
beschikbare_gebieden <- intersect(beschikbare_gebieden, names(gebieden_info))

# Optioneel: filter op één specifiek scenario (NULL = alle scenario's verwerken)
SPECIFIEK_SCENARIO <- NULL

message("==================================================")
message(" STARTEN ARPL MAKER (MAATWERKGEBIEDEN & SCENARIO'S)")
if (!is.null(SPECIFIEK_SCENARIO)) message(" 🗂️ SCENARIO FILTER: ", SPECIFIEK_SCENARIO)
if (!is.null(SPECIFIEKE_SOORT))   message(" 🎯 SOORT FILTER: ", SPECIFIEKE_SOORT)
if (!FORCE_OVERWRITE)             message(" 🔒 OVERSCHRIJVEN UITGESCHAKELD: Bestaande bestanden worden overgeslagen.")
message("==================================================")

for (gb_naam in beschikbare_gebieden) {
  info <- gebieden_info[[gb_naam]]
  map_rasters_soorten <- file.path(base_out_dir, gb_naam, "Rasters_Soorten")
  if (!dir.exists(map_rasters_soorten)) next
  
  beschikbare_scenarios <- list.dirs(map_rasters_soorten, full.names = FALSE, recursive = FALSE)
  if (!is.null(SPECIFIEK_SCENARIO)) {
    beschikbare_scenarios <- intersect(beschikbare_scenarios, SPECIFIEK_SCENARIO)
  }
  if (length(beschikbare_scenarios) == 0) next
  
  for (scen_naam in beschikbare_scenarios) {
    message("\n--------------------------------------------------")
    message(sprintf(" 📍 GEBIED: %s | SCENARIO: %s", gb_naam, scen_naam))
    message("--------------------------------------------------")
    
    scen_dir       <- file.path(map_rasters_soorten, scen_naam)
    map_potentieel <- file.path(scen_dir, "01_pot_leef")
    map_id         <- file.path(scen_dir, "00_id_rasters")
    out_dir_arpl   <- file.path(scen_dir, "02_arpl")
    
    if (!dir.exists(out_dir_arpl)) dir.create(out_dir_arpl, recursive = TRUE)
    if (!dir.exists(map_potentieel)) {
      message("    ℹ️ Geen map '01_pot_leef' gevonden voor dit scenario.")
      next
    }
    
    potentieel_tifs <- list.files(map_potentieel, pattern = "^Habitat_Werkelijke_Oppervlaktes_.*\\.tif$", full.names = TRUE)
    if (length(potentieel_tifs) == 0) {
      message("    ℹ️ Geen 'Habitat_Werkelijke_Oppervlaktes_*.tif' bestanden gevonden.")
      next
    }
    
    for (f_pot in potentieel_tifs) {
      graphics.off()
      terra::tmpFiles(current = TRUE, orphan = TRUE, old = TRUE, remove = TRUE)
      gc(verbose = FALSE)
      
      b_naam <- basename(f_pot)
      is_wintervogel <- grepl("_wv\\.tif$", b_naam, ignore.case = TRUE)
      
      soort_clean <- tolower(b_naam) %>%
        gsub("^habitat_werkelijke_oppervlaktes_", "", .) %>%
        gsub("_wv\\.tif$|\\.tif$", "", .) %>%
        trimws()
      
      soort_match <- gsub("[_ ]", "", soort_clean)
      if (!is.null(SPECIFIEKE_SOORT) && gsub("[_ ]", "", tolower(SPECIFIEKE_SOORT)) != soort_match) next
      
      bestands_suffix <- if (is_wintervogel) paste0(soort_clean, "_wv") else soort_clean
      f_out_arpl      <- file.path(out_dir_arpl, paste0("Habitat_ARPL_", bestands_suffix, ".tif"))
      
      if (!FORCE_OVERWRITE && file.exists(f_out_arpl)) {
        message("    ⏩ Reeds verwerkt (overgeslagen): ", basename(f_out_arpl))
        next
      }
      
      r_pot <- terra::rast(f_pot)
      leeg_raster <- terra::rast(r_pot, vals = NA_integer_)
      
      if (is_wintervogel) {
        # 1. WINTERVOGELS
        arpl_export_rast <- terra::ifel(!is.na(r_pot) & r_pot > 0, 1L, NA_integer_)
        
      } else if (soort_match == "vliegendhert") {
        # 2. VLIEGEND HERT
        f_id <- file.path(map_id, paste0("ID_Netwerken_", bestands_suffix, ".tif"))
        if (!file.exists(f_id)) {
          message("    ⚠️ ID-raster ontbreekt voor: ", bestands_suffix)
          next
        }
        cl_max <- tryCatch(terra::rast(f_id), error = function(e) NULL)
        if (is.null(cl_max)) {
          message("    ❌ Fout bij openen ID-raster: ", basename(f_id))
          next
        }
        id_col_naam <- names(cl_max)[1]
        v_vh_blobs  <- laad_vliegendhert_polygonen(r_pot)
        
        if (!is.null(v_vh_blobs) && !all(is.na(suppressWarnings(terra::minmax(cl_max))))) {
          ext_blobs <- terra::extract(cl_max, v_vh_blobs, ID = FALSE)
          ids_arpl  <- if (!is.null(ext_blobs) && nrow(ext_blobs) > 0) unique(na.omit(ext_blobs[[id_col_naam]])) else c()
          arpl_export_rast <- if (length(ids_arpl) > 0) {
            terra::ifel(cl_max %in% ids_arpl & !is.na(r_pot) & r_pot > 0, 1L, NA_integer_)
          } else {
            leeg_raster
          }
        } else {
          arpl_export_rast <- leeg_raster
        }
        
      } else {
        # 3. BROEDVOGELS & OVERIGE SOORTEN
        f_id <- file.path(map_id, paste0("ID_Netwerken_", bestands_suffix, ".tif"))
        if (!file.exists(f_id)) {
          message("    ⚠️ ID-raster ontbreekt voor: ", bestands_suffix)
          next
        }
        cl_max <- tryCatch(terra::rast(f_id), error = function(e) NULL)
        if (is.null(cl_max)) {
          message("    ❌ Fout bij openen ID-raster: ", basename(f_id))
          next
        }
        id_col_naam <- names(cl_max)[1]
        
        is_broedvogel <- soort_match %in% broedvogels_lijst
        if (is_broedvogel) {
          map_zoek     <- here("data/input/Territoria_Soorten")
          bestand_zoek <- paste0(info$code, "_Territoria_", soort_clean, ".csv")
          is_csv_komma <- TRUE
        } else {
          map_zoek     <- here("data/input/Waarnemingen_Soorten", gb_naam)
          bestand_zoek <- paste0("Waarnemingen_", soort_clean, ".csv")
          is_csv_komma <- FALSE
        }
        
        waarnemingen_path <- vind_waarnemingen_bestand(map_zoek, bestand_zoek)
        v_pts <- laad_waarnemingen_punten(waarnemingen_path, is_csv_komma)
        
        row_dist <- df_afstanden %>% filter(Soort_clean == soort_match)
        buffer_m <- if (nrow(row_dist) > 0) row_dist$Dispersiecap_m[1] else 500
        
        if (!is.na(buffer_m) && buffer_m >= 250000) {
          arpl_export_rast <- if (!is.null(v_pts) && length(v_pts) > 0) {
            terra::ifel(!is.na(r_pot) & r_pot > 0, 1L, NA_integer_)
          } else {
            leeg_raster
          }
        } else {
          if (!is.null(v_pts) && !all(is.na(suppressWarnings(terra::minmax(cl_max))))) {
            v_blobs <- tryCatch(terra::aggregate(terra::buffer(v_pts, width = buffer_m)), error = function(e) NULL)
            if (!is.null(v_blobs)) {
              ext_blobs <- terra::extract(cl_max, v_blobs, ID = FALSE)
              ids_arpl  <- if (!is.null(ext_blobs) && nrow(ext_blobs) > 0) unique(na.omit(ext_blobs[[id_col_naam]])) else c()
              arpl_export_rast <- if (length(ids_arpl) > 0) {
                terra::ifel(cl_max %in% ids_arpl & !is.na(r_pot) & r_pot > 0, 1L, NA_integer_)
              } else {
                leeg_raster
              }
            } else {
              arpl_export_rast <- leeg_raster
            }
          } else {
            arpl_export_rast <- leeg_raster
          }
        }
      }
      
      terra::writeRaster(
        arpl_export_rast,
        f_out_arpl,
        overwrite = TRUE,
        gdal = c("COMPRESS=LZW"),
        datatype = "INT1U",
        NAflag = 255
      )
      
      type_label <- if (is_wintervogel) {
        "Wintervogel"
      } else if (soort_match == "vliegendhert") {
        "Vliegend hert (Shapefile)"
      } else {
        "Broedvogel/Overig"
      }
      message(sprintf("    [OK] [%s] ARPL opgeslagen: %s", type_label, basename(f_out_arpl)))
    }
  }
}

message("\n==================================================")
message(" VERWERKING ARPL VOLTOOID")
message("==================================================")
