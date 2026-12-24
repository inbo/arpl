# ==============================================================================
# src/pipeline/functies/bouw_biotoop_universeel.R
# Universele data-gedreven motor voor alle ecologische archetypes (Geoptimaliseerd)
# Vereist: hulpfuncties (ingeladen via 00_global_setup.R)
# ==============================================================================

bouw_biotoop_universeel <- function(soort_naam, 
                                    params_soort, 
                                    ds_parquet, 
                                    df_bwk_codes, 
                                    master_grid, 
                                    paths, 
                                    force_overwrite = FALSE, 
                                    ...) {
  
  bestandsnaam      <- tolower(gsub(" ", "", soort_naam))
  soort_cache       <- file.path(paths$dir_cache, bestandsnaam)
  dir.create(soort_cache, showWarnings = FALSE, recursive = TRUE)
  
  # Centrale soortflags
  is_knoflookpad        <- bestandsnaam %in% c("knoflookpad", "pelobatesfuscus")
  is_vroedmeester       <- bestandsnaam %in% c("vroedmeesterpad", "alytesobstetricans")
  is_amfibie_poel       <- is_knoflookpad || is_vroedmeester
  is_amfibie_all        <- bestandsnaam %in% c("knoflookpad", "vroedmeesterpad", "vuursalamander", "boomkikker", "heikikker", "poelkikker", "rugstreeppad", "kamsalamander")
  is_veldkrekel         <- bestandsnaam %in% c("veldkrekel", "grylluscampestris")
  is_kempenseheidelibel <- bestandsnaam %in% c("kempenseheidelibel", "sympetrumdepressiusculum")
  is_venlibel           <- bestandsnaam %in% c(
    "speerwaterjuffer", "coenagrionhastulatum", "venglazenmaker", "aeshnajuncea",
    "venwitsnuitlibel", "leucorrhiniadubia", "zwarteheidelibel", "sympetrumdanae",
    "maanwaterjuffer", "coenagrionlunulatum", "noordsewitsnuitlibel", "leucorrhiniarubicunda",
    "hoogveenglanslibel", "somatochloraarctica"
  )
  
  # ----------------------------------------------------------------------------
  # STAP 1: PARQUET EXTRACTIE VOOR ALLE TYPES VAN DE SOORT
  # ----------------------------------------------------------------------------
  types_te_laden <- unique(params_soort$Type)
  lagen_ruw <- list()
  
  for (tp in types_te_laden) {
    f_tif <- file.path(soort_cache, paste0("laag_", tp, ".tif"))
    if (file.exists(f_tif) && !force_overwrite) {
      message(sprintf("    📦 [CACHE] Laag '%s' ingeladen...", tp))
      lagen_ruw[[tp]] <- terra::rast(f_tif)
    } else {
      message(sprintf("    ⏳ Parquet-laag '%s' extraheren voor %s...", tp, soort_naam))
      r_tp <- extract_bwk_laag(
        soort_naam      = soort_naam, 
        tp              = tp, 
        ds_parquet      = ds_parquet, 
        df_bwk_codes    = df_bwk_codes, 
        master_grid     = master_grid,
        paths           = paths,
        force_overwrite = force_overwrite
      )
      if (is.null(r_tp)) r_tp <- master_grid * NA_real_
      terra::writeRaster(r_tp, f_tif, overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")
      lagen_ruw[[tp]] <- terra::rast(f_tif)
    }
    message(sprintf("       📊 Ruwe oppervlakte '%s': %.2f ha", tp, calc_ha_exact(lagen_ruw[[tp]])))
  }
  
  # Synchroniseer master_grid altijd op exact de dimensies/extent van lagen_ruw[[1]]
  if (length(lagen_ruw) > 0 && inherits(lagen_ruw[[1]], "SpatRaster")) {
    if (terra::nrow(master_grid) != terra::nrow(lagen_ruw[[1]]) ||
        terra::ncol(master_grid) != terra::ncol(lagen_ruw[[1]]) ||
        !isTRUE(all.equal(as.vector(terra::ext(master_grid)), as.vector(terra::ext(lagen_ruw[[1]]))))) {
      message("    🔍 Subgebied gedetecteerd in lagen_ruw: master_grid synchroniseren met uitsnede...")
      master_grid <- lagen_ruw[[1]] * NA_real_
    }
  }
  
  verwerkte_sporen <- list()
  cl_sporen        <- list()
  pad_watervlakken <- get_path("watervlakken_raster", "watervlakken")
  
  # ----------------------------------------------------------------------------
  # STAP 2: VERWERKING PER TYPE (RIJ IN EXCEL)
  # ----------------------------------------------------------------------------
  rij_volgorde <- order(
    params_soort$Spoor == "C",
    params_soort$Spoor == "A",
    params_soort$Spoor == "B",
    decreasing = TRUE
  )
  params_gesorteerd <- params_soort[rij_volgorde, ]
  
  for (i in 1:nrow(params_gesorteerd)) {
    rij          <- params_gesorteerd[i, ]
    tp_naam      <- trimws(rij$Type)
    huidig_spoor <- get_param(rij, "Spoor", "A")
    
    min_patch_val <- get_param(rij, "MinPatch_ha", NA)
    if (grepl("^not_", tolower(tp_naam)) || tolower(tp_naam) %in% c("bwkbos", "uitsluiting") || 
        grepl("_bos$", tolower(tp_naam)) || is.na(min_patch_val)) {
      next
    }
    
    # ==========================================================================
    # SECTIE 2.1: VOLLEDIG ZELFSTANDIGE SOORT-ARCHETYPES (eigen workflow + next)
    # ==========================================================================
    
    # --- A1. Kritische weidevogels (Grutto) ---
    if (bestandsnaam %in% c("grutto", "limosalimosa")) {
      if (huidig_spoor != "A") next
      if ("kern" %in% names(verwerkte_sporen)) next
      
      message("\n    🔹 Weidevogelmatrix-archetype uitvoeren (natte kern >= 10ha x open matrix in netwerk >= 25ha)...")
      m_bebouw_100m <- maak_bebouwingsmasker(
        min_opp_ha = 10, buf_m = 100, afstand_cl_m = 100,
        ds_parquet = ds_parquet, master_grid = master_grid, paths = paths, force_overwrite = force_overwrite
      )
      
      f_cache_bomen_max <- file.path(paths$dir_cache, "masker_groenkaart_10m_max_bomen.tif")
      if (file.exists(f_cache_bomen_max) && !force_overwrite) {
        r_bomen_direct <- terra::rast(f_cache_bomen_max)
      } else {
        r_gr_src <- terra::crop(terra::rast(paths$groenkaart), terra::ext(master_grid))
        if (round(terra::res(r_gr_src)[1]) == 1) {
          r_gr_1m_bin    <- terra::ifel(!is.na(r_gr_src) & r_gr_src == 1, 1, 0)
          r_gr_10m       <- terra::aggregate(r_gr_1m_bin, fact = 10, fun = "max", na.rm = TRUE)
          r_gr_10m       <- terra::resample(r_gr_10m, master_grid, method = "near")
          r_bomen_direct <- terra::ifel(!is.na(r_gr_10m) & r_gr_10m == 1, 1L, NA_integer_)
          rm(r_gr_1m_bin, r_gr_10m)
        } else {
          f_gr_al        <- hulp_align_gdal(paths$groenkaart, master_grid)
          r_gr_raw       <- terra::rast(f_gr_al)
          r_bomen_direct <- terra::ifel(!is.na(r_gr_raw) & r_gr_raw == 1, 1L, NA_integer_)
          unlink(f_gr_al); rm(r_gr_raw)
        }
        rm(r_gr_src)
        terra::writeRaster(r_bomen_direct, f_cache_bomen_max, overwrite = TRUE, datatype = "INT2S", NAflag = -9999, gdal = "COMPRESS=LZW")
      }
      
      f_cache_groen50 <- file.path(paths$dir_cache, "masker_groen_50m_cluster_max.tif")
      if (file.exists(f_cache_groen50) && !force_overwrite) {
        m_groen_50m <- terra::rast(f_cache_groen50)
      } else {
        r_gr_bin     <- terra::ifel(!is.na(r_bomen_direct) & r_bomen_direct == 1, 1, 0)
        f_fc_g       <- tempfile(fileext = ".tif")
        gr_som       <- terra::focal(r_gr_bin, w = matrix(1, 5, 5), fun = "sum", na.rm = TRUE, filename = f_fc_g, overwrite = TRUE)
        rm(r_gr_bin)
        r_gr_cluster <- terra::ifel(!is.na(gr_som) & gr_som >= 12 & !is.na(r_bomen_direct) & r_bomen_direct == 1, 1, NA)
        rm(gr_som); unlink(f_fc_g)
        m_groen_50m  <- maak_nabijheidsmasker(r_gr_cluster, 50, master_grid)
        rm(r_gr_cluster)
        terra::writeRaster(m_groen_50m, f_cache_groen50, overwrite = TRUE, datatype = "INT2S", NAflag = -9999, gdal = "COMPRESS=LZW")
      }
      
      f_stoor_tmp <- tempfile(fileext = ".tif")
      m_stoor_totaal <- terra::writeRaster(
        terra::ifel((!is.na(m_bebouw_100m) & m_bebouw_100m == 1) |
                      (!is.na(m_groen_50m) & m_groen_50m == 1) |
                      (!is.na(r_bomen_direct) & r_bomen_direct == 1), 1L, NA_integer_),
        f_stoor_tmp, overwrite = TRUE, datatype = "INT2S", NAflag = -9999
      )
      rm(m_bebouw_100m, m_groen_50m, r_bomen_direct); gc()
      
      if ("kern" %in% names(lagen_ruw)) {
        r_kern_bruto <- lagen_ruw[["kern"]]
      } else {
        r_kern_bruto <- voeg_toe_geclamped(
          if ("kern1" %in% names(lagen_ruw)) lagen_ruw[["kern1"]] else (master_grid * 0),
          if ("kern2" %in% names(lagen_ruw)) lagen_ruw[["kern2"]] else (master_grid * 0)
        )
      }
      
      if (!is.null(paths$drainage) && file.exists(paths$drainage)) {
        m_drain      <- haal_categorisch_masker(paths$drainage, c("d", "e", "f", "h", "i", "g", "e-f", "h-i", "e-i"), master_grid, paths$dir_cache, "drainage")
        r_kern_bruto <- terra::mask(r_kern_bruto, m_drain)
        rm(m_drain)
      }
      
      r_kern_clean <- terra::mask(r_kern_bruto, m_stoor_totaal, inverse = TRUE)
      rm(r_kern_bruto)
      
      res_kern10   <- cluster_filter_universeel(r_kern_clean, r_kern_clean, min_opp_ha = 10.0, afstand_m = 50, werkelijk = TRUE)
      f_kern10_tmp <- tempfile(fileext = ".tif")
      r_kern_10ha  <- terra::writeRaster(res_kern10$raster, f_kern10_tmp, overwrite = TRUE, datatype = "FLT4S")
      rm(res_kern10, r_kern_clean); gc()
      
      r_cultuur <- if ("cultuur0a" %in% names(lagen_ruw)) lagen_ruw[["cultuur0a"]] else (master_grid * NA_real_)
      r_akker   <- if ("akker" %in% names(lagen_ruw)) lagen_ruw[["akker"]] else (master_grid * NA_real_)
      r_hooi    <- if ("hooiland" %in% names(lagen_ruw)) lagen_ruw[["hooiland"]] else (master_grid * NA_real_)
      r_c1b     <- if ("cultuurhooi1b" %in% names(lagen_ruw)) lagen_ruw[["cultuurhooi1b"]] else (master_grid * NA_real_)
      r_w_bwk   <- if ("kleinwater_bwk" %in% names(lagen_ruw)) lagen_ruw[["kleinwater_bwk"]] else (master_grid * NA_real_)
      
      f_cache_grb_kw <- file.path(paths$dir_cache, "masker_grb_kleinwater_50px.tif")
      if (file.exists(f_cache_grb_kw) && !force_overwrite) {
        r_w_grb <- terra::rast(f_cache_grb_kw)
      } else if (!is.null(paths$grb_water) && file.exists(paths$grb_water)) {
        f_grb_al <- hulp_align_gdal(paths$grb_water, master_grid)
        r_grb    <- terra::rast(f_grb_al)
        r_grb_b  <- terra::ifel(!is.na(r_grb) & r_grb > 0, 1, NA)
        unlink(f_grb_al); rm(r_grb)
        
        cl_w <- clump_fast(r_grb_b, diag = FALSE, titel = "cl_water_klein")
        dt_w <- data.table::as.data.table(terra::freq(cl_w))
        data.table::setnames(dt_w, c("layer", "ID", "count"))
        klein_w_ids <- dt_w[!is.na(ID) & ID > 0 & count <= 50, ID]
        r_w_grb     <- if (length(klein_w_ids) > 0) terra::ifel(cl_w %in% as.integer(klein_w_ids), 0.01, NA_real_) else (master_grid * NA_real_)
        unlink(attr(cl_w, "tmp_file")); rm(cl_w, dt_w, r_grb_b)
        terra::writeRaster(r_w_grb, f_cache_grb_kw, overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")
      } else {
        r_w_grb <- master_grid * NA_real_
      }
      
      r_mat_som <- r_cultuur
      r_mat_som <- voeg_toe_geclamped(r_mat_som, r_hooi)
      r_mat_som <- voeg_toe_geclamped(r_mat_som, r_w_bwk)
      r_mat_som <- voeg_toe_geclamped(r_mat_som, r_w_grb)
      r_mat_som <- voeg_toe_geclamped(r_mat_som, r_c1b)
      rm(r_cultuur, r_hooi, r_w_bwk, r_w_grb, r_c1b)
      
      r_mat_som <- terra::mask(r_mat_som, m_stoor_totaal, inverse = TRUE)
      if (!is_leeg(r_akker)) {
        r_mat_som <- terra::mask(r_mat_som, terra::ifel(!is.na(r_akker) & r_akker > 0, 1L, NA_integer_), inverse = TRUE)
      }
      f_mat_tmp      <- tempfile(fileext = ".tif")
      r_matrix_clean <- terra::writeRaster(r_mat_som, f_mat_tmp, overwrite = TRUE, datatype = "FLT4S")
      rm(r_mat_som, m_stoor_totaal, r_akker); unlink(f_stoor_tmp); gc()
      
      if (!is_leeg(r_kern_10ha)) {
        r_comb_val <- voeg_toe_geclamped(r_kern_10ha, r_matrix_clean)
        r_buf_200  <- maak_nabijheidsmasker(r_comb_val, 100, master_grid)
        cl_net     <- clump_fast(r_buf_200, diag = FALSE, titel = "cl_grutto_net")
        rm(r_buf_200)
        
        df_tot  <- terra::zonal(r_comb_val, cl_net, fun = "sum", na.rm = TRUE); colnames(df_tot)  <- c("netwerk_id", "som_tot")
        df_kern <- terra::zonal(r_kern_10ha, cl_net, fun = "sum", na.rm = TRUE); colnames(df_kern) <- c("netwerk_id", "som_kern")
        
        dt_stats <- merge(data.table::as.data.table(df_tot), data.table::as.data.table(df_kern), by = "netwerk_id", all.x = TRUE)
        dt_stats[is.na(som_kern), som_kern := 0]
        dt_stats[, `:=`(totaal_ha = som_tot * 0.01, kern_ha = som_kern * 0.01)]
        valide_netwerken <- dt_stats[!is.na(netwerk_id) & netwerk_id > 0 & totaal_ha >= 25 & kern_ha >= 10, netwerk_id]
        rm(df_tot, df_kern, dt_stats)
        
        if (length(valide_netwerken) > 0) {
          m_net_ok  <- terra::ifel(cl_net %in% as.integer(valide_netwerken), 1, NA)
          final_opp <- terra::mask(r_comb_val, m_net_ok)
          kern_out  <- terra::mask(r_kern_10ha, m_net_ok)
          mat_out   <- terra::mask(r_matrix_clean, m_net_ok)
          rm(m_net_ok)
        } else {
          final_opp <- master_grid * NA_real_; kern_out <- master_grid * NA_real_; mat_out <- master_grid * NA_real_
        }
        unlink(attr(cl_net, "tmp_file")); rm(cl_net, r_comb_val)
      } else {
        final_opp <- master_grid * NA_real_; kern_out <- master_grid * NA_real_; mat_out <- master_grid * NA_real_
      }
      rm(r_kern_10ha, r_matrix_clean); unlink(c(f_kern10_tmp, f_mat_tmp)); gc()
      
      verwerkte_sporen[["kern"]]   <- kern_out
      verwerkte_sporen[["matrix"]] <- mat_out
      message(sprintf("       📊 Na weidevogel-matrixanalyse: %.2f ha (Kern: %.2f ha, Matrix: %.2f ha)", 
                      calc_ha_exact(final_opp), calc_ha_exact(kern_out), calc_ha_exact(mat_out)))
      next
    }
    
    message(sprintf("\n    🔹 Verwerken van laag/spoor: %s (Spoor %s)...", tp_naam, huidig_spoor))
    r_huidig <- if (tp_naam %in% names(lagen_ruw)) lagen_ruw[[tp_naam]] else (master_grid * NA_real_)
    
    # --- A1b. Woudaap (Ixobrychus minutus) - v7a rietkraag- & afbakeningsarchetype (Excel-gestuurd, GDAL/RAM-veilig) ---
    if (bestandsnaam %in% c("woudaap", "ixobrychusminutus")) {
      if (huidig_spoor != "A") next
      if ("riet_aan_water" %in% names(verwerkte_sporen)) next
      
      # 0. Parameters rechtstreeks uit Soorten_parameters.xlsx lezen (met v7a-waarden als veilige fallback)
      rij_riet <- params_soort[tolower(trimws(params_soort$Type)) == "riet", ][1, ]
      rij_sz   <- params_soort[tolower(trimws(params_soort$Type)) == "struweel_zeggen", ][1, ]
      rij_wat  <- params_soort[tolower(trimws(params_soort$Type)) == "openwater", ][1, ]
      
      dist_riet_m   <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij_riet, "Water_Afstand_m", NA)), 50))
      dist_sz_m     <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij_sz,   "Water_Afstand_m", NA)), 20))
      min_plas_ha   <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij_wat,  "MinPatch_ha", NA)),     0.25))
      oever_buf_m   <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij_wat,  "Water_Afstand_m", NA)), 25))
      cluster_buf_m <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij_riet, "AfstandBiotopen_m", NA)), 50)) / 2
      min_riet_ha   <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij_riet, "MinPatch_ha", NA)),     0.5))
      min_kraag_m   <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij_riet, "Min_Rand_Lengte_m", NA)), 200))
      sluit_buf_m   <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij_riet, "Sluit_Buffer_m", NA)),  25))
      
      message(sprintf(
        "\n    🔹 Woudaap-archetype (v7a) | riet<=%dm, sz<=%dm, plas>=%.2fha, oever=%dm, min_riet=%.2fha, kraag>=%dm, sluit=%dm",
        as.integer(dist_riet_m), as.integer(dist_sz_m), min_plas_ha,
        as.integer(oever_buf_m), min_riet_ha, as.integer(min_kraag_m), as.integer(sluit_buf_m)
      ))
      
      # RAM-veilige Euclidische bufferfunctie via qgisprocess (GDAL proximity in C++ op schijf)
      buf_bin <- function(r, w) {
        f_in  <- tempfile(fileext = ".tif")
        f_out <- tempfile(fileext = ".tif")
        f_res <- tempfile(fileext = ".tif")
        
        r_b <- terra::ifel(!is.na(r) & r > 0, 1L, 0L,
                           filename = f_in, overwrite = TRUE, datatype = "INT1U")
        rm(r_b)
        
        qgisprocess::qgis_run_algorithm(
          "gdal:proximity",
          INPUT            = f_in,
          BAND             = 1,
          VALUES           = "1",
          UNITS            = 0,
          MAX_DISTANCE     = w,
          REPLACE          = 1,
          NODATA           = 0,
          DATA_TYPE        = 0,
          CREATION_OPTIONS = "COMPRESS=LZW",
          OUTPUT           = f_out,
          .quiet           = TRUE
        )
        unlink(f_in)
        
        r_raw <- terra::rast(f_out)
        # Garantie: de originele pixels uit 'r' blijven ALTIJD 1 (ook als gdal:proximity ze overschrijft!)
        r_res <- terra::ifel((!is.na(r_raw) & r_raw == 1L) | (!is.na(r) & r > 0), 1L, NA_integer_,
                             filename = f_res, overwrite = TRUE, datatype = "INT1U")
        rm(r_raw); unlink(f_out); gc(verbose = FALSE)
        return(r_res)
      }
      
      # 1. Basis-rasters uit Parquet-extractie (Stap 1)
      r_riet <- if ("riet" %in% names(lagen_ruw)) lagen_ruw[["riet"]] else (master_grid * NA_real_)
      r_sz   <- if ("struweel_zeggen" %in% names(lagen_ruw)) lagen_ruw[["struweel_zeggen"]] else (master_grid * NA_real_)
      r_wat  <- if ("openwater" %in% names(lagen_ruw)) lagen_ruw[["openwater"]] else (master_grid * NA_real_)
      
      # Uitsluitingsmaskers op open water (Spuikom Oostende + Antitankkanaal)
      maskers_water <- c(
        here::here("data", "input", "Raster_Vlaanderen", "Spuikom.tif"),
        here::here("data", "input", "Raster_Vlaanderen", "Antitankkanaal.tif")
      )
      for (f_m in maskers_water) {
        if (file.exists(f_m) && !is_leeg(r_wat)) {
          r_m <- terra::rast(f_m)
          if (!is.null(terra::intersect(terra::ext(r_m), terra::ext(r_wat)))) {
            r_m <- terra::crop(r_m, r_wat, snap = "near")
            if (!terra::compareGeom(r_wat, r_m, stopOnError = FALSE)) {
              r_m <- terra::resample(r_m, r_wat, method = "near")
            }
            f_wat_clean <- tempfile(fileext = ".tif")
            r_wat <- terra::mask(r_wat, r_m, inverse = TRUE,
                                 filename = f_wat_clean, overwrite = TRUE, datatype = "FLT4S")
          }
          rm(r_m); gc(verbose = FALSE)
        }
      }
      # Optionele aftrek van not_openwater (bv. 'app-' dokken) op open water vóór buffers
      if ("not_openwater" %in% names(lagen_ruw) && !is_leeg(lagen_ruw[["not_openwater"]])) {
        r_neg_w    <- terra::ifel(is.na(lagen_ruw[["not_openwater"]]), 0, lagen_ruw[["not_openwater"]],
                                  filename = tempfile(fileext = ".tif"), overwrite = TRUE, datatype = "FLT4S")
        f_wat_nw   <- tempfile(fileext = ".tif")
        r_wat      <- terra::ifel((r_wat - r_neg_w) > 0, terra::clamp(r_wat - r_neg_w, 0, 1.0), NA_real_,
                                  filename = f_wat_nw, overwrite = TRUE, datatype = "FLT4S")
        rm(r_neg_w); gc(verbose = FALSE)
      }
      
      # Optionele aftrek van populier/not_populier op vegetatie
      if ("not_populier" %in% names(lagen_ruw) && !is_leeg(lagen_ruw[["not_populier"]])) {
        r_neg_pop <- terra::ifel(is.na(lagen_ruw[["not_populier"]]), 0, lagen_ruw[["not_populier"]],
                                 filename = tempfile(fileext = ".tif"), overwrite = TRUE, datatype = "FLT4S")
        r_riet    <- terra::ifel((r_riet - r_neg_pop) > 0, terra::clamp(r_riet - r_neg_pop, 0, 1.0), NA_real_,
                                 filename = tempfile(fileext = ".tif"), overwrite = TRUE, datatype = "FLT4S")
        r_sz      <- terra::ifel((r_sz   - r_neg_pop) > 0, terra::clamp(r_sz   - r_neg_pop, 0, 1.0), NA_real_,
                                 filename = tempfile(fileext = ".tif"), overwrite = TRUE, datatype = "FLT4S")
        rm(r_neg_pop); gc(verbose = FALSE)
      }
      
      if (is_leeg(r_wat) || is_leeg(r_riet)) {
        verwerkte_sporen[["riet_aan_water"]] <- master_grid * NA_real_
        verwerkte_sporen[["oeverzone"]]      <- master_grid * NA_real_
        verwerkte_sporen[["afbakening"]]     <- master_grid * NA_real_
        next
      }
      # 2. R1 & R2: Riet <= dist_riet_m van water; struweel/zeggen <= dist_sz_m van water
      m_w_riet <- buf_bin(r_wat, dist_riet_m)
      m_w_sz   <- buf_bin(r_wat, dist_sz_m)
      
      r_r1 <- terra::mask(r_riet, m_w_riet, filename = tempfile(fileext = ".tif"), overwrite = TRUE, datatype = "FLT4S")
      r_r2 <- if (!is_leeg(r_sz)) {
        terra::mask(r_sz, m_w_sz, filename = tempfile(fileext = ".tif"), overwrite = TRUE, datatype = "FLT4S")
      } else {
        master_grid * NA_real_
      }
      r_V  <- voeg_toe_geclamped(r_r1, r_r2)
      rm(m_w_riet, m_w_sz); gc(verbose = FALSE)
      
      # 3. R3: Oeverzone (oever_buf_m) rond plassen >= min_plas_ha die binnen dist_riet_m van vegetatie (V) liggen
      r_r3 <- master_grid * NA_real_
      if (!is_leeg(r_V)) {
        res_wb <- cluster_filter_universeel(r_wat, r_wat, min_opp_ha = min_plas_ha, afstand_m = 0, werkelijk = TRUE)
        r_wb   <- res_wb$raster
        if (!is_leeg(r_wb)) {
          m_V50 <- buf_bin(r_V, dist_riet_m)
          f_wb_hit <- tempfile(fileext = ".tif")
          r_wb_hit <- terra::mask(res_wb$clusters, m_V50, filename = f_wb_hit, overwrite = TRUE)
          dt_hit   <- data.table::as.data.table(terra::freq(r_wb_hit))
          wb_ids   <- as.integer(na.omit(dt_hit[[2]]))
          wb_ids   <- wb_ids[wb_ids > 0]
          rm(m_V50, r_wb_hit, dt_hit); unlink(f_wb_hit); gc(verbose = FALSE)
          
          if (length(wb_ids) > 0) {
            f_wb_ok <- tempfile(fileext = ".tif")
            rcl_wb  <- cbind(as.integer(wb_ids), 1L)
            r_wb_ok <- terra::classify(res_wb$clusters, rcl = rcl_wb, others = NA_real_,
                                       filename = f_wb_ok, overwrite = TRUE, datatype = "INT1U")
            r_out   <- buf_bin(r_wb_ok, oever_buf_m)
            
            f_r3    <- tempfile(fileext = ".tif")
            r_r3    <- terra::ifel(!is.na(r_out) & is.na(r_wb_ok), 0.5, NA_real_,
                                   filename = f_r3, overwrite = TRUE, datatype = "FLT4S")
            rm(r_wb_ok, r_out, rcl_wb); unlink(f_wb_ok); gc(verbose = FALSE)
          }
        }
        if (!is.null(res_wb$clusters) && !is.null(attr(res_wb$clusters, "tmp_file"))) {
          unlink(attr(res_wb$clusters, "tmp_file"))
        }
        rm(res_wb, r_wb); gc(verbose = FALSE)
      }
      
      # 4. Gebieden clusteren (binnen 2 * cluster_buf_m = 1 gebied) + R5 filter: >= min_riet_ha & >= min_kraag_m
      r_kandidaat <- voeg_toe_geclamped(r_V, r_r3)
      r_ges       <- master_grid * NA_real_
      
      if (!is_leeg(r_kandidaat) && !is_leeg(r_r1)) {
        m_buf_cl <- buf_bin(r_kandidaat, cluster_buf_m)
        cl_geb   <- clump_fast(m_buf_cl, diag = FALSE, titel = "cl_woudaap_geb")
        rm(m_buf_cl); gc(verbose = FALSE)
        
        # Veiligheidscheck: zorg dat cl_geb exact dezelfde grid-uitlijning heeft als r_r1
        if (!terra::compareGeom(r_r1, cl_geb, stopOnError = FALSE)) {
          cl_geb <- terra::resample(cl_geb, r_r1, method = "near",
                                    filename = tempfile(fileext = ".tif"), overwrite = TRUE)
        }
        
        # Direct cell-aligned vector read (bypasses terra::zonal NaN & terra::extract bugs)
        v_r1  <- terra::values(r_r1,   mat = FALSE)
        v_cl  <- terra::values(cl_geb, mat = FALSE)
        
        ok_idx <- which(!is.na(v_r1) & !is.na(v_cl) & v_cl > 0)
        if (length(ok_idx) > 0) {
          dt_r <- data.table::data.table(ID = as.integer(v_cl[ok_idx]), riet_som = as.numeric(v_r1[ok_idx]))[
            , .(riet_som = sum(riet_som, na.rm = TRUE)), by = ID
          ]
        } else {
          dt_r <- data.table::data.table(ID = integer(0), riet_som = numeric(0))
        }
        
        # 3. Oevercontact (kraag_m)
        m_w10     <- buf_bin(r_wat, 15)
        f_kr      <- tempfile(fileext = ".tif")
        r_kraag_m <- terra::ifel(!is.na(r_r1) & !is.na(m_w10), 10.0, NA_real_,
                                 filename = f_kr, overwrite = TRUE, datatype = "FLT4S")
        rm(m_w10); gc(verbose = FALSE)
        
        v_kr     <- terra::values(r_kraag_m, mat = FALSE)
        ok_k_idx <- which(!is.na(v_kr) & !is.na(v_cl) & v_cl > 0)
        if (length(ok_k_idx) > 0) {
          dt_k <- data.table::data.table(ID = as.integer(v_cl[ok_k_idx]), kraag_m = 10.0)[
            , .(kraag_m = sum(kraag_m, na.rm = TRUE)), by = ID
          ]
        } else {
          dt_k <- data.table::data.table(ID = integer(0), kraag_m = numeric(0))
        }
        rm(r_kraag_m, v_r1, v_cl, v_kr); unlink(f_kr); gc(verbose = FALSE)
        
        # 4. Samenvoegen
        dt_cs <- merge(dt_r, dt_k, by = "ID", all = TRUE)
        dt_cs[is.na(riet_som), riet_som := 0]
        dt_cs[is.na(kraag_m),  kraag_m  := 0]
        dt_cs[, riet_ha := riet_som * 0.01]
        
        # Selecteer geldige clusters via classify (RAM-veilig, geen INT1U-warning!)
        ok_ids <- dt_cs[!is.na(ID) & ID > 0 & riet_ha >= min_riet_ha & kraag_m >= min_kraag_m, ID]
        
        if (length(ok_ids) > 0) {
          f_ok   <- tempfile(fileext = ".tif")
          rcl_ok <- cbind(as.integer(ok_ids), 1L)
          r_ok   <- terra::classify(cl_geb, rcl = rcl_ok, others = NA_real_,
                                    filename = f_ok, overwrite = TRUE, datatype = "INT1U")
          r_ges  <- terra::mask(r_kandidaat, r_ok,
                                filename = tempfile(fileext = ".tif"), overwrite = TRUE, datatype = "FLT4S")
          rm(r_ok, rcl_ok); unlink(f_ok)
        }
        if (!is.null(attr(cl_geb, "tmp_file"))) unlink(attr(cl_geb, "tmp_file"))
        rm(cl_geb, dt_cs); gc(verbose = FALSE)
      }
      rm(r_kandidaat, r_r1, r_V); gc(verbose = FALSE)
      
      # 5. Afbakening (RAM-veilig zonder extra clump op heel Vlaanderen!)
      r_afb <- r_ges
      if (!is_leeg(r_ges)) {
        # Voeg aangrenzend open water binnen dist_riet_m (50 m) van geschikt gebied toe
        m_ges50    <- buf_bin(r_ges, dist_riet_m)
        f_wr       <- tempfile(fileext = ".tif")
        r_wat_rand <- terra::ifel(!is.na(r_wat) & r_wat > 0 & !is.na(m_ges50), 0.5, NA_real_,
                                  filename = f_wr, overwrite = TRUE, datatype = "FLT4S")
        rm(m_ges50); gc(verbose = FALSE)
        
        r_afb <- voeg_toe_geclamped(r_afb, r_wat_rand)
        rm(r_wat_rand); unlink(f_wr); gc(verbose = FALSE)
        
        # Tussenruimtes dichten (uit Excel: Sluit_Buffer_m)
        r_afb <- sluit_habitat_vlakken(r_afb, sluit_buf_m, master_grid, buffer_waarde = 0.5)
        
        # Gaten opvullen via vector (uit Excel: Max_Gat_ha, bv. 1.0 ha)
        max_gat_ha <- suppressWarnings(as.numeric(get_param(rij_riet, "Max_Gat_ha", 1.0)))
        if (!is.na(max_gat_ha) && max_gat_ha > 0) {
          r_afb <- vul_gaten_vector_snel(r_afb, max_gat_ha = max_gat_ha, master_grid = master_grid, buffer_waarde = 0.5)
        }
      }
      # Sla zowel 'geschikt' als 'afbakening' op als herkenbare deellagen
      verwerkte_sporen[["riet_aan_water"]] <- r_ges
      verwerkte_sporen[["afbakening"]]     <- r_afb
      
      message(sprintf("       📊 Woudaap v7a (raster): geschikt = %.2f ha | afbakening (grote plassen max. %dm) = %.2f ha",
                      calc_ha_exact(r_ges), as.integer(dist_riet_m), calc_ha_exact(r_afb)))
      rm(r_riet, r_sz, r_wat, r_r3, r_ges, r_afb); gc()
      next
    }
    
    # --- A2. Sommatieve fusie van deeltypes binnen hetzelfde spoor ---
    zelfde_spoor_types <- params_gesorteerd %>% 
      dplyr::filter(Spoor == huidig_spoor & 
                      !is.na(MinPatch_ha) & 
                      !grepl("^not_|_notbwk$", tolower(Type)) & 
                      !tolower(Type) %in% c("bosranden", "struweel1", "landbiotoop_bos", "uitsluiting") & 
                      !grepl("_bos$", tolower(Type))) %>% 
      dplyr::pull(Type)
    
    if (length(zelfde_spoor_types) > 1 && tp_naam == zelfde_spoor_types[1]) {
      message(sprintf("       -> Deellagen voor Spoor %s sommatief samenvoegen (%s)...", 
                      huidig_spoor, paste(zelfde_spoor_types, collapse = " + ")))
      r_som_spoor <- NULL
      for (st in zelfde_spoor_types) {
        if (st %in% names(lagen_ruw)) r_som_spoor <- voeg_toe_geclamped(r_som_spoor, lagen_ruw[[st]])
      }
      r_huidig <- if (is.null(r_som_spoor)) (master_grid * NA_real_) else r_som_spoor
      rm(r_som_spoor)
    } else if (length(zelfde_spoor_types) > 1 && tp_naam != zelfde_spoor_types[1]) {
      next
    }
    
    # --- A3. Visdief (3-delige splitsing: Hoog potentieel / Laag potentieel / Foerageer) ---
    if (bestandsnaam %in% c("visdief", "sternahirundo")) {
      if (huidig_spoor != "A") next
      if ("voortplanting_optimaal" %in% names(verwerkte_sporen)) next
      
      schelde_breedte_m <- 350
      message(sprintf("       -> Visdief-archetype uitvoeren (Hoog potentieel: kustregio + Schelde >= %dm t.h.v. Antwerpen | Laag potentieel: binnenwateren binnenland + Schelde stroomopwaarts)...", schelde_breedte_m))
      
      r_schelde_totaal <- vul_raster_vanuit_parquet(ds_parquet = ds_parquet, codes_bevat = c("1130"), master_grid = master_grid, waarde_vast = 1)
      if (!is.null(paths$huetzon) && file.exists(paths$huetzon)) {
        m_huet_sch       <- haal_categorisch_masker(paths$huetzon, c("Rg", "Rzg"), master_grid, paths$dir_cache, "huet")
        r_schelde_totaal <- voeg_toe_geclamped(r_schelde_totaal, m_huet_sch)
        rm(m_huet_sch)
      }
      m_schelde_all <- if (!is_leeg(r_schelde_totaal)) terra::ifel(!is.na(r_schelde_totaal) & r_schelde_totaal > 0, 1L, NA_integer_) else (master_grid * NA_integer_)
      
      r_vp_terr <- if ("voortplanting" %in% names(lagen_ruw)) lagen_ruw[["voortplanting"]] else (master_grid * NA_real_)
      if ("not_openwater" %in% names(lagen_ruw) && !is_leeg(lagen_ruw[["not_openwater"]])) {
        r_neg_ow  <- terra::ifel(is.na(lagen_ruw[["not_openwater"]]), 0, lagen_ruw[["not_openwater"]])
        r_vp_terr <- terra::ifel(terra::clamp(r_vp_terr - r_neg_ow, 0, 1.0) > 0, terra::clamp(r_vp_terr - r_neg_ow, 0, 1.0), NA_real_)
        rm(r_neg_ow)
      }
      if (!is_leeg(r_vp_terr) && !is_leeg(m_schelde_all)) {
        r_vp_terr <- terra::mask(r_vp_terr, m_schelde_all, inverse = TRUE)
      }
      
      m_kustregio <- maak_kustregio_masker(5000, ds_parquet, master_grid, paths, force_overwrite)
      r_wv_comb   <- haal_stilstaande_watervlakken(20, 100, master_grid, paths, force_overwrite)
      if (!is_leeg(r_wv_comb) && !is_leeg(m_schelde_all)) {
        r_wv_comb <- terra::mask(r_wv_comb, m_schelde_all, inverse = TRUE)
      }
      rm(m_schelde_all)
      
      r_wv_kust_ok <- master_grid * NA_real_
      r_wv_bin_ok  <- master_grid * NA_real_
      if (!is_leeg(r_wv_comb)) {
        cl_wv       <- clump_fast(terra::ifel(!is.na(r_wv_comb) & r_wv_comb > 0, 1L, NA_integer_), diag = TRUE, titel = "cl_visdief_wv")
        opp_tbl     <- terra::zonal(r_wv_comb, cl_wv, fun = "sum", na.rm = TRUE)
        geldige_ids <- opp_tbl[opp_tbl[, 2] * 100 >= 100, 1]
        if (length(geldige_ids) > 0) {
          r_wv_groot <- terra::ifel(cl_wv %in% as.integer(geldige_ids), cl_wv, NA_integer_)
          ids_kust   <- if (!is_leeg(m_kustregio)) unique(na.omit(as.vector(terra::values(terra::mask(r_wv_groot, m_kustregio))))) else integer(0)
          ids_binnen <- setdiff(as.integer(geldige_ids), as.integer(ids_kust))
          if (length(ids_kust) > 0)   r_wv_kust_ok <- terra::ifel(cl_wv %in% as.integer(ids_kust), r_wv_comb, NA_real_)
          if (length(ids_binnen) > 0) r_wv_bin_ok  <- terra::ifel(cl_wv %in% as.integer(ids_binnen), r_wv_comb, NA_real_)
          rm(r_wv_groot)
        }
        unlink(attr(cl_wv, "tmp_file")); rm(cl_wv, opp_tbl); gc()
      }
      rm(r_wv_comb, m_kustregio)
      
      r_schelde_hoog <- master_grid * NA_real_
      r_schelde_laag <- master_grid * NA_real_
      if (!is_leeg(r_schelde_totaal)) {
        r_sch_bin      <- terra::ifel(!is.na(r_schelde_totaal) & r_schelde_totaal > 0, 1.0, NA_real_)
        ext_sch        <- terra::intersect(terra::extend(terra::ext(terra::trim(r_sch_bin)), 500), terra::ext(master_grid))
        r_sch_sub      <- terra::crop(r_sch_bin, ext_sch)
        r_sch_hoog_sub <- hulp_morfologische_opening(r_sch_sub, diameter_m = schelde_breedte_m, master_grid = r_sch_sub)
        if (!is_leeg(r_sch_hoog_sub)) {
          r_y_sub        <- terra::init(r_sch_hoog_sub, "y")
          r_sch_hoog_sub <- terra::ifel(!is.na(r_sch_hoog_sub) & r_sch_hoog_sub > 0 & r_y_sub >= 212000, 1.0, NA_real_)
          rm(r_y_sub)
        }
        if (!is_leeg(r_sch_hoog_sub)) {
          r_schelde_hoog <- terra::extend(r_sch_hoog_sub, master_grid)
          r_schelde_laag <- terra::mask(r_sch_bin, terra::ifel(!is.na(r_schelde_hoog) & r_schelde_hoog > 0, 1L, NA_integer_), inverse = TRUE)
        } else {
          r_schelde_laag <- r_sch_bin
        }
        rm(r_sch_bin, r_sch_sub, r_sch_hoog_sub); gc()
      }
      rm(r_schelde_totaal)
      
      r_vp_opt_raw <- voeg_toe_geclamped(voeg_toe_geclamped(r_vp_terr, r_wv_kust_ok), r_schelde_hoog)
      r_vp_sub_raw <- voeg_toe_geclamped(r_wv_bin_ok, r_schelde_laag)
      if (!is_leeg(r_vp_opt_raw) && !is_leeg(r_vp_sub_raw)) {
        r_vp_sub_raw <- terra::mask(r_vp_sub_raw, terra::ifel(!is.na(r_vp_opt_raw) & r_vp_opt_raw > 0, 1L, NA_integer_), inverse = TRUE)
      }
      rm(r_vp_terr, r_wv_kust_ok, r_wv_bin_ok, r_schelde_hoog, r_schelde_laag)
      
      r_foer_raw <- if ("foerageer" %in% names(lagen_ruw)) lagen_ruw[["foerageer"]] else (master_grid * NA_real_)
      if (!is.null(paths$huetzon) && file.exists(paths$huetzon)) {
        m_huet_f   <- haal_categorisch_masker(paths$huetzon, c("O2zout", "Rg", "Rzg"), master_grid, paths$dir_cache, "huet")
        r_foer_raw <- voeg_toe_geclamped(r_foer_raw, m_huet_f); rm(m_huet_f)
      }
      
      r_opt_cl  <- cluster_filter_universeel(r_vp_opt_raw, r_vp_opt_raw, min_opp_ha = 20.0, afstand_m = 50, werkelijk = TRUE)$raster
      r_sub_cl  <- cluster_filter_universeel(r_vp_sub_raw, r_vp_sub_raw, min_opp_ha = 20.0, afstand_m = 50, werkelijk = TRUE)$raster
      r_foer_cl <- cluster_filter_universeel(r_foer_raw,   r_foer_raw,   min_opp_ha = 1.0,  afstand_m = 10, werkelijk = TRUE)$raster
      rm(r_vp_opt_raw, r_vp_sub_raw, r_foer_raw)
      
      r_vp_tot_cl <- voeg_toe_geclamped(r_opt_cl, r_sub_cl)
      if (!is_leeg(r_vp_tot_cl) && !is_leeg(r_foer_cl)) {
        res_wed_vd  <- hulp_wederzijdse_koppeling(r_vp_tot_cl, r_foer_cl, dist_a_m = 5000, dist_b_m = 5000, master_grid = master_grid)
        vp_tot_ok   <- res_wed_vd$laag_a_gekoppeld
        foer_finaal <- res_wed_vd$laag_b_gekoppeld
        opt_finaal  <- terra::mask(r_opt_cl, terra::ifel(!is.na(vp_tot_ok) & vp_tot_ok > 0, 1L, NA_integer_))
        sub_finaal  <- terra::mask(r_sub_cl, terra::ifel(!is.na(vp_tot_ok) & vp_tot_ok > 0, 1L, NA_integer_))
        rm(res_wed_vd, vp_tot_ok)
      } else {
        opt_finaal <- master_grid * NA_real_; sub_finaal <- master_grid * NA_real_; foer_finaal <- master_grid * NA_real_
      }
      rm(r_opt_cl, r_sub_cl, r_foer_cl, r_vp_tot_cl)
      
      r_huidig <- voeg_toe_geclamped(voeg_toe_geclamped(opt_finaal, sub_finaal), foer_finaal)
      verwerkte_sporen[["voortplanting_optimaal"]]    <- opt_finaal
      verwerkte_sporen[["voortplanting_suboptimaal"]] <- sub_finaal
      verwerkte_sporen[["foerageer"]]                 <- foer_finaal
      message(sprintf("       📊 Na Visdief-analyse: %.2f ha (Hoog: %.2f ha | Laag: %.2f ha | Foerageer: %.2f ha)", 
                      calc_ha_exact(r_huidig), calc_ha_exact(opt_finaal), calc_ha_exact(sub_finaal), calc_ha_exact(foer_finaal)))
      next
    }
    
    # --- A4. Zilvermeeuw_wv ---
    if (bestandsnaam %in% c("zilvermeeuw_wv", "larusargentatus_wv")) {
      if (huidig_spoor != "A") next
      if ("rust_optimaal" %in% names(verwerkte_sporen)) next
      
      kust_m <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij, "Kust_Buffer_m", NA)), 2000))
      message(sprintf("       -> Zilvermeeuw (_wv) archetype uitvoeren (Hoog potentieel: kustzone <= %dm incl. strand, strandhoofden & Voorhaven Zeebrugge | Lager potentieel: binnenlandse wateren)...", as.integer(kust_m)))
      
      r_zee_zm <- vul_raster_vanuit_parquet(ds_parquet = ds_parquet, codes_bevat = c("zee", "1110"), master_grid = master_grid, waarde_vast = 1)
      m_kust   <- maak_nabijheidsmasker(r_zee_zm, kust_m, master_grid)
      rm(r_zee_zm)
      
      r_water_raw <- if ("rust" %in% names(lagen_ruw)) lagen_ruw[["rust"]] else (master_grid * NA_real_)
      if (!is.null(paths$huetzon) && file.exists(paths$huetzon)) {
        m_huet_w    <- haal_categorisch_masker(paths$huetzon, c("O2zout", "Rg", "Rzg"), master_grid, paths$dir_cache, "huet")
        r_water_raw <- voeg_toe_geclamped(r_water_raw, m_huet_w); rm(m_huet_w)
      }
      r_wv_comb   <- haal_stilstaande_watervlakken(20, 100, master_grid, paths, force_overwrite)
      r_water_raw <- voeg_toe_geclamped(r_water_raw, r_wv_comb)
      rm(r_wv_comb); gc()
      
      r_kust_infra <- vul_raster_vanuit_parquet(
        ds_parquet  = ds_parquet,
        codes_bevat = c("wat", "ss", "sd", "sl", "1140", "uv", "ui", "uk", "ud", "ku", "kz"),
        master_grid = master_grid,
        waarde_vast = 1
      )
      
      r_lb_raw  <- if ("foerageer" %in% names(lagen_ruw)) lagen_ruw[["foerageer"]] else (master_grid * NA_real_)
      r_opt_raw <- terra::mask(voeg_toe_geclamped(r_water_raw, r_kust_infra), m_kust)
      if (!is_leeg(r_lb_raw) && !is_leeg(m_kust)) {
        r_opt_raw <- voeg_toe_geclamped(r_opt_raw, terra::mask(r_lb_raw, m_kust))
      }
      
      r_water_binnen <- if (!is_leeg(r_kust_infra)) {
        terra::mask(r_water_raw, terra::ifel(!is.na(r_kust_infra) & r_kust_infra > 0, 1L, NA_integer_), inverse = TRUE)
      } else {
        r_water_raw
      }
      r_sub_raw <- terra::mask(r_water_binnen, m_kust, inverse = TRUE)
      rm(r_water_raw, r_kust_infra, r_water_binnen, m_kust); gc()
      
      r_opt_cl  <- cluster_filter_universeel(r_opt_raw, r_opt_raw, min_opp_ha = 2.0, afstand_m = 50, werkelijk = TRUE)$raster
      r_sub_cl  <- cluster_filter_universeel(r_sub_raw, r_sub_raw, min_opp_ha = 5.0, afstand_m = 50, werkelijk = TRUE)$raster
      r_foer_cl <- cluster_filter_universeel(r_lb_raw,  r_lb_raw,  min_opp_ha = 2.0, afstand_m = 50, werkelijk = TRUE)$raster
      rm(r_opt_raw, r_sub_raw, r_lb_raw)
      
      r_rust_tot_cl <- voeg_toe_geclamped(r_opt_cl, r_sub_cl)
      if (!is_leeg(r_rust_tot_cl) && !is_leeg(r_foer_cl)) {
        res_wed_zm  <- hulp_wederzijdse_koppeling(r_rust_tot_cl, r_foer_cl, dist_a_m = 20000, dist_b_m = 20000, master_grid = master_grid)
        rust_tot_ok <- res_wed_zm$laag_a_gekoppeld
        foer_finaal <- res_wed_zm$laag_b_gekoppeld
        opt_finaal  <- terra::mask(r_opt_cl, terra::ifel(!is.na(rust_tot_ok) & rust_tot_ok > 0, 1L, NA_integer_))
        sub_finaal  <- terra::mask(r_sub_cl, terra::ifel(!is.na(rust_tot_ok) & rust_tot_ok > 0, 1L, NA_integer_))
        rm(res_wed_zm, rust_tot_ok)
      } else {
        opt_finaal <- master_grid * NA_real_; sub_finaal <- master_grid * NA_real_; foer_finaal <- master_grid * NA_real_
      }
      rm(r_opt_cl, r_sub_cl, r_foer_cl, r_rust_tot_cl)
      
      r_huidig <- voeg_toe_geclamped(voeg_toe_geclamped(opt_finaal, sub_finaal), foer_finaal)
      verwerkte_sporen[["rust_optimaal"]]    <- opt_finaal
      verwerkte_sporen[["rust_suboptimaal"]] <- sub_finaal
      verwerkte_sporen[["foerageer"]]        <- foer_finaal
      message(sprintf("       📊 Na Zilvermeeuw (_wv)-analyse: %.2f ha (Hoog: %.2f ha | Lager: %.2f ha | Foerageer: %.2f ha)", 
                      calc_ha_exact(r_huidig), calc_ha_exact(opt_finaal), calc_ha_exact(sub_finaal), calc_ha_exact(foer_finaal)))
      next
    }
    
    # --- A4b. Kuststerns: Dwergstern & Grote stern ---
    if (bestandsnaam %in% c("dwergstern", "sternulaalbifrons", "grotestern", "thalasseussandvicensis")) {
      if (huidig_spoor != "A") next
      if ("voortplanting" %in% names(verwerkte_sporen)) next
      
      kust_m   <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij, "Kust_Buffer_m", NA)), 1800))
      wed_m    <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij, "Wederzijdse_Afstand_m", NA)), 5000))
      min_c_ha <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij, "MinComplex_ha", NA)), 20.0))
      
      message(sprintf("       -> Kuststern-archetype uitvoeren (strikt <= %dm vanaf 'zee'/'1110': IJzermonding/Ganzepoot + Spuikom + kustzee; geen binnenland)...", as.integer(kust_m)))
      
      r_zee_lijn    <- vul_raster_vanuit_parquet(ds_parquet = ds_parquet, codes_bevat = c("zee", "1110"), master_grid = master_grid, waarde_vast = 1)
      m_kust_basis  <- maak_nabijheidsmasker(r_zee_lijn, kust_m, master_grid)
      m_kust_max    <- maak_nabijheidsmasker(r_zee_lijn, 3000, master_grid)
      
      r_wv_alle     <- haal_stilstaande_watervlakken(20, 100, master_grid, paths, force_overwrite)
      r_wv_binnen   <- terra::mask(r_wv_alle, m_kust_basis)
      if (!is_leeg(r_wv_binnen)) {
        m_wv_heel     <- maak_nabijheidsmasker(
          terra::mask(r_wv_alle, maak_nabijheidsmasker(r_wv_binnen, 1000, master_grid)),
          50, master_grid
        )
        m_wv_heel     <- terra::mask(m_wv_heel, m_kust_max)
        m_kust_strikt <- voeg_toe_geclamped(m_kust_basis, m_wv_heel)
        rm(m_wv_heel)
      } else {
        m_kust_strikt <- m_kust_basis
      }
      rm(m_kust_basis, m_kust_max, r_wv_alle, r_wv_binnen); gc()
      
      r_vp_raw <- if ("voortplanting" %in% names(lagen_ruw)) lagen_ruw[["voortplanting"]] else (master_grid * NA_real_)
      if ("not_openwater" %in% names(lagen_ruw) && !is_leeg(lagen_ruw[["not_openwater"]])) {
        r_neg_ow <- terra::ifel(is.na(lagen_ruw[["not_openwater"]]), 0, lagen_ruw[["not_openwater"]])
        r_vp_raw <- terra::ifel(terra::clamp(r_vp_raw - r_neg_ow, 0, 1.0) > 0, terra::clamp(r_vp_raw - r_neg_ow, 0, 1.0), NA_real_)
        rm(r_neg_ow)
      }
      r_wv_kust <- haal_stilstaande_watervlakken(20, 100, master_grid, paths, force_overwrite)
      r_vp_raw  <- voeg_toe_geclamped(r_vp_raw, r_wv_kust)
      rm(r_wv_kust)
      
      r_vp_kust <- terra::mask(r_vp_raw, m_kust_strikt)
      if (!is_leeg(r_zee_lijn)) {
        r_vp_kust <- terra::mask(r_vp_kust, terra::ifel(!is.na(r_zee_lijn) & r_zee_lijn > 0, 1L, NA_integer_), inverse = TRUE)
      }
      rm(r_vp_raw)
      
      r_foer_raw <- if ("foerageer" %in% names(lagen_ruw)) lagen_ruw[["foerageer"]] else (master_grid * NA_real_)
      r_zee_foer <- vul_raster_vanuit_parquet(ds_parquet = ds_parquet, codes_bevat = c("zee", "1110", "1140"), master_grid = master_grid, waarde_vast = 1)
      r_foer_raw <- voeg_toe_geclamped(r_foer_raw, r_zee_foer)
      if (!is.null(paths$huetzon) && file.exists(paths$huetzon)) {
        m_huet_zout <- haal_categorisch_masker(paths$huetzon, c("O2zout"), master_grid, paths$dir_cache, "huet")
        r_foer_raw  <- voeg_toe_geclamped(r_foer_raw, m_huet_zout)
        rm(m_huet_zout)
      }
      r_foer_kust <- terra::mask(r_foer_raw, m_kust_strikt)
      rm(r_foer_raw, r_zee_lijn, r_zee_foer, m_kust_strikt); gc()
      
      r_vp_cl   <- cluster_filter_universeel(r_vp_kust,   r_vp_kust,   min_opp_ha = 1.0, afstand_m = 50, werkelijk = TRUE)$raster
      r_foer_cl <- cluster_filter_universeel(r_foer_kust, r_foer_kust, min_opp_ha = 1.0, afstand_m = 50, werkelijk = TRUE)$raster
      rm(r_vp_kust, r_foer_kust)
      
      if (!is_leeg(r_vp_cl) && !is_leeg(r_foer_cl)) {
        res_wed     <- hulp_wederzijdse_koppeling(r_vp_cl, r_foer_cl, dist_a_m = wed_m, dist_b_m = wed_m, master_grid = master_grid)
        vp_finaal   <- res_wed$laag_a_gekoppeld
        foer_finaal <- res_wed$laag_b_gekoppeld
        rm(res_wed)
      } else {
        vp_finaal   <- master_grid * NA_real_
        foer_finaal <- master_grid * NA_real_
      }
      rm(r_vp_cl, r_foer_cl)
      
      r_comb <- voeg_toe_geclamped(vp_finaal, foer_finaal)
      if (!is_leeg(r_comb) && min_c_ha > 0) {
        r_comb      <- cluster_filter_universeel(r_comb, r_comb, min_opp_ha = min_c_ha, afstand_m = 50, werkelijk = TRUE)$raster
        vp_finaal   <- terra::mask(vp_finaal, r_comb)
        foer_finaal <- terra::mask(foer_finaal, r_comb)
      }
      
      verwerkte_sporen[["voortplanting"]] <- vp_finaal
      verwerkte_sporen[["foerageer"]]     <- foer_finaal
      message(sprintf("       📊 Na Kuststern-analyse (<= %dm kust): %.2f ha (Broed: %.2f ha | Foerageer zee/kust: %.2f ha)",
                      as.integer(kust_m), calc_ha_exact(r_comb), calc_ha_exact(vp_finaal), calc_ha_exact(foer_finaal)))
      next
    }
    
    # --- A5. Boreo-alpiene venlibellen & venjuffers ---
    if (is_venlibel && grepl("^waterbiotoop", tolower(tp_naam)) && !grepl("not", tolower(tp_naam))) {
      message("       -> Boreo-alpien venlibellen-archetype uitvoeren (water-first 500m + bospercentage-eisen)...")
      is_hvg <- bestandsnaam %in% c("hoogveenglanslibel", "somatochloraarctica")
      
      r_wat_raw  <- lagen_ruw[[tp_naam]]
      not_wat_tp <- names(lagen_ruw)[grepl("waterbiotoop.*not", tolower(names(lagen_ruw)))][1]
      r_not_wat  <- if (!is.na(not_wat_tp)) lagen_ruw[[not_wat_tp]] else (master_grid * 0)
      r_wat_cl   <- terra::clamp(r_wat_raw - terra::ifel(is.na(r_not_wat), 0, r_not_wat), lower = 0, upper = 1.0)
      r_wat_cl   <- terra::ifel(r_wat_cl >= 0.20, r_wat_cl, NA_real_)
      
      w_drempel_ha <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij, "MinPatch_ha", NA)), 0.01))
      w_zoek_m     <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij, "AfstandBiotopen_m", NA)), 50))
      r_wat_ok     <- cluster_filter_universeel(r_wat_cl, r_wat_cl, min_opp_ha = w_drempel_ha, afstand_m = w_zoek_m, werkelijk = TRUE)$raster
      rm(r_wat_cl, r_not_wat, r_wat_raw)
      
      lnd_tp      <- params_gesorteerd %>% dplyr::filter(!is.na(Spoor) & Spoor == "B" & !grepl("not|bos", tolower(Type))) %>% dplyr::slice(1)
      lnd_tp_naam <- trimws(lnd_tp$Type[1])
      r_lnd_raw   <- if (lnd_tp_naam %in% names(lagen_ruw)) lagen_ruw[[lnd_tp_naam]] else (master_grid * 0)
      not_lnd_tp  <- names(lagen_ruw)[grepl("landbiotoop.*not", tolower(names(lagen_ruw)))][1]
      r_not_lnd   <- if (!is.na(not_lnd_tp)) lagen_ruw[[not_lnd_tp]] else (master_grid * 0)
      r_lnd_cl    <- terra::ifel(terra::clamp(r_lnd_raw - terra::ifel(is.na(r_not_lnd), 0, r_not_lnd), 0, 1.0) > 0,
                                 terra::clamp(r_lnd_raw - terra::ifel(is.na(r_not_lnd), 0, r_not_lnd), 0, 1.0), NA_real_)
      
      l_drempel_ha <- as.numeric(dplyr::coalesce(as.numeric(get_param(lnd_tp, "MinPatch_ha", NA)), if (is_hvg) 5.0 else 10.0))
      l_zoek_m     <- as.numeric(dplyr::coalesce(as.numeric(get_param(lnd_tp, "AfstandBiotopen_m", NA)), if (is_hvg) 10 else 50))
      l_bos_pct    <- as.numeric(dplyr::coalesce(as.numeric(get_param(lnd_tp, "Min_Struweel_Pct", NA)), if (is_hvg) 60.0 else NA_real_))
      
      res_l       <- cluster_filter_universeel(r_lnd_cl, r_lnd_cl, min_opp_ha = l_drempel_ha, afstand_m = l_zoek_m, werkelijk = TRUE)
      r_lnd_10ha  <- res_l$raster
      cl_lnd_10ha <- res_l$clusters
      rm(res_l, r_lnd_cl, r_not_lnd, r_lnd_raw)
      
      if (!is_leeg(cl_lnd_10ha)) {
        bos_lnd_kand <- names(lagen_ruw)[grepl("landbiotoop.*(bos|struweel)", tolower(names(lagen_ruw))) & !grepl("ruim", tolower(names(lagen_ruw)))]
        if (!is.na(l_bos_pct) && l_bos_pct > 0 && length(bos_lnd_kand) > 0) {
          r_bos_lnd_clean <- terra::ifel(!is.na(lagen_ruw[[bos_lnd_kand[1]]]) & lagen_ruw[[bos_lnd_kand[1]]] > 0, lagen_ruw[[bos_lnd_kand[1]]], 0)
          if (bestandsnaam %in% c("speerwaterjuffer", "coenagrionhastulatum", "maanwaterjuffer", "coenagrionlunulatum")) {
            w_50m <- terra::focalMat(master_grid, 50, type = "circle"); w_50m[w_50m > 0] <- 1
            cl_calc_zone <- terra::focal(cl_lnd_10ha, w = w_50m, fun = "max", na.rm = TRUE); rm(w_50m)
          } else {
            cl_calc_zone <- cl_lnd_10ha
          }
          df_l_tot <- terra::zonal(r_lnd_10ha, cl_lnd_10ha, fun = "sum", na.rm = TRUE); colnames(df_l_tot) <- c("ID", "Totaal_Sum")
          df_b_tot <- terra::zonal(terra::mask(r_bos_lnd_clean, cl_calc_zone), cl_calc_zone, fun = "sum", na.rm = TRUE); colnames(df_b_tot) <- c("ID", "Bos_Sum")
          rm(r_bos_lnd_clean, cl_calc_zone)
          dt_l <- merge(data.table::as.data.table(df_l_tot), data.table::as.data.table(df_b_tot), by = "ID", all.x = TRUE)
          dt_l[is.na(Bos_Sum), Bos_Sum := 0]; dt_l[, Pct_Bos := (Bos_Sum / Totaal_Sum) * 100]
          valide_l_ids <- dt_l[!is.na(ID) & Pct_Bos >= l_bos_pct, ID]; rm(df_l_tot, df_b_tot, dt_l)
          r_lnd_ok <- if (length(valide_l_ids) > 0) terra::mask(r_lnd_10ha, cl_lnd_10ha %in% as.integer(valide_l_ids)) else (master_grid * NA_real_)
        } else {
          r_lnd_ok <- r_lnd_10ha
        }
      } else {
        r_lnd_ok <- master_grid * NA_real_
      }
      rm(r_lnd_10ha, cl_lnd_10ha)
      
      rm_tp   <- params_gesorteerd %>% dplyr::filter(!is.na(Spoor) & Spoor == "C" & !grepl("bos", tolower(Type))) %>% dplyr::slice(1)
      r_rm_ok <- master_grid * 1
      if (nrow(rm_tp) > 0) {
        rm_tp_naam    <- trimws(rm_tp$Type[1])
        r_ruim_raw    <- if (rm_tp_naam %in% names(lagen_ruw)) lagen_ruw[[rm_tp_naam]] else (master_grid * 0)
        rm_drempel_ha <- as.numeric(dplyr::coalesce(as.numeric(get_param(rm_tp, "MinPatch_ha", NA)), if (is_hvg) 50.0 else 30.0))
        rm_zoek_m     <- as.numeric(dplyr::coalesce(as.numeric(get_param(rm_tp, "AfstandBiotopen_m", NA)), 50))
        rm_bos_pct    <- as.numeric(dplyr::coalesce(as.numeric(get_param(rm_tp, "Min_Struweel_Pct", NA)), if (is_hvg) NA_real_ else 40.0))
        
        res_rm   <- cluster_filter_universeel(r_ruim_raw, r_ruim_raw, min_opp_ha = rm_drempel_ha, afstand_m = rm_zoek_m, werkelijk = TRUE)
        r_rm_ha  <- res_rm$raster; cl_rm_ha <- res_rm$clusters; rm(res_rm, r_ruim_raw)
        if (!is_leeg(cl_rm_ha)) {
          if (!is.na(rm_bos_pct) && rm_bos_pct > 0) {
            bos_rm_kand    <- names(lagen_ruw)[grepl("ruim.*bos|bos.*ruim", tolower(names(lagen_ruw)))]
            r_bos_rm_clean <- if (length(bos_rm_kand) > 0) terra::ifel(!is.na(lagen_ruw[[bos_rm_kand[1]]]) & lagen_ruw[[bos_rm_kand[1]]] > 0, lagen_ruw[[bos_rm_kand[1]]], 0) else (master_grid * 0)
            df_rm_tot <- terra::zonal(r_rm_ha, cl_rm_ha, fun = "sum", na.rm = TRUE); colnames(df_rm_tot) <- c("ID", "Totaal_Sum")
            df_b_rm   <- terra::zonal(terra::mask(r_bos_rm_clean, cl_rm_ha), cl_rm_ha, fun = "sum", na.rm = TRUE); colnames(df_b_rm) <- c("ID", "Bos_Sum")
            rm(r_bos_rm_clean)
            dt_rm <- merge(data.table::as.data.table(df_rm_tot), data.table::as.data.table(df_b_rm), by = "ID", all.x = TRUE)
            dt_rm[is.na(Bos_Sum), Bos_Sum := 0]; dt_rm[, Pct_Bos := (Bos_Sum / Totaal_Sum) * 100]
            valide_rm_ids <- dt_rm[!is.na(ID) & Pct_Bos >= rm_bos_pct, ID]; rm(df_rm_tot, df_b_rm, dt_rm)
            r_rm_ok <- if (length(valide_rm_ids) > 0) terra::mask(r_rm_ha, cl_rm_ha %in% as.integer(valide_rm_ids)) else (master_grid * NA_real_)
          } else {
            r_rm_ok <- r_rm_ha
          }
        } else {
          r_rm_ok <- master_grid * NA_real_
        }
        rm(r_rm_ha, cl_rm_ha)
      }
      
      if (is_hvg) {
        m_rm500      <- maak_nabijheidsmasker(r_rm_ok, 500, master_grid)
        water_finaal <- if (!is_leeg(r_wat_ok) && !is_leeg(m_rm500)) terra::mask(r_wat_ok, m_rm500) else (master_grid * NA_real_)
        m_w500       <- maak_nabijheidsmasker(water_finaal, 500, master_grid)
        land_finaal  <- if (!is_leeg(r_lnd_ok) && !is_leeg(m_w500)) terra::mask(r_lnd_ok, m_w500) else (master_grid * NA_real_)
        rm(m_rm500, m_w500)
      } else {
        # Gebruik Grens_Afstand_m alleen als oeverafstand wanneer Grens_Met_Type niet op 'ruim' wijst (anders 20m oevercontact)
        grens_tp_b   <- tolower(trimws(as.character(get_param(lnd_tp, "Grens_Met_Type", ""))))
        oever_dist_m <- as.numeric(dplyr::coalesce(as.numeric(get_param(lnd_tp, "Grens_Afstand_m", NA)), 20))
        
        if (!is_leeg(r_wat_ok) && !is_leeg(r_lnd_ok) && !is_leeg(r_rm_ok)) {
          m_l <- maak_nabijheidsmasker(r_lnd_ok, oever_dist_m, master_grid)
          m_w <- maak_nabijheidsmasker(r_wat_ok, oever_dist_m, master_grid)
          r_wat_gekoppeld <- terra::mask(r_wat_ok, m_l)
          r_lnd_gekoppeld <- terra::mask(r_lnd_ok, m_w)
          rm(m_l, m_w)
          
          if (nrow(rm_tp) > 0 && bestandsnaam %in% c(
            "speerwaterjuffer", "coenagrionhastulatum",
            "venwitsnuitlibel", "leucorrhiniadubia",
            "noordsewitsnuitlibel", "leucorrhiniarubicunda",
            "maanwaterjuffer", "coenagrionlunulatum",
            "zwarteheidelibel", "sympetrumdanae"
          )) {
            m_rm500         <- maak_nabijheidsmasker(r_rm_ok, 500, master_grid)
            r_wat_gekoppeld <- terra::mask(r_wat_gekoppeld, m_rm500)
            r_lnd_gekoppeld <- terra::mask(r_lnd_gekoppeld, m_rm500)
            rm(m_rm500)
          }
          m_wi500      <- maak_nabijheidsmasker(r_wat_gekoppeld, 500, master_grid)
          water_finaal <- r_wat_gekoppeld
          land_finaal  <- if (!is_leeg(m_wi500)) terra::mask(r_lnd_gekoppeld, m_wi500) else (master_grid * NA_real_)
          rm(r_wat_gekoppeld, r_lnd_gekoppeld, m_wi500)
        } else {
          water_finaal <- master_grid * NA_real_; land_finaal <- master_grid * NA_real_
        }
      }
      rm(r_wat_ok, r_lnd_ok, r_rm_ok)
      
      r_huidig <- voeg_toe_geclamped(water_finaal, land_finaal)
      verwerkte_sporen[[tp_naam]]     <- water_finaal
      verwerkte_sporen[[lnd_tp_naam]] <- land_finaal
      message(sprintf("       📊 Na boreo-alpiene venlibellen-analyse: %.2f ha (Water: %.2f ha, Land: %.2f ha)", calc_ha_exact(r_huidig), calc_ha_exact(water_finaal), calc_ha_exact(land_finaal)))
      next
    }
    if (is_venlibel && huidig_spoor %in% c("B", "C")) next
    
    # --- A6. Waterspitsmuis ---
    is_waterspitsmuis <- bestandsnaam %in% c("waterspitsmuis", "neomysfodiens")
    if (is_waterspitsmuis && tp_naam == zelfde_spoor_types[1] && huidig_spoor == "A") {
      message("       -> Waterspitsmuis-archetype uitvoeren (Huet-beken + BWK water <-> watervrije landlaag, 30% contact + 50m oever + bebouwingsfilter)...")
      r_wat_tot <- r_huidig
      
      rij_wl <- params_gesorteerd %>% dplyr::filter(tolower(trimws(Type)) == "waterlopen1_bwk") %>% dplyr::slice(1)
      if (nrow(rij_wl) > 0 && isTRUE(as.logical(get_param(rij_wl, "Gebruik_Huetzones", FALSE)))) {
        huet_lbls <- get_param(rij_wl, "Huet_Labels", NA)
        if (!is.na(huet_lbls) && !is.null(paths$huetzon) && file.exists(paths$huetzon)) {
          codes_v   <- trimws(strsplit(as.character(huet_lbls), "[,;]+")[[1]])
          codes_v   <- codes_v[codes_v != ""]
          message(sprintf("       -> Huet-beekzones toevoegen (%s)...", paste(codes_v, collapse = ", ")))
          m_huet    <- haal_categorisch_masker(paths$huetzon, codes_v, master_grid, paths$dir_cache, "huet")
          r_wat_tot <- voeg_toe_geclamped(r_wat_tot, m_huet)
          rm(m_huet)
        }
      }
      
      r_lnd_raw <- if ("bwk_land" %in% names(lagen_ruw)) lagen_ruw[["bwk_land"]] else (master_grid * NA_real_)
      if (!is_leeg(r_wat_tot) && !is_leeg(r_lnd_raw)) {
        r_wat_bin_mask <- terra::ifel(!is.na(r_wat_tot) & r_wat_tot > 0, 1L, NA_integer_)
        r_lnd_raw      <- terra::mask(r_lnd_raw, r_wat_bin_mask, inverse = TRUE)
        rm(r_wat_bin_mask)
      }
      
      buf_beb_wsm <- as.numeric(get_param(rij, "Bebouwing_Buffer_m", 100))
      if (isTRUE(as.logical(get_param(rij, "Gebruik_Bebouwing", TRUE))) && !is.na(buf_beb_wsm) && buf_beb_wsm > 0) {
        m_beb_wsm <- maak_bebouwingsmasker(
          min_opp_ha = 1.5, buf_m = buf_beb_wsm, afstand_cl_m = 50,
          ds_parquet = ds_parquet, master_grid = master_grid, paths = paths, force_overwrite = force_overwrite
        )
        if (!is_leeg(m_beb_wsm)) {
          r_wat_tot <- terra::mask(r_wat_tot, m_beb_wsm, inverse = TRUE)
          r_lnd_raw <- terra::mask(r_lnd_raw, m_beb_wsm, inverse = TRUE)
        }
        rm(m_beb_wsm)
      }
      
      if (!is_leeg(r_wat_tot) && !is_leeg(r_lnd_raw)) {
        r_bin_w <- terra::ifel(!is.na(r_wat_tot) & r_wat_tot > 0, 1L, 0L)
        r_bin_l <- terra::ifel(!is.na(r_lnd_raw) & r_lnd_raw > 0, 1L, 0L)
        m_buren <- matrix(c(1, 1, 1, 1, 0, 1, 1, 1, 1), nrow = 3, ncol = 3)
        
        f_land_w <- terra::focal(r_bin_l, w = m_buren, fun = "sum", na.rm = TRUE)
        f_oev_w  <- terra::focal(1L - r_bin_w, w = m_buren, fun = "sum", na.rm = TRUE)
        cl_w     <- clump_fast(terra::ifel(r_bin_w == 1L, 1L, NA_integer_), diag = TRUE, titel = "cl_wsm_w")
        dt_w     <- data.table::data.table(
          ID   = as.integer(terra::values(cl_w, mat = FALSE)),
          Tot  = as.numeric(terra::values(f_oev_w, mat = FALSE)),
          Land = as.numeric(terra::values(f_land_w, mat = FALSE))
        )[!is.na(ID) & ID > 0 & Tot > 0]
        rm(f_land_w, f_oev_w)
        ok_w_ids <- dt_w[, .(Tot_Oever = sum(Tot, na.rm = TRUE), Land_Contact = sum(Land, na.rm = TRUE)), by = ID][(Land_Contact / Tot_Oever) >= 0.30, ID]
        water_ok <- if (length(ok_w_ids) > 0) terra::mask(r_wat_tot, cl_w %in% as.integer(ok_w_ids)) else (master_grid * NA_real_)
        unlink(attr(cl_w, "tmp_file")); rm(cl_w, dt_w)
        
        f_wat_l  <- terra::focal(r_bin_w, w = m_buren, fun = "sum", na.rm = TRUE)
        f_rand_l <- terra::focal(1L - r_bin_l, w = m_buren, fun = "sum", na.rm = TRUE)
        cl_l     <- clump_fast(terra::ifel(r_bin_l == 1L, 1L, NA_integer_), diag = TRUE, titel = "cl_wsm_l")
        dt_l     <- data.table::data.table(
          ID  = as.integer(terra::values(cl_l, mat = FALSE)),
          Tot = as.numeric(terra::values(f_rand_l, mat = FALSE)),
          Wat = as.numeric(terra::values(f_wat_l, mat = FALSE))
        )[!is.na(ID) & ID > 0 & Tot > 0]
        rm(f_wat_l, f_rand_l, r_bin_w, r_bin_l)
        ok_l_ids       <- dt_l[, .(Tot_Rand = sum(Tot, na.rm = TRUE), Wat_Contact = sum(Wat, na.rm = TRUE)), by = ID][(Wat_Contact / Tot_Rand) >= 0.30, ID]
        land_ok_direct <- if (length(ok_l_ids) > 0) terra::mask(r_lnd_raw, cl_l %in% as.integer(ok_l_ids)) else (master_grid * NA_real_)
        unlink(attr(cl_l, "tmp_file")); rm(cl_l, dt_l)
        
        if (!is_leeg(water_ok)) {
          m_w50          <- maak_nabijheidsmasker(water_ok, 50, master_grid)
          m_w10          <- maak_nabijheidsmasker(water_ok, 10, master_grid)
          land_oever_raw <- terra::mask(r_lnd_raw, m_w50); rm(m_w50)
          cl_oev         <- clump_fast(terra::ifel(!is.na(land_oever_raw) & land_oever_raw > 0, 1L, NA_integer_), diag = TRUE, titel = "cl_wsm_oev")
          ids_touch      <- unique(na.omit(as.integer(terra::values(terra::mask(cl_oev, m_w10), mat = FALSE))))
          land_oever_50m <- if (length(ids_touch) > 0) terra::mask(land_oever_raw, cl_oev %in% as.integer(ids_touch)) else (master_grid * NA_real_)
          unlink(attr(cl_oev, "tmp_file")); rm(cl_oev, m_w10, land_oever_raw)
        } else {
          land_oever_50m <- master_grid * NA_real_
        }
        
        oever_totaal <- voeg_toe_geclamped(land_oever_50m, land_ok_direct)
        if (!is_leeg(water_ok) && !is_leeg(oever_totaal)) {
          oever_totaal <- terra::mask(oever_totaal, terra::ifel(!is.na(water_ok) & water_ok > 0, 1L, NA_integer_), inverse = TRUE)
        }
        r_huidig <- voeg_toe_geclamped(water_ok, oever_totaal)
        verwerkte_sporen[["water_bwk"]]       <- water_ok
        verwerkte_sporen[["waterlopen1_bwk"]] <- master_grid * NA_real_
        verwerkte_sporen[["bwk_land"]]        <- oever_totaal
        rm(land_oever_50m, land_ok_direct, oever_totaal, water_ok); gc()
      } else {
        r_huidig <- master_grid * NA_real_
        verwerkte_sporen[["water_bwk"]]       <- master_grid * NA_real_
        verwerkte_sporen[["waterlopen1_bwk"]] <- master_grid * NA_real_
        verwerkte_sporen[["bwk_land"]]        <- master_grid * NA_real_
      }
      message(sprintf("       📊 Na Waterspitsmuis oever- & bebouwingsanalyse: %.2f ha (Water: %.2f ha | Land: %.2f ha)",
                      calc_ha_exact(r_huidig),
                      calc_ha_exact(verwerkte_sporen[["water_bwk"]]),
                      calc_ha_exact(verwerkte_sporen[["bwk_land"]])))
      next
    }
    if (is_waterspitsmuis && huidig_spoor == "B") next
    
    # --- A7. Smient ---
    is_smient <- bestandsnaam %in% c("smient", "smient_wv", "marecapenelope", "anaspenelope")
    if (is_smient && tp_naam == zelfde_spoor_types[1] && huidig_spoor == "A") {
      message("       -> Smient-archetype uitvoeren (water + Huet/watervlakken <-> grasland <= 100m, losstaand water >= 1ha)...")
      r_wat_tot <- r_huidig
      if (!is.null(paths$huetzon) && file.exists(paths$huetzon)) {
        m_huet    <- haal_categorisch_masker(paths$huetzon, c("Mlz", "O1brak", "O1o", "O2zout", "Rg"), master_grid, paths$dir_cache, "huet")
        r_wat_tot <- voeg_toe_geclamped(r_wat_tot, m_huet); rm(m_huet)
      }
      if (!is.null(pad_watervlakken) && file.exists(pad_watervlakken)) {
        f_wv_al   <- hulp_align_gdal(pad_watervlakken, master_grid)
        r_wv      <- terra::rast(f_wv_al)
        r_wat_tot <- voeg_toe_geclamped(r_wat_tot, terra::ifel(!is.na(r_wv) & r_wv > 0, 1.0, NA_real_))
        unlink(f_wv_al); rm(r_wv)
      }
      
      r_gras_raw <- if ("foerageer_grasland" %in% names(lagen_ruw)) lagen_ruw[["foerageer_grasland"]] else (master_grid * NA_real_)
      m_w100     <- maak_nabijheidsmasker(r_wat_tot, 100, master_grid)
      r_gras_ok  <- if (!is_leeg(r_gras_raw) && !is_leeg(m_w100)) terra::mask(r_gras_raw, m_w100) else (master_grid * NA_real_)
      rm(m_w100)
      
      if (!is_leeg(r_gras_ok)) {
        m_g20          <- maak_nabijheidsmasker(r_gras_ok, 20, master_grid)
        r_wat_aan_gras <- terra::mask(r_wat_tot, m_g20)
        r_wat_los      <- terra::mask(r_wat_tot, m_g20, inverse = TRUE)
        rm(m_g20)
      } else {
        r_wat_aan_gras <- master_grid * NA_real_; r_wat_los <- r_wat_tot
      }
      
      drempel_w_ha <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij, "MinPatch_ha", NA)), 1.0))
      r_wat_los_ok <- cluster_filter_universeel(r_wat_los, r_wat_los, min_opp_ha = drempel_w_ha, afstand_m = 50, werkelijk = TRUE)$raster
      rm(r_wat_los, r_wat_tot)
      
      r_wat_finaal <- voeg_toe_geclamped(r_wat_aan_gras, r_wat_los_ok)
      r_huidig     <- voeg_toe_geclamped(r_wat_finaal, r_gras_ok)
      verwerkte_sporen[["foerageer_water"]]    <- r_wat_finaal
      verwerkte_sporen[["foerageer_grasland"]] <- r_gras_ok
      rm(r_wat_aan_gras, r_wat_los_ok, r_wat_finaal, r_gras_ok, r_gras_raw)
      message(sprintf("       📊 Na Smient-analyse: %.2f ha", calc_ha_exact(r_huidig)))
      next
    }
    if (is_smient && huidig_spoor == "B") next
    
    # --- A8. Kleine rietgans ---
    if (bestandsnaam %in% c("kleinerietgans", "kleinerietgans_wv", "anserbrachyrhynchus") &&
        tp_naam == zelfde_spoor_types[1] && huidig_spoor == "A") {
      message("       -> Kleine rietgans-archetype uitvoeren (>= 50 ha op 50 m waarvan >= 80% grasland)...")
      r_gras_sub <- if ("grasland_bwk" %in% names(lagen_ruw)) lagen_ruw[["grasland_bwk"]] else (master_grid * NA_real_)
      
      if (!is_leeg(r_huidig)) {
        m_buf   <- maak_nabijheidsmasker(r_huidig, 25, master_grid)
        cl_net  <- clump_fast(m_buf, diag = FALSE, titel = "cl_kleinerietgans"); rm(m_buf)
        cl_hab  <- terra::mask(cl_net, r_huidig); rm(cl_net)
        
        df_tot  <- terra::zonal(r_huidig, cl_hab, fun = "sum", na.rm = TRUE); colnames(df_tot) <- c("ID", "Som_Tot")
        dt_tot  <- data.table::as.data.table(df_tot)[!is.na(ID) & ID > 0][, Area_Tot_ha := Som_Tot * 0.01]
        dt_gras <- if (!is_leeg(r_gras_sub)) {
          df_gras <- terra::zonal(r_gras_sub, cl_hab, fun = "sum", na.rm = TRUE); colnames(df_gras) <- c("ID", "Som_Gras")
          data.table::as.data.table(df_gras)[!is.na(ID) & ID > 0]
        } else {
          data.table::data.table(ID = dt_tot$ID, Som_Gras = 0)
        }
        
        dt_stats <- merge(dt_tot, dt_gras, by = "ID", all.x = TRUE)
        dt_stats[is.na(Som_Gras), Som_Gras := 0]; dt_stats[, Pct_Gras := ifelse(Som_Tot > 0, Som_Gras / Som_Tot, 0)]
        drempel_ha  <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij, "MinPatch_ha", NA)), 50.0))
        geldige_ids <- dt_stats[Area_Tot_ha >= drempel_ha & Pct_Gras >= 0.80, ID]
        
        r_huidig <- if (length(geldige_ids) > 0) terra::mask(r_huidig, terra::ifel(cl_hab %in% as.integer(geldige_ids), 1L, NA_integer_)) else (master_grid * NA_real_)
        unlink(attr(cl_hab, "tmp_file")); rm(cl_hab, df_tot, dt_tot, dt_gras, dt_stats)
      }
      verwerkte_sporen[["foerageer_bwk"]] <- r_huidig
      rm(r_gras_sub); gc()
      message(sprintf("       📊 Na Kleine rietgans-filter (>= 50 ha & >= 80%% grasland): %.2f ha", calc_ha_exact(r_huidig)))
      next
    }
    
    # --- A9. Platte schijfhoren ---
    is_platteschijfhoren <- bestandsnaam %in% c("platteschijfhoren", "anisusvorticulus")
    if (is_platteschijfhoren && tp_naam == zelfde_spoor_types[1] && huidig_spoor == "A") {
      message("       -> Platte schijfhoren-archetype uitvoeren (Spoor A water + Spoor B grasland/Huet op bodemtype)...")
      r_spoor_a <- r_huidig
      r_spoor_b <- if ("voortplanting_h" %in% names(lagen_ruw)) lagen_ruw[["voortplanting_h"]] else (master_grid * NA_real_)
      if (!is.null(paths$huetzon) && file.exists(paths$huetzon)) {
        m_huet    <- haal_categorisch_masker(paths$huetzon, c("Bk", "Bkk", "Bkl", "Bkz", "P", "Rk"), master_grid, paths$dir_cache, "huet")
        r_spoor_b <- voeg_toe_geclamped(r_spoor_b, m_huet); rm(m_huet)
      }
      pad_bodem <- get_path("bodem_bodemtype", fallback = here::here("data/input/Raster_Vlaanderen/vlaanderen_bodem_bodemtype_10m.tif"))
      if (!is.null(pad_bodem) && file.exists(pad_bodem) && !is_leeg(r_spoor_b)) {
        f_bod_al  <- hulp_align_gdal(pad_bodem, master_grid)
        r_bod     <- terra::rast(f_bod_al)
        r_spoor_b <- terra::mask(r_spoor_b, terra::ifel(r_bod %in% c(89, 1460, 2830, 2913, 3089, 3381, 3513, 3640, 3687, 4011, 4036), 1, NA))
        unlink(f_bod_al); rm(r_bod)
      }
      r_comb        <- voeg_toe_geclamped(r_spoor_a, r_spoor_b)
      drempel_ps_ha <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij, "MinPatch_ha", NA)), 1.0))
      r_huidig      <- if (!is_leeg(r_comb)) cluster_filter_universeel(r_comb, r_comb, min_opp_ha = drempel_ps_ha, afstand_m = 50, werkelijk = TRUE)$raster else (master_grid * NA_real_)
      verwerkte_sporen[["voortplanting_a"]] <- r_huidig
      verwerkte_sporen[["voortplanting_h"]] <- master_grid * NA_real_
      rm(r_spoor_a, r_spoor_b, r_comb)
      message(sprintf("       📊 Na Platte schijfhoren-analyse: %.2f ha", calc_ha_exact(r_huidig)))
      next
    }
    if (is_platteschijfhoren && huidig_spoor == "B") next
    
    # --- A10. Kempense heidelibel ---
    is_kempenseheidelibel <- bestandsnaam %in% c("kempenseheidelibel", "sympetrumdepressiusculum")
    if (is_kempenseheidelibel && tp_naam == zelfde_spoor_types[1] && huidig_spoor == "A") {
      message("       -> Kempense heidelibel-archetype uitvoeren (water >= 1 ha met >= 0.8 ha moeras/ruigte <= 10m <-> land >= 2.5 ha <= 100m)...")
      r_w1_raw <- r_huidig
      r_w2_raw <- if ("waterbiotoop_bwk2" %in% names(lagen_ruw)) lagen_ruw[["waterbiotoop_bwk2"]] else (master_grid * NA_real_)
      r_lb_raw <- if ("landbiotoop_bwk" %in% names(lagen_ruw))   lagen_ruw[["landbiotoop_bwk"]]   else (master_grid * NA_real_)
      eco_val_kh <- trimws(as.character(get_param(rij, "Ecoregio", "")))
      if (eco_val_kh != "" && toupper(eco_val_kh) != "NA") {
        pad_eco <- get_path("ecoregio", fallback = here::here("data/input/Raster_Vlaanderen/ecodistrict.tif"))
        if (!is.null(pad_eco) && file.exists(pad_eco)) {
          eco_ids  <- as.integer(trimws(unlist(strsplit(eco_val_kh, "[,;]"))))
          f_eco_al <- hulp_align_gdal(pad_eco, master_grid)
          r_eco    <- terra::rast(f_eco_al)
          try(terra::set.cats(r_eco, layer = 1, value = NULL), silent = TRUE)
          m_eco_kh <- terra::ifel(!is.na(r_eco) & r_eco %in% eco_ids, 1L, NA_integer_)
          unlink(f_eco_al); rm(r_eco)
          r_w1_raw <- terra::mask(r_w1_raw, m_eco_kh)
          r_w2_raw <- terra::mask(r_w2_raw, m_eco_kh)
          r_lb_raw <- terra::mask(r_lb_raw, m_eco_kh)
          rm(m_eco_kh)
        }
      }
      
      if (!is_leeg(r_w1_raw) && !is_leeg(r_w2_raw) && !is_leeg(r_lb_raw)) {
        res_w1   <- cluster_filter_universeel(r_w1_raw, r_w1_raw, min_opp_ha = 1.0, afstand_m = 20, werkelijk = TRUE)
        r_w1_ok  <- res_w1$raster; cl_w1_ok <- res_w1$clusters
        r_w2_ok  <- cluster_filter_universeel(r_w2_raw, r_w2_raw, min_opp_ha = 0.8, afstand_m = 20, werkelijk = TRUE)$raster
        r_lb_ok  <- cluster_filter_universeel(r_lb_raw, r_lb_raw, min_opp_ha = 2.5, afstand_m = 50, werkelijk = TRUE)$raster
        rm(res_w1)
        
        if (!is_leeg(r_w1_ok) && !is_leeg(r_w2_ok) && !is_leeg(r_lb_ok)) {
          m_w2           <- maak_nabijheidsmasker(r_w2_ok, 10, master_grid)
          geldige_w1_ids <- unique(na.omit(terra::values(terra::mask(cl_w1_ok, m_w2), mat = FALSE)))
          rm(m_w2)
          
          if (length(geldige_w1_ids) > 0) {
            r_w3         <- terra::mask(r_w1_ok, terra::ifel(cl_w1_ok %in% geldige_w1_ids, 1, NA))
            m_lb         <- maak_nabijheidsmasker(r_lb_ok, 100, master_grid)
            water_finaal <- terra::mask(r_w3, m_lb); rm(m_lb, r_w3)
            m_w3         <- maak_nabijheidsmasker(water_finaal, 100, master_grid)
            land_finaal  <- if (!is_leeg(m_w3)) terra::mask(r_lb_ok, m_w3) else (master_grid * NA_real_)
            rm(m_w3)
          } else {
            water_finaal <- master_grid * NA_real_; land_finaal <- master_grid * NA_real_
          }
        } else {
          water_finaal <- master_grid * NA_real_; land_finaal <- master_grid * NA_real_
        }
        rm(r_w1_ok, cl_w1_ok, r_w2_ok, r_lb_ok)
      } else {
        water_finaal <- master_grid * NA_real_; land_finaal <- master_grid * NA_real_
      }
      
      r_huidig <- voeg_toe_geclamped(water_finaal, land_finaal)
      verwerkte_sporen[["waterbiotoop_bwk1"]] <- water_finaal
      verwerkte_sporen[["landbiotoop_bwk"]]   <- land_finaal
      rm(r_w1_raw, r_w2_raw, r_lb_raw, water_finaal, land_finaal)
      message(sprintf("       📊 Na Kempense heidelibel-analyse: %.2f ha", calc_ha_exact(r_huidig)))
      next
    }
    if (is_kempenseheidelibel && huidig_spoor %in% c("B", "C")) next
    
    # --- A11. Vuursalamander (Salamandra salamandra) - Boscomplexen met DTM-reliëf > 3 m ---
    if (bestandsnaam %in% c("vuursalamander", "salamandrasalamandra")) {
      if (huidig_spoor != "A") next
      if ("bwk" %in% names(verwerkte_sporen)) next
      
      min_tot_ha   <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij, "MinPatch_ha", NA)), 10.0))
      min_ges_ha   <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij, "Kern_MinOpp_ha", NA)), 10.0)) # of 5.0 via Excel
      min_relief_m <- 3.0
      
      message(sprintf(
        "\n    🔹 Vuursalamander-archetype | tot_ha > %.1f ha, geschikt > %.1f ha, raw_relief > %.1f m (oud bos x BWK x PNV x ecoregio)...",
        min_tot_ha, min_ges_ha, min_relief_m
      ))
      
      r_bwk_vs <- if ("bwk" %in% names(lagen_ruw)) lagen_ruw[["bwk"]] else (master_grid * NA_real_)
      if (is_leeg(r_bwk_vs)) {
        verwerkte_sporen[["bwk"]] <- master_grid * NA_real_
        next
      }
      
      # 1. Rasters veilig uitlijnen op master_grid
      pad_dtm <- get_path("dtm", fallback = here::here("data/input/Raster_Vlaanderen/vlaanderen_dtm_10m.tif"))
      pad_bl  <- get_path("bosleeftijd", fallback = here::here("data/input/Raster_Vlaanderen/vlaanderen_bosleeftijd_10m.tif"))
      pad_pnv <- get_path("pnv", fallback = here::here("data/input/Raster_Vlaanderen/vlaanderen_pnv_10m.tif"))
      pad_eco <- get_path("ecoregio", fallback = here::here("data/input/Raster_Vlaanderen/ecodistrict.tif"))
      
      f_dtm_al <- hulp_align_gdal(pad_dtm, master_grid)
      f_bl_al  <- hulp_align_gdal(pad_bl,  master_grid)
      f_pnv_al <- hulp_align_gdal(pad_pnv, master_grid)
      f_eco_al <- hulp_align_gdal(pad_eco, master_grid)
      
      r_dtm <- terra::rast(f_dtm_al)
      r_bl  <- terra::rast(f_bl_al)
      r_pnv <- terra::rast(f_pnv_al)
      r_eco <- terra::rast(f_eco_al)
      try(terra::set.cats(r_eco, layer = 1, value = NULL), silent = TRUE)
      
      # 2. Geschikte kernpixels (overlap van 4 criteria)
      r_bwk_bin  <- terra::ifel(!is.na(r_bwk_vs) & r_bwk_vs > 0, 1L, NA_integer_)
      r_geschikt <- terra::ifel(r_bl %in% c(1L, 2L, 3L), 1L, NA_integer_) *
        r_bwk_bin *
        terra::ifel(r_pnv %in% c(40L, 43L, 50L, 69L), 1L, NA_integer_) *
        terra::ifel(r_eco %in% 18L:35L, 1L, NA_integer_)
      rm(r_bl, r_pnv, r_eco); unlink(c(f_bl_al, f_pnv_al, f_eco_al))
      
      # 3. Clusters vormen via jouw bestaande grass:r.clump wrapper (8-connectiviteit)
      cl_vs <- clump_fast(r_bwk_bin, diag = TRUE, titel = "clusters_vuursalamander")
      
      # 4. Statistieken per cluster (1x berekenen)
      dt_tot <- data.table::as.data.table(terra::freq(cl_vs))
      data.table::setnames(dt_tot, c("layer", "ID", "count"))
      dt_tot <- dt_tot[!is.na(ID) & ID > 0, .(ID, tot_ha = count * 0.01)]
      
      df_ges <- terra::zonal(r_geschikt, cl_vs, fun = "sum", na.rm = TRUE); colnames(df_ges) <- c("ID", "ges_n")
      df_min <- terra::zonal(r_dtm,      cl_vs, fun = "min", na.rm = TRUE); colnames(df_min) <- c("ID", "raw_min")
      df_max <- terra::zonal(r_dtm,      cl_vs, fun = "max", na.rm = TRUE); colnames(df_max) <- c("ID", "raw_max")
      rm(r_dtm, r_geschikt); unlink(f_dtm_al)
      
      dt_stats <- Reduce(function(a, b) merge(a, b, by = "ID", all.x = TRUE),
                         list(dt_tot,
                              data.table::as.data.table(df_ges)[, ges_ha := ges_n * 0.01][, .(ID, ges_ha)],
                              data.table::as.data.table(df_min),
                              data.table::as.data.table(df_max)))
      dt_stats[, raw_relief := raw_max - raw_min]
      rm(dt_tot, df_ges, df_min, df_max)
      
      # 5. Selectie op drempelwaarden & maskeren
      cl_ok <- dt_stats[!is.na(ID) & tot_ha > min_tot_ha & raw_relief > min_relief_m & ges_ha > min_ges_ha, ID]
      if (length(cl_ok) > 0) {
        r_vs_fin <- terra::mask(r_bwk_vs, terra::ifel(cl_vs %in% as.integer(cl_ok), 1L, NA_integer_))
      } else {
        r_vs_fin <- master_grid * NA_real_
      }
      
      if (!is.null(attr(cl_vs, "tmp_file"))) unlink(attr(cl_vs, "tmp_file"))
      rm(cl_vs, r_bwk_bin, r_bwk_vs, dt_stats); gc(verbose = FALSE)
      
      verwerkte_sporen[["bwk"]] <- r_vs_fin
      message(sprintf("       📊 Na Vuursalamander-analyse (%d complexen): %.2f ha",
                      length(cl_ok), calc_ha_exact(r_vs_fin)))
      next
    }
    
    # ==========================================================================
    # SECTIE 2.2: GENERIEKE HABITAT-OPBOUW & EXCLUSIES (r_huidig is hier altijd gezet)
    # ==========================================================================
    
    # --- B1. LGP-basislaag indien BWK leeg is ---
    lgp_als_basis   <- FALSE
    pad_lgp_actueel <- paths$lgp_landbouw
    if (bestandsnaam %in% c("europesehamster", "cricetuscricetus")) {
      pad_lgp_5j <- get_path("lgp_hamster_5j", fallback = here::here("data/input/Raster_Vlaanderen/lgp_hamster_min2op5jaar_10m.tif"))
      if (file.exists(pad_lgp_5j)) {
        message("       -> Gebruik 5-jarig LGP-rotatieraster (>= 2/5 jaar) voor Europese hamster...")
        pad_lgp_actueel <- pad_lgp_5j
      }
    }
    if (is_leeg(r_huidig) && !is.na(get_param(rij, "LGP_Gewascodes", NA))) {
      lgp_str <- sub("^\\+\\s*", "", trimws(as.character(get_param(rij, "LGP_Gewascodes", NA))))
      codes_v <- trimws(strsplit(lgp_str, "[,; ]+")[[1]])
      codes_v <- codes_v[codes_v != ""]
      message(sprintf("       -> Basislaag initialiseren vanuit LGP-teelten (%s)...", paste(codes_v, collapse = ", ")))
      
      f_lgp_al <- hulp_align_gdal(pad_lgp_actueel, master_grid)
      r_lgp    <- terra::rast(f_lgp_al)
      lgp_cats <- terra::cats(r_lgp)[[1]]
      if (!is.null(lgp_cats) && ncol(lgp_cats) >= 2) {
        kol_id  <- colnames(lgp_cats)[1]
        kol_lbl <- colnames(lgp_cats)[2]
        ok_ids  <- lgp_cats[[kol_id]][trimws(as.character(lgp_cats[[kol_lbl]])) %in% codes_v]
        try(terra::set.cats(r_lgp, layer = 1, value = NULL), silent = TRUE)
        r_huidig <- if (length(ok_ids) > 0) terra::ifel(!is.na(r_lgp) & r_lgp %in% as.integer(ok_ids), 1.0, NA_real_) else (master_grid * NA_real_)
      } else {
        r_huidig <- terra::ifel(!is.na(r_lgp) & r_lgp %in% suppressWarnings(as.integer(codes_v)), 1.0, NA_real_)
      }
      unlink(f_lgp_al); rm(r_lgp)
      lgp_als_basis <- TRUE
      message(sprintf("       📊 Na LGP-initialisatie: %.2f ha", calc_ha_exact(r_huidig)))
    }
    
    # --- B2. GRB waternabijheid ---
    if (isTRUE(as.logical(get_param(rij, "Gebruik_GRB_Water", FALSE)))) {
      water_dist_m <- as.numeric(get_param(rij, "Water_Afstand_m", NA))
      if (!is.na(water_dist_m) && water_dist_m > 0 && !is.null(paths$grb_water) && file.exists(paths$grb_water)) {
        message(sprintf("       -> Afstandsfilter tot open water (<= %dm)...", as.integer(water_dist_m)))
        f_grb_al  <- hulp_align_gdal(paths$grb_water, master_grid)
        r_grb     <- terra::rast(f_grb_al)
        r_grb_bin <- terra::ifel(!is.na(r_grb) & r_grb > 0, 1, NA)
        unlink(f_grb_al); rm(r_grb)
        
        r_wat_tot   <- if ("water_bwk" %in% names(lagen_ruw)) voeg_toe_geclamped(r_grb_bin, lagen_ruw[["water_bwk"]]) else r_grb_bin
        m_water_buf <- maak_nabijheidsmasker(r_wat_tot, water_dist_m, master_grid)
        rm(r_grb_bin, r_wat_tot)
        
        r_huidig <- terra::mask(r_huidig, m_water_buf)
        rm(m_water_buf)
        message(sprintf("       📊 Na waternabijheidsfilter (<= %dm): %.2f ha", as.integer(water_dist_m), calc_ha_exact(r_huidig)))
      }
    }
    
    if (grepl("waterbiotoop_bwk1", tolower(tp_naam))) {
      r_huidig <- terra::ifel(!is.na(r_huidig) & r_huidig >= 0.20, r_huidig, NA_real_)
    }
    
    # --- B3. Akker-exclusie ---
    if (isTRUE(as.logical(get_param(rij, "Filter_Akker", FALSE)))) {
      message("       -> Akker-exclusie toepassen (^b codes uitsluiten)...")
      r_akker_bin <- vul_raster_vanuit_parquet(ds_parquet = ds_parquet, codes_bevat = "b", master_grid = master_grid, waarde_vast = 1)
      if (!is_leeg(r_akker_bin)) r_huidig <- terra::mask(r_huidig, r_akker_bin, inverse = TRUE)
      rm(r_akker_bin)
      message(sprintf("       📊 Na akker-exclusie: %.2f ha", calc_ha_exact(r_huidig)))
    }
    
    # --- B4. Aftrek negatieve types (not_<Type>, uitsluiting, openwater, terril) ---
    types_not <- params_soort %>%
      dplyr::filter(grepl("^not_", tolower(trimws(Type))) | 
                      grepl("_notbwk$", tolower(trimws(Type))) | 
                      (tolower(trimws(Type)) %in% c("openwater", "terril", "uitsluiting") & is.na(MinPatch_ha))) %>%
      dplyr::pull(Type)
    
    not_matches <- types_not[
      tolower(types_not) == paste0("not_", tolower(tp_naam)) |
        tolower(types_not) == gsub("_bwk1$", "_notbwk", tolower(tp_naam)) |
        (tolower(tp_naam) %in% c("voortplanting0", "voortplanting") & tolower(types_not) == "not_eikenbos") |
        (params_soort$Spoor[params_soort$Type %in% types_not] == huidig_spoor)
    ]
    
    r_uitsl_totaal <- NULL
    if (length(not_matches) > 0) {
      for (neg_tp in unique(not_matches)) {
        if (neg_tp %in% names(lagen_ruw) && !is_leeg(lagen_ruw[[neg_tp]])) {
          message(sprintf("       -> Aftrek negatief type '%s' van '%s'...", neg_tp, tp_naam))
          r_neg          <- terra::ifel(is.na(lagen_ruw[[neg_tp]]), 0, lagen_ruw[[neg_tp]])
          r_uitsl_totaal <- voeg_toe_geclamped(r_uitsl_totaal, r_neg)
          r_huidig       <- terra::ifel(terra::clamp(r_huidig - r_neg, 0, 1.0) > 0, terra::clamp(r_huidig - r_neg, 0, 1.0), NA_real_)
          rm(r_neg)
        }
      }
    }
    
    # --- B5. Externe watervlakken, Huet-waterlopen, Maas, VHA & Oevers ---
    if (isTRUE(as.logical(get_param(rij, "Gebruik_Watervlakken_Shp", FALSE))) && !is.null(pad_watervlakken)) {
      message("       -> Externe watervlakken toevoegen...")
      f_wv_al  <- hulp_align_gdal(pad_watervlakken, master_grid)
      r_wv     <- terra::rast(f_wv_al)
      r_wv_bin <- terra::ifel(!is.na(r_wv) & r_wv > 0, 1.0, NA_real_)
      unlink(f_wv_al); rm(r_wv)
      if (!is.null(r_uitsl_totaal) && !is_leeg(r_uitsl_totaal)) {
        r_wv_bin <- terra::ifel(terra::clamp(r_wv_bin - r_uitsl_totaal, 0, 1.0) > 0, terra::clamp(r_wv_bin - r_uitsl_totaal, 0, 1.0), NA_real_)
      }
      r_huidig <- voeg_toe_geclamped(r_huidig, r_wv_bin)
      rm(r_wv_bin)
    }
    
    huet_dist_m <- as.numeric(get_param(rij, "Huet_Afstand_m", NA))
    if (isTRUE(as.logical(get_param(rij, "Gebruik_Huetzones", FALSE))) && (is.na(huet_dist_m) || huet_dist_m <= 0)) {
      huet_lbls <- get_param(rij, "Huet_Labels", NA)
      if (!is.na(huet_lbls) && !is.null(paths$huetzon) && file.exists(paths$huetzon)) {
        huet_str <- tolower(trimws(as.character(huet_lbls)))
        if (huet_str %in% c("alle", "all", ">=1", ">= 1")) {
          message("       -> Alle Huet-waterloopvakken toevoegen (waarde >= 1)...")
          f_huet_al <- hulp_align_gdal(paths$huetzon, master_grid)
          r_huet    <- terra::rast(f_huet_al)
          m_huet    <- terra::ifel(!is.na(r_huet) & r_huet >= 1, 1.0, NA_real_)
          unlink(f_huet_al); rm(r_huet)
          r_huidig  <- voeg_toe_geclamped(r_huidig, m_huet); rm(m_huet)
        } else {
          codes_v <- trimws(strsplit(as.character(huet_lbls), "[,; ]+")[[1]])
          codes_v <- codes_v[codes_v != "" & toupper(codes_v) != "NA"]
          message(sprintf("       -> Huet-waterlopen toevoegen (%s)...", paste(codes_v, collapse = ", ")))
          
          r_hz_orig <- terra::rast(paths$huetzon)
          hz_cats   <- terra::cats(r_hz_orig)[[1]]
          rm(r_hz_orig)
          
          hz_ids <- suppressWarnings(as.integer(codes_v))
          hz_ids <- hz_ids[!is.na(hz_ids)]
          if (!is.null(hz_cats) && nrow(hz_cats) > 0) {
            lbl_kol <- setdiff(names(hz_cats), c("value", "ID"))[1]
            if (!is.na(lbl_kol)) {
              match_ids <- hz_cats[[1]][tolower(trimws(as.character(hz_cats[[lbl_kol]]))) %in% tolower(codes_v)]
              hz_ids    <- unique(c(hz_ids, as.integer(match_ids)))
            }
          }
          
          if (length(hz_ids) > 0) {
            f_huet_al <- hulp_align_gdal(paths$huetzon, master_grid)
            r_huet    <- terra::rast(f_huet_al)
            try(terra::set.cats(r_huet, layer = 1, value = NULL), silent = TRUE)
            m_huet    <- terra::ifel(!is.na(r_huet) & (r_huet %in% hz_ids), 1.0, NA_real_)
            unlink(f_huet_al); rm(r_huet)
            r_huidig  <- voeg_toe_geclamped(r_huidig, m_huet); rm(m_huet)
          }
        }
      }
    }
    
    if (isTRUE(as.logical(get_param(rij, "Gebruik_Maas", FALSE))) && !is.null(paths$maas) && file.exists(paths$maas)) {
      message("       -> Maas toevoegen aan watercomplex...")
      is_vector <- grepl("\\.(shp|gpkg|geojson)$", paths$maas, ignore.case = TRUE)
      if (is_vector) {
        f_maas_rast <- tempfile(fileext = ".tif")
        e <- terra::ext(master_grid)
        qgisprocess::qgis_run_algorithm(
          "gdal:rasterize", INPUT = paths$maas, BURN = 1, UNITS = 1, WIDTH = 10, HEIGHT = 10,
          EXTENT = sprintf("%f,%f,%f,%f", e$xmin, e$xmax, e$ymin, e$ymax),
          NODATA = 255, DATA_TYPE = 0, INIT = 255, OUTPUT = f_maas_rast, .quiet = TRUE
        )
        r_maas_raw <- terra::rast(f_maas_rast)
        r_maas_ok  <- terra::ifel(!is.na(r_maas_raw) & r_maas_raw == 1, 1.0, NA_real_)
        unlink(f_maas_rast); rm(r_maas_raw)
      } else {
        f_maas_al  <- hulp_align_gdal(paths$maas, master_grid)
        r_maas_raw <- terra::rast(f_maas_al)
        r_maas_ok  <- terra::ifel(!is.na(r_maas_raw) & r_maas_raw >= 1, 1.0, NA_real_)
        unlink(f_maas_al); rm(r_maas_raw)
      }
      if (!is.null(r_uitsl_totaal) && !is_leeg(r_uitsl_totaal)) {
        r_maas_ok <- terra::ifel(terra::clamp(r_maas_ok - r_uitsl_totaal, 0, 1.0) > 0, terra::clamp(r_maas_ok - r_uitsl_totaal, 0, 1.0), NA_real_)
      }
      r_huidig <- voeg_toe_geclamped(r_huidig, r_maas_ok)
      rm(r_maas_ok)
    }
    
    if (isTRUE(as.logical(get_param(rij, "Gebruik_VHA", FALSE)))) {
      pad_vha <- get_path("vha_waterlopen")
      if (!is.null(pad_vha)) {
        message("       -> VHA-waterlopen (cat. 0, 1, 2) toevoegen...")
        f_vha_al <- hulp_align_gdal(pad_vha, master_grid)
        r_vha    <- terra::rast(f_vha_al)
        m_vha    <- terra::ifel(!is.na(r_vha) & r_vha > 0, r_vha, NA_real_)
        unlink(f_vha_al); rm(r_vha)
        r_huidig <- voeg_toe_geclamped(r_huidig, m_vha)
        
        if (bestandsnaam %in% c("europesebever", "castorfiber") &&
            !is.null(pad_watervlakken) && file.exists(pad_watervlakken) && !is_leeg(m_vha)) {
          message("       -> Bever-specifiek: watervlakken > 1000 m² binnen 500 m van VHA zoeken...")
          f_wv_al <- hulp_align_gdal(pad_watervlakken, master_grid)
          r_wv    <- terra::rast(f_wv_al)
          m_wv    <- terra::ifel(!is.na(r_wv) & r_wv > 0, r_wv, NA_real_)
          unlink(f_wv_al); rm(r_wv)
          
          if (!is_leeg(m_wv)) {
            m_buf500    <- maak_nabijheidsmasker(m_vha, 500, master_grid)
            r_clumps    <- clump_fast(terra::ifel(!is.na(m_wv), 1L, NA_integer_), diag = TRUE, titel = "cl_bever_wv")
            opp_tbl     <- terra::zonal(m_wv, r_clumps, fun = "sum", na.rm = TRUE)
            geldige_ids <- opp_tbl[opp_tbl[, 2] * 100 > 1000, 1]
            
            if (length(geldige_ids) > 0) {
              r_wv_groot     <- terra::ifel(r_clumps %in% as.integer(geldige_ids), r_clumps, NA_integer_)
              ids_binnen_500 <- unique(na.omit(as.vector(terra::values(terra::mask(r_wv_groot, m_buf500)))))
              if (length(ids_binnen_500) > 0) {
                m_wv_ok  <- terra::ifel(r_clumps %in% as.integer(ids_binnen_500), m_wv, NA_real_)
                r_huidig <- voeg_toe_geclamped(r_huidig, m_wv_ok)
                rm(m_wv_ok)
              }
              rm(r_wv_groot)
            }
            unlink(attr(r_clumps, "tmp_file"))
            rm(r_clumps, m_buf500, opp_tbl)
          }
          rm(m_wv)
        }
        rm(m_vha)
        message(sprintf("       📊 Na toevoegen VHA-hydrografie: %.2f ha", calc_ha_exact(r_huidig)))
      }
    }
    
    min_oever_l <- as.numeric(dplyr::coalesce(
      as.numeric(get_param(rij, "Min_Rand_Lengte_m", NA)),
      as.numeric(get_param(rij, "Min_Oever_Lengte_m", NA)), 0
    ))
    oever_zoom_m <- as.numeric(dplyr::coalesce(
      as.numeric(get_param(rij, "Randzone_Diepte_m", NA)),
      as.numeric(get_param(rij, "Grens_Afstand_m", NA)), 20
    ))
    
    if (!is.na(min_oever_l) && min_oever_l > 0 && is.na(get_param(rij, "Grens_Met_Type", NA)) && 
        !is.null(pad_watervlakken) && file.exists(pad_watervlakken)) {
      message(sprintf("       -> Oeveranalyse: Watergrenzen isoleren en toetsen op >= %dm lengte...", as.integer(min_oever_l)))
      f_cache_oevers <- file.path(paths$dir_cache, sprintf("oevers_gevalideerd_%dm.tif", as.integer(min_oever_l)))
      
      if (file.exists(f_cache_oevers) && !force_overwrite) {
        r_oever_ok <- terra::rast(f_cache_oevers)
      } else {
        f_wv_al   <- hulp_align_gdal(pad_watervlakken, master_grid)
        r_wv      <- terra::rast(f_wv_al)
        r_w       <- terra::ifel(!is.na(r_wv) & r_wv > 0, 1, 0)
        r_l       <- terra::ifel(is.na(r_wv) | r_wv == 0, 1, 0)
        unlink(f_wv_al); rm(r_wv)
        
        f_b1 <- tempfile(fileext = ".tif"); f_b2 <- tempfile(fileext = ".tif")
        bnd_w <- terra::boundaries(r_w, classes = FALSE, inner = TRUE, filename = f_b1, overwrite = TRUE)
        bnd_l <- terra::boundaries(r_l, classes = FALSE, inner = TRUE, filename = f_b2, overwrite = TRUE)
        r_oev_raw <- terra::ifel((bnd_w == 1 | bnd_l == 1), 1, NA)
        unlink(c(f_b1, f_b2)); rm(r_w, r_l, bnd_w, bnd_l)
        
        mask_oev25  <- maak_nabijheidsmasker(r_oev_raw, 25, master_grid)
        cl_oevers   <- clump_fast(mask_oev25, diag = FALSE, titel = "cl_oevers"); rm(mask_oev25)
        cl_oev_only <- terra::mask(cl_oevers, r_oev_raw)
        unlink(attr(cl_oevers, "tmp_file")); rm(r_oev_raw, cl_oevers)
        
        min_pixels_oever <- ceiling(min_oever_l / 10)
        dt_oev <- data.table::as.data.table(terra::freq(cl_oev_only)); setnames(dt_oev, c("layer", "ID", "count"))
        valide_oev_ids <- dt_oev[!is.na(ID) & ID > 0 & count >= min_pixels_oever, ID]; rm(dt_oev)
        
        r_oever_ok <- if (length(valide_oev_ids) > 0) terra::ifel(cl_oev_only %in% as.integer(valide_oev_ids), 1, NA) else (master_grid * NA_real_)
        rm(cl_oev_only)
        terra::writeRaster(r_oever_ok, f_cache_oevers, overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")
      }
      
      if (!is_leeg(r_oever_ok)) {
        mask_zone20 <- maak_nabijheidsmasker(r_oever_ok, oever_zoom_m, master_grid)
        r_huidig    <- terra::mask(r_huidig, mask_zone20)
        rm(mask_zone20)
      } else {
        r_huidig <- master_grid * NA_real_
      }
      rm(r_oever_ok)
      message(sprintf("       📊 Na oeverlijntoets (>= %dm) en %dm oeverstrook: %.2f ha", as.integer(min_oever_l), as.integer(oever_zoom_m), calc_ha_exact(r_huidig)))
    }
    
    # --- B6. LGP Gewassen ---
    lgp_codes <- get_param(rij, "LGP_Gewascodes", NA)
    if (!is.na(lgp_codes) && !lgp_als_basis) {
      lgp_str     <- trimws(as.character(lgp_codes))
      is_additief <- grepl("^\\+", lgp_str)
      if (is_additief) lgp_str <- sub("^\\+\\s*", "", lgp_str)
      codes_v <- strsplit(lgp_str, "[,; ]+")[[1]]
      message(sprintf("       -> LGP-landbouwgewassen %s (%s)...", if (is_additief) "additief toevoegen" else "filteren als doorsnede", paste(codes_v, collapse = ", ")))
      m_lgp    <- haal_categorisch_masker(pad_lgp_actueel, codes_v, master_grid, paths$dir_cache, "lgp")
      r_huidig <- if (is_additief) voeg_toe_geclamped(r_huidig, m_lgp) else terra::mask(r_huidig, m_lgp)
      message(sprintf("       📊 Na LGP-bewerking: %.2f ha", calc_ha_exact(r_huidig)))
    }
    
    # --- B7. Groenkaart integratie & Verbossingsfilter ---
    if (isTRUE(as.logical(get_param(rij, "Gebruik_Groenkaart", FALSE))) && !is.null(paths$groenkaart) && file.exists(paths$groenkaart)) {
      bos_drempel <- as.numeric(get_param(rij, "Groenkaart_Drempel_m2", NA))
      bos_buf_m   <- as.numeric(dplyr::coalesce(
        as.numeric(get_param(rij, "Randzone_Diepte_m", NA)),
        as.numeric(get_param(rij, "Grens_Afstand_m", NA)), 0
      ))
      
      # TAK A: Verbossingsfilter op aaneengesloten clusters
      if (!is.na(bos_drempel) && bos_drempel > 0) {
        message(sprintf("       -> Verbossingsfilter: Boscomplexen >= %d m² uitsluiten (buffer: %dm)...", as.integer(bos_drempel), as.integer(bos_buf_m)))
        f_cache_bos <- file.path(paths$dir_cache, sprintf("masker_bos_%dm2_%dm.tif", as.integer(bos_drempel), as.integer(bos_buf_m)))
        
        if (file.exists(f_cache_bos) && !force_overwrite) {
          m_bos_stoor <- terra::rast(f_cache_bos)
        } else {
          f_gr_al <- hulp_align_gdal(paths$groenkaart, master_grid)
          r_gr    <- terra::rast(f_gr_al)
          r_b1    <- terra::ifel(!is.na(r_gr) & r_gr == 1, 1, NA)
          unlink(f_gr_al); rm(r_gr)
          
          if ("bwkbos" %in% names(lagen_ruw)) {
            r_bwkbos_buiten <- terra::ifel(!is.na(r_huidig), NA, lagen_ruw[["bwkbos"]])
            r_b1            <- terra::cover(terra::ifel(!is.na(r_bwkbos_buiten) & r_bwkbos_buiten > 0, 1, NA), r_b1)
            rm(r_bwkbos_buiten)
          }
          
          cl_b <- clump_fast(r_b1, diag = FALSE, titel = "cl_bos_groot"); rm(r_b1)
          min_cellen_bos <- ceiling(bos_drempel / 100)
          dt_b <- data.table::as.data.table(terra::freq(cl_b)); setnames(dt_b, c("layer", "ID", "count"))
          grote_ids <- dt_b[!is.na(ID) & ID > 0 & count >= min_cellen_bos, ID]; rm(dt_b)
          
          if (length(grote_ids) > 0) {
            r_bos_groot <- terra::ifel(cl_b %in% as.integer(grote_ids), 1, NA)
            m_bos_stoor <- if (bos_buf_m > 0) maak_nabijheidsmasker(r_bos_groot, bos_buf_m, master_grid) else r_bos_groot
            rm(r_bos_groot)
          } else {
            m_bos_stoor <- master_grid * NA_real_
          }
          unlink(attr(cl_b, "tmp_file")); rm(cl_b)
          terra::writeRaster(m_bos_stoor, f_cache_bos, overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")
        }
        r_huidig <- terra::mask(r_huidig, m_bos_stoor, inverse = TRUE)
        message(sprintf("       📊 Na verbossingsfilter (>= %d m² + %dm buffer): %.2f ha", as.integer(bos_drempel), as.integer(bos_buf_m), calc_ha_exact(r_huidig)))
        
        # TAK B: Directe hooggroenuitsluiting
      } else if (!is.na(bos_drempel) && bos_drempel == 0) {
        message("       -> Directe hooggroenuitsluiting (alle bomen klasse 1 uitsluiten)...")
        f_gr_al <- hulp_align_gdal(paths$groenkaart, master_grid)
        r_gr    <- terra::rast(f_gr_al)
        m_bomen <- terra::ifel(!is.na(r_gr) & r_gr == 1, 1, NA)
        unlink(f_gr_al); rm(r_gr)
        
        if (bos_buf_m > 0 && !is_leeg(m_bomen)) {
          m_bomen <- maak_nabijheidsmasker(m_bomen, bos_buf_m, master_grid)
        }
        r_huidig <- terra::mask(r_huidig, m_bomen, inverse = TRUE)
        rm(m_bomen)
        
        if (bestandsnaam %in% c("gladdeslang", "coronellaaustriaca") && !is_leeg(r_huidig)) {
          message("       -> Gladde slang-specifiek: aangrenzend hooggroen binnen 50 m als bosrand toevoegen...")
          f_gr_al2    <- hulp_align_gdal(paths$groenkaart, master_grid)
          r_gr2       <- terra::rast(f_gr_al2)
          r_bomen50   <- terra::ifel(!is.na(r_gr2) & r_gr2 == 1, 1.0, NA_real_)
          unlink(f_gr_al2); rm(r_gr2)
          m_50m       <- maak_nabijheidsmasker(r_huidig, 50, master_grid)
          r_huidig    <- voeg_toe_geclamped(r_huidig, terra::mask(r_bomen50, m_50m))
          rm(r_bomen50, m_50m)
        }
        message(sprintf("       📊 Na directe hooggroenuitsluiting: %.2f ha", calc_ha_exact(r_huidig)))
        
        # TAK C: Additief toevoegen (-1 = alle bomen, -2 = bomenrijen/KLE)
      } else if (!is.na(bos_drempel) && bos_drempel < 0) {
        f_gr_al <- hulp_align_gdal(paths$groenkaart, master_grid)
        r_gr    <- terra::rast(f_gr_al)
        
        if (bos_drempel == -2) {
          message("       -> Groenkaart bomenrijen/KLE (klasse 1 binnen 10m van open groen) additief toevoegen...")
          f_cache_kle <- file.path(paths$dir_cache, "masker_groenkaart_kle_bomen.tif")
          if (file.exists(f_cache_kle) && !force_overwrite) {
            m_bomen_add <- terra::rast(f_cache_kle)
          } else {
            r_b1        <- terra::ifel(!is.na(r_gr) & r_gr == 1, 1, NA)
            r_op        <- terra::ifel(!is.na(r_gr) & (r_gr %in% c(2, 3, 4)), 1, NA)
            m_op10      <- maak_nabijheidsmasker(r_op, 10, master_grid)
            m_bomen_add <- terra::mask(r_b1, m_op10)
            rm(r_b1, r_op, m_op10)
            terra::writeRaster(m_bomen_add, f_cache_kle, overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")
          }
        } else {
          message("       -> Groenkaart klasse 1 (alle bomen/ooibos) additief toevoegen...")
          m_bomen_add <- terra::ifel(!is.na(r_gr) & r_gr == 1, 1.0, NA_real_)
        }
        unlink(f_gr_al); rm(r_gr)
        
        if (!is.null(r_uitsl_totaal) && !is_leeg(r_uitsl_totaal)) {
          m_bomen_add <- terra::ifel(terra::clamp(m_bomen_add - r_uitsl_totaal, 0, 1.0) > 0, terra::clamp(m_bomen_add - r_uitsl_totaal, 0, 1.0), NA_real_)
        }
        if (bestandsnaam %in% c("vermiljoenkever", "cucujuscinnaberinus")) {
          verwerkte_sporen[["bwk_alluviaal_bos"]] <- r_huidig
          verwerkte_sporen[["groenkaart_ooibos"]] <- m_bomen_add
        }
        r_huidig <- voeg_toe_geclamped(r_huidig, m_bomen_add)
        rm(m_bomen_add)
        message(sprintf("       📊 Na additieve Groenkaart-toevoeging: %.2f ha", calc_ha_exact(r_huidig)))
        
        # TAK D: Positieve verificatie
      } else {
        if (bestandsnaam %in% c("eikelmuis", "eliomysquercinus")) {
          message("       -> Positieve verificatie met Groenkaart (>= 2 pixels van 1x1m hooggroen klasse 1 per 10x10m cel)...")
          f_cache_gr2px <- file.path(paths$dir_cache, "masker_groenkaart_10m_min2px_bomen.tif")
          if (file.exists(f_cache_gr2px) && !force_overwrite &&
              terra::compareGeom(suppressWarnings(terra::rast(f_cache_gr2px)), master_grid, stopOnError = FALSE) &&
              !is_leeg(suppressWarnings(terra::rast(f_cache_gr2px)))) {
            m_bos1 <- terra::rast(f_cache_gr2px)
          } else {
            r_gr_src <- terra::rast(paths$groenkaart)
            try(terra::coltab(r_gr_src) <- NULL, silent = TRUE)
            if (round(terra::res(r_gr_src)[1]) == 1) {
              e_mg   <- terra::ext(master_grid)
              e_gr   <- terra::ext(r_gr_src)
              e_werk <- terra::intersect(e_mg, e_gr)
              
              x_cuts    <- round(seq(e_werk$xmin, e_werk$xmax, length.out = 9) / 10) * 10
              x_cuts[1] <- e_werk$xmin; x_cuts[9] <- e_werk$xmax
              
              tegel_bestanden <- character(8)
              for (k in 1:8) {
                f_teg     <- tempfile(fileext = ".tif")
                e_sub     <- terra::ext(x_cuts[k], x_cuts[k + 1], e_werk$ymin, e_werk$ymax)
                r_sub_1m  <- terra::crop(r_gr_src, e_sub, snap = "near")
                r_sub_bin <- terra::ifel(r_sub_1m == 1, 1L, 0L)
                rm(r_sub_1m)
                r_sub_10m <- terra::aggregate(r_sub_bin, fact = 10, fun = "sum", na.rm = TRUE)
                rm(r_sub_bin)
                r_sub_ok  <- terra::ifel(r_sub_10m >= 2, 1L, NA_integer_)
                rm(r_sub_10m)
                terra::writeRaster(r_sub_ok, f_teg, overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")
                rm(r_sub_ok); gc()
                tegel_bestanden[k] <- f_teg
              }
              
              r_mos_10m <- do.call(terra::merge, lapply(tegel_bestanden, terra::rast))
              m_bos1    <- terra::resample(r_mos_10m, master_grid, method = "near")
              m_bos1    <- terra::ifel(!is.na(m_bos1) & m_bos1 == 1, 1L, NA_integer_)
              if (!is_leeg(m_bos1)) {
                terra::writeRaster(m_bos1, f_cache_gr2px, overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")
              }
              unlink(tegel_bestanden); rm(r_mos_10m); gc()
            } else {
              f_gr_al <- hulp_align_gdal(paths$groenkaart, master_grid)
              r_gr    <- terra::rast(f_gr_al)
              m_bos1  <- terra::ifel(!is.na(r_gr) & r_gr == 1, 1L, NA_integer_)
              unlink(f_gr_al); rm(r_gr)
              terra::writeRaster(m_bos1, f_cache_gr2px, overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")
            }
            rm(r_gr_src)
          }
          r_huidig <- terra::mask(r_huidig, m_bos1)
          rm(m_bos1)
          message(sprintf("       📊 Na Groenkaart hooggroen-filter (>= 2m²/cel): %.2f ha", calc_ha_exact(r_huidig)))
        } else {
          message("       -> Positieve verificatie met Groenkaart (strikt klasse 1: opgaand bos)...")
          f_gr_al  <- hulp_align_gdal(paths$groenkaart, master_grid)
          r_gr     <- terra::rast(f_gr_al)
          m_bos1   <- terra::ifel(!is.na(r_gr) & r_gr == 1, 1.0, NA)
          unlink(f_gr_al); rm(r_gr)
          r_huidig <- terra::mask(r_huidig, m_bos1)
          rm(m_bos1)
        }
      }
    }
    
    # ==========================================================================
    # SECTIE 2.3: SOORTSPECIFIEKE VERFIJNINGEN OP r_huidig (vóór bodem/clustering)
    # ==========================================================================
    
    # --- C1. Blauwe kiekendief (wintervogel: 2025 LGP + MAS-openheidskaart) ---
    if (bestandsnaam %in% c("blauwekiekendief_wv", "circuscyaneus_wv") && tolower(trimws(tp_naam)) == "foerageer") {
      message("       -> Blauwe kiekendief (wv): 2025 LGP (hoofdteelt, vanggewassen/nateelt & bufferstroken) + MAS-openheidskaart (HOL=3 & OL=4)...")
      
      lgp_codes_bk <- c(
        34L, 60L, 63L, 81L, 82L, 98L, 601L, 634L, 635L, 643L, 647L, 648L,
        655L, 657L, 658L, 659L, 660L, 661L, 662L, 700L, 721L, 722L, 723L,
        731L, 732L, 744L, 745L, 749L, 955L, 9828L, 9829L, 9831L
      )
      
      f_lgp_bk_cache <- file.path(paths$dir_cache, "lgp_blauwekiekendief_2025_10m.tif")
      if (file.exists(f_lgp_bk_cache) && !force_overwrite &&
          terra::compareGeom(suppressWarnings(terra::rast(f_lgp_bk_cache)), master_grid, stopOnError = FALSE)) {
        message("       -> [CACHE] 2025 LGP-foerageerlaag ingeladen...")
        r_lgp_bk <- terra::rast(f_lgp_bk_cache)
      } else {
        f_shp_lgp <- get_path("lgp_shp", fallback = here::here("data/input/Vector_Bronnen/Landbouwgebruikspercelen_2025_-_Voorlopig_(extractie_23-10-2025).shp"))
        if (is.null(f_shp_lgp) || !file.exists(f_shp_lgp)) {
          stop("❌ 2025 LGP shapefile niet gevonden op: ", f_shp_lgp)
        }
        v_all <- terra::vect(f_shp_lgp)
        sel <- (suppressWarnings(as.integer(v_all$GWSCOD_H))  %in% lgp_codes_bk) |
          (suppressWarnings(as.integer(v_all$GWSCOD_N))  %in% lgp_codes_bk) |
          (suppressWarnings(as.integer(v_all$GWSCOD_N2)) %in% lgp_codes_bk) |
          grepl("ECJ|ECN", v_all$GESP_PM, ignore.case = TRUE)
        
        v_sel    <- v_all[which(sel), ]
        r_lgp_bk <- terra::rasterize(v_sel, master_grid, field = 1L, cover = TRUE)
        r_lgp_bk[r_lgp_bk <= 0] <- NA_real_
        terra::writeRaster(r_lgp_bk, f_lgp_bk_cache, overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")
        rm(v_all, v_sel); gc()
      }
      
      r_huidig <- voeg_toe_geclamped(r_huidig, r_lgp_bk)
      message(sprintf("       📊 Na fusie BWK + 2025 LGP: %.2f ha", calc_ha_exact(r_huidig)))
      
      f_open <- get_path("mas_openheid", fallback = here::here("data/input/Raster_Vlaanderen/openness300m_chm_res25_c300_mean_vlaanderen_classified.tif"))
      if (is.null(f_open) || !file.exists(f_open)) {
        stop("❌ MAS-openheidskaart niet gevonden op: ", f_open)
      }
      f_cache_open <- file.path(paths$dir_cache, "masker_mas_openheid_3_4_10m.tif")
      if (file.exists(f_cache_open) && !force_overwrite &&
          terra::compareGeom(suppressWarnings(terra::rast(f_cache_open)), master_grid, stopOnError = FALSE)) {
        m_open_bk <- terra::rast(f_cache_open)
      } else {
        r_open_10m <- terra::resample(terra::rast(f_open), master_grid, method = "near")
        m_open_bk  <- terra::ifel(!is.na(r_open_10m) & (r_open_10m %in% c(3L, 4L)), 1L, NA_integer_)
        rm(r_open_10m)
        terra::writeRaster(m_open_bk, f_cache_open, overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")
      }
      
      r_huidig <- terra::mask(r_huidig, m_open_bk)
      rm(r_lgp_bk, m_open_bk); gc()
      message(sprintf("       📊 Na MAS-openheidsfilter (HOL=3 & OL=4): %.2f ha", calc_ha_exact(r_huidig)))
    }
    
    # --- C2a. Amfibieën algemeen: kleine watervlakken (<= 0.40 ha op 5 m) + Boomkikker 500 m ---
    if (is_amfibie_all && huidig_spoor == "A" && !is.null(pad_watervlakken)) {
      message("       -> Amfibie-specifiek: kleine watervlakken (<= 0.40 ha op 5m) toevoegen...")
      f_wv_al <- hulp_align_gdal(pad_watervlakken, master_grid)
      r_wv    <- terra::rast(f_wv_al)
      m_wv    <- terra::ifel(!is.na(r_wv) & r_wv > 0, r_wv, NA_real_)
      unlink(f_wv_al); rm(r_wv)
      
      if (!is_leeg(m_wv)) {
        res_wv_all <- cluster_filter_universeel(m_wv, m_wv, min_opp_ha = 0, afstand_m = 5, werkelijk = TRUE)
        cl_wv      <- res_wv_all$clusters
        df_wv      <- terra::zonal(m_wv, cl_wv, fun = "sum", na.rm = TRUE)
        ok_wv_ids  <- df_wv[df_wv[, 2] * 0.01 <= 0.40, 1]
        if (length(ok_wv_ids) > 0) {
          m_wv_klein <- terra::mask(m_wv, cl_wv %in% as.integer(ok_wv_ids))
          r_huidig   <- voeg_toe_geclamped(r_huidig, m_wv_klein)
          rm(m_wv_klein)
        }
        rm(res_wv_all, cl_wv, df_wv)
      }
      rm(m_wv)
    }
    
    if (bestandsnaam %in% c("boomkikker", "hylaarborea") &&
        huidig_spoor == "B" && "landbiotoop_hms" %in% names(lagen_ruw) && "landbiotoop_k" %in% names(lagen_ruw)) {
      message("       -> Boomkikker-specifiek: struweel (k) en kruidenlaag (hms) wederzijds koppelen binnen 500 m...")
      res_bk500 <- hulp_wederzijdse_koppeling(
        laag_a = lagen_ruw[["landbiotoop_hms"]], laag_b = lagen_ruw[["landbiotoop_k"]],
        dist_a_m = 500, dist_b_m = 500, master_grid = master_grid
      )
      r_huidig <- voeg_toe_geclamped(res_bk500$laag_a_gekoppeld, res_bk500$laag_b_gekoppeld)
      rm(res_bk500)
    }
    
    # --- C2b. Knoflookpad: Soilmap-filter (Z/S/X of OB/OE, zonder ondiepe storende substraten) ---
    if (is_knoflookpad && tolower(trimws(tp_naam)) == "landbiotoop_bwk" && !is_leeg(r_huidig)) {
      message("       -> Knoflookpad-specifiek: bodemkaart filteren (Z/S/X of OB/OE, zonder ondiep substraat l-/s-/v-/w-/(v)/v)...")
      f_cache_soil_kp <- file.path(paths$dir_cache, "masker_knoflookpad_soilmap_10m.tif")
      
      if (file.exists(f_cache_soil_kp) && !force_overwrite &&
          terra::compareGeom(suppressWarnings(terra::rast(f_cache_soil_kp)), master_grid, stopOnError = FALSE)) {
        m_soil_kp <- terra::rast(f_cache_soil_kp)
      } else {
        pad_soil <- get_path("soilmap_simple", "soilmap",
                             fallback = here::here("data/input/Vector_Bronnen/soilmap_simple.gpkg"))
        if (is.null(pad_soil) || !file.exists(pad_soil)) {
          stop("❌ soilmap_simple.gpkg niet gevonden op: ", pad_soil)
        }
        v_soil  <- terra::vect(pad_soil)
        tex_ok  <- trimws(as.character(v_soil$bsm_mo_tex)) %in% c("Z", "S", "X")
        uni_ok  <- trimws(as.character(v_soil$bsm_mo_soilunitype)) %in% c("OB", "OE")
        sub_bad <- trimws(as.character(v_soil$bsm_mo_substr)) %in% c("l-", "s-", "v-", "w-", "(v)", "v")
        sub_bad[is.na(sub_bad)] <- FALSE
        
        v_soil_ok <- v_soil[which((tex_ok | uni_ok) & !sub_bad), ]
        m_soil_kp <- terra::rasterize(v_soil_ok, master_grid, field = 1L)
        terra::writeRaster(m_soil_kp, f_cache_soil_kp, overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")
        rm(v_soil, v_soil_ok); gc()
      }
      
      r_huidig <- terra::mask(r_huidig, m_soil_kp)
      rm(m_soil_kp)
      message(sprintf("       📊 Na Knoflookpad bodemkaart-filter: %.2f ha", calc_ha_exact(r_huidig)))
    }
    
    # --- C2c. Vroedmeesterpad: Hellingfilter (> 4°, clusters >= 0.15 ha + 50m) op grasland & ur ---
    if (is_vroedmeester && tolower(trimws(tp_naam)) == "landbiotoop_bwk" && !is_leeg(r_huidig)) {
      message("       -> Vroedmeesterpad-specifiek: algemeen grasland (hpr, hu, 6510, sg) en bebouwing (ur) beperken tot hellingzone (> 4°) of stenige structuren...")
      
      f_cache_hel50 <- file.path(paths$dir_cache, "masker_helling_4gr_cl015_50m.tif")
      if (file.exists(f_cache_hel50) && !force_overwrite &&
          terra::compareGeom(suppressWarnings(terra::rast(f_cache_hel50)), master_grid, stopOnError = FALSE)) {
        m_hel50 <- terra::rast(f_cache_hel50)
      } else {
        pad_hel <- get_path("helling_4gr", "hellingen", "helling",
                            fallback = here::here("data/input/Raster_Vlaanderen/vliegend_hert_4gr_DTMVLII_10m_comp.tif"))
        if (is.null(pad_hel) || !file.exists(pad_hel)) {
          stop("❌ Hellingraster niet gevonden op: ", pad_hel)
        }
        f_hel_al  <- hulp_align_gdal(pad_hel, master_grid)
        r_hel_raw <- terra::rast(f_hel_al)
        r_hel_bin <- terra::ifel(!is.na(r_hel_raw) & r_hel_raw == 1, 0.01, NA_real_)
        unlink(f_hel_al); rm(r_hel_raw)
        
        r_hel_cl <- cluster_filter_universeel(r_hel_bin, r_hel_bin, min_opp_ha = 0.15, afstand_m = 20, werkelijk = TRUE)$raster
        rm(r_hel_bin)
        m_hel50  <- if (!is_leeg(r_hel_cl)) maak_nabijheidsmasker(r_hel_cl, 50, master_grid) else (master_grid * NA_integer_)
        rm(r_hel_cl)
        terra::writeRaster(m_hel50, f_cache_hel50, overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")
      }
      
      r_stenig_vp <- vul_raster_vanuit_parquet(
        ds_parquet  = ds_parquet,
        codes_bevat = c("kc", "kt", "kw", "kr", "kh", "khw", "kj", "kp", "sz"),
        master_grid = master_grid,
        waarde_vast = 1
      )
      m_stenig50 <- if (!is_leeg(r_stenig_vp)) maak_nabijheidsmasker(r_stenig_vp, 50, master_grid) else (master_grid * NA_integer_)
      rm(r_stenig_vp)
      
      m_vp_relief <- terra::ifel((!is.na(m_hel50) & m_hel50 == 1) | (!is.na(m_stenig50) & m_stenig50 == 1), 1L, NA_integer_)
      rm(m_hel50, m_stenig50)
      
      r_te_filteren <- vul_raster_vanuit_parquet(
        ds_parquet  = ds_parquet,
        codes_bevat = c("hpr", "hu", "6510", "sg", "ur"),
        master_grid = master_grid,
        waarde_vast = 1
      )
      if (!is_leeg(r_te_filteren)) {
        m_filt_bin <- terra::ifel(!is.na(r_te_filteren) & r_te_filteren > 0, 1L, NA_integer_)
        r_overig   <- terra::mask(r_huidig, m_filt_bin, inverse = TRUE)
        r_filt_ok  <- terra::mask(terra::mask(r_huidig, m_filt_bin), m_vp_relief)
        r_huidig   <- voeg_toe_geclamped(r_overig, r_filt_ok)
        rm(m_filt_bin, r_overig, r_filt_ok)
      }
      rm(r_te_filteren, m_vp_relief); gc()
      message(sprintf("       📊 Na Vroedmeesterpad relief- en structuurfilter (grasland & ur): %.2f ha", calc_ha_exact(r_huidig)))
    }
    
    # --- C2d. Veldkrekel: Bodemtextuurfilter (zandige & licht zandlemige bodems: Z, S, P, X, OB, OE) ---
    if (bestandsnaam %in% c("veldkrekel", "grylluscampestris") &&
        tolower(trimws(tp_naam)) %in% c("bwk", "hp_droog") && !is_leeg(r_huidig)) {
      message("       -> Veldkrekel-specifiek: bodemkaart filteren op zandige/licht zandlemige bodems (Z, S, P, X, OB, OE)...")
      f_cache_soil_vk <- file.path(paths$dir_cache, "masker_veldkrekel_soilmap_ZSP_10m.tif")
      
      if (file.exists(f_cache_soil_vk) && !force_overwrite &&
          terra::compareGeom(suppressWarnings(terra::rast(f_cache_soil_vk)), master_grid, stopOnError = FALSE)) {
        m_soil_vk <- terra::rast(f_cache_soil_vk)
      } else {
        pad_soil <- get_path("soilmap_simple", "soilmap",
                             fallback = here::here("data/input/Vector_Bronnen/soilmap_simple.gpkg"))
        if (is.null(pad_soil) || !file.exists(pad_soil)) {
          stop("❌ soilmap_simple.gpkg niet gevonden op: ", pad_soil)
        }
        v_soil    <- terra::vect(pad_soil)
        tex_ok    <- trimws(as.character(v_soil$bsm_mo_tex)) %in% c("Z", "S", "P", "X")
        uni_ok    <- trimws(as.character(v_soil$bsm_mo_soilunitype)) %in% c("OB", "OE")
        v_soil_ok <- v_soil[which(tex_ok | uni_ok), ]
        m_soil_vk <- terra::rasterize(v_soil_ok, master_grid, field = 1L)
        terra::writeRaster(m_soil_vk, f_cache_soil_vk, overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")
        rm(v_soil, v_soil_ok); gc()
      }
      
      r_huidig <- terra::mask(r_huidig, m_soil_vk)
      rm(m_soil_vk)
      message(sprintf("       📊 Na Veldkrekel bodemtextuurfilter (Z/S/P/X/OB/OE): %.2f ha", calc_ha_exact(r_huidig)))
    }
    
    # --- C2e. Stromend-waterlibellen: Zandbodem (Z/S/P/X), bos+wei-mozaïek & VMM-waterkwaliteit ---
    if (bestandsnaam %in% c("gewonebronlibel", "cordulegasterboltonii",
                            "rivierrombout", "gomphusflavipes",
                            "gaffellibel", "ophiogomphuscecilia") && !is_leeg(r_huidig)) {
      
      # 1. Optionele VMM-waterkwaliteitslaag op het water-spoor (indien aanwezig in data/input)
      if (huidig_spoor == "A") {
        pad_vmm <- get_path("vmm_waterkwaliteit", "waterkwaliteit", "vmm",
                            fallback = here::here("data/input/Raster_Vlaanderen/vlaanderen_vmm_waterkwaliteit_10m.tif"))
        if (!is.null(pad_vmm) && file.exists(pad_vmm)) {
          message("       -> VMM-waterkwaliteitsfilter toepassen (enkel goede/zeer goede kwaliteit)...")
          f_vmm_al <- hulp_align_gdal(pad_vmm, master_grid)
          r_vmm    <- terra::rast(f_vmm_al)
          m_vmm_ok <- terra::ifel(!is.na(r_vmm) & r_vmm == 1, 1L, NA_integer_)
          unlink(f_vmm_al); rm(r_vmm)
          r_huidig <- terra::mask(r_huidig, m_vmm_ok)
          rm(m_vmm_ok)
          message(sprintf("       📊 Na VMM-waterkwaliteitsfilter: %.2f ha", calc_ha_exact(r_huidig)))
        }
      }
      
      # 2. Zandige bodemcontext (Z/S/P/X) voor Rivierrombout (land) en Gaffellibel (water <= 50m)
      if ((bestandsnaam %in% c("rivierrombout", "gomphusflavipes") && tolower(trimws(tp_naam)) == "landbiotoop_bwk") ||
          (bestandsnaam %in% c("gaffellibel", "ophiogomphuscecilia") && huidig_spoor == "A")) {
        f_cache_soil_zsp <- file.path(paths$dir_cache, "masker_veldkrekel_soilmap_ZSP_10m.tif")
        if (!file.exists(f_cache_soil_zsp)) {
          pad_soil <- get_path("soilmap_simple", "soilmap",
                               fallback = here::here("data/input/Vector_Bronnen/soilmap_simple.gpkg"))
          if (!is.null(pad_soil) && file.exists(pad_soil)) {
            v_soil    <- terra::vect(pad_soil)
            tex_ok    <- trimws(as.character(v_soil$bsm_mo_tex)) %in% c("Z", "S", "P", "X")
            uni_ok    <- trimws(as.character(v_soil$bsm_mo_soilunitype)) %in% c("OB", "OE")
            m_soil_z  <- terra::rasterize(v_soil[which(tex_ok | uni_ok), ], master_grid, field = 1L)
            terra::writeRaster(m_soil_z, f_cache_soil_zsp, overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")
            rm(v_soil, m_soil_z); gc()
          }
        }
        if (file.exists(f_cache_soil_zsp)) {
          m_zsp <- terra::rast(f_cache_soil_zsp)
          if (bestandsnaam %in% c("gaffellibel", "ophiogomphuscecilia")) {
            m_zsp <- maak_nabijheidsmasker(m_zsp, 50, master_grid)
          }
          r_huidig <- terra::mask(r_huidig, m_zsp)
          rm(m_zsp)
          message(sprintf("       📊 Na zandbodemfilter (Z/S/P/X): %.2f ha", calc_ha_exact(r_huidig)))
        }
      }
      
      # 3. Gaffellibel: landbiotoop moet afwisseling van bos (>= 20%) én weiland/grasland (>= 20%) bevatten
      if (bestandsnaam %in% c("gaffellibel", "ophiogomphuscecilia") &&
          tolower(trimws(tp_naam)) == "landbiotoop_bwk" && !is.null(paths$groenkaart) && file.exists(paths$groenkaart)) {
        res_gf <- cluster_filter_universeel(r_huidig, r_huidig, min_opp_ha = 5.0, afstand_m = 50, werkelijk = TRUE)
        cl_gf  <- res_gf$clusters
        if (!is_leeg(cl_gf)) {
          f_gr_al <- hulp_align_gdal(paths$groenkaart, master_grid)
          r_gr    <- terra::rast(f_gr_al)
          r_bos_b <- terra::ifel(!is.na(r_gr) & r_gr == 1, 1.0, 0.0)
          r_wei_b <- terra::ifel(!is.na(r_gr) & (r_gr %in% c(2, 3)), 1.0, 0.0)
          unlink(f_gr_al); rm(r_gr)
          
          df_tot <- terra::zonal(res_gf$raster, cl_gf, fun = "sum", na.rm = TRUE); colnames(df_tot) <- c("ID", "s_tot")
          df_bos <- terra::zonal(r_bos_b,       cl_gf, fun = "sum", na.rm = TRUE); colnames(df_bos) <- c("ID", "s_bos")
          df_wei <- terra::zonal(r_wei_b,       cl_gf, fun = "sum", na.rm = TRUE); colnames(df_wei) <- c("ID", "s_wei")
          rm(r_bos_b, r_wei_b)
          
          dt_gf <- Reduce(function(x, y) merge(x, y, by = "ID", all.x = TRUE),
                          list(data.table::as.data.table(df_tot), data.table::as.data.table(df_bos), data.table::as.data.table(df_wei)))
          ok_gf <- dt_gf[!is.na(ID) & ID > 0 & (s_bos / s_tot) >= 0.20 & (s_wei / s_tot) >= 0.20, ID]
          r_huidig <- if (length(ok_gf) > 0) terra::mask(res_gf$raster, cl_gf %in% as.integer(ok_gf)) else (master_grid * NA_real_)
          rm(df_tot, df_bos, df_wei, dt_gf)
        }
        if (!is.null(attr(cl_gf, "tmp_file"))) unlink(attr(cl_gf, "tmp_file"))
        rm(res_gf, cl_gf)
        message(sprintf("       📊 Na Gaffellibel bos+wei-mozaïekfilter (>= 20%% bos & >= 20%% wei): %.2f ha", calc_ha_exact(r_huidig)))
      }
    }
    
    # --- C3. Vermiljoenkever (gladde beukenbossen fa/fb/fe/fs uitsluiten) ---
    if (bestandsnaam %in% c("vermiljoenkever", "cucujuscinnaberinus") && tolower(trimws(tp_naam)) == "voortplanting") {
      message("       -> Vermiljoenkever-specifiek: gladde beukenbossen (fa, fb, fe, fs) uitsluiten...")
      r_beuk <- vul_raster_vanuit_parquet(
        ds_parquet  = ds_parquet,
        codes_bevat = c("fa", "fb", "fe", "fs"),
        master_grid = master_grid,
        waarde_vast = 1
      )
      if (!is_leeg(r_beuk)) {
        r_b_neg        <- terra::ifel(is.na(r_beuk), 0, r_beuk)
        r_uitsl_totaal <- voeg_toe_geclamped(r_uitsl_totaal, r_b_neg)
        r_huidig       <- terra::ifel(terra::clamp(r_huidig - r_b_neg, 0, 1.0) > 0, terra::clamp(r_huidig - r_b_neg, 0, 1.0), NA_real_)
        for (sub_nm in intersect(c("bwk_alluviaal_bos", "groenkaart_ooibos"), names(verwerkte_sporen))) {
          verwerkte_sporen[[sub_nm]] <- terra::ifel(terra::clamp(verwerkte_sporen[[sub_nm]] - r_b_neg, 0, 1.0) > 0,
                                                    terra::clamp(verwerkte_sporen[[sub_nm]] - r_b_neg, 0, 1.0), NA_real_)
        }
        rm(r_b_neg)
      }
      rm(r_beuk)
      message(sprintf("       📊 Na uitsluiting gladde beukenbossen: %.2f ha", calc_ha_exact(r_huidig)))
    }
    
    # --- C4. Vliegend hert ---
    if (bestandsnaam %in% c("vliegendhert", "lucanuscervus") && tolower(trimws(tp_naam)) == "voortplanting") {
      message("       -> Vliegend hert-filter: loofbosranden (50m) + hooggroen in woonwijken/parken/houtkanten/boomgaarden op droge hellende oud-bosregio's...")
      
      f_gr_al   <- hulp_align_gdal(paths$groenkaart, master_grid)
      r_gr      <- terra::rast(f_gr_al)
      r_gr_hoog <- terra::ifel(!is.na(r_gr) & r_gr == 1, 1.0, NA_real_)
      r_gr_open <- terra::ifel(!is.na(r_gr) & (r_gr %in% c(2, 3, 4)), 1.0, NA_real_)
      unlink(f_gr_al); rm(r_gr)
      
      r_nb_broek <- vul_raster_vanuit_parquet(
        ds_parquet  = ds_parquet,
        codes_bevat = c("pa", "pi", "pm", "pp", "rbbppm", "vm", "91E0", "vn", "vo", "vt", "91D0"),
        master_grid = master_grid,
        waarde_vast = 1
      )
      if (!is_leeg(r_nb_broek)) {
        r_gr_hoog <- terra::mask(r_gr_hoog, terra::ifel(!is.na(r_nb_broek) & r_nb_broek > 0, 1L, NA_integer_), inverse = TRUE)
      }
      rm(r_nb_broek)
      
      pad_ob  <- get_path("bosleeftijd", "oudbos", "oud_bos", fallback = here::here("data/input/Raster_Vlaanderen/vlaanderen_bosleeftijd_10m.tif"))
      pad_hel <- get_path("helling_4gr", "hellingen", "helling", fallback = here::here("data/input/Raster_Vlaanderen/vliegend_hert_4gr_DTMVLII_10m_comp.tif"))
      
      m_ob1000 <- master_grid * NA_integer_
      m_ob2000 <- master_grid * NA_integer_
      if (!is.null(pad_ob) && file.exists(pad_ob)) {
        paths$bosleeftijd <- pad_ob
        m_ob1000 <- maak_oudbos_continuiteit_masker(1000, master_grid, paths, force_overwrite)
        m_ob2000 <- maak_oudbos_continuiteit_masker(2000, master_grid, paths, force_overwrite)
      }
      
      m_hel1000 <- master_grid * NA_integer_
      if (!is.null(pad_hel) && file.exists(pad_hel)) {
        f_cache_h10 <- file.path(paths$dir_cache, "masker_helling_4gr_1000m.tif")
        if (file.exists(f_cache_h10) && !force_overwrite &&
            terra::compareGeom(suppressWarnings(terra::rast(f_cache_h10)), master_grid, stopOnError = FALSE)) {
          m_hel1000 <- terra::rast(f_cache_h10)
        } else {
          f_hel_al  <- hulp_align_gdal(pad_hel, master_grid)
          r_hel_raw <- terra::rast(f_hel_al)
          r_hel_bin <- terra::ifel(!is.na(r_hel_raw) & r_hel_raw == 1, 1L, NA_integer_)
          unlink(f_hel_al); rm(r_hel_raw)
          m_hel1000 <- maak_nabijheidsmasker(r_hel_bin, 1000, master_grid)
          rm(r_hel_bin)
          terra::writeRaster(m_hel1000, f_cache_h10, overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")
        }
      }
      
      r_hoog_p1 <- r_gr_hoog
      if (!is_leeg(m_ob1000) && !is_leeg(m_hel1000)) {
        r_hoog_p1 <- terra::mask(r_hoog_p1, terra::ifel((!is.na(m_ob1000) & m_ob1000 == 1L) & (!is.na(m_hel1000) & m_hel1000 == 1L), 1L, NA_integer_))
      }
      r_bossen3 <- cluster_filter_universeel(r_hoog_p1, r_hoog_p1, min_opp_ha = 10.0, afstand_m = 50, werkelijk = TRUE)$raster
      r_open1   <- cluster_filter_universeel(r_gr_open, r_gr_open, min_opp_ha = 2.5,  afstand_m = 50, werkelijk = TRUE)$raster
      rm(r_hoog_p1, r_gr_open); gc()
      
      r_pijler_bosrand <- master_grid * NA_real_
      if (!is_leeg(r_bossen3) && !is_leeg(r_open1)) {
        m_open10   <- maak_nabijheidsmasker(r_open1, 10, master_grid)
        m_bos10    <- maak_nabijheidsmasker(r_bossen3, 10, master_grid)
        r_bosrand  <- voeg_toe_geclamped(terra::mask(r_bossen3, m_open10), terra::mask(r_open1, m_bos10))
        rm(m_open10, m_bos10, r_open1)
        
        r_leef2    <- cluster_filter_universeel(r_bosrand, r_bosrand, min_opp_ha = 0.20, afstand_m = 15, werkelijk = TRUE)$raster
        if (!is_leeg(r_leef2)) {
          m_rand50         <- maak_nabijheidsmasker(r_leef2, 50, master_grid)
          r_bosrand3       <- terra::mask(r_bossen3, m_rand50)
          r_pijler_bosrand <- voeg_toe_geclamped(r_bosrand, r_bosrand3)
          rm(m_rand50, r_bosrand3)
        }
        rm(r_bosrand, r_leef2)
      } else {
        rm(r_open1)
      }
      rm(r_bossen3); gc()
      
      r_hoog_p2 <- r_gr_hoog
      if (!is_leeg(m_ob2000) && !is_leeg(m_hel1000)) {
        r_hoog_p2 <- terra::mask(r_hoog_p2, terra::ifel((!is.na(m_ob2000) & m_ob2000 == 1L) & (!is.na(m_hel1000) & m_hel1000 == 1L), 1L, NA_integer_))
      }
      rm(r_gr_hoog, m_ob1000, m_ob2000, m_hel1000); gc()
      
      r_vh_kle <- vul_raster_vanuit_parquet(
        ds_parquet  = ds_parquet,
        codes_bevat = c("ua", "ur", "ut", "kp", "kp+", "kpk", "kj", "kj+", "kh", "kh+", "kb", "kb+", "kt", "kw", "k", "qa", "qs", "qe", "qf"),
        master_grid = master_grid,
        waarde_vast = 1
      )
      r_pijler_kle <- master_grid * NA_real_
      if (!is_leeg(r_hoog_p2) && !is_leeg(r_vh_kle)) {
        r_kle_hoog <- terra::mask(r_hoog_p2, terra::ifel(!is.na(r_vh_kle) & r_vh_kle > 0, 1L, NA_integer_))
        r_kle_cl   <- cluster_filter_universeel(r_kle_hoog, r_kle_hoog, min_opp_ha = 0.5, afstand_m = 50, werkelijk = TRUE)$raster
        if (!is_leeg(r_kle_cl)) {
          r_pijler_kle <- terra::ifel(!is.na(maak_nabijheidsmasker(r_kle_cl, 10, master_grid)), 1.0, NA_real_)
        }
        rm(r_kle_hoog, r_kle_cl)
      }
      rm(r_hoog_p2, r_vh_kle); gc()
      
      r_comb_vh <- voeg_toe_geclamped(r_pijler_bosrand, r_pijler_kle)
      if (!is_leeg(r_comb_vh)) {
        r_huidig <- sluit_habitat_vlakken(r_comb_vh, 15, master_grid, buffer_waarde = 0.5)
      } else {
        r_huidig <- master_grid * NA_real_
      }
      
      verwerkte_sporen[["bwk_bosrand"]]   <- r_pijler_bosrand
      verwerkte_sporen[["hooggroen_kle"]] <- r_pijler_kle
      rm(r_pijler_bosrand, r_pijler_kle, r_comb_vh); gc()
      message(sprintf("       📊 Na Vliegend hert-analyse (bosranden + woonwijken/parken/KLE/boomgaarden): %.2f ha", calc_ha_exact(r_huidig)))
    }
    
    # --- C5. Juchtleerkever ---
    if (bestandsnaam %in% c("juchtleerkever", "osmodermaeremita") && tolower(trimws(tp_naam)) == "voortplanting") {
      message("       -> Juchtleerkever-filter: historische continuïteit (LU continuity 2022) + parken, oude bosranden, hoogstamboomgaarden & gebufferde houtkanten...")
      
      pad_hist <- get_path("lu_continuity", "historisch_landgebruik", fallback = here::here("data/input/Raster_Vlaanderen/LU continuity_2022_M3.sdat"))
      f_cache_hist_bos <- file.path(paths$dir_cache, "masker_juchtleer_hist_bos_boomgaard_v2.tif")
      f_cache_hist_oud <- file.path(paths$dir_cache, "masker_juchtleer_hist_oud_cultuur_v2.tif")
      
      if (file.exists(f_cache_hist_bos) && file.exists(f_cache_hist_oud) && !force_overwrite &&
          terra::compareGeom(suppressWarnings(terra::rast(f_cache_hist_bos)), master_grid, stopOnError = FALSE)) {
        m_hist_bos_bg <- terra::rast(f_cache_hist_bos)
        m_hist_oud_cl <- terra::rast(f_cache_hist_oud)
      } else {
        if (is.null(pad_hist) || !file.exists(pad_hist)) {
          stop("❌ Historisch landgebruik (.sdat) niet gevonden op: ", pad_hist)
        }
        r_hist_raw <- terra::rast(pad_hist)
        try(terra::coltab(r_hist_raw) <- NULL, silent = TRUE)
        try(terra::set.cats(r_hist_raw, layer = 1, value = NULL), silent = TRUE)
        
        if (!terra::compareGeom(r_hist_raw, master_grid, stopOnError = FALSE)) {
          f_hist_al  <- hulp_align_gdal(pad_hist, master_grid)
          r_hist_raw <- terra::rast(f_hist_al)
          try(terra::coltab(r_hist_raw) <- NULL, silent = TRUE)
          try(terra::set.cats(r_hist_raw, layer = 1, value = NULL), silent = TRUE)
        }
        
        codes_bos_bg <- c(3300L, 3330L, 3333L, 8800L, 8880L, 8888L)
        m_hist_bos_bg <- terra::ifel(!is.na(r_hist_raw) & (r_hist_raw %in% codes_bos_bg), 1L, NA_integer_)
        
        codes_oud_cult <- c(1110L, 1111L, 3300L, 3330L, 3333L, 4440L, 4444L, 8800L, 8880L, 8888L)
        m_hist_oud_cl  <- terra::ifel(!is.na(r_hist_raw) & (r_hist_raw %in% codes_oud_cult), 1L, NA_integer_)
        
        terra::writeRaster(m_hist_bos_bg, f_cache_hist_bos, overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")
        terra::writeRaster(m_hist_oud_cl, f_cache_hist_oud, overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")
        rm(r_hist_raw); gc()
      }
      
      f_gr_al   <- hulp_align_gdal(paths$groenkaart, master_grid)
      r_gr      <- terra::rast(f_gr_al)
      r_gr_hoog <- terra::ifel(!is.na(r_gr) & r_gr == 1, 1.0, NA_real_)
      r_gr_open <- terra::ifel(!is.na(r_gr) & (r_gr %in% c(2, 3, 4)), 1.0, NA_real_)
      unlink(f_gr_al); rm(r_gr)
      
      r_uitsl_bos <- vul_raster_vanuit_parquet(
        ds_parquet  = ds_parquet,
        codes_bevat = c("pa", "pi", "pm", "pp", "rbbppm", "vm", "91E0", "vn", "vo", "vt", "91D0", "l", "lh"),
        master_grid = master_grid,
        waarde_vast = 1
      )
      r_loof_hoog <- r_gr_hoog
      if (!is_leeg(r_uitsl_bos)) {
        r_loof_hoog <- terra::mask(r_loof_hoog, terra::ifel(!is.na(r_uitsl_bos) & r_uitsl_bos > 0, 1L, NA_integer_), inverse = TRUE)
      }
      rm(r_uitsl_bos)
      
      m_open15     <- maak_nabijheidsmasker(r_gr_open, 15, master_grid)
      r_rand_open  <- terra::mask(r_loof_hoog, m_open15)
      m_rand30     <- maak_nabijheidsmasker(r_rand_open, 30, master_grid)
      r_bosrand_jl <- terra::mask(r_loof_hoog, m_rand30)
      rm(m_open15, r_rand_open, m_rand30, r_gr_open)
      
      r_park_bwk <- vul_raster_vanuit_parquet(
        ds_parquet  = ds_parquet,
        codes_bevat = c("kp", "kp+", "kpk", "kpk+", "ua"),
        master_grid = master_grid,
        waarde_vast = 1
      )
      r_park_en_bosrand <- voeg_toe_geclamped(r_bosrand_jl, terra::mask(r_loof_hoog, terra::ifel(!is.na(r_park_bwk) & r_park_bwk > 0, 1L, NA_integer_)))
      r_kern_hist       <- terra::mask(r_park_en_bosrand, m_hist_bos_bg)
      rm(r_bosrand_jl, r_park_bwk, r_park_en_bosrand, r_loof_hoog); gc()
      
      r_kj_all  <- vul_raster_vanuit_parquet(ds_parquet = ds_parquet, codes_bevat = c("kj", "kj+"), master_grid = master_grid, waarde_vast = 1)
      r_kj_plus <- vul_raster_vanuit_parquet(ds_parquet = ds_parquet, codes_bevat = c("kj+"), master_grid = master_grid, waarde_vast = 1)
      r_bg_hist <- terra::mask(terra::mask(r_gr_hoog, terra::ifel(!is.na(r_kj_all) & r_kj_all > 0, 1L, NA_integer_)), m_hist_bos_bg)
      r_bg_plus <- terra::mask(r_gr_hoog, terra::ifel(!is.na(r_kj_plus) & r_kj_plus > 0, 1L, NA_integer_))
      r_boomgaard_jl <- voeg_toe_geclamped(r_bg_hist, r_bg_plus)
      rm(r_kj_all, r_kj_plus, r_bg_hist, r_bg_plus); gc()
      
      r_kle_bwk <- vul_raster_vanuit_parquet(
        ds_parquet  = ds_parquet,
        codes_bevat = c("kh", "kh+", "kb", "kb+"),
        master_grid = master_grid,
        waarde_vast = 1
      )
      r_kle_jl <- master_grid * NA_real_
      if (!is_leeg(r_kle_bwk)) {
        r_kle_punten <- terra::mask(terra::mask(r_gr_hoog, terra::ifel(!is.na(r_kle_bwk) & r_kle_bwk > 0, 1L, NA_integer_)), m_hist_oud_cl)
        if (!is_leeg(r_kle_punten)) {
          r_kle_jl <- terra::ifel(!is.na(maak_nabijheidsmasker(r_kle_punten, 15, master_grid)), 1.0, NA_real_)
        }
        rm(r_kle_punten)
      }
      rm(r_kle_bwk, r_gr_hoog, m_hist_bos_bg, m_hist_oud_cl); gc()
      
      r_huidig <- voeg_toe_geclamped(voeg_toe_geclamped(r_kern_hist, r_boomgaard_jl), r_kle_jl)
      verwerkte_sporen[["park_oud_bosrand"]]    <- r_kern_hist
      verwerkte_sporen[["hoogstamboomgaard"]]   <- r_boomgaard_jl
      verwerkte_sporen[["houtkanten_gebufferd"]] <- r_kle_jl
      rm(r_kern_hist, r_boomgaard_jl, r_kle_jl); gc()
      message(sprintf("       📊 Na Juchtleerkever-analyse (historische continuïteit + habitatvlakken): %.2f ha", calc_ha_exact(r_huidig)))
    }
    
    # --- C6. Kemphaan ---
    if (bestandsnaam %in% c("kemphaan", "kemphaan_wv", "calidrispugnax", "philomachuspugnax") &&
        tp_naam == zelfde_spoor_types[1] && huidig_spoor == "A") {
      message("       -> Kemphaan plasdras-archetype uitvoeren (grasland <= 100m van water/moeras + water/moeras)...")
      r_hz_ok <- master_grid * NA_real_
      if (!is.null(paths$huetzon) && file.exists(paths$huetzon)) {
        f_hz_al <- hulp_align_gdal(paths$huetzon, master_grid)
        r_hz    <- terra::rast(f_hz_al)
        r_hz_ok <- terra::ifel(!is.na(r_hz) & r_hz > 0, 1.0, NA_real_)
        unlink(f_hz_al); rm(r_hz)
      }
      r_bwk_wm       <- vul_raster_vanuit_parquet(ds_parquet = ds_parquet, codes_bevat = c("31", "2190", "mr", "v", "kn", "a", "da"), master_grid = master_grid, waarde_vast = 1)
      r_water_moeras <- voeg_toe_geclamped(r_bwk_wm, r_hz_ok); rm(r_bwk_wm, r_hz_ok)
      
      if (!is_leeg(r_water_moeras)) {
        m_wm100  <- maak_nabijheidsmasker(r_water_moeras, 100, master_grid)
        r_huidig <- voeg_toe_geclamped(r_water_moeras, terra::mask(r_huidig, m_wm100))
        rm(m_wm100)
      }
      rm(r_water_moeras)
      message(sprintf("       📊 Na plasdras-koppeling (<= 100m water/moeras): %.2f ha", calc_ha_exact(r_huidig)))
    }
    
    # --- C7. Kleine mantelmeeuw ---
    if (bestandsnaam %in% c("kleinemantelmeeuw", "larusfuscus") && tolower(trimws(tp_naam)) == "voortplanting" && !is_leeg(r_huidig)) {
      kust_m <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij, "Kust_Buffer_m", NA)), 5000))
      wl_m   <- as.numeric(dplyr::coalesce(huet_dist_m, 150))
      message(sprintf("       -> Kleine mantelmeeuw-filter: kust (<= %dm) vs. binnenland (kmo/industrie <= %dm van waterloop)...", as.integer(kust_m), as.integer(wl_m)))
      
      m_kust    <- maak_kustregio_masker(kust_m, ds_parquet, master_grid, paths, force_overwrite)
      r_vp_kust <- terra::mask(r_huidig, m_kust)
      
      r_kmo_bin <- vul_raster_vanuit_parquet(ds_parquet = ds_parquet, codes_bevat = c("ui", "ku", "kz"), master_grid = master_grid, waarde_vast = 1)
      r_kmo_bin <- terra::mask(r_kmo_bin, m_kust, inverse = TRUE)
      r_kmo_bin <- terra::mask(r_kmo_bin, terra::ifel(!is.na(r_huidig) & r_huidig > 0, 1L, NA_integer_))
      
      m_wl_buf  <- maak_waterloop_nabijheidsmasker(wl_m, master_grid, paths, huet_labels = c("Rg", "Rzg", "Rw", "B", "K", "P"), incl_vha_grb = TRUE)
      r_kmo_bin <- terra::mask(r_kmo_bin, m_wl_buf)
      rm(m_kust, m_wl_buf)
      
      r_huidig <- voeg_toe_geclamped(r_vp_kust, r_kmo_bin)
      rm(r_vp_kust, r_kmo_bin); gc()
      message(sprintf("       📊 Na Kleine mantelmeeuw splitsing: %.2f ha", calc_ha_exact(r_huidig)))
    }
    
    # ==========================================================================
    # SECTIE 2.4: ABIOTISCHE FILTERS, REGIO'S, BUFFERS & CLUSTERING
    # ==========================================================================
    
    # --- D1. Bodem-, overstromings- en Huet-valleicriteria ---
    heeft_drain   <- isTRUE(as.logical(get_param(rij, "Gebruik_Drainage", FALSE))) && !is.na(get_param(rij, "Drainage_Codes", NA))
    heeft_ovstr   <- isTRUE(as.logical(get_param(rij, "Gebruik_Overstroming", FALSE))) && !is.na(get_param(rij, "Overstroming_Codes", NA))
    heeft_prof    <- !is.na(get_param(rij, "Profiel_Codes", NA))
    heeft_huet_af <- !is.na(huet_dist_m) && huet_dist_m > 0
    
    ovstr_val     <- trimws(as.character(get_param(rij, "Overstroming_Codes", "")))
    is_droog_arch <- (ovstr_val == "0")
    is_wetland    <- grepl("wetland|actwet", tolower(ovstr_val))
    
    # Hulpfunctie: RAT-veilige drainage-selectie (leest cats vóór uitlijning uit)
    haal_drainage_masker <- function(pad_dr, codes_vec) {
      r_dr_orig <- terra::rast(pad_dr)
      dr_cats   <- terra::cats(r_dr_orig)[[1]]
      rm(r_dr_orig)
      
      dr_ids <- suppressWarnings(as.integer(codes_vec))
      dr_ids <- dr_ids[!is.na(dr_ids)]
      if (!is.null(dr_cats) && nrow(dr_cats) > 0) {
        lbl_kol <- setdiff(names(dr_cats), c("value", "ID"))[1]
        if (!is.na(lbl_kol)) {
          match_ids <- dr_cats[[1]][tolower(trimws(as.character(dr_cats[[lbl_kol]]))) %in% tolower(trimws(codes_vec))]
          dr_ids    <- unique(c(dr_ids, as.integer(match_ids)))
        }
      }
      if (length(dr_ids) == 0) return(master_grid * NA_integer_)
      
      f_dr_al <- hulp_align_gdal(pad_dr, master_grid)
      r_dr    <- terra::rast(f_dr_al)
      try(terra::set.cats(r_dr, layer = 1, value = NULL), silent = TRUE)
      m_dr    <- terra::ifel(!is.na(r_dr) & (r_dr %in% dr_ids), 1L, NA_integer_)
      unlink(f_dr_al); rm(r_dr)
      return(m_dr)
    }
    
    if (is_droog_arch) {
      if (heeft_ovstr && !is.null(paths$overstroming) && file.exists(paths$overstroming)) {
        message("       -> Inundatiegevoelige gronden uitsluiten (enkel niet-overstroombaar klasse 0)...")
        f_ov_al  <- hulp_align_gdal(paths$overstroming, master_grid)
        r_ov     <- terra::rast(f_ov_al)
        m_droog  <- terra::ifel(is.na(r_ov) | r_ov == 0, 1, NA)
        unlink(f_ov_al)
        r_huidig <- terra::mask(r_huidig, m_droog)
        rm(r_ov, m_droog)
      }
      if (heeft_drain) {
        drain_str_raw <- trimws(as.character(get_param(rij, "Drainage_Codes", "")))
        delen_d       <- trimws(strsplit(drain_str_raw, "[,;]+")[[1]])
        delen_d       <- delen_d[delen_d != "" & toupper(delen_d) != "NA"]
        is_neg_drain  <- length(delen_d) > 0 && all(grepl("^[!-]", delen_d))
        pad_drain     <- get_path("drainage", fallback = here::here("data/input/Raster_Vlaanderen/vlaanderen_drainage_n2khab_10m.tif"))
        
        if (is_neg_drain && !is.null(pad_drain) && file.exists(pad_drain)) {
          neg_codes_d <- sub("^[!-]\\s*", "", delen_d)
          message(sprintf("       -> Natte drainageklassen uitsluiten (%s)...", paste(neg_codes_d, collapse = ", ")))
          m_nat <- haal_drainage_masker(pad_drain, neg_codes_d)
          if (!is_leeg(m_nat)) r_huidig <- terra::mask(r_huidig, m_nat, inverse = TRUE)
          rm(m_nat)
        } else if (length(delen_d) > 0 && !is.null(pad_drain) && file.exists(pad_drain)) {
          message(sprintf("       -> Enkel droge drainageklassen behouden (%s)...", paste(delen_d, collapse = ", ")))
          m_dr_pos <- haal_drainage_masker(pad_drain, delen_d)
          if (!is_leeg(m_dr_pos)) {
            r_huidig <- terra::mask(r_huidig, m_dr_pos)
          } else {
            r_huidig <- master_grid * NA_real_
          }
          rm(m_dr_pos)
        }
      }
      if (heeft_prof) {
        codes_p   <- trimws(strsplit(as.character(get_param(rij, "Profiel_Codes", NA)), "[,; ]+")[[1]])
        codes_p   <- codes_p[codes_p != ""]
        pad_bodem <- if (!is.null(paths$textuur) && file.exists(paths$textuur)) paths$textuur else paths$profiel
        f_bod_al  <- hulp_align_gdal(pad_bodem, master_grid)
        r_bod     <- terra::rast(f_bod_al)
        bod_cats  <- terra::cats(r_bod)[[1]]
        if (!is.null(bod_cats) && ncol(bod_cats) >= 2) {
          ok_b_ids <- bod_cats[[1]][trimws(as.character(bod_cats[[2]])) %in% codes_p]
          try(terra::set.cats(r_bod, layer = 1, value = NULL), silent = TRUE)
          m_leem   <- if (length(ok_b_ids) > 0) terra::ifel(!is.na(r_bod) & r_bod %in% as.integer(ok_b_ids), 1L, NA_integer_) else (master_grid * NA_integer_)
        } else {
          m_leem   <- terra::ifel(!is.na(r_bod) & r_bod %in% suppressWarnings(as.integer(codes_p)), 1L, NA_integer_)
        }
        unlink(f_bod_al); rm(r_bod)
        r_huidig  <- terra::mask(r_huidig, m_leem)
        rm(m_leem)
      }
      message(sprintf("       📊 Na bodem- en overstromingsfilter: %.2f ha", calc_ha_exact(r_huidig)))
      
    } else if (is_wetland || heeft_drain || heeft_ovstr || heeft_prof || heeft_huet_af) {
      drain_str_raw <- trimws(as.character(get_param(rij, "Drainage_Codes", "")))
      delen_d       <- trimws(strsplit(drain_str_raw, "[,;]+")[[1]])
      delen_d       <- delen_d[delen_d != "" & toupper(delen_d) != "NA"]
      is_neg_drain  <- length(delen_d) > 0 && all(grepl("^[!-]", delen_d))
      
      if (heeft_drain && is_neg_drain && !is_wetland && !heeft_ovstr && !heeft_huet_af) {
        neg_codes_d <- sub("^[!-]\\s*", "", delen_d)
        pad_drain   <- get_path("drainage", fallback = here::here("data/input/Raster_Vlaanderen/vlaanderen_drainage_n2khab_10m.tif"))
        if (!is.null(pad_drain) && file.exists(pad_drain)) {
          message(sprintf("       -> Natte drainageklassen uitsluiten (%s)...", paste(neg_codes_d, collapse = ", ")))
          m_nat <- haal_drainage_masker(pad_drain, neg_codes_d)
          if (!is_leeg(m_nat)) {
            r_huidig <- terra::mask(r_huidig, m_nat, inverse = TRUE)
          }
          rm(m_nat)
          message(sprintf("       📊 Na drainage-exclusie: %.2f ha", calc_ha_exact(r_huidig)))
        }
      } else {
        m_vallei <- master_grid * NA_real_
        
        if (is_wetland) {
          if (!is.null(paths$wetland) && file.exists(paths$wetland)) {
            f_wet_al  <- hulp_align_gdal(paths$wetland, master_grid)
            r_wet_raw <- terra::rast(f_wet_al)
            m_wet     <- terra::ifel(!is.na(r_wet_raw) & (r_wet_raw %in% c(50:81, 120) | r_wet_raw > 0), 1, NA)
            unlink(f_wet_al); rm(r_wet_raw)
            m_vallei  <- terra::cover(m_vallei, m_wet); rm(m_wet)
          } else {
            m_w100   <- maak_waterloop_nabijheidsmasker(100, master_grid, paths)
            m_vallei <- terra::cover(m_vallei, m_w100); rm(m_w100)
            if (!is.null(paths$drainage) && file.exists(paths$drainage)) {
              m_d_fb   <- haal_categorisch_masker(paths$drainage, c("e", "f", "g", "h", "i", "e-f", "h-i", "e-i"), master_grid, paths$dir_cache, "drainage")
              m_vallei <- terra::cover(m_vallei, m_d_fb); rm(m_d_fb)
            }
          }
        }
        
        if (heeft_drain && !is_wetland) {
          pad_drain <- get_path("drainage", fallback = here::here("data/input/Raster_Vlaanderen/vlaanderen_drainage_n2khab_10m.tif"))
          if (!is.null(pad_drain) && file.exists(pad_drain)) {
            m_d      <- haal_drainage_masker(pad_drain, delen_d)
            m_vallei <- terra::cover(m_vallei, m_d); rm(m_d)
          }
        }
        
        if (heeft_ovstr && !is_wetland) {
          pad_ov <- get_path("overstroming", "overstroming_raster")
          if (!is.null(pad_ov) && file.exists(pad_ov)) {
            codes_o <- strsplit(as.character(get_param(rij, "Overstroming_Codes", NA)), "[,; ]+")[[1]]
            if (tolower(codes_o[1]) %in% c("fluviaal", "alle", "all", ">0")) {
              f_ov_al <- hulp_align_gdal(pad_ov, master_grid)
              r_ov    <- terra::rast(f_ov_al)
              m_o     <- terra::ifel(!is.na(r_ov) & r_ov > 0, 1, NA)
              unlink(f_ov_al); rm(r_ov)
            } else {
              m_o <- haal_categorisch_masker(pad_ov, codes_o, master_grid, paths$dir_cache, "overstroming")
            }
            m_vallei <- terra::cover(m_vallei, m_o); rm(m_o)
          }
        }
        
        if (heeft_prof) {
          codes_p  <- strsplit(as.character(get_param(rij, "Profiel_Codes", NA)), "[,; ]+")[[1]]
          m_p      <- haal_categorisch_masker(paths$profiel, codes_p, master_grid, paths$dir_cache, "profiel")
          m_vallei <- terra::cover(m_vallei, m_p); rm(m_p)
        }
        
        if (heeft_huet_af && !is.null(paths$huetzon) && file.exists(paths$huetzon)) {
          huet_lbls_af <- get_param(rij, "Huet_Labels", NA)
          lbls_v <- if (!is.na(huet_lbls_af)) trimws(strsplit(as.character(huet_lbls_af), "[,; ]+")[[1]]) else c("Rg", "Rzg", "Rw", "B", "K", "P")
          lbls_v <- lbls_v[lbls_v != ""]
          message(sprintf("       -> Alluviale oeverzone langs Huet-waterlopen (%s, <= %dm) meenemen...", paste(lbls_v, collapse = ", "), as.integer(huet_dist_m)))
          
          r_hz_orig <- terra::rast(paths$huetzon)
          hz_cats   <- terra::cats(r_hz_orig)[[1]]
          rm(r_hz_orig)
          
          hz_ids <- suppressWarnings(as.integer(lbls_v))
          hz_ids <- hz_ids[!is.na(hz_ids)]
          if (!is.null(hz_cats) && ncol(hz_cats) >= 2) {
            ids_uit_rat <- hz_cats[[1]][tolower(trimws(as.character(hz_cats[[2]]))) %in% tolower(lbls_v)]
            hz_ids      <- unique(c(hz_ids, as.integer(ids_uit_rat)))
          }
          
          if (length(hz_ids) > 0) {
            f_hz_al  <- hulp_align_gdal(paths$huetzon, master_grid)
            r_hz_al  <- terra::rast(f_hz_al)
            try(terra::set.cats(r_hz_al, layer = 1, value = NULL), silent = TRUE)
            m_hz_raw <- terra::ifel(!is.na(r_hz_al) & (r_hz_al %in% hz_ids), 1L, NA_integer_)
            unlink(f_hz_al); rm(r_hz_al)
            
            if (!is_leeg(m_hz_raw)) {
              m_hz_af  <- maak_nabijheidsmasker(m_hz_raw, huet_dist_m, master_grid)
              m_vallei <- terra::cover(m_vallei, m_hz_af)
              rm(m_hz_af)
            }
            rm(m_hz_raw)
          }
        }
        
        message("       -> Gecombineerde alluviale/valleitest toepassen...")
        r_huidig <- terra::mask(r_huidig, m_vallei)
        rm(m_vallei)
        message(sprintf("       📊 Na valleitest: %.2f ha", calc_ha_exact(r_huidig)))
      }
    }
    
    # --- D2. Historische continuïteit ---
    oudbos_dist_m <- as.numeric(get_param(rij, "OudBos_Afstand_m", NA))
    if (!is.na(oudbos_dist_m) && oudbos_dist_m >= 0 && !is_leeg(r_huidig)) {
      message(sprintf("       -> Historische continuïteitstoets (<= %dm van oud bos / historisch landgebruik)...", as.integer(oudbos_dist_m)))
      m_ob_cont <- maak_oudbos_continuiteit_masker(oudbos_dist_m, master_grid, paths, force_overwrite)
      if (!is_leeg(m_ob_cont)) {
        r_huidig <- terra::mask(r_huidig, m_ob_cont)
      }
      rm(m_ob_cont)
      message(sprintf("       📊 Na historische continuïteitstoets: %.2f ha", calc_ha_exact(r_huidig)))
    }
    
    # --- D3. Kustregio-filter ---
    kust_buf_m <- as.numeric(get_param(rij, "Kust_Buffer_m", NA))
    if (!is.na(kust_buf_m) && kust_buf_m > 0 && !(bestandsnaam %in% c("kleinemantelmeeuw", "larusfuscus"))) {
      message(sprintf("       -> Kustregio-filter toepassen (Ecoregio 1-2 + <= %dm van zee)...", as.integer(kust_buf_m)))
      m_kust_reg <- maak_kustregio_masker(kust_buf_m, ds_parquet, master_grid, paths, force_overwrite)
      
      kust_wv_min_m2 <- as.numeric(get_param(rij, "Kust_Watervlakken_Min_m2", NA))
      if (!is.na(kust_wv_min_m2) && kust_wv_min_m2 > 0) {
        message(sprintf("       -> Kustwatervlakken >= %d m² (>= 20m breed) binnen %dm van zee toevoegen...", as.integer(kust_wv_min_m2), as.integer(kust_buf_m)))
        r_wv_all  <- haal_stilstaande_watervlakken(20, kust_wv_min_m2, master_grid, paths, force_overwrite)
        r_wv_kust <- terra::mask(r_wv_all, m_kust_reg)
        r_huidig  <- voeg_toe_geclamped(r_huidig, r_wv_kust)
        rm(r_wv_all, r_wv_kust)
      }
      
      r_huidig <- terra::mask(r_huidig, m_kust_reg)
      rm(m_kust_reg)
      message(sprintf("       📊 Na kustregio-filter: %.2f ha", calc_ha_exact(r_huidig)))
    }
    
    # --- D4. Lijn- & snippersluiting ---
    sluit_buf_m <- as.numeric(get_param(rij, "Sluit_Buffer_m", NA))
    if (!is.na(sluit_buf_m) && sluit_buf_m > 0 && !is_leeg(r_huidig)) {
      message(sprintf("       -> Lijn- & snippersluiting toepassen (%dm habitatbuffer)...", as.integer(sluit_buf_m)))
      r_huidig <- sluit_habitat_vlakken(r_huidig, sluit_buf_m, master_grid, r_uitsl = r_uitsl_totaal, buffer_waarde = 0.5)
      message(sprintf("       📊 Na habitat-sluiting (%dm): %.2f ha", as.integer(sluit_buf_m), calc_ha_exact(r_huidig)))
    }
    
    # --- D5. Grensmaas-uitsluiting voor Strandplevier ---
    if (bestandsnaam %in% c("strandplevier", "charadriusalexandrinus") && !is_leeg(r_huidig)) {
      r_x      <- terra::init(master_grid, "x")
      r_huidig <- terra::ifel(r_x <= 230000, r_huidig, NA_real_)
      rm(r_x)
    }
    
    # --- D6. Morfologische opening ---
    min_straal <- as.numeric(get_param(rij, "Min_Breedte_Straal_m", 0))
    if (!is.na(min_straal) && min_straal > 0 && !is_leeg(r_huidig)) {
      breedte_m <- min_straal * 2
      message(sprintf("       -> Morfologische opening (min. breedte %dm)...", as.integer(breedte_m)))
      r_huidig <- hulp_morfologische_opening(r_huidig, diameter_m = breedte_m, master_grid = master_grid)
    }
    
    # --- D7. Negatieve Bebouwings- en Wegenbuffers ---
    buf_bebouw_m <- as.numeric(get_param(rij, "Bebouwing_Buffer_m", 0))
    if (isTRUE(as.logical(get_param(rij, "Gebruik_Bebouwing", FALSE))) && buf_bebouw_m > 0) {
      bebouw_min_ha  <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij, "Bebouwing_MinOpp_ha", NA)), 1.5))
      m_bebouw_stoor <- maak_bebouwingsmasker(
        min_opp_ha = bebouw_min_ha, buf_m = buf_bebouw_m, afstand_cl_m = 50,
        ds_parquet = ds_parquet, master_grid = master_grid, paths = paths, force_overwrite = force_overwrite
      )
      r_huidig <- terra::mask(r_huidig, m_bebouw_stoor, inverse = TRUE)
      rm(m_bebouw_stoor)
      message(sprintf("       📊 Na bebouwingsbuffer: %.2f ha", calc_ha_exact(r_huidig)))
    }
    
    buf_wegen_m <- as.numeric(get_param(rij, "Wegen_Buffer_m", 0))
    if (isTRUE(as.logical(get_param(rij, "Gebruik_Wegen", FALSE))) && buf_wegen_m > 0 && 
        !is.null(paths$grb_wegen) && file.exists(paths$grb_wegen)) {
      f_cache_wegen    <- file.path(paths$dir_cache, sprintf("masker_wegen_stoor_%dm.tif", as.integer(buf_wegen_m)))
      is_valid_cache_w <- FALSE
      if (file.exists(f_cache_wegen) && !force_overwrite) {
        test_rw <- suppressWarnings(terra::rast(f_cache_wegen))
        if (terra::compareGeom(test_rw, master_grid, stopOnError = FALSE)) {
          is_valid_cache_w <- TRUE
          m_weg_stoor      <- test_rw
          message(sprintf("       -> [CACHE] Wegenbuffer (%dm) ingeladen...", as.integer(buf_wegen_m)))
        }
      }
      if (!is_valid_cache_w) {
        message(sprintf("       -> Wegenbuffer genereren (snelwegen / gescheiden rijbanen, %dm)...", as.integer(buf_wegen_m)))
        f_w_al <- hulp_align_gdal(paths$grb_wegen, master_grid)
        r_w    <- terra::rast(f_w_al)
        w_cats <- terra::cats(r_w)[[1]]
        ids_w  <- integer(0)
        if (!is.null(w_cats)) {
          kol_l <- colnames(w_cats)[tolower(colnames(w_cats)) %in% c("label", "omschrijving")][1]
          kol_v <- colnames(w_cats)[tolower(colnames(w_cats)) %in% c("value", "id")][1]
          if (is.na(kol_v)) kol_v <- 1
          if (!is.na(kol_l)) ids_w <- w_cats[[kol_v]][grepl("autosnelweg|gescheiden rijbanen", tolower(w_cats[[kol_l]]))]
        }
        r_w_bin     <- terra::ifel(!is.na(r_w) & r_w %in% ids_w, 1, NA)
        unlink(f_w_al); rm(r_w)
        m_weg_stoor <- maak_nabijheidsmasker(r_w_bin, buf_wegen_m, master_grid)
        rm(r_w_bin)
        terra::writeRaster(m_weg_stoor, f_cache_wegen, overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")
      }
      r_huidig <- terra::mask(r_huidig, m_weg_stoor, inverse = TRUE)
      message(sprintf("       📊 Na wegenbuffer: %.2f ha", calc_ha_exact(r_huidig)))
    }
    
    # --- D8. Richtinggevende voorfilter ---
    grens_moment_val <- tolower(trimws(get_param(rij, "Grens_Moment", "")))
    if (grens_moment_val == "voor_clustering") {
      ref_tp_raw  <- get_param(rij, "Grens_Met_Type", NA)
      grens_m_raw <- get_param(rij, "Grens_Afstand_m", 0)
      if (!is.na(ref_tp_raw)) {
        ref_types <- trimws(strsplit(as.character(ref_tp_raw), "[,;]+")[[1]])
        afstanden <- as.numeric(trimws(strsplit(as.character(grens_m_raw), "[,;]+")[[1]]))
        if (length(afstanden) < length(ref_types)) afstanden <- rep(afstanden[1], length(ref_types))
        
        for (k in seq_along(ref_types)) {
          ref_tp     <- ref_types[k]
          grens_m    <- afstanden[k]
          r_ref_bron <- if (ref_tp %in% names(verwerkte_sporen)) verwerkte_sporen[[ref_tp]] else (if (ref_tp %in% names(lagen_ruw)) lagen_ruw[[ref_tp]] else NULL)
          if (!is.null(r_ref_bron) && grens_m > 0) {
            message(sprintf("       -> Voorfilter: '%s' beperken tot binnen %dm van '%s'...", tp_naam, as.integer(grens_m), ref_tp))
            m_ref    <- maak_nabijheidsmasker(r_ref_bron, grens_m, master_grid)
            r_huidig <- if (!is_leeg(m_ref)) terra::mask(r_huidig, m_ref) else (master_grid * NA_real_)
            rm(m_ref)
            message(sprintf("       📊 Na voorfilter (%s binnen %dm %s): %.2f ha", tp_naam, as.integer(grens_m), ref_tp, calc_ha_exact(r_huidig)))
          }
        }
      }
    }
    
    # --- D9. 3-schillen rietmoerastoets (Roerdomp) ---
    rij_openw <- params_gesorteerd %>% dplyr::filter(tolower(Type) == "openwater") %>% dplyr::slice(1)
    rij_riet  <- params_gesorteerd %>% dplyr::filter(tolower(Type) == "rietland") %>% dplyr::slice(1)
    is_rietmoeras_complex <- nrow(rij_openw) > 0 && nrow(rij_riet) > 0 && 
      !is.na(get_param(rij_openw, "Kern_MinOpp_ha", NA)) && 
      !is.na(get_param(rij_riet, "Kern_MinOpp_ha", NA)) && 
      !is.na(get_param(rij, "Water_Afstand_m", NA))
    
    if (is_rietmoeras_complex && "openwater" %in% names(lagen_ruw) && "rietland" %in% names(lagen_ruw)) {
      message("       -> 3-schillen rietmoerasanalyse uitvoeren (water >= 10ha, rietkern >= 0.5ha, ecotoon >= 0.5ha)...")
      drempel_w_ha  <- as.numeric(get_param(rij_openw, "Kern_MinOpp_ha", 10.0))
      drempel_rk_ha <- as.numeric(get_param(rij_riet, "Kern_MinOpp_ha", 0.5))
      schil_buf_m   <- as.numeric(get_param(rij, "Water_Afstand_m", 100))
      
      r_w_raw <- lagen_ruw[["openwater"]]
      r_w10   <- cluster_filter_universeel(r_w_raw, r_w_raw, min_opp_ha = drempel_w_ha, afstand_m = 50, werkelijk = TRUE)$raster
      m_w100  <- maak_nabijheidsmasker(r_w10, schil_buf_m, master_grid); rm(r_w10)
      r_huidig <- if (!is_leeg(m_w100)) terra::mask(r_huidig, m_w100) else (master_grid * NA_real_)
      rm(m_w100)
      
      r_r_raw <- lagen_ruw[["rietland"]]
      m_r10   <- maak_nabijheidsmasker(r_r_raw, 10, master_grid)
      if (!is_leeg(m_r10)) {
        r_wk    <- terra::mask(r_w_raw, m_r10); rm(m_r10)
        r_wk_ok <- cluster_filter_universeel(r_wk, r_wk, min_opp_ha = drempel_rk_ha, afstand_m = 50, werkelijk = TRUE)$raster
        m_wk100 <- maak_nabijheidsmasker(r_wk_ok, schil_buf_m, master_grid); rm(r_wk, r_wk_ok)
        r_huidig <- if (!is_leeg(m_wk100)) terra::mask(r_huidig, m_wk100) else (master_grid * NA_real_)
        rm(m_wk100)
      } else {
        r_huidig <- master_grid * NA_real_
      }
      
      r_rk_ok <- cluster_filter_universeel(r_r_raw, r_r_raw, min_opp_ha = drempel_rk_ha, afstand_m = 50, werkelijk = TRUE)$raster
      m_rk100 <- maak_nabijheidsmasker(r_rk_ok, schil_buf_m, master_grid); rm(r_rk_ok)
      r_huidig <- if (!is_leeg(m_rk100)) terra::mask(r_huidig, m_rk100) else (master_grid * NA_real_)
      rm(m_rk100)
      message(sprintf("       📊 Na 3 rietmoeras-schillen (elk <= %dm): %.2f ha", as.integer(schil_buf_m), calc_ha_exact(r_huidig)))
    }
    
    # --- D10. Ecoregio-filter ---
    eco_val <- trimws(as.character(get_param(rij, "Ecoregio", get_param(rij, "Ecoregio_Codes", ""))))
    if (eco_val != "" && !is.na(eco_val) && toupper(eco_val) != "NA") {
      pad_eco <- get_path("ecoregio", fallback = here::here("data/input/Raster_Vlaanderen/vlaanderen_ecoregio_10m.tif"))
      if (!is.null(pad_eco)) {
        delen   <- trimws(unlist(strsplit(eco_val, "[,;]")))
        delen   <- delen[delen != ""]
        eco_inc <- integer(0); eco_exc <- integer(0)
        for (d in delen) {
          if (grepl("^-[0-9]+$", d)) {
            eco_exc <- c(eco_exc, abs(as.integer(d)))
          } else if (grepl("^[0-9]+\\s*\\.\\.\\s*[0-9]+$", d)) {
            grenzen <- as.integer(trimws(unlist(strsplit(d, "\\.\\."))))
            eco_inc <- c(eco_inc, seq(grenzen[1], grenzen[2]))
          } else if (grepl("^[0-9]+$", d)) {
            eco_inc <- c(eco_inc, as.integer(d))
          }
        }
        if ((length(eco_inc) > 0 || length(eco_exc) > 0) && !is_leeg(r_huidig)) {
          f_eco_al <- hulp_align_gdal(pad_eco, master_grid)
          r_eco    <- terra::rast(f_eco_al)
          try(terra::set.cats(r_eco, layer = 1, value = NULL), silent = TRUE)
          if (length(eco_inc) > 0) r_huidig <- terra::mask(r_huidig, terra::ifel(!is.na(r_eco) & r_eco %in% eco_inc, 1L, NA_integer_))
          if (length(eco_exc) > 0 && !is_leeg(r_huidig)) r_huidig <- terra::mask(r_huidig, terra::ifel(!is.na(r_eco) & r_eco %in% eco_exc, 1L, NA_integer_), inverse = TRUE)
          unlink(f_eco_al); rm(r_eco); gc()
          message(sprintf("       📊 Na ecoregio-filter: %.2f ha", calc_ha_exact(r_huidig)))
        }
      }
    }
    
    # ==========================================================================
    # SECTIE 2.5: CLUSTERING & OPPERVLAKTE-DREMPEL PER SPOOR
    # ==========================================================================
    min_opp_ha  <- as.numeric(dplyr::coalesce(
      as.numeric(get_param(rij, "MinPatch_ha", NA)),
      as.numeric(get_param(rij, "Min_Patch_ha", NA)),
      as.numeric(get_param(rij, "MinOpp_ha", NA)), 0
    ))
    kern_opp_ha      <- as.numeric(get_param(rij, "Kern_MinOpp_ha", NA))
    min_buren_val    <- as.numeric(get_param(rij, "Min_Aantal_Buren", NA))
    zoekdist_m       <- as.numeric(get_param(rij, "AfstandBiotopen_m", 0))
    actieradius_m    <- as.numeric(get_param(rij, "Actieradius_m", NA))
    rand_diepte_val  <- as.numeric(get_param(rij, "Randzone_Diepte_m", NA))
    is_inwaarts_rand <- !is.na(rand_diepte_val) && rand_diepte_val > 0 && grens_moment_val == "na_clustering"
    
    if (!is.na(kern_opp_ha) && kern_opp_ha > min_opp_ha && !is_inwaarts_rand && !is_veldkrekel) {
      r_bron_orig <- r_huidig
      res_cl      <- cluster_filter_universeel(r_huidig, r_huidig, min_opp_ha = 0, afstand_m = zoekdist_m, werkelijk = TRUE)
      cl_raw      <- res_cl$clusters
      
      if (!is_leeg(cl_raw)) {
        df_opp    <- terra::zonal(r_huidig, cl_raw, fun = "sum", na.rm = TRUE); colnames(df_opp) <- c("ID", "Opp_Sum")
        dt_agg    <- data.table::as.data.table(df_opp)[, Opp_ha := Opp_Sum * 0.01]
        ids_groot <- dt_agg[!is.na(ID) & Opp_ha >= kern_opp_ha, ID]
        ids_klein <- dt_agg[!is.na(ID) & Opp_ha >= min_opp_ha & Opp_ha < kern_opp_ha, ID]
        
        r_groot <- if (length(ids_groot) > 0) terra::mask(r_huidig, cl_raw %in% as.integer(ids_groot)) else (master_grid * NA_real_)
        r_klein <- if (length(ids_klein) > 0) terra::mask(r_huidig, cl_raw %in% as.integer(ids_klein)) else (master_grid * NA_real_)
        
        if (!is.na(min_buren_val) && min_buren_val > 0 && !is_leeg(r_klein)) {
          buur_straal_m <- dplyr::coalesce(actieradius_m, as.numeric(get_param(rij, "Dispersiecap_m", NA)), 500)
          cl_alle_min   <- terra::mask(cl_raw, cl_raw %in% as.integer(c(ids_groot, ids_klein)))
          p_poly_all    <- terra::as.polygons(cl_alle_min, dissolve = TRUE)
          if (!is.null(p_poly_all) && nrow(p_poly_all) > 0) {
            sf_poly_all   <- sf::st_as_sf(p_poly_all)
            int_list      <- sf::st_intersects(sf::st_buffer(sf_poly_all, dist = buur_straal_m), sf_poly_all)
            meta_kern_idx <- which(lengths(int_list) >= min_buren_val)
            if (length(meta_kern_idx) > 0) {
              alle_ids_vec     <- as.vector(terra::values(p_poly_all)[[1]])
              valide_klein_ids <- intersect(alle_ids_vec[unique(unlist(int_list[meta_kern_idx]))], ids_klein)
              r_klein_ok       <- if (length(valide_klein_ids) > 0) terra::mask(r_klein, cl_raw %in% as.integer(valide_klein_ids)) else (master_grid * NA_real_)
            } else {
              r_klein_ok <- master_grid * NA_real_
            }
            rm(sf_poly_all, int_list, p_poly_all)
          } else {
            r_klein_ok <- master_grid * NA_real_
          }
          rm(cl_alle_min)
        } else if (!is.na(actieradius_m) && actieradius_m > 0 && !is_leeg(r_klein)) {
          m_g_act       <- maak_nabijheidsmasker(r_groot, actieradius_m, master_grid)
          sat_bij_groot <- if (!is_leeg(m_g_act)) terra::mask(r_klein, m_g_act) else (master_grid * NA_real_)
          sat_bij_sat   <- cluster_filter_universeel(r_klein, r_klein, min_opp_ha = (min_opp_ha * 2), afstand_m = actieradius_m, werkelijk = TRUE)$raster
          r_klein_ok    <- voeg_toe_geclamped(sat_bij_groot, sat_bij_sat)
          rm(m_g_act, sat_bij_groot, sat_bij_sat)
        } else {
          r_klein_ok <- master_grid * NA_real_
        }
        
        r_huidig   <- voeg_toe_geclamped(r_groot, r_klein_ok)
        rm(r_groot, r_klein, r_klein_ok, cl_raw, dt_agg)
        res_fin_cl <- cluster_filter_universeel(r_huidig, r_huidig, min_opp_ha = min_opp_ha, afstand_m = zoekdist_m, werkelijk = TRUE)
        r_huidig   <- terra::mask(r_bron_orig, terra::ifel(!is.na(res_fin_cl$raster) & res_fin_cl$raster > 0, 1L, NA_integer_))
        cl_huidig  <- terra::mask(res_fin_cl$clusters, r_huidig)
        rm(res_fin_cl)
      } else {
        r_huidig <- master_grid * NA_real_; cl_huidig <- master_grid * NA_real_
      }
      rm(r_bron_orig)
      message(sprintf("       📊 Na Kern/Netwerk selectie (>= %.0f ha): %.2f ha", min_opp_ha, calc_ha_exact(r_huidig)))
      
    } else if (!is.na(min_opp_ha) && min_opp_ha > 0) {
      message(sprintf("       -> Deelhabitat clusteren (MinPatch): >= %.2f ha (zoekafstand %dm)...", min_opp_ha, as.integer(zoekdist_m)))
      r_bron_orig <- r_huidig
      res_cl      <- cluster_filter_universeel(r_huidig, r_huidig, min_opp_ha = min_opp_ha, afstand_m = zoekdist_m, werkelijk = TRUE)
      r_huidig    <- terra::mask(r_bron_orig, terra::ifel(!is.na(res_cl$raster) & res_cl$raster > 0, 1L, NA_integer_))
      cl_huidig   <- terra::mask(res_cl$clusters, r_huidig)
      rm(r_bron_orig, res_cl)
      message(sprintf("       📊 Na MinPatch clustering (>= %.2f ha): %.2f ha", min_opp_ha, calc_ha_exact(r_huidig)))
      
      min_raaklijn_m <- as.numeric(get_param(rij, "Min_Rand_Lengte_m", NA))
      bos_zoom_tp    <- trimws(get_param(rij, "Grens_Met_Type", NA))
      bos_zoom_dist  <- as.numeric(get_param(rij, "Grens_Afstand_m", 20))
      
      if (!is.na(bos_zoom_tp) && bos_zoom_tp %in% names(lagen_ruw)) {
        r_bos_opp <- lagen_ruw[[bos_zoom_tp]]
        if (isTRUE(as.logical(get_param(rij, "Gebruik_Groenkaart", FALSE))) && !is.null(paths$groenkaart) && file.exists(paths$groenkaart)) {
          f_gr_al   <- hulp_align_gdal(paths$groenkaart, master_grid)
          r_gr      <- terra::rast(f_gr_al)
          r_bos_opp <- voeg_toe_geclamped(r_bos_opp, terra::ifel(!is.na(r_gr) & r_gr == 1, 1.0, NA_real_))
          unlink(f_gr_al); rm(r_gr)
        }
        
        if (!is.na(min_raaklijn_m) && min_raaklijn_m > 0 && grens_moment_val == "na_clustering" && !is_leeg(cl_huidig)) {
          p_hab10          <- maak_nabijheidsmasker(r_huidig, 10, master_grid)
          r_bos_bin        <- terra::ifel(!is.na(r_bos_opp) & r_bos_opp > 0, 1L, NA_integer_)
          r_contact_pixels <- terra::ifel(!is.na(p_hab10) & !is.na(r_bos_bin), 1L, NA_integer_)
          rm(p_hab10, r_bos_bin)
          
          if (!is_leeg(r_contact_pixels)) {
            cl_con     <- clump_fast(r_contact_pixels, diag = FALSE, titel = "cl_contact_lijn"); rm(r_contact_pixels)
            dt_con     <- data.table::as.data.table(terra::freq(cl_con)); setnames(dt_con, c("layer", "ID", "count"))
            ok_con_ids <- dt_con[!is.na(ID) & ID > 0 & count >= ceiling(min_raaklijn_m / 10), ID]; rm(dt_con)
            
            if (length(ok_con_ids) > 0) {
              r_raaklijn_ok  <- terra::ifel(cl_con %in% as.integer(ok_con_ids), 1L, NA_integer_)
              m_touch        <- maak_nabijheidsmasker(r_raaklijn_ok, 15, master_grid)
              voldoet_cl_ids <- unique(na.omit(as.integer(terra::values(terra::mask(cl_huidig, m_touch), mat = FALSE))))
              rm(r_raaklijn_ok, m_touch)
              
              if (length(voldoet_cl_ids) > 0) {
                cl_huidig  <- terra::ifel(cl_huidig %in% as.integer(voldoet_cl_ids), cl_huidig, NA)
                r_huidig   <- terra::mask(r_huidig, cl_huidig)
                m_bz       <- maak_nabijheidsmasker(r_huidig, bos_zoom_dist, master_grid)
                r_huidig   <- voeg_toe_geclamped(r_huidig, terra::mask(r_bos_opp, m_bz))
                rm(m_bz)
              } else {
                cl_huidig <- master_grid * NA_real_; r_huidig <- master_grid * NA_real_
              }
            } else {
              cl_huidig <- master_grid * NA_real_; r_huidig <- master_grid * NA_real_
            }
            unlink(attr(cl_con, "tmp_file")); rm(cl_con)
          } else {
            cl_huidig <- master_grid * NA_real_; r_huidig <- master_grid * NA_real_
          }
        } else if (!is.na(bos_zoom_dist) && bos_zoom_dist > 0 && grepl("bos|struweel", tolower(bos_zoom_tp))) {
          m_bz     <- maak_nabijheidsmasker(r_huidig, bos_zoom_dist, master_grid)
          r_huidig <- voeg_toe_geclamped(r_huidig, terra::mask(r_bos_opp, m_bz))
          rm(m_bz)
        }
      }
      
      max_opp_ha_val <- as.numeric(get_param(rij, "MaxOpp_ha", NA))
      if (!is.na(max_opp_ha_val) && max_opp_ha_val > 0 && !is_leeg(cl_huidig)) {
        df_opp_chk <- terra::zonal(r_huidig, cl_huidig, fun = "sum", na.rm = TRUE); colnames(df_opp_chk) <- c("ID", "Opp_Sum")
        ok_max_ids <- data.table::as.data.table(df_opp_chk)[, Opp_ha := Opp_Sum * 0.01][!is.na(ID) & Opp_ha <= max_opp_ha_val, ID]
        cl_huidig  <- if (length(ok_max_ids) > 0) terra::ifel(cl_huidig %in% as.integer(ok_max_ids), cl_huidig, NA) else (master_grid * NA_real_)
        r_huidig   <- if (length(ok_max_ids) > 0) terra::mask(r_huidig, cl_huidig) else (master_grid * NA_real_)
        rm(df_opp_chk)
      }
      
      # Buren-check tijdens Spoor-clustering (overslaan voor Knoflookpad/Vroedmeesterpad; die lopen na Stap 3)
      if (!is.na(min_buren_val) && min_buren_val > 0 && is.na(kern_opp_ha) && !is_amfibie_poel && !is_leeg(cl_huidig)) {
        buur_straal_m <- if (!is.na(actieradius_m) && actieradius_m > 0) actieradius_m else 200
        p_poly        <- terra::as.polygons(cl_huidig, dissolve = TRUE)
        if (!is.null(p_poly) && nrow(p_poly) > 0) {
          sf_poly <- sf::st_as_sf(p_poly)
          ok_idx  <- which(lengths(sf::st_intersects(sf::st_buffer(sf_poly, dist = buur_straal_m), sf_poly)) >= min_buren_val)
          if (length(ok_idx) > 0) {
            valide_ids <- as.vector(terra::values(p_poly)[[1]])[ok_idx]
            cl_huidig  <- terra::ifel(cl_huidig %in% as.integer(valide_ids), cl_huidig, NA)
            r_huidig   <- terra::mask(r_huidig, cl_huidig)
          } else {
            cl_huidig <- master_grid * NA_real_; r_huidig <- master_grid * NA_real_
          }
          rm(sf_poly, p_poly)
        } else {
          cl_huidig <- master_grid * NA_real_; r_huidig <- master_grid * NA_real_
        }
      }
      
      if (is_inwaarts_rand && !is_leeg(r_huidig)) {
        m_inwaarts <- maak_nabijheidsmasker(terra::ifel(is.na(r_huidig), 1L, NA_integer_), rand_diepte_val, master_grid)
        r_huidig   <- terra::mask(r_huidig, m_inwaarts); rm(m_inwaarts)
      }
      
      min_bos_pct <- as.numeric(get_param(rij, "Min_Struweel_Pct", NA))
      if (!is.na(min_bos_pct) && min_bos_pct > 0 && !is_leeg(cl_huidig)) {
        bos_kandidaten <- c(if (grepl("ruim", tolower(tp_naam))) "landbiotoop_bwk_ruim_bos" else "landbiotoop_bos",
                            "landbiotoop_bwk_ruim_bos", "landbiotoop_bos", "landbiotoop_nabij_bos", "landbiotoop_nabij_bos_bwk", "struweel1")
        bos_zoek_naam  <- intersect(bos_kandidaten, names(lagen_ruw))[1]
        if (!is.na(bos_zoek_naam)) {
          r_bos_clean <- terra::ifel(!is.na(lagen_ruw[[bos_zoek_naam]]) & lagen_ruw[[bos_zoek_naam]] > 0, 1.0, 0)
          df_tot_cl   <- terra::zonal(r_huidig, cl_huidig, fun = "sum", na.rm = TRUE); colnames(df_tot_cl) <- c("ID", "Tot_Val")
          df_bos_cl   <- terra::zonal(r_bos_clean, cl_huidig, fun = "sum", na.rm = TRUE); colnames(df_bos_cl) <- c("ID", "Bos_Val")
          dt_str      <- merge(data.table::as.data.table(df_tot_cl), data.table::as.data.table(df_bos_cl), by = "ID", all.x = TRUE)
          dt_str[is.na(Bos_Val), Bos_Val := 0]; dt_str[, Pct_Bos := (Bos_Val / Tot_Val) * 100]
          ok_cl_ids   <- if (min_bos_pct == 50) dt_str[!is.na(ID) & Pct_Bos > min_bos_pct, ID] else dt_str[!is.na(ID) & Pct_Bos >= min_bos_pct, ID]
          cl_huidig   <- if (length(ok_cl_ids) > 0) terra::ifel(cl_huidig %in% as.integer(ok_cl_ids), cl_huidig, NA) else (master_grid * NA_real_)
          r_huidig    <- if (length(ok_cl_ids) > 0) terra::mask(r_huidig, cl_huidig) else (master_grid * NA_real_)
          rm(r_bos_clean, df_tot_cl, df_bos_cl, dt_str)
        }
      }
      
      min_water_pct_val <- as.numeric(get_param(rij, "Min_Water_Pct", NA))
      if (!is.na(min_water_pct_val) && min_water_pct_val > 0 && !is_leeg(cl_huidig) && "openwater" %in% names(lagen_ruw)) {
        r_wat_clean <- terra::ifel(is.na(lagen_ruw[["openwater"]]), 0, lagen_ruw[["openwater"]])
        df_foer_cl  <- terra::zonal(r_huidig, cl_huidig, fun = "sum", na.rm = TRUE); colnames(df_foer_cl) <- c("ID", "Foerageer_ha")
        df_water_cl <- terra::zonal(r_wat_clean, cl_huidig, fun = "sum", na.rm = TRUE); colnames(df_water_cl) <- c("ID", "Water_ha")
        dt_wat      <- merge(data.table::as.data.table(df_foer_cl), data.table::as.data.table(df_water_cl), by = "ID", all.x = TRUE)
        dt_wat[is.na(Water_ha), Water_ha := 0]; dt_wat[, Percentage_Water := (Water_ha / Foerageer_ha) * 100]
        ok_ids      <- dt_wat[!is.na(ID) & Percentage_Water >= min_water_pct_val, ID]
        cl_huidig   <- if (length(ok_ids) > 0) terra::ifel(cl_huidig %in% as.integer(ok_ids), cl_huidig, NA) else (master_grid * NA_real_)
        r_huidig    <- if (length(ok_ids) > 0) terra::mask(r_huidig, cl_huidig) else (master_grid * NA_real_)
        rm(r_wat_clean, df_foer_cl, df_water_cl, dt_wat)
      }
      
      min_gras_pct_val <- as.numeric(get_param(rij, "Min_Grasland_Pct", NA))
      if (!is.na(min_gras_pct_val) && min_gras_pct_val > 0 && !is_leeg(cl_huidig) && "grasland" %in% names(lagen_ruw)) {
        r_gras_clean <- terra::ifel(is.na(lagen_ruw[["grasland"]]), 0, lagen_ruw[["grasland"]])
        df_bio_cl    <- terra::zonal(r_huidig, cl_huidig, fun = "sum", na.rm = TRUE); colnames(df_bio_cl) <- c("ID", "Biotoop_ha")
        df_gras_cl   <- terra::zonal(r_gras_clean, cl_huidig, fun = "sum", na.rm = TRUE); colnames(df_gras_cl) <- c("ID", "Gras_ha")
        dt_gras      <- merge(data.table::as.data.table(df_bio_cl), data.table::as.data.table(df_gras_cl), by = "ID", all.x = TRUE)
        dt_gras[is.na(Gras_ha), Gras_ha := 0]; dt_gras[, Percentage_Gras := (Gras_ha / Biotoop_ha) * 100]
        ok_gras_ids  <- dt_gras[!is.na(ID) & Percentage_Gras >= min_gras_pct_val, ID]
        cl_huidig    <- if (length(ok_gras_ids) > 0) terra::ifel(cl_huidig %in% as.integer(ok_gras_ids), cl_huidig, NA) else (master_grid * NA_real_)
        r_huidig     <- if (length(ok_gras_ids) > 0) terra::mask(r_huidig, cl_huidig) else (master_grid * NA_real_)
        rm(r_gras_clean, df_bio_cl, df_gras_cl, dt_gras)
      }
      
      inbedding_tp <- trimws(get_param(rij, "Inbedding_In_Type", NA))
      if (!is.na(inbedding_tp) && inbedding_tp %in% names(verwerkte_sporen) && !is_leeg(r_huidig)) {
        r_inbed_mask <- terra::ifel(!is.na(verwerkte_sporen[[inbedding_tp]]) & verwerkte_sporen[[inbedding_tp]] > 0, 1L, NA_integer_)
        inbed_buf_m  <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij, "Grens_Afstand_m", NA)), 0))
        if (inbed_buf_m > 0 && !is_leeg(r_inbed_mask)) {
          r_inbed_mask <- maak_nabijheidsmasker(r_inbed_mask, inbed_buf_m, master_grid)
        }
        if (!is_leeg(cl_huidig)) {
          df_over   <- terra::zonal(r_inbed_mask, cl_huidig, fun = "max", na.rm = TRUE); colnames(df_over) <- c("ID", "In_Bed")
          ok_ids    <- df_over$ID[!is.na(df_over$In_Bed) & df_over$In_Bed > 0]
          cl_huidig <- if (length(ok_ids) > 0) terra::ifel(cl_huidig %in% as.integer(ok_ids), cl_huidig, NA) else (master_grid * NA_real_)
          r_huidig  <- if (length(ok_ids) > 0) terra::mask(r_huidig, cl_huidig) else (master_grid * NA_real_)
          rm(df_over)
        } else {
          r_huidig <- terra::mask(r_huidig, r_inbed_mask)
        }
        rm(r_inbed_mask)
      }
      
      gebruik_grb_water <- isTRUE(as.logical(get_param(rij, "Gebruik_GRB_Water", FALSE)))
      kern_drempel_ha   <- as.numeric(get_param(rij, "Kern_MinOpp_ha", NA))
      if (gebruik_grb_water && !is.na(kern_drempel_ha) && kern_drempel_ha > 0 && !is_leeg(cl_huidig)) {
        if (!is.null(paths$grb_water) && file.exists(paths$grb_water)) {
          f_grb_al  <- hulp_align_gdal(paths$grb_water, master_grid)
          r_grb     <- terra::rast(f_grb_al)
          r_wat_bin <- terra::ifel(!is.na(r_grb) & r_grb > 0, 1.0, NA)
          unlink(f_grb_al); rm(r_grb)
        } else {
          r_wat_bin <- master_grid * NA_real_
        }
        f_gr_al   <- hulp_align_gdal(paths$groenkaart, master_grid)
        r_gr      <- terra::rast(f_gr_al)
        r_bos_bin <- terra::ifel(!is.na(r_gr) & r_gr == 1, 1.0, NA)
        unlink(f_gr_al); rm(r_gr)
        
        df_tot    <- terra::zonal(r_huidig, cl_huidig, fun = "sum", na.rm = TRUE); colnames(df_tot) <- c("Cluster_ID", "Biotoop_Som")
        df_bos    <- terra::zonal(terra::mask(r_bos_bin, cl_huidig), cl_huidig, fun = "sum", na.rm = TRUE); colnames(df_bos) <- c("Cluster_ID", "Bos_Som")
        df_wat    <- terra::zonal(terra::mask(r_wat_bin, cl_huidig), cl_huidig, fun = "sum", na.rm = TRUE); colnames(df_wat) <- c("Cluster_ID", "Water_Som")
        rm(r_bos_bin)
        
        dt_merged <- merge(data.table::as.data.table(df_tot)[, Totaal_ha := Biotoop_Som * 0.01],
                           data.table::as.data.table(df_bos)[, Bos_ha := Bos_Som * 0.01], by = "Cluster_ID", all.x = TRUE)
        dt_merged <- merge(dt_merged, data.table::as.data.table(df_wat)[, Water_ha := Water_Som * 0.01], by = "Cluster_ID", all.x = TRUE)
        dt_merged[is.na(Bos_ha), Bos_ha := 0]; dt_merged[is.na(Water_ha), Water_ha := 0]
        dt_merged[, `:=`(Pct_Bos = (Bos_ha / Totaal_ha) * 100, Pct_Water = (Water_ha / Totaal_ha) * 100)]
        ids_kwaliteit_ok <- dt_merged[!is.na(Cluster_ID) & Pct_Bos < 75 & Pct_Water < 90, Cluster_ID]
        rm(df_tot, df_bos, df_wat, dt_merged)
        
        if (length(ids_kwaliteit_ok) > 0) {
          r_terr_biotoop <- terra::mask(r_huidig, r_wat_bin, inverse = TRUE); rm(r_wat_bin)
          cl_terr_10ha   <- cluster_filter_universeel(r_terr_biotoop, r_terr_biotoop, min_opp_ha = kern_drempel_ha, afstand_m = 0, werkelijk = TRUE)$clusters
          rm(r_terr_biotoop)
          if (!is_leeg(cl_terr_10ha)) {
            ct <- terra::crosstab(c(cl_huidig, cl_terr_10ha), long = TRUE); colnames(ct) <- c("Cluster_ID", "Terr_ID", "n")
            valide_cluster_ids <- unique(data.table::as.data.table(ct)[!is.na(Cluster_ID) & !is.na(Terr_ID) & n > 0 & Cluster_ID %in% ids_kwaliteit_ok, Cluster_ID])
            rm(ct, cl_terr_10ha)
          } else {
            valide_cluster_ids <- integer(0); rm(cl_terr_10ha)
          }
          cl_huidig <- if (length(valide_cluster_ids) > 0) terra::ifel(cl_huidig %in% as.integer(valide_cluster_ids), cl_huidig, NA) else (master_grid * NA_real_)
          r_huidig  <- if (length(valide_cluster_ids) > 0) terra::mask(r_huidig, cl_huidig) else (master_grid * NA_real_)
        } else {
          rm(r_wat_bin); cl_huidig <- master_grid * NA_real_; r_huidig <- master_grid * NA_real_
        }
      }
    } else {
      cl_huidig <- master_grid * NA_real_
    }
    
    verwerkte_sporen[[tp_naam]] <- r_huidig
    verwerkte_sporen[[paste0(tp_naam, ":", huidig_spoor)]] <- r_huidig
    cl_sporen[[tp_naam]]        <- cl_huidig
  }
  
  # ----------------------------------------------------------------------------
  # STAP 3: KOPPELINGEN TUSSEN TYPES
  # ----------------------------------------------------------------------------
  kol_rand_l <- intersect(c("Min_Rand_Lengte_m", "Min_Oever_Lengte_m"), colnames(params_soort))[1]
  waarden_rand_l <- if (!is.na(kol_rand_l)) suppressWarnings(as.numeric(params_soort[[kol_rand_l]])) else numeric(0)
  min_rand_m <- if (any(!is.na(waarden_rand_l))) max(waarden_rand_l, na.rm = TRUE) else NA_real_
  heeft_rand_lengte_toets <- isTRUE(!is.na(min_rand_m) && min_rand_m > 0)
  
  waarden_diepte <- if ("Randzone_Diepte_m" %in% colnames(params_soort)) suppressWarnings(as.numeric(params_soort$Randzone_Diepte_m)) else numeric(0)
  rand_diepte_m  <- if (any(!is.na(waarden_diepte))) max(waarden_diepte, na.rm = TRUE) else NA_real_
  
  grens_momenten_v <- if ("Grens_Moment" %in% colnames(params_soort)) tolower(trimws(as.character(params_soort$Grens_Moment))) else character(0)
  heeft_ecotoon_archetype <- isTRUE(!is.na(rand_diepte_m) && rand_diepte_m > 0 && !("na_clustering" %in% grens_momenten_v))
  
  wed_vals      <- if ("Gebruik_Wederzijds" %in% colnames(params_soort)) as.logical(params_soort$Gebruik_Wederzijds) else logical(0)
  is_wederzijds <- isTRUE(any(wed_vals == TRUE, na.rm = TRUE))
  
  if (heeft_rand_lengte_toets && length(verwerkte_sporen) >= 2) {
    rij_rl     <- params_soort %>% dplyr::filter(!is.na(.data[[kol_rand_l]]) & suppressWarnings(as.numeric(.data[[kol_rand_l]])) > 0) %>% dplyr::slice(1)
    open_tp    <- trimws(rij_rl$Type[1])
    bos_tp     <- trimws(get_param(rij_rl, "Grens_Met_Type", NA))
    groep_buf  <- as.numeric(get_param(rij_rl, "Grens_Afstand_m", 25))
    min_pixels <- round(min_rand_m / 10)
    
    if (!is.na(bos_tp) && open_tp %in% names(verwerkte_sporen) && bos_tp %in% names(verwerkte_sporen)) {
      r_open <- verwerkte_sporen[[open_tp]]
      r_bos  <- verwerkte_sporen[[bos_tp]]
      if (!is_leeg(r_open) && !is_leeg(r_bos)) {
        r_b_focal     <- terra::focal(terra::ifel(!is.na(r_bos) & r_bos > 0, 1L, 0L), w = matrix(1, 3, 3), fun = "max", na.rm = TRUE)
        r_open_bin    <- terra::ifel(!is.na(r_open) & r_open > 0, 1L, 0L)
        r_rand_bin    <- terra::ifel(r_open_bin == 1L & r_b_focal == 1L, 1L, 0L)
        r_open_alleen <- terra::ifel(r_open_bin == 1L, 1L, NA_integer_)
        rm(r_b_focal, r_open_bin)
        
        mask_op_buf  <- maak_nabijheidsmasker(r_open_alleen, groep_buf, master_grid)
        cl_comp      <- clump_fast(mask_op_buf, diag = FALSE, titel = paste0("cl_", open_tp)); rm(mask_op_buf)
        cl_comp_open <- terra::mask(cl_comp, r_open_alleen); rm(cl_comp, r_open_alleen)
        
        df_rand_som  <- terra::zonal(r_rand_bin, cl_comp_open, fun = "sum", na.rm = TRUE); colnames(df_rand_som) <- c("ID", "Totaal_Rand")
        ok_ids       <- data.table::as.data.table(df_rand_som)[!is.na(ID) & ID > 0 & Totaal_Rand >= min_pixels, ID]
        rm(df_rand_som, r_rand_bin)
        
        if (length(ok_ids) > 0) {
          r_open_ok  <- terra::mask(r_open, cl_comp_open %in% as.integer(ok_ids))
          m_bz       <- maak_nabijheidsmasker(r_open_ok, groep_buf, master_grid)
          verwerkte_sporen[[open_tp]] <- voeg_toe_geclamped(r_open_ok, terra::mask(r_bos, m_bz))
          rm(r_open_ok, m_bz)
        } else {
          verwerkte_sporen[[open_tp]] <- master_grid * NA_real_
        }
        unlink(attr(cl_comp_open, "tmp_file")); rm(cl_comp_open)
      } else {
        verwerkte_sporen[[open_tp]] <- master_grid * NA_real_
      }
      verwerkte_sporen[[bos_tp]] <- master_grid * NA_real_
    }
    
  } else if (bestandsnaam %in% c("spaansevlag", "euplagiaquadripunctaria") &&
             all(c("voortplanting_bwk", "bos_bwk") %in% names(verwerkte_sporen))) {
    message("\n    ☀️ Spaanse vlag-archetype (ANB2019): strikt zuidgeëxposeerde bosranden (bos ten N, open terrein ten Z) + 100 m buffer...")
    laag_vp  <- verwerkte_sporen[["voortplanting_bwk"]]
    laag_bos <- verwerkte_sporen[["bos_bwk"]]
    
    if (!is_leeg(laag_vp) && !is_leeg(laag_bos)) {
      r_bos_bin <- terra::ifel(!is.na(laag_bos) & laag_bos > 0, 1L, NA_integer_)
      r_vp_bin  <- terra::ifel(!is.na(laag_vp)  & laag_vp > 0,  1L, NA_integer_)
      
      m_noord <- matrix(c(0, 1, 0,
                          0, 0, 0,
                          0, 0, 0), nrow = 3, ncol = 3, byrow = TRUE)
      m_zuid  <- matrix(c(0, 0, 0,
                          0, 0, 0,
                          0, 1, 0), nrow = 3, ncol = 3, byrow = TRUE)
      
      bos_ten_noorden <- terra::focal(terra::ifel(is.na(r_bos_bin), 0L, 1L), w = m_noord, fun = "max", na.rm = TRUE)
      vp_ten_zuiden   <- terra::focal(terra::ifel(is.na(r_vp_bin),  0L, 1L), w = m_zuid,  fun = "max", na.rm = TRUE)
      
      edge_vp     <- terra::mask(laag_vp,  terra::ifel(bos_ten_noorden == 1L, 1L, NA_integer_))
      edge_bos    <- terra::mask(laag_bos, terra::ifel(vp_ten_zuiden == 1L,   1L, NA_integer_))
      r_rand_zuid <- voeg_toe_geclamped(edge_vp, edge_bos)
      rm(r_bos_bin, r_vp_bin, bos_ten_noorden, vp_ten_zuiden, edge_vp, edge_bos)
      
      drempel_rand_ha <- suppressWarnings(max(as.numeric(params_soort$Kern_MinOpp_ha), na.rm = TRUE))
      if (is.infinite(drempel_rand_ha) || is.na(drempel_rand_ha) || drempel_rand_ha <= 0) drempel_rand_ha <- 1.0
      
      r_rand_val <- cluster_filter_universeel(r_rand_zuid, r_rand_zuid, min_opp_ha = drempel_rand_ha, afstand_m = 50, werkelijk = TRUE)$raster
      rm(r_rand_zuid)
      
      buf_leef_m <- suppressWarnings(max(as.numeric(params_soort$Grens_Afstand_m), na.rm = TRUE))
      if (is.infinite(buf_leef_m) || is.na(buf_leef_m) || buf_leef_m <= 0) buf_leef_m <- 100
      
      if (!is_leeg(r_rand_val)) {
        mask_leef_buf <- maak_nabijheidsmasker(r_rand_val, buf_leef_m, master_grid)
        vp_finaal     <- terra::mask(laag_vp, mask_leef_buf)
        verwerkte_sporen[["voortplanting_bwk"]] <- vp_finaal
        verwerkte_sporen[["bos_bwk"]]           <- master_grid * NA_real_
        verwerkte_sporen[["bosrand_ecotoon"]]   <- r_rand_val
        rm(mask_leef_buf, vp_finaal, r_rand_val)
      } else {
        verwerkte_sporen[["voortplanting_bwk"]] <- master_grid * NA_real_
        verwerkte_sporen[["bos_bwk"]]           <- master_grid * NA_real_
        verwerkte_sporen[["bosrand_ecotoon"]]   <- master_grid * NA_real_
      }
      message(sprintf("       📊 Na Spaanse vlag zuid-ecotoon (bosrand >= %.2f ha + %dm): %.2f ha",
                      drempel_rand_ha, as.integer(buf_leef_m),
                      calc_ha_exact(voeg_toe_geclamped(verwerkte_sporen[["voortplanting_bwk"]], verwerkte_sporen[["bosrand_ecotoon"]]))))
    } else {
      verwerkte_sporen[["voortplanting_bwk"]] <- master_grid * NA_real_
      verwerkte_sporen[["bos_bwk"]]           <- master_grid * NA_real_
      verwerkte_sporen[["bosrand_ecotoon"]]   <- master_grid * NA_real_
    }
    
  } else if (heeft_ecotoon_archetype && length(verwerkte_sporen) >= 2) {
    tp_namen <- names(verwerkte_sporen)
    laag_a   <- verwerkte_sporen[[tp_namen[1]]]
    laag_b   <- verwerkte_sporen[[tp_namen[2]]]
    
    if (!is_leeg(laag_a) && !is_leeg(laag_b)) {
      mask_a_rand <- maak_nabijheidsmasker(laag_b, rand_diepte_m, master_grid)
      mask_b_rand <- maak_nabijheidsmasker(laag_a, rand_diepte_m, master_grid)
      r_rand_tot  <- voeg_toe_geclamped(terra::mask(laag_a, mask_a_rand), terra::mask(laag_b, mask_b_rand))
      rm(mask_a_rand, mask_b_rand)
      
      drempel_rand_ha <- suppressWarnings(min(as.numeric(params_soort$Kern_MinOpp_ha), na.rm = TRUE))
      if (is.infinite(drempel_rand_ha) || is.na(drempel_rand_ha) || drempel_rand_ha <= 0) drempel_rand_ha <- 0.25
      
      r_rand_val  <- cluster_filter_universeel(r_rand_tot, r_rand_tot, min_opp_ha = drempel_rand_ha, afstand_m = 0, werkelijk = TRUE)$raster
      rm(r_rand_tot)
      
      buf_leef_m <- suppressWarnings(max(as.numeric(params_soort$Grens_Afstand_m), na.rm = TRUE))
      if (is.infinite(buf_leef_m) || is.na(buf_leef_m) || buf_leef_m <= 0) buf_leef_m <- 100
      
      if (!is_leeg(r_rand_val)) {
        mask_leef_buf <- maak_nabijheidsmasker(r_rand_val, buf_leef_m, master_grid)
        for (tp in tp_namen) verwerkte_sporen[[tp]] <- terra::mask(verwerkte_sporen[[tp]], mask_leef_buf)
        verwerkte_sporen[["bosrand_ecotoon"]] <- r_rand_val
        rm(mask_leef_buf, r_rand_val)
      } else {
        for (tp in tp_namen) verwerkte_sporen[[tp]] <- master_grid * NA_real_
      }
    }
    
  } else if (!isTRUE(is_kempenseheidelibel) && !isTRUE(is_venlibel)) {
    if (is_wederzijds && length(verwerkte_sporen) >= 2) {
      rij_a <- params_soort %>% dplyr::filter(!is.na(Gebruik_Wederzijds) & as.logical(Gebruik_Wederzijds) & Spoor == "A") %>% dplyr::slice(1)
      rij_b <- params_soort %>% dplyr::filter(!is.na(Gebruik_Wederzijds) & as.logical(Gebruik_Wederzijds) & Spoor == "B") %>% dplyr::slice(1)
      tp_a  <- if (nrow(rij_a) > 0) trimws(rij_a$Type[1]) else names(verwerkte_sporen)[1]
      tp_b  <- if (nrow(rij_b) > 0) trimws(rij_b$Type[1]) else setdiff(names(verwerkte_sporen), tp_a)[1]
      
      dist_a <- if (nrow(rij_a) > 0) as.numeric(dplyr::coalesce(as.numeric(get_param(rij_a, "Grens_Afstand_m", NA)),
                                                                as.numeric(get_param(rij_a, "Wederzijdse_Afstand_m", NA)), 50)) else 50
      dist_b <- if (nrow(rij_b) > 0) as.numeric(dplyr::coalesce(as.numeric(get_param(rij_b, "Grens_Afstand_m", NA)),
                                                                as.numeric(get_param(rij_b, "Wederzijdse_Afstand_m", NA)), dist_a)) else dist_a
      
      if (length(tp_a) == 1 && length(tp_b) == 1 && !is.na(tp_a) && !is.na(tp_b) &&
          tp_a %in% names(verwerkte_sporen) && tp_b %in% names(verwerkte_sporen)) {
        message(sprintf("\n    🔗 Wederzijdse koppeling: '%s' (<= %dm) <-> '%s' (<= %dm)...", tp_a, as.integer(dist_a), tp_b, as.integer(dist_b)))
        res_wed <- hulp_wederzijdse_koppeling(verwerkte_sporen[[tp_a]], verwerkte_sporen[[tp_b]], dist_a_m = dist_a, dist_b_m = dist_b, master_grid = master_grid)
        verwerkte_sporen[[tp_a]] <- res_wed$laag_a_gekoppeld
        verwerkte_sporen[[tp_b]] <- res_wed$laag_b_gekoppeld
        message(sprintf("       📊 Na wederzijdse koppeling: '%s' = %.2f ha | '%s' = %.2f ha", tp_a, calc_ha_exact(verwerkte_sporen[[tp_a]]), tp_b, calc_ha_exact(verwerkte_sporen[[tp_b]])))
      }
    }
    
    for (i in 1:nrow(params_soort)) {
      rij         <- params_soort[i, ]
      doel_tp     <- trimws(rij$Type)
      huidig_sp   <- trimws(as.character(get_param(rij, "Spoor", "")))
      doel_key    <- if (huidig_sp != "" && paste0(doel_tp, ":", huidig_sp) %in% names(verwerkte_sporen)) paste0(doel_tp, ":", huidig_sp) else doel_tp
      kern_tp_raw <- get_param(rij, "Grens_Met_Type", NA)
      grens_m_raw <- get_param(rij, "Grens_Afstand_m", NA)
      grens_mom   <- tolower(trimws(get_param(rij, "Grens_Moment", "")))
      
      if (!is.na(kern_tp_raw) && !is.na(grens_m_raw) && grens_mom != "" && grens_mom != "voor_clustering" && doel_key %in% names(verwerkte_sporen)) {
        kern_types <- trimws(strsplit(as.character(kern_tp_raw), "[,;]+")[[1]])
        afstanden  <- as.numeric(trimws(strsplit(as.character(grens_m_raw), "[,;]+")[[1]]))
        if (length(afstanden) < length(kern_types)) afstanden <- rep(afstanden[1], length(kern_types))
        
        for (k in seq_along(kern_types)) {
          kern_tp <- kern_types[k]; grens_m <- afstanden[k]
          if (kern_tp %in% names(verwerkte_sporen) && grens_m > 0) {
            m_grens <- maak_nabijheidsmasker(verwerkte_sporen[[kern_tp]], grens_m, master_grid)
            if (!is_leeg(m_grens)) {
              if (grens_mom == "cluster_select" && doel_tp %in% names(cl_sporen) && !is_leeg(cl_sporen[[doel_tp]])) {
                cl_d        <- cl_sporen[[doel_tp]]
                contact_ids <- unique(na.omit(as.integer(terra::values(terra::mask(cl_d, m_grens), mat = FALSE))))
                if (length(contact_ids) > 0) {
                  cl_sporen[[doel_tp]]         <- terra::ifel(cl_d %in% as.integer(contact_ids), cl_d, NA)
                  verwerkte_sporen[[doel_key]] <- terra::mask(verwerkte_sporen[[doel_key]], cl_sporen[[doel_tp]])
                } else {
                  verwerkte_sporen[[doel_key]] <- master_grid * NA_real_; cl_sporen[[doel_tp]] <- master_grid * NA_real_
                }
                rm(cl_d)
              } else {
                verwerkte_sporen[[doel_key]] <- terra::mask(verwerkte_sporen[[doel_key]], m_grens)
              }
              verwerkte_sporen[[doel_tp]] <- verwerkte_sporen[[doel_key]]
              rm(m_grens)
            } else {
              verwerkte_sporen[[doel_key]] <- master_grid * NA_real_
              verwerkte_sporen[[doel_tp]]  <- master_grid * NA_real_
            }
          }
        }
      }
    }
  }
  
  # --- EINDE STAP 3: Exacte poelburentelling binnen 500 m (Knoflookpad & Vroedmeesterpad) ---
  if (is_amfibie_poel && all(c("waterbiotoop_bwk", "landbiotoop_bwk") %in% names(verwerkte_sporen))) {
    rij_w      <- params_soort[tolower(trimws(params_soort$Type)) == "waterbiotoop_bwk", ][1, ]
    min_poelen <- suppressWarnings(as.integer(get_param(rij_w, "Min_Aantal_Buren", NA)))
    straal_m   <- suppressWarnings(as.numeric(get_param(rij_w, "Actieradius_m", 500)))
    koppel_m   <- suppressWarnings(as.numeric(get_param(rij_w, "Grens_Afstand_m", if (is_knoflookpad) 200 else 500)))
    if (is.na(straal_m) || straal_m <= 0) straal_m <- 500
    if (is.na(koppel_m) || koppel_m <= 0) koppel_m <- if (is_knoflookpad) 200 else 500
    
    r_w <- verwerkte_sporen[["waterbiotoop_bwk"]]
    if (!is.na(min_poelen) && min_poelen > 1 && !is_leeg(r_w)) {
      message(sprintf("\n    🐸 Poelnetwerk-toets (Stap 3): minimaal %d poelen binnen %.0f m...", min_poelen, straal_m))
      cl_w <- clump_fast(terra::ifel(!is.na(r_w) & r_w > 0, 1L, NA_integer_), diag = TRUE, titel = "cl_poel_500m")
      sf_w <- sf::st_as_sf(terra::as.polygons(cl_w, dissolve = TRUE))
      colnames(sf_w)[1] <- "poel_id"
      
      n_buren   <- lengths(sf::st_intersects(sf::st_buffer(sf_w, dist = straal_m), sf_w))
      ok_poelen <- sf_w$poel_id[n_buren >= min_poelen]
      r_w_ok    <- if (length(ok_poelen) > 0) terra::mask(r_w, cl_w %in% as.integer(ok_poelen)) else (master_grid * NA_real_)
      
      unlink(attr(cl_w, "tmp_file"))
      rm(cl_w, sf_w)
      
      verwerkte_sporen[["waterbiotoop_bwk"]] <- r_w_ok
      if (!is_leeg(r_w_ok)) {
        m_w_koppel <- maak_nabijheidsmasker(r_w_ok, koppel_m, master_grid)
        verwerkte_sporen[["landbiotoop_bwk"]] <- terra::mask(verwerkte_sporen[["landbiotoop_bwk"]], m_w_koppel)
        rm(m_w_koppel)
      } else {
        verwerkte_sporen[["landbiotoop_bwk"]] <- master_grid * NA_real_
      }
      message(sprintf("       📊 Na poelburen-toets (>= %d poelen binnen %.0f m): Water = %.2f ha | Land = %.2f ha",
                      min_poelen, straal_m,
                      calc_ha_exact(verwerkte_sporen[["waterbiotoop_bwk"]]),
                      calc_ha_exact(verwerkte_sporen[["landbiotoop_bwk"]])))
    }
  }
  
  # --- EINDE STAP 3: Samenvoegen kernbiotoop + droog hp (<= 100m) & metapopulatie-clustering (Veldkrekel) ---
  if (is_veldkrekel && "bwk" %in% names(verwerkte_sporen)) {
    rij_vk        <- params_soort[tolower(trimws(params_soort$Type)) == "bwk", ][1, ]
    vk_min_ha     <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij_vk, "MinPatch_ha", NA)), 0.5))
    vk_kern_ha    <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij_vk, "Kern_MinOpp_ha", NA)), 2.0))
    vk_min_buren  <- as.integer(dplyr::coalesce(as.integer(get_param(rij_vk, "Min_Aantal_Buren", NA)), 3L))
    vk_zoek_m     <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij_vk, "AfstandBiotopen_m", NA)), 50))
    vk_straal_m   <- as.numeric(dplyr::coalesce(as.numeric(get_param(rij_vk, "Actieradius_m", NA)), 500))
    
    r_vk_tot <- verwerkte_sporen[["bwk"]]
    if ("hp_droog" %in% names(verwerkte_sporen) && !is_leeg(verwerkte_sporen[["hp_droog"]])) {
      r_vk_tot <- voeg_toe_geclamped(r_vk_tot, verwerkte_sporen[["hp_droog"]])
    }
    message(sprintf("\n    🦗 Veldkrekel-metapopulatie (Stap 3): bruto droog zandhabitat (bwk + hp_droog <= 100m) = %.2f ha", calc_ha_exact(r_vk_tot)))
    
    if (!is_leeg(r_vk_tot)) {
      res_vk <- cluster_filter_universeel(r_vk_tot, r_vk_tot, min_opp_ha = vk_min_ha, afstand_m = vk_zoek_m, werkelijk = TRUE)
      cl_vk  <- res_vk$clusters
      r_vk_m <- res_vk$raster
      rm(res_vk)
      
      if (!is_leeg(cl_vk)) {
        df_opp    <- terra::zonal(r_vk_m, cl_vk, fun = "sum", na.rm = TRUE); colnames(df_opp) <- c("ID", "Opp_Sum")
        dt_agg    <- data.table::as.data.table(df_opp)[, Opp_ha := Opp_Sum * 0.01]
        ids_groot <- dt_agg[!is.na(ID) & Opp_ha >= vk_kern_ha, ID]
        ids_klein <- dt_agg[!is.na(ID) & Opp_ha >= vk_min_ha & Opp_ha < vk_kern_ha, ID]
        
        r_groot <- if (length(ids_groot) > 0) terra::mask(r_vk_m, cl_vk %in% as.integer(ids_groot)) else (master_grid * NA_real_)
        r_klein <- if (length(ids_klein) > 0) terra::mask(r_vk_m, cl_vk %in% as.integer(ids_klein)) else (master_grid * NA_real_)
        
        if (vk_min_buren > 1 && !is_leeg(r_klein)) {
          p_poly <- terra::as.polygons(cl_vk, dissolve = TRUE)
          if (!is.null(p_poly) && nrow(p_poly) > 0) {
            sf_poly       <- sf::st_as_sf(p_poly)
            int_list      <- sf::st_intersects(sf::st_buffer(sf_poly, dist = vk_straal_m), sf_poly)
            meta_kern_idx <- which(lengths(int_list) >= vk_min_buren)
            if (length(meta_kern_idx) > 0) {
              alle_ids_vec     <- as.vector(terra::values(p_poly)[[1]])
              valide_klein_ids <- intersect(alle_ids_vec[unique(unlist(int_list[meta_kern_idx]))], ids_klein)
              r_klein_ok       <- if (length(valide_klein_ids) > 0) terra::mask(r_klein, cl_vk %in% as.integer(valide_klein_ids)) else (master_grid * NA_real_)
            } else {
              r_klein_ok <- master_grid * NA_real_
            }
            rm(sf_poly, int_list, p_poly)
          } else {
            r_klein_ok <- master_grid * NA_real_
          }
        } else {
          r_klein_ok <- master_grid * NA_real_
        }
        
        r_vk_fin <- voeg_toe_geclamped(r_groot, r_klein_ok)
        rm(r_groot, r_klein, r_klein_ok, df_opp, dt_agg)
      } else {
        r_vk_fin <- master_grid * NA_real_
      }
      if (!is.null(attr(cl_vk, "tmp_file"))) unlink(attr(cl_vk, "tmp_file"))
      rm(cl_vk, r_vk_m)
    } else {
      r_vk_fin <- master_grid * NA_real_
    }
    
    verwerkte_sporen[["bwk"]]      <- r_vk_fin
    verwerkte_sporen[["hp_droog"]] <- master_grid * NA_real_
    rm(r_vk_tot, r_vk_fin)
    message(sprintf("       📊 Na Veldkrekel metapopulatie-filter (>= %.1f ha of >= %.1f ha met >= %d buren <= %.0f m): %.2f ha",
                    vk_kern_ha, vk_min_ha, vk_min_buren, vk_straal_m, calc_ha_exact(verwerkte_sporen[["bwk"]])))
  }
  
  # ----------------------------------------------------------------------------
  # STAP 4: BRUTO COMPLEX SAMENVOEGEN, METACLUSTER & ACTIERADIUSTOETS
  # ----------------------------------------------------------------------------
  message("\n    🧩 Stap 4: Samenstellen van bruto complex (optelling van fracties)...")
  alle_keys        <- names(verwerkte_sporen)
  basis_types      <- alle_keys[!grepl(":[A-Z0-9]+$", alle_keys)]
  types_te_fuseren <- unlist(lapply(basis_types, function(bt) {
    spoor_variants <- alle_keys[startsWith(alle_keys, paste0(bt, ":"))]
    if (length(spoor_variants) > 1) spoor_variants else bt
  }))
  context_types    <- c("landbiotoop_bwk_ruim", "landbiotoop_bwk_ruim_bos", "land_ruim", 
                        "landbiotoop_rest_bwk", "landbiotoop_rest", "land_rest", "openwater", "uitsluiting",
                        "bwk_bosrand", "hooggroen_kle", "bwk_alluviaal_bos", "groenkaart_ooibos", "waterlopen1_bwk")
  types_te_fuseren <- types_te_fuseren[!(sub(":[A-Z0-9]+$", "", types_te_fuseren) %in% context_types)]
  
  final_opp <- NULL
  for (nm in types_te_fuseren) {
    r_sp <- verwerkte_sporen[[nm]]
    if (!is_leeg(r_sp)) final_opp <- voeg_toe_geclamped(final_opp, r_sp)
  }
  if (is.null(final_opp)) final_opp <- master_grid * NA_real_
  message(sprintf("       📊 Bruto samengesteld complex vóór metacluster: %.2f ha", calc_ha_exact(final_opp)))
  
  kol_c           <- intersect(c("MinComplex_ha", "Min_Complex_ha", "MinTotaleOpp_ha"), colnames(params_soort))[1]
  waarden_complex <- if (!is.na(kol_c)) params_soort[[kol_c]] else NA
  min_tot_ha      <- suppressWarnings(max(as.numeric(waarden_complex), na.rm = TRUE))
  zoek_tot_m      <- suppressWarnings(max(as.numeric(params_soort$AfstandBiotopen_m), na.rm = TRUE))
  if (is.infinite(zoek_tot_m) || is.na(zoek_tot_m) || zoek_tot_m <= 0) zoek_tot_m <- 50
  cl_opp          <- NULL
  
  if (!is.infinite(min_tot_ha) && !is.na(min_tot_ha) && min_tot_ha > 0) {
    message(sprintf("    🏝️ Metacluster-toets (MinComplex): Complex >= %.2f ha (zoekafstand %dm)...", min_tot_ha, as.integer(zoek_tot_m)))
    res_tot       <- cluster_filter_universeel(final_opp, final_opp, min_opp_ha = min_tot_ha, afstand_m = zoek_tot_m, werkelijk = TRUE)
    final_opp     <- res_tot$raster
    cl_opp        <- res_tot$clusters
    ha_na_complex <- calc_ha_exact(final_opp)
    message(sprintf("       📊 Na MinComplex clustering (>= %.1f ha): %.2f ha", min_tot_ha, ha_na_complex))
    
    actieradius_comp <- suppressWarnings(max(as.numeric(params_soort$Actieradius_m), na.rm = TRUE))
    if (!is.infinite(actieradius_comp) && !is.na(actieradius_comp) && actieradius_comp > 0 && 
        !is_amfibie_poel && !is_veldkrekel && "voortplanting_bwk" %in% names(verwerkte_sporen) && ha_na_complex > 0) {
      message(sprintf("    🎯 Actieradius-toets: Broedbos valideren binnen %d m van complex...", as.integer(actieradius_comp)))
      m_disp <- maak_nabijheidsmasker(final_opp, actieradius_comp, master_grid)
      verwerkte_sporen[["voortplanting_bwk"]] <- terra::mask(verwerkte_sporen[["voortplanting_bwk"]], m_disp)
      rm(m_disp)
      if ("foerageer_open" %in% names(verwerkte_sporen)) {
        verwerkte_sporen[["foerageer_open"]] <- terra::mask(verwerkte_sporen[["foerageer_open"]], final_opp)
      }
      final_opp <- NULL
      for (nm in types_te_fuseren) {
        r_sp <- verwerkte_sporen[[nm]]
        if (!is_leeg(r_sp)) final_opp <- voeg_toe_geclamped(final_opp, r_sp)
      }
      if (is.null(final_opp)) final_opp <- master_grid * NA_real_
      cl_opp <- NULL
    }
  }
  
  if (is.null(cl_opp)) {
    if (length(types_te_fuseren) == 1 && types_te_fuseren[1] %in% names(cl_sporen) && !is_leeg(cl_sporen[[types_te_fuseren[1]]])) {
      cl_opp <- cl_sporen[[types_te_fuseren[1]]]
    } else if (!is_leeg(final_opp)) {
      cl_fin <- clump_fast(terra::ifel(!is.na(final_opp) & final_opp > 0, 1L, NA_integer_), diag = TRUE, titel = paste0("cl_", bestandsnaam))
      cl_opp <- terra::mask(cl_fin, final_opp)
      unlink(attr(cl_fin, "tmp_file")); rm(cl_fin); gc()
    } else {
      cl_opp <- master_grid * NA_real_
    }
  }
  
  # --- STAP 4b: Samengesteld complexfilter voor amfibieën (opp_ha + wat_ha / land_ha / hel_ha) ---
  if (is_amfibie_poel && !is_leeg(cl_opp) && all(c("waterbiotoop_bwk", "landbiotoop_bwk") %in% names(verwerkte_sporen))) {
    # In Stap 4b: zonder geforceerde minimum-oppervlakte of minimum-waterha voor Knoflookpad
    min_opp_req <- if (!is.infinite(min_tot_ha) && !is.na(min_tot_ha) && min_tot_ha > 0) {
      if (is_knoflookpad) 0.0 else min_tot_ha
    } else {
      if (is_knoflookpad) 0.0 else 5.0
    }
    min_wat_req <- if (is_knoflookpad) 0.0 else 0.0
    min_lnd_req <- if (is_knoflookpad) 0.0 else 1.0
    min_hel_req <- if (is_vroedmeester) 5.0 else 0.0
    
    r_w_0 <- terra::ifel(is.na(verwerkte_sporen[["waterbiotoop_bwk"]]), 0, verwerkte_sporen[["waterbiotoop_bwk"]])
    r_l_0 <- terra::ifel(is.na(verwerkte_sporen[["landbiotoop_bwk"]]),  0, verwerkte_sporen[["landbiotoop_bwk"]])
    
    df_t <- terra::zonal(final_opp, cl_opp, fun = "sum", na.rm = TRUE); colnames(df_t) <- c("ID", "s_tot")
    df_w <- terra::zonal(r_w_0,     cl_opp, fun = "sum", na.rm = TRUE); colnames(df_w) <- c("ID", "s_wat")
    df_l <- terra::zonal(r_l_0,     cl_opp, fun = "sum", na.rm = TRUE); colnames(df_l) <- c("ID", "s_lnd")
    rm(r_w_0, r_l_0)
    
    # Voor Vroedmeesterpad: effectieve hellingoppervlakte (> 4°) binnen het complexcluster
    if (is_vroedmeester && min_hel_req > 0) {
      pad_hel <- get_path("helling_4gr", "hellingen", "helling",
                          fallback = here::here("data/input/Raster_Vlaanderen/vliegend_hert_4gr_DTMVLII_10m_comp.tif"))
      if (is.null(pad_hel) || !file.exists(pad_hel)) {
        stop("❌ Hellingraster niet gevonden op: ", pad_hel)
      }
      f_hel_al <- hulp_align_gdal(pad_hel, master_grid)
      r_hel    <- terra::rast(f_hel_al)
      r_hel_0  <- terra::ifel(!is.na(r_hel) & r_hel == 1, 1.0, 0.0)
      unlink(f_hel_al); rm(r_hel)
      
      df_h <- terra::zonal(r_hel_0, cl_opp, fun = "sum", na.rm = TRUE); colnames(df_h) <- c("ID", "s_hel")
      rm(r_hel_0)
    } else {
      df_h <- data.frame(ID = df_t$ID, s_hel = 0)
    }
    
    dt_c <- Reduce(function(x, y) merge(x, y, by = "ID", all.x = TRUE),
                   list(data.table::as.data.table(df_t), data.table::as.data.table(df_w),
                        data.table::as.data.table(df_l), data.table::as.data.table(df_h)))
    dt_c[, `:=`(opp_ha = s_tot * 0.01, wat_ha = s_wat * 0.01, land_ha = s_lnd * 0.01, hel_ha = s_hel * 0.01)]
    
    ok_c_ids <- dt_c[!is.na(ID) & ID > 0 &
                       opp_ha  >= min_opp_req &
                       wat_ha  >= min_wat_req &
                       land_ha >= min_lnd_req &
                       hel_ha  >= min_hel_req, ID]
    
    if (length(ok_c_ids) > 0) {
      cl_opp    <- terra::ifel(cl_opp %in% as.integer(ok_c_ids), cl_opp, NA)
      final_opp <- terra::mask(final_opp, cl_opp)
    } else {
      cl_opp <- master_grid * NA_real_; final_opp <- master_grid * NA_real_
    }
    rm(df_t, df_w, df_l, df_h, dt_c)
    message(sprintf("       📊 Na amfibie-complexfilter (opp >= %.0f ha, wat >= %.1f ha, land >= %.1f ha, hel > 4° >= %.1f ha): %.2f ha",
                    min_opp_req, min_wat_req, min_lnd_req, min_hel_req, calc_ha_exact(final_opp)))
  }
  
  # ----------------------------------------------------------------------------
  # STAP 5: MATRIXFILTER OP INTENSIEF GRASLAND (^hp < 90%) & DEELLAGEN EXPORT
  # ----------------------------------------------------------------------------
  hp_waarden <- suppressWarnings(as.numeric(params_soort$Max_Intensief_Grasland_Pct))
  max_hp_pct <- if (any(!is.na(hp_waarden))) max(hp_waarden, na.rm = TRUE) else NA_real_
  
  if (!is.na(max_hp_pct) && max_hp_pct > 0 && !is_leeg(cl_opp)) {
    message(sprintf("    📊 Matrixfilter: Aandeel intensief cultuurgrasland (hp) toetsen (< %.0f%%)...", max_hp_pct))
    r_hp       <- vul_raster_vanuit_parquet(ds_parquet = ds_parquet, codes_bevat = "hp", master_grid = master_grid, waarde_vast = NULL)
    r_hp_clean <- terra::ifel(is.na(r_hp), 0, r_hp); rm(r_hp)
    df_tot     <- terra::zonal(final_opp, cl_opp, fun = "sum", na.rm = TRUE); colnames(df_tot) <- c("ID", "Tot_Val")
    df_hp      <- terra::zonal(r_hp_clean, cl_opp, fun = "sum", na.rm = TRUE); colnames(df_hp) <- c("ID", "HP_Val")
    rm(r_hp_clean)
    dt_hp      <- merge(data.table::as.data.table(df_tot), data.table::as.data.table(df_hp), by = "ID", all.x = TRUE)
    dt_hp[is.na(HP_Val), HP_Val := 0]; dt_hp[, Fractie_HP := HP_Val / Tot_Val]
    ok_complex_ids <- dt_hp[!is.na(ID) & Fractie_HP < (max_hp_pct / 100), ID]
    
    if (length(ok_complex_ids) > 0) {
      cl_opp    <- terra::ifel(cl_opp %in% as.integer(ok_complex_ids), cl_opp, NA)
      final_opp <- terra::mask(final_opp, cl_opp)
    } else {
      final_opp <- master_grid * NA_real_; cl_opp <- master_grid * NA_real_
    }
    message(sprintf("       📊 Na matrixfilter (< %.0f%% hp): %.2f ha", max_hp_pct, calc_ha_exact(final_opp)))
  }
  
  message(sprintf("    ✅ [OK] Definitief berekend leefgebied voor %s: %.2f ha", soort_naam, calc_ha_exact(final_opp)))
  
  max_gat_waarden <- if ("Max_Gat_ha" %in% colnames(params_soort)) suppressWarnings(as.numeric(params_soort$Max_Gat_ha)) else NA_real_
  max_gat_soort   <- if (any(!is.na(max_gat_waarden))) max(max_gat_waarden, na.rm = TRUE) else NA_real_
  if (!is.na(max_gat_soort) && max_gat_soort > 0 && !is_leeg(final_opp) &&
      !(bestandsnaam %in% c("woudaap", "ixobrychusminutus"))) {
    message(sprintf("    🕳️ Gaten opvullen (< %.2f ha) via snelle vector-methode...", max_gat_soort))
    final_opp <- vul_gaten_vector_snel(final_opp, max_gat_ha = max_gat_soort, master_grid = master_grid, buffer_waarde = 0.5)
  }
  
  message(sprintf("    ✅ [OK] Definitief berekend leefgebied voor %s: %.2f ha", soort_naam, calc_ha_exact(final_opp)))
  
  # Alle berekeningen zijn tot hier met exacte fracties uitgevoerd.
  # Voor export zetten we alles om naar een strikt binair 1/NA raster (INT1U).
  naar_binair <- function(r) {
    if (is.null(r) || is_leeg(r)) return(master_grid * NA_integer_)
    terra::ifel(!is.na(r) & r > 0, 1L, NA_integer_)
  }
  
  res_uitvoer <- list(
    final_opp = naar_binair(final_opp),
    cl_opp    = cl_opp
  )
  
  for (nm in types_te_fuseren) {
    res_uitvoer[[nm]] <- naar_binair(terra::mask(verwerkte_sporen[[nm]], final_opp))
  }
  
  extra_deellagen <- intersect(c("bwk_bosrand", "hooggroen_kle", "bwk_alluviaal_bos", "groenkaart_ooibos"), names(verwerkte_sporen))
  for (ed in extra_deellagen) {
    res_uitvoer[[ed]] <- naar_binair(terra::mask(verwerkte_sporen[[ed]], final_opp))
  }
  
  if ("bwk_strikt" %in% names(verwerkte_sporen) && "bwk_inclusief" %in% names(verwerkte_sporen)) {
    r_bs <- terra::ifel(!is.na(verwerkte_sporen[["bwk_strikt"]]) & verwerkte_sporen[["bwk_strikt"]] > 0, 1, 0)
    r_bi <- terra::ifel(!is.na(verwerkte_sporen[["bwk_inclusief"]]) & verwerkte_sporen[["bwk_inclusief"]] > 0, 1, 0)
    res_uitvoer$gradatie <- terra::ifel(r_bs == 1, 2, terra::ifel(r_bi == 1, 1, NA_integer_))
    rm(r_bs, r_bi)
  }
  
  return(res_uitvoer)
}
