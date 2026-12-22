# ==============================================================================
# src/preprocessing/bouw_scenario_parquet.R
# Bouwt een lokaal scenario-Parquet (gebied + buffer) door een scenario-.gpkg
# over BwkHab.shp heen te leggen. Identiek schema aan hoofd-BWK Parquet:
# kolommen: cel_id (GLOBAAL Vlaams), CODE, BWK_FRAC
# ==============================================================================

bouw_scenario_parquet <- function(scen_gpkg,
                                  gebied_pad,
                                  master_grid_sub,
                                  bwk_shp_pad = here::here("data/references/Shapefiles/BwkHab.shp"),
                                  buffer_m = 10000,
                                  out_parquet = NULL,
                                  force_overwrite = FALSE) {
  
  if (!is.null(out_parquet) && file.exists(out_parquet) && !force_overwrite) {
    message(sprintf("    📦 [CACHE] Scenario-Parquet al aanwezig: %s", basename(out_parquet)))
    return(arrow::open_dataset(out_parquet))
  }
  
  if (!file.exists(scen_gpkg)) stop("❌ Scenario-bestand niet gevonden: ", scen_gpkg)
  if (!file.exists(bwk_shp_pad)) stop("❌ BwkHab.shp niet gevonden: ", bwk_shp_pad)
  
  epsilon <- 0.00001
  get_eenh_pct <- function(n, index) {
    dplyr::case_when(
      n == 1 & index == 1 ~ 1.00,
      n == 2 & index == 1 ~ 0.70, n == 2 & index == 2 ~ 0.30,
      n == 3 & index == 1 ~ 0.60, n == 3 & index == 2 ~ 0.20, n == 3 & index == 3 ~ 0.20,
      n >= 4 & index == 1 ~ 0.60, n >= 4 & index == 2 ~ 0.20, n >= 4 & index == 3 ~ 0.10, n >= 4 & index == 4 ~ 0.10,
      TRUE ~ 0.00
    )
  }
  
  t_start <- Sys.time()
  message(sprintf("    ⏳ Scenario-Parquet bouwen uit %s (buffer: %d m)...", basename(scen_gpkg), as.integer(buffer_m)))
  
  # 1. Werkgebied (exact gelijk aan extent van master_grid_sub)
  e_sub <- as.vector(terra::ext(master_grid_sub)) # c(xmin, xmax, ymin, ymax)
  bb_sf <- sf::st_as_sfc(sf::st_bbox(c(
    xmin = as.numeric(e_sub[1]),
    xmax = as.numeric(e_sub[2]),
    ymin = as.numeric(e_sub[3]),
    ymax = as.numeric(e_sub[4])
  ), crs = 31370))
  
  # 2. Scenario inladen & filteren op gevulde nsb1 (incl. drop lege/NA-geometrieën)
  scen_sf <- sf::st_read(scen_gpkg, quiet = TRUE)
  scen_sf <- scen_sf[!sf::st_is_empty(scen_sf), ]
  scen_sf <- scen_sf |>
    sf::st_transform(31370) |>
    sf::st_make_valid() |>
    dplyr::filter(!is.na(nsb1) & nsb1 != "" & nsb1 != " " & nsb1 != "geen vegetatie NSB") |>
    sf::st_intersection(bb_sf)
  
  # 3. Alleen lokale BWK inladen (wkt_filter = razendsnel!)
  wkt_bb <- sf::st_as_text(bb_sf)
  bwk_lokaal <- sf::st_read(bwk_shp_pad, wkt_filter = wkt_bb, quiet = TRUE)
  bwk_lokaal <- bwk_lokaal[!sf::st_is_empty(bwk_lokaal), ]
  bwk_lokaal <- bwk_lokaal |>
    sf::st_transform(31370) |>
    sf::st_make_valid() |>
    sf::st_intersection(bb_sf)
  
  # 4. Overlay: waar scenario is ingevuld wint scenario, elders blijft BWK staan
  if (nrow(scen_sf) > 0) {
    sf_rest_bwk <- sf::st_difference(bwk_lokaal, sf::st_union(sf::st_geometry(scen_sf)))
    
    # Deel A: Scenario -> long format
    scen_sf <- dplyr::mutate(scen_sf, scen_poly_id = dplyr::row_number())
    df_scen_codes <- scen_sf |> sf::st_drop_geometry() |>
      dplyr::select(scen_poly_id, dplyr::matches("^nsb[1-8]$")) |>
      tidyr::pivot_longer(cols = dplyr::matches("^nsb[1-8]$"), names_to = "source_col", values_to = "CODE") |>
      dplyr::mutate(idx = as.numeric(sub("nsb", "", source_col)))
    
    df_scen_opp <- scen_sf |> sf::st_drop_geometry() |>
      dplyr::select(scen_poly_id, dplyr::matches("^pnsb[1-8]$")) |>
      tidyr::pivot_longer(cols = dplyr::matches("^pnsb[1-8]$"), names_to = "opp_col", values_to = "PCT_VAL") |>
      dplyr::mutate(idx = as.numeric(sub("pnsb", "", opp_col))) |>
      dplyr::select(scen_poly_id, idx, PCT_VAL)
    
    df_overlap_long <- df_scen_codes |>
      dplyr::left_join(df_scen_opp, by = c("scen_poly_id", "idx")) |>
      dplyr::mutate(BWK_FRAC = dplyr::coalesce(as.numeric(PCT_VAL), 0) / 100) |>
      dplyr::filter(!is.na(CODE) & CODE != "" & CODE != " " & CODE != "NA") |>
      dplyr::mutate(CODE = tolower(trimws(as.character(CODE)))) |>
      dplyr::group_by(scen_poly_id, CODE) |>
      dplyr::summarise(BWK_FRAC = sum(BWK_FRAC, na.rm = TRUE), .groups = "drop")
    
    vec_scen_finaal_sf <- scen_sf |> dplyr::select(scen_poly_id) |>
      dplyr::inner_join(df_overlap_long, by = "scen_poly_id") |>
      dplyr::mutate(poly_id = scen_poly_id) |>
      dplyr::select(poly_id, CODE, BWK_FRAC)
    max_scen_id <- max(scen_sf$scen_poly_id, default = 0)
  } else {
    message("    ⚠️ Scenario bevat geen geldige polygonen binnen dit gebied; volledige lokale BWK wordt behouden.")
    sf_rest_bwk <- bwk_lokaal
    vec_scen_finaal_sf <- NULL
    max_scen_id <- 0
  }
  
  # Deel B: Rest-BWK -> long format
  sf_rest_bwk <- dplyr::mutate(sf_rest_bwk, rest_poly_id = dplyr::row_number())
  for (i in 1:4) {
    phab_col <- paste0("PHAB", i)
    target_opp_col <- paste0("OPP_HAB", i)
    sf_rest_bwk[[target_opp_col]] <- if (phab_col %in% names(sf_rest_bwk)) {
      tidyr::replace_na(as.numeric(sf_rest_bwk[[phab_col]]), 0) / 100
    } else 0
  }
  exist_eenh <- intersect(c("EENH1", "EENH2", "EENH3", "EENH4"), names(sf_rest_bwk))
  if (length(exist_eenh) > 0) {
    eenh_matrix <- as.matrix(sf::st_drop_geometry(sf_rest_bwk[, exist_eenh]))
    sf_rest_bwk$n_filled <- rowSums(!is.na(eenh_matrix) & eenh_matrix != "" & eenh_matrix != " ")
    for (i in 1:4) sf_rest_bwk[[paste0("OPP_EENH", i)]] <- get_eenh_pct(sf_rest_bwk$n_filled, i)
  }
  exist_hab <- intersect(paste0("HAB", 1:5), names(sf_rest_bwk))
  
  df_eenh <- sf_rest_bwk |> sf::st_drop_geometry() |>
    dplyr::select(rest_poly_id, dplyr::any_of(exist_eenh)) |>
    tidyr::pivot_longer(cols = dplyr::any_of(exist_eenh), names_to = "source_col", values_to = "CODE") |>
    dplyr::mutate(idx = as.numeric(sub("EENH", "", source_col))) |>
    dplyr::left_join(
      sf_rest_bwk |> sf::st_drop_geometry() |>
        dplyr::select(rest_poly_id, dplyr::any_of(paste0("OPP_EENH", 1:4))) |>
        tidyr::pivot_longer(cols = dplyr::any_of(paste0("OPP_EENH", 1:4)), names_to = "opp_col", values_to = "OPP_VAL") |>
        dplyr::mutate(idx = as.numeric(sub("OPP_EENH", "", opp_col))) |>
        dplyr::select(rest_poly_id, idx, OPP_VAL),
      by = c("rest_poly_id", "idx")
    ) |>
    dplyr::mutate(BWK_FRAC = dplyr::case_when(idx <= 4 ~ dplyr::coalesce(as.numeric(OPP_VAL), 0), idx >= 5 ~ epsilon, TRUE ~ 0))
  
  df_hab <- sf_rest_bwk |> sf::st_drop_geometry() |>
    dplyr::select(rest_poly_id, dplyr::any_of(exist_hab)) |>
    tidyr::pivot_longer(cols = dplyr::any_of(exist_hab), names_to = "source_col", values_to = "CODE") |>
    dplyr::mutate(idx = as.numeric(sub("HAB", "", source_col))) |>
    dplyr::left_join(
      sf_rest_bwk |> sf::st_drop_geometry() |>
        dplyr::select(rest_poly_id, dplyr::any_of(paste0("OPP_HAB", 1:4))) |>
        tidyr::pivot_longer(cols = dplyr::any_of(paste0("OPP_HAB", 1:4)), names_to = "opp_col", values_to = "OPP_VAL") |>
        dplyr::mutate(idx = as.numeric(sub("OPP_HAB", "", opp_col))) |>
        dplyr::select(rest_poly_id, idx, OPP_VAL),
      by = c("rest_poly_id", "idx")
    ) |>
    dplyr::mutate(BWK_FRAC = dplyr::case_when(idx <= 4 ~ dplyr::coalesce(as.numeric(OPP_VAL), 0), idx >= 5 ~ epsilon, TRUE ~ 0))
  
  df_rest_clean <- dplyr::bind_rows(df_eenh, df_hab) |>
    dplyr::filter(!is.na(CODE) & CODE != "" & CODE != " " & CODE != "NA") |>
    dplyr::mutate(CODE = tolower(trimws(as.character(CODE)))) |>
    dplyr::group_by(rest_poly_id, CODE) |>
    dplyr::summarise(BWK_FRAC = max(BWK_FRAC, na.rm = TRUE), .groups = "drop")
  
  vec_bwk_finaal_sf <- sf_rest_bwk |> dplyr::select(rest_poly_id) |>
    dplyr::inner_join(df_rest_clean, by = "rest_poly_id") |>
    dplyr::mutate(poly_id = rest_poly_id + max_scen_id) |>
    dplyr::select(poly_id, CODE, BWK_FRAC)
  
  # Samenvoegen & geometrie opschonen
  vec_sf_long <- if (!is.null(vec_scen_finaal_sf)) {
    dplyr::bind_rows(vec_scen_finaal_sf, vec_bwk_finaal_sf)
  } else {
    vec_bwk_finaal_sf
  }
  vec_sf_long <- sf::st_make_valid(vec_sf_long)
  vec_sf_long <- vec_sf_long[!sf::st_is_empty(vec_sf_long), ]
  vec_sf_long <- vec_sf_long[sf::st_dimension(vec_sf_long) == 2, ]
  vec_sf_long <- sf::st_cast(vec_sf_long, "MULTIPOLYGON")
  vec_sf_long <- vec_sf_long[as.numeric(sf::st_area(vec_sf_long)) > 0.001, ]
  
  # 5. Extractie op het lokale master_grid_sub + conversie naar GLOBALE Vlaamse cel_id's
  # zodat extract_bwk_laag() dit Parquet identiek behandelt als het hoofd-BWK Parquet!
  r_full_vl   <- terra::rast(here::here("data/input/Raster_Vlaanderen/Vlaanderen_MasterGrid_10m.tif"))[[1]]
  xy_sub      <- terra::xyFromCell(master_grid_sub[[1]], seq_len(terra::ncell(master_grid_sub[[1]])))
  globale_ids <- terra::cellFromXY(r_full_vl, xy_sub)
  rm(r_full_vl, xy_sub)
  
  unieke_codes <- sort(unique(vec_sf_long$CODE))
  lijst_code_tabellen <- vector("list", length(unieke_codes))
  names(lijst_code_tabellen) <- unieke_codes
  
  for (h_code in unieke_codes) {
    sub_sf <- vec_sf_long[vec_sf_long$CODE == h_code, ]
    if (nrow(sub_sf) > 0) {
      extractie <- exactextractr::exact_extract(master_grid_sub[[1]], sub_sf, include_cell = TRUE, progress = FALSE)
      df_extract <- if (is.data.frame(extractie)) {
        data.table::as.data.table(extractie)[, polygon_id := 1L]
      } else {
        data.table::rbindlist(extractie, idcol = "polygon_id")
      }
      if (nrow(df_extract) > 0) {
        df_extract[, BWK_FRAC := coverage_fraction * sub_sf$BWK_FRAC[polygon_id]]
        df_cel_som <- df_extract[, .(BWK_FRAC = pmin(sum(BWK_FRAC, na.rm = TRUE), 1.00)), by = .(cell)]
        data.table::setnames(df_cel_som, "cell", "cel_id")
        df_cel_som[, cel_id := globale_ids[cel_id]]
        df_cel_som <- df_cel_som[!is.na(cel_id) & BWK_FRAC > 0]
        df_cel_som[, CODE := h_code]
        lijst_code_tabellen[[h_code]] <- df_cel_som
      }
    }
  }
  
  dt_scen <- data.table::rbindlist(lijst_code_tabellen, use.names = TRUE)
  if (!is.null(out_parquet)) {
    dir.create(dirname(out_parquet), showWarnings = FALSE, recursive = TRUE)
    arrow::write_parquet(dt_scen, out_parquet)
    message(sprintf("    ✅ Scenario-Parquet opgeslagen: %s (%.2f min)", basename(out_parquet),
                    as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
    return(arrow::open_dataset(out_parquet))
  }
  
  return(arrow::as_arrow_table(dt_scen))
}
