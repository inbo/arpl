haal_stilstaande_watervlakken <- function(min_breedte_m = 20, min_opp_m2 = 100, master_grid, paths, force_overwrite = FALSE) {
  f_cache <- file.path(paths$dir_cache, sprintf("masker_watervlakken_b%dm_o%dm2.tif", as.integer(min_breedte_m), as.integer(min_opp_m2)))
  if (file.exists(f_cache) && !force_overwrite) {
    test_r <- suppressWarnings(terra::rast(f_cache))
    if (terra::compareGeom(test_r, master_grid, stopOnError = FALSE)) {
      return(test_r)
    }
  }
  
  r_wv_comb <- master_grid * NA_real_
  pad_wv    <- get_path("watervlakken_raster", "watervlakken")
  if (!is.null(pad_wv) && file.exists(pad_wv)) {
    f_wv_al   <- hulp_align_gdal(pad_wv, master_grid)
    r_wv      <- terra::rast(f_wv_al)
    r_wv_comb <- voeg_toe_geclamped(r_wv_comb, terra::ifel(!is.na(r_wv) & r_wv > 0, r_wv, NA_real_))
    unlink(f_wv_al)
    rm(r_wv)
    gc()
  }
  if (!is.null(paths$grb_water) && file.exists(paths$grb_water)) {
    f_grb_al  <- hulp_align_gdal(paths$grb_water, master_grid)
    r_grb     <- terra::rast(f_grb_al)
    r_wv_comb <- voeg_toe_geclamped(r_wv_comb, terra::ifel(!is.na(r_grb) & r_grb > 0, r_grb, NA_real_))
    unlink(f_grb_al)
    rm(r_grb)
    gc()
  }
  
  if (!is_leeg(r_wv_comb) && min_breedte_m > 0) {
    r_wv_comb <- hulp_morfologische_opening(r_wv_comb, diameter_m = min_breedte_m, master_grid = master_grid)
    gc()
  }
  
  if (!is_leeg(r_wv_comb) && min_opp_m2 > 0) {
    r_wv_bin <- terra::ifel(!is.na(r_wv_comb) & r_wv_comb > 0, 1L, NA_integer_)
    cl_wv    <- clump_fast(r_wv_bin, diag = TRUE, titel = "cl_wv_clean")
    rm(r_wv_bin)
    
    opp_tbl     <- terra::zonal(r_wv_comb, cl_wv, fun = "sum", na.rm = TRUE)
    geldige_ids <- opp_tbl[opp_tbl[, 2] * 100 >= min_opp_m2, 1]
    r_wv_comb   <- if (length(geldige_ids) > 0) {
      terra::ifel(cl_wv %in% as.integer(geldige_ids), r_wv_comb, NA_real_)
    } else {
      master_grid * NA_real_
    }
    unlink(attr(cl_wv, "tmp_file"))
    rm(cl_wv, opp_tbl)
    gc()
  }
  
  terra::writeRaster(r_wv_comb, f_cache, overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")
  return(terra::rast(f_cache))
}
