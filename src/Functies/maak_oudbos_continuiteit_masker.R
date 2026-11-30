maak_oudbos_continuiteit_masker <- function(buf_m, master_grid, paths, force_overwrite = FALSE) {
  f_cache <- file.path(paths$dir_cache, sprintf("masker_oudbos_cont_%dm.tif", as.integer(buf_m)))
  if (file.exists(f_cache) && !force_overwrite) {
    test_r <- suppressWarnings(terra::rast(f_cache))
    if (terra::compareGeom(test_r, master_grid, stopOnError = FALSE)) {
      return(test_r)
    }
  }
  
  m_hist <- master_grid * NA_integer_
  
  pad_hist_lg <- get_path("hist_landgebruik", "historisch_landgebruik")
  if (!is.null(pad_hist_lg) && file.exists(pad_hist_lg)) {
    f_hlg_al <- hulp_align_gdal(pad_hist_lg, master_grid)
    r_hlg    <- terra::rast(f_hlg_al)
    m_hlg    <- terra::ifel(!is.na(r_hlg) & r_hlg > 0, 1L, NA_integer_)
    unlink(f_hlg_al)
    rm(r_hlg)
    if (!is_leeg(m_hlg)) {
      m_hist <- terra::ifel((!is.na(m_hist) & m_hist == 1L) | (!is.na(m_hlg) & m_hlg == 1L), 1L, NA_integer_)
    }
    rm(m_hlg)
  }
  
  if (!is.null(paths$bosleeftijd) && file.exists(paths$bosleeftijd)) {
    f_ob_al  <- hulp_align_gdal(paths$bosleeftijd, master_grid)
    r_ob_raw <- terra::rast(f_ob_al)
    r_ob_bin <- terra::ifel(!is.na(r_ob_raw) & (r_ob_raw %in% c(1, 2)), 1L, NA_integer_)
    unlink(f_ob_al)
    rm(r_ob_raw)
    
    m_ob <- if (buf_m > 0) maak_nabijheidsmasker(r_ob_bin, buf_m, master_grid) else r_ob_bin
    rm(r_ob_bin)
    if (!is_leeg(m_ob)) {
      m_hist <- terra::ifel((!is.na(m_hist) & m_hist == 1L) | (!is.na(m_ob) & m_ob == 1L), 1L, NA_integer_)
    }
    rm(m_ob)
  }
  
  terra::writeRaster(m_hist, f_cache, overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")
  return(terra::rast(f_cache))
}
