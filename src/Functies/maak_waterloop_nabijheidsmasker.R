maak_waterloop_nabijheidsmasker <- function(dist_m, master_grid, paths, huet_labels = NULL, incl_vha_grb = FALSE) {
  r_wl <- master_grid * NA_real_
  
  if (!is.null(paths$huetzon) && file.exists(paths$huetzon)) {
    if (!is.null(huet_labels) && length(huet_labels) > 0 && !(tolower(huet_labels[1]) %in% c("alle", "all"))) {
      m_hz <- haal_categorisch_masker(paths$huetzon, huet_labels, master_grid, paths$dir_cache, "huet")
    } else {
      f_hz_al <- hulp_align_gdal(paths$huetzon, master_grid)
      r_hz    <- terra::rast(f_hz_al)
      m_hz    <- terra::ifel(!is.na(r_hz) & r_hz > 0, 1.0, NA_real_)
      unlink(f_hz_al)
      rm(r_hz)
    }
    r_wl <- voeg_toe_geclamped(r_wl, m_hz)
    rm(m_hz)
  }
  
  if (incl_vha_grb) {
    pad_vha <- get_path("vha_waterlopen", "vha")
    if (!is.null(pad_vha) && file.exists(pad_vha)) {
      f_vha_al <- hulp_align_gdal(pad_vha, master_grid)
      r_vha    <- terra::rast(f_vha_al)
      r_wl     <- voeg_toe_geclamped(r_wl, terra::ifel(!is.na(r_vha) & r_vha > 0, 1.0, NA_real_))
      unlink(f_vha_al)
      rm(r_vha)
    }
    if (!is.null(paths$grb_water) && file.exists(paths$grb_water)) {
      f_grb_al <- hulp_align_gdal(paths$grb_water, master_grid)
      r_grb    <- terra::rast(f_grb_al)
      r_wl     <- voeg_toe_geclamped(r_wl, terra::ifel(!is.na(r_grb) & r_grb > 0, 1.0, NA_real_))
      unlink(f_grb_al)
      rm(r_grb)
    }
  }
  
  m_buf <- maak_nabijheidsmasker(r_wl, dist_m, master_grid)
  rm(r_wl)
  return(m_buf)
}
