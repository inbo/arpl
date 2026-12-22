maak_kustregio_masker <- function(kust_buf_m, ds_parquet, master_grid, paths, force_overwrite = FALSE) {
  f_cache <- file.path(paths$dir_cache, sprintf("masker_kustregio_%dm.tif", as.integer(kust_buf_m)))
  if (file.exists(f_cache) && !force_overwrite) {
    test_r <- suppressWarnings(terra::rast(f_cache))
    if (terra::compareGeom(test_r, master_grid, stopOnError = FALSE)) {
      return(test_r)
    }
  }
  
  r_zee <- vul_raster_vanuit_parquet(
    ds_parquet  = ds_parquet,
    codes_bevat = c("zee", "1110", "1140"),
    master_grid = master_grid,
    waarde_vast = 1
  )
  if (!is.null(paths$huetzon) && file.exists(paths$huetzon)) {
    m_o2  <- haal_categorisch_masker(paths$huetzon, c("O2zout"), master_grid, paths$dir_cache, "huet")
    r_zee <- voeg_toe_geclamped(r_zee, m_o2)
    rm(m_o2)
  }
  m_zeebuf <- maak_nabijheidsmasker(r_zee, kust_buf_m, master_grid)
  rm(r_zee)
  
  pad_eco <- get_path("ecoregio", fallback = here::here("data/input/Raster_Vlaanderen/vlaanderen_ecoregio_10m.tif"))
  if (!is.null(pad_eco) && file.exists(pad_eco)) {
    f_eco_al <- hulp_align_gdal(pad_eco, master_grid)
    r_eco    <- terra::rast(f_eco_al)
    try(terra::set.cats(r_eco, layer = 1, value = NULL), silent = TRUE)
    m_kust <- terra::ifel((!is.na(r_eco) & r_eco %in% c(1L, 2L)) | (!is.na(m_zeebuf) & m_zeebuf == 1L), 1L, NA_integer_)
    unlink(f_eco_al)
    rm(r_eco)
  } else {
    m_kust <- m_zeebuf
  }
  rm(m_zeebuf)
  
  terra::writeRaster(m_kust, f_cache, overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")
  return(terra::rast(f_cache))
}
