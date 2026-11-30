maak_nabijheidsmasker <- function(r_bron, dist_m, master_grid) {
  if (is.null(r_bron) || is_leeg(r_bron) || is.na(dist_m) || dist_m <= 0) {
    return(master_grid * NA_integer_)
  }
  f_bin <- tempfile(fileext = ".tif")
  terra::writeRaster(
    terra::ifel(!is.na(r_bron) & r_bron > 0, 1L, NA_integer_),
    f_bin, overwrite = TRUE, datatype = "INT1U", NAflag = 255
  )
  f_prox <- hulp_proximity_gdal(f_bin, dist_m)
  unlink(f_bin)
  
  p <- terra::rast(f_prox)
  m <- terra::ifel(!is.na(p) & p >= 0 & p <= dist_m, 1L, NA_integer_)
  unlink(f_prox)
  rm(p)
  return(m)
}
