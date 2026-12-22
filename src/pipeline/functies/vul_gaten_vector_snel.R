vul_gaten_vector_snel <- function(r_in, max_gat_ha = 1.0, master_grid, buffer_waarde = 0.5) {
  if (is_leeg(r_in) || is.na(max_gat_ha) || max_gat_ha <= 0) return(r_in)
  if (!requireNamespace("sfheaders", quietly = TRUE)) {
    warning("Package 'sfheaders' niet geïnstalleerd; gaten opvullen overgeslagen.")
    return(r_in)
  }
  
  r_bin     <- terra::ifel(!is.na(r_in) & r_in > 0, 1L, NA_integer_)
  v_pol     <- terra::as.polygons(r_bin, dissolve = TRUE)
  sf_p      <- sf::st_as_sf(v_pol)
  max_m2    <- max_gat_ha * 10000
  sf_gevuld <- sfheaders::sf_remove_holes(sf_p, close = max_m2)
  
  r_fill <- terra::rasterize(terra::vect(sf_gevuld), master_grid, field = buffer_waarde)
  r_out  <- voeg_toe_geclamped(r_in, r_fill)
  
  rm(r_bin, v_pol, sf_p, sf_gevuld, r_fill); gc(verbose = FALSE)
  return(r_out)
}
