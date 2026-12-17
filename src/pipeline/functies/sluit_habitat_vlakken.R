sluit_habitat_vlakken <- function(r_in, sluit_m, master_grid, r_uitsl = NULL, buffer_waarde = 0.5) {
  if (is.null(r_in) || is_leeg(r_in) || is.na(sluit_m) || sluit_m <= 0) {
    return(r_in)
  }
  m_buf <- maak_nabijheidsmasker(r_in, sluit_m, master_grid)
  if (!is.null(r_uitsl) && !is_leeg(r_uitsl)) {
    m_weg <- terra::ifel(!is.na(r_uitsl) & r_uitsl > 0.5, 1L, NA_integer_)
    m_buf <- terra::mask(m_buf, m_weg, inverse = TRUE)
    rm(m_weg)
  }
  r_uit <- terra::cover(r_in, terra::ifel(!is.na(m_buf), buffer_waarde, NA_real_))
  rm(m_buf)
  return(r_uit)
}
