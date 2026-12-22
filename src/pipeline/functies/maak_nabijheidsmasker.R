maak_nabijheidsmasker <- function(r_bron, straal_m, master_grid) {
  if (is.null(r_bron) || is_leeg(r_bron)) return(master_grid * NA_integer_)
  
  # 1. Trim lege NA-randen weg en voeg enkel (straal_m + 50 m) marge toe -> bespaart tot 85% RAM!
  r_pos <- terra::ifel(!is.na(r_bron) & r_bron > 0, 1L, NA_integer_)
  r_sub <- try(terra::trim(r_pos, padding = ceiling((straal_m + 50) / 10)), silent = TRUE)
  if (inherits(r_sub, "try-error") || is_leeg(r_sub)) {
    rm(r_pos); return(master_grid * NA_integer_)
  }
  rm(r_pos)
  
  # 2. Bereken afstand uitsluitend op het compacte deelvenster
  r_dist <- terra::distance(r_sub)
  m_sub  <- terra::ifel(!is.na(r_dist) & r_dist <= straal_m, 1L, NA_integer_)
  rm(r_sub, r_dist); gc()
  
  # 3. Zet terug op het volledige Vlaanderen master_grid
  m_out <- terra::extend(m_sub, master_grid)
  rm(m_sub); gc()
  return(m_out)
}