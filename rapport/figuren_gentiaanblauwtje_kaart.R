library(terra)
library(here)

.stap_state <- new.env(parent = emptyenv())

reset_stap_logger <- function(soort, base_dir = here::here("data", "tmp_stappen")) {
  dir_soort <- file.path(base_dir, soort)
  dir.create(dir_soort, recursive = TRUE, showWarnings = FALSE)
  .stap_state$soort <- soort
  .stap_state$dir <- dir_soort
  .stap_state$idx <- 0L
  .stap_state$prev_sig <- NULL
}

raster_sig <- function(r) {
  # Lichtgewicht signatuur om identieke tussenstappen te vermijden
  vals <- values(r, mat = FALSE)
  paste(
    paste(ext(r)[], collapse = "_"),
    ncell(r),
    sum(!is.na(vals) & vals > 0),
    round(sum(vals, na.rm = TRUE), 3),
    sep = "|"
  )
}

log_stap_tif <- function(r, label) {
  if (!isTRUE(getOption("biotoop.save_steps", FALSE))) return(invisible(NULL))
  if (is.null(.stap_state$dir)) stop("Roep eerst reset_stap_logger() aan.")
  
  sig <- raster_sig(r)
  if (!is.null(.stap_state$prev_sig) && identical(sig, .stap_state$prev_sig)) {
    return(invisible(NULL)) # Geen wijziging -> geen extra .tif
  }
  
  .stap_state$idx <- .stap_state$idx + 1L
  .stap_state$prev_sig <- sig
  
  fname <- sprintf("%02d_%s.tif", .stap_state$idx, gsub("[^a-zA-Z0-9_-]", "_", label))
  out_path <- file.path(.stap_state$dir, fname)
  writeRaster(r, out_path, overwrite = TRUE, gdal = c("COMPRESS=LZW", "TILED=YES"))
  invisible(out_path)
}
