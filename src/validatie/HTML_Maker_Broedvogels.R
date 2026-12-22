library(terra)
library(sf)
library(leaflet)
library(htmlwidgets)
library(data.table)

broedvogels <- c(
  "Blauwborst", "Boomleeuwerik", "Bruine kiekendief", "Duinpieper", "Dwergstern",
  "Fluiter", "Graspieper", "Grauwe kiekendief", "Grauwe klauwier", "Grote stern",
  "Grutto", "Ijsvogel", "Kleine mantelmeeuw", "Kleine zilverreiger", "Kluut",
  "Korhoen", "Kraanvogel", "Kuifleeuwerik", "Kwak", "Kwartelkoning",
  "Lepelaar", "Matkop", "Middelste bonte specht", "Nachtegaal", "Nachtzwaluw",
  "Ooievaar", "Paapje", "Porseleinhoen", "Purperreiger", "Roerdomp",
  "Steltkluut", "Strandplevier", "Tapuit", "Tureluur", "Visdief",
  "Watersnip", "Wespendief", "Wielewaal", "Woudaap", "Wulp",
  "Zomertortel", "Zwarte specht", "Zwarte stern", "Zwartkopmeeuw"
)

basis_dir <- path.expand("~/Soortenbehoud/arpl")
dir_hoofd <- file.path(basis_dir, "data/output/Vlaanderen/Rasters_Soorten/01_Potentieel_Leefgebied")
dir_deel  <- file.path(dir_hoofd, "Deellagen")
dir_terr  <- file.path(basis_dir, "data/input/Territoria_Soorten/Vlaanderen")
dir_html  <- file.path(basis_dir, "data/output/Vlaanderen/HTML_Inspectie_Broedvogels")
dir.create(dir_html, showWarnings = FALSE, recursive = TRUE)

# Zet op TRUE als de territoria standaard zichtbaar moeten zijn bij openen, of FALSE om ze uitgevinkt te starten
territoria_standaard_aan <- FALSE

# Indexeer alle territoria-CSV's eenmalig
alle_terr_csvs <- list.files(dir_terr, pattern = "\\.csv$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)

zoek_territoria_bestand <- function(soort, lijst_csvs) {
  if (length(lijst_csvs) == 0) return(NA_character_)
  slug_soort <- tolower(gsub("[^a-z0-9]", "", soort))
  kernen <- tolower(gsub("[^a-z0-9]", "", sub("^(vl_)?territoria_|\\.csv$", "", basename(lijst_csvs), ignore.case = TRUE)))
  idx <- which(kernen == slug_soort)[1]
  if (is.na(idx)) idx <- grep(slug_soort, kernen)[1]
  if (is.na(idx)) return(NA_character_)
  return(lijst_csvs[idx])
}

lees_territoria_sf <- function(pad_csv) {
  dt <- tryCatch(data.table::fread(pad_csv), error = function(e) NULL)
  if (is.null(dt) || nrow(dt) == 0) return(NULL)
  
  nms_low <- tolower(trimws(names(dt)))
  kol_x <- names(dt)[nms_low %in% c("x", "x_lambert", "lambert_x", "x_coord", "x_l72", "lon", "longitude")][1]
  kol_y <- names(dt)[nms_low %in% c("y", "y_lambert", "lambert_y", "y_coord", "y_l72", "lat", "latitude")][1]
  if (is.na(kol_x) || is.na(kol_y)) return(NULL)
  
  if (is.character(dt[[kol_x]])) dt[, (kol_x) := as.numeric(gsub(",", ".", get(kol_x)))]
  if (is.character(dt[[kol_y]])) dt[, (kol_y) := as.numeric(gsub(",", ".", get(kol_y)))]
  dt <- dt[!is.na(get(kol_x)) & !is.na(get(kol_y))]
  if (nrow(dt) == 0) return(NULL)
  
  crs_in <- if (max(abs(dt[[kol_x]]), na.rm = TRUE) < 180) 4326 else 31370
  sf_pts <- sf::st_as_sf(dt, coords = c(kol_x, kol_y), crs = crs_in, remove = FALSE)
  if (crs_in != 31370) sf_pts <- sf::st_transform(sf_pts, 31370)
  return(sf_pts)
}

prep_raster_web <- function(pad_tif, agg_fact = 5) {
  if (!file.exists(pad_tif)) return(NULL)
  r <- terra::rast(pad_tif)
  r_bin <- terra::ifel(!is.na(r) & r > 0, 1L, NA_integer_)
  if (is.na(terra::global(r_bin, "max", na.rm = TRUE)[1, 1])) return(NULL)
  
  if (agg_fact > 1) {
    r_bin <- terra::aggregate(r_bin, fact = agg_fact, fun = "max", na.rm = TRUE)
  }
  terra::project(r_bin, "EPSG:3857", method = "near")
}

deellaag_kleuren <- c("#1b9e77", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d")
totaal_soorten   <- length(broedvogels)
start_totaal     <- Sys.time()

overslaan_bestaande <- TRUE   # Zet op FALSE als je toch alle kaarten opnieuw wilt overschrijven

for (i in seq_along(broedvogels)) {
  soort       <- broedvogels[i]
  start_soort <- Sys.time()
  slug        <- tolower(gsub(" ", "", soort))
  f_hoofd     <- file.path(dir_hoofd, paste0("Potentieel_Leefgebied_", slug, ".tif"))
  f_out       <- file.path(dir_html, paste0("Kaart_", slug, ".html"))
  
  pct <- round(100 * (i - 1) / totaal_soorten)
  message(sprintf("[%d/%d | %3d%%] 🦅 %s ...", i, totaal_soorten, pct, soort))
  
  # Sla over als de HTML-kaart al bestaat en groter is dan 0 bytes
  if (overslaan_bestaande && file.exists(f_out) && file.size(f_out) > 0) {
    message(sprintf("   ⏭️ Bestaat al (%s) — overgeslagen", basename(f_out)))
    next
  }
  
  r_hoofd_web <- prep_raster_web(f_hoofd, agg_fact = 5)
  if (is.null(r_hoofd_web)) {
    message("   ⚠️ Niet gevonden of leeg (0 ha) — overgeslagen")
    next
  }
  
  m <- leaflet(options = leafletOptions(preferCanvas = TRUE)) |>
    addProviderTiles(providers$Esri.WorldTopoMap, group = "Topokaart (Esri)") |>
    addProviderTiles(providers$Esri.WorldStreetMap, group = "Stratenkaart (Esri)") |>
    addProviderTiles(providers$Esri.WorldImagery, group = "Luchtfoto (Esri)")
  
  naam_hoofd <- paste0("Totaal leefgebied (", soort, ")")
  m <- m |> addRasterImage(
    r_hoofd_web,
    colors  = "#d95f02",
    opacity = 0.65,
    project = FALSE,
    group   = naam_hoofd
  )
  overlay_namen        <- naam_hoofd
  lagen_te_verbergen   <- character(0)
  
  # 1. Deellagen toevoegen (standaard verborgen, aanvinkbaar in menu)
  if (dir.exists(dir_deel)) {
    patroon_deel <- paste0("^(", slug, "|", tolower(gsub(" ", "_", soort)), ")_.*\\.tif$")
    f_delen <- list.files(dir_deel, pattern = patroon_deel, full.names = TRUE, ignore.case = TRUE)
    
    for (idx in seq_along(f_delen)) {
      f_d      <- f_delen[idx]
      raw_bn   <- tools::file_path_sans_ext(basename(f_d))
      deel_lbl <- sub(paste0("^(", slug, "|", tolower(gsub(" ", "_", soort)), ")_"), "", raw_bn, ignore.case = TRUE)
      
      r_deel_web <- prep_raster_web(f_d, agg_fact = 5)
      if (is.null(r_deel_web)) next
      
      naam_dl  <- paste0("Deellaag: ", deel_lbl)
      kleur_dl <- deellaag_kleuren[((idx - 1) %% length(deellaag_kleuren)) + 1]
      
      m <- m |> addRasterImage(
        r_deel_web,
        colors  = kleur_dl,
        opacity = 0.65,
        project = FALSE,
        group   = naam_dl
      )
      overlay_namen      <- c(overlay_namen, naam_dl)
      lagen_te_verbergen <- c(lagen_te_verbergen, naam_dl)
    }
  }
  
  # 2. Optionele Territoria-punten toevoegen (groen = op 10m raster, rood = erbuiten)
  n_terr_kaart <- 0L
  f_terr <- zoek_territoria_bestand(soort, alle_terr_csvs)
  if (!is.na(f_terr) && file.exists(f_terr)) {
    sf_pts <- lees_territoria_sf(f_terr)
    if (!is.null(sf_pts) && nrow(sf_pts) > 0) {
      # Controleer exact op het originele 10x10m raster of het territorium erin valt
      r_orig <- terra::rast(f_hoofd)
      vals   <- terra::extract(r_orig, terra::vect(sf_pts), ID = FALSE)[, 1]
      in_hab <- !is.na(vals) & vals > 0
      
      sf_wgs <- sf::st_transform(sf_pts, 4326)
      coords <- sf::st_coordinates(sf_wgs)
      
      # Bouw compacte popup-tekst (inclusief jaar indien beschikbaar)
      kol_jaar <- names(sf_pts)[tolower(names(sf_pts)) %in% c("jaar", "year", "periode")][1]
      jaar_txt <- if (!is.na(kol_jaar)) paste0("<br>Jaar: ", sf_pts[[kol_jaar]]) else ""
      status_txt <- ifelse(in_hab, "<span style='color:#1b9e77;font-weight:bold;'>Binnen leefgebied</span>",
                           "<span style='color:#d95f02;font-weight:bold;'>Buiten leefgebied</span>")
      popups <- paste0("<b>Territorium ", soort, "</b>", jaar_txt, "<br>Status: ", status_txt)
      
      naam_terr <- sprintf("Territoria (n=%d)", nrow(sf_wgs))
      m <- m |>
        addCircleMarkers(
          lng         = coords[, 1],
          lat         = coords[, 2],
          radius      = 5,
          color       = "#222222",
          weight      = 1,
          fillColor   = ifelse(in_hab, "#1b9e77", "#e31a1c"),
          fillOpacity = 0.85,
          popup       = popups,
          group       = naam_terr
        ) |>
        addLegend(
          position = "bottomright",
          colors   = c("#1b9e77", "#e31a1c"),
          labels   = c("Territorium in leefgebied", "Territorium buiten leefgebied"),
          title    = "Territoria",
          group    = naam_terr
        )
      
      overlay_namen <- c(overlay_namen, naam_terr)
      if (!territoria_standaard_aan) {
        lagen_te_verbergen <- c(lagen_te_verbergen, naam_terr)
      }
      n_terr_kaart <- nrow(sf_wgs)
      rm(r_orig)
    }
  }
  
  if (length(lagen_te_verbergen) > 0) {
    m <- m |> hideGroup(lagen_te_verbergen)
  }
  
  m <- m |>
    addLayersControl(
      baseGroups    = c("Topokaart (Esri)", "Stratenkaart (Esri)", "Luchtfoto (Esri)"),
      overlayGroups = overlay_namen,
      options       = layersControlOptions(collapsed = FALSE)
    ) |>
    addScaleBar(position = "bottomleft")
  
  htmlwidgets::saveWidget(m, file = normalizePath(f_out, mustWork = FALSE), selfcontained = TRUE)
  
  duur_s <- round(as.numeric(difftime(Sys.time(), start_soort, units = "secs")), 1)
  eta_m  <- round((as.numeric(difftime(Sys.time(), start_totaal, units = "secs")) / i) * (totaal_soorten - i) / 60, 1)
  message(sprintf("   ✅ Klaar in %.1fs (%d territoria) | ETA: %.1f min", duur_s, n_terr_kaart, eta_m))
  
  rm(m, r_hoofd_web); gc(verbose = FALSE)
}
