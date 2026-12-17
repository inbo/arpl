library(terra)
library(sf)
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

# --- TESTMODUS (zet op FALSE voor alle 44 soorten over heel Vlaanderen) ---
test_modus   <- TRUE
test_soorten <- c("Blauwborst")   # Kies een soort waarvan je weet dat ze in het testgebied zit
test_extent  <- terra::ext(150000, 180000, 200000, 230000) # 30x30 km uitsnede in de Kempen (Lambert 72)

if (test_modus) {
  broedvogels <- test_soorten
  message("🧪 TESTMODUS ACTIEF: enkel ", paste(broedvogels, collapse = ", "), " binnen uitsnede...")
}

basis_dir <- path.expand("~/Soortenbehoud/arpl")
dir_hoofd <- file.path(basis_dir, "data/output/Vlaanderen/Rasters_Soorten/01_Potentieel_Leefgebied")
dir_deel  <- file.path(dir_hoofd, "Deellagen")
dir_terr  <- file.path(basis_dir, "data/input/Territoria_Soorten/Vlaanderen")
f_uit_csv <- file.path(basis_dir, "data/output/Vlaanderen/Validatie_Territoria_Broedvogels.csv")

# Indexeer eenmalig alle CSV's in Territoria_Soorten (inclusief eventuele submap 'Broedvogels')
alle_terr_csvs <- list.files(dir_terr, pattern = "\\.csv$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
message(sprintf("📂 Gevonden territoria-CSV's in %s: %d bestanden (bv. %s)",
                dir_terr, length(alle_terr_csvs), paste(head(basename(alle_terr_csvs), 3), collapse = ", ")))

lees_territoria_sf <- function(pad_csv) {
  dt <- tryCatch(data.table::fread(pad_csv), error = function(e) NULL)
  if (is.null(dt) || nrow(dt) == 0) return(NULL)
  
  nms_low <- tolower(trimws(names(dt)))
  kol_x <- names(dt)[nms_low %in% c("x", "x_lambert", "lambert_x", "x_coord", "x_l72", "lon", "longitude")][1]
  kol_y <- names(dt)[nms_low %in% c("y", "y_lambert", "lambert_y", "y_coord", "y_l72", "lat", "latitude")][1]
  if (is.na(kol_x) || is.na(kol_y)) return(NULL)
  
  dt <- dt[!is.na(get(kol_x)) & !is.na(get(kol_y))]
  if (nrow(dt) == 0) return(NULL)
  
  crs_in <- if (max(abs(as.numeric(dt[[kol_x]])), na.rm = TRUE) < 180) 4326 else 31370
  sf_pts <- sf::st_as_sf(dt, coords = c(kol_x, kol_y), crs = crs_in, remove = FALSE)
  if (crs_in != 31370) sf_pts <- sf::st_transform(sf_pts, 31370)
  return(sf_pts)
}

zoek_territoria_bestand <- function(soort, lijst_csvs) {
  if (length(lijst_csvs) == 0) return(NA_character_)
  slug_soort <- tolower(gsub("[^a-z0-9]", "", soort))
  # Verwijder veelvoorkomende prefixen zoals VL_Territoria_ of Territoria_
  kernen <- tolower(gsub("[^a-z0-9]", "", sub("^(vl_)?territoria_|\\.csv$", "", basename(lijst_csvs), ignore.case = TRUE)))
  idx <- which(kernen == slug_soort)[1]
  if (is.na(idx)) idx <- grep(slug_soort, kernen)[1]
  if (is.na(idx)) return(NA_character_)
  return(lijst_csvs[idx])
}

resultaten_lijst <- list()
totaal_soorten   <- length(broedvogels)
start_totaal     <- Sys.time()

for (i in seq_along(broedvogels)) {
  soort <- broedvogels[i]
  slug  <- tolower(gsub(" ", "", soort))
  pct   <- round(100 * (i - 1) / totaal_soorten)
  message(sprintf("[%d/%d | %3d%%] 📊 %s ...", i, totaal_soorten, pct, soort))
  
  f_csv <- zoek_territoria_bestand(soort, alle_terr_csvs)
  if (is.na(f_csv) || !file.exists(f_csv)) {
    message(sprintf("   ⚠️ Geen territoria-CSV gematcht voor %s", soort))
    next
  }
  
  sf_pts <- lees_territoria_sf(f_csv)
  if (is.null(sf_pts) || nrow(sf_pts) == 0) next
  
  n_tot    <- nrow(sf_pts)
  v_pts    <- terra::vect(sf_pts)
  if (test_modus) {
    v_pts <- terra::crop(v_pts, test_extent)
    if (length(v_pts) == 0) {
      message("   ⚠️ Geen territoria binnen test_extent — kies een ander venster of andere soort")
      next
    }
    n_tot <- length(v_pts)
  }
  v_buf50  <- terra::buffer(v_pts, width = 50)
  v_buf100 <- terra::buffer(v_pts, width = 100)
  
  f_hoofd      <- file.path(dir_hoofd, paste0("Potentieel_Leefgebied_", slug, ".tif"))
  patroon_deel <- paste0("^(", slug, "|", tolower(gsub(" ", "_", soort)), ")_.*\\.tif$")
  f_delen      <- if (dir.exists(dir_deel)) list.files(dir_deel, pattern = patroon_deel, full.names = TRUE, ignore.case = TRUE) else character(0)
  alle_tifs    <- c(if (file.exists(f_hoofd)) f_hoofd else character(0), f_delen)
  
  for (f_t in alle_tifs) {
    is_hoofd <- (basename(f_t) == basename(f_hoofd))
    laag_tp  <- if (is_hoofd) "Totaal_Leefgebied" else "Deellaag"
    laag_nm  <- if (is_hoofd) "Totaal_Leefgebied" else {
      sub(paste0("^(", slug, "|", tolower(gsub(" ", "_", soort)), ")_"), "",
          tools::file_path_sans_ext(basename(f_t)), ignore.case = TRUE)
    }
    
    r_laag <- terra::rast(f_t)
    if (test_modus) r_laag <- terra::crop(r_laag, test_extent)
    r_bin  <- terra::ifel(!is.na(r_laag) & r_laag > 0, 1L, NA_integer_)
    opp_ha <- round(as.numeric(terra::global(terra::ifel(!is.na(r_laag) & r_laag > 0, r_laag, 0), "sum", na.rm = TRUE)[1, 1]) * 0.01, 2)
    
    if (opp_ha == 0) {
      resultaten_lijst[[length(resultaten_lijst) + 1]] <- data.table::data.table(
        Soort = soort, Laag_Type = laag_tp, Laag_Naam = laag_nm, Kaart_Opp_ha = 0,
        Totaal_Territoria = n_tot, In_Kaart_0m_N = 0L, In_Kaart_0m_Pct = 0,
        In_Kaart_50m_N = 0L, In_Kaart_50m_Pct = 0, In_Kaart_100m_N = 0L, In_Kaart_100m_Pct = 0,
        Mismatch_0m_N = n_tot, Mismatch_0m_Pct = 100, Mismatch_100m_Pct = 100,
        Mediaan_Afst_Mis_m = NA_real_, Gemiddelde_Afst_Mis_m = NA_real_
      )
      next
    }
    
    val_0m   <- terra::extract(r_bin, v_pts, ID = FALSE)[, 1]
    hit_0m   <- !is.na(val_0m) & val_0m > 0
    val_50m  <- suppressWarnings(terra::extract(r_bin, v_buf50, fun = max, na.rm = TRUE, ID = FALSE)[, 1])
    hit_50m  <- !is.na(val_50m) & val_50m > 0
    val_100m <- suppressWarnings(terra::extract(r_bin, v_buf100, fun = max, na.rm = TRUE, ID = FALSE)[, 1])
    hit_100m <- !is.na(val_100m) & val_100m > 0
    
    # Snelle raster-afstand tot dichtstbijzijnde habitatcel voor gemiste territoria
    med_afst <- 0; gem_afst <- 0
    if (any(!hit_0m)) {
      r_dist   <- terra::distance(r_bin, v_pts[!hit_0m])
      afst_vec <- terra::extract(r_dist, v_pts[!hit_0m], ID = FALSE)[, 1]
      med_afst <- round(stats::median(afst_vec, na.rm = TRUE), 1)
      gem_afst <- round(mean(afst_vec, na.rm = TRUE), 1)
      rm(r_dist)
    }
    
    n_0m <- sum(hit_0m); n_50m <- sum(hit_50m); n_100m <- sum(hit_100m)
    resultaten_lijst[[length(resultaten_lijst) + 1]] <- data.table::data.table(
      Soort = soort, Laag_Type = laag_tp, Laag_Naam = laag_nm, Kaart_Opp_ha = opp_ha,
      Totaal_Territoria = n_tot, In_Kaart_0m_N = n_0m, In_Kaart_0m_Pct = round(100 * n_0m / n_tot, 1),
      In_Kaart_50m_N = n_50m, In_Kaart_50m_Pct = round(100 * n_50m / n_tot, 1),
      In_Kaart_100m_N = n_100m, In_Kaart_100m_Pct = round(100 * n_100m / n_tot, 1),
      Mismatch_0m_N = n_tot - n_0m, Mismatch_0m_Pct = round(100 * (n_tot - n_0m) / n_tot, 1),
      Mismatch_100m_Pct = round(100 * (n_tot - n_100m) / n_tot, 1),
      Mediaan_Afst_Mis_m = med_afst, Gemiddelde_Afst_Mis_m = gem_afst
    )
    message(sprintf("   -> %-20s | n=%4d | 0m: %5.1f%% | <=50m: %5.1f%% | <=100m: %5.1f%% | Mediaan mis: %sm",
                    laag_nm, n_tot, 100 * n_0m / n_tot, 100 * n_50m / n_tot, 100 * n_100m / n_tot, med_afst))
    rm(r_laag, r_bin)
  }
  gc(verbose = FALSE)
}

tabel_territoria <- data.table::rbindlist(resultaten_lijst, fill = TRUE)
data.table::fwrite(tabel_territoria, f_uit_csv, sep = ";", dec = ",")
message(sprintf("\n✅ Klaar in %.1f min! Resultaat: %s", as.numeric(difftime(Sys.time(), start_totaal, units = "mins")), f_uit_csv))
