library(arrow)
library(data.table)
library(terra)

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
test_modus <- TRUE
if (test_modus) broedvogels <- c("Blauwborst")

basis_dir   <- path.expand("~/Soortenbehoud/arpl")
master_grid <- terra::rast(file.path(basis_dir, "data/input/Raster_Vlaanderen/Vlaanderen_MasterGrid_10m.tif"))
dir_wn      <- file.path(basis_dir, "data/input/Waarnemingen_Soorten/Vlaanderen/Broedvogels")
pad_pq      <- normalizePath(file.path(basis_dir, "data/input/Raster_Vlaanderen/BWK_TidyTabel_Smal_Vlaanderen_2025.parquet"), winslash = "/")
f_uit_bwk   <- file.path(basis_dir, "data/output/Vlaanderen/BWK_Profiel_Waarnemingen_Broedvogels.csv")

zoek_wn_bestand <- function(soort, map_wn) {
  alle_csv <- list.files(map_wn, pattern = "^VL_Alle_.*\\.csv$", full.names = TRUE, ignore.case = TRUE)
  if (length(alle_csv) == 0) return(NA_character_)
  slug_soort <- tolower(gsub("[^a-z0-9]", "", soort))
  slug_files <- tolower(gsub("[^a-z0-9]", "", sub("^VL_Alle_|\\.csv$", "", basename(alle_csv), ignore.case = TRUE)))
  idx <- which(slug_files == slug_soort)[1]
  if (is.na(idx)) return(NA_character_)
  return(alle_csv[idx])
}

start_totaal <- Sys.time()

# STAP 1: Verzamel alle (Soort, cel_id, n_wn, n_broed) van alle 44 soorten
message("⏳ Stap 1/3: Waarnemingen van alle 44 broedvogels omzetten naar cel_id...")
alle_wn_csvs <- list.files(dir_wn, pattern = "\\.csv$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
message(sprintf("   📂 Gevonden CSV-bestanden in %s: %d (bv. %s)",
                dir_wn, length(alle_wn_csvs), paste(head(basename(alle_wn_csvs), 3), collapse = ", ")))

zoek_wn_bestand <- function(soort, lijst_csvs) {
  if (length(lijst_csvs) == 0) return(NA_character_)
  slug_soort <- tolower(gsub("[^a-z0-9]", "", soort))
  kernen <- tolower(gsub("[^a-z0-9]", "", sub("^(vl_)?(alle|waarnemingen)_|\\.csv$", "", basename(lijst_csvs), ignore.case = TRUE)))
  idx <- which(kernen == slug_soort)[1]
  if (is.na(idx)) idx <- grep(slug_soort, kernen)[1]
  if (is.na(idx)) return(NA_character_)
  return(lijst_csvs[idx])
}

lijst_cellen <- list()
meta_soort   <- list()

for (soort in broedvogels) {
  f_wn <- zoek_wn_bestand(soort, alle_wn_csvs)
  if (is.na(f_wn) || !file.exists(f_wn)) {
    message(sprintf("   ⚠️ Geen bestand gevonden voor %s", soort))
    next
  }
  
  dt_wn <- data.table::fread(f_wn)
  if (nrow(dt_wn) == 0) next
  n_ruw <- nrow(dt_wn)
  
  # Detecteer x- en y-kolommen flexibel (ongevoelig voor hoofdletters)
  nms_low <- tolower(trimws(names(dt_wn)))
  kol_x <- names(dt_wn)[nms_low %in% c("x", "x_lambert", "lambert_x", "x_coord", "lon", "longitude")][1]
  kol_y <- names(dt_wn)[nms_low %in% c("y", "y_lambert", "lambert_y", "y_coord", "lat", "latitude")][1]
  if (is.na(kol_x) || is.na(kol_y)) {
    message(sprintf("   ⚠️ Geen x/y-kolom in %s (kolommen: %s)", basename(f_wn), paste(names(dt_wn), collapse = ", ")))
    next
  }
  
  x_val <- as.numeric(gsub(",", ".", as.character(dt_wn[[kol_x]])))
  y_val <- as.numeric(gsub(",", ".", as.character(dt_wn[[kol_y]])))
  dt_wn[, `:=`(x_num = x_val, y_num = y_val)]
  
  if ("overvliege" %in% nms_low) {
    kol_ov <- names(dt_wn)[nms_low == "overvliege"][1]
    dt_wn  <- dt_wn[is.na(get(kol_ov)) | get(kol_ov) == 0]
  }
  dt_wn <- dt_wn[!is.na(x_num) & !is.na(y_num)]
  if (nrow(dt_wn) == 0) next
  
  if ("broedcode" %in% nms_low) {
    kol_bc <- names(dt_wn)[nms_low == "broedcode"][1]
    dt_wn[, is_broed := as.integer(!is.na(get(kol_bc)) & get(kol_bc) > 0)]
  } else {
    dt_wn[, is_broed := 0L]
  }
  
  dt_wn[, cel_id := as.numeric(terra::cellFromXY(master_grid, cbind(x_num, y_num)))]
  dt_wn <- dt_wn[!is.na(cel_id)]
  if (nrow(dt_wn) == 0) next
  
  lijst_cellen[[length(lijst_cellen) + 1]] <- dt_wn[, .(Soort = soort, n_wn = .N, n_broed = sum(is_broed)), by = cel_id]
  meta_soort[[length(meta_soort) + 1]] <- data.table::data.table(
    Soort               = soort,
    Totaal_Wn_Ruw       = n_ruw,
    Totaal_Wn_Zonder_Ov = nrow(dt_wn),
    Totaal_Wn_Broed     = sum(dt_wn$is_broed)
  )
}

if (length(lijst_cellen) == 0) stop("❌ Geen enkele waarneming ingelezen — bekijk de waarschuwingen hierboven.")

dt_alle_cellen <- data.table::rbindlist(lijst_cellen)
dt_meta        <- data.table::rbindlist(meta_soort)
unieke_cellen  <- unique(dt_alle_cellen[, .(cel_id)])

# STAP 2: Lees BWK-Parquet streaming in batches van 2.000.000 rijen via Arrow (0 RAM-overload, geen DLL-conflict)
message("⏳ Stap 2/3: BWK-Parquet streaming filteren via Arrow RecordBatchReader...")
data.table::setkey(unieke_cellen, cel_id)

ds_bwk  <- arrow::open_dataset(pad_pq)
scanner <- arrow::Scanner$create(ds_bwk, columns = c("cel_id", "CODE", "BWK_FRAC"), batch_size = 2000000L)
reader  <- scanner$ToRecordBatchReader()

lijst_pq  <- list()
batch_nr  <- 0L

repeat {
  batch <- reader$read_next_batch()
  if (is.null(batch)) break
  batch_nr <- batch_nr + 1L
  
  dt_b <- data.table::as.data.table(batch)
  dt_b[, cel_id := as.numeric(cel_id)]
  data.table::setkey(dt_b, cel_id)
  
  # Snelle indexed semi-join op unieke_cellen
  dt_hit <- dt_b[unieke_cellen, nomatch = 0L]
  if (nrow(dt_hit) > 0) {
    lijst_pq[[length(lijst_pq) + 1L]] <- dt_hit
  }
  
  if (batch_nr %% 10L == 0L) {
    message(sprintf("   ... batch %d verwerkt (%s matches verzameld)",
                    batch_nr, format(sum(vapply(lijst_pq, nrow, integer(1))), big.mark = ".")))
  }
}

dt_pq_sub <- data.table::rbindlist(lijst_pq)
rm(lijst_pq, reader, scanner, ds_bwk); gc(verbose = FALSE)

message(sprintf("   -> %s BWK-rijen opgehaald uit Parquet in %.1f sec!",
                format(nrow(dt_pq_sub), big.mark = "."),
                as.numeric(difftime(Sys.time(), start_totaal, units = "secs"))))

# Cache de opgehaalde Parquet-matches zodat Stap 3 altijd in <1 sec herhaald kan worden
saveRDS(dt_pq_sub, file.path(basis_dir, "data/output/Vlaanderen/BWK_Matches_Cache_Broedvogels.rds"))

# STAP 3: Aggregeer per soort en Code_Type (BWK_Eenheid vs. Habitattype)
message("⏳ Stap 3/3: Percentages berekenen per soort...")
dt_pq_sub[, Code_Type := data.table::fifelse(
  grepl("^(gh|rbb|[0-9]{4})", tolower(trimws(CODE))),
  "Habitattype",
  "BWK_Eenheid"
)]

dt_join <- merge(dt_pq_sub, dt_alle_cellen, by = "cel_id", allow.cartesian = TRUE)

dt_sam <- dt_join[, .(
  Gewogen_Wn_Totaal = round(sum(BWK_FRAC * n_wn, na.rm = TRUE), 2),
  Gewogen_Wn_Broed  = round(sum(BWK_FRAC * n_broed, na.rm = TRUE), 2),
  Aantal_Wn_In_Cel  = sum(n_wn),
  Gem_Fractie_Cel   = round(mean(BWK_FRAC, na.rm = TRUE), 3)
), by = .(Soort, Code_Type, Code = CODE)]

dt_sam <- merge(dt_sam, dt_meta, by = "Soort")

dt_sam[, `:=`(
  Aandeel_Totaal_Pct = if (sum(Gewogen_Wn_Totaal) > 0) round(100 * Gewogen_Wn_Totaal / sum(Gewogen_Wn_Totaal), 2) else 0,
  Aandeel_Broed_Pct  = if (sum(Gewogen_Wn_Broed) > 0) round(100 * Gewogen_Wn_Broed / sum(Gewogen_Wn_Broed), 2) else NA_real_
), by = .(Soort, Code_Type)]

data.table::setorder(dt_sam, Soort, Code_Type, -Aandeel_Totaal_Pct)
dt_sam[, `:=`(
  Rang           = seq_len(.N),
  Cumulatief_Pct = round(cumsum(Aandeel_Totaal_Pct), 2)
), by = .(Soort, Code_Type)]

data.table::setcolorder(dt_sam, c(
  "Soort", "Code_Type", "Rang", "Code",
  "Aandeel_Totaal_Pct", "Cumulatief_Pct", "Aandeel_Broed_Pct",
  "Gewogen_Wn_Totaal", "Gewogen_Wn_Broed", "Aantal_Wn_In_Cel",
  "Gem_Fractie_Cel", "Totaal_Wn_Zonder_Ov", "Totaal_Wn_Broed", "Totaal_Wn_Ruw"
))

tabel_bwk_wn <- dt_sam[Aandeel_Totaal_Pct >= 0.5 | Rang <= 20]
if (file.exists(f_uit_bwk)) file.remove(f_uit_bwk)
data.table::fwrite(tabel_bwk_wn, f_uit_bwk, sep = ";", dec = ",")

duur_tot <- round(as.numeric(difftime(Sys.time(), start_totaal, units = "secs")), 1)
message(sprintf("\n✅ Klaar in %.1f seconden! BWK-profiel weggeschreven naar:\n   %s", duur_tot, f_uit_bwk))
