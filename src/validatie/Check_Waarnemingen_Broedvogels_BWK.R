library(arrow)
library(data.table)
library(terra)
library(here)

# Probeer indien aanwezig de centrale configuratie te laden (zonder dubbele re-run)
setup_pad <- here::here("src", "pipeline", "00_global_setup.R")
if (file.exists(setup_pad) && !exists("PATHS")) {
  source(setup_pad, local = TRUE)
}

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

test_modus    <- FALSE
gebruik_cache <- TRUE   # Gebruik BWK_Matches_Cache_Broedvogels.rds als die al bestaat (scheelt 2 min!)

if (test_modus) broedvogels <- c("Woudaap")

basis_dir   <- here::here()
master_grid <- terra::rast(here::here("data", "input", "Raster_Vlaanderen", "Vlaanderen_MasterGrid_10m.tif"))[[1]]
dir_wn      <- here::here("data", "input", "Waarnemingen_Soorten", "Vlaanderen", "Broedvogels")
pad_pq      <- normalizePath(
  here::here("data", "input", "Raster_Vlaanderen", "BWK_TidyTabel_Smal_Vlaanderen_2025.parquet"),
  winslash = "/",
  mustWork = TRUE
)

out_dir_vl  <- here::here("data", "output", "Vlaanderen")
dir.create(out_dir_vl, recursive = TRUE, showWarnings = FALSE)

f_uit_bwk   <- file.path(out_dir_vl, "BWK_Profiel_Waarnemingen_Broedvogels.csv")
f_cache_pq  <- file.path(out_dir_vl, "BWK_Matches_Cache_Broedvogels.rds")

maak_sleutel <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x <- sub("\\.csv$", "", x)
  x <- sub("^(vl_)?(alle|waarnemingen)_+", "", x)
  gsub("[^a-z0-9]+", "", x)
}

zoek_wn_bestand <- function(soort, lijst_csvs) {
  if (length(lijst_csvs) == 0) return(NA_character_)
  sleutel <- maak_sleutel(soort)
  bases   <- basename(lijst_csvs)
  kernen  <- maak_sleutel(bases)
  
  hits <- which(kernen == sleutel)
  if (length(hits) > 0) {
    vl_hits <- hits[grepl("^vl_alle_", bases[hits], ignore.case = TRUE)]
    return(lijst_csvs[if (length(vl_hits) > 0) vl_hits[1] else hits[1]])
  }
  if (sleutel == "zwartestern") {
    idx <- match("zwartetern", kernen)
    if (!is.na(idx)) return(lijst_csvs[idx])
  }
  hits <- which(grepl(sleutel, kernen, fixed = TRUE))
  if (length(hits) > 0) {
    vl_hits <- hits[grepl("^vl_alle_", bases[hits], ignore.case = TRUE)]
    return(lijst_csvs[if (length(vl_hits) > 0) vl_hits[1] else hits[1]])
  }
  NA_character_
}

start_totaal <- Sys.time()

# STAP 1: Verzamel per soort & unieke cel_id de aantallen én de hoogste broedcode-klasse
message("⏳ Stap 1/3: Waarnemingen omzetten naar unieke cel_id's + broedcode-klassen (bc >= 4, bc 1-3, bc 0)...")
alle_wn_csvs <- list.files(dir_wn, pattern = "\\.csv$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)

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
  
  nms_low <- tolower(trimws(names(dt_wn)))
  kol_x <- names(dt_wn)[nms_low %in% c("x", "x_lambert", "lambert_x", "x_coord", "lon", "longitude")][1]
  kol_y <- names(dt_wn)[nms_low %in% c("y", "y_lambert", "lambert_y", "y_coord", "lat", "latitude")][1]
  if (is.na(kol_x) || is.na(kol_y)) next
  
  dt_wn[, `:=`(
    x_num = as.numeric(gsub(",", ".", as.character(get(kol_x)))),
    y_num = as.numeric(gsub(",", ".", as.character(get(kol_y))))
  )]
  
  if ("overvliege" %in% nms_low) {
    kol_ov <- names(dt_wn)[nms_low == "overvliege"][1]
    dt_wn  <- dt_wn[is.na(get(kol_ov)) | get(kol_ov) == 0]
  }
  dt_wn <- dt_wn[!is.na(x_num) & !is.na(y_num)]
  if (nrow(dt_wn) == 0) next
  
  # Broedcode numeriek inlezen (NA wordt 0)
  if ("broedcode" %in% nms_low) {
    kol_bc <- names(dt_wn)[nms_low == "broedcode"][1]
    bc_val <- suppressWarnings(as.integer(dt_wn[[kol_bc]]))
    bc_val[is.na(bc_val)] <- 0L
  } else {
    bc_val <- rep(0L, nrow(dt_wn))
  }
  dt_wn[, bc := bc_val]
  
  dt_wn[, cel_id := as.numeric(terra::cellFromXY(master_grid, cbind(x_num, y_num)))]
  dt_wn <- dt_wn[!is.na(cel_id)]
  if (nrow(dt_wn) == 0) next
  
  # Per unieke 10x10m cel: bewaar zowel aantallen als de hoogste broedcode-klasse
  dt_c <- dt_wn[, .(
    Soort     = soort,
    n_wn_tot  = .N,
    n_bc4plus = sum(bc >= 4L),
    n_bc1_3   = sum(bc >= 1L & bc <= 3L),
    n_bc0     = sum(bc == 0L),
    max_bc    = max(bc)
  ), by = cel_id]
  
  # Indicator voor UNIEKE cellen (zodat kijkhutten met 100x dezelfde cel niet alles overheersen)
  dt_c[, `:=`(
    cel_bc4plus = as.integer(max_bc >= 4L),
    cel_bc1_3   = as.integer(max_bc >= 1L & max_bc <= 3L),
    cel_bc0     = as.integer(max_bc == 0L)
  )]
  
  lijst_cellen[[length(lijst_cellen) + 1L]] <- dt_c
  meta_soort[[length(meta_soort) + 1L]] <- data.table::data.table(
    Soort               = soort,
    Totaal_Wn_Ruw       = n_ruw,
    Totaal_Wn_Zonder_Ov = nrow(dt_wn),
    Unieke_Cellen_Tot   = nrow(dt_c),
    Cellen_BC4plus      = sum(dt_c$cel_bc4plus),
    Cellen_BC1_3        = sum(dt_c$cel_bc1_3),
    Cellen_BC0          = sum(dt_c$cel_bc0)
  )
}

if (length(lijst_cellen) == 0) stop("❌ Geen enkele waarneming ingelezen.")

dt_alle_cellen <- data.table::rbindlist(lijst_cellen)
dt_meta        <- data.table::rbindlist(meta_soort)
unieke_cellen  <- unique(dt_alle_cellen[, .(cel_id)])

# STAP 2: Laad cache indien aanwezig, anders streaming filteren via Arrow
if (gebruik_cache && file.exists(f_cache_pq)) {
  message("⚡ Stap 2/3: Cache gevonden — BWK-matches direct ingeladen uit RDS (slaat Parquet-scan over)...")
  dt_pq_sub <- readRDS(f_cache_pq)
} else {
  message("⏳ Stap 2/3: BWK-Parquet streaming filteren via Arrow RecordBatchReader...")
  data.table::setkey(unieke_cellen, cel_id)
  
  ds_bwk  <- arrow::open_dataset(pad_pq)
  scanner <- arrow::Scanner$create(ds_bwk, columns = c("cel_id", "CODE", "BWK_FRAC"), batch_size = 2000000L)
  reader  <- scanner$ToRecordBatchReader()
  
  lijst_pq <- list()
  batch_nr <- 0L
  
  repeat {
    batch <- reader$read_next_batch()
    if (is.null(batch)) break
    batch_nr <- batch_nr + 1L
    
    dt_b <- data.table::as.data.table(batch)
    dt_b[, cel_id := as.numeric(cel_id)]
    data.table::setkey(dt_b, cel_id)
    
    dt_hit <- dt_b[unieke_cellen, nomatch = 0L]
    if (nrow(dt_hit) > 0) lijst_pq[[length(lijst_pq) + 1L]] <- dt_hit
    
    if (batch_nr %% 10L == 0L) {
      message(sprintf("   ... batch %d verwerkt (%s matches)",
                      batch_nr, format(sum(vapply(lijst_pq, nrow, integer(1))), big.mark = ".")))
    }
  }
  
  dt_pq_sub <- data.table::rbindlist(lijst_pq)
  rm(lijst_pq, reader, scanner, ds_bwk); gc(verbose = FALSE)
  saveRDS(dt_pq_sub, f_cache_pq)
}

# STAP 3: Aggregeer per soort en Code_Type (BWK_Eenheid vs. Habitattype)
message("⏳ Stap 3/3: Percentages berekenen (op zowel unieke cellen als totaal waarnemingen)...")
dt_pq_sub[, Code_Type := data.table::fifelse(
  grepl("^(gh|rbb|[0-9]{4})", tolower(trimws(CODE))),
  "Habitattype",
  "BWK_Eenheid"
)]

dt_join <- merge(dt_pq_sub, dt_alle_cellen, by = "cel_id", allow.cartesian = TRUE)

dt_sam <- dt_join[, .(
  # Gewogen aandelen op UNIEKE 10x10m cellen (aanbevolen voor habitatkeuze)
  Gew_Cel_Totaal   = round(sum(BWK_FRAC, na.rm = TRUE), 2),
  Gew_Cel_BC4plus  = round(sum(BWK_FRAC * cel_bc4plus, na.rm = TRUE), 2),
  Gew_Cel_BC1_3    = round(sum(BWK_FRAC * cel_bc1_3, na.rm = TRUE), 2),
  Gew_Cel_BC0      = round(sum(BWK_FRAC * cel_bc0, na.rm = TRUE), 2),
  # Gewogen aandelen op ALLE waarnemingen (ter vergelijking)
  Gew_Wn_Totaal    = round(sum(BWK_FRAC * n_wn_tot, na.rm = TRUE), 2),
  Aantal_Cellen    = .N,
  Gem_Fractie_Cel  = round(mean(BWK_FRAC, na.rm = TRUE), 3)
), by = .(Soort, Code_Type, Code = CODE)]

dt_sam <- merge(dt_sam, dt_meta, by = "Soort")

dt_sam[, `:=`(
  Pct_Cel_Totaal  = if (sum(Gew_Cel_Totaal) > 0)  round(100 * Gew_Cel_Totaal / sum(Gew_Cel_Totaal), 2) else 0,
  Pct_Cel_BC4plus = if (sum(Gew_Cel_BC4plus) > 0) round(100 * Gew_Cel_BC4plus / sum(Gew_Cel_BC4plus), 2) else NA_real_,
  Pct_Cel_BC1_3   = if (sum(Gew_Cel_BC1_3) > 0)   round(100 * Gew_Cel_BC1_3 / sum(Gew_Cel_BC1_3), 2) else NA_real_,
  Pct_Cel_BC0     = if (sum(Gew_Cel_BC0) > 0)     round(100 * Gew_Cel_BC0 / sum(Gew_Cel_BC0), 2) else NA_real_,
  Pct_Wn_Totaal   = if (sum(Gew_Wn_Totaal) > 0)   round(100 * Gew_Wn_Totaal / sum(Gew_Wn_Totaal), 2) else 0
), by = .(Soort, Code_Type)]

data.table::setorder(dt_sam, Soort, Code_Type, -Pct_Cel_BC4plus, -Pct_Cel_Totaal)
dt_sam[, `:=`(
  Rang           = seq_len(.N),
  Cum_Pct_Totaal = round(cumsum(Pct_Cel_Totaal), 2)
), by = .(Soort, Code_Type)]

data.table::setcolorder(dt_sam, c(
  "Soort", "Code_Type", "Rang", "Code",
  "Pct_Cel_BC4plus", "Pct_Cel_BC1_3", "Pct_Cel_BC0", "Pct_Cel_Totaal", "Cum_Pct_Totaal", "Pct_Wn_Totaal",
  "Aantal_Cellen", "Gem_Fractie_Cel",
  "Cellen_BC4plus", "Cellen_BC1_3", "Cellen_BC0", "Unieke_Cellen_Tot", "Totaal_Wn_Zonder_Ov", "Totaal_Wn_Ruw"
))

tabel_bwk_wn <- dt_sam[Pct_Cel_Totaal >= 0.5 | Pct_Cel_BC4plus >= 0.5 | Rang <= 20]
if (file.exists(f_uit_bwk)) file.remove(f_uit_bwk)
data.table::fwrite(tabel_bwk_wn, f_uit_bwk, sep = ";", dec = ",")

duur_tot <- round(as.numeric(difftime(Sys.time(), start_totaal, units = "secs")), 1)
message(sprintf("\n✅ Klaar in %.1f seconden! BWK-profiel weggeschreven naar:\n   %s", duur_tot, f_uit_bwk))
