### BGC-Argo NITRATE & pH Corrections DMQC Pipeline (CYCLE 1 COMPARISON TEST)
### Isolated Target: Float 4903622, Cycle 1
### Compares three (gain, offset, drift) parameter sets on the exact same Cycle 1 data

# =========================================================================
# 1. ENVIRONMENT CLEANUP & PACKAGE INITIALIZATION
# =========================================================================

cat("\014")
rm(list = ls())

required_pkgs <- c("dplyr", "ggplot2", "lubridate", "gridExtra", "tidyverse", 
                   "ggeffects", "mapdata", "suncalc", "ncdf4", "oce", "terra", 
                   "sf", "stars", "gstat", "rnaturalearth", "rnaturalearthdata", 
                   "viridis", "knitr", "patchwork", "stringr", "interp")

for (pkg in required_pkgs) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}

options(timeout = 600)
options(HTTPUserAgent = "Mozilla/5.0 (Windows NT 10.0; Win64; x64)")

# Helper function to convert numeric and character representation of fill values to NaN
convert_fill_to_nan <- function(df, fill_vals = c("-99999", "-99999.0", "99999", "99999.0", "-9999")) {
  df %>%
    mutate(
      across(where(is.numeric), ~ ifelse(. %in% as.numeric(fill_vals), NaN, .)),
      across(where(is.character), ~ {
        trimmed <- str_trim(.)
        ifelse(trimmed %in% fill_vals | trimmed %in% c("NA", "NaN"), NA_character_, .)
      })
    )
}

clean_corrupt_file <- function(filepath) {
  if (file.exists(filepath)) {
    if (file.info(filepath)$size == 0) {
      unlink(filepath)
      return(TRUE)
    }
  }
  return(FALSE)
}

download_if_missing <- function(local_path, primary_url, fallback_url = NULL) {
  if (clean_corrupt_file(local_path) || !file.exists(local_path)) {
    try(download.file(primary_url, local_path, quiet = TRUE, mode = "wb", method = "libcurl", cacheOK = TRUE), silent = TRUE)
    clean_corrupt_file(local_path)
  }
  if (!file.exists(local_path) && !is.null(fallback_url)) {
    try(download.file(fallback_url, local_path, quiet = TRUE, mode = "wb", method = "libcurl", cacheOK = TRUE), silent = TRUE)
    clean_corrupt_file(local_path)
  }
  return(file.exists(local_path))
}

# =========================================================================
# 2. CONFIGURATION & DIRECTORY MANAGEMENT
# =========================================================================

dir_main_root <- "C:/Users/Jennifer.McWhorter/Documents/GitHub/DMQC_NITRATE_PH"

dir_functions    <- file.path(dir_main_root, "Functions")
dir_output       <- file.path(dir_main_root, "Output")
dir_plot_base    <- file.path(dir_main_root, "Plots")
dir_script       <- file.path(dir_main_root, "Script")
dir_tables       <- file.path(dir_main_root, "Tables")
dir_profs        <- file.path(dir_main_root, "Tables/profs")

dir_data_root    <- file.path(dir_main_root, "Data")
combo_output_dir <- file.path(dir_output, "COMBO_NITRATE_PH_DMODE_TEST")

for (d in c(dir_functions, dir_output, dir_plot_base, dir_script, dir_tables, dir_profs, dir_data_root, combo_output_dir)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

func.sources <- list.files(dir_functions, pattern = "\\.R$", full.names = TRUE)
for (f in func.sources) {
  source(f)
}

# --- ISOLATION TARGETS ---
target_float_id <- 4903622
target_cycles   <- c(1)

# --- IN-MEMORY DICTIONARY MAPPING FOR LAUNCH DATES ---
launch_date_dict <- tibble::tribble(
  ~float_ids, ~launch_date_str,
  4903622,    "2021-10-04 23:36:00"
)

# --- THREE SAMPLE CALIBRATION CASES APPLIED TO CYCLE 1 ---
test_cases <- tibble::tribble(
  ~case_id, ~case_label,                        ~gain, ~offset, ~drift,
  "Case1",  "Case 1: Gain=1.00, Offset=-1, Drift=0", 1.00,  -1.0,    0.0,
  "Case2",  "Case 2: Gain=0.95, Offset=-1, Drift=0", 0.95,  -1.0,    0.0,
  "Case3",  "Case 3: Gain=1.05, Offset=-1, Drift=0", 1.05,  -1.0,    0.0
)

# --- LOAD BOTTLE VALIDATION DATA ---
path_bottle_val <- file.path(dir_data_root, "Bottle_vali/Master_Vali_24_July_2025.csv")

if (file.exists(path_bottle_val)) {
  Bottle_Vali <- read.csv(path_bottle_val, stringsAsFactors = FALSE) %>%
    convert_fill_to_nan() %>%
    mutate(
      Float_num    = as.numeric(Float_num),
      CYCLE_NUMBER = as.numeric(CYCLE_NUMBER),
      PRES         = as.numeric(PRES),
      NITRATE_Vali = as.numeric(NITRATE_Vali),
      PH_Vali      = as.numeric(PH_IN_SITU_TOTAL_Vali)
    )
  message("Successfully ingested bottle validation file -> ", path_bottle_val)
} else {
  warning("Bottle validation file not found at path: ", path_bottle_val)
  Bottle_Vali <- data.frame(
    Float_num = numeric(0), CYCLE_NUMBER = numeric(0), 
    PRES = numeric(0), NITRATE_Vali = numeric(0), PH_Vali = numeric(0)
  )
}

float_ids <- c(target_float_id)
today_str <- format(Sys.Date(), "%Y-%m-%d")

url_argo_index <- "ftp://ftp.ifremer.fr/ifremer/argo/argo_bio-profile_index.txt"

mode_levels      <- c("R-mode", "A-mode", "D-mode", "Bottle")
color_mapping    <- c("R-mode" = "#E31A1C", "A-mode" = "#8C510A", "D-mode" = "#33A02C", "Bottle" = "#000000")
linetype_mapping <- c("R-mode" = "dotted",  "A-mode" = "dashed",  "D-mode" = "solid",   "Bottle" = "blank")
linewidth_map    <- c("R-mode" = 0.8,       "A-mode" = 1.2,       "D-mode" = 0.9,       "Bottle" = 0)
shape_mapping    <- c("R-mode" = NA,        "A-mode" = NA,        "D-mode" = NA,        "Bottle" = 16)

# =========================================================================
# 3. GLOBAL DATA INGESTION & PREPARATION
# =========================================================================

index_file_path <- file.path(dir_tables, 'index.txt')
download_if_missing(index_file_path, url_argo_index)

index      <- read.table(index_file_path, skip = 9, sep = ",", stringsAsFactors = FALSE)
files      <- as.character(index[, 1])
ident      <- strsplit(files, "/")
ident      <- matrix(unlist(ident), ncol = 4, byrow = TRUE)
dac        <- ident[, 1]
wod        <- as.character(ident[, 2])
prof_id    <- ident[, 4]
time_index <- index[, 2]

# =========================================================================
# 4. EXECUTION FOR FLOAT 4903622, CYCLE 1
# =========================================================================

for (woko in float_ids) {
  
  float_id   <- as.numeric(woko)
  active_wmo <- as.character(woko)
  
  dir_date_base   <- file.path(dir_plot_base, paste0(today_str, "_TEST_CYCLE_1"))
  dir_float_plots <- file.path(dir_date_base, active_wmo)
  
  dir_nitrate_plots <- file.path(dir_float_plots, "NITRATE")
  dir_ph_plots      <- file.path(dir_float_plots, "PH")
  
  for (p_dir in c(dir_nitrate_plots, dir_ph_plots)) {
    if (!dir.exists(p_dir)) dir.create(p_dir, recursive = TRUE)
  }
  
  cat("\n==========================================\n")
  cat(sprintf("  STARTING CYCLE 1 COMPARISON FOR FLOAT: %s\n", active_wmo))
  cat("==========================================\n\n")
  
  float_data <- NULL
  crit <- which(wod == active_wmo)
  
  if (length(crit) == 0) {
    warning(paste("No matching index records found on GDAC for WMO:", active_wmo))
    next
  }
  
  # --- STEP 1: DOWNLOAD & EXTRACT CYCLE 1 PROFILE ---
  for (kiwi in crit) {
    if (substr(prof_id[kiwi], 14, 14) == "D") next 
    if (is.na(time_index[kiwi])) next 
    
    www <- substr(prof_id[kiwi], 3, 13)
    cyc_num_check <- as.numeric(str_remove(substr(www, 9, 11), "^0+"))
    if (is.na(cyc_num_check) || !(cyc_num_check %in% target_cycles)) next
    
    profile_bio <- NULL
    profile_physic <- NULL
    
    meta_path <- file.path(dir_profs, paste0(woko, "_meta.nc"))
    meta_url  <- paste0('ftp://ftp.ifremer.fr/ifremer/argo/dac/', dac[kiwi], '/', woko, '/', woko, '_meta.nc')
    download_if_missing(meta_path, meta_url)
    
    bd_file <- file.path(dir_profs, paste0("BD", www, ".nc"))
    br_file <- file.path(dir_profs, paste0("BR", www, ".nc"))
    d_file  <- file.path(dir_profs, paste0("D", www, ".nc"))
    r_file  <- file.path(dir_profs, paste0("R", www, ".nc"))
    
    if (!file.exists(bd_file) && !file.exists(br_file)) {
      primary_bio_url  <- paste0("ftp://ftp.ifremer.fr/ifremer/argo/dac/", files[kiwi])
      fallback_bio_url <- paste0("ftp://ftp.ifremer.fr/ifremer/argo/dac/", dac[kiwi], "/", wod[kiwi], "/profiles/", prof_id[kiwi])
      download_if_missing(file.path(dir_profs, prof_id[kiwi]), primary_bio_url, fallback_bio_url)
    }
    if (!file.exists(bd_file) && !file.exists(br_file)) next
    
    if (!file.exists(d_file) && !file.exists(r_file)) {
      primary_d_url  <- paste0("ftp://ftp.ifremer.fr/ifremer/argo/dac/", dac[kiwi], "/", wod[kiwi], "/profiles/D", www, ".nc")
      fallback_d_url <- paste0("ftp://ftp.ifremer.fr/ifremer/argo/dac/", dac[kiwi], "/", wod[kiwi], "/D", www, ".nc")
      download_if_missing(d_file, primary_d_url, fallback_d_url)
    }
    if (!file.exists(d_file) && !file.exists(r_file)) {
      primary_r_url  <- paste0("ftp://ftp.ifremer.fr/ifremer/argo/dac/", dac[kiwi], "/", wod[kiwi], "/profiles/R", www, ".nc")
      fallback_r_url <- paste0("ftp://ftp.ifremer.fr/ifremer/argo/dac/", dac[kiwi], "/", wod[kiwi], "/R", www, ".nc")
      download_if_missing(r_file, primary_r_url, fallback_r_url)
    }
    if (!file.exists(d_file) && !file.exists(r_file)) next
    
    active_bio_file <- if (file.exists(bd_file)) bd_file else br_file
    active_phy_file <- if (file.exists(d_file)) d_file else r_file
    
    profile_bio    <- tryCatch(nc_open(active_bio_file, readunlim = FALSE, write = FALSE), error = function(e) NULL)
    profile_physic <- tryCatch(nc_open(active_phy_file, readunlim = FALSE, write = FALSE), error = function(e) NULL)
    
    if (is.null(profile_bio) || is.null(profile_physic)) {
      if (!is.null(profile_bio)) nc_close(profile_bio)
      if (!is.null(profile_physic)) nc_close(profile_physic)
      next
    }
    
    lat_val <- ncvar_get(profile_physic, "LATITUDE")[1]
    lon_val <- ncvar_get(profile_physic, "LONGITUDE")[1]
    if (is.na(lat_val) || is.na(lon_val)) {
      nc_close(profile_bio); nc_close(profile_physic); next
    }
    
    jd <- ncvar_get(profile_physic, "JULD")[1]
    origin <- as.POSIXct("1950-01-01 00:00:00", tz = "UTC") 
    time_val <- origin + jd * 3600 * 24
    if (is.na(time_val)) {
      nc_close(profile_bio); nc_close(profile_physic); next
    }
    
    pres <- as.vector(ncvar_get(profile_physic, "PRES"))
    pres_qc_raw <- ncvar_get(profile_physic, "PRES_QC")
    pres_qc_str <- if (is.matrix(pres_qc_raw)) apply(pres_qc_raw, 2, function(x) paste(x, collapse = "")) else paste(pres_qc_raw, collapse = "")
    pres_qc <- as.numeric(unlist(strsplit(pres_qc_str[1], "")))[1:length(pres)]
    
    temp <- rep(NaN, length(pres)); sal <- rep(NaN, length(pres))
    if ("TEMP" %in% names(profile_physic$var)) temp <- as.vector(ncvar_get(profile_physic, "TEMP"))
    if ("PSAL" %in% names(profile_physic$var)) sal  <- as.vector(ncvar_get(profile_physic, "PSAL"))
    
    nitrate <- rep(NaN, length(pres)); nitrate_adj <- rep(NaN, length(pres))
    ph      <- rep(NaN, length(pres)); ph_adj      <- rep(NaN, length(pres))
    
    if ("NITRATE" %in% names(profile_bio$var)) nitrate <- as.vector(ncvar_get(profile_bio, "NITRATE"))
    if ("NITRATE_ADJUSTED" %in% names(profile_bio$var)) nitrate_adj <- as.vector(ncvar_get(profile_bio, "NITRATE_ADJUSTED"))
    if ("PH_IN_SITU_TOTAL" %in% names(profile_bio$var)) ph <- as.vector(ncvar_get(profile_bio, "PH_IN_SITU_TOTAL"))
    if ("PH_IN_SITU_TOTAL_ADJUSTED" %in% names(profile_bio$var)) ph_adj <- as.vector(ncvar_get(profile_bio, "PH_IN_SITU_TOTAL_ADJUSTED"))
    
    data_sub <- data.frame(
      PRES = as.numeric(pres), PRES_QC = pres_qc,
      TEMP = as.numeric(temp), PSAL = as.numeric(sal),
      NITRATE = as.numeric(nitrate), NITRATE_ADJUSTED = as.numeric(nitrate_adj),
      PH_IN_SITU_TOTAL = as.numeric(ph), PH_IN_SITU_TOTAL_ADJUSTED = as.numeric(ph_adj),
      stringsAsFactors = FALSE
    ) %>%
      convert_fill_to_nan() %>%
      filter(!is.na(PRES)) %>%
      arrange(PRES)
    
    if (nrow(data_sub) > 0) {
      data_sub$TIME <- time_val
      data_sub$LONGITUDE <- lon_val
      data_sub$LATITUDE  <- lat_val
      data_sub$CYCLE_NUMBER <- cyc_num_check
      data_sub$float_num <- substr(www, 1, 7)
      
      float_data <- rbind(float_data, data_sub)
    }
    
    nc_close(profile_bio)
    nc_close(profile_physic)
  }
  
  if (is.null(float_data) || nrow(float_data) == 0) {
    warning(paste("Skipping WMO", active_wmo, "- No valid profiles collected for Cycle 1."))
    next
  }
  
  # --- STEP 2: APPLY ALL THREE TEST CASES TO CYCLE 1 ---
  df_base <- float_data %>%
    filter(CYCLE_NUMBER == 1) %>%
    mutate(
      float_ids           = as.numeric(float_num),
      CYCLE_NUMBER        = as.numeric(CYCLE_NUMBER),
      DATE_TIME           = TIME,
      pres_missing_or_bad = is.na(PRES) | PRES_QC %in% c("4", "9", 4, 9)
    ) %>%
    left_join(launch_date_dict, by = "float_ids") %>%
    mutate(
      launch_date = lubridate::ymd_hms(launch_date_str, tz = "UTC"),
      DELTA_YEARS = as.numeric(difftime(DATE_TIME, launch_date, units = "days")) / 365.25
    ) %>%
    convert_fill_to_nan()
  
  df_comparison <- df_base %>%
    select(
      FLOAT_NUM = float_ids, CYCLE_NUMBER, DELTA_YEARS, PRES, TEMP, PSAL,
      NITRATE_RAW = NITRATE, NITRATE_A_MODE = NITRATE_ADJUSTED,
      PH_RAW = PH_IN_SITU_TOTAL, PH_A_MODE = PH_IN_SITU_TOTAL_ADJUSTED
    )
  
  # Bottle samples
  df_nit_bottle_master <- Bottle_Vali %>%
    filter(Float_num == float_id & !is.na(NITRATE_Vali) & !is.na(PRES)) %>%
    select(PRES, Nitrate = NITRATE_Vali) %>%
    mutate(Mode = factor("Bottle", levels = mode_levels))
  
  df_ph_bottle_master <- Bottle_Vali %>%
    filter(Float_num == float_id & !is.na(PH_Vali) & !is.na(PRES)) %>%
    select(PRES, pH = PH_Vali) %>%
    mutate(Mode = factor("Bottle", levels = mode_levels))
  
  cyc_lat      <- df_base$LATITUDE[1]
  cyc_lon      <- df_base$LONGITUDE[1]
  cyc_date_str <- format(df_base$DATE_TIME[1], "%Y-%m-%d")
  
  for (i in seq_len(nrow(test_cases))) {
    c_id    <- test_cases$case_id[i]
    c_label <- test_cases$case_label[i]
    g_val   <- test_cases$gain[i]
    o_val   <- test_cases$offset[i]
    d_val   <- test_cases$drift[i]
    
    # Formula: X_FINAL = (GAIN * X_RAW) + OFFSET + (DRIFT * DELTA_YEARS)
    nit_final <- ifelse(
      !is.na(df_base$NITRATE) & !df_base$pres_missing_or_bad,
      (g_val * df_base$NITRATE) + o_val + (d_val * df_base$DELTA_YEARS),
      NaN
    )
    ph_final <- ifelse(
      !is.na(df_base$PH_IN_SITU_TOTAL) & !df_base$pres_missing_or_bad,
      (g_val * df_base$PH_IN_SITU_TOTAL) + o_val + (d_val * df_base$DELTA_YEARS),
      NaN
    )
    
    df_comparison[[paste0("NITRATE_", c_id)]] <- nit_final
    df_comparison[[paste0("PH_", c_id)]]      <- ph_final
    
    # --- RENDER NITRATE PROFILE FOR THIS CASE ---
    df_nit_plot <- df_base %>%
      mutate(NITRATE_FINAL = nit_final) %>%
      select(PRES, NITRATE, NITRATE_ADJUSTED, NITRATE_FINAL) %>%
      pivot_longer(
        cols      = c("NITRATE", "NITRATE_ADJUSTED", "NITRATE_FINAL"),
        names_to  = "Mode_Raw",
        values_to = "Nitrate"
      ) %>%
      mutate(
        Mode_Name = case_when(
          Mode_Raw == "NITRATE"          ~ "R-mode",
          Mode_Raw == "NITRATE_ADJUSTED" ~ "A-mode",
          Mode_Raw == "NITRATE_FINAL"    ~ "D-mode"
        ),
        Mode = factor(Mode_Name, levels = mode_levels)
      ) %>%
      filter(!is.na(Nitrate) & !is.na(PRES))
    
    if (nrow(df_nit_bottle_master) > 0) {
      df_nit_plot <- bind_rows(df_nit_plot, df_nit_bottle_master)
    }
    df_nit_plot <- df_nit_plot %>%
      arrange(factor(Mode, levels = c("D-mode", "A-mode", "R-mode", "Bottle")), PRES)
    
    if (nrow(df_nit_plot) > 0) {
      p_nit <- ggplot() +
        geom_path(
          data = filter(df_nit_plot, Mode != "Bottle"),
          aes(x = Nitrate, y = PRES, color = Mode, linetype = Mode, linewidth = Mode),
          alpha = 0.95
        ) +
        geom_point(
          data = filter(df_nit_plot, Mode == "Bottle"),
          aes(x = Nitrate, y = PRES, color = Mode, shape = Mode),
          size = 2.5, alpha = 0.95
        ) +
        scale_color_manual(values = color_mapping, limits = mode_levels, drop = FALSE) +
        scale_linetype_manual(values = linetype_mapping, limits = mode_levels, drop = FALSE) +
        scale_linewidth_manual(values = linewidth_map, limits = mode_levels, drop = FALSE) +
        scale_shape_manual(values = shape_mapping, limits = mode_levels, drop = FALSE) +
        scale_y_reverse(limits = c(max(c(df_nit_plot$PRES, 2000), na.rm = TRUE), 0)) +
        scale_x_continuous(position = "top") +
        labs(
          title    = paste0("Float ", float_id, " Cycle 1 Nitrate - ", c_label),
          subtitle = paste0("Lat: ", round(cyc_lat, 2), "°, Lon: ", round(cyc_lon, 2), "° | Date: ", cyc_date_str, " | dt=", round(df_base$DELTA_YEARS[1], 4), " yr"),
          caption  = paste0("Plot generated on: ", today_str),
          x        = expression(Nitrate ~ (mu * "mol/kg")),
          y        = "Pressure (dbar)",
          color    = "Data Source"
        ) +
        theme_bw(base_size = 13) +
        theme(
          aspect.ratio      = 1,
          legend.position   = "right",
          legend.title      = element_text(face = "bold", size = 11),
          legend.text       = element_text(size = 10),
          legend.key.width  = unit(1.4, "cm"),
          legend.key.height = unit(0.5, "cm")
        ) +
        guides(
          color = guide_legend(
            override.aes = list(
              shape     = shape_mapping[mode_levels],
              linetype  = linetype_mapping[mode_levels],
              linewidth = linewidth_map[mode_levels],
              size      = ifelse(mode_levels == "Bottle", 2.5, NA)
            )
          ),
          linetype  = "none",
          shape     = "none",
          linewidth = "none"
        )
      
      ggsave(
        file.path(dir_nitrate_plots, sprintf("Float_%d_Cycle_001_Nitrate_%s.png", float_id, c_id)),
        plot = p_nit, width = 9.5, height = 7, dpi = 300
      )
    }
    
    # --- RENDER pH PROFILE FOR THIS CASE ---
    df_ph_plot <- df_base %>%
      mutate(PH_FINAL = ph_final) %>%
      select(PRES, PH_IN_SITU_TOTAL, PH_IN_SITU_TOTAL_ADJUSTED, PH_FINAL) %>%
      pivot_longer(
        cols      = c("PH_IN_SITU_TOTAL", "PH_IN_SITU_TOTAL_ADJUSTED", "PH_FINAL"),
        names_to  = "Mode_Raw",
        values_to = "pH"
      ) %>%
      mutate(
        Mode_Name = case_when(
          Mode_Raw == "PH_IN_SITU_TOTAL"          ~ "R-mode",
          Mode_Raw == "PH_IN_SITU_TOTAL_ADJUSTED" ~ "A-mode",
          Mode_Raw == "PH_FINAL"                  ~ "D-mode"
        ),
        Mode = factor(Mode_Name, levels = mode_levels)
      ) %>%
      filter(!is.na(pH) & !is.na(PRES))
    
    if (nrow(df_ph_bottle_master) > 0) {
      df_ph_plot <- bind_rows(df_ph_plot, df_ph_bottle_master)
    }
    df_ph_plot <- df_ph_plot %>%
      arrange(factor(Mode, levels = c("D-mode", "A-mode", "R-mode", "Bottle")), PRES)
    
    if (nrow(df_ph_plot) > 0) {
      p_ph <- ggplot() +
        geom_path(
          data = filter(df_ph_plot, Mode != "Bottle"),
          aes(x = pH, y = PRES, color = Mode, linetype = Mode, linewidth = Mode),
          alpha = 0.95
        ) +
        geom_point(
          data = filter(df_ph_plot, Mode == "Bottle"),
          aes(x = pH, y = PRES, color = Mode, shape = Mode),
          size = 2.5, alpha = 0.95
        ) +
        scale_color_manual(values = color_mapping, limits = mode_levels, drop = FALSE) +
        scale_linetype_manual(values = linetype_mapping, limits = mode_levels, drop = FALSE) +
        scale_linewidth_manual(values = linewidth_map, limits = mode_levels, drop = FALSE) +
        scale_shape_manual(values = shape_mapping, limits = mode_levels, drop = FALSE) +
        scale_y_reverse(limits = c(max(c(df_ph_plot$PRES, 2000), na.rm = TRUE), 0)) +
        scale_x_continuous(position = "top") +
        labs(
          title    = paste0("Float ", float_id, " Cycle 1 pH - ", c_label),
          subtitle = paste0("Lat: ", round(cyc_lat, 2), "°, Lon: ", round(cyc_lon, 2), "° | Date: ", cyc_date_str, " | dt=", round(df_base$DELTA_YEARS[1], 4), " yr"),
          caption  = paste0("Plot generated on: ", today_str),
          x        = "pH (In-Situ Total Scale)",
          y        = "Pressure (dbar)",
          color    = "Data Source"
        ) +
        theme_bw(base_size = 13) +
        theme(
          aspect.ratio      = 1,
          legend.position   = "right",
          legend.title      = element_text(face = "bold", size = 11),
          legend.text       = element_text(size = 10),
          legend.key.width  = unit(1.4, "cm"),
          legend.key.height = unit(0.5, "cm")
        ) +
        guides(
          color = guide_legend(
            override.aes = list(
              shape     = shape_mapping[mode_levels],
              linetype  = linetype_mapping[mode_levels],
              linewidth = linewidth_map[mode_levels],
              size      = ifelse(mode_levels == "Bottle", 2.5, NA)
            )
          ),
          linetype  = "none",
          shape     = "none",
          linewidth = "none"
        )
      
      ggsave(
        file.path(dir_ph_plots, sprintf("Float_%d_Cycle_001_pH_%s.png", float_id, c_id)),
        plot = p_ph, width = 9.5, height = 7, dpi = 300
      )
    }
  }
  
  # --- STEP 3: PRINT SIDE-BY-SIDE CONSOLE COMPARISON & EXPORT CSV ---
  nit_preview <- df_comparison %>%
    filter(!is.na(NITRATE_RAW)) %>%
    select(PRES, NITRATE_RAW, NITRATE_Case1, NITRATE_Case2, NITRATE_Case3) %>%
    head(10)
  
  ph_preview <- df_comparison %>%
    filter(!is.na(PH_RAW)) %>%
    select(PRES, PH_RAW, PH_Case1, PH_Case2, PH_Case3) %>%
    head(10)
  
  cat("\n==============================================================================\n")
  cat("  CYCLE 1 NITRATE SIDE-BY-SIDE COMPARISON (TOP 10 VALID LEVELS)\n")
  cat("  Case1: (1.00 * RAW) - 1 | Case2: (0.95 * RAW) - 1 | Case3: (1.05 * RAW) - 1\n")
  cat("==============================================================================\n")
  print(knitr::kable(nit_preview, digits = 4, format = "simple"))
  
  cat("\n==============================================================================\n")
  cat("  CYCLE 1 pH SIDE-BY-SIDE COMPARISON (TOP 10 VALID LEVELS)\n")
  cat("  Case1: (1.00 * RAW) - 1 | Case2: (0.95 * RAW) - 1 | Case3: (1.05 * RAW) - 1\n")
  cat("==============================================================================\n")
  print(knitr::kable(ph_preview, digits = 4, format = "simple"))
  cat("==============================================================================\n\n")
  
  combo_output_path <- file.path(combo_output_dir, sprintf("NITRATE_PH_%d_CYCLE_1_COMPARISON.csv", float_id))
  write.csv(df_comparison, combo_output_path, row.names = FALSE, na = "NaN")
  message(sprintf("Successfully exported Cycle 1 comparison CSV -> %s", combo_output_path))
}