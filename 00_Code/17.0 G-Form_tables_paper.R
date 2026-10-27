# 17.0 G-Formula multicontaminante — tabla de riesgo acumulado para el manuscrito ----
#
# Uso (desde la raíz del proyecto):
#   Rscript "00_Code/17.0 G-Form_tables_paper.R"
#
# Entrada:
#   02_Output/G-Form-Multi/Summary_results/{pm25,no2,o3}_pct20_point_estimates.xlsx
#   hojas curvas_riesgo_acumulado_glob y mapa_calor_rd_semana_interve
# Salidas:
#   02_Output/G-Form-Multi/Summary_results/Table_cumulative_risk_paper.xlsx
#   02_Output/G-Form-Multi/Summary_results/Table_risk_difference_paper.xlsx
#
# Riesgo acumulado: filas 28-36; columnas Natural Course y Reduced by 20%
# por contaminante. Valores × 100, tres decimales.
# Diferencia de riesgo: un Excel con una hoja por contaminante. Filas = semana
# de intervención 1-44; columnas = semana de seguimiento 28-36.
# Valores en puntos porcentuales (× 100), cuatro decimales, con la escala
# divergente de la figura (rojo < 0, blanco = 0, púrpura > 0).

source("00_Code/0.1 Settings.R")

install_load <- function(packages) {
  for (pkg in packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    suppressPackageStartupMessages(
      library(pkg, character.only = TRUE)
    )
  }
}

install_load(c("readxl", "dplyr", "openxlsx"))

## ===== Configuración =====
data_out_g <- "02_Output/G-Form-Multi"
dir_summary <- file.path(data_out_g, "Summary_results")
path_output <- file.path(dir_summary, "Table_cumulative_risk_paper.xlsx")
path_output_rd <- file.path(dir_summary, "Table_risk_difference_paper.xlsx")
sheet_cumulative <- "curvas_riesgo_acumulado_glob"
sheet_heatmap <- "mapa_calor_rd_semana_interve"
follow_up_weeks <- 28:36
intervention_weeks <- 1:44
risk_scale <- 100
risk_digits <- 3L
rd_digits <- 4L
heatmap_low <- "#B2182B"
heatmap_mid <- "#FFFFFF"
heatmap_high <- "#542788"
heatmap_rd_limits <- c(
  pm25 = 0.025,
  no2 = 0.020,
  o3 = 0.045
)

pollutant_specs <- list(
  list(stub = "pm25_pct20", label = "PM2.5", key = "pm25"),
  list(stub = "no2_pct20", label = "NO2", key = "no2"),
  list(stub = "o3_pct20", label = "O3", key = "o3")
)

scenario_labels <- c("Natural Course", "Reduced by 20%")

## ===== Lectura =====
read_cumulative_curves <- function(stub) {
  path <- file.path(dir_summary, paste0(stub, "_point_estimates.xlsx"))
  if (!file.exists(path)) {
    stop("No se encontró ", path)
  }

  curves <- readxl::read_excel(path, sheet = sheet_cumulative)
  required <- c(
    "follow_up_week",
    "cumulative_risk_observed",
    "cumulative_risk_intervention"
  )
  missing <- setdiff(required, names(curves))
  if (length(missing)) {
    stop(
      "La hoja ", sheet_cumulative, " de ", basename(path),
      " no tiene: ", paste(missing, collapse = ", ")
    )
  }

  curves <- curves |>
    dplyr::filter(.data$follow_up_week %in% follow_up_weeks) |>
    dplyr::arrange(.data$follow_up_week)

  weeks_found <- curves$follow_up_week
  if (!identical(as.integer(weeks_found), as.integer(follow_up_weeks))) {
    stop(
      "Semanas inesperadas en ", basename(path), ": ",
      paste(weeks_found, collapse = ", ")
    )
  }

  curves
}

format_cumulative_percent <- function(x) {
  scaled <- x * risk_scale
  if (any(!is.finite(scaled))) {
    stop("Riesgo acumulado no finito.")
  }
  formatted <- formatC(scaled, format = "f", digits = risk_digits, decimal.mark = ".")
  formatted[formatted == "-0.000"] <- "0.000"
  formatted
}

build_paper_table <- function() {
  curves_by_pollutant <- lapply(pollutant_specs, function(spec) {
    read_cumulative_curves(spec$stub)
  })

  table_df <- data.frame(
    Week = follow_up_weeks,
    stringsAsFactors = FALSE
  )

  for (i in seq_along(pollutant_specs)) {
    curves <- curves_by_pollutant[[i]]
    label <- pollutant_specs[[i]]$label
    table_df[[paste0(label, " — Natural Course")]] <-
      format_cumulative_percent(curves$cumulative_risk_observed)
    table_df[[paste0(label, " — Reduced by 20%")]] <-
      format_cumulative_percent(curves$cumulative_risk_intervention)
  }

  table_df
}

## ===== Escritura =====
write_paper_workbook <- function(table_df, path_output) {
  n_pollutants <- length(pollutant_specs)
  n_cols <- 1L + 2L * n_pollutants
  header_rows <- 2L
  data_start <- header_rows + 1L
  data_end <- header_rows + nrow(table_df)
  note_row <- data_end + 2L

  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, "Table", gridLines = FALSE)

  pollutant_style <- openxlsx::createStyle(
    textDecoration = "bold",
    halign = "center",
    valign = "center",
    border = "TopBottomLeftRight",
    fgFill = "#D9D9D9",
    wrapText = TRUE
  )
  scenario_style <- openxlsx::createStyle(
    textDecoration = "bold",
    halign = "center",
    valign = "center",
    border = "TopBottomLeftRight",
    wrapText = TRUE
  )
  week_header_style <- openxlsx::createStyle(
    textDecoration = "bold",
    halign = "center",
    valign = "center",
    border = "TopBottomLeftRight",
    fgFill = "#D9D9D9"
  )
  week_style <- openxlsx::createStyle(
    halign = "center",
    valign = "center",
    border = "TopBottomLeftRight"
  )
  value_style <- openxlsx::createStyle(
    halign = "center",
    valign = "center",
    border = "TopBottomLeftRight",
    numFmt = "0.000"
  )
  note_style <- openxlsx::createStyle(
    halign = "left",
    valign = "center",
    textDecoration = "italic",
    fontSize = 9
  )

  openxlsx::writeData(
    wb, "Table", "Week",
    startRow = 1, startCol = 1, colNames = FALSE
  )
  openxlsx::mergeCells(wb, "Table", cols = 1, rows = 1:2)

  for (i in seq_along(pollutant_specs)) {
    col <- 2L + 2L * (i - 1L)
    openxlsx::writeData(
      wb, "Table",
      paste0(pollutant_specs[[i]]$label, " (%)"),
      startRow = 1, startCol = col, colNames = FALSE
    )
    openxlsx::mergeCells(wb, "Table", cols = col:(col + 1L), rows = 1)
    openxlsx::writeData(
      wb, "Table",
      matrix(scenario_labels, nrow = 1),
      startRow = 2, startCol = col, colNames = FALSE
    )
  }

  openxlsx::writeData(
    wb, "Table", table_df$Week,
    startRow = data_start, startCol = 1, colNames = FALSE
  )
  openxlsx::writeData(
    wb, "Table",
    table_df[, -1, drop = FALSE],
    startRow = data_start, startCol = 2, colNames = FALSE
  )

  openxlsx::addStyle(
    wb, "Table", week_header_style,
    rows = 1:2, cols = 1, gridExpand = TRUE, stack = TRUE
  )
  openxlsx::addStyle(
    wb, "Table", pollutant_style,
    rows = 1, cols = 2:n_cols, gridExpand = TRUE, stack = TRUE
  )
  openxlsx::addStyle(
    wb, "Table", scenario_style,
    rows = 2, cols = 2:n_cols, gridExpand = TRUE, stack = TRUE
  )
  openxlsx::addStyle(
    wb, "Table", week_style,
    rows = data_start:data_end, cols = 1, gridExpand = TRUE, stack = TRUE
  )
  openxlsx::addStyle(
    wb, "Table", value_style,
    rows = data_start:data_end, cols = 2:n_cols, gridExpand = TRUE, stack = TRUE
  )

  note <- paste(
    "Cumulative risk of preterm birth (%), rounded to three decimal places.",
    "Natural Course is the observed exposure history.",
    "Reduced by 20% lowers the named pollutant by 20% across gestation,",
    "holding the other pollutants at their observed values."
  )
  openxlsx::writeData(
    wb, "Table", note,
    startRow = note_row, startCol = 1, colNames = FALSE
  )
  openxlsx::mergeCells(wb, "Table", cols = 1:n_cols, rows = note_row)
  openxlsx::addStyle(
    wb, "Table", note_style,
    rows = note_row, cols = 1:n_cols, gridExpand = TRUE, stack = TRUE
  )

  openxlsx::setColWidths(wb, "Table", cols = 1, widths = 12)
  openxlsx::setColWidths(wb, "Table", cols = 2:n_cols, widths = 18)
  openxlsx::setRowHeights(wb, "Table", rows = 1:2, heights = c(22, 32))
  openxlsx::setRowHeights(wb, "Table", rows = note_row, heights = 32)

  dir.create(dirname(path_output), recursive = TRUE, showWarnings = FALSE)
  openxlsx::saveWorkbook(wb, path_output, overwrite = TRUE)
}

## ===== Diferencia de riesgo (intervención de una semana) =====
point_estimates_path <- function(stub) {
  file.path(dir_summary, paste0(stub, "_point_estimates.xlsx"))
}

read_singleweek_risk_difference <- function(stub) {
  path <- point_estimates_path(stub)
  if (!file.exists(path)) {
    stop("No se encontró ", path)
  }

  heatmap <- readxl::read_excel(path, sheet = sheet_heatmap)
  required <- c("intervention_week", "follow_up_week", "risk_difference")
  missing <- setdiff(required, names(heatmap))
  if (length(missing)) {
    stop(
      "La hoja ", sheet_heatmap, " de ", basename(path),
      " no tiene: ", paste(missing, collapse = ", ")
    )
  }

  heatmap <- heatmap |>
    dplyr::filter(
      .data$intervention_week %in% intervention_weeks,
      .data$follow_up_week %in% follow_up_weeks
    )

  expected_n <- length(intervention_weeks) * length(follow_up_weeks)
  if (nrow(heatmap) != expected_n) {
    stop(
      "Grilla incompleta en ", basename(path), ": ",
      nrow(heatmap), " filas; se esperaban ", expected_n, "."
    )
  }
  if (anyDuplicated(heatmap[c("intervention_week", "follow_up_week")])) {
    stop("Semanas duplicadas en ", basename(path))
  }

  heatmap
}

heatmap_color_limit <- function(scaled_rd, pollutant) {
  cap <- unname(heatmap_rd_limits[[pollutant]])
  if (is.null(cap) || !is.finite(cap)) {
    stop("Sin límite de color para ", pollutant, ".")
  }
  val <- suppressWarnings(max(abs(scaled_rd), na.rm = TRUE))
  if (!is.finite(val) || val <= 0) {
    return(cap)
  }
  val <- min(cap, ceiling(val * 1e5 * 1.02) / 1e5)
  max(val, cap / 1000)
}

round_percent_points <- function(x, digits) {
  scaled <- round(x * risk_scale, digits)
  if (any(!is.finite(scaled))) {
    stop("Diferencia de riesgo no finita.")
  }
  scaled[scaled == 0] <- 0
  scaled
}

build_risk_difference_sheet <- function(spec) {
  heatmap <- read_singleweek_risk_difference(spec$stub)
  table_df <- data.frame(Week = intervention_weeks, stringsAsFactors = FALSE)

  for (week in follow_up_weeks) {
    column <- heatmap[heatmap$follow_up_week == week, c("intervention_week", "risk_difference")]
    column <- column[match(intervention_weeks, column$intervention_week), , drop = FALSE]
    if (any(!is.finite(column$risk_difference))) {
      stop(
        "Diferencia de riesgo no finita en ", spec$stub,
        ", semana de seguimiento ", week, "."
      )
    }
    table_df[[as.character(week)]] <- round_percent_points(column$risk_difference, rd_digits)
  }

  list(
    table = table_df,
    rd_lim = heatmap_color_limit(heatmap$risk_difference * risk_scale, spec$key)
  )
}

write_risk_difference_workbook <- function(path_output) {
  wb <- openxlsx::createWorkbook()
  header_style <- openxlsx::createStyle(
    textDecoration = "bold",
    halign = "center",
    valign = "center",
    border = "TopBottomLeftRight",
    fgFill = "#D9D9D9",
    wrapText = TRUE
  )
  week_style <- openxlsx::createStyle(
    halign = "center",
    valign = "center",
    border = "TopBottomLeftRight"
  )
  value_style <- openxlsx::createStyle(
    halign = "center",
    valign = "center",
    border = "TopBottomLeftRight",
    numFmt = "0.0000"
  )
  note_style <- openxlsx::createStyle(
    halign = "left",
    valign = "center",
    textDecoration = "italic",
    fontSize = 9,
    wrapText = TRUE
  )

  note <- paste(
    "Risk difference (percentage points), rounded to four decimal places.",
    "Each row is the gestational week (1-44) in which a 20% reduction is applied",
    "to this pollutant only. Each column is the follow-up week (28-36).",
    "The cell is the cumulative risk under that single-week intervention minus",
    "the natural course, multiplied by 100. Colors follow the heatmap figure:",
    "red is negative, white is zero, and purple is positive, on the same",
    "symmetric limit used for that pollutant."
  )

  for (spec in pollutant_specs) {
    sheet_data <- build_risk_difference_sheet(spec)
    table_df <- sheet_data$table
    sheet <- spec$label
    n_cols <- ncol(table_df)
    data_start <- 2L
    data_end <- data_start + nrow(table_df) - 1L
    note_row <- data_end + 2L

    openxlsx::addWorksheet(wb, sheet, gridLines = FALSE)
    openxlsx::writeData(
      wb, sheet, table_df,
      startRow = 1, startCol = 1, colNames = TRUE
    )
    openxlsx::writeData(
      wb, sheet, note,
      startRow = note_row, startCol = 1, colNames = FALSE
    )
    openxlsx::mergeCells(wb, sheet, cols = 1:n_cols, rows = note_row)

    openxlsx::addStyle(
      wb, sheet, header_style,
      rows = 1, cols = seq_len(n_cols), gridExpand = TRUE, stack = TRUE
    )
    openxlsx::addStyle(
      wb, sheet, week_style,
      rows = data_start:data_end, cols = 1, gridExpand = TRUE, stack = TRUE
    )
    openxlsx::addStyle(
      wb, sheet, value_style,
      rows = data_start:data_end, cols = 2:n_cols, gridExpand = TRUE, stack = TRUE
    )
    openxlsx::addStyle(
      wb, sheet, note_style,
      rows = note_row, cols = seq_len(n_cols), gridExpand = TRUE, stack = TRUE
    )
    openxlsx::conditionalFormatting(
      wb, sheet,
      cols = 2:n_cols,
      rows = data_start:data_end,
      type = "colourScale",
      style = c(heatmap_low, heatmap_mid, heatmap_high),
      rule = c(-sheet_data$rd_lim, 0, sheet_data$rd_lim)
    )
    openxlsx::setColWidths(wb, sheet, cols = 1, widths = 12)
    openxlsx::setColWidths(wb, sheet, cols = 2:n_cols, widths = 12)
    openxlsx::setRowHeights(wb, sheet, rows = 1, heights = 22)
    openxlsx::setRowHeights(wb, sheet, rows = note_row, heights = 48)
  }

  dir.create(dirname(path_output), recursive = TRUE, showWarnings = FALSE)
  openxlsx::saveWorkbook(wb, path_output, overwrite = TRUE)
}

## ===== Ejecución =====
message("Construyendo tabla de riesgo acumulado (semanas 28-36)...")
paper_table <- build_paper_table()
write_paper_workbook(paper_table, path_output)
message("Tabla guardada: ", path_output)
print(paper_table, row.names = FALSE)

message("Construyendo tabla de diferencia de riesgo (semanas 1-44 × 28-36)...")
write_risk_difference_workbook(path_output_rd)
message("Tabla guardada: ", path_output_rd)
