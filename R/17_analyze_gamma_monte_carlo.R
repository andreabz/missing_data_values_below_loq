# Descriptive pilot QA summary only; this is not a definitive comparison.
# Run from repository root after a validated pilot.
if (!requireNamespace("data.table", quietly = TRUE)) stop("data.table is required")
results_dir <- "results/pilot_gamma_monte_carlo_seed_20261208"
report_path <- "reports/gamma_monte_carlo_pilot_analysis.md"
manifest <- readRDS(file.path(results_dir, "run_manifest.rds"))
results <- data.table::as.data.table(readRDS(file.path(results_dir, "results.rds")))
if (!identical(manifest$run_type, "pilot") || !isTRUE(manifest$complete) ||
    nrow(results) != 3600L || anyDuplicated(results,
      by = c("scenario_id", "replicate_id", "method", "estimand")))
  stop("Expected a complete, structurally unique 120-replicate Gamma pilot")

replicate_data <- unique(results[, .(scenario_id, sample_size, loq_name, loq,
  theoretical_censoring_probability, replicate_id, n_censored,
  observed_censoring_proportion)])
censor_summary <- replicate_data[, .(
  replicates = data.table::uniqueN(replicate_id),
  mean_observed = mean(observed_censoring_proportion),
  sd_observed = stats::sd(observed_censoring_proportion),
  minimum = min(observed_censoring_proportion),
  maximum = max(observed_censoring_proportion)),
  by = .(scenario_id, sample_size, loq_name, loq, theoretical_censoring_probability)]
availability <- results[, .(
  expected = .N,
  finite = sum(is.finite(estimate)),
  usable = sum(is.finite(estimate) & estimand_status == "success"),
  status_summary = paste(names(sort(table(estimand_status), decreasing = TRUE)),
    as.integer(sort(table(estimand_status), decreasing = TRUE)), collapse = "; ")),
  by = .(scenario_id, method, estimand)]
reverse_status <- results[method == "reverse_km", .N,
  by = .(scenario_id, estimand, estimand_status)]
fmt <- function(x, digits = 5L) formatC(x, digits = digits, format = "f")
table_lines <- function(x, columns, labels) {
  head <- paste0("| ", paste(labels, collapse = " | "), " |")
  rule <- paste0("|", paste(rep("---", length(labels)), collapse = "|"), "|")
  body <- vapply(seq_len(nrow(x)), function(i) paste0("| ", paste(vapply(columns,
    function(col) {
      value <- x[[col]][i]
      if (is.numeric(value) && is.finite(value) && value == floor(value))
        format(value, scientific = FALSE, trim = TRUE) else
          if (is.numeric(value)) fmt(value) else as.character(value)
    }, character(1)), collapse = " | "), " |"), character(1))
  c(head, rule, body)
}
report <- c(
  "# Pilot Monte Carlo Gamma — riepilogo descrittivo di validazione", "",
  "Data: 8 dicembre 2026. Run type: pilot. Seed master: `20261208L`.", "",
  "Questo rapporto descrive esclusivamente il pilot di 20 repliche per scenario (120 campioni totali). Non produce confronti definitivi, ranking o conclusioni inferenziali. Inferenza e bootstrap sono disabilitati.", "",
  "## Configurazione", "",
  paste0("Generatore: Gamma shape-scale con shape `", fmt(manifest$config$shape, 10),
    "`, scale `", fmt(manifest$config$scale, 10), "`. La MLE resta lognormale e ROS resta log-ROS."), "",
  paste0("File aggregato: ", nrow(results), " righe; sei scenari; sette metodi; chiavi uniche."), "",
  "## Censura osservata", "",
  "Le frequenze sono risultati campionari e non sono forzate ai target teorici Gamma.", "",
  table_lines(censor_summary,
    c("scenario_id", "sample_size", "loq_name", "loq", "theoretical_censoring_probability",
      "replicates", "mean_observed", "sd_observed", "minimum", "maximum"),
    c("Scenario", "n", "LOQ", "LOQ value", "Gamma p", "Repliche", "Media osservata",
      "SD", "Min", "Max")), "",
  "## Disponibilità e stati", "",
  "`Usable` richiede una stima finita con status `success`. Le distribuzioni degli status restano separate dalla semplice disponibilità numerica.", "",
  table_lines(availability, c("scenario_id", "method", "estimand", "expected", "finite", "usable", "status_summary"),
    c("Scenario", "Metodo", "Estimand", "Attese", "Finite", "Usabili", "Status")), "",
  "### Reverse Kaplan–Meier", "",
  table_lines(reverse_status, c("scenario_id", "estimand", "estimand_status", "N"),
    c("Scenario", "Estimand", "Status", "Conteggio")), "",
  "## Limiti", "",
  "Il pilot verifica il flusso end-to-end, la disponibilità e gli stati dei metodi sotto il disegno Gamma specificato. La dimensione ridotta non consente conclusioni comparative definitive. I valori latenti non sono inclusi nei file aggregati; `sample_truth` resta quindi non ricostruibile indipendentemente dai risultati archiviati.", "",
  "Il run definitivo da 2.000 repliche per scenario non è stato eseguito. È richiesta una successiva autorizzazione esplicita.", "")
writeLines(report, report_path, useBytes = TRUE)
cat("Pilot summary written to ", report_path, "\n", sep = "")
