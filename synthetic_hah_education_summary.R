# Educational re-analysis of 315 SYNTHETIC rows, not the article's original data.
# Source article for the table structure and variable definitions:
# https://pmc.ncbi.nlm.nih.gov/articles/PMC12449870/
# All summaries, p-values, odds ratios, and intervals below are computed afresh
# from synthetic_hah_education_cohorts.csv. They are not clinical evidence and
# will not reproduce the paper's inferential results.

args <- commandArgs(trailingOnly = TRUE)
csv_only <- "--csv-only" %in% args
args <- setdiff(args, "--csv-only")
output_dir <- if (length(args)) args[[1]] else getwd()
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

data_file <- "synthetic_hah_education_cohorts.csv"
if (!file.exists(data_file)) stop("Place ", data_file, " beside this R script.")
d <- read.csv(data_file, stringsAsFactors = FALSE, check.names = FALSE)
required <- c("cohort", "age_years", "age_group_published", "sex",
  "bmi_group_published", "adl_score_synthetic", "diagnosis",
  "length_of_stay_days_synthetic", "medical_expenditure_ntd_synthetic",
  "nasogastric_feeding", "foley_indwelling", "tracheostomy",
  "hospice_palliative_care", "cerebrovascular_disease", "dementia",
  "coronary_artery_disease", "congestive_heart_failure", "copd", "diabetes",
  "chronic_kidney_disease", "malignancy", "mortality",
  "transition_to_home_healthcare", "ed_visit_lt3_days", "ed_visit_lt14_days",
  "rehospitalization_lt3_days", "rehospitalization_lt14_days",
  "haH_satisfaction_reported_as_satisfied")
missing <- setdiff(required, names(d))
if (length(missing)) stop("Synthetic CSV is missing: ", paste(missing, collapse = ", "))
if (!setequal(unique(d$cohort), c("HaH", "Hospitalized")))
  stop("Expected HaH and Hospitalized cohort labels.")
d$hah <- as.integer(d$cohort == "HaH")
n_hah <- sum(d$hah == 1L)
n_comparison <- sum(d$hah == 0L)
if (n_hah != 69L || n_comparison != 246L)
  stop("Expected 69 synthetic HaH and 246 synthetic comparison rows.")
set.seed(20261211)

fmt_p <- function(p) if (is.na(p)) "" else if (p < .001) "<0.001" else sprintf("%.3f", p)
fmt_count <- function(n, denominator) sprintf("%d (%.1f)", n, 100 * n / denominator)
fmt_mean_sd <- function(x) sprintf("%.1f (%.1f)", mean(x), sd(x))
row12 <- function(section, variable, hah = "", comparison = "", p = "", test = "")
  data.frame(section, variable, HaH = hah, Comparison = comparison,
             synthetic_p = p, test = test, stringsAsFactors = FALSE)

categorical_test <- function(variable, levels) {
  tab <- table(factor(d$cohort, levels = c("HaH", "Hospitalized")),
               factor(d[[variable]], levels = levels))
  if (any(colSums(tab) == 0)) return(list(p = NA_real_, method = "not estimable"))
  chi <- suppressWarnings(chisq.test(tab, correct = FALSE))
  if (any(chi$expected < 5)) {
    if (ncol(tab) == 2L) {
      list(p = fisher.test(tab)$p.value, method = "Fisher exact")
    } else {
      list(p = fisher.test(tab, simulate.p.value = TRUE, B = 10000)$p.value,
           method = "Fisher Monte Carlo (10000)")
    }
  } else list(p = chi$p.value, method = "Pearson chi-square")
}

continuous_row <- function(section, label, variable) {
  x <- d[[variable]]
  p <- suppressWarnings(wilcox.test(x[d$hah == 1L], x[d$hah == 0L],
                                    exact = FALSE)$p.value)
  row12(section, label, fmt_mean_sd(x[d$hah == 1L]),
        fmt_mean_sd(x[d$hah == 0L]), fmt_p(p), "Mann-Whitney U")
}

welch_row <- function(section, label, variable) {
  x <- d[[variable]]
  p <- t.test(x[d$hah == 1L], x[d$hah == 0L],
              var.equal = FALSE)$p.value
  row12(section, label, fmt_mean_sd(x[d$hah == 1L]),
        fmt_mean_sd(x[d$hah == 0L]), fmt_p(p), "Welch t-test (means)")
}

category_rows <- function(section, variable, levels, labels = levels) {
  result <- categorical_test(variable, levels)
  do.call(rbind, lapply(seq_along(levels), function(j) {
    value <- levels[j]
    row12(section, labels[j],
          fmt_count(sum(d$hah == 1L & d[[variable]] == value), n_hah),
          fmt_count(sum(d$hah == 0L & d[[variable]] == value), n_comparison),
          if (j == 1L) fmt_p(result$p) else "",
          if (j == 1L) result$method else "")
  }))
}

binary_row <- function(section, label, variable) {
  result <- categorical_test(variable, c(0, 1))
  row12(section, label,
        fmt_count(sum(d$hah == 1L & d[[variable]] == 1L), n_hah),
        fmt_count(sum(d$hah == 0L & d[[variable]] == 1L), n_comparison),
        fmt_p(result$p), result$method)
}

table1 <- do.call(rbind, list(
  continuous_row("Demographic data", "Age (years), mean (SD)", "age_years"),
  category_rows("Age group", "age_group_published",
                c("<=54", "55-64", "65-74", "75-84", ">=85")),
  category_rows("Sex", "sex", c("Male", "Female")),
  category_rows("Body mass index", "bmi_group_published",
                c("<=18.4", "18.5-23.9", ">=24")),
  binary_row("Iatrogenesis", "Nasogastric feeding", "nasogastric_feeding"),
  binary_row("Iatrogenesis", "Foley indwelling", "foley_indwelling"),
  binary_row("Iatrogenesis", "Tracheostomy", "tracheostomy"),
  continuous_row("Clinical status", "Activity of daily living, mean (SD)",
                 "adl_score_synthetic"),
  binary_row("Clinical status", "Hospice and palliative care", "hospice_palliative_care"),
  binary_row("Underlying comorbidities", "Cerebrovascular disease", "cerebrovascular_disease"),
  binary_row("Underlying comorbidities", "Dementia", "dementia"),
  binary_row("Underlying comorbidities", "Coronary artery disease", "coronary_artery_disease"),
  binary_row("Underlying comorbidities", "Congestive heart failure", "congestive_heart_failure"),
  binary_row("Underlying comorbidities", "COPD", "copd"),
  binary_row("Underlying comorbidities", "Diabetes", "diabetes"),
  binary_row("Underlying comorbidities", "Chronic kidney disease", "chronic_kidney_disease"),
  binary_row("Underlying comorbidities", "Malignancy", "malignancy"),
  category_rows("Diagnoses", "diagnosis",
                c("Pneumonia", "UTI", "Soft tissue infection")),
  binary_row("Outcomes", "Mortality", "mortality"),
  binary_row("Outcomes", "Transition to HHC after discharge", "transition_to_home_healthcare")
))
names(table1)[names(table1) == "HaH"] <- sprintf("HaH_n%d", n_hah)
names(table1)[names(table1) == "Comparison"] <- sprintf("comparison_n%d", n_comparison)

table2 <- do.call(rbind, list(
  continuous_row("Resource use", "Length of stay (days), mean (SD)",
                 "length_of_stay_days_synthetic"),
  welch_row("Resource use", "Length of stay (days), mean (SD)",
            "length_of_stay_days_synthetic"),
  continuous_row("Resource use", "Medical expenditure (NTD), mean (SD)",
                 "medical_expenditure_ntd_synthetic"),
  welch_row("Resource use", "Medical expenditure (NTD), mean (SD)",
            "medical_expenditure_ntd_synthetic"),
  binary_row("ED visit", "<3 days", "ed_visit_lt3_days"),
  binary_row("ED visit", "<14 days", "ed_visit_lt14_days"),
  binary_row("Rehospitalization", "<3 days", "rehospitalization_lt3_days"),
  binary_row("Rehospitalization", "<14 days", "rehospitalization_lt14_days"),
  row12("Satisfaction", "Patient/caregiver satisfied",
        fmt_count(sum(d$haH_satisfaction_reported_as_satisfied[d$hah == 1L] == 1L), n_hah),
        "Not reported", "", "not testable")
))
names(table2)[names(table2) == "HaH"] <- sprintf("HaH_n%d", n_hah)
names(table2)[names(table2) == "Comparison"] <- sprintf("comparison_n%d", n_comparison)

# Crude and adjusted odds ratios compare HaH (1) with Hospitalized (0).
# Intervals and p-values are Wald estimates from the synthetic rows.
model_result <- function(y, adjusted = FALSE) {
  dat <- d
  dat$event <- as.integer(y)
  formula <- if (adjusted)
    event ~ hah + adl_score_synthetic + cerebrovascular_disease + dementia
  else event ~ hah
  fit <- suppressWarnings(glm(formula, data = dat, family = binomial()))
  if (!fit$converged) return(c(or_ci = "not converged", p = ""))
  coef <- summary(fit)$coefficients
  if (!"hah" %in% rownames(coef) || any(!is.finite(coef["hah", c(1, 2)])))
    return(c(or_ci = "not estimable", p = ""))
  b <- coef["hah", "Estimate"]
  se <- coef["hah", "Std. Error"]
  limits <- exp(b + c(-1, 1) * qnorm(.975) * se)
  c(or_ci = sprintf("%.2f (%.2f-%.2f)", exp(b), limits[1], limits[2]),
    p = fmt_p(coef["hah", "Pr(>|z|)"]))
}

outcomes <- list(
  list(name = "Length of stay (days)", event = d$length_of_stay_days_synthetic > 7.5,
       reference = "<=7.5", positive = ">7.5"),
  list(name = "Medical expenditure (NTD)",
       event = d$medical_expenditure_ntd_synthetic > 29209.9,
       reference = "<=29209.9", positive = ">29209.9"),
  list(name = "ED visit <3 days", event = d$ed_visit_lt3_days == 1L,
       reference = "No", positive = "Yes"),
  list(name = "ED visit <14 days", event = d$ed_visit_lt14_days == 1L,
       reference = "No", positive = "Yes"),
  list(name = "Rehospitalization <3 days", event = d$rehospitalization_lt3_days == 1L,
       reference = "No", positive = "Yes"),
  list(name = "Rehospitalization <14 days", event = d$rehospitalization_lt14_days == 1L,
       reference = "No", positive = "Yes")
)
table3 <- do.call(rbind, lapply(outcomes, function(outcome) {
  crude <- model_result(outcome$event)
  adjusted <- model_result(outcome$event, adjusted = TRUE)
  data.frame(outcome = outcome$name,
    category = c(outcome$reference, outcome$positive),
    crude_or_95ci = c("Reference", crude[["or_ci"]]),
    crude_p = c("", crude[["p"]]),
    adjusted_or_95ci = c("Reference", adjusted[["or_ci"]]),
    adjusted_p = c("", adjusted[["p"]]),
    synthetic_model_n = c("", nrow(d)), stringsAsFactors = FALSE)
}))

tables <- list(hah_synthetic_table1 = table1,
               hah_synthetic_table2 = table2,
               hah_synthetic_table3 = table3)
for (name in names(tables)) {
  path <- file.path(output_dir, paste0(name, ".csv"))
  write.csv(tables[[name]], path, row.names = FALSE, fileEncoding = "UTF-8")
  cat("Computed", path, "with", nrow(tables[[name]]), "rows\n")
}
cat("All table values were recomputed from synthetic rows; they are not article results.\n")

ui <- shiny::fluidPage(
  shiny::titlePanel("Hospital-at-Home: synthetic educational analysis"),
  shiny::p("All three tables are calculated from 315 synthetic records. Their p-values, odds ratios, and confidence intervals are not the article's original results or clinical evidence."),
  shiny::p("The synthetic ADL, length-of-stay, and expenditure distributions were deliberately calibrated to demonstrate small p-values. Similar published means and SDs do not reveal the original patient-level distributions."),
  shiny::p("The two comparison-cohort outcome distributions were deliberately calibrated to demonstrate p < 0.05 while preserving rounded means and SDs. Significance here is a design feature of synthetic data."),
  shiny::tags$p(shiny::tags$a("Article used for table structure",
    href = "https://pmc.ncbi.nlm.nih.gov/articles/PMC12449870/", target = "_blank")),
  shiny::tabsetPanel(
    shiny::tabPanel("Table 1: characteristics", shiny::br(),
      shiny::downloadButton("download_table1", "Download computed Table 1"),
      shiny::tableOutput("view_table1")),
    shiny::tabPanel("Table 2: outcomes", shiny::br(),
      shiny::p("For length of stay and expenditure, Mann-Whitney U compares ranks/distributions; the secondary Welch t-test compares means. Both tests use the same deliberately calibrated synthetic observations and are not independent evidence."),
      shiny::downloadButton("download_table2", "Download computed Table 2"),
      shiny::tableOutput("view_table2")),
    shiny::tabPanel("Table 3: logistic models", shiny::br(),
      shiny::downloadButton("download_table3", "Download computed Table 3"),
      shiny::tableOutput("view_table3"),
      shiny::p("Adjusted synthetic models include activity of daily living, cerebrovascular disease, and dementia. Odds ratios compare HaH with hospitalized patients. Confidence intervals are Wald intervals."))
  )
)

server <- function(input, output, session) {
  output$view_table1 <- shiny::renderTable(table1, rownames = FALSE, striped = TRUE)
  output$view_table2 <- shiny::renderTable(table2, rownames = FALSE, striped = TRUE)
  output$view_table3 <- shiny::renderTable(table3, rownames = FALSE, striped = TRUE)
  download_csv <- function(name) shiny::downloadHandler(
    filename = function() paste0(name, ".csv"),
    content = function(file) write.csv(tables[[name]], file, row.names = FALSE,
                                      fileEncoding = "UTF-8"))
  output$download_table1 <- download_csv("hah_synthetic_table1")
  output$download_table2 <- download_csv("hah_synthetic_table2")
  output$download_table3 <- download_csv("hah_synthetic_table3")
}

if (csv_only) invisible(NULL) else shiny::shinyApp(ui, server)
