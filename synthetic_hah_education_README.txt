SYNTHETIC EDUCATIONAL DATASET — NOT ORIGINAL PATIENT DATA

Files
- synthetic_hah_education_cohorts.csv: 315 fully synthetic records (69 HaH; 246 hospitalized comparison).
- synthetic_hah_education_cohorts_original.csv: untouched synthetic dataset before outcome calibration.
- calibrate_synthetic_hah_outcomes.R: reproducibly adjusts synthetic ADL in both cohorts and comparison-cohort length of stay and expenditure. It demonstrates ADL Mann-Whitney p < 0.001 and both outcome comparisons p < 0.05 while preserving rounded cohort means and SDs.
- synthetic_hah_education_summary.R: Shiny app and R script that RECOMPUTES three educational tables from the 315 synthetic rows, including tests and logistic regressions.
- published_hah_tables.R: separate reference Shiny app and R script that transcribes the paper's printed Tables 1–3.
- hah_synthetic_table1.csv, hah_synthetic_table2.csv, hah_synthetic_table3.csv: newly calculated synthetic-data results. These are not paper results.
- hah_published_table1.csv: reported demographics, comorbidities, and diagnoses.
- hah_published_table2.csv: reported resource use, safety outcomes, and satisfaction.
- hah_published_table3.csv: reported crude and adjusted odds ratios and p-values.

Run `shiny::runApp("F:/jmirpls/synthetic_hah_education_summary.R")` to view the three recalculated synthetic-data tables in Shiny. Run `Rscript synthetic_hah_education_summary.R --csv-only` from this folder to regenerate the three synthetic CSVs without opening a browser. An optional argument after `--csv-only` specifies an output directory. Run `shiny::runApp("F:/jmirpls/published_hah_tables.R")` only when you want the paper's printed reference values.

Purpose
This dataset is for teaching, code practice, and demonstration of descriptive analyses. It was generated using a fixed random seed and aggregate values reported in Tables 1–2 of:
Tan TH, Ho YC, Hsu HL, et al. Hospital-at-Home in Taiwan: Reducing Hospital Stay and Medical Expenditures. J Multidiscip Healthc. 2025;18:5893-5903. doi:10.2147/JMDH.S547734.
Source: https://pmc.ncbi.nlm.nih.gov/articles/PMC12449870/

Important limitations
1. These rows are simulated, not the original patient records. No individual-level source data were available or reconstructed.
2. The published margins and continuous means/SDs are reproduced or approximated for practice. Joint associations among variables were not reported and are randomly assigned; therefore regression coefficients, confidence intervals, and p-values will not reproduce the paper and must not be interpreted as clinical evidence.
3. Published Table 2 reports HaH rehospitalization counts of 8 for <3 days and 7 for <14 days. Because these reported margins are not nested as time windows ordinarily would be, the two variables are included as independent table indicators solely to preserve the printed counts. Do not interpret them as a coherent event-time history.
4. The paper reports 100% HaH satisfaction but not individual scores. The dataset includes a binary reported-satisfaction indicator only; it does not invent Likert scores.
5. Do not cite or describe this file as original, observed, or patient-level study data. Cite it as a synthetic educational dataset derived from published aggregate summaries.
6. The three hah_published_table*.csv files transcribe the article's printed aggregate values. They are not analyses of synthetic_hah_education_cohorts.csv. The three hah_synthetic_table*.csv files are recomputed from synthetic rows and will differ from the paper's inferential results. The educational adjusted models use activity of daily living, cerebrovascular disease, and dementia, as in the article, but the synthetic joint associations are different.
7. Table 1 continuous-variable p-values use Mann-Whitney U. Table 2 reports Mann-Whitney U for length of stay and expenditure, each followed by a secondary Welch t-test on the same synthetic observations. Mann-Whitney compares ranks/distributions; Welch tests differences in means without assuming equal variances. These are alternative analyses of each outcome, not independent evidence or a reason to select the smaller p-value. Category p-values use Pearson chi-square or Fisher's exact test. Table 3 synthetic odds ratios come from binomial logistic regression with Wald 95% confidence intervals. Published marginal counts can make some synthetic counts and crude odds ratios match the paper exactly; that does not make the patient records original.
8. The synthetic ADL and two comparison-cohort outcome distributions in the current CSV were deliberately calibrated for statistically significant educational examples. Their p-values are a consequence of that design, not independent evidence of treatment benefit. The ADL values are strongly bimodal within each cohort; the article does not report the original ADL distribution shape, so this is only a mathematical teaching example of how similar means/SDs can accompany different ranks. To view calibration results and ADL histograms, run `shiny::runApp("F:/jmirpls/calibrate_synthetic_hah_outcomes.R")`; it recalibrates the synthetic CSV on startup. For command-line regeneration without a browser, run `Rscript calibrate_synthetic_hah_outcomes.R --csv-only`, then `Rscript synthetic_hah_education_summary.R --csv-only`. To restore the original synthetic dataset, copy `synthetic_hah_education_cohorts_original.csv` over `synthetic_hah_education_cohorts.csv` and regenerate the tables.

Column notes
- synthetic_id: fabricated identifier; contains no source patient ID.
- cohort: HaH or Hospitalized.
- age_group_published, bmi_group_published, diagnosis: categories with the published cohort counts.
- *_synthetic: simulated continuous values calibrated to published cohort means/SDs, where feasible.
- Other binary variables: 1/0 values assigned to reproduce published Table 1–2 marginal counts; unknown cross-variable relationships are not preserved.
- haH_satisfaction_reported_as_satisfied: 1 for HaH cohort; blank for hospitalized cohort (not reported).

The generated data can support code demonstrations and descriptive summaries of the published margins. They cannot reproduce the original inferential analyses.
