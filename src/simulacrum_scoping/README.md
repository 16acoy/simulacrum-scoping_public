# `simulacrum_scoping`

This directory contains the reusable Python code used by the analysis notebooks in
this repository. The package works with Simulacrum data, lookup workbooks, ICCC
and NDRS classification tables from Sharepoint, and performs all key data loading, processing, and a range of desired analyses, to reduce bloat in analysis notebooks.

The package does not currently expose a public API from `__init__.py`; import the
modules directly:

```python
from simulacrum_scoping import (
		cc_classification_processing,
		cohort_analysis,
		cohort_extraction,
		data_loading,
		data_quality_checks,
		survival_analysis,
)
```

## Package-Level Limitations

- The package is currently an analysis support library rather than a fully
	configurable distribution package.
- Several modules depend on local Excel/CSV files and hard-coded Windows paths.
- `__init__.py` is empty, so module imports are explicit rather than re-exported.
- The notebooks remain the primary consumers and examples of the package APIs.
- Many package functions return multiple rows per patient (ie. multiple treatments, multiple diagnostic subgroups etc). Always remember to check what is returned after calling a package function, and report num of unique patients instead of just reporting num of rows where necessary.

## Module Guide

### `data_loading.py`

Loads Simulacrum CSV files, coded-value lookup tables, and intermediate
datasets, and performs joins or lookups where necessary. See top-level README -> Data Guide for information on what each dataset contains, and when to use it.

Key functions:

- `load_simulacrum(table_name)` loads `sim_<table_name>.csv` as strings.
- `load_lookup_table(table_name, col_name)` loads the corresponding lookup sheet.
- `get_lookup_values(...)` maps one code or a list of codes to descriptions.
- `get_cohorted_datasets(cohort_type)` loads the prepared childhood or TYA cohort.
- `get_joined_datasets()` and `join_intermediate_datasets(...)` work with the
	intermediate core/RTDS and SACT datasets.

Important considerations:

- The module currently uses hard-coded Windows/OneDrive paths in `file_path_root`.
	Update these paths before using the package on another machine.
- Lookup mappings are loaded eagerly when the module is imported. The lookup
	workbook must therefore exist at the configured path even when only a CSV loader
	is needed.
- CSV values are deliberately loaded as strings. Convert dates and numeric fields
	explicitly before analysis.
- `get_lookup_values` accepts either `single_value` or `multi_values`, never both;
	`multi_values` must be a Python list.
- `get_cohorted_datasets` accepts only `"childhood"` and `"tya"`.
#
### `cohort_extraction.py`

Gets different desired CTYA cohort types from an overall joined Simulacrum dataset, and handles patients with multiple tumours suitably.

Key functions:

- `get_ctya_cohort(data, cohort_type)` filters records into childhood, TYA, CTYA,
	or adult groups using the `AGE` column. See Project Documentation -> Cohort Definition for rationale.
- `remove_multiple_tumour_patients(data)` removes every patient with more than one
	distinct `TUMOURID`.
- `get_multiple_tumour_counts(data)` prints patient/tumour multiplicity summaries.

Important considerations:

- `get_ctya_cohort` expects `AGE`; values are converted to integers.
- When `PATIENTID` and `TUMOURID` are present, the function removes multiple-tumour
	patients before applying the age filter. This can change the denominator of later
	patient-level analyses. See Project Documentation -> Patients with multiple tumours for rationale.
- The functions return or print row-level results; use `nunique()` or an explicit
	patient-level deduplication when reporting patient counts.
#
### `cc_classification_processing.py`

Loads and processes the ICCC-2017 and NDRS childhood/young-person cancer
classification tables, expands code ranges, and matches tumours to diagnostic
groups. See Project Documentation -> Diagnostic Group Classification System for rationale.

Key functions:

- `load_and_process_iccc_table()` prepares the ICCC hierarchy and fills parent-group
	details.
- `load_and_process_ndrs_table()` prepares the NDRS classification workbook and
	expands morphology and site-code ranges.
- `expand_code_range(code_range)` expands comma-separated and ranged codes.
- `build_iccc_grouping(...)`, `fill_parent_groups(...)`, and
	`count_detail_rows(...)` support ICCC hierarchy processing.
- `get_cancer_groups_from_codes(...)` performs vectorized matching for many tumour
	rows and returns `code_row_id` links to the input.
- `get_ndrs_groups_from_rows(...)` extracts normalized parent and subgroup names.

Important considerations:

- Classification names must be exactly `"ICCC"` or `"NDRS"` for the matching API.
- Vectorized matching expects tumour-code columns named
	`SITE_ICDO3REV2011`, `MORPH_ICDO3REV2011`, and
	`BEHAVIOUR_ICDO3REV2011` to use as the correct cancer description variables. See Project Documentation -> ICD Codes for rationale.
- Primary-site matching is normalized to a three-digit code after removing `C` and
	punctuation. Invalid values produce a warning and may not match.
- Multiple classification rows can match one input tumour row. Deduplicate results
	using `code_row_id` and the relevant group columns where needed.
- The ICCC parent-filling algorithm is explicitly marked as not yet accurate for
	tumour classification. Treat its output as exploratory until the algorithm is
	reviewed.
- The classification workbook paths are hard-coded in this module as well.
#
### `cohort_analysis.py`

Contains descriptive cohort summaries, category plots, treatment categorization,
and clinical-trial summaries. See Project Documentation -> Cohort Characterisation for rationale on metric definitions.

Descriptive and plotting functions include:

- `plot_diagnostic_sub_group_counts(...)` plots diagnostic subgroup counts.
- `build_cohort_summary_table(...)` creates patient-level summary metrics by
	diagnostic subgroup.
- `combine_summary_tables(...)` combines cohort summary tables.
- `plot_variable_pie_chart(...)` plots lookup-labelled categorical distributions.
	Its helper functions build shared colour maps and combine small categories.

Treatment functions include:

- `get_treatment_categories_per_row(...)` adds `RT_CATEGORY`, `SACT_CATEGORY`, and
	`SURGERY_CATEGORY` columns.
- `combine_treatment_categories(...)` combines treatment categories for one patient.
- `get_treatment_type_counts(...)` counts patients by number of treatment types.
- `get_individual_treatment_category_counts(...)` counts each treatment category.
- `get_treatment_combination_counts(...)` reports treatment combinations with and
	without surgery.
- `get_trial_sact_regimen_counts(...)` and `get_trial_regimens(...)` summarize
	trial-related treatment use.

Important considerations:

- Treatment functions expect the source columns used by the relevant treatment
	type, including `PATIENTID`, `PRESCRIPTIONID`, `MERGED_REGIMEN_ID`,
	`BENCHMARK_GROUP`, surgery-date fields, and clinical-trial fields.
- Treatment counts are patient-level and aggregate unique categories across rows.
	Do not interpret them as counts of prescriptions, regimens, or treatment events.
- `get_treatment_categories_per_row` calls lookup functions for radiotherapy fields,
	so lookup files must be available and correctly mapped.
- `get_treatment_combination_counts` returns two tables: with surgery and without
	surgery. Empty combinations represent patients with no observed treatment.
- Some plotting helpers are intentionally private (names beginning with `_`) and
	are primarily used by notebooks to keep category labels and colours consistent.
#
### `data_quality_checks.py`

Provides reusable missingness, validity, staging, and metastatic-fallback checks.

Key functions:

- `grouped_unique_frequency(...)` summarizes unique values per group and the
	frequency of group sizes.
- `unique_id_missing_count(...)` counts IDs with missing values.
- `unique_id_missing_or_invalid_count(...)` additionally checks lookup validity and
	unmapped/unknown codes.
- `get_percent_valid(...)` returns the percentage of valid values in a subgroup.
- `build_lookup_dataframe(...)` builds a simple value-to-description table.
- `classify_full_valid_stage(row)` applies the stage decision tree: best stage,
	TNM components, then metastatic fallback. See Project Documentation -> Cancer Staging for rationale.

Important considerations:

- Missingness functions distinguish row-level data from unique-ID-level data; read
	the denominator carefully before interpreting percentages.
- Lookup-aware validation requires a valid Simulacrum table and column name because
	it calls `data_loading.load_lookup_table`.
- Staging validation is partly generic. The module documents that stage-system
	compatibility and some system-specific validation are not fully implemented.
- `STAGE_BEST_VALID_VALUES` and `VALID_STAGE_SYSTEMS` are project-level allowlists;
	update them if the source coding specification changes.
#
### `survival_analysis.py`

Runs the AML-specific Kaplan-Meier workflow used by the analysis notebooks.

Key functions:

- `survival_data_processing(aml_cohort_in)` performs survival-related data-quality
	checks, removes invalid records, collapses to one row per patient, and adds
	`Num treatments`.
- `kaplan_meier_analysis(aml_cohorts_in, overall_last_vital_status_date)` fits and
	overlays KM curves for treatment-count subcohorts, adds an at-risk table, prints
	censoring percentages, and reports median plus 1-, 3-, and 5-year survival.
- `add_at_risk_counts_compat(...)` adds the multi-cohort at-risk table without the
	NumPy scalar-conversion issue present in the installed lifelines version.

Important considerations:

- This module is currently AML- and treatment-stratification-specific. The input
	needs columns such as `PATIENTID`, `VITALSTATUS`, `VITALSTATUSDATE`,
	`DIAGNOSISDATEBEST`, treatment-date fields, and treatment-category fields.
- Survival status codes are interpreted as follows: `D` is an observed death event;
	`A` is alive and administratively censored at the overall last vital-status date;
	and `X`, `X2`, `X4`, and `X5` are censored at their own vital-status dates.
- Invalid statuses `D4` and `D5`, null status/date records, treatment records outside
	the diagnosis-to-death window, and `D3` cases are removed or reported. Review the
	printed quality-control output before interpreting the curves.
- `survival_data_processing` collapses to the first record per patient after
	treatment aggregation. Do not use its returned frame as a general row-level
	treatment dataset.
- Pass either one DataFrame or a list of subcohort DataFrames to
	`kaplan_meier_analysis`. For treatment-stratified curves, pass the subcohorts in
	this order: zero treatments, one treatment, then two or more treatments.
- The plotted time axis is in days. Yearly reference lines use 365-day years, and
	the 1-, 3-, and 5-year estimates use the same convention.
