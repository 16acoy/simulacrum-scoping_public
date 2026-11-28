# `analysis`

This directory contains the exploratory and procedural Jupyter notebooks used to
prepare Simulacrum datasets, define cohorts, assess variable completeness, and
describe cohorts - in line with methods and results reported in the Project Documentation file. Most notebooks display tables, plots, and printed summaries in
the notebook; only the table-joining and cohort-definition notebooks write CSV
datasets.

## Notebook Workflow

The notebooks are normally intended to run in this order:

1. `table_join.ipynb` creates the intermediate joined datasets.
2. `cohort_definition_14.ipynb` and `cohort_definition_25.ipynb` define and write
	 the childhood and TYA cohort datasets.
3. The completeness and characterization notebooks read those datasets or their
	 intermediate inputs to produce exploratory summaries and figures.

The paths used by the supporting package are currently local, Windows-specific
paths. Configure the locations in `src/simulacrum_scoping/data_loading.py` and
`src/simulacrum_scoping/cc_classification_processing.py` before running these
notebooks on another machine.

## Dataset-Producing Notebooks

### `table_join.ipynb`

Builds the intermediate datasets used by several downstream notebooks. It performs
and checks sequential joins across the core, RTDS, and SACT tables.

**Data Inputs**

- Simulacrum CSV tables loaded through `data_loading.load_simulacrum`:
	`av_patient`, `av_tumour`, `av_gene`, `rtds_episode`,
	`rtds_prescription`, `sact_regimen`, `sact_cycle`,
	`sact_drug_detail`, and `sact_outcome`.

**Outputs**

- `core_and_rtds_full_data.csv`: patient, tumour, gene, and RTDS records joined
	together.
- `sact_full_data.csv`: joined SACT regimen, cycle, drug-detail, and outcome
	records.
- `simulacrum_full_data.csv`: a final join of the core/RTDS and SACT outputs.
- Join-size comparisons and field-consistency checks displayed in the notebook.

**Key considerations**

- The notebook intentionally uses different join types for different tables;
	review the accompanying checks before changing them.
- The current joins are primarily patient-level in some places. Comments marked for
	NDRS adaptation identify places where a more specific tumour/episode linkage may
	be required.
- Downstream cohort-definition notebooks use the first two output CSVs.

### `cohort_definition_14.ipynb`

Defines the childhood cancer cohort for ages 0--14 inclusive and assigns NDRS
diagnostic group and subgroup classifications.

**Data Inputs**

- `core_and_rtds_full_data.csv` and `sact_full_data.csv`

**Outputs**

- `childhood_cohort_full_NEW.csv`: the childhood cohort after removal of
	multiple-tumour patients, age filtering, SACT joining, and NDRS classification.
- In-notebook cohort counts and classification checks.

**Key considerations**

- Patients with more than one tumour are removed before age filtering.
- The SACT dataset is joined after selecting the core cohort; this can create
	multiple rows per patient.
- Classification can return more than one matching group per tumour-code row. Use
	the resulting diagnostic columns and identifiers carefully in patient-level work.

### `cohort_definition_25.ipynb`

Defines the teenage and young adult (TYA) cancer cohort for ages 15--24 inclusive.
Its process mirrors `cohort_definition_14.ipynb`.

**Data Inputs**

- `core_and_rtds_full_data.csv` and `sact_full_data.csv`.

**Outputs**

- `tya_cohort_full_NEW.csv`: the TYA cohort after removal of
	multiple-tumour patients, age filtering, SACT joining, and NDRS classification.
- In-notebook cohort counts and classification checks.

**Key considerations**

- Applies the same multiple-tumour exclusion and patient-level SACT-linking
	approach as the childhood notebook.
- The generated filename must match the filename expected by downstream loading
	functions if it replaces the established TYA cohort file.

## Completeness Notebooks

The following four notebooks share the same analysis structure but apply different
age filters. They assess patient/tumour fields, site-specific variables, staging,
SACT, radiotherapy, and genetic data using the `data_quality_checks` helpers.

They do not write datasets. Their outputs are displayed dataframes, frequency
tables, printed validity percentages, and plots in the notebook.

### `variable_completeness_{x}.ipynb`

3 notebooks with different aged cohorts. 
Assesses completeness of key variables for each cohort
x = childhood: ages 0-14
	tya: ages 15-24
	ctya: ages 0-24
No adult cohort analysis - See top-level README -> Data Guide for details.

**Data Inputs**

- `core_and_rtds_full_data.csv` and `sact_full_data.csv`.

**Outputs**

- In-notebook completeness tables and summaries for the relevant cohort.
- Staging-quality classifications and distributions of SACT, RTDS, and genetic
	records.
- No saved dataset.

**Key considerations for all completeness notebooks**

- Age filtering removes multiple-tumour patients when both `PATIENTID` and
	`TUMOURID` are present, affecting the denominator.
- Validity percentages are generally calculated at the unique patient or tumour ID
	level, not simply from rows. Check the denominator for each reported measure.
- Staging checks are exploratory: some stage-system compatibility and
	system-specific validation rules are not fully implemented.
- `variable_completeness_adult.ipynb` may not run due to memory constraints. This will need to be fixed if analysis needs to be done on the adult cohort.

## Characterisation Notebooks

### `cohort_characterisation.ipynb`

Describes the overall childhood and TYA cohorts. It compares diagnostic subgroups,
builds cohort summary tables, and plots ethnicity and deprivation-quintile
distributions.

**Data Inputs**

- `childhood_cohort_full.csv` and `tya_cohort_full.csv`.

**Outputs**

- In-notebook diagnostic-subgroup bar charts, combined cohort summary tables, and
	ethnicity and quintile pie charts.
- No saved dataset.

**Key considerations**

- The notebook assumes the prepared cohort files are already available at the
	configured intermediate-data location.
- Summary metrics are patient-level even though the input can contain repeated
	records for a patient.

### `cohort_characterisation_aml.ipynb`

Focuses on acute myeloid leukaemia (AML) patients within the prepared childhood and
TYA cohorts. It describes demographics, deprivation, treatments, trial regimens,
and survival stratified by the number of treatment categories.

**Data Inputs**

- `childhood_cohort_full.csv` and `tya_cohort_full.csv`.
- The raw `rtds_exposure` Simulacrum table, joined to enrich radiotherapy data.

**Outputs**

- In-notebook AML cohort summary tables, pie charts, treatment count and
	combination summaries, clinical-trial summaries, and Kaplan-Meier plots.
- Treatment-stratified KM outputs: multi-curve plots, numbers-at-risk tables,
	censoring percentages, median survival, and 1-, 3-, and 5-year survival estimates.
- No saved dataset.

**Key considerations**

- AML is selected by the `Diagnostic sub group` label
	`"(b) Acute myeloid leukaemias"`; this depends on the upstream NDRS
	classification output.
- The survival preparation removes or reports invalid death-status/date and
	treatment-timing records, then collapses to one row per patient. Its output is
	specific to treatment-count survival stratification and should not be reused as a
	general row-level cohort.
- The KM treatment groups are zero treatments, one treatment, and two or more
	treatment categories. Treatment counts represent unique treatment categories per
	patient, not the number of treatment events.

## Exploratory Notebook

### `multiple_tumour_counts.ipynb`

Prints tumour multiplicity summaries for all cancer patients, CTYA patients, and
childhood patients.

**Data Inputs**

- `core_and_rtds_full_data.csv` and `sact_full_data.csv`; only the core/RTDS
	dataset is used for the reported tumour counts.

**Outputs**

- Printed counts of patients without tumour IDs, tumour counts per patient, and
	overall patient/tumour totals for each requested age group.
- No saved dataset.

**Key considerations**

- This notebook is a diagnostic step for assessing the consequences of the
	multiple-tumour exclusion used by the cohort-definition and completeness
	workflows.
