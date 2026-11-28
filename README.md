# README

Exploring the Simulacrum simulated dataset to scope the structure, content and potential utility of NDRS data for Childhood Cancer research needs within LifeArc (student project).

## Development Setup

### Prerequisites

- `git>=2.28.0` — source code version control.
- `uv>=0.7.0` — dependency and Python environment management.
- `just` — task automation.
- `docker` — (optional) for Dev Containers.

1. Install `uv`
   ```bash
   # On macOS and Linux
   curl -LsSf https://astral.sh/uv/install.sh | sh
   ```

   or

   ```powershell
   # On Windows
   powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"
   ```

2. Install `just` (via uv)
   ```bash
   uv tool install rust-just
   ```

3. (Optional) Install [Docker Engine][docker-engine-install]. Only required if using Dev Containers.
   - For Dev Containers in VS Code, install the "Dev Containers" extension.

> [!IMPORTANT]
> **Docker Engine** is free for commercial use under the [Apache 2.0 license][docker-engine-license].
> It is available as a standalone piece of software for Linux-based OS.
> If obtained via **Docker Desktop** (Linux, Windows, macOS), a separate stricter [license][docker-desktop-license] applies.

### Initial Setup

1. Clone this repo and enter the directory
   ```bash
   git clone https://github.com/DataScience-LA/simulacrum-scoping
   cd simulacrum-scoping
   ```

2. Create and populate your environment file
   ```bash
   cp .env.sample .env
   ```
   Then set:
   - `GIT_USER` with your name
   - `GIT_EMAIL` with your email

3. Set up the Python dev environment

   Choose one of the following approaches:

   **Option A: Local development**
   ```bash
   uv sync --group dev
   ```
   The `dev` group installs developer tooling in addition to runtime dependencies.

   **Option B: Dev Container development** (requires Docker)
   - Install VS Code "Dev Containers" extension.
   - Press `Ctrl + Shift + P` and run `Dev Containers: Rebuild and Reopen in Container`.
   - The initial image build may take several minutes.

4. Install and validate `pre-commit` hooks
   ```bash
   just pre-commit-install
   just pre-commit --all-files
   ```

## Documentation

Detailed documentation about the out-of-the-box features of this project
is available on the `kickstart-python` [GitHub pages][template-gh-page-home].

The main codebase implemented in this project repo falls within the `src/simulacrum_scoping` and `analysis` directories. 

`src/simulacrum_scoping` contains package code with the bulk of underlying functionality for data loading, processing, and a range of desired analyses. There is a separate detailed `README` within the directory for further information.

`analysis` contains Jupyter notebooks for preparing Simulacrum datasets, defining cohorts, assessing data quality, and analysing cohorts, as described in the Project Documentation file. There is a separate detailed `README` within the directory for further information.

The notebooks import and call most functions from the package to ensure reproducbility and reduce redundancy.


## Project Organization

```
simulacrum-scoping
├── .devcontainer
│   └── devcontainer.json           <- Dev Container configuration.
│
├── .github                         <- GitHub configuration files.
│   ├── CODEOWNERS                  <- Code owners configuration.
│   ├── dependabot.yml              <- Dependabot configuration.
│   └── workflows                   <- Collection of GitHub CI/CD workflows.
│
├── analysis                        <- Jupyter notebooks & procedural programming.
│                                      Use a padded number for ordering and
│                                      short `-` delimited description, e.g.
│                                      `001-initial-data-exploration.ipynb`.
│
├── justfile                        <- Top-level just tasks configuration.
├── tasks                           <- Collection of just task recipes.
│   ├── bump.just                   <- Tasks for managing the projects semantic version.
│   ├── clean.just                  <- Cache and temp files clean tasks.
│   ├── commit.just                 <- Git commit related tasks.
│   ├── doc.just                    <- Sphinx docs related tasks.
│   ├── docker.just                 <- Docker related tasks.
│   └── init.just                   <- Tasks for project initialisation.
│
├── .env.sample                     <- Example ".env" file for local development.
├── .gitignore                      <- Top-level git ignore configuration.
├── .pre-commit-config.yaml         <- Pre-commit hooks configuration.
├── .python-version                 <- Pin the virtual environment Python version.
├── LICENSE                         <- Project license.
├── pyproject.toml                  <- Project packaging, dependencies, and tool configuration.
│                                      Where possible users should store configuration settings in here.
├── README.md                       <- The top-level README for developers using this project.
└── VERSION                         <- Package version source of truth.
```



## Data Guide

Raw data (and corresponding documents) were downloaded from the Simulacrum website, and saved as simulacrum_v2.1.0 in SharePoint. Table schemas are available on the website too. 

Simulacrum contains 1995570 tumour rows. These form a 1:many relationship with patient rows (ie. One patient can have many tumours), and in the Simulacrum dataset there are no orphan patient or tumour records, ie. all records have at least one match between the patient and tumour table (however when using on NDRS data, this may not be the case). 

Other tables generally have less coverage, so the tables need joining carefully to create one large Dataframe - this is pre-computed to allow easier further analysis, in analysis/table_join.ipynb, and saved to the 'Intermediate datasets' directory in SharePoint.

Due to memory/compute constraints, 2 partially joined intermediate datasets are saved separately, and have to be joined if used in further analysis. A function is written for this. There is also a pre-joined full dataset, but this is not recommended to use due to slow loading times.

**Raw Simulacrum tables:**

*Use these datasets when*: You want to implement custom joining logic, or check whether data tables have the expected completeness or relationships.
- Table schema and further information available on the Simulacrum website.

**Full Simulacrum datasets:**

*Use these datasets when*: You want access to all patients in Simulacrum, and don't want to implement/customise full table joining logic. You MUST handle patients with multiple tumours, before using data from these datasets, eg. by using the remove_multiple_tumour_patients() function in src/simulacrum_scoping/cohort_extraction.py. This must be done before splitting up the data (as the multiple tumours per patient may exist across eg. childhood and adult cohorts). See Project Documentation -> Patients with multiple tumours for rationale.

- core_and_rtds_full_data.csv - Contains data from tables: av_patient, av_tumour, av_gene, rtds_episode, and rtds_prescription 

- sact_full_data.csv - Contains data from tables sact_regimen, sact_cycle, sact_drug_detail, and sact_outcome

- simulacrum_full_data.csv - Contains data from tables av_patient, av_tumour, av_gene, rtds_episode, rtds_prescription, sact_regimen, sact_cycle, sact_drug_detail, and sact_outcome. NOT recommended for use.

The 2 types of intermediate tables should be joined/merged using a method equivalent to

```all_data = core_and_rtds.merge(sact, left_on="PATIENTID", right_on = "ENCORE_PATIENT_ID", how="left")```

but only with the required subset of data from each table, to avoid slow computation when joining. This is implemented as a function (join_intermediate_datasets()) in src/simulacrum_scoping/data_loading.py.

Simulacrum table `rtds_exposure` was not included in the joins, as it was believed to not provide much worthwhile information for analysis in most cases. This can easily be later joined, using the schema on the Simulacrum website, if required.
Table `rtds_combined` is also not joined, as this is derived from the other rtds tables.

**Childhood Cancer cohorted datasets:**


*Use these datasets when*: You want to analyse data from CTYA patients only, where patients with multiple tumours have been removed and diagnostic subgroups have been assigned from the NDRS classification.

- childhood_cohort_full.csv  - Contains all Simulacrum tables (except rtds_exposure) joined using the method above, and then cohorted using the cohort definition process defined in analysis/cohort_definition_14.ipynb

- tya_cohort_full.csv - Contains all Simulacrum tables (except rtds_exposure) joined using the method above, and then cohorted using the cohort definition process defined in analysis/cohort_definition_25.ipynb. 

Both datasets include 4 extra fields:  Diagnostic group, Diagnostic sub group, group_level, all_cancer_groups. These are added in the cohort definition process to speed up access to cancer group classifications when using the intermediate data.
Both datasets may have multiple rows per patient - each row corresponds to a different sub group that the cancer has been identified to be part of. When performing analysis, only the correct rows should be used (ie. By using PATIENTID.unique).

`cohort_definition_adult.ipynb` crashed due to a memory error when joining intermediate datasets and attempting to classify tumours into diagnostic groups, so this notebook was deleted and hence there is no `adult_cohort_full.csv` (or variable_completeness_adult.ipynb). If analysis needs to be done on a cohort including adults, modifications will need to be made to the joining and/or classification code to make it more memory efficient, or use a system with higher memory capacity.

[docker-engine-install]: https://docs.docker.com/engine/install/
[docker-engine-license]: https://github.com/moby/moby/blob/master/LICENSE
[docker-desktop-license]: https://docs.docker.com/subscription/desktop-license/
[template-gh-page-home]: https://datascience-la.github.io/kickstart-python
[template-docs-tutorial]: https://datascience-la.github.io/kickstart-python/features/documenting-your-project/
[sphinx-github]: https://github.com/sphinx-doc/sphinx
[gh-pages-workflow]: .github/workflows/gh-pages.yml
[project-gh-page-home]: https://datascience-la.github.io/simulacrum-scoping
