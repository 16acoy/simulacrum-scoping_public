import pandas as pd
import numpy as np
from simulacrum_scoping import cohort_analysis
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter


def add_at_risk_counts_compat(kmfs, ax, labels):
    """Add at-risk counts table to a Kaplan-Meier plot figure for multiple cohorts.

    Args:
        kmfs (list): List of KaplanMeierFitter objects for each cohort.
        ax (matplotlib.axes.Axes): Axes object of the Kaplan-Meier plot.
        labels (list): List of labels for each cohort.
    Returns:
        None (modifies the plot in place)
    """
    ticks = ax.get_xticks()
    ticks = ticks[ticks >= 0]
    counts_by_cohort = []

    for kmf in kmfs:
        counts = []
        for tick in ticks:
            table_slice = kmf.event_table.loc[:tick]
            if table_slice.empty:
                counts.append(0)
            else:
                last_row = table_slice.iloc[-1]
                counts.append(int(last_row["at_risk"] - last_row["removed"]))
        counts_by_cohort.append(counts)

    ax.table(
        cellText=counts_by_cohort,
        rowLabels=labels,
        colLabels=[str(int(tick)) for tick in ticks],
        cellLoc="center",
        rowLoc="center",
        bbox=[0, -0.50, 1, 0.25],
    )


def survival_data_processing(aml_cohort_in):
    """Process the AML cohort data for survival analysis, including data quality checks and calculating number of treatments received per patient.
    NOTE: This function is designed to be used for stratification by treatment number and so collapses to patient-level in a way specific to that task. Take care if using this function for different purposes.

    Args:
        aml_cohort_in (pd.DataFrame): Input AML cohort data.

    Returns:
        aml_cohort (pd.DataFrame): Processed AML cohort data.
        overall_last_vital_status_date (pd.Timestamp): Latest VITALSTATUSDATE in the cohort.
    """

    aml_cohort = aml_cohort_in.copy()
    aml_cohort["VITALSTATUSDATE"] = pd.to_datetime(aml_cohort["VITALSTATUSDATE"])
    aml_cohort["DIAGNOSISDATEBEST"] = pd.to_datetime(aml_cohort["DIAGNOSISDATEBEST"])
    aml_cohort["START_DATE_OF_REGIMEN"] = pd.to_datetime(
        aml_cohort["START_DATE_OF_REGIMEN"]
    )
    aml_cohort["EARLIESTCLINAPPROPDATE"] = pd.to_datetime(
        aml_cohort["EARLIESTCLINAPPROPDATE"]
    )
    aml_cohort["DATE_FIRST_SURGERY"] = pd.to_datetime(aml_cohort["DATE_FIRST_SURGERY"])

    # Get latest VITALSTATUSDATE in data
    overall_last_vital_status_date = aml_cohort["VITALSTATUSDATE"].max()  ##2022-07-05
    print(f"Latest VITALSTATUSDATE in data: {overall_last_vital_status_date}")

    # /////////////////////////
    # Data quality checks
    # /////////////////////////

    # Remove any patients with invalid death status + report number dropped
    print(
        f"\nNumber of patients before removing invalid death status: {aml_cohort['PATIENTID'].nunique()}"
    )
    died_invalid = aml_cohort[aml_cohort["VITALSTATUS"].isin(["D4", "D5"])].index
    aml_cohort = aml_cohort.drop(died_invalid)
    print(
        f"Number of patients after removing invalid death status (D4, D5): {aml_cohort['PATIENTID'].nunique()}"
    )

    # Check for any null VITALSTATUSDATE or VITALSTATUS and report
    null_vitalstatusdate = aml_cohort[aml_cohort["VITALSTATUSDATE"].isnull()]
    null_vitalstatus = aml_cohort[aml_cohort["VITALSTATUS"].isnull()]
    print(
        f"Number of patients with null VITALSTATUSDATE: {null_vitalstatusdate['PATIENTID'].nunique()}"
    )
    print(
        f"Number of patients with null VITALSTATUS: {null_vitalstatus['PATIENTID'].nunique()}"
    )
    # Remove patients with null VITALSTATUSDATE or VITALSTATUS
    aml_cohort = aml_cohort.drop(null_vitalstatusdate.index)
    aml_cohort = aml_cohort.drop(null_vitalstatus.index)

    # Check that treatment occurs after diagnosis and before death (if applicable)
    diagnosis_date = aml_cohort["DIAGNOSISDATEBEST"]
    sact_before_diagnosis = aml_cohort[
        aml_cohort["START_DATE_OF_REGIMEN"] < diagnosis_date
    ]
    sact_after_death = aml_cohort[
        (aml_cohort["VITALSTATUS"] == "D")
        & (aml_cohort["START_DATE_OF_REGIMEN"] > aml_cohort["VITALSTATUSDATE"])
    ]

    radiotherapy_before_diagnosis = aml_cohort[
        aml_cohort["EARLIESTCLINAPPROPDATE"] < diagnosis_date
    ]
    radiotherapy_after_death = aml_cohort[
        (aml_cohort["VITALSTATUS"] == "D")
        & (aml_cohort["EARLIESTCLINAPPROPDATE"] > aml_cohort["VITALSTATUSDATE"])
    ]

    surgery_before_diagnosis = aml_cohort[
        aml_cohort["DATE_FIRST_SURGERY"] < diagnosis_date
    ]
    surgery_after_death = aml_cohort[
        (aml_cohort["VITALSTATUS"] == "D")
        & (aml_cohort["DATE_FIRST_SURGERY"] > aml_cohort["VITALSTATUSDATE"])
    ]

    print(
        f"Number of SACT regimens before diagnosis: {sact_before_diagnosis['MERGED_REGIMEN_ID'].nunique()}"
    )
    print(
        f"Number of SACT regimens after death: {sact_after_death['MERGED_REGIMEN_ID'].nunique()}"
    )
    print(
        f"Number of Radiotherapy prescriptions before diagnosis: {radiotherapy_before_diagnosis['PRESCRIPTIONID'].nunique()}"
    )
    print(
        f"Number of Radiotherapy prescriptions after death: {radiotherapy_after_death['PRESCRIPTIONID'].nunique()}"
    )
    print(
        f"Number of Surgery patients before diagnosis: {surgery_before_diagnosis['PATIENTID'].nunique()}"
    )
    print(
        f"Number of Surgery patients after death: {surgery_after_death['PATIENTID'].nunique()}"
    )

    # Remove records with treatment before diagnosis or after death (might not remove the whole patient, just the problematic treatment rows)
    indices_to_remove = (
        sact_before_diagnosis.index.union(sact_after_death.index)
        .union(radiotherapy_before_diagnosis.index)
        .union(radiotherapy_after_death.index)
        .union(surgery_before_diagnosis.index)
        .union(surgery_after_death.index)
    )
    aml_cohort = aml_cohort.drop(indices_to_remove)

    # NOTE - Cannot check that diagnosis is after birth and before death as no DOB information available in the data.

    # Where a patient dies on the date of diagnosis, these patients have one day added to the recorded date of death
    aml_cohort.loc[
        (aml_cohort["VITALSTATUS"] == "D")
        & (aml_cohort["VITALSTATUSDATE"] == aml_cohort["DIAGNOSISDATEBEST"]),
        "VITALSTATUSDATE",
    ] += pd.Timedelta(days=1)

    # Report and remove number of D3 cases (death before diagnosis so would have a negative survival time)
    num_d3_cases = aml_cohort[aml_cohort["VITALSTATUS"].isin(["D3"])].shape[0]
    print(f"Number of D3 cases (death before diagnosis): {num_d3_cases}")
    aml_cohort = aml_cohort[~aml_cohort["VITALSTATUS"].isin(["D3"])]

    print(
        f"FINAL COHORT SIZE AFTER DATA QUALITY CHECKS: {aml_cohort['PATIENTID'].nunique()} patients"
    )

    # //////////////////////////
    # Get num of treatments at patient level
    # ////////////////////////

    treatment_lists = aml_cohort.groupby("PATIENTID").agg(
        {
            "RT_CATEGORY": lambda x: list(x.dropna().unique()),
            "SACT_CATEGORY": lambda x: list(x.dropna().unique()),
            "SURGERY_CATEGORY": lambda x: list(x.dropna().unique()),
        }
    )

    treatment_full_list = treatment_lists.apply(
        cohort_analysis.combine_treatment_categories, axis=1
    )
    treatment_num_df = pd.DataFrame(
        {
            "PATIENTID": treatment_full_list.index,
            "Treatment Categories": treatment_full_list.values,
        }
    )
    treatment_num_df["Num treatments"] = treatment_full_list.apply(len).to_numpy()

    # Join to patient-level version of aml_cohort where the first record for each
    patient_level_aml_cohort = aml_cohort.drop_duplicates(subset="PATIENTID")
    patient_level_aml_cohort = patient_level_aml_cohort.merge(
        treatment_num_df, on="PATIENTID", how="left"
    )
    # NOTE - This cohort data should not be used for any analyses that are not patient-level, as it will only contain the first record for each patient and will not be representative of the full cohort data.

    return patient_level_aml_cohort, overall_last_vital_status_date


def kaplan_meier_analysis(aml_cohorts_in, overall_last_vital_status_date):
    """Perform Kaplan-Meier survival analysis on one or more AML cohorts, stratified by treatment count. Prints summary statistics and plots survival curves with at-risk table.

    Args:
        aml_cohorts_in (pd.DataFrame or list of pd.DataFrame): One or more AML cohorts to analyze.
        overall_last_vital_status_date (pd.Timestamp): Latest VITALSTATUSDATE in the cohort.

    Returns:
        None (prints summary statistics and plots survival curves)
    """
    if isinstance(aml_cohorts_in, pd.DataFrame):
        aml_cohorts_in = [aml_cohorts_in]

    labels = ["0 treatments", "1 treatment", "2+ treatments"]
    kmfs = []
    active_labels = []
    censoring_summaries = []

    for cohort_index, aml_cohort_in in enumerate(aml_cohorts_in):
        aml_cohort = aml_cohort_in.copy()
        if aml_cohort.empty:
            continue

        #####################
        # Set event codes and end dates for survival analysis
        #####################

        # Died patients
        died_index = aml_cohort[aml_cohort["VITALSTATUS"].isin(["D"])].index
        aml_cohort.loc[died_index, "event_code"] = 1
        aml_cohort.loc[died_index, "end_date"] = aml_cohort.loc[
            died_index, "VITALSTATUSDATE"
        ]

        # Alive patients
        alive_index = aml_cohort[aml_cohort["VITALSTATUS"].isin(["A"])].index
        aml_cohort.loc[alive_index, "end_date"] = overall_last_vital_status_date
        aml_cohort.loc[alive_index, "event_code"] = 0

        # Embarked patients
        embarked_index = aml_cohort[
            aml_cohort["VITALSTATUS"].isin(["X", "X2", "X4", "X5"])
        ].index
        aml_cohort.loc[embarked_index, "end_date"] = aml_cohort.loc[
            embarked_index, "VITALSTATUSDATE"
        ]
        aml_cohort.loc[embarked_index, "event_code"] = 0

        # NOTE - We set alive patients to overall end, but embarked patients to their last VITALSTATUSDATE
        # because embarked patients are likely to have a much longer unknown event gap than alive ones

        # Calculate survival time in days for each patient
        aml_cohort["end_date"] = pd.to_datetime(aml_cohort["end_date"])
        aml_cohort["survival_time_days"] = (
            aml_cohort["end_date"] - aml_cohort["DIAGNOSISDATEBEST"]
        ).dt.days

        # Calculate number of censored patients and total patients for this cohort
        censored_count = (aml_cohort["event_code"] == 0).sum()
        total_count = len(aml_cohort)
        censoring_summaries.append((censored_count, total_count))

        ############################
        # Fit Kaplan-Meier model for this sub-cohort
        ############################

        kmf = KaplanMeierFitter()
        kmf.fit(aml_cohort["survival_time_days"], aml_cohort["event_code"])
        kmfs.append(kmf)
        active_labels.append(labels[cohort_index])

    if not kmfs:
        print("No non-empty subcohorts available for Kaplan-Meier analysis.")
        return

    # Plot Kaplan-Meier survival curves and at-risk table for all sub-cohorts on one graph
    fig, ax = plt.subplots()
    for kmf, label in zip(kmfs, active_labels):
        kmf.plot_survival_function(ax=ax, label=label)

    ax.set_xlim(left=0)
    for year_days in np.arange(365, ax.get_xlim()[1] + 1, 365):
        ax.axvline(year_days, color="red", linestyle=":", linewidth=1)
    add_at_risk_counts_compat(kmfs, ax=ax, labels=active_labels)
    ax.set_title("Kaplan-Meier Survival Curves by Treatment Count")
    ax.set_xlabel("Time from diagnosis (days)")
    ax.set_ylabel("Survival Probability")
    fig.tight_layout()
    fig.subplots_adjust(bottom=0.38)
    plt.show()

    # Print summary statistics for each sub-cohort
    for kmf, label, (censored_count, total_count) in zip(
        kmfs, active_labels, censoring_summaries
    ):
        censored_percentage = censored_count / total_count * 100
        print(
            f"\n{label} censored: {censored_count}/{total_count} "
            f"({censored_percentage:.1f}%)"
        )

        if kmf.median_survival_time_ != np.inf:
            print(
                f"{label} median survival time (days): {kmf.median_survival_time_:.1f}"
            )
        else:
            print(f"{label} median survival time not reached.")

        for years, days in [(1, 365), (3, 3 * 365), (5, 5 * 365)]:
            survival_probability = kmf.predict(days)
            print(
                f"{label}, {years}-year survival probability: "
                f"{survival_probability:.3f} ({survival_probability * 100:.1f}%)"
            )
