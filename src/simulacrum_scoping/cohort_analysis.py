import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from simulacrum_scoping import cc_classification_processing, data_loading


def plot_diagnostic_sub_group_counts(df, cohort_type):
    """Plot horizontal bar chart of diagnostic sub group counts for the specified cohort type.

    Args:
        df (pd.DataFrame): The dataset containing patient and tumour information.
        cohort_type (str): The cohort type, either 'childhood' or 'tya'.
    Returns:
        None
    """
    # Get rows with diagnostic sub group not in parent classes
    parent_classes = cc_classification_processing.ndrs_parent_classes
    bottom_level_rows = df[~df["Diagnostic sub group"].isin(parent_classes)]

    # Fill nans in Diagnostic sub group with diagnostic group value (Retinoblastoma)
    bottom_level_rows.fillna(
        {"Diagnostic sub group": bottom_level_rows["Diagnostic group"]}, inplace=True
    )

    print(
        f"Number of patients shown in {cohort_type} cohort: {bottom_level_rows.drop_duplicates(subset='PATIENTID')['Diagnostic sub group'].count()}"
    )

    # Drop dupes on same patientid AND diagnostic sub group, only left with dupes from diff groups then
    bottom_level_rows = bottom_level_rows.drop_duplicates(
        subset=["PATIENTID", "Diagnostic sub group"]
    )

    # Plot horizontal bar chart of diagnostic sub group counts
    diagnostic_sub_group_counts = bottom_level_rows[
        "Diagnostic sub group"
    ].value_counts()
    fig, ax = plt.subplots(figsize=(25, 20))
    diagnostic_sub_group_counts.plot.barh(
        ax=ax, title=f"{cohort_type} Cohort Diagnostic Sub Groups"
    )
    plt.show()
    plt.close(fig)


def _fmt_count_pct(count, denom):
    """Format count and percentage for display in summary table.

    Args:
        count (int): The count of items.
        denom (int): The total number of items.

    Returns:
        str: Formatted string as "count (percentage%)".
    """
    if denom == 0:
        return "0 (0.0%)"
    return f"{count} ({(count / denom) * 100:.1f}%)"


def build_cohort_summary_table(df, cohort_label):
    """Build a summary table for the specified cohort, aggregating patient-level metrics by diagnostic sub group.

    Args:
        df (pd.DataFrame): The dataset containing patient and tumour information.
        cohort_label (str): The label for the cohort.

    Returns:
        pd.DataFrame: The summary table.
    """
    parent_classes = cc_classification_processing.ndrs_parent_classes

    working = df.copy()
    working["Diagnostic sub group"] = working["Diagnostic sub group"].fillna(
        working["Diagnostic group"]
    )
    working = working[~working["Diagnostic sub group"].isin(parent_classes)].copy()

    def _derive_sex_bucket(group):
        """Derive a sex bucket for the group based on the GENDER values present. If both male and female are present, return "other". If only one is present, return that gender. If neither is present, return "other".

        Args:
            group (pd.DataFrame): The group of rows corresponding to a single patient and diagnostic sub group.

        Returns:
            str: The sex bucket for the group ("male", "female", or "other").
        """
        gender_values = set(group["GENDER"].dropna().astype(str).str.upper())
        has_female = any(v in {"2", "F", "FEMALE"} for v in gender_values)
        has_male = any(v in {"1", "M", "MALE"} for v in gender_values)

        if has_female and not has_male:
            return "female"
        if has_male and not has_female:
            return "male"
        return "other"

    def _per_patient_subgroup(group):
        """Calculate patient-level metrics for a given diagnostic sub group and patient.

        Args:
            group (pd.DataFrame): The group of rows corresponding to a single patient and diagnostic sub group.

        Returns:
            pd.Series: A series containing patient-level metrics.
        """
        diagnostic_group = group["Diagnostic group"].iloc[0]
        sex_bucket = _derive_sex_bucket(group)

        # Define having SACT as at least one regimen record with a MERGED_REGIMEN_ID
        has_sact = group["MERGED_REGIMEN_ID"].notna().any()

        # Define having radiotherapy as at least one non-null prescription id OR at least one ["CHEMO_RADIATION"] == 'Y'
        has_radio = (
            group["PRESCRIPTIONID"].notna().any()
            or (group["CHEMO_RADIATION"] == "Y").any()
        )

        # Define having a gene tested as at least one non-null gene with positive test count.
        count_tests = pd.to_numeric(group["COUNT_TESTS"], errors="coerce")
        has_gene = group["GENEID"].notna().any() and (count_tests > 0).any()

        age_values = pd.to_numeric(group["AGE"], errors="coerce")
        age = age_values.dropna().iloc[0] if age_values.notna().any() else float("nan")

        return pd.Series(
            {
                "diagnostic_group": diagnostic_group,
                "sex_bucket": sex_bucket,
                "has_sact": has_sact,
                "has_radio": has_radio,
                "has_both": has_sact and has_radio,
                "has_gene": has_gene,
                "age": age,
            }
        )

    # Define metric calculations for columns and apply to every row in diagnostic group.
    # Collapse to one row per patient + diagnostic subgroup for patient-level metrics.
    patient_level = (
        working.groupby(["Diagnostic sub group", "PATIENTID"], as_index=False)
        .apply(_per_patient_subgroup)
        .reset_index(drop=True)
    )

    # Cohort-level patient table for the overall summary row.
    overall_patient_level = (
        df.groupby("PATIENTID", as_index=False)
        .apply(_per_patient_subgroup)
        .reset_index(drop=True)
    )

    total_cohort_patients = df["PATIENTID"].nunique()

    def _build_row(row_label, diagnostic_group, grp, denom_for_cohort_pct):
        """Build a summary row for a given diagnostic sub group.

        Args:
            row_label (str): The label for the row.
            diagnostic_group (str): The diagnostic group name.
            grp (pd.DataFrame): The patient-level data for the diagnostic sub group.
            denom_for_cohort_pct (int): The denominator for calculating cohort percentages.

        Returns:
            dict: A dictionary representing the summary row.
        """
        n_patients = grp["PATIENTID"].nunique()
        n_female = int((grp["sex_bucket"] == "female").sum())
        n_male = int((grp["sex_bucket"] == "male").sum())
        n_other = int((grp["sex_bucket"] == "other").sum())

        female_pct = (n_female / n_patients * 100) if n_patients else 0
        male_pct = (n_male / n_patients * 100) if n_patients else 0
        other_pct = (n_other / n_patients * 100) if n_patients else 0

        n_sact = int(grp["has_sact"].sum())
        n_radio = int(grp["has_radio"].sum())
        n_both = int(grp["has_both"].sum())
        n_gene = int(grp["has_gene"].sum())

        mean_age = grp["age"].mean()

        return {
            "Diagnostic Group": diagnostic_group,
            "Diagnostic Sub Group": row_label,
            "Num patients (% of cohort)": _fmt_count_pct(
                n_patients, denom_for_cohort_pct
            ),
            "Num females:num males:num other (%females/%males/%other)": f"{n_female}:{n_male}:{n_other} ({female_pct:.1f}%/{male_pct:.1f}%/{other_pct:.1f}%)",
            "Mean age at diagnosis": f"{mean_age:.1f}" if pd.notna(mean_age) else "NA",
            "Num has had SACT (%)": _fmt_count_pct(n_sact, n_patients),
            "Num has had radio (%)": _fmt_count_pct(n_radio, n_patients),
            "Num has had both (%)": _fmt_count_pct(n_both, n_patients),
            "Num with 1+ gene tested (%)": _fmt_count_pct(n_gene, n_patients),
        }

    # Create row in summary table for each diagnostic sub group by aggregating patient-level metrics.
    rows = []
    for sub_group, grp in patient_level.groupby("Diagnostic sub group", sort=True):
        diagnostic_group = grp["diagnostic_group"].iloc[0]
        rows.append(_build_row(sub_group, diagnostic_group, grp, total_cohort_patients))

    # Add overall cohort summary row at the end.
    rows.append(
        _build_row(
            "Overall cohort",
            "Overall cohort",
            overall_patient_level,
            total_cohort_patients,
        )
    )

    summary = pd.DataFrame(rows)
    # Keep diagnostic subgroup as index so cohort tables can align side-by-side.
    summary = summary.set_index("Diagnostic Sub Group")

    # Multi-level columns to match the requested table layout.
    summary.columns = pd.MultiIndex.from_tuples(
        [(cohort_label, col) for col in summary.columns]
    )

    return summary


def combine_summary_tables(df1, df2, names=["Childhood", "TYA"]):
    """Combine two summary tables side-by-side for comparison.

    Args:
        df1 (pd.DataFrame): The first summary table.
        df2 (pd.DataFrame): The second summary table.
        names (list): List of names for the two cohorts.

    Returns:
        pd.DataFrame: The combined summary table.
    """
    combined_summary_table = pd.concat([df1, df2], axis=1)

    # Put diagnostic subgroup back as a visible first column.
    combined_summary_table = combined_summary_table.reset_index()
    combined_summary_table.columns = pd.MultiIndex.from_tuples(
        [("", "Diagnostic Sub Group")] + list(combined_summary_table.columns[1:])
    )

    # Replace missing subgroup values (present in one cohort only) for cleaner display.
    combined_summary_table = combined_summary_table.fillna("-")

    # Order by diagnostic group and then diagnostic sub group.
    group_1_col = (names[0], "Diagnostic Group")
    group_2_col = (names[1], "Diagnostic Group")
    subgroup_col = ("", "Diagnostic Sub Group")

    sort_group = combined_summary_table[group_1_col]
    if group_2_col in combined_summary_table.columns:
        sort_group = sort_group.where(
            sort_group != "-", combined_summary_table[group_2_col]
        )

    sort_code = (
        sort_group.str.split().str[0].map(cc_classification_processing.class_order_map)
    )
    sort_code = sort_code.fillna(999)

    combined_summary_table = combined_summary_table.assign(_sort_group=sort_code)
    combined_summary_table = combined_summary_table.sort_values(
        by=["_sort_group", subgroup_col]
    )
    combined_summary_table = combined_summary_table.drop(columns=["_sort_group"])

    return combined_summary_table


##########################
# PIE CHART FUNCTIONS
##########################


def _normalise_lookup_description(value):
    """Normalise the description value returned from a lookup helper function to ensure consistent handling of different return types.
    Args:
        value: The value returned from a lookup helper function.

    Returns:
        The normalized description value.
    """
    # Lookup helper may return scalar, Series, list, or None.
    if isinstance(value, pd.Series):
        return value.iloc[0] if not value.empty else None
    if isinstance(value, (list, tuple)):
        return value[0] if len(value) > 0 else None
    return value


def _build_lookup_label(table_name, column_name, code, missing_label="Missing"):
    """Build a label for a given code in a Simulacrum table, using the lookup table to get the corresponding description.
    Args:
        table_name (str): The name of the Simulacrum table.
        column_name (str): The name of the column in the table.
        code: The code for which to build the label.
        missing_label (str): The label to use for missing values.

    Returns:
        str: The label for the given code.
    """
    if pd.isna(code):
        return missing_label

    description = data_loading.get_lookup_values(
        table_name, column_name, single_value=code
    )
    description = _normalise_lookup_description(description)

    if description is None or pd.isna(description) or str(description).strip() == "":
        return str(code)

    return f"{code}: {description}"


def _default_label(value, missing_label="Missing"):
    return missing_label if pd.isna(value) else str(value)


def _is_label_lookup_other_category(label):
    """Determine if a label corresponds to an "Any other ..." or exact "Other" category from a lookup table.

    Args:
        label (str): The label to check.

    Returns:
        bool: True if the label corresponds to an "Any other ..." or exact "Other" category, False otherwise.
    """
    # Keep official lookup-defined "Any other ..." and exact "Other" categories separate from synthetic grouping.
    description = label.split(": ", 1)[1] if ": " in label else label
    description_norm = str(description).strip().lower()
    return description_norm.startswith("any other ") or description_norm == "other"


def _value_counts_by_label(df, variable, label_fn=None):
    """Get the raw and labeled value counts for a given variable in a DataFrame, using a specified labeling function.
    Args:
        df (pd.DataFrame): The DataFrame containing the data.
        variable (str): The variable/column name for which to get value counts.
        label_fn (callable, optional): A function to generate labels for the values. Defaults to None.

    Returns:
        tuple: A tuple containing raw value counts and labeled value counts.
    """
    patients_df = df.drop_duplicates(subset="PATIENTID")
    raw_counts = patients_df[variable].value_counts(dropna=False)

    if label_fn is None:
        label_fn = _default_label

    labeled_counts = raw_counts.copy()
    labeled_counts.index = [label_fn(value) for value in labeled_counts.index]
    return raw_counts, labeled_counts


def _combine_small_categories(
    counts, min_pct=0.005, protect_small_fn=None, combined_label=None
):
    """Combine small categories in a value counts Series into a single "Combined" category, while optionally protecting certain small categories from being combined.

    Args:
        counts (pd.Series): The value counts Series.
        min_pct (float): The minimum proportion threshold for combining small categories.
        protect_small_fn (callable, optional): A function to protect certain small categories from being combined.
        combined_label (str, optional): The label for the combined category.

    Returns:
        pd.Series: The updated value counts Series with small categories combined.
    """
    total = counts.sum()
    if total == 0:
        return counts

    if combined_label is None:
        combined_label = f"Combined (<{min_pct * 100:.1f}%)"

    proportions = counts / total
    keep = counts[proportions >= min_pct]
    small = counts[proportions < min_pct]

    if protect_small_fn is not None:
        protected_small = small[[idx for idx in small.index if protect_small_fn(idx)]]
    else:
        protected_small = pd.Series(dtype=small.dtype)

    collapsible_small = small.drop(index=protected_small.index)

    if not collapsible_small.empty:
        keep.loc[combined_label] = int(collapsible_small.sum())

    keep = pd.concat([keep, protected_small])
    return keep.sort_values(ascending=False)


def _short_group_label(label, combined_label_prefix="Combined (<"):
    """Shorten a group label for display in pie charts, removing the code prefix and handling combined categories.

    Args:
        label (str): The original label.
        combined_label_prefix (str): The prefix indicating a combined category.

    Returns:
        str: The shortened label.
    """
    if str(label).startswith(combined_label_prefix):
        return "Combined"
    if ": " in str(label):
        return str(label).split(": ", 1)[1]
    return str(label)


def _build_shared_category_color_map(
    dfs,
    variable,
    min_pct=0.005,
    label_fn=None,
    protect_small_fn=None,
    combined_label=None,
    fixed_color_overrides=None,
    default_color="#cccccc",
):
    """Build a shared color map for categories across multiple DataFrames, ensuring consistent colors for the same categories.

    Args:
        dfs (list of pd.DataFrame): The list of DataFrames to consider.
        variable (str): The variable/column name for which to build the color map.
        min_pct (float): The minimum proportion threshold for combining small categories.
        label_fn (callable, optional): A function to generate labels for the values. Defaults to None.
        protect_small_fn (callable, optional): A function to protect certain small categories from being combined.
        combined_label (str, optional): The label for the combined category.
        fixed_color_overrides (dict, optional): A dictionary of label-color overrides.
        default_color (str): The default color to use for categories not in the palette.

    Returns:
        dict: A mapping from category labels to colors.
    """
    if combined_label is None:
        combined_label = f"Combined (<{min_pct * 100:.1f}%)"

    labels = set()
    for frame in dfs:
        _, labeled_counts = _value_counts_by_label(frame, variable, label_fn=label_fn)
        plot_counts = _combine_small_categories(
            labeled_counts,
            min_pct=min_pct,
            protect_small_fn=protect_small_fn,
            combined_label=combined_label,
        )
        labels.update(plot_counts.index)

    ordered_labels = sorted(label for label in labels if label != combined_label)
    if combined_label in labels:
        ordered_labels.append(combined_label)

    palette = []
    for cmap_name in ["tab20", "tab20b", "tab20c"]:
        cmap = plt.get_cmap(cmap_name)
        palette.extend([cmap(i) for i in range(cmap.N)])

    color_map = {
        label: palette[idx % len(palette)] if palette else default_color
        for idx, label in enumerate(ordered_labels)
    }

    if fixed_color_overrides:
        for label, color in fixed_color_overrides.items():
            if label in color_map:
                color_map[label] = color

    return color_map


def plot_variable_pie_chart(
    df,
    cohort_type,
    variable,
    color_map,
    min_pct=0.005,
    label_fn=None,
    protect_small_fn=None,
    combined_label=None,
    title=None,
    missing_label="Missing",
    min_label_pct_on_pie=0.03,
    figure_size=(10, 9),
    pie_radius=0.9,
):
    """Plot a pie chart for a given variable in a DataFrame, combining small categories and using a shared color map.

    Args:
        df (pd.DataFrame): The DataFrame containing the data.
        cohort_type (str): The type of cohort (e.g., "Treatment", "Control").
        variable (str): The variable/column name to plot.
        color_map (dict): A mapping from category labels to colors.
        min_pct (float): The minimum proportion threshold for combining small categories.
        label_fn (callable, optional): A function to generate labels for the values. Defaults to None.
        protect_small_fn (callable, optional): A function to protect certain small categories from being combined.
        combined_label (str, optional): The label for the combined category.
        title (str, optional): The title of the plot.
        missing_label (str): The label for missing values.

    Returns:
        None
    """
    if combined_label is None:
        combined_label = f"Combined (<{min_pct * 100:.1f}%)"

    raw_counts, labeled_counts = _value_counts_by_label(df, variable, label_fn=label_fn)

    print("Total Patients:")
    print(raw_counts.sum())

    plot_counts = _combine_small_categories(
        labeled_counts,
        min_pct=min_pct,
        protect_small_fn=protect_small_fn,
        combined_label=combined_label,
    )

    combined_categories = pd.Series(dtype="int64")
    if combined_label in plot_counts.index:
        combined_categories = labeled_counts[
            ~labeled_counts.index.isin(plot_counts.index)
        ]

    plot_total = plot_counts.sum()
    # Only show on-slice labels for sufficiently large wedges to avoid overlap.
    slice_labels = [
        _short_group_label(label)
        if (plot_total and (count / plot_total) >= min_label_pct_on_pie)
        or label == combined_label
        else ""
        for label, count in plot_counts.items()
    ]
    explode = [0.08 if label == combined_label else 0 for label in plot_counts.index]
    colors = [color_map.get(label, "#cccccc") for label in plot_counts.index]

    # Slightly reduce chart footprint and move labels outward as complexity increases.
    num_slices = len(plot_counts)
    if num_slices >= 10:
        labeldistance = 1.04
        label_fontsize = 7
    else:
        labeldistance = 0.98
        label_fontsize = 7.5

    fig, ax = plt.subplots(figsize=figure_size)
    wedges, _ = ax.pie(
        plot_counts,
        labels=slice_labels,
        colors=colors,
        autopct=None,
        radius=pie_radius,
        startangle=90,
        counterclock=False,
        labeldistance=labeldistance,
        rotatelabels=True,
        explode=explode,
        textprops={"fontsize": label_fontsize, "ha": "center", "va": "center"},
    )

    # Main legend maps every visible wedge to its count.
    main_legend_labels = [
        f"{_short_group_label(label)} ({int(count)})"
        for label, count in zip(plot_counts.index, plot_counts.values)
    ]
    main_legend = ax.legend(
        wedges,
        main_legend_labels,
        loc="upper left",
        bbox_to_anchor=(1.02, 0.95),
        frameon=False,
        title="Shown on pie",
    )
    ax.add_artist(main_legend)

    # Secondary legend lists categories collapsed into the synthetic combined bucket.
    if not combined_categories.empty:
        combined_legend_labels = [
            f"{_short_group_label(label)} ({int(count)})"
            for label, count in combined_categories.items()
        ]
        combined_handles = [
            wedges[list(plot_counts.index).index(combined_label)]
        ] * len(combined_legend_labels)
        ax.legend(
            combined_handles,
            combined_legend_labels,
            loc="upper left",
            bbox_to_anchor=(1.02, 0.40),
            frameon=False,
            title=f"{combined_label} includes",
        )

    if title is None:
        title = f"{cohort_type} Cohort {variable} Distribution"

    ax.set_title(title)
    ax.set_ylabel("")
    plt.tight_layout()
    plt.show()


def get_aml_info_legacy(aml_cohort):
    """Remove empty/multiple SACT BENCHMARK_GROUP values and print cohort summary information.
    Not used currently, as we include empty/multiple SACT cases in the data, by using categorisation.

    Args:
        aml_cohort (pd.DataFrame): The input AML cohort DataFrame.

    Returns:
        pd.DataFrame: The cleaned AML cohort DataFrame with only valid BENCHMARK_GROUP values.
    """

    # Remove rows with no BENCHMARK_GROUP value and print number of rows removed
    num_patients_before = aml_cohort["PATIENTID"].nunique()
    aml_cohort = aml_cohort[aml_cohort["BENCHMARK_GROUP"].notna()]
    num_patients_after = aml_cohort["PATIENTID"].nunique()
    num_patients_removed = num_patients_before - num_patients_after
    print(
        f"Number of patients removed due to missing BENCHMARK_GROUP: {num_patients_removed}"
    )

    # Remove patients with more than one BENCHMARK_GROUP value and print number of patients removed
    num_patients_before = aml_cohort["PATIENTID"].nunique()
    aml_cohort = aml_cohort.groupby("PATIENTID").filter(
        lambda x: len(x["BENCHMARK_GROUP"].unique()) == 1
    )
    num_patients_after = aml_cohort["PATIENTID"].nunique()
    num_patients_removed = num_patients_before - num_patients_after
    print(
        f"Number of patients removed due to multiple BENCHMARK_GROUP values: {num_patients_removed}"
    )

    print(num_patients_after)

    # Get all unique BENCHMARK_GROUP values in the AML cohort
    unique_benchmark_groups = aml_cohort["BENCHMARK_GROUP"].unique()
    print(f"Unique BENCHMARK_GROUP values in the AML cohort: {unique_benchmark_groups}")

    # Get number of patients in each BENCHMARK_GROUP value in the AML cohort
    benchmark_group_counts = (
        aml_cohort.groupby("BENCHMARK_GROUP")["PATIENTID"]
        .nunique()
        .reset_index(name="num_patients")
    )
    print("Number of patients in each BENCHMARK_GROUP value in the AML cohort:")
    print(benchmark_group_counts)

    return aml_cohort


def get_radiotherapy_category(row):
    """Get the radiotherapy category for a given row in the AML cohort DataFrame.

    Args:
        row (pd.Series): A row from the AML cohort DataFrame.

    Returns:
        str: The radiotherapy category for the given row.
    """
    # Get RTTREATMENTMODALITY value
    modality = row["RTTREATMENTMODALITY"]
    modality_label = data_loading.get_lookup_values(
        "rtds_prescription", "RTTREATMENTMODALITY", single_value=str(modality)
    )
    # Get RADIOTHERAPYBEAMTYPE
    beam_type = row["RADIOTHERAPYBEAMTYPE"]
    beam_type_label = data_loading.get_lookup_values(
        "rtds_exposure", "RADIOTHERAPYBEAMTYPE", single_value=str(beam_type)
    )

    # Check that no rows have (beam_type = 'T8' and non-null modality)
    if beam_type == "T8" and pd.notna(modality):
        print(
            f"Warning: Row with PRESCRIPTIONID {row['PRESCRIPTIONID']} has beam_type 'T8' and non-null modality '{modality}' (ie. proton therapy is incorrectly recorded as a type of photon therapy)."
        )

    # Record as proton if proton, otherwise modality_label
    if beam_type == "T8":
        category = beam_type_label
    elif pd.notna(modality):
        category = modality_label
    else:
        category = "Unknown radiotherapy"

    return category


def get_sact_category(row):
    """Get the SACT category for a given row in the AML cohort DataFrame.

    Args:
        row (pd.Series): A row from the AML cohort DataFrame.

    Returns:
        str: The SACT category for the given row.
    """
    # Get BENCHMARK_GROUP value
    benchmark_group = row["BENCHMARK_GROUP"]
    if pd.notna(benchmark_group):
        category = benchmark_group
    else:
        category = "Unknown"

    return category


def get_surgery_category(row):
    """Get the surgery category for a given row in the AML cohort DataFrame.

    Args:
        row (pd.Series): A row from the AML cohort DataFrame.

    Returns:
        str: The surgery category for the given row.
    """
    # Get DATE_FIRST_SURGERY
    date_first_surgery = row["DATE_FIRST_SURGERY"]
    # Get RADIOTHERAPYINTENT
    radiotherapy_intent = row["RADIOTHERAPYINTENT"]

    if pd.notna(date_first_surgery):
        category = "Surgery - from date"
    elif radiotherapy_intent == "1" or radiotherapy_intent == "2":
        category = "Surgery - from adjuvant/neoadjuvant radiotherapy"
    else:
        category = pd.NA  # Returns nan instead of Unknown for rows with no surgery data as no evidence of surgery at all

    return category


def get_treatment_categories_per_row(aml_cohort):
    """Returns a DataFrame with additional columns for radiotherapy, SACT and surgery categories for each row in the input DataFrame.

    Args:
        aml_cohort (pd.DataFrame): The input AML cohort DataFrame.

    Returns:
        pd.DataFrame: The input DataFrame with additional columns for radiotherapy, SACT and surgery categories.
    """

    # Get radiotherapy category for each recorded radiotherapy case
    prescription_rows = aml_cohort[aml_cohort["PRESCRIPTIONID"].notna()].index
    rt_categories = aml_cohort.loc[prescription_rows].apply(
        get_radiotherapy_category, axis=1
    )
    aml_cohort.loc[prescription_rows, "RT_CATEGORY"] = rt_categories

    # Fill radiotherapy category for any cases with a CHEMO_RADIATION indicator
    chemo_radiation_rows = aml_cohort[aml_cohort["CHEMO_RADIATION"] == "Y"].index
    aml_cohort.loc[chemo_radiation_rows, "RT_CATEGORY"] = aml_cohort.loc[
        chemo_radiation_rows, "RT_CATEGORY"
    ].fillna("Unknown radiotherapy (from CR indicator)")
    # NOTE - This fills chemo-radiation row-wise instead of patient-wise. We need to check whether this CR is already known in another row for the same patient when we aggregate later (see below).

    # Get SACT category for each patient
    sact_rows = aml_cohort[aml_cohort["MERGED_REGIMEN_ID"].notna()].index
    sact_categories = aml_cohort.loc[sact_rows].apply(get_sact_category, axis=1)
    aml_cohort.loc[sact_rows, "SACT_CATEGORY"] = sact_categories

    # Get surgery category for each patient (ALL patients as no base ID to use)
    surgery_categories = aml_cohort.apply(get_surgery_category, axis=1)
    aml_cohort["SURGERY_CATEGORY"] = surgery_categories

    return aml_cohort


def combine_treatment_categories(row, include_surgery=True):
    """Combines the 2/3 treatment categories for a given aggregated patient into a single list, removing duplicates and handling unknown radiotherapy cases.

    Args:
        row (pd.Series): A row from the patient-level aggregated DataFrame containing treatment categories.
        include_surgery (bool): Whether to include surgery categories in the combined list. Defaults to True.

    Returns:
        list: A list of combined treatment categories for the patient.
    """
    combined_categories = []
    for category_list in [row["RT_CATEGORY"], row["SACT_CATEGORY"]] + (
        [row["SURGERY_CATEGORY"]] if include_surgery else []
    ):
        if isinstance(category_list, list):
            combined_categories.extend(category_list)
    # Remove Unknown radiotherapy (from CR indicator) if there is another known radiotherapy category for the same patient
    if "Unknown radiotherapy (from CR indicator)" in combined_categories and any(
        cat != "Unknown radiotherapy (from CR indicator)" for cat in row["RT_CATEGORY"]
    ):
        combined_categories = [
            cat
            for cat in combined_categories
            if cat != "Unknown radiotherapy (from CR indicator)"
        ]
    return list(set(combined_categories))  # Remove duplicates


def get_treatment_type_counts(aml_cohort):
    """Get how many treatment subtypes each patient received.

    Args:
        aml_cohort (pd.DataFrame): The AML cohort DataFrame.

    Returns:
        pd.DataFrame: A DataFrame with columns 'Num treatments', 'Num patients', and '%'.
    """
    # Groupby patient to get all treatment categories present per patient
    patient_categories = aml_cohort.groupby("PATIENTID").agg(
        {
            "RT_CATEGORY": lambda x: list(x.dropna().unique()),
            "SACT_CATEGORY": lambda x: list(x.dropna().unique()),
            "SURGERY_CATEGORY": lambda x: list(x.dropna().unique()),
        }
    )

    treatment_category_lists = patient_categories.apply(
        combine_treatment_categories, axis=1
    )

    # Create dataframe with 'Num treatments' and 'Num patients' columns
    treatment_counts = (
        treatment_category_lists.apply(lambda x: len(x)).value_counts().reset_index()
    )
    treatment_counts.columns = ["Num treatments", "Num patients"]
    treatment_counts["%"] = np.round(
        (treatment_counts["Num patients"] / aml_cohort["PATIENTID"].nunique()) * 100, 1
    )
    # Order by 'Num treatments' ascending
    treatment_counts = treatment_counts.sort_values(by="Num treatments").reset_index(
        drop=True
    )

    return treatment_counts


def get_individual_treatment_category_counts(aml_cohort):
    """Number of patients receiving each individual treatment category.

    Args:
        aml_cohort (pd.DataFrame): The AML cohort DataFrame.

    Returns:
        pd.DataFrame: A DataFrame with columns 'Treatment category', 'Num patients', and '%'.
    """

    # Groupby patient to get all treatment categories present per patient
    patient_categories = aml_cohort.groupby("PATIENTID").agg(
        {
            "RT_CATEGORY": lambda x: list(x.dropna().unique()),
            "SACT_CATEGORY": lambda x: list(x.dropna().unique()),
            "SURGERY_CATEGORY": lambda x: list(x.dropna().unique()),
        }
    )

    # Create a list of all unique treatment categories across all patients
    all_treatment_categories = set()
    for categories in patient_categories.values:
        for category_list in categories:
            all_treatment_categories.update(category_list)

    # Count the number of patients receiving each individual treatment category
    treatment_category_counts = []
    for category in all_treatment_categories:
        num_patients = patient_categories.apply(
            lambda x: category in combine_treatment_categories(x), axis=1
        ).sum()
        treatment_category_counts.append((category, num_patients))

    # Create a DataFrame with the counts
    treatment_category_counts_df = pd.DataFrame(
        treatment_category_counts, columns=["Treatment category", "Num patients"]
    )
    treatment_category_counts_df["%"] = np.round(
        (
            treatment_category_counts_df["Num patients"]
            / aml_cohort["PATIENTID"].nunique()
        )
        * 100,
        1,
    )

    return treatment_category_counts_df.sort_values(
        by="Num patients", ascending=False
    ).reset_index(drop=True)


def get_treatment_combination_counts(aml_cohort):
    """Number of patients receiving each combination of treatment categories.

    Args:
        aml_cohort (pd.DataFrame): The AML cohort DataFrame.

    Returns:
        list of pd.DataFrame: A list of DataFrames, each with columns 'Treatment combination', 'Num patients', and '%'.
    """
    # Groupby patient to get all treatment categories present per patient
    patient_categories = aml_cohort.groupby("PATIENTID").agg(
        {
            "RT_CATEGORY": lambda x: list(x.dropna().unique()),
            "SACT_CATEGORY": lambda x: list(x.dropna().unique()),
            "SURGERY_CATEGORY": lambda x: list(x.dropna().unique()),
        }
    )

    treatment_category_lists_with_surgery = patient_categories.apply(
        lambda x: combine_treatment_categories(x), axis=1
    )
    treatment_category_lists_without_surgery = patient_categories.apply(
        lambda x: combine_treatment_categories(x, include_surgery=False), axis=1
    )
    treatment_category_lists = [
        treatment_category_lists_with_surgery,
        treatment_category_lists_without_surgery,
    ]

    treatment_combination_counts = []
    for l in treatment_category_lists:
        # Create dataframe with 'Treatment combination' and 'Num patients' columns
        combo_counts = l.value_counts().reset_index()
        combo_counts.columns = ["Treatment combination", "Num patients"]
        combo_counts["Treatment combination"] = combo_counts[
            "Treatment combination"
        ].apply(lambda x: ", ".join(x) if len(x) > 0 else "")
        combo_counts["%"] = np.round(
            (combo_counts["Num patients"] / aml_cohort["PATIENTID"].nunique()) * 100, 1
        )
        treatment_combination_counts.append(combo_counts)

    return treatment_combination_counts


def get_trial_sact_regimen_counts(aml_cohort):
    """Get the number of patients with at least one SACT benchmark group including 'TRIAL' and/or at least one clinical trial indicator in the cohort.

    Args:
        aml_cohort (pd.DataFrame): The AML cohort DataFrame.

    Returns:
        dict: A dictionary with keys 'num_patients_with_trial_sact' and 'num_patients_with_clinical_trial'.
    """
    # Groupby patient to get all treatment categories present per patient
    patient_categories = aml_cohort.groupby("PATIENTID").agg(
        {
            "SACT_CATEGORY": lambda x: list(x.dropna().unique()),
            "CLINICAL_TRIAL": lambda x: list(x.dropna().unique()),
        }
    )

    # Count the number of patients receiving each individual SACT category
    trial_sact_counts = []
    patients_with_trial_sact = []
    patients_with_clinical_trial = []
    trial_names = []
    for index, row in patient_categories.iterrows():
        sact_categories = row["SACT_CATEGORY"]
        clinical_trials = row["CLINICAL_TRIAL"]
        num_trial_sacts = sum(1 for cat in sact_categories if "TRIAL" in cat)
        num_clinical_trials = sum(1 for trial in clinical_trials if trial == "01")
        trial_sact_counts.append((index, num_trial_sacts, num_clinical_trials))
        if num_trial_sacts > 0:
            patients_with_trial_sact.append(row.name)
            trial_names.extend([cat for cat in sact_categories if "TRIAL" in cat])
        if num_clinical_trials > 0:
            patients_with_clinical_trial.append(row.name)

    # Get num of patients with at least one trial SACT regimen and/or at least one clinical trial / num patients with any SACT regimen
    num_patients_with_trial_sact = sum(
        1
        for _, num_trial_sacts, num_clinical_trials in trial_sact_counts
        if num_trial_sacts > 0
    )
    num_patients_with_clinical_trial = sum(
        1
        for _, num_trial_sacts, num_clinical_trials in trial_sact_counts
        if num_clinical_trials > 0
    )

    return (
        num_patients_with_trial_sact + num_patients_with_clinical_trial,
        len(patient_categories),
        set(trial_names),
    )


def get_trial_regimens(aml_cohort):
    """Get the percentage of unique regimens in the cohort that are trial regimens.

    Args:
        aml_cohort (pd.DataFrame): The AML cohort DataFrame.

    Returns:
        float: The percentage of unique regimens that are trial regimens.
    """
    # Get number of unique regimens in cohort
    unique_regimens = aml_cohort["MERGED_REGIMEN_ID"].nunique()

    # Get unique regimens with either 'TRIAL' in the name or CLINICAL_TRIAL = '01'
    unique_trial_regimens = aml_cohort[
        (aml_cohort["SACT_CATEGORY"].str.contains("TRIAL", na=False))
        | (aml_cohort["CLINICAL_TRIAL"] == "01")
    ]["MERGED_REGIMEN_ID"].nunique()

    return unique_trial_regimens / unique_regimens * 100 if unique_regimens > 0 else 0
