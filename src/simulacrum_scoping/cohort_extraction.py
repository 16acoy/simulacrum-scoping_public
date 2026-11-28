import pandas as pd


def get_multiple_tumour_counts(data):
    """Print counts of patients with multiple tumours in the dataset.
    Args:
        data (pd.DataFrame): The dataset containing patient and tumour information.

    Returns:
        None
    """
    # Patients without a tumour ID
    patients_without_tumour_id = data[data["TUMOURID"].isnull()]["PATIENTID"].nunique()
    print("Number of patients without a tumour ID: ", patients_without_tumour_id, "\n")

    # Get number of tumours per patient
    tumours_per_patient = (
        data.groupby("PATIENTID")["TUMOURID"].nunique().reset_index(name="num_tumours")
    )
    print("Number of patients with each number of tumours:")
    print(tumours_per_patient["num_tumours"].value_counts().sort_index())
    print(
        "Total number of patients with multiple tumours: ",
        tumours_per_patient[tumours_per_patient["num_tumours"] > 1].shape[0],
        "\n",
    )  # 124965

    print("Number of patients: ", len(data["PATIENTID"].unique()))
    print("Number of tumours: ", len(data["TUMOURID"].unique()))
    print(
        "Difference between tumour and patient counts: ",
        len(data["TUMOURID"].unique()) - len(data["PATIENTID"].unique()),
    )
    # This equals eg. (5*2 + 4*36 + 3*483 + 2*6980 + 1*108402) - number of EXTRA tumours on top of a 1:1 relationship


def remove_multiple_tumour_patients(data):
    """Remove patients with more than one tumour from the dataset.
    Args:
        data (pd.DataFrame): The dataset containing patient and tumour information (must contain 'PATIENTID' and 'TUMOURID' columns).

    Returns:
        pd.DataFrame: The dataset with patients having multiple tumours removed.
    """
    # NOTE - NDRS could remove incorrect tumour linkage using suitable methods instead of removing all patients with multiple tumours.
    # Remove all patients from core_and_rtds_full_data with more than one tumour
    tumours_per_patient = (
        data.groupby("PATIENTID")["TUMOURID"].nunique().reset_index(name="num_tumours")
    )
    patients_with_multiple_tumours = tumours_per_patient[
        tumours_per_patient["num_tumours"] > 1
    ]["PATIENTID"]
    data = data[~data["PATIENTID"].isin(patients_with_multiple_tumours)]

    return data


def get_ctya_cohort(data, cohort_type):
    """Filter the dataset to include only patients in the specified cohort type (childhood, tya, ctya, or adult).

    Args:
        data (pd.DataFrame): The dataset containing patient information (must contain 'AGE' column).
        cohort_type (str): The cohort type to filter by ('childhood', 'tya', 'ctya', or 'adult').

    Returns:
        pd.DataFrame: The dataset filtered to include only patients in the specified cohort type.
    """

    # Check AGE column exists
    if "AGE" not in data.columns:
        raise ValueError("AGE column not found in the dataset.")

    if "PATIENTID" in data.columns and "TUMOURID" in data.columns:
        data = remove_multiple_tumour_patients(data)
    else:
        print(
            "Warning: PATIENTID and/or TUMOURID columns not found in the dataset. Ensure removal of patients with multiple tumours has already been done."
        )

    if cohort_type == "childhood":
        data_cohorted = data[data["AGE"].astype(int) <= 14]
    elif cohort_type == "tya":
        data_cohorted = data[
            (data["AGE"].astype(int) < 25) & (data["AGE"].astype(int) >= 15)
        ]
    elif cohort_type == "ctya":
        data_cohorted = data[data["AGE"].astype(int) < 25]
    elif cohort_type == "adult":
        data_cohorted = data[data["AGE"].astype(int) >= 25]
    else:
        raise ValueError(
            "Invalid cohort_type. Please choose from 'ctya', 'adult', 'childhood', or 'tya'."
        )

    return data_cohorted
