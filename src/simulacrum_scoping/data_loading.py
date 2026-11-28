import pandas as pd


#######################################
# 1. Pre-load functions + variables
#######################################


def get_lookup_sheets_for_table(table_name):
    """Get the lookup sheet names for a given Simulacrum table

    Args:
        table_name (str): The name of the Simulacrum table (omitting the sim_ prefix).

    Returns:
        list[str]: The list of lookup sheet names associated with the table.
    """

    # Determine the Excel sheet name based on the table name prefix
    table_name_list = list(table_name)
    if table_name[0:5] == "sact_":
        sheet_name = "SACT tables"
        table_name_list = table_name_list[
            5:
        ]  # Remove the "sact_" prefix for SACT tables
        table_name_list = [
            " " if c == "_" else c for c in table_name_list
        ]  # Replace underscores with spaces
        table_name_list[0] = table_name_list[
            0
        ].upper()  # Capitalize the first letter of the table name
        table_name = "".join(table_name_list)  # Join the list back into a string
    elif table_name[0:5] == "rtds_":
        sheet_name = "RTDS tables"
        table_name_list = table_name_list[
            5:
        ]  # Remove the "rtds_" prefix for RTDS tables
        table_name_list = [
            " " if c == "_" else c for c in table_name_list
        ]  # Replace underscores with spaces
        table_name_list[0] = table_name_list[
            0
        ].upper()  # Capitalize the first letter of the table name
        table_name = "".join(table_name_list)  # Join the list back into a string
    else:
        sheet_name = table_name

    # Load the mapping of tables to lookup sheets
    mapping_df = pd.read_excel(
        f"{file_path_root}/Documents/all_z_lookup_tables.xlsx",
        sheet_name=sheet_name,
        skiprows=1,  # Skip the first row which contains the explanation of how to use
    )

    # Convert mapping df to a dict
    if "Table" in mapping_df.columns:
        table_rows = mapping_df[mapping_df["Table"] == table_name]
        mapping_dict = table_rows.set_index("Data field")["Lookup name"].to_dict()
    else:
        mapping_dict = mapping_df.set_index("Data field")["Lookup name"].to_dict()

    return mapping_dict


file_path_root = (
    "[Internal Link]"
)

dict_of_mapping_dicts = {}

# Pre-load all the lookup sheet names for each table into a dictionary
tables = [
    "av_patient",
    "av_gene",
    "av_tumour",
    "rtds_exposure",
    "rtds_episode",
    "rtds_prescription",
    "sact_cycle",
    "sact_drug_detail",
    "sact_outcome",
    "sact_regimen",
]

for table in tables:
    dict_of_mapping_dicts[table] = get_lookup_sheets_for_table(table)
# NOTE - On sheet av_gene, the Lookup name cell has been manually changed from zgene to z_gene to match formatting
# NOTE - Manual changes have been made to RTDS tables and z_treatmentregion sheets to match formatting

###########################################
# 2. Define functions to load data and lookup tables
###########################################


def load_simulacrum(table_name):
    """Load a Simulacrum table as a pandas DataFrame from SharePoint. All fields are loaded as strings to avoid issues with mixed data types.

    Args:
        table_name (str): The name of the Simulacrum table to load (omitting the sim_ prefix).

    Returns:
        pd.DataFrame: The loaded Simulacrum table.
    """

    df = pd.read_csv(f"{file_path_root}/Data/sim_{table_name}.csv", dtype=str)
    return df


def load_lookup_table(table_name, col_name):
    """Load a data value lookup table from SharePoint

    Args:
        table_name (str): The name of the Simulacrum table to which the lookup column belongs.
        col_name (str): The name of the column for which to load the lookup table.

    Returns:
        pd.DataFrame: The loaded lookup table.
    """
    sheet_names_for_table = dict_of_mapping_dicts[table_name]
    lookup = pd.read_excel(
        f"{file_path_root}/Documents/all_z_lookup_tables.xlsx",
        sheet_name=f"{sheet_names_for_table[col_name]}",
        dtype={"Code": str, "Description": str},
    )

    # Forward fill any NaNs in the all columns except code (to deal with merged cells in the excel sheet)
    lookup.loc[:, lookup.columns != "Code"] = lookup.loc[
        :, lookup.columns != "Code"
    ].ffill()

    return lookup


def get_lookup_values(table_name, col_name, single_value=None, multi_values=None):
    """Get the meaning of coded values for a given column in a Simulacrum table, either for a single value or a list of multiple values.

    Args:
        table_name (str): The name of the Simulacrum table to which the lookup column belongs.
        col_name (str): The name of the column for which to get the mapped values.
        single_value (str, optional): A single value for which to get the mapped value. Defaults to None.
        multi_values (list, optional): A list of values for which to get the mapped values. Defaults to None.

    Returns:
        str or list: The mapped value(s) for the given input(s).
    """

    if single_value is not None and multi_values is not None:
        raise ValueError(
            "Please provide either a single value or a list of multiple values, not both."
        )

    if multi_values is not None and not isinstance(multi_values, list):
        raise ValueError("multi_values must be a list of values.")

    lookup = load_lookup_table(table_name=table_name, col_name=col_name)

    if single_value is not None:
        desc_list = lookup.loc[lookup["Code"] == single_value, "Description"].values
        if len(desc_list) == 0:
            return None
        else:
            return desc_list[
                0
            ]  # Assumes there is only one matching description for the given code

    elif multi_values is not None:
        # Convert list to df
        row = pd.DataFrame(multi_values, columns=["Code"])
        row[f"{col_name}_mapped"] = row["Code"].map(
            lookup.set_index("Code")["Description"], na_action="ignore"
        )
        # Convert back to list of mapped values
        row = row[f"{col_name}_mapped"].tolist()

        return row

    return None


def get_joined_datasets():
    """Load the core and RTDS datasets and the SACT dataset, and return them as pandas DataFrames.

    Returns:
        tuple: A tuple containing the core and RTDS datasets and the SACT dataset as pandas DataFrames.
    """

    file_path_root = "[Internal Link]"
    core_and_rtds_full_data = pd.read_csv(
        f"{file_path_root}/core_and_rtds_full_data.csv", dtype=str, low_memory=False
    )  # , usecols = can be specified)
    sact_full_data = pd.read_csv(
        f"{file_path_root}/sact_full_data.csv", dtype=str, low_memory=False
    )  # usecols = can be specified)

    return core_and_rtds_full_data, sact_full_data


def join_intermediate_datasets(core_and_rtds_full_data, sact_full_data):
    """Join the core and RTDS datasets with the SACT dataset on the MERGED_REGIMEN_ID column.

    Args:
        core_and_rtds_full_data (pd.DataFrame): You required subset of the core+RTDS intermediate dataset.
        sact_full_data (pd.DataFrame): Your required subset of the SACT intermediate dataset (does not need to match subset as left joining).

    Returns:
        pd.DataFrame: The joined dataset.
    """

    joined_data = core_and_rtds_full_data.merge(
        sact_full_data, left_on="PATIENTID", right_on="ENCORE_PATIENT_ID", how="left"
    )

    # NOTE - NDRS data could implement the SACT tumour link algorithm here
    # to ensure the correct SACT episode record is linked to the correct tumour
    # (instead of linking at patient level)

    return joined_data


def get_cohorted_datasets(cohort_type):
    file_path_root = "[Internal Link]"
    if cohort_type == "childhood":
        filename = "childhood_cohort_full.csv"
    elif cohort_type == "tya":
        filename = "tya_cohort_full.csv"
    else:
        raise ValueError(
            "Invalid cohort_type. Please choose from 'childhood' or 'tya'."
        )
    df = pd.read_csv(f"{file_path_root}/{filename}", dtype="str")
    return df
