import pandas as pd
from simulacrum_scoping import data_loading


def grouped_unique_frequency(df, group_col, value_col, unique_count_col, frequency_col):
    grouped_counts = (
        df.groupby(group_col)[value_col].nunique().reset_index(name=unique_count_col)
    )
    frequency = (
        grouped_counts[unique_count_col]
        .value_counts()
        .reset_index(name=frequency_col)
        .rename(columns={"index": unique_count_col})
        .sort_values(by=unique_count_col, ascending=True)
    )
    return grouped_counts, frequency


def unique_id_missing_count(df, id_col, value_col):
    """Return the number of unique IDs with missing values and the total number of unique IDs.
    Should only be used for data fields with no Unknown/unmapped values in the lookup table.

    Args:
        df (pd.DataFrame): The DataFrame to analyze.
        id_col (str): The name of the ID column.
        value_col (str): The name of the value column.

    Returns:
        tuple: A tuple containing the number of unique IDs with missing values and the total number of unique IDs.
    """
    num_with_id_and_missing_value = df.loc[
        df[id_col].notna() & df[value_col].isna(), id_col
    ].nunique()
    num_with_id = df.loc[df[id_col].notna(), id_col].nunique()
    return num_with_id_and_missing_value, num_with_id


def unique_id_missing_or_invalid_count(df, id_col, value_col, table_name):
    """Return the number of unique IDs with missing or invalid values and the total number of unique IDs.
    Invalid values are those that are not present in the lookup table or are marked as 'Unmapped value' in the lookup table.
    Use this instead of unique_id_missing_count for data fields with Unknown/unmapped values in the lookup table.

    Args:
        df (pd.DataFrame): The DataFrame to analyze.
        id_col (str): The name of the ID column.
        value_col (str): The name of the value column.
        table_name (str): The name of the lookup table.

    Returns:
        tuple: A tuple containing the number of unique IDs with missing or invalid values and the total number of unique IDs.
    """
    lookup_table = data_loading.load_lookup_table(table_name, value_col)
    all_valid_values = set(lookup_table["Code"].dropna().unique())

    # Get codes corresponding to description = Unmapped value
    unmapped_codes = set(
        lookup_table.loc[
            lookup_table["Description"].isin(
                ["Unmapped value", "Unknown", "Not known", "Not stated", "Not recorded"]
            ),
            "Code",
        ]
        .dropna()
        .unique()
    )

    num_with_id_and_missing_value = df.loc[
        df[id_col].notna()
        & (
            df[value_col].isna()
            | ~df[value_col].isin(all_valid_values)
            | df[value_col].isin(unmapped_codes)
        ),
        id_col,
    ].nunique()
    num_with_id = df.loc[df[id_col].notna(), id_col].nunique()
    return num_with_id_and_missing_value, num_with_id


def unique_values_for_present_id(df, id_col, value_col):
    return df.loc[df[id_col].notna(), value_col].unique()


def build_lookup_dataframe(
    values, lookup_values, value_col, description_col="Description"
):
    mapping_dict = dict(zip(values, lookup_values))
    return pd.DataFrame(
        list(mapping_dict.items()), columns=[value_col, description_col]
    )


def get_percent_valid(sub_group_df, variable, table, denominator_condition):
    """Calculate the percentage of valid values for a given variable in a subgroup of the DataFrame, by calling unique_id_missing_or_invalid_count or unique_id_missing_count.

    Args:
        sub_group_df (pd.DataFrame): The subgroup of the DataFrame to analyze.
        variable (str): The name of the variable/column to check.
        table (str): The table type ('av_patient' or 'av_tumour').
        denominator_condition (pd.Series or None): A boolean Series indicating which rows to include in the denominator.

    Returns:
        float: The percentage of valid values for the given variable in the subgroup.
    """

    if table == "av_patient":
        id_col = "PATIENTID"
    elif table == "av_tumour":
        id_col = "TUMOURID"

    df = sub_group_df.copy()
    if denominator_condition is not None:
        relevant_df = sub_group_df.loc[denominator_condition].copy()
        df = relevant_df
    try:
        num_missing, num_patients = unique_id_missing_or_invalid_count(
            df, id_col, variable, table
        )
    except:
        num_missing, num_patients = unique_id_missing_count(df, id_col, variable)

    percent_missing = (num_missing / num_patients) * 100 if num_patients > 0 else None
    percent_valid = 100 - percent_missing if percent_missing is not None else None

    return percent_valid


########################
# STAGING ALGORITHM
# Priority order: A (STAGE_BEST) -> B (TNM components) -> C (metastatic fallback).
########################

# NOTE - NDRS may want to extend/change these valid stages
VALID_STAGE_SYSTEMS = {
    "UICC 7",
    "UICC 8",
    "AJCC 7",
    "ENETS 2007",
    "UICC 5",
    "UICC 6",
    "FIGO",
    "Chang",
    "INRG",
    "AnnArbor",
    "Binet",
    "Wilms",
}

# Map each stage system to a callable that validates STAGE_BEST under that system.
# Signature expected: validator(stage_best_value) -> bool
# NOTE - These have not been implemented fully. At the moment we only check if it is a generally valid stage value.
STAGE_BEST_VALIDATORS = {
    "UICC 7": lambda v: v in STAGE_BEST_VALID_VALUES,
    "UICC 8": lambda v: v in STAGE_BEST_VALID_VALUES,
    "AJCC 7": lambda v: v in STAGE_BEST_VALID_VALUES,
    "ENETS 2007": lambda v: v in STAGE_BEST_VALID_VALUES,
    "UICC 5": lambda v: v in STAGE_BEST_VALID_VALUES,
    "UICC 6": lambda v: v in STAGE_BEST_VALID_VALUES,
    "FIGO": lambda v: v in STAGE_BEST_VALID_VALUES,
    "Chang": lambda v: v in STAGE_BEST_VALID_VALUES,
    "INRG": lambda v: v in STAGE_BEST_VALID_VALUES,
    "AnnArbor": lambda v: v in STAGE_BEST_VALID_VALUES,
    "Binet": lambda v: v in STAGE_BEST_VALID_VALUES,
    "Wilms": lambda v: v in STAGE_BEST_VALID_VALUES,
}

# NOTE - These are taken from the Simulacrum lookup table. Could be replaced using the lookup functions or redefined accordingly if updates are needed.
STAGE_BEST_VALID_VALUES = [
    "0",
    "0A",
    "0B",
    "0C",
    "0IS",
    "1",
    "1A",
    "1A1",
    "1A2",
    "1A3",
    "1AE",
    "1AES",
    "1AEX",
    "1AEXS",
    "1AS",
    "1AX",
    "1B",
    "1B1",
    "1B2",
    "1BE",
    "1BES",
    "1BEX",
    "1BS",
    "1BX",
    "1C",
    "1C1",
    "1C2",
    "IC3",
    "1E",
    "1ES",
    "1EX",
    "1S",
    "1X",
    "1XS",
    "2",
    "2A",
    "2A1",
    "2A2",
    "2AE",
    "2AES",
    "2AEX",
    "2AS",
    "2AX",
    "2B",
    "2BE",
    "2BEX",
    "2BS",
    "2BX",
    "2C",
    "2E",
    "2ES",
    "2EX",
    "2S",
    "2X",
    "3",
    "3A",
    "3A1",
    "3A1i",
    "3A1ii",
    "3A2",
    "3AE",
    "3AES",
    "3AEX",
    "3AS",
    "3AX",
    "3B",
    "3BE",
    "3BES",
    "3BEX",
    "3BEXS",
    "3BS",
    "3BX",
    "3BXS",
    "3C",
    "3C1",
    "3C2",
    "3D",
    "3E",
    "3ES",
    "3EX",
    "3S",
    "3X",
    "3XS",
    "4",
    "4A",
    "4AE",
    "4AES",
    "4AEX",
    "4AEXS",
    "4AS",
    "4AX",
    "4AXS",
    "4B",
    "4BE",
    "4BES",
    "4BEX",
    "4BEXS",
    "4BS",
    "4BX",
    "4BXS",
    "4C",
    "4E",
    "4ES",
    "4EX",
    "4EXS",
    "4S",
    "4X",
    "A",
    "B",
    "C",
]

# ---------------------------
# Helper functions
# ---------------------------


def not_invalid(value) -> bool:
    # should not have N/A, Null, O (letter) or ?
    text = str(value).strip().upper()
    return text not in {"N/A", "NULL", "O", "?"}


def has_value(value) -> bool:
    """True when value is present and not empty/placeholder."""
    if pd.isna(value):
        return False
    text = str(value).strip()
    return text != ""


def normalise_text(value) -> str:
    if not has_value(value):
        return ""
    return str(value).strip().upper()


def is_primary_site_excluded(primary_site_value) -> bool:
    """
    Exclude ICD10 C76-C80 (including values like C76, C76.0, 760 after normalization).
    """
    site = normalise_text(primary_site_value).replace(".", "")
    if site.startswith("C"):
        site = site[1:]

    # Keep first 2 digits for range check where available.
    if len(site) < 2 or not site[:2].isdigit():
        return False

    first_two = int(site[:2])
    return 76 <= first_two <= 80


# Check if STAGE_BEST_SYSTEM matches allowed staging systems for the tumour type.
# NOTE - These have not been implemented, but should be done in module cc_classification_processing.py using the 'Staging systems allowed' column in the NDRS table.
def is_system_compatible_with_tumour(row: pd.Series, stage_system: str) -> bool:
    # TODO - Check that the stage_system is in the list 'Staging systems allowed'
    # where Diagnostic group/Diagnostic sub group/all_cancer_groups from row
    # matches Diagnostic group/Diagnostic sub group in the ndrs table
    return True


def is_stage_best_valid_for_system(stage_best_value, stage_system: str) -> bool:
    """Validate STAGE_BEST value using the per-system validator map."""
    validator = STAGE_BEST_VALIDATORS.get(stage_system)
    if validator is None:
        return False
    return bool(validator(stage_best_value))


def has_valid_tnm_components(row: pd.Series) -> bool:
    """
    Placeholder for component-level validation.
    Minimum requirement in this scaffold: non-null T, N, M and TNM version present.
    """
    t = row.get("T_BEST")
    n = row.get("N_BEST")
    m = row.get("M_BEST")
    # NOTE - Could also fetch version of TNM used if information is available here

    if not all(has_value(v) for v in [t, n, m]) or not all(
        not_invalid(v) for v in [t, n, m]
    ):
        return False

    # Reject certain combinations that are not valid TNM stages.
    if t.upper() == "X" and n.upper() == "X" and m.upper() == "X":
        return False
    if t == "0" and n == "0" and m == "0":
        return False

    return True


def has_partial_tnm_components(row: pd.Series) -> bool:
    t = row.get("T_BEST")
    n = row.get("N_BEST")
    m = row.get("M_BEST")

    components = [t, n, m]
    valid_components = [v for v in components if has_value(v) and not_invalid(v)]
    return 0 < len(valid_components) < 3


def meets_metastatic_fallback(row: pd.Series) -> bool:
    """
    Rule C:
    - primary site non-null and NOT ICD10 C76-C80
    - and M component (or TNM group digit) indicates metastatic disease (=1)
    """
    primary_site = row.get("SITE_ICDO3REV2011")
    m_value = row.get("M_BEST")

    if not has_value(primary_site):
        return False
    if is_primary_site_excluded(primary_site):
        return False

    m_text = normalise_text(m_value)
    return m_text == "1"


# ---------------------------
# Row-level decision tree
# ---------------------------
def classify_full_valid_stage(row: pd.Series) -> dict:
    """
    Implements decision order:
    A) STAGE_BEST + STAGE_BEST_SYSTEM (preferred)
    B) Valid TNM components + version + valid combination
    C) Primary site (not C76-C80) + metastatic indicator
    """

    stage_best = row.get("STAGE_BEST")
    stage_system = normalise_text(row.get("STAGE_BEST_SYSTEM"))

    # A) Preferred path: STAGE_BEST first.
    if has_value(stage_best) and has_value(stage_system):
        system_known = stage_system in VALID_STAGE_SYSTEMS
        system_compatible = is_system_compatible_with_tumour(row, stage_system)
        stage_valid = is_stage_best_valid_for_system(stage_best, stage_system)

        if system_known and system_compatible and stage_valid:
            return {
                "has_full_valid_stage": True,
                "has_partial_valid_stage": False,
                "decision_path": "A_STAGE_BEST",
                "reason": "Valid STAGE_BEST under compatible STAGE_BEST_SYSTEM",
            }

    # B) TNM components path.
    if has_valid_tnm_components(row):
        return {
            "has_full_valid_stage": True,
            "has_partial_valid_stage": False,
            "decision_path": "B_TNM_COMPONENTS",
            "reason": "Valid T, N, M with confirmed TNM version and valid combination",
        }

    # C) Metastatic fallback path.
    if meets_metastatic_fallback(row):
        return {
            "has_full_valid_stage": True,
            "has_partial_valid_stage": False,
            "decision_path": "C_METASTATIC_FALLBACK",
            "reason": "Primary site valid (not C76-C80) and metastatic indicator present",
        }

    # A) (partial) STAGE_BEST present but STAGE_BEST_SYSTEM missing or invalid.
    if has_value(stage_best) and stage_best in STAGE_BEST_VALID_VALUES:
        return {
            "has_full_valid_stage": False,
            "has_partial_valid_stage": True,
            "decision_path": "A_STAGE_BEST_ONLY",
            "reason": "STAGE_BEST present but STAGE_BEST_SYSTEM missing or invalid",
        }

    # B) (partial) TNM components present but not all valid or complete.
    if has_partial_tnm_components(row):
        return {
            "has_full_valid_stage": False,
            "has_partial_valid_stage": True,
            "decision_path": "B_PARTIAL_TNM_COMPONENTS",
            "reason": "Some T, N, M components present but not all valid or complete",
        }

    # None of the above conditions met.
    return {
        "has_full_valid_stage": False,
        "has_partial_valid_stage": False,
        "decision_path": "NONE",
        "reason": "No decision-tree branch satisfied",
    }
