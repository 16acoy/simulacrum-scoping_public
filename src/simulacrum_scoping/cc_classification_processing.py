import pandas as pd

file_path_root = "[Internal Link]/ICD classification documents"


def load_iccc_table():
    df = pd.read_excel(rf"{file_path_root}\ICCC-2017.xlsx")

    df.loc[:, df.columns == "Site Group"] = df.loc[
        :, df.columns == "Site Group"
    ].ffill()

    # Remove last row - Not classified by SEER or in situ
    df = df.iloc[:-1]

    return df


# Convert ranged codes to a list of total codes
def expand_code_range(code_range: str) -> list[str]:
    """
    Expand a list of code ranges into a list of individual codes.

    Args:
        code_range (str): A string representing a (list of) code range, e.g., "[123-125, 129]".

    Returns:
        list[str]: A list of individual codes as strings.
    """

    # Convert any 2-digit specific site codes to a list of all 3-digit sub-codes xx0, xx1, xx2, ..., xx9
    def digit_expansion(code: str) -> str:
        if len(code) == 2 and code.isdigit():
            codes_list = [f"{code}{i}" for i in range(10)]
            code_string = ", ".join(codes_list)
        else:
            code_string = code

        return code_string

    codes = []
    for part in code_range.split(","):
        part = part.strip()
        if "-" in part:
            expanded_start = digit_expansion(
                part.split("-")[0]
            ).split(
                ","
            )[
                0
            ]  # Gets the first code in the expansion of the start code to start the iteration from
            expanded_end = digit_expansion(
                part.split("-")[1]
            ).split(
                ","
            )[
                -1
            ]  # Gets the last code in the expansion of the end code to end the iteration at
            new_codes = []
            new_codes = [
                str(code) for code in range(int(expanded_start), int(expanded_end) + 1)
            ]
        else:
            new_codes = digit_expansion(part).split(",")
        codes.extend(new_codes)

    # Convert back to string
    codes = ", ".join(codes)

    return codes


# Build nested Site Group hierarchy using NaN detail rows as parent markers
# NOTE - Do not add/remove any rows in the spreadsheet as this function uses the extended, including ranges column to determine the parent-child relationships.
def build_iccc_grouping(df: pd.DataFrame) -> dict[str, list]:
    """
    Build a nested ICCC grouping structure. Creates a nested dictionary structure where only the child groups have histology/site/behaviour information.

    Parent rows are identified by all detail columns being NaN.
    Detail rows are attached under the deepest active parent node.
    """

    required_cols = [
        "Site Group",
        "ICD-O-3 Histology",
        "ICD-O-3 Primary Site",
        "ICD-O-3 Behavior",
    ]
    missing_cols = [col for col in required_cols if col not in df.columns]
    if missing_cols:
        raise ValueError(f"Missing required columns: {missing_cols}")

    detail_cols = [
        "ICD-O-3 Histology",
        "ICD-O-3 Primary Site",
        "ICD-O-3 Behavior",
    ]

    code_col = "extended, including ranges"
    has_code_col = code_col in df.columns

    def parse_start_end(value) -> tuple[int | None, int | None]:
        if pd.isna(value):
            return None, None

        text = str(value).strip()
        if not text:
            return None, None

        first_part = text.split(",")[0].strip()
        if "-" in first_part:
            left, right = first_part.split("-", 1)
            try:
                return int(left), int(right)
            except ValueError:
                return None, None

        try:
            point = int(first_part)
            return point, point
        except ValueError:
            return None, None

    def get_or_create_child(children: list[dict[str, list]], key: str) -> list:
        for child in children:
            if key in child:
                return child[key]
        new_children: list = []
        children.append({key: new_children})
        return new_children

    grouped: dict[str, list] = {}
    parent_stack: list[dict[str, object]] = []

    for index, row in df.iterrows():
        site_group = row["Site Group"]
        if pd.isna(site_group):
            continue

        site_group = str(site_group).strip()
        has_any_detail = any(not pd.isna(row[col]) for col in detail_cols)
        has_all_detail = all(not pd.isna(row[col]) for col in detail_cols)

        if has_any_detail and not has_all_detail:
            raise ValueError(
                f"Partially populated detail row at index {index} in Site Group '{site_group}'"
            )

        row_start, row_end = (None, None)
        if has_code_col:
            row_start, row_end = parse_start_end(row[code_col])

        # Use the numeric range bounds to close finished parent scopes.
        if row_start is not None:
            while (
                parent_stack
                and parent_stack[-1]["end"] is not None
                and row_start > parent_stack[-1]["end"]
            ):
                parent_stack.pop()

        if not has_any_detail:
            if parent_stack:
                parent_children = parent_stack[-1]["children"]
                current_children = get_or_create_child(parent_children, site_group)
            else:
                current_children = grouped.setdefault(site_group, [])

            parent_stack.append(
                {
                    "name": site_group,
                    "children": current_children,
                    "end": row_end,
                }
            )
            continue

        if parent_stack:
            leaf_details = get_or_create_child(parent_stack[-1]["children"], site_group)
        else:
            leaf_details = grouped.setdefault(site_group, [])

        leaf_details.append(
            {
                "ICD-O-3 Histology": expand_code_range(str(row["ICD-O-3 Histology"])),
                "ICD-O-3 Primary Site": expand_code_range(
                    str(row["ICD-O-3 Primary Site"])
                ),
                "ICD-O-3 Behavior": expand_code_range(str(row["ICD-O-3 Behavior"])),
            }
        )

    return grouped


def count_detail_rows(grouped: dict[str, list]) -> int:
    total = 0

    def walk(node):
        nonlocal total
        if isinstance(node, dict):
            if set(node.keys()) == {
                "ICD-O-3 Histology",
                "ICD-O-3 Primary Site",
                "ICD-O-3 Behavior",
            }:
                total += 1
                return
            for value in node.values():
                walk(value)
        elif isinstance(node, list):
            for item in node:
                walk(item)

    walk(grouped)
    return total


def print_grouped_structure(grouped: dict[str, list], indent: int = 0):
    """
    Recursively print the structure of the grouped dictionary.

    Args:
        grouped (dict): The nested dictionary structure to print.
        indent (int): The current indentation level for pretty printing.

    Returns:
        None
    """

    for site_group, details in grouped.items():
        print(f"Site Group: {site_group}")
        for detail in details:
            if isinstance(detail, dict) and set(detail.keys()) == {
                "ICD-O-3 Histology",
                "ICD-O-3 Primary Site",
                "ICD-O-3 Behavior",
            }:
                print(f"  Detail: {detail}")
            else:
                for site_group2, details2 in detail.items():
                    print(f"Sub Site Group: {site_group2}")
                    for detail2 in details2:
                        if isinstance(detail2, dict) and set(detail2.keys()) == {
                            "ICD-O-3 Histology",
                            "ICD-O-3 Primary Site",
                            "ICD-O-3 Behavior",
                        }:
                            print(f"  Detail: {detail2}")
                        else:
                            print(f"  Sub Sub Site Group: {detail2}")


# Fill parent groups by combining details from all descendant child groups
def fill_parent_groups(grouped: dict[str, list], df: pd.DataFrame) -> pd.DataFrame:
    """
    Fill parent groups in the DataFrame by combining details (H/S/B codes) from all descendant child groups.
    NOTE: This function is not accurate. Modifications to the algorithm are required before using it to classify any tumours.

    Args:
        grouped: A dictionary where keys are parent group names and values are lists of child items.
        df: The DataFrame containing the site group and detail columns.

    Returns:
        The DataFrame with parent groups filled with combined details from all descendant child groups.
    """
    detail_cols = [
        "ICD-O-3 Histology",
        "ICD-O-3 Primary Site",
        "ICD-O-3 Behavior",
    ]

    # Validate that the required columns exist in the DataFrame
    for col in ["Site Group", *detail_cols]:
        if col not in df.columns:
            raise ValueError(f"Missing required column: {col}")

    ###############################
    # Define helper functions for processing the grouped structure
    ###############################

    # Helper function to check if an item is a detail dictionary
    def is_detail_dict(item: object) -> bool:
        return isinstance(item, dict) and set(item.keys()) == set(detail_cols)

    # Helper function to merge field values from a list of detail dictionaries
    def merge_field_values(details: list[dict[str, str]], field: str) -> str:
        # Keep encounter order while de-duplicating comma-separated tokens.
        ordered_unique: dict[str, None] = {}
        for detail in details:
            raw = str(detail.get(field, ""))
            for token in raw.split(","):
                token = token.strip()
                if token:
                    ordered_unique.setdefault(token, None)
        return ",".join(ordered_unique.keys())

    # Define dict to hold the mapping of all group names to all their separate descendant code rows
    group_to_descendant_details: dict[str, list[dict[str, str]]] = {}
    group_has_child_groups: dict[str, bool] = {}

    # Recursive function to collect all descendant detail dictionaries for a given group
    def collect_descendant_details(
        group_name: str, items: list
    ) -> list[dict[str, str]]:
        combined: list[dict[str, str]] = []
        has_child_group = False

        for item in items:
            # If this child is a leaf node (i.e., a detail dictionary), add it to the combined list.
            if is_detail_dict(item):
                combined.append(item)
                continue

            # If this child is a nested group (i.e., a dictionary), recursively collect its descendant details.
            if isinstance(item, dict):
                has_child_group = True
                for child_group, child_items in item.items():
                    child_combined = collect_descendant_details(
                        child_group, child_items
                    )
                    combined.extend(child_combined)

        # Store the combined descendant details for the current group in the dictionary mapping
        group_to_descendant_details[group_name] = combined
        group_has_child_groups[group_name] = has_child_group
        return combined

    ###############################
    # Main execution
    ###############################

    # Call the recursive function for each top-level group to populate the group_to_descendant_details mapping
    for top_group, top_items in grouped.items():
        collect_descendant_details(top_group, top_items)

    parent_rows_filled = 0
    for group_name, details in group_to_descendant_details.items():
        if not details:
            continue
        # If leaf node
        if not group_has_child_groups.get(group_name, False):
            # Get all rows with this leaf group name as the group
            leaf_mask = df["Site Group"].astype(str).str.strip() == group_name
            if not leaf_mask.any():
                print(
                    f"Warning: No rows found in DataFrame for leaf group '{group_name}'"
                )
            else:
                # Convert ranged codes to a list of total codes and fill in the detail columns for leaf rows
                for field in detail_cols:
                    df.loc[leaf_mask, field] = df.loc[leaf_mask, field].apply(
                        expand_code_range
                    )
            continue

        # Find the parent row(s) in the DataFrame corresponding to this group name and fill in the detail columns.
        group_mask = df["Site Group"].astype(str).str.strip() == group_name
        parent_mask = group_mask & df[detail_cols].isna().all(axis=1)
        if not parent_mask.any():
            continue

        for field in detail_cols:
            df.loc[parent_mask, field] = merge_field_values(details, field)

        parent_rows_filled += int(parent_mask.sum())

    print(f"Filled parent detail columns for {parent_rows_filled} parent rows")
    return df


def load_and_process_iccc_table() -> pd.DataFrame:
    """
    Load the ICCC table and process it to fill in missing Site Group values.

    Returns:
        pd.DataFrame: The processed ICCC table with filled Site Group values.
    """
    df = load_iccc_table()
    iccc_2017_dict = build_iccc_grouping(df)
    df = fill_parent_groups(iccc_2017_dict, df)
    # NOTE - Don't need some sort of group-level column to hold the hierarchical info
    # as we just map from all codes into the child group, the parent, and the grandparent group (then the user can interpret the relationships)

    df.loc[:, "Site Group"] = df.loc[:, "Site Group"].astype(str).str.strip()

    # Option to save as EXCEL file (NOT CSV!!)
    """
    df.to_excel(
        "ICCC-2017-processed.xlsx",
        index=False,
        engine='openpyxl',
    )
    """

    return df


ndrs_parent_classes = [
    "Lymphoid leukaemias",
    "Chronic myeloproliferative diseases",
    "Myelodysplastic syndrome and other myeloproliferative diseases",
    "Non-Hodgkin lymphomas (including Burkitt lymphoma)",
    "Ependymomas and choroid plexus tumour",
    "Choroid plexus tumour",
    "Astrocytomas",
    "Intracranial and intraspinal embryonal tumours",
    "Other gliomas",
    "Other specified intracranial and intraspinal neoplasms",
    "Unspecified intracranial and intraspinal neoplasms",
    "Nephroblastoma and other nonepithelial renal tumours",
    "Rhabdomyosarcomas",
    "Fibrosarcomas, peripheral nerve sheath tumours, and other fibrous neoplasms",
    "Kaposis sarcoma and other specified soft tissue sarcomas",
    "Intracranial and intraspinal germ cell tumours",
]


class_order_map = {
    "I": 1,
    "II": 2,
    "III": 3,
    "IV": 4,
    "V": 5,
    "VI": 6,
    "VII": 7,
    "VIII": 8,
    "IX": 9,
    "X": 10,
    "XI": 11,
    "XII": 12,
    "S": 13,
    "N": 14,
}


def load_and_process_ndrs_table() -> pd.DataFrame:
    df = pd.read_excel(
        rf"{file_path_root}\CTYA_cancer_classification_codes.xlsx", skiprows=2
    )
    df = df.replace(r"\n", " ", regex=True)
    df.columns = (
        df.columns.astype(str).str.replace(r"\s*\n\s*", " ", regex=True).str.strip()
    )

    df["group_level"] = df["Diagnostic sub group"].str.extract(r"\((.*?)\)")
    # Remove last 5 rows
    df = df.iloc[:-5]
    # Split group level by any semi-colons
    df["group_level"] = df["group_level"].str.split(";")
    # Create a new df with separated groups as sep rows
    df_expanded = df.explode("group_level")

    # Fill any empty primary site cells with 'C00.0-C80.9' (all sites)
    df_expanded["Specific site codes"] = df_expanded["Specific site codes"].fillna(
        "C00.0-C80.9"
    )

    # Fill any empty morphology cells with '8000-9992' (all codes)
    df_expanded["Morphology codes"] = df_expanded["Morphology codes"].fillna(
        "8000-9992"
    )

    # Strip C and . notation for site codes
    df_expanded["Specific site codes"] = df_expanded["Specific site codes"].str.replace(
        "C", "", regex=False
    )
    df_expanded["Specific site codes"] = df_expanded["Specific site codes"].str.replace(
        ".", "", regex=False
    )

    # Expand any code ranges in the 'Specific site codes' and 'Morphology codes' columns
    df_expanded["Specific site codes"] = df_expanded["Specific site codes"].apply(
        expand_code_range
    )

    # Convert 'Morphology codes' to string and expand any code ranges
    df_expanded["Morphology codes"] = df_expanded["Morphology codes"].astype(str)
    df_expanded["Morphology codes"] = df_expanded["Morphology codes"].apply(
        expand_code_range
    )

    return df_expanded


def get_cancer_groups_from_codes_legacy(grouping_df_in, classification_name, codes_in):
    """
    Given a DataFrame of ICCC codes and a dictionary of codes, return the rows in the DataFrame that match the given codes.

    Args:
        grouping_df_in (pd.DataFrame): The ICCC codes DataFrame.
        classification_name (str): The name of the classification (e.g., 'ICCC').
        codes (dict): A dictionary of codes to match, with keys as code types (Histology, Primary Site, Behaviour) and values as the codes.

    Returns:
        pd.DataFrame: The rows in the ICCC DataFrame that match the given codes.
    """

    # Define the required column names based on the classification name
    if classification_name == "ICCC":
        required_cols = {
            "Histology": "ICD-O-3 Histology",
            "Primary Site": "ICD-O-3 Primary Site",
            "Behaviour": "ICD-O-3 Behavior",
        }
    elif classification_name == "NDRS":
        required_cols = {
            "Histology": "Morphology codes",
            "Primary Site": "Specific site codes",
            "Behaviour": "Behaviour codes",
        }

    grouping_df = grouping_df_in.copy()
    codes = codes_in.copy()

    # Strip C from the Primary Site code if present
    if "Primary Site" in codes:
        codes["Primary Site"] = codes["Primary Site"].lstrip("C")
        # Check number of digits
        if len(codes["Primary Site"]) != 3:
            # TODO - May want to infer the correct 3-digit code from the 1/2 digit code, but for now just raise an error
            raise ValueError(
                f"Primary Site code must be 3 digits, got: {codes['Primary Site']}"
            )
        # Convert to int for comparison
        try:
            codes["Primary Site"] = int(codes["Primary Site"])
        except ValueError:
            raise ValueError(f"Invalid Primary Site code: {codes['Primary Site']}")

    # Convert string code lists in the df to lists of codes for each code type
    grouping_df[required_cols["Histology"]] = grouping_df[
        required_cols["Histology"]
    ].apply(lambda x: [code.strip() for code in str(x).split(",")])
    grouping_df[required_cols["Behaviour"]] = grouping_df[
        required_cols["Behaviour"]
    ].apply(lambda x: [code.strip() for code in str(x).split(",")])

    # Convert string list (eg. "6,9,11,200" to list of ints to allow 1/2/3 digit codes
    grouping_df[required_cols["Primary Site"]] = grouping_df[
        required_cols["Primary Site"]
    ].apply(lambda x: [int(code.strip()) for code in str(x).split(",")])

    # Find rows in iccc_df where the codes exist in the values in the corresponding columns

    matching_rows = grouping_df[
        grouping_df.apply(
            lambda row: all(
                codes[code_type] in row[required_cols[code_type]] for code_type in codes
            ),
            axis=1,
        )
    ]

    return matching_rows


def get_cancer_groups_from_codes(grouping_df_in, classification_name, codes_in):
    """
    Vectorized match of many tumour-code rows to ICCC/NDRS grouping rows.
    NOTE: Multiple rows per patient may be returned if multiple groupings match the same tumour code row. These should be de-duplicated accordingly.

    Args:
        grouping_df_in (pd.DataFrame): ICCC or NDRS grouped code table.
        classification_name (str): "ICCC" or "NDRS".
        codes_in (pd.DataFrame): DataFrame with columns Histology, Primary Site, Behaviour.

    Returns:
        pd.DataFrame: Matched rows with code_row_id linking back to input rows.
    """

    if classification_name == "ICCC":
        required_cols = {
            "Histology": "ICD-O-3 Histology",
            "Primary Site": "ICD-O-3 Primary Site",
            "Behaviour": "ICD-O-3 Behavior",
        }
    elif classification_name == "NDRS":
        required_cols = {
            "Histology": "Morphology codes",
            "Primary Site": "Specific site codes",
            "Behaviour": "Behaviour codes",
        }
    else:
        raise ValueError(f"Unsupported classification_name: {classification_name}")

    # Check for required columns in input DataFrames.
    missing_group_cols = set(required_cols.values()) - set(grouping_df_in.columns)
    if missing_group_cols:
        raise ValueError(
            f"grouping_df_in missing required columns: {sorted(missing_group_cols)}"
        )

    # Create a DataFrame with a unique row ID for each input code row, and rename columns to standard names for processing.
    codes_df = codes_in.copy().reset_index()

    # NOTE - NDRS data may require additional processing to select the correct ICD-O3 codes
    # based on diagnosis date and coding system used at that time
    tumour_fields = {
        "SITE_ICDO3REV2011": "Primary Site",
        "MORPH_ICDO3REV2011": "Histology",
        "BEHAVIOUR_ICDO3REV2011": "Behaviour",
    }
    codes_df = codes_df.rename(columns=tumour_fields)
    codes_df = codes_df.rename(columns={"index": "code_row_id"})

    # Normalise input code values.
    codes_df["Histology"] = codes_df["Histology"].astype(str).str.strip()
    codes_df["Behaviour"] = codes_df["Behaviour"].astype(str).str.strip()
    codes_df["Primary Site"] = (
        codes_df["Primary Site"]
        .astype(str)
        .str.strip()
        .str.upper()
        .str.replace(".", "", regex=False)
        .str.removeprefix("C")
    )

    # Check for 3 digit codes only (but ignore NaN values)
    invalid_primary_site = (~codes_df["Primary Site"].str.fullmatch(r"\d{3}")) & (
        ~codes_df["Primary Site"].isna()
    )
    if invalid_primary_site.any():
        bad_values = (
            codes_df.loc[invalid_primary_site, "Primary Site"].drop_duplicates().head(5)
        )
        print(
            f"Warning: Primary Site codes found that do not have 3 digits after stripping prefix/suffix.\nExamples of invalid values: {bad_values.tolist()}"
        )

    grouping_df = grouping_df_in.copy().reset_index(drop=True)
    grouping_df["group_row_id"] = grouping_df.index

    # Create exploded lookup tables for Histology, Behaviour, and Primary Site (one row per group_row_id and single code value).
    hist_lookup = (
        grouping_df[["group_row_id", required_cols["Histology"]]]
        .assign(
            Histology=lambda d: d[required_cols["Histology"]].astype(str).str.split(",")
        )
        .explode("Histology")
    )
    hist_lookup["Histology"] = hist_lookup["Histology"].astype(str).str.strip()
    hist_lookup = hist_lookup[["group_row_id", "Histology"]].drop_duplicates()

    beh_lookup = (
        grouping_df[["group_row_id", required_cols["Behaviour"]]]
        .assign(
            Behaviour=lambda d: d[required_cols["Behaviour"]].astype(str).str.split(",")
        )
        .explode("Behaviour")
    )
    beh_lookup["Behaviour"] = beh_lookup["Behaviour"].astype(str).str.strip()
    beh_lookup = beh_lookup[["group_row_id", "Behaviour"]].drop_duplicates()

    site_lookup = (
        grouping_df[["group_row_id", required_cols["Primary Site"]]]
        .assign(
            **{
                "Primary Site": lambda d: (
                    d[required_cols["Primary Site"]]
                    .astype(str)
                    .str.replace("C", "", regex=False)
                    .str.replace(".", "", regex=False)
                    .str.split(",")
                    # These are done as a failsafe - it should also be done in load_and_process_ndrs_table()
                )
            }
        )
        .explode("Primary Site")
    )
    site_lookup["Primary Site"] = site_lookup["Primary Site"].astype(str).str.strip()

    site_lookup = site_lookup.dropna(subset=["Primary Site"])
    site_lookup = site_lookup[["group_row_id", "Primary Site"]].drop_duplicates()

    # Perform inner merges to find matching group_row_id for each code_row_id based on Histology, Primary Site, and Behaviour.
    hist_matches = codes_df[["code_row_id", "Histology"]].merge(
        hist_lookup, on="Histology", how="inner"
    )
    site_matches = codes_df[["code_row_id", "Primary Site"]].merge(
        site_lookup, on="Primary Site", how="inner"
    )
    beh_matches = codes_df[["code_row_id", "Behaviour"]].merge(
        beh_lookup, on="Behaviour", how="inner"
    )

    matched_keys = (
        hist_matches[["code_row_id", "group_row_id"]]
        .merge(
            site_matches[["code_row_id", "group_row_id"]],
            on=["code_row_id", "group_row_id"],
            how="inner",
        )
        .merge(
            beh_matches[["code_row_id", "group_row_id"]],
            on=["code_row_id", "group_row_id"],
            how="inner",
        )
        .drop_duplicates()
    )

    matched_rows = matched_keys.merge(grouping_df, on="group_row_id", how="left")

    matched_rows = (
        codes_df.merge(matched_rows, on="code_row_id", how="left")
        .sort_values(["code_row_id", "group_row_id"])
        .reset_index(drop=True)
    )

    if classification_name == "NDRS":
        groups_by_code_row = get_ndrs_groups_from_rows(matched_rows)
        matched_rows["all_cancer_groups"] = matched_rows["code_row_id"].map(
            lambda code_row_id: sorted(groups_by_code_row.get(int(code_row_id), set()))
        )

    # Classify any rows with no matches as "Unclassified" in the group columns.
    matched_rows["all_cancer_groups"] = matched_rows["all_cancer_groups"].apply(
        lambda x: x if isinstance(x, list) and len(x) > 0 else ["Not classified"]
    )

    # Classify any rows with no matches as "Unclassified" in the Diagnostic group and Diagnostic sub group columns.
    # Only if BOTH cols are empty
    matched_rows.loc[
        matched_rows["Diagnostic group"].isna()
        & matched_rows["Diagnostic sub group"].isna(),
        ["Diagnostic group", "Diagnostic sub group"],
    ] = "N Not classified"

    # Rename cols back
    matched_rows = matched_rows.rename(
        columns={
            "Histology": "MORPH_ICDO3REV2011",
            "Primary Site": "SITE_ICDO3REV2011",
            "Behaviour": "BEHAVIOUR_ICDO3REV2011",
        }
    )

    # Verify that number of unique PATIENTID is the same in codes_df and matched_rows
    if "PATIENTID" in codes_df.columns and "PATIENTID" in matched_rows.columns:
        unique_patients_codes_df = codes_df["PATIENTID"].nunique()
        unique_patients_matched_rows = matched_rows["PATIENTID"].nunique()
        if unique_patients_codes_df != unique_patients_matched_rows:
            raise ValueError(
                f"Mismatch in unique PATIENTID count: codes_df has {unique_patients_codes_df}, matched_rows has {unique_patients_matched_rows}"
            )

    return matched_rows


def get_ndrs_groups_from_rows(rows):
    """
    Extract NDRS group names from matched rows.

    Supported inputs:
    - Legacy single-code result rows (no `code_row_id`): returns `set[str]`.
    - Vectorized batch result rows from `get_cancer_groups_from_codes` (has
      `code_row_id`): returns `dict[int, set[str]]` keyed by input code row.
    """

    required_cols = {"Diagnostic sub group", "Diagnostic group"}
    missing_cols = required_cols - set(rows.columns)
    if missing_cols:
        raise ValueError(f"rows missing required columns: {sorted(missing_cols)}")

    # Remove anything in brackets before the group name (e.g., "(a.1) Lymphoid Leukemias" -> "Lymphoid Leukemias")
    def normalise_sub_group(value: object) -> str | None:
        if pd.isna(value):
            return None
        name = str(value).split(")", 1)[-1].strip()
        return name or None

    # Remove anything before the first space in the group name (e.g., "Ia Lymphoid Leukemias" -> "Lymphoid Leukemias")
    def normalise_parent_group(value: object) -> str | None:
        if pd.isna(value):
            return None
        text = str(value).strip()
        if not text:
            return None
        return text.split(" ", 1)[-1].strip()

    # Legacy behavior: one input code -> one set of matching NDRS groups.
    if "code_row_id" not in rows.columns:
        sub_groups = {
            name
            for name in rows["Diagnostic sub group"].map(normalise_sub_group)
            if name is not None
        }
        parent_groups = {
            name
            for name in rows["Diagnostic group"].map(normalise_parent_group)
            if name is not None
        }
        return sub_groups.union(parent_groups)

    # Vectorized behavior: many input codes -> map each code_row_id to its
    # unique set of matching NDRS groups.
    groups_by_code_row: dict[int, set[str]] = {}
    grouped_rows = rows.groupby("code_row_id", sort=True)
    for code_row_id, grouped in grouped_rows:
        sub_groups = {
            name
            for name in grouped["Diagnostic sub group"].map(normalise_sub_group)
            if name is not None
        }
        parent_groups = {
            name
            for name in grouped["Diagnostic group"].map(normalise_parent_group)
            if name is not None
        }
        groups_by_code_row[int(code_row_id)] = sub_groups.union(parent_groups)

    return groups_by_code_row
