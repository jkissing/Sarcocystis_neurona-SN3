#Author: Rafeed Rahman Turjya
#Address: Kissinger Lab, UGA
#Upload Date: 12/21/2026
#Script Description: Generate a single annotation call from Filtered InterPro results
#Script Aim: Generate a single column called "InterPro_Call"
#Note:Will need a specific input file as argument (Provided in Supplementary File 1)
#Input File Generation: Manually on excel by only keeping hits with E-value less than 10E-5 that come from Pfam, SUPERFAMILY, PANTHER, or CATH-Gene3D
#Disclaimer: Script generated using prompts in ChatGPT and Google Gemini

#!/usr/bin/env python3
"""
Description: Generates a two-column summary ('Protein_ID', 'InterPro_Call') from 
             an InterPro tsv annotation file based on customized selection rules.
"""

import argparse
import sys

import pandas as pd


REQUIRED_COLUMNS = {
    "Protein_ID",
    "Source_DB",
    "Description",
    "E-Value",
    "InterPro_Entry",
    "InterPro_Description",
}

# Database order takes precedence over E-value.
# True means an InterPro ID must be present; False means it must be absent.
# PANTHER and CATH-Gene3D require a usable InterPro description and have
# no fallback tier for their database descriptions.
PRIORITY = (
    ("pfam", True),
    ("pfam", False),
    ("panther", True),
    ("superfamily", True),
    ("superfamily", False),
    ("cath-gene3d", True),
)


def clean_value(value):
    """Treat missing values, empty strings, and '-' as missing."""
    if pd.isna(value):
        return None

    value = str(value).strip()
    return None if value in ("", "-") else value


def normalize_database(value):
    """Normalize source names, including InterProScan's Gene3D label."""
    value = clean_value(value)
    if value is None:
        return None

    key = value.casefold().replace("-", "").replace("_", "")
    key = "".join(key.split())

    return {
        "pfam": "pfam",
        "panther": "panther",
        "superfamily": "superfamily",
        "gene3d": "cath-gene3d",
        "cathgene3d": "cath-gene3d",
    }.get(key)


def process_protein_calls(group):
    """Return the best usable description for one protein, or None."""
    # Use unique positional labels for reliable selection, even when the
    # function is called independently with duplicate DataFrame indices.
    group = group.reset_index(drop=True)

    sources = group["Source_DB"].map(normalize_database)
    has_interpro = group["InterPro_Entry"].map(clean_value).notna()
    interpro_descriptions = group["InterPro_Description"].map(clean_value)
    database_descriptions = group["Description"].map(clean_value)

    # Missing/nonnumeric E-values rank after numeric values. When all are
    # missing, or several share the minimum, idxmin selects the first row.
    e_values = pd.to_numeric(group["E-Value"], errors="coerce")
    e_values = e_values.fillna(float("inf"))

    for database, require_interpro in PRIORITY:
        descriptions = (
            interpro_descriptions if require_interpro
            else database_descriptions
        )

        eligible = (
            sources.eq(database)
            & has_interpro.eq(require_interpro)
            & descriptions.notna()
        )

        if eligible.any():
            idx = e_values.loc[eligible].idxmin()
            return descriptions.loc[idx]

    return None


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Process InterPro TSV data into a two-column summary "
            "per protein sequence."
        )
    )
    parser.add_argument(
        "-i", "--input", required=True,
        help="Path to the input TSV file",
    )
    parser.add_argument(
        "-o", "--output", required=True,
        help="Path where the output TSV file should be saved",
    )
    args = parser.parse_args()

    print(f"Reading input file: {args.input} ...")
    try:
        df = pd.read_csv(
            args.input,
            sep="\t",
            low_memory=False,
            dtype={"Protein_ID": "string"},
        )
    except Exception as exc:
        print(f"Error reading file: {exc}", file=sys.stderr)
        sys.exit(1)

    missing_columns = REQUIRED_COLUMNS - set(df.columns)
    if missing_columns:
        print(
            "Error: Missing expected columns in input file: "
            + ", ".join(sorted(missing_columns)),
            file=sys.stderr,
        )
        sys.exit(1)

    print("Processing rules across all unique protein groups...")
    # An explicit loop also handles a dataset whose calls are all None.
    # sort=False preserves protein order as first encountered in the input.
    results = pd.DataFrame(
        [
            (protein_id, process_protein_calls(group))
            for protein_id, group in df.groupby("Protein_ID", sort=False)
        ],
        columns=["Protein_ID", "InterPro_Call"],
    )

    print(f"Saving results to: {args.output} ...")
    results.to_csv(args.output, sep="\t", index=False, na_rep="")
    print("Done!")


if __name__ == "__main__":
    main()
