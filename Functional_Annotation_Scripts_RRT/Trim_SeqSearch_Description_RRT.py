#Author: Rafeed Rahman Turjya
#Address: Kissinger Lab, UGA
#Upload Date: 12/21/2026
#Script Description: Generate a trimmed call from the SeqSearch Description of the EnTAP Output
#Script Aim: Generate a single column called "SeqSearch_Description_Trimmed"
#Note:Will need a specific input file as argument (Provided in Supplementary File 1)
#Input File Generation: Trimmed down ENTAP output with R (Command provide in the R commands)
#Disclaimer: Script generated using prompts in ChatGPT

#!/usr/bin/env python3
"""
Script: Trim_SeqSearch_Description.py
Description: Append trimmed UniProt and NCBI protein descriptions to a TSV file.
"""

#!/usr/bin/env python3
"""Append trimmed UniProt and NCBI protein descriptions to a TSV file."""

import argparse
import csv
import re
from pathlib import Path


SOURCE = "SeqSearch_Description"
TARGET = "SeqSearch_Description_Trimmed"


def trim_description(value):
    if not value.strip() or value.strip().lower() == "nan":
        return value
    description = value.strip()
    if description.startswith(("tr|", "sp|")):
        # Remove the leading UniProt identifier.
        description = re.sub(r"^(?:tr|sp)\|\S+\s+", "", description, count=1)
    else:
        # Remove a leading RefSeq or GenBank protein accession.
        description = re.sub(
            r"^(?:[A-Z]{2}_\d+|[A-Z]{3}\d{5,})(?:\.\d+)?\s+",
            "",
            description,
            count=1,
        )
    # Remove UniProt organism metadata beginning with OS=.
    description = re.split(r"\s+OS=", description, maxsplit=1)[0].strip()
    # Remove a trailing NCBI [organism name].
    return re.sub(r"\s+\[[^\[\]]+\]$", "", description).strip()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Input TSV file")
    parser.add_argument("-o", "--output", type=Path, help="Output TSV file")
    args = parser.parse_args()
    output = args.output or args.input.with_name(args.input.stem + "_trimmed.tsv")

    if args.input.resolve() == output.resolve():
        parser.error("Input and output must be different files.")

    with args.input.open("r", encoding="utf-8-sig", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        if not reader.fieldnames or SOURCE not in reader.fieldnames:
            parser.error(f"Input must contain the column {SOURCE!r}.")
        if TARGET in reader.fieldnames:
            parser.error(f"The column {TARGET!r} already exists.")

        with output.open("w", encoding="utf-8", newline="") as destination:
            writer = csv.DictWriter(
                destination,
                fieldnames=reader.fieldnames + [TARGET],
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            for row in reader:
                row[TARGET] = trim_description(row[SOURCE] or "")
                writer.writerow(row)

    print(f"Output written to: {output}")


if __name__ == "__main__":
    main()
