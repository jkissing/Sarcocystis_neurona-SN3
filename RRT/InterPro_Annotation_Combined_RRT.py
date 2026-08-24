#Author: Rafeed Rahman Turjya
#Address: Kissinger Lab, UGA
#Upload Date: 08/24/2026
#Script Description: Generate a single annotation call from Filtered InterPro results
#Script Aim: Generate a single column called "InterPro_Call"
#Note:Will need a specific input file as argument (Provided in Supplementary File 1)
#Input File Generation: Manually on excel by only keeping hits with E-value less than 10E-5 that come from Pfam, SUPERFAMILY, PANTHER, or Gene3D
#Disclaimer: Script generated using prompts in Google Gemini

#!/usr/bin/env python3
"""
Script: interpro_call.py
Description: Generates a two-column summary ('protein', 'InterPro_Call') from 
             an InterPro tsv annotation file based on customized selection rules.
"""

import argparse
import sys
import pandas as pd

def process_protein_calls(group):
    # Ensure E-Value is numeric for sorting/finding minimums safely
    e_vals = pd.to_numeric(group['E-Value'], errors='coerce')
    
    # Pre-calculate condition masks
    has_interpro = group['InterPro ID'] != '-'
    is_pfam_or_ssf = group['DB'].str.lower().isin(['pfam', 'superfamily'])

    # --- RULE 1 ---
    # Rows with InterPro ID AND (DB is Pfam or Superfamily)
    rule1_cond = has_interpro & is_pfam_or_ssf
    rule1_rows = group[rule1_cond]
    if not rule1_rows.empty:
        # Avoid idxmin() crashing if all E-values are NaN by filling with infinity
        idx = e_vals.loc[rule1_rows.index].fillna(float('inf')).idxmin()
        return group.loc[idx, 'InterPro Description']
    
    # --- RULE 2 ---
    # Rows with NO InterPro ID AND (DB is Pfam or Superfamily)
    rule2_cond = (~has_interpro) & is_pfam_or_ssf
    rule2_rows = group[rule2_cond]
    if not rule2_rows.empty:
        idx = e_vals.loc[rule2_rows.index].fillna(float('inf')).idxmin()
        return group.loc[idx, 'Name']
    
    # --- RULE 3 ---
    # Protein with NO Pfam or Superfamily in DB, but has rows with valid InterPro ID
    rule3_cond = has_interpro
    rule3_rows = group[rule3_cond]
    if not rule3_rows.empty:
        idx = e_vals.loc[rule3_rows.index].fillna(float('inf')).idxmin()
        return group.loc[idx, 'InterPro Description']
        
    # --- RULE 4 ---
    # Neither Pfam/Superfamily nor any InterPro ID matched
    return None

def main():
    parser = argparse.ArgumentParser(
        description="Process InterPro TSV data into a two-column summary per protein sequence."
    )
    parser.add_argument(
        '-i', '--input', 
        required=True, 
        help="Path to the input TSV file (e.g., SN3_all_InterPro_filtered_processed.tsv)"
    )
    parser.add_argument(
        '-o', '--output', 
        required=True, 
        help="Path where the output TSV file should be saved"
    )
    
    args = parser.parse_args()

    print(f"Reading input file: {args.input} ...")
    try:
        # Load complete dataset
        df = pd.read_csv(args.input, sep='\t', low_memory=False)
    except Exception as e:
        print(f"Error reading file: {e}", file=sys.stderr)
        sys.exit(1)

    # Validate that required columns exist
    required_cols = {'Protein', 'DB', 'Name', 'E-Value', 'InterPro ID', 'InterPro Description'}
    missing_cols = required_cols - set(df.columns)
    if missing_cols:
        print(f"Error: Missing expected columns in input file: {missing_cols}", file=sys.stderr)
        sys.exit(1)

    print("Processing rules across all unique protein groups...")
    # Group by unique protein and apply the sequential rules
    results = df.groupby('Protein', sort=False).apply(process_protein_calls).reset_index()
    results.columns = ['protein', 'InterPro_Call']

    print(f"Saving results to: {args.output} ...")
    results.to_csv(args.output, sep='\t', index=False)
    print("Done!")

if __name__ == '__main__':
    main()