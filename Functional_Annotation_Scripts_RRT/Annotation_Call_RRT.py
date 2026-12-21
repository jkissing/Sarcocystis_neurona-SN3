#Author: Rafeed Rahman Turjya
#Address: Kissinger Lab, UGA
#Upload Date: 08/24/2026
#Script Description: Generate a single annotation call from multiple annotations
#Script Aim: Generate a column called "Final_Call"
#Note:Will need input file as argument
#Disclaimer: Script generated using prompts in Google Gemini

#!/usr/bin/env python3
import argparse
import pandas as pd
import numpy as np
import sys

def is_empty(val):
    """Helper function to check for true nulls, empty strings, or text 'nan'."""
    return pd.isna(val) or str(val).strip() == '' or str(val).strip().lower() == 'nan'

def determine_final_call(row):
    # --- RULE 1 ---
    # If a row has a value in "SeqSearch_Desc_clean"
    if not is_empty(row['SeqSearch_Description_Trimmed']):
        return row['SeqSearch_Description_Trimmed']
    
    # --- RULE 2 ---
    # If no "SeqSearch_Desc_clean", but has a value in "InterPro_Call"
    if not is_empty(row['InterPro_Call']):
        return row['InterPro_Call']
        
    # --- RULE 3 ---
    # If no InterPro_Call, use "Database_EggNOG_Protein_Domains"
    if not is_empty(row['Database_EggNOG_Protein_Domains']):
        return row['Database_EggNOG_Protein_Domains']
        
    # --- RULE 4 ---
    # If no Protein Domains, use "Database_EggNOG_Description"
    if not is_empty(row['Database_EggNOG_Description']):
        return row['Database_EggNOG_Description']
    
    # --- RULE 5 ---
    # If no EggNOG Description, use "Database_EggNOG_KEGG_KO"
    if not is_empty(row['Database_EggNOG_KEGG_KO']):
        return row['Database_EggNOG_KEGG_KO']
    
    # --- RULE 6 (Structural Fallback Layer) ---
    # Determine base call using OrthoMCL_Orthogroup
    if not is_empty(row['OrthoMCL_Orthogroup']):
        base_call = "conserved protein"
    else:
        base_call = "hypothetical protein"
        
    # Structural prefix logic
    has_sp = str(row['SignalP_Prediction']).strip() == 'SP'
    has_tm = str(row['DeepTMHMM_Prediction']).strip() in ['TM', 'SP+TM']
    
    prefix = ""
    if has_sp and has_tm:
        prefix = "signal peptide and transmembrane domain-containing "
    elif has_sp and not has_tm:
        prefix = "signal peptide domain-containing "
    elif not has_sp and has_tm:
        prefix = "transmembrane domain-containing "
        
    return f"{prefix}{base_call}"

def main():
    parser = argparse.ArgumentParser(description="Generate 'Final_Call' annotations based on sequential priority rules.")
    parser.add_argument("-i", "--input", required=True, help="Path to the input TSV file.")
    parser.add_argument("-o", "--output", required=True, help="Path/name for the final annotated output TSV file.")
    
    args = parser.parse_args()
    
    print(f"Reading input file: {args.input}...")
    try:
        # Load dataset
        df = pd.read_csv(args.input, sep='\t', low_memory=False)
    except Exception as e:
        print(f"Error reading file: {e}", file=sys.stderr)
        sys.exit(1)
        
    # Verify mandatory columns exist before proceeding
    required_cols = [
        'SeqSearch_Description_Trimmed', 'InterPro_Call', 'Database_EggNOG_Protein_Domains', 
        'Database_EggNOG_Description', 'Database_EggNOG_KEGG_KO', 
        'OrthoMCL_Orthogroup', 'SignalP_Prediction', 'DeepTMHMM_Prediction'
    ]
    
    missing_cols = [col for col in required_cols if col not in df.columns]
    if missing_cols:
        print(f"Error: The input file is missing required columns: {missing_cols}", file=sys.stderr)
        sys.exit(1)
        
    print("Applying structural annotation rules...")
    df['Final_Call'] = df.apply(determine_final_call, axis=1)
    
    print(f"Writing updated dataset to: {args.output}...")
    try:
        df.to_csv(args.output, sep='\t', index=False)
        print("Processing completed successfully!")
    except Exception as e:
        print(f"Error saving file: {e}", file=sys.stderr)
        sys.exit(1)

if __name__ == "__main__":
    main()