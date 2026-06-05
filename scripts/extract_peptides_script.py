"""
========================================================
Peptide Extractor for ToxinPred
SARS-CoV-2 Epitope Filtering Pipeline
========================================================
This script reads your Filtered_Epitopes_v3.xlsx file
and extracts all peptide sequences into FASTA format
ready to paste into ToxinPred.

HOW TO USE:
1. Place this script in your MyProject folder
   (same folder as Filtered_Epitopes_v3.xlsx)
2. Run in Command Prompt:
   python extract_peptides.py
3. Output files:
   - All_Peptides.fasta        (all 524 peptides)
   - MHCI_Peptides.fasta       (MHC-I only)
   - MHCII_Peptides.fasta      (MHC-II only)
   - Bcell_Peptides.fasta      (B-cell only)
4. Paste contents into ToxinPred website
========================================================
"""

import pandas as pd
import os

# ─── INPUT/OUTPUT ──────────────────────────────────────
INPUT_FILE  = "Filtered_Epitopes_v3.xlsx"
OUTPUT_DIR  = "ToxinPred_Input"

# ======================================================
# MAIN SCRIPT
# ======================================================
def main():
    print("=" * 55)
    print("  Peptide Extractor for ToxinPred")
    print("=" * 55)

    # Create output folder
    if not os.path.exists(OUTPUT_DIR):
        os.makedirs(OUTPUT_DIR)
        print(f"\n  Created folder: {OUTPUT_DIR}/")

    # Read Excel file
    print(f"\n  Reading: {INPUT_FILE}...")
    try:
        df = pd.read_excel(INPUT_FILE, sheet_name="All Epitopes")
    except FileNotFoundError:
        print(f"\n  ERROR: Could not find {INPUT_FILE}")
        print("  Make sure the Excel file is in the same folder!")
        return

    print(f"  Found {len(df)} total epitopes")

    # ── Write All Peptides FASTA ──────────────────────
    all_fasta_path = os.path.join(OUTPUT_DIR, "All_Peptides.fasta")
    count_all = 0
    with open(all_fasta_path, "w") as f:
        for idx, row in df.iterrows():
            peptide  = str(row["Peptide"]).strip()
            seq_name = str(row["Sequence"]).strip()
            ep_type  = str(row["Type"]).strip()
            position = str(row["Position"]).strip()

            # Skip single residues (B-cell individual residues)
            if len(peptide) < 6:
                continue

            # Write FASTA entry
            header = f">EP{idx+1}|{ep_type}|{seq_name}|pos:{position}"
            f.write(f"{header}\n{peptide}\n")
            count_all += 1

    print(f"\n  All_Peptides.fasta     → {count_all} peptides")

    # ── Write per-type FASTA files ────────────────────
    for ep_type in ["MHC-I", "MHC-II", "B-cell"]:
        df_type = df[df["Type"] == ep_type].copy()
        safe_name = ep_type.replace("-", "").replace(" ", "_")
        fasta_path = os.path.join(OUTPUT_DIR, f"{safe_name}_Peptides.fasta")

        count = 0
        with open(fasta_path, "w") as f:
            for idx, row in df_type.iterrows():
                peptide  = str(row["Peptide"]).strip()
                seq_name = str(row["Sequence"]).strip()
                position = str(row["Position"]).strip()

                if len(peptide) < 6:
                    continue

                header = f">EP{idx+1}|{ep_type}|{seq_name}|pos:{position}"
                f.write(f"{header}\n{peptide}\n")
                count += 1

        print(f"  {safe_name}_Peptides.fasta → {count} peptides")

    # ── Instructions ──────────────────────────────────
    print("\n" + "=" * 55)
    print("  DONE! Next steps:")
    print("=" * 55)
    print("""
  1. Go to: webs.iiitd.edu.in/raghava/toxinpred

  2. For each FASTA file:
     - Open the file in Notepad
     - Copy ALL contents (Ctrl+A → Ctrl+C)
     - Paste into ToxinPred text box
     - Select: SVM based method
     - Threshold: 0 (default)
     - Click Submit

  3. ToxinPred will label each peptide as:
     - TOXIN    → ❌ Remove this peptide
     - NON-TOXIN → ✅ Keep this peptide

  4. Download/save ToxinPred results
     Name them:
     - MHCI_ToxinPred.txt
     - MHCII_ToxinPred.txt
     - Bcell_ToxinPred.txt

  NOTE: ToxinPred has a limit of ~500 sequences
  per submission — use the separate type files
  (MHCI, MHCII, Bcell) instead of All_Peptides!
    """)
    print("=" * 55)


if __name__ == "__main__":
    main()
