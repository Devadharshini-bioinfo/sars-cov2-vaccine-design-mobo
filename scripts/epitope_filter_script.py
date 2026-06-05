"""
========================================================
SARS-CoV-2 Epitope Filtering Script v3.0
Traditional Immunoinformatics Pipeline
========================================================
FIXES in v3.0:
- BepiPred FASTA parsing fixed:
    UPPERCASE residues = predicted B-cell epitopes
    lowercase residues = non-epitope regions
- MHC-II threshold tightened to 0.1
- Extracts continuous uppercase regions as epitopes

HOW TO USE:
1. Place this script in your MyProject folder
2. Folder structure:
   MyProject/
   ├── epitope_filter_v3.py
   ├── MHCI/
   │   ├── Wuhan_Spike_MHCI.txt
   │   └── ... (all 8 txt files)
   ├── MHCII/
   │   ├── Wuhan_Spike_MHCII.txt
   │   └── ... (all 8 txt files)
   └── Bcell/
       ├── Wuhan_Spike_top50.fasta
       └── ... (all 8 fasta files)

3. Run in Command Prompt:
   python epitope_filter_v3.py

4. Output: "Filtered_Epitopes_v3.xlsx"
========================================================
"""

import os
import re
import pandas as pd
import glob

# ─── THRESHOLDS ────────────────────────────────────────
MHCI_RANK_THRESHOLD  = 0.5   # %Rank_EL < 0.5 = strong binder
MHCII_RANK_THRESHOLD = 0.0002  # %Rank < 0.0002 = absolute top binders only
MIN_BCELL_LENGTH     = 6     # minimum epitope length to keep

# ─── FOLDER PATHS ──────────────────────────────────────
MHCI_FOLDER  = "MHCI"
MHCII_FOLDER = "MHCII"
BCELL_FOLDER = "Bcell"
OUTPUT_FILE  = "Filtered_Epitopes_v3.xlsx"


# ======================================================
# FUNCTION 1: Parse MHC-I result files
# ======================================================
def parse_mhci_file(filepath):
    """
    Reads NetMHCpan output txt file.
    Keeps epitopes where %Rank_EL < threshold.
    """
    results = []
    filename = os.path.basename(filepath)
    sequence_name = filename.replace("_MHCI.txt", "")

    try:
        with open(filepath, "r") as f:
            lines = f.readlines()

        for line in lines:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("-"):
                continue
            if "Peptide" in line and "Rank" in line:
                continue

            parts = line.split()
            if len(parts) >= 12:
                try:
                    pos      = int(parts[0])
                    hla      = parts[1]
                    peptide  = parts[2]
                    score_el = float(parts[11])
                    rank_el  = float(parts[12])

                    if rank_el < MHCI_RANK_THRESHOLD:
                        bind_level = "Strong Binder" if rank_el < 0.5 else "Weak Binder"
                        results.append({
                            "Sequence"   : sequence_name,
                            "Position"   : pos,
                            "HLA"        : hla,
                            "Peptide"    : peptide,
                            "Length"     : len(peptide),
                            "Score_EL"   : round(score_el, 6),
                            "%Rank_EL"   : round(rank_el, 3),
                            "Bind_Level" : bind_level,
                            "Type"       : "MHC-I",
                        })
                except (ValueError, IndexError):
                    continue

    except FileNotFoundError:
        print(f"  WARNING: File not found → {filepath}")

    return results


# ======================================================
# FUNCTION 2: Parse MHC-II result files
# ======================================================
def parse_mhcii_file(filepath):
    """
    Reads NetMHCIIpan output txt file.
    Keeps epitopes where %Rank < threshold.
    """
    results = []
    filename = os.path.basename(filepath)
    sequence_name = filename.replace("_MHCII.txt", "")

    try:
        with open(filepath, "r") as f:
            lines = f.readlines()

        for line in lines:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("-"):
                continue
            if "Peptide" in line and "Rank" in line:
                continue

            parts = line.split()
            if len(parts) >= 8:
                try:
                    pos     = int(parts[0])
                    hla     = parts[1]
                    peptide = parts[2]
                    rank    = float(parts[7])

                    if rank < MHCII_RANK_THRESHOLD:
                        bind_level = "Strong Binder" if rank < 0.1 else "Weak Binder"
                        results.append({
                            "Sequence"   : sequence_name,
                            "Position"   : pos,
                            "HLA"        : hla,
                            "Peptide"    : peptide,
                            "Length"     : len(peptide),
                            "Score_EL"   : "-",
                            "%Rank_EL"   : round(rank, 3),
                            "Bind_Level" : bind_level,
                            "Type"       : "MHC-II",
                        })
                except (ValueError, IndexError):
                    continue

    except FileNotFoundError:
        print(f"  WARNING: File not found → {filepath}")

    return results


# ======================================================
# FUNCTION 3: Parse B-cell FASTA files (BepiPred 3.0)
# ======================================================
def parse_bcell_fasta(filepath):
    """
    Reads BepiPred 3.0 top50 FASTA file.
    UPPERCASE letters = predicted B-cell epitope residues
    lowercase letters = non-epitope residues

    Extracts continuous UPPERCASE regions as epitopes.
    Keeps only epitopes >= MIN_BCELL_LENGTH residues.
    """
    results = []
    filename = os.path.basename(filepath)
    sequence_name = filename.replace("_top50.fasta", "").replace(".fasta", "")

    try:
        with open(filepath, "r") as f:
            content = f.read()

        # Parse FASTA — get sequence only (skip header lines)
        lines = content.strip().split("\n")
        sequence = ""
        for line in lines:
            if not line.startswith(">"):
                sequence += line.strip()

        if not sequence:
            print(f"  WARNING: No sequence found in {filename}")
            return results

        # Find all continuous UPPERCASE regions (epitopes)
        # Pattern: one or more uppercase letters
        epitope_pattern = re.compile(r'[A-Z]+')
        matches = epitope_pattern.finditer(sequence)

        epitope_count = 0
        for match in matches:
            epitope_seq = match.group()
            start_pos   = match.start() + 1  # 1-based position
            end_pos     = match.end()
            length      = len(epitope_seq)

            # Only keep epitopes >= minimum length
            if length >= MIN_BCELL_LENGTH:
                epitope_count += 1
                results.append({
                    "Sequence"   : sequence_name,
                    "Position"   : f"{start_pos}-{end_pos}",
                    "HLA"        : "B-cell",
                    "Peptide"    : epitope_seq,
                    "Length"     : length,
                    "Score_EL"   : "-",
                    "%Rank_EL"   : "-",
                    "Bind_Level" : "B-cell Epitope",
                    "Type"       : "B-cell",
                })

        print(f"  → Found {epitope_count} B-cell epitopes (length >= {MIN_BCELL_LENGTH})")

    except FileNotFoundError:
        print(f"  WARNING: File not found → {filepath}")
    except Exception as e:
        print(f"  WARNING: Could not parse {filepath}: {e}")

    return results


# ======================================================
# MAIN SCRIPT
# ======================================================
def main():
    print("=" * 55)
    print("  SARS-CoV-2 Epitope Filtering Script v3.0")
    print("=" * 55)

    all_results = []

    # ── Process MHC-I files ───────────────────────────
    print("\n[1/3] Processing MHC-I files...")
    mhci_files = glob.glob(os.path.join(MHCI_FOLDER, "*.txt"))
    if not mhci_files:
        print(f"  WARNING: No .txt files found in '{MHCI_FOLDER}' folder!")
    for f in sorted(mhci_files):
        print(f"  Reading: {os.path.basename(f)}")
        results = parse_mhci_file(f)
        print(f"  → {len(results)} MHC-I epitopes passed filter")
        all_results.extend(results)

    # ── Process MHC-II files ──────────────────────────
    print("\n[2/3] Processing MHC-II files...")
    mhcii_files = glob.glob(os.path.join(MHCII_FOLDER, "*.txt"))
    if not mhcii_files:
        print(f"  WARNING: No .txt files found in '{MHCII_FOLDER}' folder!")
    for f in sorted(mhcii_files):
        print(f"  Reading: {os.path.basename(f)}")
        results = parse_mhcii_file(f)
        print(f"  → {len(results)} MHC-II epitopes passed filter")
        all_results.extend(results)

    # ── Process B-cell FASTA files ────────────────────
    print("\n[3/3] Processing B-cell FASTA files...")
    bcell_files = glob.glob(os.path.join(BCELL_FOLDER, "*.fasta"))
    if not bcell_files:
        print(f"  WARNING: No .fasta files found in '{BCELL_FOLDER}' folder!")
        print(f"  Make sure your files end with .fasta")
    for f in sorted(bcell_files):
        print(f"  Reading: {os.path.basename(f)}")
        results = parse_bcell_fasta(f)
        all_results.extend(results)

    # ── Save to Excel ─────────────────────────────────
    print(f"\n  Saving results to '{OUTPUT_FILE}'...")

    if not all_results:
        print("\n  No epitopes passed the filters!")
        print("  Check your file names and folder structure.")
        return

    df = pd.DataFrame(all_results)

    # Sort results
    df_mhci  = df[df["Type"] == "MHC-I"].sort_values("%Rank_EL")
    df_mhcii = df[df["Type"] == "MHC-II"].sort_values("%Rank_EL")
    df_bcell = df[df["Type"] == "B-cell"].sort_values("Length", ascending=False)
    df_all   = pd.concat([df_mhci, df_mhcii, df_bcell])

    with pd.ExcelWriter(OUTPUT_FILE, engine="openpyxl") as writer:

        # Sheet 1: All epitopes
        df_all.to_excel(writer, sheet_name="All Epitopes", index=False)

        # Sheet 2: MHC-I
        if not df_mhci.empty:
            df_mhci.to_excel(writer, sheet_name="MHC-I Epitopes", index=False)

        # Sheet 3: MHC-II
        if not df_mhcii.empty:
            df_mhcii.to_excel(writer, sheet_name="MHC-II Epitopes", index=False)

        # Sheet 4: B-cell
        if not df_bcell.empty:
            df_bcell.to_excel(writer, sheet_name="B-cell Epitopes", index=False)

        # Sheet 5: Summary per sequence
        summary_rows = []
        for seq in sorted(df_all["Sequence"].unique()):
            row = {"Sequence": seq}
            for etype in ["MHC-I", "MHC-II", "B-cell"]:
                count = len(df_all[(df_all["Sequence"] == seq) &
                                   (df_all["Type"] == etype)])
                row[etype] = count
            row["Total"] = sum([row["MHC-I"], row["MHC-II"], row["B-cell"]])
            summary_rows.append(row)

        summary_df = pd.DataFrame(summary_rows)
        summary_df.to_excel(writer, sheet_name="Summary", index=False)

    # ── Final output ──────────────────────────────────
    print("\n" + "=" * 55)
    print(f"  DONE!")
    print(f"  MHC-I   : {len(df_mhci)} epitopes")
    print(f"  MHC-II  : {len(df_mhcii)} epitopes")
    print(f"  B-cell  : {len(df_bcell)} epitopes")
    print(f"  TOTAL   : {len(df_all)} epitopes")
    print(f"\n  Output  : {OUTPUT_FILE}")
    print("=" * 55)


if __name__ == "__main__":
    main()
