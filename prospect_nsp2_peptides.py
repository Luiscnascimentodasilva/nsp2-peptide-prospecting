#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-License-Identifier: MIT
"""
prospect_nsp2_peptides.py

Target-oriented screening pipeline for translated small ORF-derived peptides as
putative binders of the Chikungunya virus nsP2 protease domain (CHIKV nsP2pro).

Version: 1.0

Overview
--------
This script prioritizes peptide sequences according to physicochemical and
sequence-derived features compatible with peptide-protein binding to CHIKV nsP2pro.
The workflow was designed for translated smORF peptide FASTA files, such as those
obtained from genome mining tools. It calculates peptide descriptors, generates a
composite nsP2-oriented prioritization score, flags candidates with unfavorable
hemolysis-like physicochemical profiles, exports FASTA files for downstream docking,
and optionally integrates post hoc peptide-protein docking results.


from __future__ import annotations

import argparse
import math
import re
from pathlib import Path
from typing import Dict, Iterable, Tuple

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

__version__ = "1.0"

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")

BOMAN_ENERGIES = {
    "A": 0.057, "R": -0.198, "N": -0.165, "D": -0.170, "C": 0.041,
    "Q": -0.134, "E": -0.147, "G": -0.019, "H": -0.063, "I": 0.174,
    "L": 0.143, "K": -0.191, "M": 0.134, "F": 0.116, "P": -0.024,
    "S": -0.089, "T": -0.066, "W": 0.052, "Y": 0.038, "V": 0.080,
}

EISENBERG = {
    "A": 0.62, "R": -2.53, "N": -0.78, "D": -0.90, "C": 0.29,
    "Q": -0.85, "E": -0.74, "G": 0.48, "H": -0.40, "I": 1.38,
    "L": 1.06, "K": -1.50, "M": 0.64, "F": 1.19, "P": 0.12,
    "S": -0.18, "T": -0.05, "W": 0.81, "Y": 0.26, "V": 1.08,
}

HBOND_AA = set("NQSTYHDEKR")
AROMATIC_AA = set("FWYH")
BASIC_AA = set("KRH")
ACIDIC_AA = set("DE")
HYDROPHOBIC_AA = set("AILMFWYV")

EXPECTED_DOCKING_COLS = [
    "Docking_score",
    "Contact_Cys478",
    "Contact_His548",
    "Contact_Asn547",
    "Contact_Trp549",
]


def sanitize_sequence(seq: str) -> Tuple[str, str]:
    """Remove stop symbols and non-canonical amino acids from a peptide sequence."""
    s = (seq or "").upper().replace("*", "")
    cleaned = "".join(ch for ch in s if ch in VALID_AA)
    invalid = "".join(sorted(set(ch for ch in s if ch not in VALID_AA)))
    return cleaned, invalid


def boman_index(seq: str) -> float:
    """Calculate a Boman-like binding potential index from residue-level constants."""
    if not seq:
        return np.nan
    return sum(BOMAN_ENERGIES.get(a, 0.0) for a in seq) / len(seq)


def hydrophobic_moment(seq: str, angle_deg: float = 100.0) -> float:
    """Estimate the hydrophobic moment using an alpha-helical angular periodicity."""
    if not seq:
        return np.nan
    angle = math.radians(angle_deg)
    x = 0.0
    y = 0.0
    for i, aa in enumerate(seq):
        h = EISENBERG.get(aa, 0.0)
        x += h * math.cos(i * angle)
        y += h * math.sin(i * angle)
    return math.sqrt(x * x + y * y) / len(seq)


def calc_props(seq: str) -> Tuple[float, ...]:
    """Calculate physicochemical descriptors using Biopython ProtParam."""
    try:
        pa = ProteinAnalysis(seq)
        charge = pa.charge_at_pH(7.0)
        gravy = pa.gravy()
        helix, turn, sheet = pa.secondary_structure_fraction()
        arom = pa.aromaticity()
        p_i = pa.isoelectric_point()
        mw = pa.molecular_weight()
        instab = pa.instability_index()
        return charge, gravy, helix, sheet, turn, arom, p_i, mw, instab
    except Exception:
        return (np.nan,) * 9


def fraction(seq: str, aa_set: Iterable[str]) -> float:
    """Return the fraction of residues in a peptide belonging to a given residue set."""
    if not seq:
        return 0.0
    return sum(1 for aa in seq if aa in aa_set) / len(seq)


def longest_hydrophobic_run(seq: str) -> int:
    """Return the length of the longest continuous hydrophobic segment."""
    runs = re.findall(r"[AILMFWYV]+", seq)
    return max((len(r) for r in runs), default=0)


def cpp_proxy_score(seq: str, charge: float, gravy: float) -> float:
    """Calculate a heuristic CPP-like score based on charge, Lys/Arg fraction and hydrophobicity."""
    length = len(seq)
    if length == 0 or pd.isna(charge) or pd.isna(gravy):
        return 0.0
    frac_rk = (seq.count("K") + seq.count("R")) / length
    charge_component = 1 / (1 + math.exp(-charge / 1.5))
    frac_rk_component = np.clip(frac_rk / 0.25, 0, 1)
    gravy_component = math.exp(-((abs(gravy) - 0.35) ** 2) / (2 * 0.45 ** 2))
    score = 0.50 * charge_component + 0.40 * frac_rk_component + 0.10 * gravy_component
    return float(np.clip(score, 0, 1))


def hemolysis_heuristic(seq: str, charge: float, gravy: float, instab: float) -> str:
    """Flag peptides with a hydrophobic/cationic profile compatible with elevated hemolysis risk."""
    hydro_run = longest_hydrophobic_run(seq)
    if pd.isna(charge) or pd.isna(gravy):
        return "Not available"
    if charge >= 3 and gravy >= 0.45 and hydro_run >= 5:
        return "Risk"
    if gravy >= 0.80 and hydro_run >= 6:
        return "Risk"
    return "Low"


def gaussian_range(x: float, lo: float, hi: float, sigma_factor: float = 2.0) -> float:
    """Score values inside a preferred interval as 1.0 and penalize distance from the interval."""
    if pd.isna(x):
        return 0.0
    if lo <= x <= hi:
        return 1.0
    center = (lo + hi) / 2
    sigma = max((hi - lo) / sigma_factor, 1e-6)
    return float(math.exp(-((x - center) ** 2) / (2 * sigma ** 2)))


def logistic_positive(x: float, center: float = 0.0, scale: float = 0.15) -> float:
    """Convert a descriptor into a smooth positive score using a logistic function."""
    if pd.isna(x):
        return 0.0
    return float(1 / (1 + math.exp(-(x - center) / scale)))


def nsP2_binding_score(
    seq: str,
    charge: float,
    gravy: float,
    helix: float,
    boman: float,
    hmoment: float,
) -> Tuple[float, Dict[str, float]]:
    """Calculate a composite nsP2pro-oriented peptide prioritization score."""
    length = len(seq)
    if length == 0:
        return 0.0, {}

    length_c = gaussian_range(length, 10, 25, sigma_factor=1.8)
    charge_c = gaussian_range(charge, 1.0, 6.0, sigma_factor=2.2)
    gravy_c = gaussian_range(gravy, -0.9, 0.7, sigma_factor=2.0)
    helix_c = float(np.clip((helix or 0.0) / 0.25, 0, 1))
    boman_c = logistic_positive(boman, center=-0.02, scale=0.10)
    hmoment_c = float(np.clip((hmoment or 0.0) / 0.35, 0, 1))

    frac_hbond = fraction(seq, HBOND_AA)
    frac_basic = fraction(seq, BASIC_AA)
    frac_arom = fraction(seq, AROMATIC_AA)
    frac_acid = fraction(seq, ACIDIC_AA)
    frac_hydro = fraction(seq, HYDROPHOBIC_AA)

    hbond_c = gaussian_range(frac_hbond, 0.25, 0.65, sigma_factor=2.0)
    basic_c = gaussian_range(frac_basic, 0.08, 0.35, sigma_factor=2.0)
    arom_c = gaussian_range(frac_arom, 0.03, 0.22, sigma_factor=2.0)
    hydro_c = gaussian_range(frac_hydro, 0.25, 0.60, sigma_factor=2.0)

    penalty = 0.0
    if longest_hydrophobic_run(seq) >= 7:
        penalty += 0.12
    if frac_acid > 0.35:
        penalty += 0.08
    if seq.count("C") >= 3:
        penalty += 0.05
    if length < 8 or length > 35:
        penalty += 0.15

    score = (
        0.14 * length_c
        + 0.14 * charge_c
        + 0.12 * gravy_c
        + 0.10 * helix_c
        + 0.10 * hmoment_c
        + 0.13 * hbond_c
        + 0.10 * basic_c
        + 0.08 * arom_c
        + 0.06 * hydro_c
        + 0.03 * boman_c
    ) - penalty

    components = {
        "score_len": length_c,
        "score_charge": charge_c,
        "score_gravy": gravy_c,
        "score_helix": helix_c,
        "score_hmoment": hmoment_c,
        "score_hbond_frac": hbond_c,
        "score_basic_frac": basic_c,
        "score_arom_frac": arom_c,
        "score_hydro_frac": hydro_c,
        "score_boman": boman_c,
        "penalty": penalty,
    }
    return float(np.clip(score, 0, 1)), components


def classify_candidate(score: float, hemolysis: str, cpp_score: float) -> str:
    """Classify a peptide candidate from composite score, hemolysis flag and CPP-like score."""
    if score >= 0.78 and hemolysis != "Risk" and cpp_score >= 0.45:
        return "High priority"
    if score >= 0.62 and hemolysis != "Risk":
        return "Intermediate priority"
    return "Low priority"


def read_peptides_fasta(path: Path) -> pd.DataFrame:
    """Read a peptide FASTA file and return a sequence-level dataframe."""
    rows = []
    for rec in SeqIO.parse(str(path), "fasta"):
        raw = str(rec.seq)
        seq, invalid = sanitize_sequence(raw)
        rows.append(
            {
                "Peptide_ID": rec.id,
                "Description": rec.description,
                "Raw_Sequence": raw,
                "Sequence": seq,
                "Invalid_AA_Removed": invalid,
                "Input_Length": len(raw),
                "Length": len(seq),
            }
        )
    return pd.DataFrame(rows)


def write_fasta(df: pd.DataFrame, id_col: str, seq_col: str, out_path: Path) -> Path:
    """Write a dataframe subset to FASTA format."""
    df = df[df[seq_col].notna() & (df[seq_col].astype(str).str.len() > 0)].copy()
    with open(out_path, "w", encoding="utf-8") as fh:
        for _, row in df.iterrows():
            fh.write(f">{row[id_col]}\n{row[seq_col]}\n")
    return out_path


def annotate(df: pd.DataFrame) -> pd.DataFrame:
    """Calculate descriptors and prioritization labels for valid peptide sequences."""
    df = df.reset_index(drop=True).copy()

    prop_cols = [
        "Charge_pH7", "GRAVY", "Helix_Fraction", "Sheet_Fraction", "Turn_Fraction",
        "Aromaticity", "pI", "MW_Da", "Instability_Index",
    ]
    props = df["Sequence"].apply(lambda s: pd.Series(calc_props(s), index=prop_cols))
    props = props.reset_index(drop=True)
    df = pd.concat([df.reset_index(drop=True), props], axis=1)

    df["Boman_Index"] = df["Sequence"].apply(boman_index)
    df["Hydrophobic_Moment"] = df["Sequence"].apply(hydrophobic_moment)
    df["Frac_Basic_KRH"] = df["Sequence"].apply(lambda s: fraction(s, BASIC_AA))
    df["Frac_Acidic_DE"] = df["Sequence"].apply(lambda s: fraction(s, ACIDIC_AA))
    df["Frac_Hbond_AA"] = df["Sequence"].apply(lambda s: fraction(s, HBOND_AA))
    df["Frac_Aromatic_FWYH"] = df["Sequence"].apply(lambda s: fraction(s, AROMATIC_AA))
    df["Frac_Hydrophobic"] = df["Sequence"].apply(lambda s: fraction(s, HYDROPHOBIC_AA))
    df["Longest_Hydrophobic_Run"] = df["Sequence"].apply(longest_hydrophobic_run)
    df["CPP_Proxy_Score"] = df.apply(lambda r: cpp_proxy_score(r["Sequence"], r["Charge_pH7"], r["GRAVY"]), axis=1)
    df["Hemolysis_Heuristic"] = df.apply(lambda r: hemolysis_heuristic(r["Sequence"], r["Charge_pH7"], r["GRAVY"], r["Instability_Index"]), axis=1)

    scores = df.apply(lambda r: nsP2_binding_score(r["Sequence"], r["Charge_pH7"], r["GRAVY"], r["Helix_Fraction"], r["Boman_Index"], r["Hydrophobic_Moment"]), axis=1)
    df["nsP2_Binding_Score"] = scores.apply(lambda x: x[0])

    comp_df = pd.DataFrame([x[1] for x in scores]).reset_index(drop=True)
    comp_df.columns = ["nsP2_" + c for c in comp_df.columns]
    df = pd.concat([df.reset_index(drop=True), comp_df], axis=1)

    df["Priority_Class"] = df.apply(lambda r: classify_candidate(r["nsP2_Binding_Score"], r["Hemolysis_Heuristic"], r["CPP_Proxy_Score"]), axis=1)
    return df


def normalize_bool_contact(x) -> str:
    """Normalize contact values to Yes/No/Not available."""
    if pd.isna(x):
        return "Not available"
    if isinstance(x, bool):
        return "Yes" if x else "No"
    s = str(x).strip().lower()
    if s in ["1", "true", "t", "yes", "y", "sim", "s"]:
        return "Yes"
    if s in ["0", "false", "f", "no", "n", "não", "nao"]:
        return "No"
    return str(x)


def merge_docking_results(df: pd.DataFrame, docking_csv: Path | None) -> pd.DataFrame:
    """Merge optional post hoc docking/contact results into the candidate table."""
    for col in EXPECTED_DOCKING_COLS:
        if col not in df.columns:
            df[col] = np.nan

    if docking_csv is None:
        df["Docking_Status"] = "Not performed"
        return df

    docking_csv = Path(docking_csv)
    if not docking_csv.exists():
        print(f"[WARNING] docking_csv not found: {docking_csv}")
        df["Docking_Status"] = "Docking CSV not found"
        return df

    dock = pd.read_csv(docking_csv)
    dock.columns = [c.strip() for c in dock.columns]

    for col in EXPECTED_DOCKING_COLS:
        if col not in dock.columns:
            dock[col] = np.nan

    for col in ["Contact_Cys478", "Contact_His548", "Contact_Asn547", "Contact_Trp549"]:
        dock[col] = dock[col].apply(normalize_bool_contact)

    if "Peptide_ID" in dock.columns and "Peptide_ID" in df.columns:
        key = "Peptide_ID"
    elif "Sequence" in dock.columns and "Sequence" in df.columns:
        key = "Sequence"
    else:
        print("[WARNING] docking_csv must contain either 'Peptide_ID' or 'Sequence'.")
        df["Docking_Status"] = "Docking CSV without valid key"
        return df

    dock = dock[[key] + EXPECTED_DOCKING_COLS].drop_duplicates(subset=[key], keep="first")
    df_no_old = df.drop(columns=[c for c in EXPECTED_DOCKING_COLS if c in df.columns])
    merged = df_no_old.merge(dock, on=key, how="left")
    merged["Docking_Status"] = np.where(merged["Docking_score"].notna(), "Docking integrated", "Docking pending")
    return merged


def add_recommendation_columns(df: pd.DataFrame, score_cutoff: float) -> pd.DataFrame:
    """Add a Yes/No column marking candidates recommended for downstream docking."""
    df["Recommended_for_Docking"] = np.where(
        (df["Sequence"].notna()) &
        (df["Sequence"].astype(str).str.len() > 0) &
        (df["Hemolysis_Heuristic"] != "Risk") &
        (df["Priority_Class"].isin(["High priority", "Intermediate priority"]) | (df["nsP2_Binding_Score"] >= score_cutoff)),
        "Yes",
        "No",
    )
    return df


def numeric_sort_and_rank(df: pd.DataFrame) -> pd.DataFrame:
    """Rank candidates by nsP2 score, CPP-like score and predicted helix fraction."""
    df = df.sort_values(["nsP2_Binding_Score", "CPP_Proxy_Score", "Helix_Fraction"], ascending=[False, False, False]).reset_index(drop=True)
    df["Rank_nsP2"] = np.arange(1, len(df) + 1)
    return df


def build_arg_parser() -> argparse.ArgumentParser:
    """Build command-line argument parser."""
    parser = argparse.ArgumentParser(description="Prioritize translated smORF-derived peptides as putative CHIKV nsP2pro binders.")
    parser.add_argument("input_fasta", help="Input FASTA file with translated peptide/smORF sequences.")
    parser.add_argument("--out_dir", default=None, help="Output directory. Default: <input>_nsp2_analysis_v1_0")
    parser.add_argument("--min_len", type=int, default=8, help="Minimum peptide length. Default: 8")
    parser.add_argument("--max_len", type=int, default=35, help="Maximum peptide length. Default: 35")
    parser.add_argument("--top_n", type=int, default=50, help="Number of top candidates to export to FASTA. Default: 50")
    parser.add_argument("--score_cutoff", type=float, default=0.62, help="Cutoff for Recommended_for_Docking. Default: 0.62")
    parser.add_argument("--docking_csv", default=None, help="Optional CSV file with docking/contact results to integrate.")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    return parser


def main() -> None:
    """Run the nsP2pro-oriented peptide prioritization workflow."""
    parser = build_arg_parser()
    args = parser.parse_args()

    input_path = Path(args.input_fasta).resolve()
    if not input_path.exists():
        raise FileNotFoundError(f"FASTA file not found: {input_path}")

    out_dir = Path(args.out_dir).resolve() if args.out_dir else input_path.with_suffix("").parent / f"{input_path.stem}_nsp2_analysis_v1_1"
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"[INFO] Reading FASTA: {input_path}")
    df0 = read_peptides_fasta(input_path)

    df0 = df0[df0["Sequence"].notna() & (df0["Sequence"].astype(str).str.len() > 0)].copy()
    df0 = df0.drop_duplicates(subset=["Sequence"]).reset_index(drop=True)
    df0 = df0[(df0["Length"] >= args.min_len) & (df0["Length"] <= args.max_len)].reset_index(drop=True)

    print(f"[INFO] Valid, unique, length-filtered peptides: {len(df0)}")

    if df0.empty:
        raise ValueError("No valid sequences after filtering. Check FASTA and length parameters.")

    df = annotate(df0)
    df = merge_docking_results(df, args.docking_csv)
    df = add_recommendation_columns(df, args.score_cutoff)
    df = numeric_sort_and_rank(df)

    xlsx = out_dir / f"{input_path.stem}_nsp2_candidates.xlsx"
    csv = out_dir / f"{input_path.stem}_nsp2_candidates.csv"
    df.to_excel(xlsx, index=False, engine="openpyxl")
    df.to_csv(csv, index=False)

    top = df.head(args.top_n).copy()
    top_fasta = out_dir / f"{input_path.stem}_TOP{args.top_n}_for_docking.fasta"
    write_fasta(top, "Peptide_ID", "Sequence", top_fasta)

    high = df[(df["Priority_Class"] == "High priority") & (df["Hemolysis_Heuristic"] != "Risk")].copy()
    high_fasta = out_dir / f"{input_path.stem}_HIGH_priority_for_docking.fasta"
    write_fasta(high, "Peptide_ID", "Sequence", high_fasta)

    high_inter = df[(df["Priority_Class"].isin(["High priority", "Intermediate priority"])) & (df["Hemolysis_Heuristic"] != "Risk")].copy()
    high_inter_fasta = out_dir / f"{input_path.stem}_HIGH_INTERMEDIATE_for_docking.fasta"
    write_fasta(high_inter, "Peptide_ID", "Sequence", high_inter_fasta)

    recommended = df[df["Recommended_for_Docking"] == "Yes"].copy()
    recommended_fasta = out_dir / f"{input_path.stem}_RECOMMENDED_for_docking_score{args.score_cutoff}.fasta"
    write_fasta(recommended, "Peptide_ID", "Sequence", recommended_fasta)

    summary = {
        "input_fasta": str(input_path),
        "valid_unique_filtered_peptides": int(len(df)),
        "high_priority_non_risk": int(len(high)),
        "high_plus_intermediate_non_risk": int(len(high_inter)),
        "recommended_for_docking": int(len(recommended)),
        "docking_integrated": int((df["Docking_Status"] == "Docking integrated").sum()),
        "top_score": float(df["nsP2_Binding_Score"].max()) if len(df) else None,
        "score_cutoff": args.score_cutoff,
        "script_version": __version__,
    }
    summary_path = out_dir / "summary.txt"
    with open(summary_path, "w", encoding="utf-8") as fh:
        for key, value in summary.items():
            fh.write(f"{key}: {value}\n")

    print("[OK] Files generated:")
    for path in [xlsx, csv, top_fasta, high_fasta, high_inter_fasta, recommended_fasta, summary_path]:
        print(f"  - {path}")


if __name__ == "__main__":
    main()
