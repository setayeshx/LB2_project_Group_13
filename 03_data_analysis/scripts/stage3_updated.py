"""Stage 3 for LB2 Group 13: analyse corrected Stage 2 named master TSV.

Run: python stage3_updated.py --project-root /path/to/LB2_project_Group_13-main
Requires pandas, Biopython, matplotlib, seaborn, logomaker.
"""
from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # headless-friendly; written files appear in visualization/
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from Bio import SeqIO

AA = "ACDEFGHIKLMNPQRSTVWY"
# Taken from the group's original Stage 3 notebook (percent, SwissProt background).
SWISSPROT_BG = {'A': 8.25, 'Q': 3.93, 'L': 9.65, 'S': 6.64, 'R': 5.53,
                'E': 6.72, 'K': 5.80, 'T': 5.35, 'N': 4.06, 'G': 7.07,
                'M': 2.41, 'V': 6.86, 'D': 5.46, 'H': 2.27, 'F': 3.86,
                'W': 1.10, 'C': 1.37, 'I': 5.91, 'P': 4.74, 'Y': 2.92}


def read_fasta(path: Path) -> dict[str, str]:
    if not path.exists():
        raise FileNotFoundError(f"Missing corrected Stage 1 FASTA: {path}")
    seqs = {}
    for record in SeqIO.parse(str(path), "fasta"):
        acc = record.id.split("|")[1] if record.id.startswith(("sp|", "tr|")) else record.id
        if acc in seqs:
            raise ValueError(f"Duplicate FASTA accession {acc}")
        seqs[acc] = str(record.seq).upper()
    if not seqs:
        raise ValueError(f"FASTA empty: {path}")
    return seqs


def load_data(root: Path) -> pd.DataFrame:
    master = root / "02_data_preprocessing" / "outputs" / "master_dataset.tsv"
    if not master.is_file():
        raise FileNotFoundError(f"Stage 2 output missing: {master}")
    df = pd.read_csv(master, sep="\t")
    expected = {"accession", "species", "kingdom", "length", "cleavage_site", "sp_length",
                "tm_first_90", "label", "set", "cv_fold"}
    if not expected.issubset(df.columns):
        raise ValueError(f"Incorrect master TSV schema. Missing: {sorted(expected - set(df.columns))}. "
                         "Regenerate Stage 2 using stage2_updated.py first.")
    if df.empty or df["accession"].duplicated().any():
        raise ValueError("Master dataset empty or duplicate accessions")
    if set(df["label"]) != {0, 1}:
        raise ValueError("Need positive and negative examples")
    if set(df["set"]) != {"training", "benchmarking"}:
        raise ValueError("Invalid training/benchmarking split")
    if df["species"].isna().any() or df["kingdom"].isna().any():
        raise ValueError("Taxonomic metadata absent. Regenerate Stage 1 and Stage 2.")
    seqs = {}
    for stem in ("positive-SP", "negative-no-SP"):
        incoming = read_fasta(root / "01_data_collection" / "output" / (stem + ".fasta"))
        if set(seqs) & set(incoming):
            raise ValueError("FASTA accessions overlap")
        seqs.update(incoming)
    df["sequence"] = df["accession"].map(seqs)
    if df["sequence"].isna().any():
        raise ValueError(f"Missing sequences for {df['sequence'].isna().sum()} master-dataset records")
    if (df["sequence"].str.len() != df["length"]).any():
        raise ValueError("Reported protein length differs from corresponding FASTA sequence")
    pos = df["label"].eq(1)
    if df.loc[pos, "sp_length"].isna().any():
        raise ValueError("Positive SP lengths missing")
    if ((df.loc[pos, "sp_length"] < 14) |
        (df.loc[pos, "sp_length"] + 2 > df.loc[pos, "length"])).any():
        raise ValueError("Some cleavage sites cannot form [-13,+2] windows")
    print("Loaded:", len(df), "sequences; positives:", pos.sum(),
          "; negatives:", (~pos).sum(), "; all sequences mapped")
    return df


def save_plot(out: Path, stem: str) -> None:
    for fmt in ("png", "pdf"):
        plt.savefig(out / f"{stem}.{fmt}", dpi=300, bbox_inches="tight")
    plt.close()


def residue_composition(df: pd.DataFrame, split: str) -> dict[str, float]:
    counts = Counter()
    for row in df[(df["set"] == split) & (df["label"] == 1)].itertuples():
        counts.update(aa for aa in row.sequence[:int(row.sp_length)] if aa in AA)
    total = sum(counts.values())
    if not total:
        raise ValueError(f"No SP amino acids in split {split}")
    return {aa: 100 * counts[aa] / total for aa in AA}


def cleavage_windows(df: pd.DataFrame, split: str) -> tuple[list[str], int]:
    windows = []
    excluded = 0
    for row in df[(df["set"] == split) & (df["label"] == 1)].itertuples():
        c = int(row.cleavage_site)
        window = row.sequence[c - 13:c + 2]
        if len(window) != 15 or not set(window).issubset(AA):
            excluded += 1
            continue
        windows.append(window)
    return windows, excluded


def run(root: Path, skip_logos: bool = False) -> None:
    df = load_data(root)
    vis = root / "03_data_analysis" / "visualization"
    files = root / "03_data_analysis" / "files"
    vis.mkdir(parents=True, exist_ok=True)
    files.mkdir(parents=True, exist_ok=True)
    sns.set_theme(context="paper", style="whitegrid")
    # Transfer the verified master and positive sequences into the analysis directory.
    df.drop(columns=["sequence"]).to_csv(files / "master_dataset.tsv", sep="\t", index=False)
    for stem, subset in (("pos_cleaned", df[df.label.eq(1)]),
                         ("train_sp", df[df.label.eq(1) & df.set.eq("training")]),
                         ("bench_sp", df[df.label.eq(1) & df.set.eq("benchmarking")])):
        with (files / f"{stem}.fasta").open("w") as handle:
            for row in subset.itertuples():
                handle.write(f">{row.accession}\n{row.sequence}\n")
    df.groupby(["set", "label"]).size().rename("count").to_csv(vis / "dataset_counts.csv")
    plt.figure(figsize=(9, 4))
    sns.histplot(data=df[df.label.eq(1)], x="sp_length", hue="set", common_norm=False,
                 bins=20, element="step", stat="density")
    plt.xlabel("Signal peptide length (amino acids)")
    plt.title("Signal peptide lengths across training and benchmarking datasets")
    save_plot(vis, "SP_length_hist")
    plt.figure(figsize=(9, 5))
    sns.boxplot(data=df, x="set", y="length", hue="label")
    plt.xlabel("Dataset split")
    plt.ylabel("Full protein length (amino acids)")
    plt.title("Protein lengths: SP-positive (1) versus SP-negative (0)")
    save_plot(vis, "Seq_length_TB_box")
    rows = []
    for split in ("training", "benchmarking"):
        for aa, freq in residue_composition(df, split).items():
            rows.append({"AA": aa, "frequency_pct": freq, "group": split})
    for aa, freq in SWISSPROT_BG.items():
        rows.append({"AA": aa, "frequency_pct": freq, "group": "SwissProt background"})
    comp = pd.DataFrame(rows)
    comp.to_csv(vis / "residue_composition.csv", index=False)
    plt.figure(figsize=(13, 5))
    sns.barplot(data=comp, x="AA", y="frequency_pct", hue="group", order=list(AA))
    plt.xlabel("Amino acid")
    plt.ylabel("Percentage of amino acids")
    plt.title("Signal peptide amino acid composition versus SwissProt background")
    save_plot(vis, "residue_composition")
    for split, suffix in ((None, ""), ("training", "t_"), ("benchmarking", "b_")):
        subset = df if split is None else df[df["set"] == split]
        title_split = split or "overall"
        kingdom_counts = subset["kingdom"].value_counts().reindex(
            ["Metazoa", "Fungi", "Plants", "Other"], fill_value=0)
        plt.figure(figsize=(8, 4))
        plt.bar(kingdom_counts.index, kingdom_counts.values)
        plt.ylabel("Number of proteins")
        plt.xlabel("Broad eukaryotic group")
        plt.title(f"Broad taxonomic group distribution — {title_split}")
        save_plot(vis, suffix + "kingdom" if suffix else "kingdom_dist")
        species_counts = subset["species"].value_counts()
        top = species_counts.head(10).sort_values()
        plt.figure(figsize=(10, 5))
        plt.barh(top.index, top.values)
        plt.xlabel("Number of proteins")
        plt.title(f"Top 10 species — {title_split}; of {len(species_counts)} species total")
        save_plot(vis, suffix + "species" if suffix else "species_dist")
    if not skip_logos:
        try:
            import logomaker
        except ImportError as e:
            raise RuntimeError("Install sequence-logo dependency: pip install logomaker") from e
        for split in ("training", "benchmarking"):
            windows, excluded = cleavage_windows(df, split)
            if not windows:
                raise ValueError(f"No valid signal peptide cleavage windows for {split}")
            matrix = logomaker.alignment_to_matrix(windows)
            info = logomaker.transform_matrix(matrix, from_type="counts", to_type="information")
            fig, ax = plt.subplots(figsize=(10, 3.5))
            logo = logomaker.Logo(info, ax=ax, color_scheme="chemistry")
            ax.set_xticks(range(15))
            # Cleavage is BETWEEN the -1 residue and the +1 residue; there is no 0.
            ax.set_xticklabels([str(i) for i in range(-13, 0)] + ["+1", "+2"])
            ax.axvline(12.5, linestyle="--", alpha=0.6)
            ax.set_xlabel("Position relative to cleavage boundary")
            ax.set_ylabel("Information (bits)")
            ax.set_title(f"{split.title()} cleavage-site logo (n={len(windows)}, excluded={excluded})")
            save_plot(vis, f"logo_{split}")
            print(f"{split} cleavage logo: {len(windows)} windows, {excluded} nonstandard/excluded")
    print("Analysis complete. Output figures:", vis)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, required=True)
    parser.add_argument("--skip-logos", action="store_true", help="testing only; skips required logo plots")
    args = parser.parse_args()
    run(args.project_root.resolve(), args.skip_logos)
