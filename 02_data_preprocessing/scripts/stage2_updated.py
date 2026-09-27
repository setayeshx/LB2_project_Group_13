"""Stage 2 of LB2 Group 13: MMseqs2 representatives and consistent metadata.

Requires NEW Stage 1 TSV/FASTA outputs (five headerless fields for each class).
Run: python stage2_updated.py --project-root /path/to/LB2_project_Group_13-main
"""
from __future__ import annotations

import argparse
import hashlib
import shutil
import subprocess
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from sklearn.model_selection import StratifiedKFold, train_test_split

POS_COLUMNS = ["accession", "species", "kingdom", "length", "cleavage_site"]
NEG_COLUMNS = ["accession", "species", "kingdom", "length", "tm_first_90"]
OUT_COLUMNS = ["accession", "species", "kingdom", "length", "cleavage_site",
               "sp_length", "tm_first_90", "label", "set", "cv_fold"]


def parse_stage1_tsv(path: Path, columns: list[str]) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(f"Missing corrected Stage 1 input: {path}")
    df = pd.read_csv(path, sep="\t", header=None, dtype=str, keep_default_na=False)
    if df.shape[1] != 5:
        raise ValueError(f"{path}: expected 5 columns from corrected Stage 1 script, got {df.shape[1]}. "
                         "Run the corrected Stage 1 script and replace old TSVs first.")
    df.columns = columns
    if df.empty or df["accession"].eq("").any() or df["accession"].duplicated().any():
        raise ValueError(f"{path}: empty dataset, accession or duplicate accessions")
    df["length"] = pd.to_numeric(df["length"], errors="raise").astype(int)
    if (df["length"] < 40).any():
        raise ValueError(f"{path}: protein length below 40")
    if "cleavage_site" in df:
        df["cleavage_site"] = pd.to_numeric(df["cleavage_site"], errors="raise").astype(int)
        if ((df["cleavage_site"] < 14) | (df["cleavage_site"] >= df["length"])).any():
            raise ValueError(f"{path}: invalid cleavage site")
    if "tm_first_90" in df:
        vals = df["tm_first_90"].str.lower()
        if not vals.isin(["true", "false"]).all():
            raise ValueError(f"{path}: expected True/False for TM indicator")
        df["tm_first_90"] = vals.eq("true")
    return df


def read_fasta(path: Path) -> dict[str, str]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing FASTA: {path}")
    sequences: dict[str, str] = {}
    for record in SeqIO.parse(str(path), "fasta"):
        accession = record.id.split("|")[1] if record.id.startswith(("sp|", "tr|")) else record.id
        if accession in sequences:
            raise ValueError(f"Duplicate accession {accession} in {path}")
        sequences[accession] = str(record.seq).upper()
    if not sequences:
        raise ValueError(f"FASTA is empty: {path}")
    return sequences


def validate_pair(df: pd.DataFrame, seqs: dict[str, str], path: Path) -> None:
    a, b = set(df["accession"]), set(seqs)
    if a != b:
        raise ValueError(f"Metadata/FASTA mismatch in {path}: "
                         f"{len(a - b)} metadata missing sequences, {len(b - a)} sequences missing metadata")
    lengths = df.set_index("accession")["length"]
    bad = [a for a, n in lengths.items() if len(seqs[a]) != int(n)]
    if bad:
        raise ValueError(f"Length mismatch for {len(bad)} accessions e.g. {bad[:3]}")


def make_master(pos: pd.DataFrame, neg: pd.DataFrame,
                pos_reps: set[str], neg_reps: set[str]) -> pd.DataFrame:
    for name, ids, metadata in (("positive", pos_reps, pos), ("negative", neg_reps, neg)):
        unknown = ids - set(metadata["accession"])
        if unknown:
            raise ValueError(f"{name} MMseqs2 representatives not in corrected Stage 1 TSV: {list(unknown)[:5]}")
        if not ids:
            raise ValueError(f"No {name} representatives")
    p = pos[pos["accession"].isin(pos_reps)].copy()
    n = neg[neg["accession"].isin(neg_reps)].copy()
    if len(p) != len(pos_reps) or len(n) != len(neg_reps):
        raise ValueError("Some representatives lost during mapping")
    p["sp_length"] = p["cleavage_site"]  # Correct for N-terminal (start=1) SPs only.
    p["tm_first_90"] = pd.NA
    p["label"] = 1
    n["sp_length"] = pd.NA
    n["cleavage_site"] = pd.NA
    n["label"] = 0
    df = pd.concat([p[OUT_COLUMNS[:8]], n[OUT_COLUMNS[:8]]], ignore_index=True)
    if df["accession"].duplicated().any():
        raise ValueError("Same accession appears in both positive and negative representatives")
    df["set"] = "training"
    df["cv_fold"] = -1
    training_idx, benchmark_idx = train_test_split(
        df.index.to_numpy(), test_size=0.20, stratify=df["label"], random_state=42)
    df.loc[benchmark_idx, "set"] = "benchmarking"
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    for fold, (_, val_idx) in enumerate(skf.split(training_idx, df.loc[training_idx, "label"]), 1):
        df.loc[training_idx[val_idx], "cv_fold"] = fold
    assert set(df.loc[df["set"] == "training", "cv_fold"]) == {1, 2, 3, 4, 5}
    assert (df.loc[df["set"] == "benchmarking", "cv_fold"] == -1).all()
    return df[OUT_COLUMNS]


def write_selected_fasta(path: Path, accessions: list[str], seqs: dict[str, str]) -> None:
    with path.open("w") as f:
        for accession in accessions:
            sequence = seqs[accession]
            f.write(f">{accession}\n")
            for k in range(0, len(sequence), 60):
                f.write(sequence[k:k+60] + "\n")


def main(project_root: Path) -> None:
    root = project_root.resolve()
    source = root / "01_data_collection" / "output"
    inputs = root / "02_data_preprocessing" / "inputs"
    outputs = root / "02_data_preprocessing" / "outputs"
    inputs.mkdir(parents=True, exist_ok=True)
    outputs.mkdir(parents=True, exist_ok=True)
    data = {}
    seqs = {}
    for key, stem, names in (("pos", "positive-SP", POS_COLUMNS),
                             ("neg", "negative-no-SP", NEG_COLUMNS)):
        src_tsv, src_fa = source / f"{stem}.tsv", source / f"{stem}.fasta"
        d = parse_stage1_tsv(src_tsv, names)
        s = read_fasta(src_fa)
        validate_pair(d, s, src_tsv)
        data[key], seqs[key] = d, s
    if set(seqs["pos"]) & set(seqs["neg"]):
        raise ValueError("Positive and negative sets share accession(s)")
    if not shutil.which("mmseqs"):
        raise RuntimeError("mmseqs executable not found. Install MMseqs2 or use the university VM/Colab.")
    # Copy only after verifying complete updated data; overwrite stale Stage 2 inputs.
    for stem in ("positive-SP", "negative-no-SP"):
        for extension in ("tsv", "fasta"):
            shutil.copy2(source / f"{stem}.{extension}", inputs / f"{stem}.{extension}")
    for key, stem in (("pos", "positive-SP"), ("neg", "negative-no-SP")):
        prefix = outputs / f"cluster-results-{key}"
        work = outputs / f"tmp_{key}"
        # Remove ONLY previous clustering artifacts belonging to this output prefix.
        for old_artifact in outputs.glob(prefix.name + "_*"):
            if old_artifact.is_file():
                old_artifact.unlink()
        if work.exists():
            shutil.rmtree(work)
        command = ["mmseqs", "easy-cluster", str(inputs / f"{stem}.fasta"),
                   str(prefix), str(work), "--min-seq-id", "0.3", "-c", "0.4",
                   "--cov-mode", "0", "--cluster-mode", "1"]
        print("Running:", " ".join(command), flush=True)
        subprocess.run(command, check=True)
    reps = {}
    for key in ("pos", "neg"):
        path = outputs / f"cluster-results-{key}_rep_seq.fasta"
        reps[key] = set(read_fasta(path))
    df = make_master(data["pos"], data["neg"], reps["pos"], reps["neg"])
    df.to_csv(outputs / "master_dataset.tsv", sep="\t", index=False)
    combined = {**seqs["pos"], **seqs["neg"]}
    for split in ("training", "benchmarking"):
        write_selected_fasta(outputs / f"{split}.fasta",
                             df.loc[df["set"] == split, "accession"].tolist(), combined)
    print("Nonredundant positive:",len(reps["pos"]))
    print("Nonredundant negative:",len(reps["neg"]))
    print(df.groupby(["set", "label"]).size().to_string())
    print("Saved", outputs / "master_dataset.tsv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, required=True)
    args = parser.parse_args()
    main(args.project_root)
