#!/usr/bin/env python3
"""
NCD Matrix Generator (7zip & MFCompress)

Reads FASTA input, computes NCD matrices with both compressors,
saves each as a CSV file in a results folder.

Usage:
  python3 ncd_7zVSmfc.py  data/case1/
  python3 ncd_7zVSmfc.py  data/case2/
  python3 ncd_7zVSmfc.py  my_specimens.fasta
"""

import sys
import os
import subprocess
import tempfile
import itertools
from pathlib import Path

import numpy as np


# Read FASTA

def read_fasta(filepath):
    seqs = {}
    name = None
    parts = []
    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(parts)
                name = line[1:].split()[0]
                parts = []
            elif line:
                parts.append(line.upper())
    if name:
        seqs[name] = "".join(parts)
    return seqs


def load_specimens(path):
    p = Path(path)
    if p.is_file():
        return read_fasta(str(p))
    if p.is_dir():
        all_seqs = {}
        for ext in ("*.fasta", "*.fa", "*.fna"):
            for fp in sorted(p.glob(ext)):
                all_seqs.update(read_fasta(str(fp)))
        return all_seqs
    print(f"ERROR: '{path}' not found.")
    sys.exit(1)


# Compressors

def compress_7zip(data_bytes):
    with tempfile.NamedTemporaryFile(suffix=".bin", delete=False) as tmp:
        tmp.write(data_bytes)
        inpath = tmp.name
    outpath = inpath + ".7z"
    try:
        subprocess.run(
            ["7z", "a", "-t7z", "-mx=9", "-bd", "-bso0", "-bse0", outpath, inpath],
            check=True, capture_output=True,
        )
        return os.path.getsize(outpath)
    finally:
        for p in (inpath, outpath):
            if os.path.exists(p):
                os.unlink(p)


def compress_mfcompress(data_bytes):
    with tempfile.NamedTemporaryFile(suffix=".fasta", delete=False, mode="wb") as tmp:
        tmp.write(b">seq\n")
        tmp.write(data_bytes)
        tmp.write(b"\n")
        inpath = tmp.name
    outpath = inpath + ".mfc"
    try:
        subprocess.run(
            ["MFCompressC", "-3", "-o", outpath, inpath],
            check=True, capture_output=True,
        )
        return os.path.getsize(outpath)
    finally:
        for p in (inpath, outpath):
            if os.path.exists(p):
                os.unlink(p)


# NCD

def ncd(seq_a, seq_b, compress_fn):
    a = seq_a.encode("ascii")
    b = seq_b.encode("ascii")
    ca = compress_fn(a)
    cb = compress_fn(b)
    cab = compress_fn(a + b)
    return (cab - min(ca, cb)) / max(ca, cb)


def build_matrix(specimens, compress_fn, label):
    names = list(specimens.keys())
    n = len(names)
    mat = np.zeros((n, n))
    total = n * (n - 1) // 2
    done = 0
    for i, j in itertools.combinations(range(n), 2):
        val = ncd(specimens[names[i]], specimens[names[j]], compress_fn)
        mat[i][j] = val
        mat[j][i] = val
        done += 1
        print(f"  [{label}] {done}/{total}  {names[i]} vs {names[j]} = {val:.6f}")
    return names, mat


# Save

def save_csv(names, mat, filepath):
    os.makedirs(os.path.dirname(filepath), exist_ok=True)
    with open(filepath, "w") as f:
        f.write("," + ",".join(names) + "\n")
        for i, name in enumerate(names):
            row = ",".join(f"{mat[i][j]:.6f}" for j in range(len(names)))
            f.write(f"{name},{row}\n")
    print(f"Saved: {filepath}")


# Main

def main():
    if len(sys.argv) != 2:
        print("Usage:  python3 ncd_7zVSmfc.py <fasta_file_or_folder>")
        sys.exit(1)

    # Check tools exist
    for cmd, label in [("7z", "7zip"), ("MFCompressC", "MFCompress")]:
        try:
            subprocess.run([cmd], capture_output=True)
        except FileNotFoundError:
            print(f"ERROR: {label} not found. Install it first.")
            sys.exit(1)

    # Figure out case name from input path for output naming
    input_path = sys.argv[1].rstrip("/").rstrip("\\")
    case_name = os.path.basename(input_path)

    # Results go into results/ folder next to the script
    script_dir = os.path.dirname(os.path.abspath(__file__))
    results_dir = os.path.join(script_dir, "results")

    # Load
    specimens = load_specimens(sys.argv[1])
    print(f"Loaded {len(specimens)} specimens:")
    for name, seq in specimens.items():
        print(f"  {name}: {len(seq):,} bp")

    # Build and save
    print("\n--- 7zip ---")
    names, mat_7z = build_matrix(specimens, compress_7zip, "7zip")
    save_csv(names, mat_7z, os.path.join(results_dir, f"ncd_7zip_{case_name}.csv"))

    print("\n--- MFCompress ---")
    _, mat_mfc = build_matrix(specimens, compress_mfcompress, "MFC")
    save_csv(names, mat_mfc, os.path.join(results_dir, f"ncd_mfcompress_{case_name}.csv"))


if __name__ == "__main__":
    main()