#!/usr/bin/env python3
"""
Parameter calibration script run ONLY on the disjoint 6-family dev_cal/ dataset
(never touches the evaluation benchmark tiers!).
Compares CODEXA parameter configs against AA-Translated MAFFT-L-INS-i and MUSCLE v5.
"""

import itertools
import json
import subprocess
import tempfile
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
DEV_DIR = BASE_DIR / "dev_cal"
BIN = BASE_DIR.parent / "target" / "release" / "codexa"

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

def read_fa(p: Path):
    recs = []
    sid, buf = None, []
    for line in p.read_text().splitlines():
        if line.startswith(">"):
            if sid is not None:
                recs.append((sid, "".join(buf)))
            sid = line[1:].strip().split()[0]
            buf = []
        elif line.strip():
            buf.append(line.strip().upper())
    if sid is not None:
        recs.append((sid, "".join(buf)))
    return recs

def write_fa(p: Path, recs):
    with open(p, "w") as f:
        for s, seq in recs:
            f.write(f">{s}\n{seq}\n")

def score_pair(ref_fa: Path, pred_fa: Path):
    out = subprocess.check_output([str(BIN), "score", "--reference", str(ref_fa), "--pred", str(pred_fa)], text=True)
    return json.loads(out)

def main():
    fams = sorted([d for d in DEV_DIR.iterdir() if d.is_dir() and (d / "input.fasta").exists()])
    if not fams:
        print("No dev_cal families found.")
        return

    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        # Baselines: AA-translated MAFFT-L-INS-i and MUSCLE v5
        for tool in ["aa_mafft_linsi", "aa_muscle5"]:
            f1s, tcs = [], []
            for fd in fams:
                recs = read_fa(fd / "input.fasta")
                aa_in = td / f"{fd.name}.aa.fa"
                aa_out = td / f"{fd.name}.{tool}.fa"
                aa_recs = []
                for sid, dna in recs:
                    if dna.endswith(("TAA", "TAG", "TGA")):
                        dna = dna[:-3]
                    aa_recs.append((sid, "".join(CODON_TABLE.get(dna[i:i+3], "X") for i in range(0, len(dna), 3))))
                write_fa(aa_in, aa_recs)
                if tool == "aa_mafft_linsi":
                    txt = subprocess.check_output(["mafft", "--localpair", "--maxiterate", "1000", "--quiet", str(aa_in)], text=True)
                    aa_out.write_text(txt)
                else:
                    subprocess.check_call(["muscle", "-align", str(aa_in), "-output", str(aa_out)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                m = score_pair(fd / "truth_aa_msa.fasta", aa_out)
                f1s.append(m["sp_f1"])
                tcs.append(m["tc_score"])
            print(f"[Baseline {tool:16s}] mean SP-F1={sum(f1s)/len(f1s):.4f}  TC={sum(tcs)/len(tcs):.4f}  per={[round(x,3) for x in f1s]}")

        # Targeted grid search on CODEXA parameters
        grid = [
            # (beta, delta_short, eps_short, delta_long, eps_long, codon_w, struct_w, mea_tau, alpha)
            (0.92, 0.022, 0.56, 0.0045, 0.89, 0.34, 0.42, 0.24, 0.90),
            (0.85, 0.018, 0.55, 0.0040, 0.88, 0.35, 0.50, 0.18, 0.90),
            (0.75, 0.015, 0.55, 0.0035, 0.88, 0.30, 0.60, 0.15, 1.00),
            (1.00, 0.015, 0.58, 0.0035, 0.88, 0.40, 0.55, 0.20, 0.90),
            (0.88, 0.012, 0.60, 0.0030, 0.87, 0.28, 0.55, 0.10, 0.85),
            (0.80, 0.012, 0.60, 0.0030, 0.88, 0.25, 0.65, 0.05, 0.90),
            (0.95, 0.012, 0.62, 0.0025, 0.86, 0.42, 0.48, 0.14, 0.80),
            (0.90, 0.016, 0.60, 0.0030, 0.87, 0.45, 0.70, 0.12, 0.95),
            (0.92, 0.020, 0.62, 0.0035, 0.88, 0.30, 0.45, 0.00, 0.90),
            (1.05, 0.018, 0.58, 0.0030, 0.87, 0.38, 0.65, 0.08, 0.90),
        ]
        best = None
        for cfg in grid:
            beta, ds, es, dl, el, cw, sw, tau, alpha = cfg
            f1s, tcs = [], []
            for fd in fams:
                out_aa = td / f"{fd.name}.codexa.aa.fa"
                subprocess.check_call([
                    str(BIN), "align", "-i", str(fd / "input.fasta"), "--out-aa", str(out_aa),
                    "--beta", str(beta), "--delta-short", str(ds), "--eps-short", str(es),
                    "--delta-long", str(dl), "--eps-long", str(el),
                    "--codon-weight", str(cw), "--struct-weight", str(sw),
                    "--mea-tau", str(tau), "--path-alpha", str(alpha), "--quiet",
                ])
                m = score_pair(fd / "truth_aa_msa.fasta", out_aa)
                f1s.append(m["sp_f1"])
                tcs.append(m["tc_score"])
            mf1 = sum(f1s) / len(f1s)
            mtc = sum(tcs) / len(tcs)
            tag = f"b={beta} ds={ds} es={es} dl={dl} el={el} cw={cw} sw={sw} tau={tau} a={alpha}"
            print(f"[CODEXA {tag}] SP-F1={mf1:.4f}  TC={mtc:.4f}  per={[round(x,3) for x in f1s]}")
            if best is None or (mf1 + 0.5 * mtc) > best[0]:
                best = (mf1 + 0.5 * mtc, mf1, mtc, cfg)
        print(f"\nBEST CONFIG: SP-F1={best[1]:.4f} TC={best[2]:.4f} cfg={best[3]}")

if __name__ == "__main__":
    main()
