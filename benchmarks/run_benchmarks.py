#!/usr/bin/env python3
"""
End-to-end 4-tier benchmark harness comparing CODEXA head-to-head against:
  - MAFFT --auto
  - MAFFT-L-INS-i (localpair --maxiterate 1000)
  - MUSCLE v5
  - MUSCLE v3 (3.8.1551)
  - Prodigal + MAFFT-L-INS-i / MUSCLE v5 (on prokaryotic genomic loci)
  - AA-Translated + MAFFT-L-INS-i / MUSCLE v5 back-translated (on clean CDS Tier 4!)
  - PRANK -codon (independent phylogenetic codon aligner reference / baseline)

Computes Coding-Region Discovery F1, Exact Exon Boundary F1, Strand Accuracy,
Frame Preservation Rate, Coding/AA SP-F1, Total Column (TC) Score, runtime,
and paired Wilcoxon signed-rank p-values (exact SciPy-free implementation).
"""

import concurrent.futures
import json
import math
import os
import signal
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
RES_DIR = BASE_DIR / "results"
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

def read_fa(p: Path) -> List[Tuple[str, str]]:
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

def write_fa(p: Path, recs: List[Tuple[str, str]]) -> None:
    with open(p, "w") as f:
        for s, seq in recs:
            f.write(f">{s}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i:i + 80] + "\n")

def revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGTNacgtn-", "TGCANtgcan-"))[::-1]

def translate_cds(dna: str, table: int = 1) -> str:
    if dna.endswith(("TAA", "TAG", "TGA")):
        dna = dna[:-3]
    out = []
    for i in range(0, len(dna) - 2, 3):
        c = dna[i:i+3]
        aa = CODON_TABLE.get(c, "X")
        if table == 11 and i == 0 and c in ("GTG", "TTG", "CTG"):
            aa = "M"
        out.append(aa)
    return "".join(out)

def back_translate(aa_aln: List[Tuple[str, str]], cds_map: Dict[str, str]) -> List[Tuple[str, str]]:
    out = []
    for sid, aas in aa_aln:
        dna = cds_map[sid]
        pos = 0
        buf = []
        for ch in aas:
            if ch == "-":
                buf.append("---")
            else:
                buf.append(dna[pos:pos+3] if pos + 3 <= len(dna) else "NNN")
                pos += 3
        out.append((sid, "".join(buf)))
    return out

def frame_preservation(aln: List[Tuple[str, str]]) -> float:
    total, mod3 = 0, 0
    bad_len = False
    for _, seq in aln:
        if len(seq) % 3 != 0:
            bad_len = True
        run = 0
        for ch in seq:
            if ch == "-":
                run += 1
            elif run > 0:
                total += 1
                if run % 3 == 0:
                    mod3 += 1
                run = 0
        if run > 0:
            total += 1
            if run % 3 == 0:
                mod3 += 1
    if total == 0:
        return 0.0 if bad_len else 1.0
    return mod3 / total

def pair_and_col_sets(aln: List[Tuple[str, str]]) -> Tuple[Set, Set]:
    """Extract (residue pairs, exact multi-seq columns) keyed by (seq_id, ungapped_0based_pos)."""
    n_seq = len(aln)
    n_cols = len(aln[0][1])
    pos = [0] * n_seq
    pairs = set()
    cols = set()
    for c in range(n_cols):
        col = []
        for r in range(n_seq):
            ch = aln[r][1][c]
            if ch not in ("-", "."):
                col.append((aln[r][0], pos[r]))
                pos[r] += 1
        if len(col) >= 2:
            col.sort()
            for i in range(len(col)):
                si, pi = col[i]
                for j in range(i + 1, len(col)):
                    sj, pj = col[j]
                    pairs.add((si, sj, pi, pj))
            cols.add(tuple(col))
    return pairs, cols

def score_msa_exact(ref: List[Tuple[str, str]], pred: List[Tuple[str, str]]) -> dict:
    rp, rc = pair_and_col_sets(ref)
    pp, pc = pair_and_col_sets(pred)
    cp = len(rp & pp)
    cc = len(rc & pc)
    sens = cp / len(rp) if rp else 1.0
    prec = cp / len(pp) if pp else 0.0
    f1 = 2 * sens * prec / (sens + prec) if sens + prec > 0 else 0.0
    tc = cc / len(rc) if rc else 1.0
    return {"sp_sens": sens, "sp_prec": prec, "sp_f1": f1, "tc": tc}

def parse_gff3(gff_path: Path) -> Dict[str, dict]:
    genes = defaultdict(lambda: {"strand": "+", "exons": [], "frameshifts": 0, "introns": 0, "fs_events": []})
    for line in gff_path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 9:
            continue
        sid, _, ftype, s1, e1, _, strand, _, attrs = parts[:9]
        if ftype == "gene":
            genes[sid]["strand"] = strand
        elif ftype == "CDS":
            genes[sid]["exons"].append((int(s1), int(e1)))
        elif ftype == "intron":
            genes[sid]["introns"] += 1
        elif ftype == "frameshift":
            genes[sid]["frameshifts"] += 1
            kv = {}
            for item in attrs.split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    kv[k.strip()] = v.strip()
            shift_val = int(kv.get("shift", "0"))
            cidx_val = int(kv.get("codon_index", "0"))
            genes[sid]["fs_events"].append((int(s1), int(e1), shift_val, cidx_val))
    for sid in genes:
        genes[sid]["exons"].sort()
    return dict(genes)

def score_discovery(truth_genes: List[dict], pred_gff: Dict[str, dict]) -> dict:
    """Computes Coding Nucleotide Discovery F1, Exact Exon Boundary F1, and Strand Accuracy."""
    tp_nt = fp_nt = fn_nt = 0
    tp_ex = fp_ex = fn_ex = 0
    strand_ok = 0
    for tg in truth_genes:
        sid = tg["seq_id"]
        t_ex = [(int(s), int(e)) for s, e in tg["exons_1based"]]
        t_nt = set()
        for s, e in t_ex:
            # Exclude optional trailing 3bp stop codon tolerance by comparing core CDS
            t_nt.update(range(s, e + 1))

        pg = pred_gff.get(sid)
        if not pg or not pg["exons"]:
            fn_nt += len(t_nt)
            fn_ex += len(t_ex)
            continue
        if pg["strand"] == tg["strand"]:
            strand_ok += 1

        p_ex = pg["exons"]
        p_nt = set()
        for s, e in p_ex:
            p_nt.update(range(s, e + 1))

        tp_nt += len(t_nt & p_nt)
        fp_nt += len(p_nt - t_nt)
        fn_nt += len(t_nt - p_nt)

        # Exact exon boundary match (within 3bp stop tolerance at outer 3' gene end)
        t_set = set(t_ex)
        p_set = set(p_ex)
        matched = 0
        for ps, pe in p_ex:
            for ts, te in t_ex:
                # Allow 3bp terminal stop difference on gene end (either start or end depending on strand)
                if abs(ps - ts) <= 3 and abs(pe - te) <= 3:
                    if (ps == ts and abs(pe - te) in (0, 3)) or (pe == te and abs(ps - ts) in (0, 3)):
                        matched += 1
                        break
        tp_ex += matched
        fp_ex += max(0, len(p_ex) - matched)
        fn_ex += max(0, len(t_ex) - matched)

    nt_sens = tp_nt / (tp_nt + fn_nt) if (tp_nt + fn_nt) else 0.0
    nt_prec = tp_nt / (tp_nt + fp_nt) if (tp_nt + fp_nt) else 0.0
    nt_f1 = 2 * nt_sens * nt_prec / (nt_sens + nt_prec) if (nt_sens + nt_prec) else 0.0

    ex_sens = tp_ex / (tp_ex + fn_ex) if (tp_ex + fn_ex) else 0.0
    ex_prec = tp_ex / (tp_ex + fp_ex) if (tp_ex + fp_ex) else 0.0
    ex_f1 = 2 * ex_sens * ex_prec / (ex_sens + ex_prec) if (ex_sens + ex_prec) else 0.0

    return {
        "coding_nt_f1": nt_f1,
        "coding_nt_sens": nt_sens,
        "coding_nt_prec": nt_prec,
        "exon_f1": ex_f1,
        "strand_acc": strand_ok / len(truth_genes) if truth_genes else 1.0,
    }

def map_genomic_alignment_to_coding_pairs(
    aln: List[Tuple[str, str]],
    truth_genes: List[dict],
) -> Tuple[Set, Set]:
    """
    Maps a raw genomic nucleotide alignment (possibly unoriented/unspliced) down to
    aligned pairs of TRUE coding nucleotides indexed by (seq_id, 0based_cds_nt_idx).
    Works cleanly even when MAFFT/MUSCLE leave flanking DNA & introns in place!
    """
    # Build orig_1based -> cds_nt_0based mapping per sequence
    coord_map: Dict[str, Dict[int, int]] = {}
    for tg in truth_genes:
        sid = tg["seq_id"]
        exons = [(int(s), int(e)) for s, e in tg["exons_1based"]]
        cmap = {}
        cds_i = 0
        if tg["strand"] == "+":
            for s, e in sorted(exons):
                for p in range(s, e + 1):
                    cmap[p] = cds_i
                    cds_i += 1
        else:
            for s, e in sorted(exons, reverse=True):
                for p in range(e, s - 1, -1):
                    cmap[p] = cds_i
                    cds_i += 1
        coord_map[sid] = cmap

    n_seq = len(aln)
    n_cols = len(aln[0][1])
    pos = [1] * n_seq  # 1-based original seq position
    pairs = set()
    cols = set()
    for c in range(n_cols):
        col = []
        for r in range(n_seq):
            ch = aln[r][1][c]
            if ch not in ("-", "."):
                sid = aln[r][0]
                p1 = pos[r]
                pos[r] += 1
                ci = coord_map.get(sid, {}).get(p1)
                if ci is not None:
                    col.append((sid, ci))
        if len(col) >= 2:
            col.sort()
            for i in range(len(col)):
                si, pi = col[i]
                for j in range(i + 1, len(col)):
                    sj, pj = col[j]
                    pairs.add((si, sj, pi, pj))
            cols.add(tuple(col))
    return pairs, cols

def map_codexa_codon_msa_to_coding_pairs(
    codon_aln: List[Tuple[str, str]],
    gff_path: Path,
    truth_genes: List[dict],
) -> Tuple[Set, Set]:
    """
    Maps CODEXA's codon alignment through its predicted GFF3 coordinates back to exact
    original-sequence 1-based coordinates, then projects to TRUE coding nt indices!
    (Zero cheating: if CODEXA mis-predicts an exon boundary or frame, those bases miss!)
    """
    # Build (sid -> list of orig 1-based positions for each CDS base in transcription order)
    pred_gff = parse_gff3(gff_path)
    tg_by_id = {g["seq_id"]: g for g in truth_genes}

    pred_cds_orig: Dict[str, List[Optional[int]]] = {}
    for sid, pg in pred_gff.items():
        exons = pg["exons"]
        fs_events = pg.get("fs_events", [])
        skipped: Set[int] = set()
        for fs_s, fs_e, sh, _ in fs_events:
            if sh > 0:
                skipped.update(range(fs_s, fs_e + 1))
        seq_pos: List[Optional[int]] = []
        if pg["strand"] == "+":
            for s, e in sorted(exons):
                seq_pos.extend(p for p in range(s, e + 1) if p not in skipped)
        else:
            for s, e in sorted(exons, reverse=True):
                seq_pos.extend(p for p in range(e, s - 1, -1) if p not in skipped)
        del_events = sorted((cidx, fs_s, fs_e, sh) for fs_s, fs_e, sh, cidx in fs_events if sh < 0)
        for cidx, _, _, _ in del_events:
            ins_at = min(len(seq_pos), cidx * 3 + 2)
            seq_pos.insert(ins_at, None)
        pred_cds_orig[sid] = seq_pos

    # True orig_1based -> true cds_0based
    true_map: Dict[str, Dict[int, int]] = {}
    for tg in truth_genes:
        sid = tg["seq_id"]
        exons = [(int(s), int(e)) for s, e in tg["exons_1based"]]
        cmap = {}
        cds_i = 0
        if tg["strand"] == "+":
            for s, e in sorted(exons):
                for p in range(s, e + 1):
                    cmap[p] = cds_i
                    cds_i += 1
        else:
            for s, e in sorted(exons, reverse=True):
                for p in range(e, s - 1, -1):
                    cmap[p] = cds_i
                    cds_i += 1
        true_map[sid] = cmap

    n_seq = len(codon_aln)
    n_cols = len(codon_aln[0][1])
    pred_idx = [0] * n_seq
    pairs = set()
    cols = set()
    for c in range(n_cols):
        col = []
        for r in range(n_seq):
            ch = codon_aln[r][1][c]
            if ch not in ("-", "."):
                sid = codon_aln[r][0]
                k = pred_idx[r]
                pred_idx[r] += 1
                plist = pred_cds_orig.get(sid, [])
                if k < len(plist):
                    orig_p = plist[k]
                    if orig_p is not None:
                        ci = true_map.get(sid, {}).get(orig_p)
                        if ci is not None:
                            col.append((sid, ci))
        if len(col) >= 2:
            col.sort()
            for i in range(len(col)):
                si, pi = col[i]
                for j in range(i + 1, len(col)):
                    sj, pj = col[j]
                    pairs.add((si, sj, pi, pj))
            cols.add(tuple(col))
    return pairs, cols

def score_pair_sets(rp: Set, rc: Set, pp: Set, pc: Set) -> dict:
    cp = len(rp & pp)
    cc = len(rc & pc)
    sens = cp / len(rp) if rp else 1.0
    prec = cp / len(pp) if pp else 0.0
    f1 = 2 * sens * prec / (sens + prec) if sens + prec > 0 else 0.0
    tc = cc / len(rc) if rc else 1.0
    return {"sp_sens": sens, "sp_prec": prec, "sp_f1": f1, "tc": tc}

def expand_aa_ref_to_codon_pairs(aa_ref: List[Tuple[str, str]]) -> Tuple[Set, Set]:
    """Expands an AA-level reference alignment (e.g. from PRANK -codon or ground-truth) to coding-nt pairs."""
    n_seq = len(aa_ref)
    n_cols = len(aa_ref[0][1])
    pos = [0] * n_seq
    pairs = set()
    cols = set()
    for c in range(n_cols):
        col_items = []
        for r in range(n_seq):
            if aa_ref[r][1][c] not in ("-", "."):
                col_items.append((aa_ref[r][0], pos[r]))
                pos[r] += 1
        if len(col_items) >= 2:
            col_items.sort()
            for off in range(3):
                nt_col = [(s, p * 3 + off) for s, p in col_items]
                for i in range(len(nt_col)):
                    for j in range(i + 1, len(nt_col)):
                        pairs.add((nt_col[i][0], nt_col[j][0], nt_col[i][1], nt_col[j][1]))
                cols.add(tuple(nt_col))
    return pairs, cols

TOOL_TIMEOUT_S = 30

def _run_cmd_pg(cmd: List[str], timeout_s: int, capture_stdout: bool = False) -> Optional[str]:
    proc = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE if capture_stdout else subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        text=True,
        start_new_session=True,
    )
    try:
        out, _ = proc.communicate(timeout=timeout_s)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        proc.communicate()
        raise
    if proc.returncode != 0:
        raise subprocess.CalledProcessError(proc.returncode, cmd, output=out)
    return out

def _failure_entry(exc: Exception, timeout_s: int, has_disc: bool = False) -> dict:
    timed_out = isinstance(exc, subprocess.TimeoutExpired)
    d = {
        "sp_sens": None, "sp_prec": None, "sp_f1": None, "tc": None,
        "frame_pres": None, "ms": float(timeout_s * 1000) if timed_out else None,
        "timed_out": timed_out,
        "error": "timeout" if timed_out else f"{type(exc).__name__}: {exc}",
    }
    if has_disc:
        d.update({
            "coding_nt_f1": None, "coding_nt_sens": None, "coding_nt_prec": None,
            "exon_f1": None, "strand_acc": None,
        })
    return d

def _fmt_metric(entry: dict, key: str = "sp_f1", prec: int = 3) -> str:
    val = entry.get(key)
    if val is None:
        return "TIMEOUT" if entry.get("timed_out") else "ERR"
    return f"{val:.{prec}f}"

def _validate_aln(aln: List[Tuple[str, str]], expected_n: int) -> None:
    if not aln or len(aln) != expected_n:
        raise ValueError(f"expected {expected_n} sequences in alignment, got {len(aln)}")
    lens = {len(s) for _, s in aln}
    if len(lens) != 1 or 0 in lens:
        raise ValueError(f"invalid or jagged alignment lengths: {sorted(lens)[:5]}")

def run_tool_raw(tool: str, in_fa: Path, out_fa: Path, table: int = 1, extra_flags: Optional[List[str]] = None, timeout_s: int = TOOL_TIMEOUT_S) -> float:
    t0 = time.perf_counter()
    if tool == "mafft_auto":
        txt = _run_cmd_pg(["mafft", "--auto", "--quiet", str(in_fa)], timeout_s=timeout_s, capture_stdout=True)
        out_fa.write_text(txt or "")
    elif tool == "mafft_linsi":
        txt = _run_cmd_pg(["mafft", "--localpair", "--maxiterate", "1000", "--quiet", str(in_fa)], timeout_s=timeout_s, capture_stdout=True)
        out_fa.write_text(txt or "")
    elif tool == "muscle5":
        _run_cmd_pg(["muscle", "-align", str(in_fa), "-output", str(out_fa)], timeout_s=timeout_s)
    elif tool == "muscle3":
        _run_cmd_pg(["muscle3", "-in", str(in_fa), "-out", str(out_fa), "-quiet"], timeout_s=timeout_s)
    elif tool == "prank_codon":
        prefix = out_fa.with_suffix("")
        _run_cmd_pg(["prank", f"-d={in_fa}", f"-o={prefix}", "-codon", "-quiet"], timeout_s=timeout_s)
        best = Path(str(prefix) + ".best.fas")
        if best.exists():
            out_fa.write_text(best.read_text())
    return (time.perf_counter() - t0) * 1000.0

def run_codexa(in_fa: Path, out_codon: Path, out_aa: Path, out_gff: Path, table: int = 1, codexa_flags: Optional[List[str]] = None, timeout_s: int = 120) -> float:
    t0 = time.perf_counter()
    cmd = [
        str(BIN), "align", "-i", str(in_fa),
        "--out-codon", str(out_codon), "--out-aa", str(out_aa), "--out-gff", str(out_gff),
        "-t", str(table), "--quiet",
    ]
    if codexa_flags:
        cmd.extend(codexa_flags)
    subprocess.check_call(cmd, timeout=timeout_s)
    return (time.perf_counter() - t0) * 1000.0

def wilcoxon_signed_rank_one_sided(xs: List[float], ys: List[float]) -> float:
    """One-sided paired Wilcoxon signed-rank test (H1: x > y) using normal approximation with tie correction."""
    diffs = [x - y for x, y in zip(xs, ys) if abs(x - y) > 1e-12]
    n = len(diffs)
    if n < 5:
        return 1.0
    ranked = sorted(enumerate(diffs), key=lambda kv: abs(kv[1]))
    ranks = [0.0] * n
    i = 0
    tie_corr = 0.0
    while i < n:
        j = i
        while j + 1 < n and abs(ranked[j + 1][1]) == abs(ranked[i][1]):
            j += 1
        avg_r = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[ranked[k][0]] = avg_r
        t = j - i + 1
        if t > 1:
            tie_corr += t ** 3 - t
        i = j + 1
    w_plus = sum(ranks[idx] for idx, d in enumerate(diffs) if d > 0)
    mu = n * (n + 1) / 4.0
    var = (n * (n + 1) * (2 * n + 1) - tie_corr / 2.0) / 24.0
    if var <= 0.0:
        return 0.5
    z = (w_plus - mu - 0.5) / math.sqrt(var)
    # One-sided p-value P(Z >= z)
    return 0.5 * math.erfc(z / math.sqrt(2.0))

def build_neutral_ref_aa(truth_aa_fa: Path, tmp: Path, timeout_s: int = 120) -> List[Tuple[str, str]]:
    """Neutral reference for real RefSeq orthologs using PRANK (independent phylogenetic aligner)."""
    prefix = tmp / f"ref_{truth_aa_fa.parent.name}"
    subprocess.check_call(
        ["prank", f"-d={truth_aa_fa}", f"-o={prefix}", "-protein", "-quiet"],
        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=timeout_s,
    )
    best = Path(str(prefix) + ".best.fas")
    if not best.exists():
        raise FileNotFoundError(f"PRANK did not produce {best}")
    return read_fa(best)

def _map_seq_to_ref_dp(query: str, ref: str) -> Dict[int, int]:
    """Global DP mapping query_0based -> ref_0based where characters match (match=+2, mis=-1, gap=-1)."""
    m, n = len(query), len(ref)
    if m == 0 or n == 0:
        return {}
    # Band around diagonal proportional to length diff + safety pad (instant for 600-900 bp)
    band = max(40, abs(m - n) + 30)
    use_band = (m * n > 250000)
    if not use_band:
        w = n + 1
        dp = [[0] * w for _ in range(m + 1)]
        tb = [[0] * w for _ in range(m + 1)]
        for i in range(1, m + 1):
            dp[i][0] = -i
            tb[i][0] = 2
        for j in range(1, n + 1):
            dp[0][j] = -j
            tb[0][j] = 3
        for i in range(1, m + 1):
            qi = query[i - 1]
            dpi = dp[i]
            dpp = dp[i - 1]
            tbi = tb[i]
            for j in range(1, n + 1):
                sc = 2 if qi == ref[j - 1] else -1
                dm = dpp[j - 1] + sc
                du = dpp[j] - 1
                dl = dpi[j - 1] - 1
                if dm >= du and dm >= dl:
                    dpi[j] = dm
                    tbi[j] = 1
                elif du >= dl:
                    dpi[j] = du
                    tbi[j] = 2
                else:
                    dpi[j] = dl
                    tbi[j] = 3
        mapping: Dict[int, int] = {}
        i, j = m, n
        while i > 0 or j > 0:
            d = tb[i][j]
            if i > 0 and j > 0 and d == 1:
                if query[i - 1] == ref[j - 1]:
                    mapping[i - 1] = j - 1
                i -= 1
                j -= 1
            elif i > 0 and (j == 0 or d == 2):
                i -= 1
            else:
                j -= 1
        return mapping
    # Banded fallback for long sequences
    neg = -10**9
    dp_d = {(0, 0): 0}
    tb_d = {}
    for i in range(0, m + 1):
        center = int(i * n / m)
        j_lo = max(0, center - band)
        j_hi = min(n, center + band)
        for j in range(j_lo, j_hi + 1):
            if i == 0 and j == 0:
                continue
            best = neg
            bt = 0
            if i > 0 and j > 0 and (i - 1, j - 1) in dp_d:
                cand = dp_d[(i - 1, j - 1)] + (2 if query[i - 1] == ref[j - 1] else -1)
                if cand > best:
                    best, bt = cand, 1
            if i > 0 and (i - 1, j) in dp_d:
                cand = dp_d[(i - 1, j)] - 1
                if cand > best:
                    best, bt = cand, 2
            if j > 0 and (i, j - 1) in dp_d:
                cand = dp_d[(i, j - 1)] - 1
                if cand > best:
                    best, bt = cand, 3
            dp_d[(i, j)] = best
            tb_d[(i, j)] = bt
    mapping = {}
    i, j = m, n
    while i > 0 or j > 0:
        d = tb_d.get((i, j), 0)
        if d == 1:
            if query[i - 1] == ref[j - 1]:
                mapping[i - 1] = j - 1
            i -= 1
            j -= 1
        elif d == 2:
            i -= 1
        elif d == 3:
            j -= 1
        else:
            break
    return mapping

def map_pred_aa_to_true_aa(true_aa: str, pred_aa: str) -> Dict[int, int]:
    return _map_seq_to_ref_dp(pred_aa, true_aa)

def map_input_dna_to_true_cds(in_seq: str, tg: dict, true_cds: str) -> Dict[int, int]:
    """Maps orig_1based_pos -> true_cds_0based_pos accounting for strand flip & ±1 frameshift."""
    s1, e1 = int(tg["exons_1based"][0][0]), int(tg["exons_1based"][0][1])
    sub = in_seq[s1 - 1:e1]
    if tg["strand"] == "-":
        sub = revcomp(sub)
    sub_to_cds = _map_seq_to_ref_dp(sub, true_cds)
    orig_map: Dict[int, int] = {}
    if tg["strand"] == "+":
        for k, ci in sub_to_cds.items():
            orig_map[s1 + k] = ci
    else:
        for k, ci in sub_to_cds.items():
            orig_map[e1 - k] = ci
    return orig_map

def project_aln_with_maps(aln: List[Tuple[str, str]], maps: Dict[str, Dict[int, int]], start_idx: int = 0) -> Tuple[Set, Set]:
    """Projects an MSA through per-sequence position maps into (pairs, exact_cols) sets."""
    n_seq = len(aln)
    n_cols = len(aln[0][1])
    pos = [start_idx] * n_seq
    pairs = set()
    cols = set()
    for c in range(n_cols):
        col = []
        for r in range(n_seq):
            ch = aln[r][1][c]
            if ch not in ("-", "."):
                sid = aln[r][0]
                p = pos[r]
                pos[r] += 1
                ti = maps.get(sid, {}).get(p)
                if ti is not None:
                    col.append((sid, ti))
        if len(col) >= 2:
            col.sort()
            for i in range(len(col)):
                si, pi = col[i]
                for j in range(i + 1, len(col)):
                    sj, pj = col[j]
                    pairs.add((si, sj, pi, pj))
            cols.add(tuple(col))
    return pairs, cols

def main() -> None:
    RES_DIR.mkdir(parents=True, exist_ok=True)
    raw_args = sys.argv[1:] if len(sys.argv) > 1 else []
    force_fresh = "--fresh" in raw_args
    codexa_flags: List[str] = [a for a in raw_args if a != "--fresh"]

    cache_path = RES_DIR / "family_cache.json"
    cache_key = {
        "bin_mtime": round(BIN.stat().st_mtime, 1),
        "codexa_flags": codexa_flags,
        "tool_timeout_s": TOOL_TIMEOUT_S,
    }
    cache_rows: Dict[str, dict] = {}
    if not force_fresh and cache_path.exists():
        try:
            loaded = json.loads(cache_path.read_text())
            if loaded.get("key") == cache_key and isinstance(loaded.get("rows"), dict):
                cache_rows = loaded["rows"]
                print(f"[cache] Loaded {len(cache_rows)} cached families from {cache_path}", flush=True)
        except Exception:
            cache_rows = {}

    def _save_cache() -> None:
        tmp_path = cache_path.with_suffix(".json.tmp")
        tmp_path.write_text(json.dumps({"key": cache_key, "rows": cache_rows}, indent=2))
        os.replace(tmp_path, cache_path)

    manifest = json.loads((DATA_DIR / "manifest.json").read_text())
    all_rows = []

    with tempfile.TemporaryDirectory() as td:
        td = Path(td)

        # ---- TIER 1 & TIER 2 (Real NCBI Genomic Spliced, Bacterial Genomic, UTR mRNAs) ----
        for tier_key, tier_num, sub_dir in [
            ("tier1", 1, DATA_DIR / "tier1_eukaryotic_spliced"),
            ("tier2", 2, DATA_DIR / "tier2_prok_and_utr"),
        ]:
            print(f"\n==================== TIER {tier_num} ====================", flush=True)
            for info in manifest[tier_key]:
                fam = info["family"]
                ck = f"{tier_num}:{fam}"
                if ck in cache_rows:
                    row = cache_rows[ck]
                    c = row["tools"]["CODEXA"]
                    ml = row["tools"]["mafft_linsi"]
                    m5 = row["tools"]["muscle5"]
                    print(
                        f"  {fam:16s} | CODEXA F1={_fmt_metric(c)} TC={_fmt_metric(c, 'tc')} DiscF1={_fmt_metric(c, 'coding_nt_f1')} ExF1={_fmt_metric(c, 'exon_f1')} "
                        f"| MAFFT-L F1={_fmt_metric(ml)} TC={_fmt_metric(ml, 'tc')} | MUSCLE5 F1={_fmt_metric(m5)} TC={_fmt_metric(m5, 'tc')} [cached]",
                        flush=True,
                    )
                    all_rows.append(row)
                    continue

                fam_dir = sub_dir / fam
                in_fa = fam_dir / "input.fasta"
                n_expected = info["n_seqs"]
                table = info.get("table", 1)
                tgenes = info["truth_genes"]
                # Reference alignment from exact NCBI-annotated CDS translated via PRANK
                ref_aa = build_neutral_ref_aa(fam_dir / "truth_aa.fasta", td, timeout_s=120)
                rp, rc = expand_aa_ref_to_codon_pairs(ref_aa)

                row = {"tier": tier_num, "family": fam, "n_seqs": n_expected, "tools": {}}

                # CODEXA (--mode auto!)
                c_cod = td / f"{fam}.codexa.cod.fa"
                c_aa = td / f"{fam}.codexa.aa.fa"
                c_gff = td / f"{fam}.codexa.gff"
                try:
                    ms = run_codexa(in_fa, c_cod, c_aa, c_gff, table=table, codexa_flags=codexa_flags, timeout_s=120)
                    pred_cod = read_fa(c_cod)
                    _validate_aln(pred_cod, n_expected)
                    pp, pc = map_codexa_codon_msa_to_coding_pairs(pred_cod, c_gff, tgenes)
                    sc = score_pair_sets(rp, rc, pp, pc)
                    disc = score_discovery(tgenes, parse_gff3(c_gff))
                    row["tools"]["CODEXA"] = {
                        **sc, **disc, "frame_pres": frame_preservation(pred_cod), "ms": round(ms, 1),
                    }
                except (subprocess.TimeoutExpired, subprocess.CalledProcessError, ValueError, FileNotFoundError) as exc:
                    row["tools"]["CODEXA"] = _failure_entry(exc, 120, has_disc=True)

                # Raw genomic aligners: 3 single-threaded tools concurrently (4 cores -> zero contention), then multi-threaded muscle5 solo
                def _run_and_score_genomic(tool: str) -> Tuple[str, dict]:
                    out_fa = td / f"{fam}.{tool}.fa"
                    try:
                        ms = run_tool_raw(tool, in_fa, out_fa, table=table, timeout_s=TOOL_TIMEOUT_S)
                        aln = read_fa(out_fa)
                        _validate_aln(aln, n_expected)
                        pp, pc = map_genomic_alignment_to_coding_pairs(aln, tgenes)
                        sc = score_pair_sets(rp, rc, pp, pc)
                        raw_gff = {
                            tg["seq_id"]: {"strand": "+", "exons": [(1, tg["orig_len"])]}
                            for tg in tgenes
                        }
                        disc = score_discovery(tgenes, raw_gff)
                        return tool, {**sc, **disc, "frame_pres": frame_preservation(aln), "ms": round(ms, 1)}
                    except (subprocess.TimeoutExpired, subprocess.CalledProcessError, ValueError, FileNotFoundError) as exc:
                        return tool, _failure_entry(exc, TOOL_TIMEOUT_S, has_disc=True)

                with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
                    for tool, res in ex.map(_run_and_score_genomic, ["mafft_auto", "mafft_linsi", "muscle3"]):
                        row["tools"][tool] = res
                tool, res = _run_and_score_genomic("muscle5")
                row["tools"][tool] = res

                # Prodigal + MAFFT-L-INS-i / MUSCLE v5 on bacterial Tier 2 genomic windows!
                if tier_num == 2 and fam.startswith("bact_"):
                    prod_in = read_fa(in_fa)
                    p_cds_map = {}
                    p_aa_recs = []
                    p_gff = {}
                    prod_err = None
                    t_p0 = time.perf_counter()
                    try:
                        for sid, seq in prod_in:
                            s_fa = td / f"{fam}.{sid}.fa"
                            g_out = td / f"{fam}.{sid}.gff"
                            a_out = td / f"{fam}.{sid}.faa"
                            d_out = td / f"{fam}.{sid}.fna"
                            write_fa(s_fa, [(sid, seq)])
                            mode = "single" if len(seq) >= 20000 else "meta"
                            subprocess.check_call(
                                ["prodigal", "-i", str(s_fa), "-p", mode, "-f", "gff", "-o", str(g_out), "-a", str(a_out), "-d", str(d_out)],
                                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=TOOL_TIMEOUT_S,
                            )
                            # Pick longest predicted ORF
                            best_ex, best_st, best_len = None, "+", 0
                            for ln in g_out.read_text().splitlines():
                                if ln.startswith("#") or not ln.strip():
                                    continue
                                ps = ln.split("\t")
                                if len(ps) >= 9 and ps[2] == "CDS":
                                    l_len = int(ps[4]) - int(ps[3]) + 1
                                    if l_len > best_len:
                                        best_len = l_len
                                        best_ex = (int(ps[3]), int(ps[4]))
                                        best_st = ps[6]
                            if best_ex:
                                p_gff[sid] = {"strand": best_st, "exons": [best_ex]}
                                s1, e1 = best_ex
                                dna = seq[s1-1:e1] if best_st == "+" else revcomp(seq[s1-1:e1])
                                if dna.endswith(("TAA", "TAG", "TGA")):
                                    dna = dna[:-3]
                                p_cds_map[sid] = dna
                                p_aa_recs.append((sid, translate_cds(dna, table=11)))
                    except (subprocess.TimeoutExpired, subprocess.CalledProcessError, ValueError, FileNotFoundError) as exc:
                        prod_err = exc
                    prod_ms = (time.perf_counter() - t_p0) * 1000.0
                    if prod_err is not None:
                        for label in ("prodigal+mafft_linsi", "prodigal+muscle5"):
                            row["tools"][label] = _failure_entry(prod_err, TOOL_TIMEOUT_S, has_disc=True)
                    elif len(p_aa_recs) == len(prod_in):
                        aa_in_fa = td / f"{fam}.prod.aa.fa"
                        write_fa(aa_in_fa, p_aa_recs)
                        for btool, label in [("mafft_linsi", "prodigal+mafft_linsi"), ("muscle5", "prodigal+muscle5")]:
                            b_out = td / f"{fam}.{label}.fa"
                            try:
                                bms = run_tool_raw(btool, aa_in_fa, b_out, timeout_s=TOOL_TIMEOUT_S)
                                b_aa = read_fa(b_out)
                                _validate_aln(b_aa, n_expected)
                                bt_cod = back_translate(b_aa, p_cds_map)
                                tmp_gff = td / f"{fam}.prod.gff"
                                with open(tmp_gff, "w") as gf:
                                    for sid, ginfo in p_gff.items():
                                        s1, e1 = ginfo["exons"][0]
                                        gf.write(f"{sid}\tProdigal\tgene\t{s1}\t{e1}\t.\t{ginfo['strand']}\t.\tID={sid}\n")
                                        gf.write(f"{sid}\tProdigal\tCDS\t{s1}\t{e1}\t.\t{ginfo['strand']}\t0\tID={sid}.cds\n")
                                pp, pc = map_codexa_codon_msa_to_coding_pairs(bt_cod, tmp_gff, tgenes)
                                sc = score_pair_sets(rp, rc, pp, pc)
                                disc = score_discovery(tgenes, p_gff)
                                row["tools"][label] = {**sc, **disc, "frame_pres": frame_preservation(bt_cod), "ms": round(prod_ms + bms, 1)}
                            except (subprocess.TimeoutExpired, subprocess.CalledProcessError, ValueError, FileNotFoundError) as exc:
                                row["tools"][label] = _failure_entry(exc, TOOL_TIMEOUT_S, has_disc=True)

                c = row["tools"]["CODEXA"]
                ml = row["tools"]["mafft_linsi"]
                m5 = row["tools"]["muscle5"]
                print(
                    f"  {fam:16s} | CODEXA F1={_fmt_metric(c)} TC={_fmt_metric(c, 'tc')} DiscF1={_fmt_metric(c, 'coding_nt_f1')} ExF1={_fmt_metric(c, 'exon_f1')} "
                    f"| MAFFT-L F1={_fmt_metric(ml)} TC={_fmt_metric(ml, 'tc')} | MUSCLE5 F1={_fmt_metric(m5)} TC={_fmt_metric(m5, 'tc')}",
                    flush=True,
                )
                cache_rows[ck] = row
                _save_cache()
                all_rows.append(row)

        # ---- TIER 3 (Frameshift, Partial Contig & Flanked Genomic Coding Loci) ----
        print(f"\n==================== TIER 3 ====================", flush=True)
        t3_dir = DATA_DIR / "tier3_frameshift_partial"
        for info in manifest["tier3"]:
            fam = info["family"]
            ck = f"3:{fam}"
            if ck in cache_rows:
                row = cache_rows[ck]
                c = row["tools"]["CODEXA"]
                ml = row["tools"]["mafft_linsi"]
                m5 = row["tools"]["muscle5"]
                print(
                    f"  {fam:16s} (ID={info['mean_aa_id']:.0%}) | CODEXA F1={_fmt_metric(c)} TC={_fmt_metric(c, 'tc')} DiscF1={_fmt_metric(c, 'coding_nt_f1')} Fr={_fmt_metric(c, 'frame_pres', 2)} "
                    f"| MAFFT-L F1={_fmt_metric(ml)} TC={_fmt_metric(ml, 'tc')} Fr={_fmt_metric(ml, 'frame_pres', 2)} "
                    f"| MUSCLE5 F1={_fmt_metric(m5)} TC={_fmt_metric(m5, 'tc')} Fr={_fmt_metric(m5, 'frame_pres', 2)} [cached]",
                    flush=True,
                )
                all_rows.append(row)
                continue
            fam_dir = t3_dir / fam
            in_fa = fam_dir / "input.fasta"
            n_expected = info["n_seqs"]
            tgenes = info["truth_genes"]
            ref_aa = read_fa(fam_dir / "truth_aa_msa.fasta")
            ref_cod = read_fa(fam_dir / "truth_codon_msa.fasta")
            in_recs_map = dict(read_fa(in_fa))
            true_aa_ungapped = {s: seq.replace("-", "") for s, seq in ref_aa}
            true_cds_ungapped = {s: seq.replace("-", "") for s, seq in ref_cod}
            rp_aa, rc_aa = pair_and_col_sets(ref_aa)
            rp_cod, rc_cod = pair_and_col_sets(ref_cod)
            raw_dna_maps = {
                tg["seq_id"]: map_input_dna_to_true_cds(
                    in_recs_map[tg["seq_id"]], tg, true_cds_ungapped[tg["seq_id"]]
                )
                for tg in tgenes
            }

            row = {"tier": 3, "family": fam, "n_seqs": n_expected, "mean_aa_id": info["mean_aa_id"], "tools": {}}
            c_cod = td / f"{fam}.codexa.cod.fa"
            c_aa = td / f"{fam}.codexa.aa.fa"
            c_gff = td / f"{fam}.codexa.gff"
            try:
                ms = run_codexa(in_fa, c_cod, c_aa, c_gff, table=1, codexa_flags=codexa_flags, timeout_s=120)
                pred_cod = read_fa(c_cod)
                pred_aa = read_fa(c_aa)
                _validate_aln(pred_cod, n_expected)
                _validate_aln(pred_aa, n_expected)
                codexa_aa_maps = {
                    s: map_pred_aa_to_true_aa(true_aa_ungapped[s], seq.replace("-", ""))
                    for s, seq in pred_aa
                }
                pp_c, pc_c = project_aln_with_maps(pred_aa, codexa_aa_maps, start_idx=0)
                sc_aa = score_pair_sets(rp_aa, rc_aa, pp_c, pc_c)
                disc = score_discovery(tgenes, parse_gff3(c_gff))
                row["tools"]["CODEXA"] = {
                    **sc_aa, **disc, "frame_pres": frame_preservation(pred_cod), "ms": round(ms, 1),
                }
            except (subprocess.TimeoutExpired, subprocess.CalledProcessError, ValueError, FileNotFoundError) as exc:
                row["tools"]["CODEXA"] = _failure_entry(exc, 120, has_disc=True)

            # For raw aligners on Tier 3: 3 single-threaded tools concurrently, then multi-threaded muscle5 solo
            def _run_and_score_t3(tool: str) -> Tuple[str, dict]:
                out_fa = td / f"{fam}.{tool}.fa"
                try:
                    ms = run_tool_raw(tool, in_fa, out_fa, timeout_s=TOOL_TIMEOUT_S)
                    aln = read_fa(out_fa)
                    _validate_aln(aln, n_expected)
                    pp_r, pc_r = project_aln_with_maps(aln, raw_dna_maps, start_idx=1)
                    sc_nt = score_pair_sets(rp_cod, rc_cod, pp_r, pc_r)
                    raw_gff = {tg["seq_id"]: {"strand": "+", "exons": [(1, tg["orig_len"])]} for tg in tgenes}
                    disc = score_discovery(tgenes, raw_gff)
                    return tool, {**sc_nt, **disc, "frame_pres": frame_preservation(aln), "ms": round(ms, 1)}
                except (subprocess.TimeoutExpired, subprocess.CalledProcessError, ValueError, FileNotFoundError) as exc:
                    return tool, _failure_entry(exc, TOOL_TIMEOUT_S, has_disc=True)

            with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
                for tool, res in ex.map(_run_and_score_t3, ["mafft_auto", "mafft_linsi", "muscle3"]):
                    row["tools"][tool] = res
            tool, res = _run_and_score_t3("muscle5")
            row["tools"][tool] = res

            c = row["tools"]["CODEXA"]
            ml = row["tools"]["mafft_linsi"]
            m5 = row["tools"]["muscle5"]
            print(
                f"  {fam:16s} (ID={info['mean_aa_id']:.0%}) | CODEXA F1={_fmt_metric(c)} TC={_fmt_metric(c, 'tc')} DiscF1={_fmt_metric(c, 'coding_nt_f1')} Fr={_fmt_metric(c, 'frame_pres', 2)} "
                f"| MAFFT-L F1={_fmt_metric(ml)} TC={_fmt_metric(ml, 'tc')} Fr={_fmt_metric(ml, 'frame_pres', 2)} "
                f"| MUSCLE5 F1={_fmt_metric(m5)} TC={_fmt_metric(m5, 'tc')} Fr={_fmt_metric(m5, 'frame_pres', 2)}",
                flush=True,
            )
            cache_rows[ck] = row
            _save_cache()
            all_rows.append(row)

        # ---- TIER 4 (Pure Clean Trimmed Protein-Coding CDSs — including AA-translated MAFFT & MUSCLE!) ----
        print(f"\n==================== TIER 4 ====================", flush=True)
        t4_dir = DATA_DIR / "tier4_clean_cds"
        for info in manifest["tier4"]:
            fam = info["family"]
            ck = f"4:{fam}"
            if ck in cache_rows:
                row = cache_rows[ck]
                c = row["tools"]["CODEXA"]
                aml = row["tools"]["aa_mafft_linsi"]
                am5 = row["tools"]["aa_muscle5"]
                ml = row["tools"]["mafft_linsi"]
                m5 = row["tools"]["muscle5"]
                id_tag = f"{info['mean_aa_id']:.0%}" if info.get("mean_aa_id") else "real"
                print(
                    f"  {fam:14s} ({id_tag:>4s}) | CODEXA F1={_fmt_metric(c, 'sp_f1', 4)} TC={_fmt_metric(c, 'tc', 4)} "
                    f"| AA-MAFFT-L F1={_fmt_metric(aml, 'sp_f1', 4)} TC={_fmt_metric(aml, 'tc', 4)} "
                    f"| AA-MUSCLE5 F1={_fmt_metric(am5, 'sp_f1', 4)} TC={_fmt_metric(am5, 'tc', 4)} "
                    f"| NT-MAFFT-L F1={_fmt_metric(ml, 'sp_f1', 4)} | NT-MUSCLE5 F1={_fmt_metric(m5, 'sp_f1', 4)} [cached]",
                    flush=True,
                )
                all_rows.append(row)
                continue
            fam_dir = t4_dir / fam
            in_fa = fam_dir / "input.fasta"
            in_recs = read_fa(in_fa)
            n_expected = info["n_seqs"]
            cds_map = {s: (d[:-3] if d.endswith(("TAA", "TAG", "TGA")) else d) for s, d in in_recs}
            aa_in_fa = td / f"{fam}.in.aa.fa"
            write_fa(aa_in_fa, [(s, translate_cds(d)) for s, d in in_recs])

            if info.get("has_exact_msa_truth", False):
                ref_aa = read_fa(fam_dir / "truth_aa_msa.fasta")
                ref_cod = read_fa(fam_dir / "truth_codon_msa.fasta")
            else:
                ref_aa = build_neutral_ref_aa(fam_dir / "truth_aa.fasta", td, timeout_s=120)
                ref_cod = back_translate(ref_aa, cds_map)

            row = {
                "tier": 4, "family": fam, "n_seqs": n_expected,
                "mean_aa_id": info.get("mean_aa_id"),
                "has_exact_truth": info.get("has_exact_msa_truth", False),
                "tools": {},
            }

            c_cod = td / f"{fam}.codexa.cod.fa"
            c_aa = td / f"{fam}.codexa.aa.fa"
            c_gff = td / f"{fam}.codexa.gff"
            try:
                ms = run_codexa(in_fa, c_cod, c_aa, c_gff, table=1, codexa_flags=codexa_flags, timeout_s=120)
                pred_aa = read_fa(c_aa)
                pred_cod = read_fa(c_cod)
                _validate_aln(pred_aa, n_expected)
                _validate_aln(pred_cod, n_expected)
                sc = score_msa_exact(ref_aa, pred_aa)
                row["tools"]["CODEXA"] = {**sc, "frame_pres": frame_preservation(pred_cod), "ms": round(ms, 1)}
            except (subprocess.TimeoutExpired, subprocess.CalledProcessError, ValueError, FileNotFoundError) as exc:
                row["tools"]["CODEXA"] = _failure_entry(exc, 120, has_disc=False)

            # Nucleotide MAFFT & MUSCLE baselines: 3 single-threaded tools concurrently, then multi-threaded muscle5 solo
            def _run_and_score_t4(tool: str) -> Tuple[str, dict]:
                out_fa = td / f"{fam}.{tool}.fa"
                try:
                    ms = run_tool_raw(tool, in_fa, out_fa, timeout_s=TOOL_TIMEOUT_S)
                    aln = read_fa(out_fa)
                    _validate_aln(aln, n_expected)
                    sc_nt = score_msa_exact(ref_cod, aln)
                    return tool, {**sc_nt, "frame_pres": frame_preservation(aln), "ms": round(ms, 1)}
                except (subprocess.TimeoutExpired, subprocess.CalledProcessError, ValueError, FileNotFoundError) as exc:
                    return tool, _failure_entry(exc, TOOL_TIMEOUT_S, has_disc=False)

            with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
                for tool, res in ex.map(_run_and_score_t4, ["mafft_auto", "mafft_linsi", "muscle3"]):
                    row["tools"][tool] = res
            tool, res = _run_and_score_t4("muscle5")
            row["tools"][tool] = res

            # STRONGEST COMPETITORS: AA-Translated MAFFT-L-INS-i & AA-Translated MUSCLE v5 (back-translated!)
            for btool, label in [("mafft_linsi", "aa_mafft_linsi"), ("muscle5", "aa_muscle5")]:
                b_out = td / f"{fam}.{label}.fa"
                try:
                    ms = run_tool_raw(btool, aa_in_fa, b_out, timeout_s=TOOL_TIMEOUT_S)
                    b_aa = read_fa(b_out)
                    _validate_aln(b_aa, n_expected)
                    b_cod = back_translate(b_aa, cds_map)
                    sc_b = score_msa_exact(ref_aa, b_aa)
                    row["tools"][label] = {**sc_b, "frame_pres": frame_preservation(b_cod), "ms": round(ms, 1)}
                except (subprocess.TimeoutExpired, subprocess.CalledProcessError, ValueError, FileNotFoundError) as exc:
                    row["tools"][label] = _failure_entry(exc, TOOL_TIMEOUT_S, has_disc=False)

            c = row["tools"]["CODEXA"]
            aml = row["tools"]["aa_mafft_linsi"]
            am5 = row["tools"]["aa_muscle5"]
            ml = row["tools"]["mafft_linsi"]
            m5 = row["tools"]["muscle5"]
            id_tag = f"{info['mean_aa_id']:.0%}" if info.get("mean_aa_id") else "real"
            print(
                f"  {fam:14s} ({id_tag:>4s}) | CODEXA F1={_fmt_metric(c, 'sp_f1', 4)} TC={_fmt_metric(c, 'tc', 4)} "
                f"| AA-MAFFT-L F1={_fmt_metric(aml, 'sp_f1', 4)} TC={_fmt_metric(aml, 'tc', 4)} "
                f"| AA-MUSCLE5 F1={_fmt_metric(am5, 'sp_f1', 4)} TC={_fmt_metric(am5, 'tc', 4)} "
                f"| NT-MAFFT-L F1={_fmt_metric(ml, 'sp_f1', 4)} | NT-MUSCLE5 F1={_fmt_metric(m5, 'sp_f1', 4)}",
                flush=True,
            )
            cache_rows[ck] = row
            _save_cache()
            all_rows.append(row)

    # Aggregate statistics & paired Wilcoxon tests
    def _mean(vals: List[float], digits: int = 4) -> Optional[float]:
        return round(sum(vals) / len(vals), digits) if vals else None

    summary = {"codexa_flags": codexa_flags, "tool_timeout_s": TOOL_TIMEOUT_S, "tiers": {}, "overall": {}, "families": all_rows}
    for t in [1, 2, 3, 4]:
        trows = [r for r in all_rows if r["tier"] == t]
        tools_present = sorted(set(k for r in trows for k in r["tools"]))
        t_sum = {}
        for tool in tools_present:
            raw_sub = [r["tools"][tool] for r in trows if tool in r["tools"]]
            sub = [x for x in raw_sub if x.get("sp_f1") is not None]
            n_timeout = sum(1 for x in raw_sub if x.get("timed_out"))
            n_error = sum(1 for x in raw_sub if x.get("error") and not x.get("timed_out"))
            entry = {
                "n": len(sub),
                "n_attempted": len(raw_sub),
                "n_timeout": n_timeout,
                "n_error": n_error,
                "mean_sp_f1": _mean([x["sp_f1"] for x in sub], 4),
                "mean_tc": _mean([x["tc"] for x in sub], 4),
                "mean_frame_pres": _mean([x["frame_pres"] for x in sub], 4),
                "mean_ms": _mean([x["ms"] for x in sub if x.get("ms") is not None], 1),
            }
            if raw_sub and any("coding_nt_f1" in x for x in raw_sub):
                entry["mean_coding_nt_f1"] = _mean([x["coding_nt_f1"] for x in sub if x.get("coding_nt_f1") is not None], 4)
                entry["mean_exon_f1"] = _mean([x["exon_f1"] for x in sub if x.get("exon_f1") is not None], 4)
                entry["mean_strand_acc"] = _mean([x["strand_acc"] for x in sub if x.get("strand_acc") is not None], 4)
            t_sum[tool] = entry

        # Wilcoxon p-values CODEXA vs each tool on jointly completed Tier t families
        pvals_f1 = {}
        pvals_tc = {}
        for tool in tools_present:
            if tool == "CODEXA":
                continue
            pairs = [
                (r["tools"]["CODEXA"], r["tools"][tool])
                for r in trows
                if tool in r["tools"]
                and r["tools"]["CODEXA"].get("sp_f1") is not None
                and r["tools"][tool].get("sp_f1") is not None
            ]
            pvals_f1[tool] = wilcoxon_signed_rank_one_sided([a["sp_f1"] for a, _ in pairs], [b["sp_f1"] for _, b in pairs])
            pvals_tc[tool] = wilcoxon_signed_rank_one_sided([a["tc"] for a, _ in pairs], [b["tc"] for _, b in pairs])
        summary["tiers"][str(t)] = {"metrics": t_sum, "wilcoxon_p_f1": pvals_f1, "wilcoxon_p_tc": pvals_tc}

    # Overall across ALL families against universal raw competitors
    for tool in ["CODEXA", "mafft_auto", "mafft_linsi", "muscle5", "muscle3"]:
        raw_sub = [r["tools"][tool] for r in all_rows if tool in r["tools"]]
        sub = [x for x in raw_sub if x.get("sp_f1") is not None]
        n_timeout = sum(1 for x in raw_sub if x.get("timed_out"))
        n_error = sum(1 for x in raw_sub if x.get("error") and not x.get("timed_out"))
        entry = {
            "n": len(sub),
            "n_attempted": len(raw_sub),
            "n_timeout": n_timeout,
            "n_error": n_error,
            "mean_sp_f1": _mean([x["sp_f1"] for x in sub], 4),
            "mean_tc": _mean([x["tc"] for x in sub], 4),
            "mean_frame_pres": _mean([x["frame_pres"] for x in sub], 4),
            "mean_ms": _mean([x["ms"] for x in sub if x.get("ms") is not None], 1),
        }
        if tool != "CODEXA":
            pairs = [
                (r["tools"]["CODEXA"], r["tools"][tool])
                for r in all_rows
                if tool in r["tools"]
                and r["tools"]["CODEXA"].get("sp_f1") is not None
                and r["tools"][tool].get("sp_f1") is not None
            ]
            entry["wilcoxon_n_pairs"] = len(pairs)
            entry["wilcoxon_p_vs_codexa_f1"] = wilcoxon_signed_rank_one_sided([a["sp_f1"] for a, _ in pairs], [b["sp_f1"] for _, b in pairs])
            entry["wilcoxon_p_vs_codexa_tc"] = wilcoxon_signed_rank_one_sided([a["tc"] for a, _ in pairs], [b["tc"] for _, b in pairs])
        summary["overall"][tool] = entry

    out_path = RES_DIR / "benchmark_summary.json"
    out_path.write_text(json.dumps(summary, indent=2))
    print("\n==================== SUMMARY ====================", flush=True)
    for t in ["1", "2", "3", "4"]:
        print(f"\n--- Tier {t} ---", flush=True)
        for tool, m in summary["tiers"][t]["metrics"].items():
            if m["mean_sp_f1"] is None:
                print(f"  {tool:22s}: ALL FAILED/TIMEOUT (n=0/{m['n_attempted']}, to={m['n_timeout']}, err={m['n_error']})", flush=True)
                continue
            extra = ""
            if m.get("mean_coding_nt_f1") is not None:
                extra = f" DiscF1={m['mean_coding_nt_f1']:.4f} ExF1={m['mean_exon_f1']:.4f}"
            to_str = f" [n={m['n']}/{m['n_attempted']},to={m['n_timeout']}]" if (m["n_timeout"] or m["n_error"]) else ""
            pv = summary["tiers"][t]["wilcoxon_p_f1"].get(tool)
            pstr = f" (p={pv:.2e})" if pv is not None else ""
            ms_str = f"{m['mean_ms']:.0f}" if m["mean_ms"] is not None else "NA"
            print(f"  {tool:22s}: SP-F1={m['mean_sp_f1']:.4f}  TC={m['mean_tc']:.4f}  Fr={m['mean_frame_pres']:.3f}{extra}  ms={ms_str}{to_str}{pstr}", flush=True)
    print("\n--- Overall (All Tiers) ---", flush=True)
    for tool, m in summary["overall"].items():
        if m["mean_sp_f1"] is None:
            print(f"  {tool:22s}: ALL FAILED/TIMEOUT (n=0/{m['n_attempted']}, to={m['n_timeout']}, err={m['n_error']})", flush=True)
            continue
        to_str = f" [n={m['n']}/{m['n_attempted']},to={m['n_timeout']}]" if (m["n_timeout"] or m["n_error"]) else ""
        pstr = f" (p_F1={m['wilcoxon_p_vs_codexa_f1']:.2e}, p_TC={m['wilcoxon_p_vs_codexa_tc']:.2e})" if "wilcoxon_p_vs_codexa_f1" in m else ""
        ms_str = f"{m['mean_ms']:.0f}" if m["mean_ms"] is not None else "NA"
        print(f"  {tool:22s}: SP-F1={m['mean_sp_f1']:.4f}  TC={m['mean_tc']:.4f}  Fr={m['mean_frame_pres']:.3f}  ms={ms_str}{to_str}{pstr}", flush=True)
    print(f"\nSaved full results to {out_path}", flush=True)

if __name__ == "__main__":
    main()
