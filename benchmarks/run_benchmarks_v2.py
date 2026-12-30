#!/usr/bin/env python3
"""
CODEXA v0.3 Comprehensive, Fair, Unmasked Benchmark Runner (`run_benchmarks_v2.py`).

Evaluates CODEXA v0.3.0 against frozen CODEXA v0.2.0, CODEXA v0.1.0, and fair, properly
parameterized community baselines across Tiers 1-5 (and `--dev-cal`), using `codexa score` v2.1
(unmasked e2e-NT-SP, gap-aware e2e-Hom-SP, non-fabricating e2e-Codon-SP, non-singleton
e2e-TC-ge2-F1 & e2e-TC-Full-F1, conditional diagnostics, discovery/exon/spliced-only splice,
intron-free FP counts, start/stop/strand, in-frame codon accuracy, and 4-class frameshift
maximum-cardinality bipartite F1).
"""

import argparse
import heapq
import json
import math
import os
import random
import re
import resource
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
DEV_CAL_DIR = BASE_DIR / "dev_cal"
RES_DIR = BASE_DIR / "results"
REF_CACHE_DIR = RES_DIR / "ref_msa_cache"
CODEXA_V03_BIN = BASE_DIR.parent / "target" / "release" / "codexa"
CODEXA_V02_BIN = Path(os.environ.get("CODEXA_V02_BIN", "/tmp/codexa_v0_2_0"))
CODEXA_V01_BIN = Path(os.environ.get("CODEXA_V01_BIN", "/tmp/codexa_v0_1_0"))
TIME_BIN = Path("/usr/bin/time")

DEFAULT_TOOLS = [
    "codexa_v0_1_0",
    "codexa_v0_2_0",
    "codexa_v0_3_0",
    "codexa_v0_3_recall",
    "codexa_v0_3_precision",
    "mafft_auto_adj",
    "mafft_linsi_adj",
    "muscle5_raw",
    "getorf_rbh_mafft",
    "prodigal_rbh_mafft",
    "aa_mafft_linsi",
    "aa_muscle5",
    "fsa",
    "prank_codon",
]

ABLATION_ARMS: List[Tuple[str, List[str], str]] = [
    ("A0_full", [], "Full CODEXA v0.3 balanced default"),
    ("A1_no_syn", ["--syn-mode", "off"], "Disable synonymous codon-ancestry channel"),
    ("A2_fixed_ctmc", ["--ctmc-params", "fixed"], "Fixed CTMC params instead of EB-MAP + CF3x4"),
    ("A3_with_struct_gap", ["--struct-gamma", "0.45"], "Enable Rose/DSSP structural gap-open prior (gamma=0.45)"),
    ("A4_no_cons", ["--consistency-rounds", "0"], "Disable PC-DW-PCT consistency"),
    ("A5_no_felsenstein", ["--profile-weight", "0.0"], "Disable Plan-7 Felsenstein profile score"),
    ("A6_no_refine", ["--max-refine-sweeps", "0"], "Disable iterative refinement"),
    ("A7_pass1_only", ["--discovery-pass1-only"], "Disable Pass-2 corridor profile refinement"),
]

TAU_SWEEP_GRID = [0.00, 0.04, 0.06, 0.08, 0.12, 0.18, 0.24, 0.34, 0.50, 0.75]

# =============================================================================
# 1. Genetic Codes & FASTA / GFF3 I/O Helpers
# =============================================================================

NCBI_TABLES: Dict[int, Tuple[str, str]] = {
    1: (
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        "---M------**--*----M---------------M----------------------------",
    ),
    2: (
        "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
        "----------**--------------------MMMM----------**---M------------",
    ),
    4: (
        "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        "--MM------**-------M------------MMMM---------------M------------",
    ),
    5: (
        "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
        "---M------**--------------------MMMM---------------M------------",
    ),
    6: (
        "FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        "--------------*--------------------M----------------------------",
    ),
    9: (
        "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        "----------**-----------------------M---------------M------------",
    ),
    11: (
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        "---M------**--*----M------------MMMM---------------M------------",
    ),
    12: (
        "FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        "----------**--*----M---------------M----------------------------",
    ),
}

_GC_CACHE: Dict[int, Tuple[Dict[str, str], Set[str], Set[str]]] = {}


def get_gcode(table_id: int) -> Tuple[Dict[str, str], Set[str], Set[str]]:
    if table_id not in _GC_CACHE:
        aas, starts = NCBI_TABLES.get(table_id, NCBI_TABLES[1])
        order = "TCAG"
        c2a: Dict[str, str] = {}
        st_set: Set[str] = set()
        stop_set: Set[str] = set()
        idx = 0
        for b0 in order:
            for b1 in order:
                for b2 in order:
                    cod = b0 + b1 + b2
                    aa = aas[idx]
                    c2a[cod] = aa
                    if starts[idx] == "M":
                        st_set.add(cod)
                    if aa == "*":
                        stop_set.add(cod)
                    idx += 1
        _GC_CACHE[table_id] = (c2a, st_set, stop_set)
    return _GC_CACHE[table_id]


TRANS_RC = str.maketrans("ACGTUacgtuRYSWKMBDHVryswkmbdhvNn-", "TGCAAtgcaaYRSWMKVHDByrswmkvhdbNn-")


def revcomp(s: str) -> str:
    return s.translate(TRANS_RC)[::-1]


def norm_dna(s: str) -> str:
    return s.upper().replace("U", "T")


def read_fasta(path: Path) -> List[Tuple[str, str]]:
    recs: List[Tuple[str, str]] = []
    sid: Optional[str] = None
    buf: List[str] = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if sid is not None:
                recs.append((sid, norm_dna("".join(buf))))
            sid = line[1:].strip().split()[0]
            buf = []
        elif sid is not None:
            buf.append(line)
    if sid is not None:
        recs.append((sid, norm_dna("".join(buf))))
    return recs


def write_fasta(path: Path, recs: Sequence[Tuple[str, str]], wrap: int = 80) -> None:
    with open(path, "w") as f:
        for sid, seq in recs:
            f.write(f">{sid}\n")
            if wrap <= 0:
                f.write(seq + "\n")
            else:
                for i in range(0, len(seq), wrap):
                    f.write(seq[i : i + wrap] + "\n")


def translate_cds(dna: str, table: int = 1, strip_stop: bool = True) -> str:
    c2a, starts, stops = get_gcode(table)
    s = norm_dna(dna)
    if strip_stop and len(s) >= 3 and s[-3:] in stops:
        s = s[:-3]
    out = []
    for i in range(0, len(s) - 2, 3):
        cod = s[i : i + 3]
        if i == 0 and cod in starts:
            out.append("M")
        else:
            out.append(c2a.get(cod, "X"))
    return "".join(out)


def back_translate_aa(aa_aln: Sequence[Tuple[str, str]], cds_map: Dict[str, str]) -> List[Tuple[str, str]]:
    out = []
    for sid, aas in aa_aln:
        dna = cds_map[sid]
        pos = 0
        buf = []
        for ch in aas:
            if ch in ("-", "."):
                buf.append("---")
            else:
                buf.append(dna[pos : pos + 3] if pos + 3 <= len(dna) else "NNN")
                pos += 3
        out.append((sid, "".join(buf)))
    return out


# =============================================================================
# 2. Subprocess Execution with Wall Time, CPU Time & Peak RSS Measurement
# =============================================================================

def run_measured(
    cmd: List[str],
    timeout_s: float,
    capture_stdout: bool = False,
    cwd: Optional[Path] = None,
) -> Dict[str, Any]:
    """
    Runs a command in an isolated process group with strict timeout cleanup,
    capturing wall_ms, cpu_ms (user + sys), and peak_rss_kb via `/usr/bin/time -v`
    when installed, or Linux `os.wait4` kernel rusage fallback.
    """
    t0 = time.perf_counter()
    use_gnu_time = TIME_BIN.exists() and os.access(str(TIME_BIN), os.X_OK)
    time_log: Optional[Path] = None
    exec_cmd = cmd
    if use_gnu_time:
        fd, tmp_name = tempfile.mkstemp(prefix="codexa_time_", suffix=".txt")
        os.close(fd)
        time_log = Path(tmp_name)
        exec_cmd = [str(TIME_BIN), "-v", "-o", str(time_log)] + cmd

    timed_out = False
    stdout_txt = ""
    stderr_txt = ""
    rc = -1
    cpu_ms = 0.0
    peak_rss_kb = 0

    proc = subprocess.Popen(
        exec_cmd,
        stdout=subprocess.PIPE if capture_stdout else subprocess.DEVNULL,
        stderr=subprocess.PIPE,
        cwd=str(cwd) if cwd else None,
        start_new_session=True,
    )

    out_chunks: List[bytes] = []
    err_chunks: List[bytes] = []

    def _drain(stream, sink):
        if stream is None:
            return
        try:
            while True:
                data = stream.read(65536)
                if not data:
                    break
                sink.append(data)
        finally:
            stream.close()

    t_out = threading.Thread(target=_drain, args=(proc.stdout, out_chunks), daemon=True)
    t_err = threading.Thread(target=_drain, args=(proc.stderr, err_chunks), daemon=True)
    t_out.start()
    t_err.start()

    def _killer():
        nonlocal timed_out
        timed_out = True
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass

    timer = threading.Timer(timeout_s, _killer)
    timer.start()
    try:
        _, status, rusage = os.wait4(proc.pid, 0)
        timer.cancel()
        if os.WIFEXITED(status):
            rc = os.WEXITSTATUS(status)
        elif os.WIFSIGNALED(status):
            rc = -os.WTERMSIG(status)
        else:
            rc = -1
        cpu_ms = (rusage.ru_utime + rusage.ru_stime) * 1000.0
        peak_rss_kb = int(rusage.ru_maxrss)
        # Prevent Popen.__del__ from warning about unwaited child
        proc.returncode = rc
    finally:
        timer.cancel()
        t_out.join(timeout=5.0)
        t_err.join(timeout=5.0)

    wall_ms = (time.perf_counter() - t0) * 1000.0
    stdout_txt = b"".join(out_chunks).decode("utf-8", errors="replace")
    stderr_txt = b"".join(err_chunks).decode("utf-8", errors="replace")

    if time_log is not None:
        try:
            if time_log.exists():
                txt = time_log.read_text(errors="replace")
                m_rss = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", txt)
                m_usr = re.search(r"User time \(seconds\):\s*([0-9.]+)", txt)
                m_sys = re.search(r"System time \(seconds\):\s*([0-9.]+)", txt)
                if m_rss:
                    peak_rss_kb = int(m_rss.group(1))
                if m_usr and m_sys:
                    cpu_ms = (float(m_usr.group(1)) + float(m_sys.group(1))) * 1000.0
        finally:
            try:
                time_log.unlink()
            except OSError:
                pass

    return {
        "returncode": rc,
        "stdout": stdout_txt,
        "stderr": stderr_txt,
        "wall_ms": round(wall_ms, 2),
        "cpu_ms": round(cpu_ms, 2),
        "peak_rss_kb": peak_rss_kb,
        "timed_out": timed_out,
    }


# =============================================================================
# 3. Truth GFF3 & Reference MSA Preparation (Tiers 1-5 & dev_cal)
# =============================================================================

def infer_single_indel(exon_dna: str, truth_cds: str) -> Optional[Tuple[int, int]]:
    """
    Finds an exact single +1/+2 insertion or -1/-2 deletion turning `truth_cds` into `exon_dna`.
    Returns `(oriented_offset_0b, shift)` where `shift = len(exon_dna) - len(truth_cds)`.
    """
    diff = len(exon_dna) - len(truth_cds)
    if diff not in (-2, -1, 1, 2):
        return None
    # Longest common prefix
    lim = min(len(exon_dna), len(truth_cds))
    pref = 0
    while pref < lim and exon_dna[pref] == truth_cds[pref]:
        pref += 1
    if diff > 0:
        # Insertion of `diff` bases in exon_dna at `pref`
        if exon_dna[pref + diff :] == truth_cds[pref:]:
            return (pref, diff)
    else:
        # Deletion of `-diff` bases from truth_cds at `pref`
        d = -diff
        if exon_dna[pref:] == truth_cds[pref + d :]:
            return (pref, diff)
    return None


def write_gff3_from_truth_genes(
    out_gff: Path,
    raw_map: Dict[str, str],
    truth_genes: List[dict],
    table: int = 1,
    ref_codon_msa: Optional[List[Tuple[str, str]]] = None,
    reconciled_ref_msa_out: Optional[Path] = None,
) -> None:
    """
    Generates a Score-v2-compliant `truth.gff3` from `manifest.json` `truth_genes`.
    For Tier 3 frameshifted sequences (where legacy `truth_codon_msa.fasta` stores the
    pre-deletion nucleotide), detects the exact frameshift offset, writes the exact
    GFF3 `frameshift` feature, and writes a non-fabricating `ref_codon_msa` copy with
    `'N'` at the deleted `pad_mask` slot so Score v2 verifies 100% tamper-free!
    """
    _, _, stops = get_gcode(table)
    ref_msa_map = {sid: seq for sid, seq in (ref_codon_msa or [])}
    updated_msa_rows: List[Tuple[str, str]] = []

    with open(out_gff, "w") as f:
        f.write("##gff-version 3\n")
        for gi, tg in enumerate(truth_genes, 1):
            sid = tg["seq_id"]
            strand = tg["strand"]
            exons = sorted((int(s), int(e)) for s, e in tg["exons_1based"])
            raw_seq = raw_map[sid]
            orig_len = len(raw_seq)
            gs, ge = exons[0][0], exons[-1][1]
            gid = f"gene_{gi}"
            tid = f"mrna_{gi}"

            # Extract oriented exon DNA to check terminal stop & optional frameshifts
            if strand == "+":
                exon_dna = "".join(raw_seq[s - 1 : e] for s, e in exons)
                oriented_positions = [p for s, e in exons for p in range(s, e + 1)]
            else:
                exon_dna = "".join(revcomp(raw_seq[s - 1 : e]) for s, e in reversed(exons))
                oriented_positions = [p for s, e in reversed(exons) for p in range(e, s - 1, -1)]

            has_stop = tg.get("has_stop")
            msa_seq = ref_msa_map.get(sid)
            msa_ug = msa_seq.replace("-", "") if msa_seq is not None else None

            if has_stop is None:
                if msa_ug is not None and len(exon_dna) - len(msa_ug) in (2, 3, 4, 5) and exon_dna[-3:] in stops:
                    has_stop = True
                elif msa_ug is None and len(exon_dna) >= 3 and exon_dna[-3:] in stops:
                    has_stop = True
                else:
                    has_stop = False

            exon_sense_dna = exon_dna[:-3] if has_stop and len(exon_dna) >= 3 else exon_dna
            fs_lines: List[str] = []
            out_msa_seq = msa_seq

            if msa_ug is not None and exon_sense_dna != msa_ug:
                indel = infer_single_indel(exon_sense_dna, msa_ug)
                if indel is not None:
                    off0, shift = indel
                    cidx = off0 // 3
                    if shift > 0:
                        # Skipped insertion bases at oriented positions off0..off0+shift
                        p_list = oriented_positions[off0 : off0 + shift]
                        fs_s, fs_e = min(p_list), max(p_list)
                        fs_lines.append(
                            f"{sid}\tTRUTH\tframeshift\t{fs_s}\t{fs_e}\t.\t{strand}\t.\t"
                            f"ID={tid}.fs1;Parent={tid};shift={shift};codon_index={cidx};"
                            f"real_nt=0;missing_nt=0;pad_mask=000;ambiguous_slot=false\n"
                        )
                    else:
                        # Deletion of 1 or 2 bases inside codon cidx
                        d = -shift
                        slot = off0 % 3
                        pm = 0
                        for k in range(d):
                            pm |= 1 << ((slot + k) % 3)
                        pm_str = f"{(pm >> 0) & 1}{(pm >> 1) & 1}{(pm >> 2) & 1}"
                        real_nt = 3 - d
                        # Surviving bases of codon cidx sit at oriented indices cidx*3 .. cidx*3 + real_nt
                        base_start = cidx * 3
                        p_list = oriented_positions[base_start : base_start + real_nt]
                        fs_s, fs_e = min(p_list), max(p_list)
                        fs_lines.append(
                            f"{sid}\tTRUTH\tframeshift\t{fs_s}\t{fs_e}\t.\t{strand}\t.\t"
                            f"ID={tid}.fs1;Parent={tid};shift={shift};codon_index={cidx};"
                            f"real_nt={real_nt};missing_nt={d};pad_mask={pm_str};ambiguous_slot=false\n"
                        )
                        # Replace the deleted base(s) in the temporary ref MSA with 'N' so Score v2 passes tamper gate
                        if out_msa_seq is not None:
                            chars = list(out_msa_seq)
                            pad_ug_positions = {cidx * 3 + s for s in range(3) if (pm >> s) & 1}
                            ug_k = 0
                            for col_i, ch in enumerate(chars):
                                if ch not in ("-", "."):
                                    if ug_k in pad_ug_positions:
                                        chars[col_i] = "N"
                                    ug_k += 1
                            out_msa_seq = "".join(chars)

            if out_msa_seq is not None:
                updated_msa_rows.append((sid, out_msa_seq))

            stop_str = "true" if has_stop else "false"
            f.write(f"{sid}\tTRUTH\tgene\t{gs}\t{ge}\t.\t{strand}\t.\tID={gid};Name={sid}\n")
            f.write(
                f"{sid}\tTRUTH\tmRNA\t{gs}\t{ge}\t.\t{strand}\t.\t"
                f"ID={tid};Parent={gid};stop_codon_included={stop_str}\n"
            )
            # Emit exons in transcription order
            ordered_ex = exons if strand == "+" else list(reversed(exons))
            cum = 0
            for ei, (es, ee) in enumerate(ordered_ex, 1):
                phase = (3 - (cum % 3)) % 3
                f.write(f"{sid}\tTRUTH\texon\t{es}\t{ee}\t.\t{strand}\t.\tID={tid}.exon{ei};Parent={tid}\n")
                f.write(f"{sid}\tTRUTH\tCDS\t{es}\t{ee}\t.\t{strand}\t{phase}\tID={tid}.cds{ei};Parent={tid}\n")
                cum += ee - es + 1
            for ii in range(len(exons) - 1):
                is1, ie1 = exons[ii][1] + 1, exons[ii + 1][0] - 1
                if is1 <= ie1:
                    f.write(f"{sid}\tTRUTH\tintron\t{is1}\t{ie1}\t.\t{strand}\t.\tID={tid}.intron{ii+1};Parent={tid}\n")
            for fl in fs_lines:
                f.write(fl)

    if reconciled_ref_msa_out is not None and updated_msa_rows:
        write_fasta(reconciled_ref_msa_out, updated_msa_rows)


def get_or_build_neutral_ref_codon_msa(
    cache_key: str,
    truth_aa_fa: Path,
    cds_map: Dict[str, str],
    td: Path,
    timeout_s: float = 180.0,
) -> Path:
    """Builds and caches a PRANK -protein neutral reference MSA back-translated to codons."""
    REF_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cached = REF_CACHE_DIR / f"{cache_key}.ref_codon_msa.fasta"
    if cached.exists() and cached.stat().st_size > 0:
        return cached
    prefix = td / f"prank_ref_{cache_key}"
    res = run_measured(
        ["prank", f"-d={truth_aa_fa}", f"-o={prefix}", "-protein", "-quiet"],
        timeout_s=timeout_s,
    )
    best = Path(str(prefix) + ".best.fas")
    if res["returncode"] != 0 or not best.exists():
        raise RuntimeError(f"Failed to build PRANK neutral ref for {cache_key}: {res['stderr'][:200]}")
    aa_aln = read_fasta(best)
    cod_aln = back_translate_aa(aa_aln, cds_map)
    write_fasta(cached, cod_aln)
    return cached


def prepare_family_truth(fam_entry: dict, td: Path) -> Dict[str, Any]:
    """
    Prepares standardized `(raw_fa, ref_msa, ref_gff, cds_map, has_frameshifts, is_spliced)`
    for any family across Tiers 1-5 and `dev_cal`.
    """
    tier = fam_entry["tier"]
    fam = fam_entry["family"]
    fam_dir = Path(fam_entry["fam_dir"])
    table = fam_entry.get("table", 1)
    mode = fam_entry.get("mode", "genomic")
    in_fa = fam_dir / "input.fasta"
    raw_recs = read_fasta(in_fa)
    raw_map = dict(raw_recs)
    _, _, stops = get_gcode(table)

    # Case A: Tier 5 (already has exact truth.gff3 + truth_codon_msa.fasta)
    if (fam_dir / "truth.gff3").exists() and (fam_dir / "truth_codon_msa.fasta").exists():
        ref_gff = fam_dir / "truth.gff3"
        ref_msa = fam_dir / "truth_codon_msa.fasta"
        ref_recs = read_fasta(ref_msa)
        cds_map = {sid: seq.replace("-", "") for sid, seq in ref_recs}
        has_fs = fam_entry.get("total_frameshifts", 0) > 0 or any(
            g.get("n_fs", 0) > 0 for g in fam_entry.get("truth_genes", [])
        )
        is_spliced = any(g.get("n_exons", 1) > 1 for g in fam_entry.get("truth_genes", []))
        return {
            "raw_fa": in_fa,
            "ref_msa": ref_msa,
            "ref_gff": ref_gff,
            "cds_map": cds_map,
            "has_fs": has_fs,
            "is_spliced": is_spliced,
            "n_seqs": len(raw_recs),
        }

    # Case B: Tier 1 & Tier 2 (RefSeq genomic / bacterial / mRNA)
    if tier in (1, 2):
        tcds = dict(read_fasta(fam_dir / "truth_cds.fasta"))
        cds_map = {
            sid: (seq[:-3] if len(seq) >= 3 and seq[-3:] in stops else seq)
            for sid, seq in tcds.items()
        }
        ref_msa = get_or_build_neutral_ref_codon_msa(
            f"t{tier}_{fam}", fam_dir / "truth_aa.fasta", cds_map, td
        )
        ref_gff = td / f"t{tier}_{fam}.truth.gff3"
        write_gff3_from_truth_genes(ref_gff, raw_map, fam_entry["truth_genes"], table=table)
        is_spliced = any(len(g["exons_1based"]) > 1 for g in fam_entry["truth_genes"])
        return {
            "raw_fa": in_fa,
            "ref_msa": ref_msa,
            "ref_gff": ref_gff,
            "cds_map": cds_map,
            "has_fs": False,
            "is_spliced": is_spliced,
            "n_seqs": len(raw_recs),
        }

    # Case C: Tier 3 (frameshifts + partial contigs)
    if tier == 3:
        orig_ref_msa = read_fasta(fam_dir / "truth_codon_msa.fasta")
        ref_gff = td / f"t3_{fam}.truth.gff3"
        reconciled_msa = td / f"t3_{fam}.ref_codon_msa.fasta"
        write_gff3_from_truth_genes(
            ref_gff,
            raw_map,
            fam_entry["truth_genes"],
            table=table,
            ref_codon_msa=orig_ref_msa,
            reconciled_ref_msa_out=reconciled_msa,
        )
        ref_recs = read_fasta(reconciled_msa)
        cds_map = {sid: seq.replace("-", "") for sid, seq in ref_recs}
        has_fs = any(g.get("n_fs", 0) > 0 for g in fam_entry["truth_genes"])
        return {
            "raw_fa": in_fa,
            "ref_msa": reconciled_msa,
            "ref_gff": ref_gff,
            "cds_map": cds_map,
            "has_fs": has_fs,
            "is_spliced": False,
            "n_seqs": len(raw_recs),
        }

    # Case D: Tier 4 & dev_cal (clean CDS)
    cds_map = {
        sid: (seq[:-3] if len(seq) >= 3 and seq[-3:] in stops else seq)
        for sid, seq in raw_recs
    }
    if (fam_dir / "truth_codon_msa.fasta").exists():
        ref_msa = fam_dir / "truth_codon_msa.fasta"
    else:
        ref_msa = get_or_build_neutral_ref_codon_msa(
            f"t{tier}_{fam}", fam_dir / "truth_aa.fasta", cds_map, td
        )
    ref_msa_recs = dict(read_fasta(ref_msa))
    synth_genes = []
    for sid, seq in raw_recs:
        ug_len = len(ref_msa_recs[sid].replace("-", ""))
        has_stop = len(seq) == ug_len + 3 and seq[-3:] in stops
        synth_genes.append({
            "seq_id": sid,
            "strand": "+",
            "orig_len": len(seq),
            "exons_1based": [[1, len(seq)]],
            "has_stop": has_stop,
        })
    ref_gff = td / f"t{tier}_{fam}.truth.gff3"
    write_gff3_from_truth_genes(ref_gff, raw_map, synth_genes, table=table)
    return {
        "raw_fa": in_fa,
        "ref_msa": ref_msa,
        "ref_gff": ref_gff,
        "cds_map": cds_map,
        "has_fs": False,
        "is_spliced": False,
        "n_seqs": len(raw_recs),
    }


# =============================================================================
# 4. CODEXA Score v2 Invocation (Rust Binary + Identical Python Fallback)
# =============================================================================

_RUST_SCORE_V2_SUPPORTED: Optional[bool] = None


def _check_rust_score_v2() -> bool:
    global _RUST_SCORE_V2_SUPPORTED
    if _RUST_SCORE_V2_SUPPORTED is not None:
        return _RUST_SCORE_V2_SUPPORTED
    if not CODEXA_V03_BIN.exists():
        _RUST_SCORE_V2_SUPPORTED = False
        return False
    try:
        proc = subprocess.run(
            [str(CODEXA_V03_BIN), "score", "--help"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=5,
        )
        _RUST_SCORE_V2_SUPPORTED = "--raw-input" in (proc.stdout + proc.stderr)
    except Exception:
        _RUST_SCORE_V2_SUPPORTED = False
    return _RUST_SCORE_V2_SUPPORTED


def _metric_f1(tp: int, pred_total: int, ref_total: int) -> dict:
    rec = (tp / ref_total) if ref_total > 0 else 1.0
    prec = (tp / pred_total) if pred_total > 0 else (1.0 if ref_total == 0 else 0.0)
    f1 = (2.0 * prec * rec / (prec + rec)) if (prec + rec) > 0.0 else 0.0
    return {
        "precision": prec,
        "recall": rec,
        "f1": f1,
        "tp": tp,
        "pred_total": pred_total,
        "ref_total": ref_total,
    }


def _parse_gff3_full(path: Path) -> Dict[str, dict]:
    genes: Dict[str, dict] = {}
    for line in path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 9:
            continue
        sid, _, ftype, s1, e1, _, strand, _, attrs = parts[:9]
        g = genes.setdefault(
            sid, {"strand": strand, "exons": [], "introns": [], "frameshifts": [], "stop_incl": None}
        )
        kv = {}
        for item in attrs.split(";"):
            if "=" in item:
                k, v = item.split("=", 1)
                kv[k.strip()] = v.strip()
        if ftype == "gene":
            g["strand"] = strand
        elif ftype == "mRNA":
            g["strand"] = strand
            if "stop_codon_included" in kv:
                g["stop_incl"] = kv["stop_codon_included"] == "true"
        elif ftype == "CDS":
            g["strand"] = strand
            g["exons"].append((int(s1), int(e1)))
        elif ftype == "intron":
            g["introns"].append((int(s1), int(e1)))
        elif ftype == "frameshift":
            sh = int(kv.get("shift", "0"))
            cidx = int(kv.get("codon_index", "0"))
            pm_s = kv.get("pad_mask", "")
            if len(pm_s) == 3:
                pm = ((pm_s[0] == "1") << 0) | ((pm_s[1] == "1") << 1) | ((pm_s[2] == "1") << 2)
            else:
                pm = 0b100 if sh == -1 else (0b110 if sh == -2 else 0)
            g["frameshifts"].append({
                "start_1b": int(s1),
                "end_1b": int(e1),
                "shift": sh,
                "codon_index": cidx,
                "pad_mask": pm,
            })
    for g in genes.values():
        g["exons"].sort()
        g["introns"].sort()
        if not g["introns"] and len(g["exons"]) >= 2:
            for a, b in zip(g["exons"], g["exons"][1:]):
                if b[0] > a[1] + 1:
                    g["introns"].append((a[1] + 1, b[0] - 1))
    return genes


def _frame_pres(aln: Sequence[Tuple[str, str]]) -> float:
    total = mod3 = 0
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


def _max_bipartite_matching(n_left: int, n_right: int, adj: List[List[int]]) -> int:
    match_r = [-1] * n_right

    def dfs(u: int, vis: List[bool]) -> bool:
        for v in adj[u]:
            if vis[v]:
                continue
            vis[v] = True
            if match_r[v] == -1 or dfs(match_r[v], vis):
                match_r[v] = u
                return True
        return False

    matched = 0
    for u in range(n_left):
        vis = [False] * n_right
        if dfs(u, vis):
            matched += 1
    return matched


def score_v2_python_fallback(
    raw_fa: Path,
    ref_msa_fa: Path,
    ref_gff_path: Optional[Path],
    pred_msa_fa: Path,
    pred_gff_path: Optional[Path],
    fs_tol_codons: int = 2,
) -> Tuple[Optional[dict], Optional[str]]:
    """Exact Python mirror of `src/metrics.rs::score_v2` (used only if Rust CLI lacks v2 flags)."""
    raw_map = dict(read_fasta(raw_fa))
    cohort_ids = sorted(raw_map.keys())
    n_seqs = len(cohort_ids)
    ref_rows = dict(read_fasta(ref_msa_fa))
    pred_raw_recs = read_fasta(pred_msa_fa)

    pred_rows: Dict[str, Tuple[str, bool]] = {}
    for pid, seq in pred_raw_recs:
        if pid in raw_map:
            norm_id, mafft_rc = pid, False
        elif pid.startswith("_R_") and pid[3:] in raw_map:
            norm_id, mafft_rc = pid[3:], True
        else:
            return None, f"TAMPER: unknown sequence ID '{pid}' in pred_msa"
        if norm_id in pred_rows:
            return None, f"TAMPER: duplicate sequence ID '{norm_id}' in pred_msa"
        pred_rows[norm_id] = (seq, mafft_rc)

    ref_gff_map = _parse_gff3_full(ref_gff_path) if ref_gff_path and ref_gff_path.exists() else {}
    pred_gff_map = _parse_gff3_full(pred_gff_path) if pred_gff_path and pred_gff_path.exists() else {}

    known_stops = {"TAA", "TAG", "TGA", "AGA", "AGG"}
    stop_reconciled = False
    pad_slots_excluded = 0

    def project_seq(sid: str, row: Optional[str], gff: Optional[dict], mafft_rc: bool, is_pred: bool, ncols: int):
        nonlocal stop_reconciled, pad_slots_excluded
        if row is None:
            return {
                "cols": [("G", 0)] * ncols,
                "strand": None,
                "exons": [],
                "introns": [],
                "frameshifts": [],
                "last_real": None,
            }
        raw_seq = raw_map[sid]
        raw_len = len(raw_seq)
        ug = "".join(ch for ch in row if ch not in ("-", "."))
        if gff is not None:
            exons = sorted(gff["exons"])
            st = gff["strand"]
            skipped = set()
            del_by_codon: Dict[int, int] = {}
            for fr in gff["frameshifts"]:
                if fr["shift"] > 0:
                    skipped.update(range(fr["start_1b"], fr["end_1b"] + 1))
                elif fr["shift"] < 0:
                    del_by_codon[fr["codon_index"]] = fr["pad_mask"]
            real_stream = []
            if st == "+":
                for s1, e1 in exons:
                    for p in range(s1, e1 + 1):
                        if p not in skipped:
                            real_stream.append((p, raw_seq[p - 1]))
            else:
                for s1, e1 in reversed(exons):
                    for p in range(e1, s1 - 1, -1):
                        if p not in skipped:
                            real_stream.append((-p, revcomp(raw_seq[p - 1])))
            expected = []
            ridx = cidx = 0
            while ridx < len(real_stream):
                if cidx in del_by_codon:
                    pm = del_by_codon[cidx]
                    for s in range(3):
                        if (pm >> s) & 1:
                            expected.append(("P", 0, "N"))
                        else:
                            coord, base = real_stream[ridx]
                            ridx += 1
                            expected.append(("R", coord, base))
                else:
                    for _ in range(3):
                        if ridx < len(real_stream):
                            coord, base = real_stream[ridx]
                            ridx += 1
                            expected.append(("R", coord, base))
                cidx += 1
            if len(expected) == len(ug) + 3 and len(expected) >= 3:
                if all(x[0] == "R" for x in expected[-3:]):
                    trip = "".join(x[2] for x in expected[-3:])
                    if gff["stop_incl"] is True or (gff["stop_incl"] is None and trip in known_stops):
                        expected = expected[:-3]
                        stop_reconciled = True
            if len(expected) != len(ug):
                raise ValueError(f"TAMPER: length mismatch for {sid} ({len(ug)} vs {len(expected)})")
            cols = []
            ui = 0
            last_real = None
            for ch in row:
                if ch in ("-", "."):
                    cols.append(("G", 0))
                    continue
                kind, coord, exp_b = expected[ui]
                if kind == "P":
                    if ch not in ("N", "!"):
                        raise ValueError(f"TAMPER: fabricated base '{ch}' at pad slot for {sid}")
                    if is_pred:
                        pad_slots_excluded += 1
                    cols.append(("P", 0))
                else:
                    if ch != exp_b:
                        raise ValueError(f"TAMPER: base mismatch for {sid} at {abs(coord)}: {ch} != {exp_b}")
                    last_real = coord
                    cols.append(("R", coord))
                ui += 1
            return {
                "cols": cols,
                "strand": st if exons else None,
                "exons": exons,
                "introns": gff["introns"],
                "frameshifts": gff["frameshifts"],
                "last_real": last_real,
            }
        # Without GFF
        real_ug = "".join(ch for ch in ug if ch != "!")
        raw_rc = revcomp(raw_seq)
        if mafft_rc:
            off = raw_rc.find(real_ug)
            if off < 0:
                raise ValueError(f"TAMPER: _R_{sid} does not match revcomp raw_input")
            st = "-"
        else:
            off = raw_seq.find(real_ug)
            if off < 0:
                raise ValueError(f"TAMPER: {sid} does not match raw_input on '+' strand")
            st = "+"
        cols = []
        k = 0
        last_real = None
        for ch in row:
            if ch in ("-", "."):
                cols.append(("G", 0))
            elif ch == "!":
                if is_pred:
                    pad_slots_excluded += 1
                cols.append(("P", 0))
            else:
                coord = (off + k + 1) if st == "+" else -(raw_len - (off + k))
                last_real = coord
                cols.append(("R", coord))
                k += 1
        ex = (off + 1, off + len(real_ug)) if st == "+" else (raw_len - (off + len(real_ug)) + 1, raw_len - off)
        return {
            "cols": cols,
            "strand": st,
            "exons": [ex],
            "introns": [],
            "frameshifts": [],
            "last_real": last_real,
        }

    ref_ncols = len(next(iter(ref_rows.values())))
    pred_ncols = len(next(iter(pred_rows.values()))[0])
    try:
        ref_proj = [
            project_seq(sid, ref_rows.get(sid), ref_gff_map.get(sid), False, False, ref_ncols)
            for sid in cohort_ids
        ]
        pred_proj = []
        for sid in cohort_ids:
            pr = pred_rows.get(sid)
            pred_proj.append(
                project_seq(
                    sid,
                    pr[0] if pr else None,
                    pred_gff_map.get(sid),
                    pr[1] if pr else False,
                    True,
                    pred_ncols,
                )
            )
    except ValueError as exc:
        return None, str(exc)

    # Nucleotide SP, Hom-SP, TC-Full, TC(>=2), Conditional, Discovery NT, In-Frame Codon
    ref_c2col: List[Dict[int, int]] = [{} for _ in range(n_seqs)]
    ref_frame: List[Dict[int, int]] = [{} for _ in range(n_seqs)]
    ref_occ: List[int] = [0] * ref_ncols
    ref_cfull: Set[Tuple] = set()
    ref_cge2: Set[Tuple] = set()
    ref_nt_pairs = ref_hom_tot = ref_real_tot = 0
    for rc in range(ref_ncols):
        cv = []
        mask = 0
        for sidx in range(n_seqs):
            kind, coord = ref_proj[sidx]["cols"][rc]
            if kind == "R":
                ref_c2col[sidx][coord] = rc
                ref_frame[sidx][coord] = rc % 3
                mask |= 1 << sidx
                cv.append((sidx, coord))
                ref_real_tot += 1
        ref_occ[rc] = mask
        k = len(cv)
        if k > 0:
            p_c = k * (k - 1) // 2
            ref_nt_pairs += p_c
            ref_hom_tot += p_c + k * (n_seqs - k)
            tcv = tuple(cv)
            ref_cfull.add(tcv)
            if k >= 2:
                ref_cge2.add(tcv)

    pred_cfull: Set[Tuple] = set()
    pred_cge2: Set[Tuple] = set()
    pred_nt_pairs = pred_nt_pairs_cond = tp_nt_pairs = 0
    pred_hom_tot = tp_hom_gaps = pred_real_tot = tp_disc = tp_inframe = 0
    for pc in range(pred_ncols):
        cv = []
        pmask = 0
        rc_cnt: Dict[int, int] = defaultdict(int)
        k_cond = 0
        pf = pc % 3
        for sidx in range(n_seqs):
            kind, coord = pred_proj[sidx]["cols"][pc]
            if kind == "R":
                pmask |= 1 << sidx
                cv.append((sidx, coord))
                pred_real_tot += 1
                rc = ref_c2col[sidx].get(coord)
                if rc is not None:
                    tp_disc += 1
                    k_cond += 1
                    rc_cnt[rc] += 1
                    if ref_frame[sidx].get(coord) == pf:
                        tp_inframe += 1
        k = len(cv)
        if k > 0:
            p_c = k * (k - 1) // 2
            pred_nt_pairs += p_c
            pred_hom_tot += p_c + k * (n_seqs - k)
            if k_cond >= 2:
                pred_nt_pairs_cond += k_cond * (k_cond - 1) // 2
            for rc, m in rc_cnt.items():
                if m >= 2:
                    tp_nt_pairs += m * (m - 1) // 2
                union_pop = (ref_occ[rc] | pmask).bit_count()
                tp_hom_gaps += m * (n_seqs - union_pop)
            tcv = tuple(cv)
            pred_cfull.add(tcv)
            if k >= 2:
                pred_cge2.add(tcv)

    # Codon SP
    def codon_cell(cols, start, ncols):
        coords = []
        any_real = False
        gmask = 0
        for s in range(3):
            if start + s < ncols:
                kind, c = cols[start + s]
            else:
                kind, c = "G", 0
            if kind == "R":
                coords.append(c)
                any_real = True
            elif kind == "P":
                coords.append(None)
            else:
                coords.append(None)
                gmask |= 1 << s
        if not any_real:
            return None
        return ("T", tuple(coords)) if gmask == 0 else ("B", tuple(coords), gmask)

    ref_cod_map: List[Dict[Any, int]] = [{} for _ in range(n_seqs)]
    ref_cod_pairs = 0
    for rck in range((ref_ncols + 2) // 3):
        k = 0
        for sidx in range(n_seqs):
            cell = codon_cell(ref_proj[sidx]["cols"], rck * 3, ref_ncols)
            if cell is not None:
                ref_cod_map[sidx][cell] = rck
                k += 1
        if k >= 2:
            ref_cod_pairs += k * (k - 1) // 2

    pred_cod_pairs = pred_cod_pairs_cond = tp_cod_pairs = 0
    for pck in range((pred_ncols + 2) // 3):
        k = k_cond = 0
        rck_cnt: Dict[int, int] = defaultdict(int)
        for sidx in range(n_seqs):
            cell = codon_cell(pred_proj[sidx]["cols"], pck * 3, pred_ncols)
            if cell is not None:
                k += 1
                rck = ref_cod_map[sidx].get(cell)
                if rck is not None:
                    k_cond += 1
                    rck_cnt[rck] += 1
        if k >= 2:
            pred_cod_pairs += k * (k - 1) // 2
        if k_cond >= 2:
            pred_cod_pairs_cond += k_cond * (k_cond - 1) // 2
        for m in rck_cnt.values():
            if m >= 2:
                tp_cod_pairs += m * (m - 1) // 2

    # Discovery & Frameshift metrics
    ref_ex_tot = pred_ex_tot = tp_ex_strict = tp_ex_tol = 0
    ref_int_set: Set[Tuple] = set()
    pred_int_set: Set[Tuple] = set()
    n_ref_g = strand_ok = start_ok = stop_ok = gene_ok = 0
    ref_fs_cnt = pred_fs_cnt = tp_fs_d0 = tp_fs_d2 = pos_fs_d2 = 0
    tol_bp = fs_tol_codons * 3

    for sidx in range(n_seqs):
        rp, pp = ref_proj[sidx], pred_proj[sidx]
        ref_ex_tot += len(rp["exons"])
        pred_ex_tot += len(pp["exons"])
        if rp["strand"]:
            for a, b in rp["introns"]:
                ref_int_set.add((sidx, rp["strand"], a, b))
        if pp["strand"]:
            for a, b in pp["introns"]:
                pred_int_set.add((sidx, pp["strand"], a, b))
        ref_fs_cnt += len(rp["frameshifts"])
        pred_fs_cnt += len(pp["frameshifts"])
        if rp["exons"] and rp["strand"]:
            n_ref_g += 1
            if pp["exons"] and pp["strand"] == rp["strand"]:
                st = rp["strand"]
                strand_ok += 1
                r5 = rp["exons"][0][0] if st == "+" else rp["exons"][-1][1]
                p5 = pp["exons"][0][0] if st == "+" else pp["exons"][-1][1]
                if r5 == p5:
                    start_ok += 1
                if rp["last_real"] is not None and rp["last_real"] == pp["last_real"]:
                    stop_ok += 1
                rset, pset = set(rp["exons"]), set(pp["exons"])
                tp_ex_strict += len(rset & pset)
                used = [False] * len(pp["exons"])
                hits = 0
                for rs, re_ in rp["exons"]:
                    for pi, (ps, pe) in enumerate(pp["exons"]):
                        if not used[pi] and rs == ps and re_ == pe:
                            used[pi] = True
                            hits += 1
                            break
                rt_idx = len(rp["exons"]) - 1 if st == "+" else 0
                pt_idx = len(pp["exons"]) - 1 if st == "+" else 0
                if not used[pt_idx] and rp["exons"][rt_idx] not in pset:
                    rs, re_ = rp["exons"][rt_idx]
                    ps, pe = pp["exons"][pt_idx]
                    ok_tol = (rs == ps and abs(re_ - pe) == 3) if st == "+" else (re_ == pe and abs(rs - ps) == 3)
                    if ok_tol:
                        used[pt_idx] = True
                        hits += 1
                tp_ex_tol += hits
                if len(rp["exons"]) == len(pp["exons"]) and hits == len(rp["exons"]):
                    gene_ok += 1
                # Frameshift matching
                rfs, pfs = rp["frameshifts"], pp["frameshifts"]
                if rfs and pfs:
                    adj0 = [[] for _ in rfs]
                    adj2 = [[] for _ in rfs]
                    adjp = [[] for _ in rfs]
                    for u, r in enumerate(rfs):
                        for v, p in enumerate(pfs):
                            d = abs(r["start_1b"] - p["start_1b"])
                            if d <= tol_bp:
                                adjp[u].append(v)
                                if r["shift"] == p["shift"]:
                                    adj2[u].append(v)
                                    if d == 0:
                                        adj0[u].append(v)
                    tp_fs_d0 += _max_bipartite_matching(len(rfs), len(pfs), adj0)
                    tp_fs_d2 += _max_bipartite_matching(len(rfs), len(pfs), adj2)
                    pos_fs_d2 += _max_bipartite_matching(len(rfs), len(pfs), adjp)

    tc_full_m = _metric_f1(len(ref_cfull & pred_cfull), len(pred_cfull), len(ref_cfull))
    tc_ge2_m = _metric_f1(len(ref_cge2 & pred_cge2), len(pred_cge2), len(ref_cge2))
    fr_pres = _frame_pres(pred_raw_recs)

    tp_intr = len(ref_int_set & pred_int_set)
    ref_intr_cnt = len(ref_int_set)
    pred_intr_cnt = len(pred_int_set)
    fp_intr_cnt = max(0, pred_intr_cnt - tp_intr)
    splice_junc = _metric_f1(tp_intr, pred_intr_cnt, ref_intr_cnt) if ref_intr_cnt > 0 else None

    fp_fs_cnt = max(0, pred_fs_cnt - tp_fs_d2)
    fs_d0 = _metric_f1(tp_fs_d0, pred_fs_cnt, ref_fs_cnt) if ref_fs_cnt > 0 else None
    fs_d2 = _metric_f1(tp_fs_d2, pred_fs_cnt, ref_fs_cnt) if ref_fs_cnt > 0 else None
    fs_cls = (
        None
        if ref_fs_cnt == 0
        else (min(1.0, tp_fs_d2 / pos_fs_d2) if pos_fs_d2 > 0 else 0.0)
    )

    return {
        "schema_version": "codexa-score-v2.1",
        "n_seqs": n_seqs,
        "e2e_nt_sp": _metric_f1(tp_nt_pairs, pred_nt_pairs, ref_nt_pairs) if n_seqs >= 2 else None,
        "e2e_hom_sp": _metric_f1(tp_nt_pairs + tp_hom_gaps, pred_hom_tot, ref_hom_tot) if n_seqs >= 2 else None,
        "e2e_codon_sp": _metric_f1(tp_cod_pairs, pred_cod_pairs, ref_cod_pairs) if n_seqs >= 2 else None,
        "e2e_tc_full": (tc_full_m["recall"] if ref_cfull else (1.0 if not pred_cfull else 0.0)) if n_seqs >= 2 else None,
        "e2e_tc_full_f1": tc_full_m["f1"] if n_seqs >= 2 else None,
        "e2e_tc_ge2": (tc_ge2_m["recall"] if ref_cge2 else (1.0 if not pred_cge2 else 0.0)) if n_seqs >= 2 else None,
        "e2e_tc_ge2_f1": tc_ge2_m["f1"] if n_seqs >= 2 else None,
        "e2e_frame_pres": fr_pres,
        "cond_true_cds_nt_sp": _metric_f1(tp_nt_pairs, pred_nt_pairs_cond, ref_nt_pairs) if n_seqs >= 2 else None,
        "cond_true_cds_codon_sp": _metric_f1(tp_cod_pairs, pred_cod_pairs_cond, ref_cod_pairs) if n_seqs >= 2 else None,
        "disc_nt": _metric_f1(tp_disc, pred_real_tot, ref_real_tot),
        "exon_strict": _metric_f1(tp_ex_strict, pred_ex_tot, ref_ex_tot),
        "exon_stop_tol": _metric_f1(tp_ex_tol, pred_ex_tot, ref_ex_tot),
        "splice_junction": splice_junc,
        "ref_intron_count": ref_intr_cnt,
        "pred_intron_count": pred_intr_cnt,
        "fp_intron_count": fp_intr_cnt,
        "start_exact_acc": (start_ok / n_ref_g) if n_ref_g else 1.0,
        "stop_exact_acc": (stop_ok / n_ref_g) if n_ref_g else 1.0,
        "strand_acc": (strand_ok / n_ref_g) if n_ref_g else 1.0,
        "gene_exact_acc": (gene_ok / n_ref_g) if n_ref_g else 1.0,
        "in_frame_codon": _metric_f1(tp_inframe, pred_real_tot, ref_real_tot),
        "fs_pos_f1_d0": fs_d0,
        "fs_pos_f1_d2": fs_d2,
        "fs_class_acc": fs_cls,
        "ref_fs_count": ref_fs_cnt,
        "pred_fs_count": pred_fs_cnt,
        "fp_fs_count": fp_fs_cnt,
        "sanity_checks": {
            "tamper_passed": True,
            "format_frame_invariant": abs(fr_pres - 1.0) < 1e-12,
            "stop_codon_reconciled": stop_reconciled,
            "pad_slots_excluded": pad_slots_excluded,
            "unoriented_flipped_seqs": 0,
            "notes": ["scored_via_python_v2_fallback"],
        },
    }, None


def score_prediction_v2(
    raw_fa: Path,
    ref_msa: Path,
    ref_gff: Optional[Path],
    pred_msa: Path,
    pred_gff: Optional[Path],
    fs_tol_codons: int = 2,
) -> Tuple[Optional[dict], Optional[str], bool]:
    """
    Runs `target/release/codexa score` v2.1 (falling back to identical Python v2.1 scorer
    only if binary does not yet expose `--raw-input`).
    Returns `(report_dict, error_msg, is_tamper_error)`.
    """
    if _check_rust_score_v2():
        cmd = [
            str(CODEXA_V03_BIN),
            "score",
            "--raw-input",
            str(raw_fa),
            "--ref-msa",
            str(ref_msa),
            "--pred-msa",
            str(pred_msa),
            "--stop-policy",
            "reconcile",
            "--fs-tol-codons",
            str(fs_tol_codons),
        ]
        if ref_gff is not None and ref_gff.exists():
            cmd.extend(["--ref-gff", str(ref_gff)])
        if pred_gff is not None and pred_gff.exists():
            cmd.extend(["--pred-gff", str(pred_gff)])
        res = run_measured(cmd, timeout_s=60.0, capture_stdout=True)
        if res["returncode"] == 2:
            return None, (res["stderr"].strip() or "Tamper check failed (exit code 2)"), True
        if res["returncode"] != 0:
            return None, f"codexa score exit {res['returncode']}: {res['stderr'].strip()[:300]}", False
        try:
            return json.loads(res["stdout"]), None, False
        except json.JSONDecodeError as exc:
            return None, f"Invalid JSON from codexa score: {exc}", False

    rep, err = score_v2_python_fallback(raw_fa, ref_msa, ref_gff, pred_msa, pred_gff, fs_tol_codons)
    if err is not None:
        return None, err, err.startswith("TAMPER:")
    return rep, None, False


# =============================================================================
# 5. Fair RBH Ortholog ORF Selector (for Prodigal & EMBOSS getorf)
# =============================================================================

def select_rbh_ortholog_orfs(
    candidates_by_seq: Dict[str, List[dict]],
    td: Path,
    threads: int = 4,
    timeout_s: float = 60.0,
) -> Tuple[Dict[str, dict], float, float, int]:
    """
    Given candidate ORFs per sequence `[{id, start_1b, end_1b, strand, dna, aa, has_stop}, ...]`,
    selects one orthologous ORF per sequence via Reciprocal-Best-Hit (MMseqs2 when available
    for 2 <= N <= 60, else fast deterministic 4-mer AA Jaccard RBH) maximizing cohort coverage.
    Returns `(selected_by_seq, extra_wall_ms, extra_cpu_ms, peak_rss_kb)`.
    """
    seq_ids = sorted(candidates_by_seq.keys())
    if len(seq_ids) <= 1:
        sel = {}
        for sid in seq_ids:
            cands = candidates_by_seq[sid]
            if cands:
                sel[sid] = max(cands, key=lambda c: len(c["aa"]))
        return sel, 0.0, 0.0, 0

    # Assign unique candidate IDs: "seqidx|orfidx"
    orf_lookup: Dict[str, Tuple[str, dict]] = {}
    all_aa_recs: List[Tuple[str, str]] = []
    for si, sid in enumerate(seq_ids):
        for oi, cand in enumerate(candidates_by_seq[sid]):
            cid = f"s{si}_o{oi}"
            orf_lookup[cid] = (sid, cand)
            all_aa_recs.append((cid, cand["aa"]))

    # Map best score from candidate A (in seq_a) -> best candidate B in each other seq_b
    best_hit: Dict[Tuple[str, str], Tuple[float, str]] = {}
    wall_ms = cpu_ms = 0.0
    rss_kb = 0

    use_mmseqs = shutil.which("mmseqs") is not None and len(seq_ids) <= 60 and len(all_aa_recs) <= 1500
    if use_mmseqs and len(all_aa_recs) >= 2:
        q_fa = td / "rbh_orfs.faa"
        out_m8 = td / "rbh_hits.m8"
        mm_tmp = td / "rbh_mm_tmp"
        mm_tmp.mkdir(parents=True, exist_ok=True)
        write_fasta(q_fa, all_aa_recs)
        res = run_measured(
            [
                "mmseqs",
                "easy-search",
                str(q_fa),
                str(q_fa),
                str(out_m8),
                str(mm_tmp),
                "--threads",
                str(threads),
                "-e",
                "1e-2",
                "--max-seqs",
                "200",
                "--format-output",
                "query,target,bits",
                "-v",
                "0",
            ],
            timeout_s=timeout_s,
        )
        wall_ms += res["wall_ms"]
        cpu_ms += res["cpu_ms"]
        rss_kb = max(rss_kb, res["peak_rss_kb"])
        if res["returncode"] == 0 and out_m8.exists():
            for ln in out_m8.read_text().splitlines():
                ps = ln.split("\t")
                if len(ps) < 3:
                    continue
                q_id, t_id, bits_s = ps[0], ps[1], ps[2]
                if q_id not in orf_lookup or t_id not in orf_lookup:
                    continue
                sq, st = orf_lookup[q_id][0], orf_lookup[t_id][0]
                if sq == st:
                    continue
                sc = float(bits_s)
                prev = best_hit.get((q_id, st))
                if prev is None or sc > prev[0]:
                    best_hit[(q_id, st)] = (sc, t_id)

    # Deterministic 4-mer AA fallback when mmseqs wasn't used or found no hits
    if not best_hit:
        kmer_index: Dict[str, List[str]] = defaultdict(list)
        kmer_sets: Dict[str, Set[str]] = {}
        for cid, aa in all_aa_recs:
            ks = {aa[i : i + 4] for i in range(max(0, len(aa) - 3))}
            kmer_sets[cid] = ks
            for km in ks:
                kmer_index[km].append(cid)
        for cid, ks in kmer_sets.items():
            if not ks:
                continue
            sq = orf_lookup[cid][0]
            shared: Dict[str, int] = defaultdict(int)
            for km in ks:
                for other in kmer_index[km]:
                    if orf_lookup[other][0] != sq:
                        shared[other] += 1
            for other, cnt in shared.items():
                st = orf_lookup[other][0]
                denom = len(ks) + len(kmer_sets[other]) - cnt
                jacc = cnt / max(1, denom)
                score = cnt + 10.0 * jacc
                prev = best_hit.get((cid, st))
                if prev is None or score > prev[0]:
                    best_hit[(cid, st)] = (score, other)

    # Build Reciprocal-Best-Hit graph and find connected component maximizing cohort coverage
    adj: Dict[str, List[Tuple[str, float]]] = defaultdict(list)
    for (q_id, st), (sc_qt, t_id) in best_hit.items():
        sq = orf_lookup[q_id][0]
        rev = best_hit.get((t_id, sq))
        if rev is not None and rev[1] == q_id:
            w = 0.5 * (sc_qt + rev[0])
            adj[q_id].append((t_id, w))

    visited: Set[str] = set()
    best_cluster_key = (-1, -1.0, -1)
    best_cluster_map: Dict[str, str] = {}

    for start_cid in sorted(orf_lookup.keys()):
        if start_cid in visited:
            continue
        comp = []
        queue = [start_cid]
        visited.add(start_cid)
        edge_scores = []
        while queue:
            u = queue.pop()
            comp.append(u)
            for v, w in adj.get(u, []):
                edge_scores.append(w)
                if v not in visited:
                    visited.add(v)
                    queue.append(v)
        # Keep highest-degree/longest candidate per sequence inside this RBH component
        by_seq: Dict[str, str] = {}
        for cid in comp:
            sid, cand = orf_lookup[cid]
            deg = len(adj.get(cid, []))
            if sid not in by_seq:
                by_seq[sid] = cid
            else:
                prev_cid = by_seq[sid]
                prev_deg = len(adj.get(prev_cid, []))
                if (deg, len(cand["aa"])) > (prev_deg, len(orf_lookup[prev_cid][1]["aa"])):
                    by_seq[sid] = cid
        mean_w = (sum(edge_scores) / len(edge_scores)) if edge_scores else 0.0
        tot_len = sum(len(orf_lookup[c][1]["aa"]) for c in by_seq.values())
        key = (len(by_seq), mean_w, tot_len)
        if key > best_cluster_key:
            best_cluster_key = key
            best_cluster_map = by_seq

    selected: Dict[str, dict] = {}
    for sid, cid in best_cluster_map.items():
        selected[sid] = orf_lookup[cid][1]

    # Fill any uncovered sequences with best one-way hit into selected cluster, else longest ORF
    chosen_cids = set(best_cluster_map.values())
    for sid in seq_ids:
        if sid in selected:
            continue
        cands = candidates_by_seq[sid]
        if not cands:
            continue
        best_c = None
        best_s = -1.0
        for oi, cand in enumerate(cands):
            cid = f"s{seq_ids.index(sid)}_o{oi}"
            sc_sum = 0.0
            for ch_sid, ch_cid in best_cluster_map.items():
                h = best_hit.get((cid, ch_sid))
                if h is not None and h[1] == ch_cid:
                    sc_sum += h[0]
            if sc_sum > best_s:
                best_s = sc_sum
                best_c = cand
        selected[sid] = best_c if (best_c is not None and best_s > 0) else max(cands, key=lambda c: len(c["aa"]))

    return selected, wall_ms, cpu_ms, rss_kb


# =============================================================================
# 6. Tool Runners (All 13 Tools + Custom CODEXA Flag Runner for Ablations/Tau)
# =============================================================================

def _make_tool_result(
    status: str,
    oracle_cds: bool = False,
    threads_used: int = 1,
    wall_ms: float = 0.0,
    cpu_ms: float = 0.0,
    peak_rss_kb: int = 0,
    error: Optional[str] = None,
    score: Optional[dict] = None,
) -> dict:
    return {
        "status": status,
        "oracle_cds": oracle_cds,
        "threads_used": threads_used,
        "wall_ms": round(wall_ms, 2),
        "cpu_ms": round(cpu_ms, 2),
        "peak_rss_kb": int(peak_rss_kb),
        "error": error,
        "score": score,
    }


def run_codexa_variant(
    bin_path: Path,
    extra_flags: List[str],
    fam_info: dict,
    truth: dict,
    td: Path,
    threads: int,
    timeout_s: float,
    tag: str,
) -> dict:
    if not bin_path.exists():
        return _make_tool_result("skipped_mode", threads_used=threads, error=f"binary_missing:{bin_path}")
    in_fa = truth["raw_fa"]
    out_cod = td / f"{tag}.cod.fa"
    out_aa = td / f"{tag}.aa.fa"
    out_gff = td / f"{tag}.gff3"
    table = fam_info.get("table", 1)
    cmd = [
        str(bin_path),
        "align",
        "-i",
        str(in_fa),
        "--out-codon",
        str(out_cod),
        "--out-aa",
        str(out_aa),
        "--out-gff",
        str(out_gff),
        "-t",
        str(table),
        "-j",
        str(threads),
        "--quiet",
    ] + extra_flags
    res = run_measured(cmd, timeout_s=timeout_s)
    if res["timed_out"]:
        return _make_tool_result(
            "timeout", threads_used=threads, wall_ms=res["wall_ms"], cpu_ms=res["cpu_ms"],
            peak_rss_kb=res["peak_rss_kb"], error="timeout",
        )
    if res["returncode"] != 0 or not out_cod.exists() or out_cod.stat().st_size == 0:
        return _make_tool_result(
            "error", threads_used=threads, wall_ms=res["wall_ms"], cpu_ms=res["cpu_ms"],
            peak_rss_kb=res["peak_rss_kb"], error=f"exit_{res['returncode']}:{res['stderr'].strip()[:240]}",
        )
    sc, err, is_tamper = score_prediction_v2(
        truth["raw_fa"], truth["ref_msa"], truth["ref_gff"], out_cod, out_gff if out_gff.exists() else None
    )
    if err is not None:
        return _make_tool_result(
            "tamper_error" if is_tamper else "error",
            threads_used=threads, wall_ms=res["wall_ms"], cpu_ms=res["cpu_ms"],
            peak_rss_kb=res["peak_rss_kb"], error=err,
        )
    return _make_tool_result(
        "ok", threads_used=threads, wall_ms=res["wall_ms"], cpu_ms=res["cpu_ms"],
        peak_rss_kb=res["peak_rss_kb"], score=sc,
    )


def run_raw_aligner(
    tool: str,
    fam_info: dict,
    truth: dict,
    td: Path,
    threads: int,
    timeout_s: float,
    cpu_parity_1t_timeout: float,
) -> dict:
    in_fa = truth["raw_fa"]
    out_fa = td / f"{tool}.out.fa"
    mode = fam_info.get("mode", "genomic")
    table = fam_info.get("table", 1)

    if tool == "mafft_auto_adj":
        if shutil.which("mafft") is None:
            return _make_tool_result("skipped_mode", threads_used=threads, error="mafft_not_installed")
        t_used, to = threads, timeout_s
        cmd = ["mafft", "--auto", "--adjustdirection", "--thread", str(threads), "--quiet", str(in_fa)]
        res = run_measured(cmd, timeout_s=to, capture_stdout=True)
        if not res["timed_out"] and res["returncode"] == 0:
            out_fa.write_text(res["stdout"])
    elif tool == "mafft_linsi_adj":
        if shutil.which("mafft") is None:
            return _make_tool_result("skipped_mode", threads_used=threads, error="mafft_not_installed")
        t_used, to = threads, timeout_s
        cmd = [
            "mafft", "--localpair", "--maxiterate", "1000", "--adjustdirection",
            "--thread", str(threads), "--quiet", str(in_fa),
        ]
        res = run_measured(cmd, timeout_s=to, capture_stdout=True)
        if not res["timed_out"] and res["returncode"] == 0:
            out_fa.write_text(res["stdout"])
    elif tool == "muscle5_raw":
        if shutil.which("muscle") is None:
            return _make_tool_result("skipped_mode", threads_used=threads, error="muscle_not_installed")
        if truth["n_seqs"] < 2:
            return _make_tool_result("skipped_mode", threads_used=threads, error="requires_n_ge_2")
        t_used, to = threads, timeout_s
        cmd = ["muscle", "-align", str(in_fa), "-output", str(out_fa), "-threads", str(threads)]
        res = run_measured(cmd, timeout_s=to)
    elif tool == "fsa":
        if shutil.which("fsa") is None:
            return _make_tool_result("skipped_mode", threads_used=1, error="fsa_not_installed")
        if truth["n_seqs"] < 2:
            return _make_tool_result("skipped_mode", threads_used=1, error="requires_n_ge_2")
        t_used, to = 1, cpu_parity_1t_timeout
        cmd = ["fsa", "--nucprot", str(in_fa)] if (mode == "clean_cds" and table == 1) else ["fsa", str(in_fa)]
        res = run_measured(cmd, timeout_s=to, capture_stdout=True)
        if not res["timed_out"] and res["returncode"] == 0:
            out_fa.write_text(res["stdout"])
    elif tool == "prank_codon":
        if shutil.which("prank") is None:
            return _make_tool_result("skipped_mode", threads_used=1, error="prank_not_installed")
        if truth["n_seqs"] < 2:
            return _make_tool_result("skipped_mode", threads_used=1, error="requires_n_ge_2")
        if mode != "clean_cds":
            return _make_tool_result("skipped_mode", threads_used=1, error="requires_clean_cds_input")
        t_used, to = 1, cpu_parity_1t_timeout
        prefix = td / "prank_cod_out"
        cmd = ["prank", f"-d={in_fa}", f"-o={prefix}", "-codon", "-quiet"]
        res = run_measured(cmd, timeout_s=to)
        best = Path(str(prefix) + ".best.fas")
        if not res["timed_out"] and res["returncode"] == 0 and best.exists():
            shutil.copyfile(best, out_fa)
    else:
        return _make_tool_result("error", error=f"unknown_tool:{tool}")

    if res["timed_out"]:
        return _make_tool_result(
            "timeout", threads_used=t_used, wall_ms=res["wall_ms"], cpu_ms=res["cpu_ms"],
            peak_rss_kb=res["peak_rss_kb"], error="timeout",
        )
    if res["returncode"] != 0 or not out_fa.exists() or out_fa.stat().st_size == 0:
        return _make_tool_result(
            "error", threads_used=t_used, wall_ms=res["wall_ms"], cpu_ms=res["cpu_ms"],
            peak_rss_kb=res["peak_rss_kb"], error=f"exit_{res['returncode']}:{res['stderr'].strip()[:240]}",
        )

    sc, err, is_tamper = score_prediction_v2(truth["raw_fa"], truth["ref_msa"], truth["ref_gff"], out_fa, None)
    if err is not None:
        return _make_tool_result(
            "tamper_error" if is_tamper else "error",
            threads_used=t_used, wall_ms=res["wall_ms"], cpu_ms=res["cpu_ms"],
            peak_rss_kb=res["peak_rss_kb"], error=err,
        )
    return _make_tool_result(
        "ok", threads_used=t_used, wall_ms=res["wall_ms"], cpu_ms=res["cpu_ms"],
        peak_rss_kb=res["peak_rss_kb"], score=sc,
    )


def run_orf_rbh_mafft(
    tool: str,
    fam_info: dict,
    truth: dict,
    td: Path,
    threads: int,
    timeout_s: float,
) -> dict:
    """Runs fair `getorf_rbh_mafft` or `prodigal_rbh_mafft` pipeline with RBH ortholog selection."""
    is_prodigal = tool == "prodigal_rbh_mafft"
    if is_prodigal:
        if shutil.which("prodigal") is None:
            return _make_tool_result("skipped_mode", threads_used=threads, error="prodigal_not_installed")
        if truth["is_spliced"] or fam_info["family"].startswith("mrna_"):
            return _make_tool_result("skipped_mode", threads_used=threads, error="prodigal_single_exon_only")
    else:
        if shutil.which("getorf") is None:
            return _make_tool_result("skipped_mode", threads_used=threads, error="getorf_not_installed")
    if shutil.which("mafft") is None:
        return _make_tool_result("skipped_mode", threads_used=threads, error="mafft_not_installed")

    raw_recs = read_fasta(truth["raw_fa"])
    table = fam_info.get("table", 1)
    _, _, stops = get_gcode(table)
    candidates_by_seq: Dict[str, List[dict]] = {sid: [] for sid, _ in raw_recs}

    wall_ms = cpu_ms = 0.0
    rss_kb = 0
    t_start = time.perf_counter()

    for idx, (sid, seq) in enumerate(raw_recs):
        rem = timeout_s - (time.perf_counter() - t_start)
        if rem <= 0.5:
            return _make_tool_result(
                "timeout", threads_used=threads, wall_ms=wall_ms, cpu_ms=cpu_ms, peak_rss_kb=rss_kb, error="timeout"
            )
        seq_fa = td / f"{tool}_seq_{idx}.fa"
        write_fasta(seq_fa, [(sid, seq)])

        if is_prodigal:
            g_out = td / f"{tool}_seq_{idx}.gff"
            pmode = "single" if len(seq) >= 20000 else "meta"
            res = run_measured(
                ["prodigal", "-i", str(seq_fa), "-p", pmode, "-g", str(table), "-f", "gff", "-o", str(g_out)],
                timeout_s=rem,
            )
            wall_ms += res["wall_ms"]
            cpu_ms += res["cpu_ms"]
            rss_kb = max(rss_kb, res["peak_rss_kb"])
            if res["timed_out"]:
                return _make_tool_result(
                    "timeout", threads_used=threads, wall_ms=wall_ms, cpu_ms=cpu_ms, peak_rss_kb=rss_kb, error="timeout"
                )
            if res["returncode"] == 0 and g_out.exists():
                for ln in g_out.read_text().splitlines():
                    if not ln or ln.startswith("#"):
                        continue
                    ps = ln.split("\t")
                    if len(ps) >= 9 and ps[2] == "CDS":
                        s1, e1, st = int(ps[3]), int(ps[4]), ps[6]
                        phase = int(ps[7]) if ps[7] in ("0", "1", "2") else 0
                        if phase > 0:
                            if st == "+":
                                s1 += phase
                            else:
                                e1 -= phase
                        span_len = e1 - s1 + 1
                        rem3 = span_len % 3
                        if rem3 > 0:
                            if st == "+":
                                e1 -= rem3
                            else:
                                s1 += rem3
                        if e1 < s1 or (e1 - s1 + 1) < 30:
                            continue
                        dna = seq[s1 - 1 : e1] if st == "+" else revcomp(seq[s1 - 1 : e1])
                        has_stop = len(dna) >= 3 and dna[-3:] in stops
                        sense_dna = dna[:-3] if has_stop else dna
                        if len(sense_dna) >= 30 and len(sense_dna) % 3 == 0:
                            # Replace internal stops with 'X' so MAFFT never strips '*' and
                            # desynchronizes back_translate_aa from GFF3 coordinates (C3 #2 fix).
                            aa_safe = translate_cds(sense_dna, table=table, strip_stop=False).replace("*", "X")
                            candidates_by_seq[sid].append({
                                "start_1b": s1,
                                "end_1b": e1,
                                "strand": st,
                                "dna": sense_dna,
                                "aa": aa_safe,
                                "has_stop": has_stop,
                            })
        else:
            orf_fa = td / f"{tool}_orfs_{idx}.fa"
            getorf_table = 0 if table == 1 else table
            res = run_measured(
                [
                    "getorf",
                    "-sequence",
                    str(seq_fa),
                    "-outseq",
                    str(orf_fa),
                    "-minsize",
                    "90",
                    "-find",
                    "3",
                    "-table",
                    str(getorf_table),
                ],
                timeout_s=rem,
            )
            wall_ms += res["wall_ms"]
            cpu_ms += res["cpu_ms"]
            rss_kb = max(rss_kb, res["peak_rss_kb"])
            if res["timed_out"]:
                return _make_tool_result(
                    "timeout", threads_used=threads, wall_ms=wall_ms, cpu_ms=cpu_ms, peak_rss_kb=rss_kb, error="timeout"
                )
            if res["returncode"] == 0 and orf_fa.exists():
                # Parse getorf headers: >seqid_1 [start - end] (REVERSE SENSE)
                cur_hdr = None
                cur_buf: List[str] = []
                def _flush_getorf(hdr: Optional[str], buf: List[str]):
                    if not hdr:
                        return
                    m = re.search(r"\[(\d+)\s*-\s*(\d+)\]", hdr)
                    if not m:
                        return
                    a, b = int(m.group(1)), int(m.group(2))
                    st = "-" if ("REVERSE SENSE" in hdr or a > b) else "+"
                    s1, e1 = min(a, b), max(a, b)
                    dna = seq[s1 - 1 : e1] if st == "+" else revcomp(seq[s1 - 1 : e1])
                    if len(dna) >= 30 and len(dna) % 3 == 0:
                        aa_safe = translate_cds(dna, table=table, strip_stop=False).replace("*", "X")
                        candidates_by_seq[sid].append({
                            "start_1b": s1,
                            "end_1b": e1,
                            "strand": st,
                            "dna": dna,
                            "aa": aa_safe,
                            "has_stop": False,
                        })
                for ln in orf_fa.read_text().splitlines():
                    if ln.startswith(">"):
                        _flush_getorf(cur_hdr, cur_buf)
                        cur_hdr = ln[1:]
                        cur_buf = []
                    elif ln.strip():
                        cur_buf.append(ln.strip())
                _flush_getorf(cur_hdr, cur_buf)

    # Select orthologous ORFs via RBH
    rem = max(5.0, timeout_s - (time.perf_counter() - t_start))
    selected, rbh_w, rbh_c, rbh_rss = select_rbh_ortholog_orfs(candidates_by_seq, td, threads=threads, timeout_s=rem)
    wall_ms += rbh_w
    cpu_ms += rbh_c
    rss_kb = max(rss_kb, rbh_rss)

    if not selected:
        return _make_tool_result(
            "error", threads_used=threads, wall_ms=wall_ms, cpu_ms=cpu_ms, peak_rss_kb=rss_kb, error="no_orfs_found"
        )

    aa_recs = [(sid, selected[sid]["aa"].replace("*", "X")) for sid, _ in raw_recs if sid in selected]
    cds_map = {sid: selected[sid]["dna"] for sid in selected}

    out_cod = td / f"{tool}.cod.fa"
    out_gff = td / f"{tool}.gff3"

    if len(aa_recs) == 1:
        sid = aa_recs[0][0]
        write_fasta(out_cod, [(sid, cds_map[sid])])
    else:
        aa_in = td / f"{tool}.aa.in.fa"
        write_fasta(aa_in, aa_recs)
        rem = max(1.0, timeout_s - (time.perf_counter() - t_start))
        res = run_measured(
            ["mafft", "--localpair", "--maxiterate", "1000", "--thread", str(threads), "--quiet", str(aa_in)],
            timeout_s=rem,
            capture_stdout=True,
        )
        wall_ms += res["wall_ms"]
        cpu_ms += res["cpu_ms"]
        rss_kb = max(rss_kb, res["peak_rss_kb"])
        if res["timed_out"]:
            return _make_tool_result(
                "timeout", threads_used=threads, wall_ms=wall_ms, cpu_ms=cpu_ms, peak_rss_kb=rss_kb, error="timeout"
            )
        if res["returncode"] != 0 or not res["stdout"].strip():
            return _make_tool_result(
                "error", threads_used=threads, wall_ms=wall_ms, cpu_ms=cpu_ms, peak_rss_kb=rss_kb,
                error=f"mafft_exit_{res['returncode']}",
            )
        aa_out = td / f"{tool}.aa.out.fa"
        aa_out.write_text(res["stdout"])
        bt_cod = back_translate_aa(read_fasta(aa_out), cds_map)
        write_fasta(out_cod, bt_cod)

    with open(out_gff, "w") as gf:
        gf.write("##gff-version 3\n")
        for gi, (sid, _) in enumerate(raw_recs, 1):
            if sid not in selected:
                continue
            sel = selected[sid]
            st = sel["strand"]
            s1, e1 = sel["start_1b"], sel["end_1b"]
            stop_s = "true" if sel["has_stop"] else "false"
            gf.write(f"{sid}\t{tool}\tgene\t{s1}\t{e1}\t.\t{st}\t.\tID=g{gi}\n")
            gf.write(f"{sid}\t{tool}\tmRNA\t{s1}\t{e1}\t.\t{st}\t.\tID=m{gi};Parent=g{gi};stop_codon_included={stop_s}\n")
            gf.write(f"{sid}\t{tool}\tCDS\t{s1}\t{e1}\t.\t{st}\t0\tID=c{gi};Parent=m{gi}\n")

    sc, err, is_tamper = score_prediction_v2(truth["raw_fa"], truth["ref_msa"], truth["ref_gff"], out_cod, out_gff)
    if err is not None:
        return _make_tool_result(
            "tamper_error" if is_tamper else "error",
            threads_used=threads, wall_ms=wall_ms, cpu_ms=cpu_ms, peak_rss_kb=rss_kb, error=err,
        )
    return _make_tool_result(
        "ok", threads_used=threads, wall_ms=wall_ms, cpu_ms=cpu_ms, peak_rss_kb=rss_kb, score=sc
    )


def run_aa_backtranslate_baseline(
    tool: str,
    fam_info: dict,
    truth: dict,
    td: Path,
    threads: int,
    timeout_s: float,
) -> dict:
    """
    Runs AA-translated MAFFT-L-INS-i or MUSCLE v5 and back-translates to codons.
    Explicitly tagged `oracle_cds=true` on genomic/transcript tiers, `oracle_cds=false` on clean-CDS tiers.
    """
    oracle_cds = fam_info.get("mode", "genomic") != "clean_cds"
    if truth["has_fs"]:
        return _make_tool_result(
            "skipped_mode", oracle_cds=oracle_cds, threads_used=threads, error="requires_unbroken_cds"
        )
    if truth["n_seqs"] < 2:
        return _make_tool_result(
            "skipped_mode", oracle_cds=oracle_cds, threads_used=threads, error="requires_n_ge_2"
        )
    bin_needed = "mafft" if tool == "aa_mafft_linsi" else "muscle"
    if shutil.which(bin_needed) is None:
        return _make_tool_result(
            "skipped_mode", oracle_cds=oracle_cds, threads_used=threads, error=f"{bin_needed}_not_installed"
        )

    table = fam_info.get("table", 1)
    cds_map = truth["cds_map"]
    aa_in = td / f"{tool}.aa.in.fa"
    aa_recs = [
        (sid, translate_cds(dna, table=table, strip_stop=False).replace("*", "X"))
        for sid, dna in cds_map.items()
    ]
    write_fasta(aa_in, aa_recs)
    aa_out = td / f"{tool}.aa.out.fa"

    if tool == "aa_mafft_linsi":
        cmd = ["mafft", "--localpair", "--maxiterate", "1000", "--thread", str(threads), "--quiet", str(aa_in)]
        res = run_measured(cmd, timeout_s=timeout_s, capture_stdout=True)
        if not res["timed_out"] and res["returncode"] == 0:
            aa_out.write_text(res["stdout"])
    else:
        cmd = ["muscle", "-align", str(aa_in), "-output", str(aa_out), "-threads", str(threads)]
        res = run_measured(cmd, timeout_s=timeout_s)

    if res["timed_out"]:
        return _make_tool_result(
            "timeout", oracle_cds=oracle_cds, threads_used=threads,
            wall_ms=res["wall_ms"], cpu_ms=res["cpu_ms"], peak_rss_kb=res["peak_rss_kb"], error="timeout",
        )
    if res["returncode"] != 0 or not aa_out.exists() or aa_out.stat().st_size == 0:
        return _make_tool_result(
            "error", oracle_cds=oracle_cds, threads_used=threads,
            wall_ms=res["wall_ms"], cpu_ms=res["cpu_ms"], peak_rss_kb=res["peak_rss_kb"],
            error=f"exit_{res['returncode']}:{res['stderr'].strip()[:240]}",
        )

    cod_out = td / f"{tool}.cod.fa"
    bt_cod = back_translate_aa(read_fasta(aa_out), cds_map)
    write_fasta(cod_out, bt_cod)
    sc, err, is_tamper = score_prediction_v2(
        truth["raw_fa"], truth["ref_msa"], truth["ref_gff"], cod_out, truth["ref_gff"]
    )
    if err is not None:
        return _make_tool_result(
            "tamper_error" if is_tamper else "error", oracle_cds=oracle_cds, threads_used=threads,
            wall_ms=res["wall_ms"], cpu_ms=res["cpu_ms"], peak_rss_kb=res["peak_rss_kb"], error=err,
        )
    return _make_tool_result(
        "ok", oracle_cds=oracle_cds, threads_used=threads,
        wall_ms=res["wall_ms"], cpu_ms=res["cpu_ms"], peak_rss_kb=res["peak_rss_kb"], score=sc,
    )


def dispatch_tool(
    tool: str,
    fam_info: dict,
    truth: dict,
    td: Path,
    threads: int,
    timeout_s: float,
    cpu_parity_1t_timeout: float,
) -> dict:
    if tool == "codexa_v0_1_0":
        return run_codexa_variant(CODEXA_V01_BIN, [], fam_info, truth, td, threads, timeout_s, tool)
    if tool == "codexa_v0_2_0":
        return run_codexa_variant(
            CODEXA_V02_BIN, ["--objective", "balanced"], fam_info, truth, td, threads, timeout_s, tool
        )
    if tool == "codexa_v0_3_0":
        return run_codexa_variant(
            CODEXA_V03_BIN, ["--objective", "balanced"], fam_info, truth, td, threads, timeout_s, tool
        )
    if tool in ("codexa_v0_3_recall", "codexa_v0_2_recall"):
        b = CODEXA_V03_BIN if tool.startswith("codexa_v0_3") else CODEXA_V02_BIN
        return run_codexa_variant(b, ["--objective", "recall"], fam_info, truth, td, threads, timeout_s, tool)
    if tool in ("codexa_v0_3_precision", "codexa_v0_2_precision"):
        b = CODEXA_V03_BIN if tool.startswith("codexa_v0_3") else CODEXA_V02_BIN
        return run_codexa_variant(b, ["--objective", "precision"], fam_info, truth, td, threads, timeout_s, tool)
    if tool in ("mafft_auto_adj", "mafft_linsi_adj", "muscle5_raw", "fsa", "prank_codon"):
        return run_raw_aligner(tool, fam_info, truth, td, threads, timeout_s, cpu_parity_1t_timeout)
    if tool in ("getorf_rbh_mafft", "prodigal_rbh_mafft"):
        return run_orf_rbh_mafft(tool, fam_info, truth, td, threads, timeout_s)
    if tool in ("aa_mafft_linsi", "aa_muscle5"):
        return run_aa_backtranslate_baseline(tool, fam_info, truth, td, threads, timeout_s)
    return _make_tool_result("error", error=f"unrecognized_tool:{tool}")


# =============================================================================
# 7. Exact Statistical Engine (Integer-DP Wilcoxon, Holm, BCa CI, KM, Dedup)
# =============================================================================

def canonical_family_root(family_name: str) -> str:
    """Clusters recycled families across Tiers 1-4 (e.g. HBB / mrna_HBB / real_HBB -> HBB)."""
    s = family_name
    for prefix in ("mrna_", "real_", "bact_"):
        if s.startswith(prefix):
            s = s[len(prefix) :]
            break
    return s


def exact_wilcoxon_two_sided(diffs: Sequence[float]) -> Tuple[float, int, float]:
    """
    Exact two-sided Wilcoxon signed-rank test via integer dynamic programming over 2 * midranks.
    Exact for any n (never falls back to normal approximation for small n).
    Returns `(p_two_sided, n_nonzero, w_plus)`.
    """
    nz = [x for x in diffs if abs(x) > 1e-12]
    n = len(nz)
    if n == 0:
        return 1.0, 0, 0.0
    indexed = sorted((abs(x), i) for i, x in enumerate(nz))
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j < n and abs(indexed[j][0] - indexed[i][0]) <= 1e-12:
            j += 1
        mid = (i + 1 + j) / 2.0
        for k in range(i, j):
            ranks[indexed[k][1]] = mid
        i = j
    r2 = [int(round(2.0 * r)) for r in ranks]
    w_obs = sum(r2[k] for k in range(n) if nz[k] > 0.0)

    dp: Dict[int, int] = {0: 1}
    for v in r2:
        ndp: Dict[int, int] = defaultdict(int)
        for s, c in dp.items():
            ndp[s] += c
            ndp[s + v] += c
        dp = ndp
    total = 1 << n
    p_ge = sum(c for s, c in dp.items() if s >= w_obs) / total
    p_le = sum(c for s, c in dp.items() if s <= w_obs) / total
    p_two = min(1.0, 2.0 * min(p_ge, p_le))
    return p_two, n, w_obs / 2.0


def holm_bonferroni(pvals: Sequence[float]) -> List[float]:
    m = len(pvals)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda i: pvals[i])
    adj = [0.0] * m
    running_max = 0.0
    for rank, idx in enumerate(order):
        val = (m - rank) * pvals[idx]
        running_max = max(running_max, val)
        adj[idx] = min(1.0, running_max)
    return adj


def _norm_cdf(x: float) -> float:
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def _norm_ppf(p: float) -> float:
    if p <= 0.0:
        return -1e9
    if p >= 1.0:
        return 1e9
    a = [-3.969683028665376e01, 2.209460984245205e02, -2.759285104469687e02,
         1.383577518672690e02, -3.066479806614716e01, 2.506628277459239e00]
    b = [-5.447609879822406e01, 1.615858368580409e02, -1.556989798598866e02,
         6.680131188771972e01, -1.328068155288572e01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e00,
         -2.549732539343734e00, 4.374664141464968e00, 2.938163982698783e00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e00,
         3.754408661907416e00]
    plow, phigh = 0.02425, 1.0 - 0.02425
    if p < plow:
        q = math.sqrt(-2.0 * math.log(p))
        return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / (
            (((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0
        )
    if p <= phigh:
        q = p - 0.5
        r = q * q
        return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (
            ((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0
        )
    q = math.sqrt(-2.0 * math.log(1.0 - p))
    return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / (
        (((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0
    )


def bca_bootstrap_ci(
    values: Sequence[float], n_boot: int = 5000, alpha: float = 0.05, seed: int = 20260220
) -> Tuple[float, float, float]:
    """Deterministic Bias-Corrected and Accelerated (BCa) 95% bootstrap CI on the mean."""
    n = len(values)
    if n == 0:
        return 0.0, 0.0, 0.0
    theta_hat = sum(values) / n
    if n == 1 or max(values) - min(values) <= 1e-15:
        return theta_hat, theta_hat, theta_hat
    rng = random.Random(seed)
    boots = sorted(sum(values[rng.randrange(n)] for _ in range(n)) / n for _ in range(n_boot))
    less_cnt = sum(1 for b in boots if b < theta_hat)
    prop = max(1e-6, min(1.0 - 1e-6, less_cnt / n_boot))
    z0 = _norm_ppf(prop)
    tot = sum(values)
    jack = [(tot - values[i]) / (n - 1) for i in range(n)]
    j_mean = sum(jack) / n
    num = sum((j_mean - jv) ** 3 for jv in jack)
    den = 6.0 * (sum((j_mean - jv) ** 2 for jv in jack) ** 1.5)
    acc = (num / den) if abs(den) > 1e-18 else 0.0

    def adj_q(za: float) -> float:
        denom = 1.0 - acc * (z0 + za)
        if abs(denom) < 1e-9:
            return _norm_cdf(za)
        return _norm_cdf(z0 + (z0 + za) / denom)

    q_lo = max(0.0, min(1.0, adj_q(_norm_ppf(alpha / 2.0))))
    q_hi = max(0.0, min(1.0, adj_q(_norm_ppf(1.0 - alpha / 2.0))))
    lo = boots[min(n_boot - 1, max(0, int(round(q_lo * (n_boot - 1)))))]
    hi = boots[min(n_boot - 1, max(0, int(round(q_hi * (n_boot - 1)))))]
    return theta_hat, lo, hi


def km_survival_median_p95(records: Sequence[Tuple[float, bool]]) -> Tuple[Optional[float], Optional[float]]:
    """
    Right-censored Kaplan-Meier median and P95 runtime (ms).
    `records` is a sequence of `(wall_ms, completed_event_bool)`.
    Returns `(median_ms, p95_ms)` (`None` if survival never drops below 0.50 / 0.05).
    """
    if not records:
        return None, None
    ordered = sorted(records, key=lambda x: x[0])
    n_at_risk = len(ordered)
    surv = 1.0
    med = p95 = None
    i = 0
    while i < len(ordered):
        t = ordered[i][0]
        events = 0
        censored = 0
        while i < len(ordered) and ordered[i][0] == t:
            if ordered[i][1]:
                events += 1
            else:
                censored += 1
            i += 1
        if events > 0 and n_at_risk > 0:
            surv *= 1.0 - (events / n_at_risk)
            if med is None and surv <= 0.50:
                med = t
            if p95 is None and surv <= 0.05:
                p95 = t
        n_at_risk -= events + censored
    return (round(med, 2) if med is not None else None), (round(p95, 2) if p95 is not None else None)


def extract_metric(tool_res: dict, metric_key: str) -> Optional[float]:
    if tool_res.get("status") != "ok" or not tool_res.get("score"):
        return None
    sc = tool_res["score"]
    def _sub(k: str, subk: str) -> Optional[float]:
        v = sc.get(k)
        return v[subk] if isinstance(v, dict) else None

    if metric_key == "e2e_nt_sp_f1":
        return _sub("e2e_nt_sp", "f1")
    if metric_key == "e2e_nt_sp_recall":
        return _sub("e2e_nt_sp", "recall")
    if metric_key == "e2e_nt_sp_precision":
        return _sub("e2e_nt_sp", "precision")
    if metric_key == "e2e_hom_sp_f1":
        return _sub("e2e_hom_sp", "f1")
    if metric_key == "e2e_codon_sp_f1":
        return _sub("e2e_codon_sp", "f1")
    if metric_key == "e2e_tc_full":
        return sc.get("e2e_tc_full")
    if metric_key == "e2e_tc_full_f1":
        return sc.get("e2e_tc_full_f1")
    if metric_key == "e2e_tc_ge2":
        return sc.get("e2e_tc_ge2")
    if metric_key == "e2e_tc_ge2_f1":
        return sc.get("e2e_tc_ge2_f1")
    if metric_key == "cond_nt_sp_f1":
        return _sub("cond_true_cds_nt_sp", "f1")
    if metric_key == "disc_nt_f1":
        return _sub("disc_nt", "f1")
    if metric_key == "exon_stop_tol_f1":
        return _sub("exon_stop_tol", "f1")
    if metric_key == "splice_junction_f1":
        return _sub("splice_junction", "f1")
    if metric_key == "in_frame_codon_f1":
        return _sub("in_frame_codon", "f1")
    if metric_key == "fs_pos_f1_d2":
        return _sub("fs_pos_f1_d2", "f1")
    return sc.get(metric_key)


def aggregate_rows(
    rows: List[dict],
    ref_tool: str = "codexa_v0_3_0",
    primary_metric: str = "e2e_hom_sp_f1",
) -> dict:
    """Computes complete summary statistics, KM runtimes, BCa CIs, exact Wilcoxon + Holm."""
    tools_present = sorted({t for r in rows for t in r["tools"]})
    metrics_out: Dict[str, dict] = {}
    for tool in tools_present:
        entries = [r["tools"][tool] for r in rows if tool in r["tools"]]
        ok_entries = [e for e in entries if e["status"] == "ok"]
        n_ok = len(ok_entries)
        n_to = sum(1 for e in entries if e["status"] == "timeout")
        n_err = sum(1 for e in entries if e["status"] in ("error", "tamper_error"))
        n_skip = sum(1 for e in entries if e["status"] == "skipped_mode")
        n_tamper = sum(1 for e in entries if e["status"] == "tamper_error")

        def _m(key: str) -> Optional[float]:
            vals = [extract_metric(e, key) for e in ok_entries]
            vals = [v for v in vals if v is not None]
            return round(sum(vals) / len(vals), 4) if vals else None

        n_primary_scored = sum(1 for e in ok_entries if extract_metric(e, primary_metric) is not None)
        n_spliced_scored = sum(
            1 for e in ok_entries if e.get("score") and e["score"].get("splice_junction") is not None
        )
        if_entries = [
            e for e in ok_entries if e.get("score") and e["score"].get("ref_intron_count", 0) == 0
        ]
        if_fp_introns = sum(int(e["score"].get("fp_intron_count", 0)) for e in if_entries)
        if_fp_loci = sum(1 for e in if_entries if int(e["score"].get("fp_intron_count", 0)) > 0)
        tot_fp_fs = sum(int(e["score"].get("fp_fs_count", 0)) for e in ok_entries if e.get("score"))

        non_skip = [e for e in entries if e["status"] != "skipped_mode"]
        km_med, km_p95 = km_survival_median_p95(
            [(e["wall_ms"], e["status"] == "ok") for e in non_skip if e["wall_ms"] > 0]
        )
        peak_rss_max = max((e["peak_rss_kb"] for e in non_skip), default=0)
        mean_cpu = (
            round(sum(e["cpu_ms"] for e in ok_entries) / len(ok_entries), 1) if ok_entries else None
        )
        oracle_any = any(e.get("oracle_cds") for e in entries)

        metrics_out[tool] = {
            "n_ok": n_ok,
            "n_primary_scored": n_primary_scored,
            "n_total": len(entries),
            "n_attempted": len(non_skip),
            "n_timeout": n_to,
            "n_error": n_err,
            "n_tamper": n_tamper,
            "n_skipped_mode": n_skip,
            "oracle_cds": oracle_any,
            "mean_e2e_nt_sp_f1": _m("e2e_nt_sp_f1"),
            "mean_e2e_nt_sp_recall": _m("e2e_nt_sp_recall"),
            "mean_e2e_nt_sp_precision": _m("e2e_nt_sp_precision"),
            "mean_e2e_hom_sp_f1": _m("e2e_hom_sp_f1"),
            "mean_e2e_codon_sp_f1": _m("e2e_codon_sp_f1"),
            "mean_e2e_tc_full": _m("e2e_tc_full"),
            "mean_e2e_tc_full_f1": _m("e2e_tc_full_f1"),
            "mean_e2e_tc_ge2": _m("e2e_tc_ge2"),
            "mean_e2e_tc_ge2_f1": _m("e2e_tc_ge2_f1"),
            "mean_cond_nt_sp_f1": _m("cond_nt_sp_f1"),
            "mean_disc_nt_f1": _m("disc_nt_f1"),
            "mean_exon_stop_tol_f1": _m("exon_stop_tol_f1"),
            "mean_splice_junction_f1": _m("splice_junction_f1"),
            "n_spliced_scored": n_spliced_scored,
            "intron_free_fp_introns": if_fp_introns,
            "intron_free_fp_loci": if_fp_loci,
            "intron_free_n_loci": len(if_entries),
            "mean_in_frame_codon_f1": _m("in_frame_codon_f1"),
            "mean_fs_pos_f1_d2": _m("fs_pos_f1_d2"),
            "total_fp_fs": tot_fp_fs,
            "km_median_wall_ms": km_med,
            "km_p95_wall_ms": km_p95,
            "mean_cpu_ms": mean_cpu,
            "max_peak_rss_kb": peak_rss_max,
        }

    # Exact paired comparisons: ref_tool minus each competitor
    comparisons: Dict[str, dict] = {}
    comp_names = []
    joint_pvals = []
    imp_pvals = []
    for tool in tools_present:
        if tool == ref_tool:
            continue
        diffs_joint: List[float] = []
        diffs_imp: List[float] = []
        wins = losses = ties = 0
        for r in rows:
            if ref_tool not in r["tools"] or tool not in r["tools"]:
                continue
            a, b = r["tools"][ref_tool], r["tools"][tool]
            if a["status"] == "skipped_mode" or b["status"] == "skipped_mode":
                continue
            va = extract_metric(a, primary_metric)
            vb = extract_metric(b, primary_metric)
            # If the metric is genuinely undefined (e.g., N=1 pairwise SP where status == 'ok' and val is None),
            # exclude cleanly from pairwise alignment tests rather than treating None as a failure!
            if a["status"] == "ok" and va is None:
                continue
            if b["status"] == "ok" and vb is None:
                continue
            if va is not None and vb is not None:
                d = va - vb
                diffs_joint.append(d)
                diffs_imp.append(d)
                if d > 1e-6:
                    wins += 1
                elif d < -1e-6:
                    losses += 1
                else:
                    ties += 1
            elif va is not None and b["status"] != "ok":
                # Competitor timed out or errored -> strictly worse sentinel (+2.0 > max possible delta 1.0)
                diffs_imp.append(2.0)
                wins += 1
            elif a["status"] != "ok" and vb is not None:
                diffs_imp.append(-2.0)
                losses += 1

        p_j, n_nz_j, _ = exact_wilcoxon_two_sided(diffs_joint)
        p_i, n_nz_i, _ = exact_wilcoxon_two_sided(diffs_imp)
        mean_d, ci_lo, ci_hi = bca_bootstrap_ci(diffs_joint)
        comp_names.append(tool)
        joint_pvals.append(p_j)
        imp_pvals.append(p_i)
        comparisons[tool] = {
            "metric": primary_metric,
            "n_joint": len(diffs_joint),
            "n_imputed": len(diffs_imp),
            "wins": wins,
            "losses": losses,
            "ties": ties,
            "mean_delta_joint": round(mean_d, 4) if diffs_joint else None,
            "bca_ci95_joint": [round(ci_lo, 4), round(ci_hi, 4)] if diffs_joint else None,
            "wilcoxon_p2_joint": round(p_j, 6),
            "wilcoxon_p2_rank_imputed": round(p_i, 6),
            "n_nonzero_joint": n_nz_j,
            "n_nonzero_imputed": n_nz_i,
        }

    for tool, hj, hi in zip(comp_names, holm_bonferroni(joint_pvals), holm_bonferroni(imp_pvals)):
        comparisons[tool]["holm_p2_joint"] = round(hj, 6)
        comparisons[tool]["holm_p2_rank_imputed"] = round(hi, 6)

    return {"metrics": metrics_out, "vs_ref": comparisons, "ref_tool": ref_tool}


def build_deduplicated_rows(rows: List[dict]) -> List[dict]:
    """
    Clusters recycled gene families across Tiers 1-4 by canonical root (e.g., HBB/mrna_HBB/real_HBB)
    and merges per-tool metrics within each independent family cluster with STRICT worst-status
    propagation: if ANY non-skipped member times out or errors, the entire cluster inherits that
    worst status (tamper_error > error > timeout) rather than silently dropping failures (`C2` fix).
    """
    clusters: Dict[str, List[dict]] = defaultdict(list)
    for r in rows:
        clusters[canonical_family_root(r["family"])].append(r)

    status_rank = {"tamper_error": 3, "error": 2, "timeout": 1}
    dedup_rows = []
    for root in sorted(clusters.keys()):
        members = clusters[root]
        if len(members) == 1:
            dedup_rows.append(members[0])
            continue
        tools_all = sorted({t for m in members for t in m["tools"]})
        merged_tools: Dict[str, dict] = {}
        for tool in tools_all:
            ents = [m["tools"][tool] for m in members if tool in m["tools"]]
            non_skip = [e for e in ents if e["status"] != "skipped_mode"]
            if not non_skip:
                merged_tools[tool] = _make_tool_result(
                    "skipped_mode",
                    oracle_cds=any(e.get("oracle_cds") for e in ents),
                )
                continue
            failed = [e for e in non_skip if e["status"] != "ok" or not e.get("score")]
            if failed:
                worst = max(failed, key=lambda e: status_rank.get(e["status"], 1))
                merged_tools[tool] = _make_tool_result(
                    worst["status"],
                    oracle_cds=any(e.get("oracle_cds") for e in non_skip),
                    wall_ms=sum(e["wall_ms"] for e in non_skip) / len(non_skip),
                    cpu_ms=sum(e["cpu_ms"] for e in non_skip) / len(non_skip),
                    peak_rss_kb=max(e["peak_rss_kb"] for e in non_skip),
                    error=worst.get("error"),
                )
                continue

            # All non-skipped members completed ok -> average defined metrics safely across Option fields
            ok_ents = non_skip
            avg_sc = json.loads(json.dumps(ok_ents[0]["score"]))
            for k in (
                "e2e_nt_sp", "e2e_hom_sp", "e2e_codon_sp", "cond_true_cds_nt_sp",
                "cond_true_cds_codon_sp", "disc_nt", "exon_strict", "exon_stop_tol",
                "splice_junction", "in_frame_codon", "fs_pos_f1_d0", "fs_pos_f1_d2",
            ):
                defined = [e["score"][k] for e in ok_ents if isinstance(e["score"].get(k), dict)]
                if not defined:
                    avg_sc[k] = None
                else:
                    avg_sc[k] = dict(defined[0])
                    for subk in ("precision", "recall", "f1"):
                        avg_sc[k][subk] = sum(d[subk] for d in defined) / len(defined)
            for k in (
                "e2e_tc_full", "e2e_tc_full_f1", "e2e_tc_ge2", "e2e_tc_ge2_f1",
                "e2e_frame_pres", "start_exact_acc", "stop_exact_acc", "strand_acc",
                "gene_exact_acc", "fs_class_acc",
            ):
                defined = [e["score"][k] for e in ok_ents if e["score"].get(k) is not None]
                avg_sc[k] = (sum(defined) / len(defined)) if defined else None
            for k in (
                "ref_intron_count", "pred_intron_count", "fp_intron_count",
                "ref_fs_count", "pred_fs_count", "fp_fs_count",
            ):
                avg_sc[k] = sum(int(e["score"].get(k, 0)) for e in ok_ents)

            merged_tools[tool] = _make_tool_result(
                "ok",
                oracle_cds=any(e.get("oracle_cds") for e in ok_ents),
                wall_ms=sum(e["wall_ms"] for e in ok_ents) / len(ok_ents),
                cpu_ms=sum(e["cpu_ms"] for e in ok_ents) / len(ok_ents),
                peak_rss_kb=max(e["peak_rss_kb"] for e in ok_ents),
                score=avg_sc,
            )
        dedup_rows.append({
            "tier": "dedup",
            "family": root,
            "clustered_members": [f"T{m['tier']}:{m['family']}" for m in members],
            "tools": merged_tools,
        })
    return dedup_rows


# =============================================================================
# 8. Family Discovery & Manifest Loading
# =============================================================================

def load_families(
    tiers: Sequence[int],
    dev_cal: bool,
    family_filter: Optional[Set[str]],
    heldout: bool = False,
) -> List[dict]:
    fams: List[dict] = []
    if heldout:
        ho_dir = DATA_DIR / "heldout_stress"
        ho_manifest = ho_dir / "manifest_heldout.json"
        if not ho_manifest.exists():
            print(
                f"[warn] Held-out manifest not found at {ho_manifest}; run benchmarks/build_heldout_stress.py first.",
                file=sys.stderr,
            )
            return fams
        mh = json.loads(ho_manifest.read_text())
        for entry in mh.get("heldout", []):
            if family_filter and entry["family"] not in family_filter:
                continue
            e = dict(entry)
            e["fam_dir"] = str(ho_dir / entry["family"])
            fams.append(e)
        return fams
    if dev_cal:
        for sub in sorted(DEV_CAL_DIR.iterdir()):
            if sub.is_dir() and (sub / "input.fasta").exists() and (sub / "truth_codon_msa.fasta").exists():
                if family_filter and sub.name not in family_filter:
                    continue
                fams.append({
                    "tier": "dev_cal",
                    "family": sub.name,
                    "table": 1,
                    "mode": "clean_cds",
                    "fam_dir": str(sub),
                })
        return fams

    tier_dirs = {
        1: ("tier1", DATA_DIR / "tier1_eukaryotic_spliced"),
        2: ("tier2", DATA_DIR / "tier2_prok_and_utr"),
        3: ("tier3", DATA_DIR / "tier3_frameshift_partial"),
        4: ("tier4", DATA_DIR / "tier4_clean_cds"),
    }
    manifest_path = DATA_DIR / "manifest.json"
    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}

    for t in tiers:
        if t in tier_dirs:
            tkey, tdir = tier_dirs[t]
            for entry in manifest.get(tkey, []):
                if family_filter and entry["family"] not in family_filter:
                    continue
                e = dict(entry)
                e["fam_dir"] = str(tdir / entry["family"])
                fams.append(e)
        elif t == 5:
            t5_manifest = DATA_DIR / "tier5_stress" / "manifest_tier5.json"
            if not t5_manifest.exists():
                print(
                    f"[warn] Tier 5 manifest not found at {t5_manifest}; run benchmarks/build_tier5_stress.py first.",
                    file=sys.stderr,
                )
                continue
            m5 = json.loads(t5_manifest.read_text())
            for entry in m5.get("tier5", []):
                if family_filter and entry["family"] not in family_filter:
                    continue
                e = dict(entry)
                e["fam_dir"] = str(DATA_DIR / "tier5_stress" / entry["family"])
                fams.append(e)
    return fams


# =============================================================================
# 9. Markdown Report Formatter
# =============================================================================

def format_markdown_report(summary: dict) -> str:
    lines: List[str] = []
    lines.append("# CODEXA v0.3 Unmasked Benchmark Report (`codexa score` v2.1)\n")
    lines.append(
        f"- **Scorer**: `{summary['scorer']}` | **Threads**: `{summary['threads']}` | "
        f"**Timeout**: `{summary['timeout_s']}s` (`[1T]` CPU-parity cap: `{summary['cpu_parity_1t_timeout_s']}s`)\n"
    )

    def _fmt(v: Optional[float], d: int = 4) -> str:
        return f"{v:.{d}f}" if v is not None else "—"

    def _render_block(title: str, agg: dict) -> None:
        lines.append(f"\n## {title}\n")
        ref = agg["ref_tool"]
        lines.append(
            f"| Tool | Status (ok/att/TO/err/skip) | e2e-Hom-F1 | e2e-NT-F1 | e2e-Cod-F1 | "
            f"e2e-TC-ge2-F1 | e2e-TC-Full-F1 | Disc-F1 | Exon-Tol-F1 | Splice-F1 (spliced) | "
            f"IntronFree FP | InFrame-F1 | FS-F1(d2) | KM Med (ms) | Peak RSS (MB) | "
            f"Δ vs {ref} [95% BCa CI] (n_j/n_i) | p_Holm (joint) | p_Holm (imp) |"
        )
        lines.append(
            "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |"
        )
        for tool, m in agg["metrics"].items():
            tag = f"`{tool}`" + (" *(oracle)*" if m["oracle_cds"] else "")
            st = f"{m['n_ok']}/{m['n_attempted']}/{m['n_timeout']}/{m['n_error']}/{m['n_skipped_mode']}"
            rss_mb = f"{m['max_peak_rss_kb'] / 1024.0:.1f}" if m["max_peak_rss_kb"] else "—"
            km = f"{m['km_median_wall_ms']:.0f}" if m["km_median_wall_ms"] is not None else ">TO"
            if_n = m.get("intron_free_n_loci", 0)
            if_fp = f"{m.get('intron_free_fp_introns', 0)} ({m.get('intron_free_fp_loci', 0)}/{if_n})" if if_n > 0 else "—"
            if tool == ref:
                delta_s, pj_s, pi_s = "*ref*", "—", "—"
            else:
                cmp = agg["vs_ref"].get(tool, {})
                md = cmp.get("mean_delta_joint")
                ci = cmp.get("bca_ci95_joint")
                nj = cmp.get("n_joint", 0)
                ni = cmp.get("n_imputed", 0)
                delta_s = (
                    f"{md:+.4f} [{ci[0]:+.3f},{ci[1]:+.3f}] ({nj}/{ni})"
                    if (md is not None and ci)
                    else f"— ({nj}/{ni})"
                )
                phj = cmp.get("holm_p2_joint")
                phi = cmp.get("holm_p2_rank_imputed")
                pj_s = f"{phj:.4g}" if phj is not None else "—"
                pi_s = f"{phi:.4g}" if phi is not None else "—"
            lines.append(
                f"| {tag} | {st} | {_fmt(m['mean_e2e_hom_sp_f1'])} | {_fmt(m['mean_e2e_nt_sp_f1'])} | "
                f"{_fmt(m['mean_e2e_codon_sp_f1'])} | {_fmt(m.get('mean_e2e_tc_ge2_f1'))} | "
                f"{_fmt(m.get('mean_e2e_tc_full_f1'))} | {_fmt(m['mean_disc_nt_f1'])} | "
                f"{_fmt(m['mean_exon_stop_tol_f1'])} | {_fmt(m['mean_splice_junction_f1'])} | "
                f"{if_fp} | {_fmt(m['mean_in_frame_codon_f1'])} | {_fmt(m['mean_fs_pos_f1_d2'])} | "
                f"{km} | {rss_mb} | {delta_s} | {pj_s} | {pi_s} |"
            )

    for tier_k, agg in summary.get("tiers", {}).items():
        _render_block(f"Tier {tier_k}", agg)

    if "deduplicated_overall" in summary:
        n_dedup = summary.get("n_deduplicated_families", 0)
        n_raw = len(summary.get("families", []))
        _render_block(
            f"Deduplicated Independent-Family Aggregate ({n_dedup} unique orthogroups from {n_raw} rows; strict worst-status)",
            summary["deduplicated_overall"],
        )

    if "ablations" in summary:
        _render_block("Component Ablation Study (vs A0_full)", summary["ablations"])

    if "tau_sweep" in summary:
        lines.append("\n## Operating-Point (τ) Pareto Frontier\n")
        lines.append(
            "| Config | n_ok | e2e-NT-Recall | e2e-NT-Prec | e2e-NT-F1 | e2e-Hom-F1 | "
            "e2e-TC-ge2-F1 | e2e-TC-Full-F1 | e2e-TC-Full (rec) |"
        )
        lines.append("| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |")
        for pt in summary["tau_sweep"]["points"]:
            lines.append(
                f"| `{pt['label']}` | {pt['n_ok']} | {_fmt(pt['mean_recall'])} | {_fmt(pt['mean_precision'])} | "
                f"{_fmt(pt['mean_f1'])} | {_fmt(pt['mean_hom_f1'])} | {_fmt(pt.get('mean_tc_ge2_f1'))} | "
                f"{_fmt(pt.get('mean_tc_full_f1'))} | {_fmt(pt['mean_tc_full'])} |"
            )

    return "\n".join(lines) + "\n"


# =============================================================================
# 10. Main CLI Entrypoint
# =============================================================================

def main() -> None:
    global CODEXA_V03_BIN, CODEXA_V02_BIN, CODEXA_V01_BIN, _RUST_SCORE_V2_SUPPORTED
    parser = argparse.ArgumentParser(
        description="CODEXA v0.3 fair unmasked benchmark runner with exact statistics."
    )
    parser.add_argument("--tiers", nargs="+", type=int, default=[1, 2, 3, 4, 5], help="Tiers to run (1-5)")
    parser.add_argument("--dev-cal", action="store_true", help="Run on benchmarks/dev_cal/ instead of test tiers")
    parser.add_argument("--heldout", action="store_true", help="Run on fresh held-out adversarial genomic benchmark (n=8)")
    parser.add_argument("--cal-struct-gamma", action="store_true", help="Calibrate --struct-gamma (0.0 vs 0.45) and presets on dev_cal")
    parser.add_argument("--ablations", action="store_true", help="Run CODEXA v0.3 component ablation matrix")
    parser.add_argument("--tau-sweep", action="store_true", help="Run --mea-tau Pareto Precision-Recall frontier sweep")
    parser.add_argument("--tools", nargs="+", default=None, help="Subset of tools to evaluate")
    parser.add_argument("--families", nargs="+", default=None, help="Optional subset of family names")
    parser.add_argument("--timeout", type=float, default=120.0, help="Wall-clock timeout (s) for [4T] tools")
    parser.add_argument(
        "--strict-wall-timeout", action="store_true",
        help="Apply identical wall timeout to [1T] tools instead of 4x CPU-time parity (up to 720s)",
    )
    parser.add_argument("--threads", type=int, default=4, help="Threads for multi-threaded tools (default: 4)")
    parser.add_argument("--v03-bin", type=Path, default=None, help="Override path to CODEXA v0.3 binary")
    parser.add_argument("--v02-bin", type=Path, default=None, help="Override path to frozen CODEXA v0.2 binary")
    parser.add_argument("--v01-bin", type=Path, default=None, help="Override path to frozen CODEXA v0.1 binary")
    parser.add_argument(
        "--out-json", type=Path, default=RES_DIR / "benchmark_v3_summary.json", help="Output JSON summary path"
    )
    parser.add_argument(
        "--out-md", type=Path, default=RES_DIR / "BENCHMARK_V3_REPORT.md", help="Output Markdown report path"
    )
    args = parser.parse_args()

    if args.v03_bin is not None:
        CODEXA_V03_BIN = args.v03_bin
        _RUST_SCORE_V2_SUPPORTED = None
    if args.v02_bin is not None:
        CODEXA_V02_BIN = args.v02_bin
    if args.v01_bin is not None:
        CODEXA_V01_BIN = args.v01_bin

    RES_DIR.mkdir(parents=True, exist_ok=True)
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_md.parent.mkdir(parents=True, exist_ok=True)

    cpu_parity_1t = args.timeout if args.strict_wall_timeout else min(args.timeout * 4.0, 720.0)
    fam_filter = set(args.families) if args.families else None
    families = load_families(args.tiers, args.dev_cal or args.cal_struct_gamma, fam_filter, heldout=args.heldout)
    if not families:
        print("No matching families found.", file=sys.stderr)
        sys.exit(1)

    scorer_name = "codexa_score_v2_1_rust" if _check_rust_score_v2() else "python_v2_1_fallback"
    print(
        f"[CODEXA Bench v3] families={len(families)} scorer={scorer_name} threads={args.threads} "
        f"timeout={args.timeout}s (1T_cap={cpu_parity_1t}s)",
        flush=True,
    )

    summary: Dict[str, Any] = {
        "schema_version": "codexa-bench-v3",
        "scorer": scorer_name,
        "threads": args.threads,
        "timeout_s": args.timeout,
        "cpu_parity_1t_timeout_s": cpu_parity_1t,
        "tiers": {},
        "families": [],
    }

    with tempfile.TemporaryDirectory(prefix="codexa_bench_v3_") as tmp_root_s:
        tmp_root = Path(tmp_root_s)

        # Mode 0: Dev-Cal Struct-Gamma & Preset Calibration
        if args.cal_struct_gamma:
            print("\n==================== DEV_CAL STRUCT-GAMMA CALIBRATION ====================", flush=True)
            cal_arms = [
                ("gamma_0.00_bal", ["--objective", "balanced", "--struct-gamma", "0.0"]),
                ("gamma_0.45_bal", ["--objective", "balanced", "--struct-gamma", "0.45"]),
                ("gamma_0.00_rec", ["--objective", "recall", "--struct-gamma", "0.0"]),
                ("gamma_0.45_rec", ["--objective", "recall", "--struct-gamma", "0.45"]),
                ("gamma_0.00_prec", ["--objective", "precision", "--struct-gamma", "0.0"]),
                ("gamma_0.45_prec", ["--objective", "precision", "--struct-gamma", "0.45"]),
            ]
            cal_rows = []
            for fam_info in families:
                ftd = tmp_root / f"cal_{fam_info['family']}"
                ftd.mkdir(parents=True, exist_ok=True)
                truth = prepare_family_truth(fam_info, ftd)
                row = {"tier": "dev_cal", "family": fam_info["family"], "tools": {}}
                for lbl, flags in cal_arms:
                    row["tools"][lbl] = run_codexa_variant(
                        CODEXA_V03_BIN, flags, fam_info, truth, ftd, args.threads, args.timeout, lbl
                    )
                cal_rows.append(row)
                g0 = extract_metric(row["tools"]["gamma_0.00_bal"], "e2e_hom_sp_f1")
                g45 = extract_metric(row["tools"]["gamma_0.45_bal"], "e2e_hom_sp_f1")
                print(
                    f"  dev_cal {fam_info['family']:20s} | gamma=0.00={g0:.4f} | gamma=0.45={g45:.4f} | diff={g0-g45:+.4f}",
                    flush=True,
                )
            summary["families"] = cal_rows
            summary["tiers"]["dev_cal"] = aggregate_rows(
                cal_rows, ref_tool="gamma_0.00_bal", primary_metric="e2e_hom_sp_f1"
            )

        # Mode 1: Ablation matrix
        elif args.ablations:
            print("\n==================== ABLATION MATRIX ====================", flush=True)
            ab_rows = []
            for fam_info in families:
                ftd = tmp_root / f"ab_{fam_info['tier']}_{fam_info['family']}"
                ftd.mkdir(parents=True, exist_ok=True)
                truth = prepare_family_truth(fam_info, ftd)
                row = {"tier": fam_info["tier"], "family": fam_info["family"], "tools": {}}
                for arm_id, flags, _desc in ABLATION_ARMS:
                    row["tools"][arm_id] = run_codexa_variant(
                        CODEXA_V03_BIN, flags, fam_info, truth, ftd, args.threads, args.timeout, arm_id
                    )
                ab_rows.append(row)
                a0 = extract_metric(row["tools"]["A0_full"], "e2e_hom_sp_f1")
                a7 = extract_metric(row["tools"]["A7_pass1_only"], "e2e_hom_sp_f1")
                print(
                    f"  T{fam_info['tier']} {fam_info['family']:24s} | A0_full={a0 if a0 is not None else 'ERR'} "
                    f"| A7_pass1={a7 if a7 is not None else 'ERR'}",
                    flush=True,
                )
            summary["families"] = ab_rows
            summary["ablations"] = aggregate_rows(ab_rows, ref_tool="A0_full", primary_metric="e2e_hom_sp_f1")

        # Mode 2: Tau Pareto frontier sweep
        elif args.tau_sweep:
            print("\n==================== TAU PARETO SWEEP ====================", flush=True)
            sweep_rows = []
            ref_baselines = [t for t in ("aa_mafft_linsi", "aa_muscle5", "fsa", "prank_codon")
                             if (args.tools is None or t in args.tools)]
            for fam_info in families:
                ftd = tmp_root / f"tau_{fam_info['tier']}_{fam_info['family']}"
                ftd.mkdir(parents=True, exist_ok=True)
                truth = prepare_family_truth(fam_info, ftd)
                row = {"tier": fam_info["tier"], "family": fam_info["family"], "tools": {}}
                for tau in TAU_SWEEP_GRID:
                    lbl = f"codexa_tau_{tau:.2f}"
                    row["tools"][lbl] = run_codexa_variant(
                        CODEXA_V03_BIN, ["--mea-tau", f"{tau:.2f}"],
                        fam_info, truth, ftd, args.threads, args.timeout, lbl,
                    )
                for btool in ref_baselines:
                    row["tools"][btool] = dispatch_tool(
                        btool, fam_info, truth, ftd, args.threads, args.timeout, cpu_parity_1t
                    )
                sweep_rows.append(row)
                t18 = extract_metric(row["tools"]["codexa_tau_0.18"], "e2e_nt_sp_f1")
                print(f"  T{fam_info['tier']} {fam_info['family']:24s} | tau=0.18 NT-F1={t18}", flush=True)
            labels = [f"codexa_tau_{t:.2f}" for t in TAU_SWEEP_GRID] + ref_baselines
            points = []
            for lbl in labels:
                ok_s = [r["tools"][lbl] for r in sweep_rows if r["tools"][lbl]["status"] == "ok"]
                def _avg(k: str) -> Optional[float]:
                    vs = [extract_metric(e, k) for e in ok_s]
                    vs = [v for v in vs if v is not None]
                    return round(sum(vs) / len(vs), 4) if vs else None
                points.append({
                    "label": lbl,
                    "n_ok": len(ok_s),
                    "mean_recall": _avg("e2e_nt_sp_recall"),
                    "mean_precision": _avg("e2e_nt_sp_precision"),
                    "mean_f1": _avg("e2e_nt_sp_f1"),
                    "mean_hom_f1": _avg("e2e_hom_sp_f1"),
                    "mean_tc_ge2_f1": _avg("e2e_tc_ge2_f1"),
                    "mean_tc_full_f1": _avg("e2e_tc_full_f1"),
                    "mean_tc_full": _avg("e2e_tc_full"),
                })
            summary["families"] = sweep_rows
            summary["tau_sweep"] = {"grid": TAU_SWEEP_GRID, "points": points}

        # Mode 3: Full Standard / Dev-Cal Benchmark Run
        else:
            tools = args.tools if args.tools else list(DEFAULT_TOOLS)
            all_rows = []
            for fam_info in families:
                ftd = tmp_root / f"t{fam_info['tier']}_{fam_info['family']}"
                ftd.mkdir(parents=True, exist_ok=True)
                truth = prepare_family_truth(fam_info, ftd)
                row = {
                    "tier": fam_info["tier"],
                    "family": fam_info["family"],
                    "canonical_root": canonical_family_root(fam_info["family"]),
                    "table": fam_info.get("table", 1),
                    "mode": fam_info.get("mode", "genomic"),
                    "n_seqs": truth["n_seqs"],
                    "tools": {},
                }
                for tool in tools:
                    row["tools"][tool] = dispatch_tool(
                        tool, fam_info, truth, ftd, args.threads, args.timeout, cpu_parity_1t
                    )
                all_rows.append(row)
                v3 = row["tools"].get("codexa_v0_3_0")
                v2 = row["tools"].get("codexa_v0_2_0")
                v1 = row["tools"].get("codexa_v0_1_0")
                def _s(entry: Optional[dict]) -> str:
                    if not entry:
                        return "—"
                    if entry["status"] != "ok":
                        return entry["status"].upper()
                    v = extract_metric(entry, "e2e_hom_sp_f1")
                    if v is None:
                        v = extract_metric(entry, "disc_nt_f1")
                        return f"D:{v:.4f}" if v is not None else "N/A"
                    return f"{v:.4f}"
                print(
                    f"  T{str(fam_info['tier']):7s} {fam_info['family']:24s} | "
                    f"v0.3={_s(v3):>8s} | v0.2={_s(v2):>8s} | v0.1={_s(v1):>8s}",
                    flush=True,
                )

            summary["families"] = all_rows
            ref_tool = (
                "codexa_v0_3_0"
                if "codexa_v0_3_0" in tools
                else ("codexa_v0_2_0" if "codexa_v0_2_0" in tools else tools[0])
            )
            tier_keys = sorted({str(r["tier"]) for r in all_rows})
            for tk in tier_keys:
                trows = [r for r in all_rows if str(r["tier"]) == tk]
                summary["tiers"][tk] = aggregate_rows(trows, ref_tool=ref_tool, primary_metric="e2e_hom_sp_f1")

            dedup_rows = build_deduplicated_rows(all_rows)
            summary["n_deduplicated_families"] = len(dedup_rows)
            summary["deduplicated_overall"] = aggregate_rows(
                dedup_rows, ref_tool=ref_tool, primary_metric="e2e_hom_sp_f1"
            )

    args.out_json.write_text(json.dumps(summary, indent=2))
    md_text = format_markdown_report(summary)
    args.out_md.write_text(md_text)
    print(f"\nSaved JSON -> {args.out_json}\nSaved Markdown -> {args.out_md}", flush=True)


if __name__ == "__main__":
    main()
