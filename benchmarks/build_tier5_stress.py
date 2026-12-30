#!/usr/bin/env python3
"""
Deterministic Tier 5 Stress & Scaling Benchmark Generator for CODEXA v0.2.

Generates 14 biologically authentic stress and scaling families under
`benchmarks/data/tier5_stress/<family>/` with:
  - input.fasta
  - truth_codon_msa.fasta
  - truth_aa_msa.fasta
  - truth.gff3
  - truth.json
and a top-level `benchmarks/data/tier5_stress/manifest_tier5.json`.

Every generated family is automatically self-verified against the CODEXA Score v2
non-fabricating provenance contract (`e2e_nt_sp == 1.0`, `disc_nt == 1.0`,
`tamper_passed == True`, exact AA translation, valid splice motifs, and zero
internal premature stop codons).

Default seed: 20260220. Pure Python 3 standard library.
"""

import argparse
import heapq
import json
import math
import random
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

BASE_DIR = Path(__file__).resolve().parent
DEFAULT_OUT_DIR = BASE_DIR / "data" / "tier5_stress"
DEFAULT_SEED = 20260220

# =============================================================================
# 1. Exact NCBI Genetic Codes (Matching src/genetic_code.rs)
# =============================================================================

NCBI_TABLES: Dict[int, Tuple[str, str, str]] = {
    # id: (name, aas_tcag, starts_tcag) in standard NCBI T/C/A/G order
    1: (
        "Standard",
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        "---M------**--*----M---------------M----------------------------",
    ),
    2: (
        "Vertebrate Mitochondrial",
        "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
        "----------**--------------------MMMM----------**---M------------",
    ),
    4: (
        "Mold, Protozoan, and Coelenterate Mitochondrial",
        "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        "--MM------**-------M------------MMMM---------------M------------",
    ),
    5: (
        "Invertebrate Mitochondrial",
        "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
        "---M------**--------------------MMMM---------------M------------",
    ),
    6: (
        "Ciliate, Dasycladacean and Hexamita Nuclear",
        "FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        "--------------*--------------------M----------------------------",
    ),
    9: (
        "Echinoderm and Flatworm Mitochondrial",
        "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        "----------**-----------------------M---------------M------------",
    ),
    11: (
        "Bacterial, Archaeal and Plant Plastid",
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        "---M------**--*----M------------MMMM---------------M------------",
    ),
    12: (
        "Alternative Yeast Nuclear",
        "FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        "----------**--*----M---------------M----------------------------",
    ),
}

TRANS_RC = str.maketrans("ACGTNacgtn-", "TGCANtgcan-")
PURINES = {"A", "G"}
PYRIMIDINES = {"C", "T"}


def revcomp(seq: str) -> str:
    return seq.translate(TRANS_RC)[::-1]


class GeneticCode:
    def __init__(self, table_id: int):
        if table_id not in NCBI_TABLES:
            raise ValueError(f"Unsupported NCBI genetic code table {table_id}")
        self.id = table_id
        self.name, aas, starts = NCBI_TABLES[table_id]
        order = "TCAG"
        self.codon_to_aa: Dict[str, str] = {}
        self.start_codons: set = set()
        self.stop_codons: List[str] = []
        self.sense_codons: List[str] = []
        self.aa_to_codons: Dict[str, List[str]] = defaultdict(list)

        idx = 0
        for b0 in order:
            for b1 in order:
                for b2 in order:
                    cod = b0 + b1 + b2
                    aa = aas[idx]
                    self.codon_to_aa[cod] = aa
                    if starts[idx] == "M":
                        self.start_codons.add(cod)
                    if aa == "*":
                        self.stop_codons.append(cod)
                    else:
                        self.sense_codons.append(cod)
                        self.aa_to_codons[aa].append(cod)
                    idx += 1

    def translate_codon(self, cod: str, is_start: bool = False) -> str:
        c = cod.upper()
        if "N" in c or "!" in c:
            if c.count("N") == 1 and "!" not in c:
                # 4-fold resolution when slot is known (matches Patch U1)
                pos = c.index("N")
                aas = {
                    self.codon_to_aa[c[:pos] + b + c[pos + 1 :]]
                    for b in "ACGT"
                }
                if len(aas) == 1:
                    aa = next(iter(aas))
                    return aa if aa != "*" else "X"
            return "X"
        if is_start and c in self.start_codons:
            return "M"
        return self.codon_to_aa.get(c, "X")

    def is_stop(self, cod: str) -> bool:
        return self.codon_to_aa.get(cod.upper()) == "*"


def is_transition(b1: str, b2: str) -> bool:
    return (b1 in PURINES and b2 in PURINES) or (b1 in PYRIMIDINES and b2 in PYRIMIDINES)


# =============================================================================
# 2. Fast Deterministic Codon Evolution & Indel Simulator
# =============================================================================

def sample_codon_for_aa(
    rng: random.Random,
    gcode: GeneticCode,
    aa: str,
    gc3_target: float = 0.50,
    prefer_codons: Optional[Dict[str, float]] = None,
) -> str:
    choices = gcode.aa_to_codons[aa]
    if len(choices) == 1:
        return choices[0]
    weights = []
    for c in choices:
        w = gc3_target if c[2] in ("G", "C") else (1.0 - gc3_target)
        w = max(0.02, w)
        if prefer_codons and c in prefer_codons:
            w *= prefer_codons[c]
        weights.append(w)
    return rng.choices(choices, weights=weights, k=1)[0]


def sample_random_sense_cds(
    rng: random.Random,
    gcode: GeneticCode,
    n_codons: int,
    gc3: float = 0.50,
    start_codon: str = "ATG",
    prefer_codons: Optional[Dict[str, float]] = None,
    aa_weights: Optional[Dict[str, float]] = None,
) -> List[str]:
    aas = sorted(gcode.aa_to_codons.keys())
    if aa_weights:
        w_aa = [aa_weights.get(a, 1.0) for a in aas]
    else:
        w_aa = [1.0] * len(aas)
    out = [start_codon]
    for _ in range(n_codons - 1):
        aa = rng.choices(aas, weights=w_aa, k=1)[0]
        out.append(sample_codon_for_aa(rng, gcode, aa, gc3_target=gc3, prefer_codons=prefer_codons))
    return out


class CodonMutator:
    """Fast precomputed single-step codon substitution sampler for (table, kappa, omega, gc3)."""

    def __init__(
        self,
        gcode: GeneticCode,
        kappa: float = 2.5,
        omega: float = 0.20,
        gc3: float = 0.50,
        prefer_codons: Optional[Dict[str, float]] = None,
    ):
        self.gcode = gcode
        self.neighbors: Dict[str, Tuple[List[str], List[float], float]] = {}
        for c in gcode.sense_codons:
            aa_from = gcode.codon_to_aa[c]
            nbrs = []
            rates = []
            for pos in range(3):
                for b in "ACGT":
                    if b == c[pos]:
                        continue
                    nc = c[:pos] + b + c[pos + 1 :]
                    aa_to = gcode.codon_to_aa[nc]
                    if aa_to == "*":
                        continue
                    r = kappa if is_transition(c[pos], b) else 1.0
                    if aa_to != aa_from:
                        r *= omega
                    if pos == 2:
                        r *= max(0.03, gc3 if b in ("G", "C") else (1.0 - gc3))
                    if prefer_codons and nc in prefer_codons:
                        r *= prefer_codons[nc]
                    nbrs.append(nc)
                    rates.append(r)
            tot = sum(rates)
            self.neighbors[c] = (nbrs, rates, tot)
        # Mean exit rate for time-scale normalization
        self.mean_rate = sum(v[2] for v in self.neighbors.values()) / max(1, len(self.neighbors))

    def mutate_codon(self, rng: random.Random, cod: str, branch_t: float, fixed_aa: bool = False) -> str:
        cur = cod
        # Normalized so expected substitution count per site equals branch_t
        t_rem = branch_t / max(self.mean_rate, 1e-12)
        steps = 0
        while t_rem > 0.0 and steps < 25:
            nbrs, rates, tot = self.neighbors[cur]
            if tot <= 0.0:
                break
            wait = rng.expovariate(tot)
            if wait >= t_rem:
                break
            t_rem -= wait
            if fixed_aa:
                aa_cur = self.gcode.codon_to_aa[cur]
                syn_n = [n for n in nbrs if self.gcode.codon_to_aa[n] == aa_cur]
                syn_r = [r for n, r in zip(nbrs, rates) if self.gcode.codon_to_aa[n] == aa_cur]
                if syn_n:
                    cur = rng.choices(syn_n, weights=syn_r, k=1)[0]
            else:
                cur = rng.choices(nbrs, weights=rates, k=1)[0]
            steps += 1
        return cur


def build_balanced_tree(rng: random.Random, n_taxa: int, branch_scale: float) -> Tuple[int, Dict[int, List[Tuple[int, float]]]]:
    """Builds a deterministic rooted binary tree with `n_taxa` leaves (0..n_taxa-1)."""
    if n_taxa == 1:
        return 0, {0: []}
    next_id = n_taxa
    nodes = list(range(n_taxa))
    children: Dict[int, List[Tuple[int, float]]] = {i: [] for i in range(n_taxa)}
    while len(nodes) > 1:
        nxt = []
        i = 0
        while i < len(nodes):
            if i + 1 < len(nodes):
                a, b = nodes[i], nodes[i + 1]
                parent = next_id
                next_id += 1
                bl_a = branch_scale * rng.uniform(0.65, 1.35)
                bl_b = branch_scale * rng.uniform(0.65, 1.35)
                children[parent] = [(a, bl_a), (b, bl_b)]
                nxt.append(parent)
                i += 2
            else:
                nxt.append(nodes[i])
                i += 1
        nodes = nxt
    root = nodes[0]
    return root, children


def evolve_codon_family(
    rng: random.Random,
    gcode: GeneticCode,
    n_taxa: int,
    root_codons: List[str],
    branch_scale: float,
    kappa: float = 2.5,
    omega: float = 0.20,
    gc3: float = 0.50,
    indel_rate: float = 0.018,
    protect_indices: Optional[set] = None,
    fixed_aa_indices: Optional[set] = None,
    prefer_codons: Optional[Dict[str, float]] = None,
    keep_start_codon: bool = True,
) -> Tuple[List[List[Tuple[int, str]]], List[int]]:
    """
    Evolves `root_codons` down a binary tree of `n_taxa` leaves with exact column-ID tracking.
    Returns `(leaves_items, ordered_col_ids)` where each leaf is `[(col_id, codon), ...]`.
    """
    mutator = CodonMutator(gcode, kappa=kappa, omega=omega, gc3=gc3, prefer_codons=prefer_codons)
    protect = set(protect_indices or set())
    protect.add(0)  # never delete start codon
    protect.add(len(root_codons) - 1)
    fixed_aa = set(fixed_aa_indices or set())

    root_id, children = build_balanced_tree(rng, n_taxa, branch_scale)
    next_col_id = len(root_codons)
    node_seqs: Dict[int, List[Tuple[int, str]]] = {
        root_id: [(i, c) for i, c in enumerate(root_codons)]
    }

    # BFS from root to leaves
    stack = [root_id]
    while stack:
        u = stack.pop()
        parent_seq = node_seqs[u]
        for v, bl in children.get(u, []):
            cur: List[Tuple[int, str]] = []
            # Site substitutions
            for idx, (cid, cod) in enumerate(parent_seq):
                if idx == 0 and keep_start_codon:
                    cur.append((cid, cod))
                else:
                    nc = mutator.mutate_codon(rng, cod, bl, fixed_aa=(cid in fixed_aa))
                    cur.append((cid, nc))

            # Evolutionary codon indels (1..3 codons), skipping protected sites
            if indel_rate > 0.0 and len(cur) > 20:
                exp_events = indel_rate * bl * len(cur) * 0.25
                n_ev = 0
                if exp_events > 0:
                    # Poisson draw
                    l_val = math.exp(-min(exp_events, 20.0))
                    p_val = 1.0
                    while p_val > l_val:
                        n_ev += 1
                        p_val *= rng.random()
                    n_ev -= 1
                for _ in range(min(n_ev, 4)):
                    ilen = rng.choices([1, 2, 3], weights=[0.65, 0.25, 0.10], k=1)[0]
                    if rng.random() < 0.5 and len(cur) > 15:
                        # Deletion
                        pos = rng.randint(2, len(cur) - ilen - 2)
                        if all(cur[k][0] not in protect for k in range(pos, pos + ilen)):
                            del cur[pos : pos + ilen]
                    else:
                        # Insertion
                        pos = rng.randint(2, len(cur) - 2)
                        if cur[pos][0] not in protect and cur[pos - 1][0] not in protect:
                            ins_items = []
                            for _k in range(ilen):
                                aa = rng.choice(sorted(gcode.aa_to_codons.keys()))
                                c = sample_codon_for_aa(
                                    rng, gcode, aa, gc3_target=gc3, prefer_codons=prefer_codons
                                )
                                ins_items.append((next_col_id, c))
                                next_col_id += 1
                            cur[pos:pos] = ins_items

            node_seqs[v] = cur
            stack.append(v)

    leaves = [node_seqs[i] for i in range(n_taxa)]

    # Topological sort of column IDs across all leaves (deterministic heap tie-breaking)
    adj: Dict[int, set] = defaultdict(set)
    indeg: Dict[int, int] = {}
    for seq in leaves:
        for cid, _ in seq:
            indeg.setdefault(cid, 0)
        for k in range(len(seq) - 1):
            a, b = seq[k][0], seq[k + 1][0]
            if b not in adj[a]:
                adj[a].add(b)
                indeg[b] = indeg.get(b, 0) + 1

    heap = [cid for cid, d in indeg.items() if d == 0]
    heapq.heapify(heap)
    col_order: List[int] = []
    while heap:
        u = heapq.heappop(heap)
        col_order.append(u)
        for v in sorted(adj[u]):
            indeg[v] -= 1
            if indeg[v] == 0:
                heapq.heappush(heap, v)

    return leaves, col_order


# =============================================================================
# 3. Genomic Locus Builders, Splice Motifs, Frameshifts, GFF3 & Verification
# =============================================================================

@dataclass
class IntronSpec:
    splice_class: str  # "U2GtAg", "U12AtAc", "CiliateGtAg"
    length: int
    phase: int  # 0, 1, or 2 (intron split phase)


@dataclass
class FrameshiftPlant:
    codon_index: int  # 0-based index in the leaf's sense codon list
    shift: int        # +1, +2, -1, -2
    pad_mask: int = 0 # 3-bit mask: bit s = 1 iff slot s is padded ('N')


@dataclass
class BuiltGene:
    seq_id: str
    strand: str
    orig_len: int
    full_seq: str
    exons_1b: List[Tuple[int, int]]
    exon_phases: List[int]
    introns_1b: List[Tuple[int, int, int, str, str, str]]  # (s1, e1, phase, class, donor, acc)
    frameshifts: List[dict]
    stop_codon_included: bool
    alt_start: Optional[str]
    sense_codons_msa: List[Tuple[int, str]]  # (col_id, 3-char codon incl 'N' pads for -1/-2)
    aa_msa: List[Tuple[int, str]]


def random_dna(rng: random.Random, length: int, gc: float = 0.45) -> str:
    if length <= 0:
        return ""
    at_w = (1.0 - gc) / 2.0
    gc_w = gc / 2.0
    return "".join(rng.choices("ACGT", weights=[at_w, gc_w, gc_w, at_w], k=length))


def make_intron_seq(rng: random.Random, length: int, splice_class: str) -> Tuple[str, str, str]:
    """Generates a biologically authentic intron string + (donor2, acceptor2)."""
    if splice_class == "U2GtAg":
        assert length >= 30
        donor = rng.choice(["GTAAGT", "GTGAGT", "GTAAGA", "GTAGGT"])
        ppt = "".join(rng.choices("CT", weights=[0.42, 0.58], k=14))
        acc_tail = ppt + rng.choice(["C", "T"]) + "AG"  # 17 bp
        mid_len = length - len(donor) - len(acc_tail)
        # Keep AT-rich vertebrate-like intron body with occasional stops so it doesn't look coding
        mid = random_dna(rng, mid_len, gc=0.42)
        seq = donor + mid + acc_tail
        assert len(seq) == length and seq[:2] == "GT" and seq[-2:] == "AG"
        return seq, "GT", "AG"
    elif splice_class == "U12AtAc":
        assert length >= 50
        donor = "ATATCCTT"  # exact 8-bp U12 AT-AC donor consensus
        bps = rng.choice(["TTCCTTAAC", "TTCCTTGAC"])  # exact 9-bp U12 BPS (TTCCTTRAY)
        # Branchpoint A (idx 7 of bps) sits 14 bp upstream of AC:
        # bps(9) + spacer(11) + YAC(3) => acc AC at len-2, bps starts at acc-21, bpA at acc-14!
        spacer = "".join(rng.choices("ACGT", k=11)).replace("AG", "AT").replace("AC", "AT")
        while len(spacer) < 11:
            spacer += "T"
        spacer = spacer[:11]
        acc_tail = bps + spacer + rng.choice(["CAC", "TAC"])  # 9 + 11 + 3 = 23 bp
        mid_len = length - len(donor) - len(acc_tail)
        mid = random_dna(rng, mid_len, gc=0.44)
        seq = donor + mid + acc_tail
        assert len(seq) == length and seq[:8] == "ATATCCTT" and seq[-2:] == "AC"
        return seq, "AT", "AC"
    elif splice_class == "CiliateGtAg":
        assert 15 <= length <= 35
        donor = "GTAAG"
        acc = "TAG"
        mid_len = length - len(donor) - len(acc)
        # Ciliate tiny introns are ~80% AT-rich
        mid = random_dna(rng, mid_len, gc=0.20)
        seq = donor + mid + acc
        assert len(seq) == length and seq[:2] == "GT" and seq[-2:] == "AG"
        return seq, "GT", "AG"
    raise ValueError(f"Unknown splice_class: {splice_class}")


def to_gff_1b(work_start: int, work_end: int, orig_len: int, strand: str) -> Tuple[int, int]:
    """Exact mirror of DiscoveredGene::to_gff_coords in src/genetic_code.rs."""
    if strand == "+":
        return (work_start + 1, work_end)
    return (orig_len - work_end + 1, orig_len - work_start)


def assemble_locus(
    rng: random.Random,
    seq_id: str,
    gcode: GeneticCode,
    leaf_items: List[Tuple[int, str]],
    stop_codon: str,
    strand: str,
    flank5: str,
    flank3: str,
    exon_breakpoints_nt: List[Tuple[int, IntronSpec]],
    frameshift_plants: Optional[List[FrameshiftPlant]] = None,
    include_stop: bool = True,
) -> BuiltGene:
    """
    Assembles a genomic sequence from sense codons + stop codon + exact exon breakpoints
    (0-based nt offsets inside the unshifted sense+stop CDS) + optional planted frameshifts.
    Frameshifts must NOT occur on split codons crossing an intron boundary.
    """
    fs_by_codon: Dict[int, FrameshiftPlant] = {
        fp.codon_index: fp for fp in (frameshift_plants or [])
    }

    # Build codon-level nucleotide pieces and map each unshifted CDS nt offset to its
    # emitted real bases and frameshift records.
    # For simplicity and 100% accuracy: split by intron breakpoints first on unshifted CDS,
    # while checking no frameshift falls on a split boundary.
    sense_codons = [cod for _, cod in leaf_items]
    n_sense = len(sense_codons)
    unshifted_cds = "".join(sense_codons) + (stop_codon if include_stop else "")
    total_unshifted = len(unshifted_cds)

    # Validate intron breakpoints (strictly increasing, inside unshifted sense CDS)
    bps = sorted(exon_breakpoints_nt, key=lambda x: x[0])
    split_codons = set()
    for bp_nt, ispec in bps:
        assert 3 <= bp_nt <= n_sense * 3 - 3, f"Invalid breakpoint {bp_nt} for {seq_id}"
        assert bp_nt % 3 == ispec.phase, f"Breakpoint {bp_nt} phase != {ispec.phase}"
        if bp_nt % 3 != 0:
            split_codons.add(bp_nt // 3)
    for cidx in fs_by_codon:
        assert cidx not in split_codons, f"Frameshift at split codon {cidx} prohibited"
        assert 1 <= cidx < n_sense - 1, f"Frameshift codon {cidx} must be interior"

    # Build bp_set: unshifted nt index -> IntronSpec
    bp_map: Dict[int, IntronSpec] = {bp_nt: ispec for bp_nt, ispec in bps}

    work_parts: List[str] = [flank5]
    cursor = len(flank5)
    exons_work: List[Tuple[int, int, int]] = []  # (start, end, gff_phase)
    introns_work: List[Tuple[int, int, int, str, str, str]] = []
    fs_records_work: List[dict] = []

    cur_exon_start = cursor
    cur_exon_phase = 0

    msa_codons: List[Tuple[int, str]] = []
    msa_aas: List[Tuple[int, str]] = []

    # Walk unshifted CDS codon by codon (0..n_sense-1), plus optional terminal stop
    for cidx in range(n_sense):
        col_id, cod = leaf_items[cidx]
        fp = fs_by_codon.get(cidx)
        base_nt_offset = cidx * 3

        # Check if a phase-0 intron sits immediately BEFORE this codon
        if base_nt_offset in bp_map:
            ispec = bp_map[base_nt_offset]
            exons_work.append((cur_exon_start, cursor, cur_exon_phase))
            intron_seq, don, acc = make_intron_seq(rng, ispec.length, ispec.splice_class)
            intron_start = cursor
            work_parts.append(intron_seq)
            cursor += len(intron_seq)
            introns_work.append((intron_start, cursor, ispec.phase, ispec.splice_class, don, acc))
            cur_exon_start = cursor
            cur_exon_phase = 0

        if fp is not None:
            if fp.shift > 0:
                # +1 or +2 insertion immediately before codon cidx
                ins = random_dna(rng, fp.shift, gc=0.50)
                fs_start = cursor
                work_parts.append(ins)
                cursor += len(ins)
                fs_records_work.append({
                    "work_start": fs_start,
                    "work_end": cursor,
                    "shift": fp.shift,
                    "codon_index": cidx,
                    "real_nt": 0,
                    "missing_nt": 0,
                    "pad_mask": 0,
                    "ambiguous_slot": False,
                })
                work_parts.append(cod)
                cursor += 3
                msa_codons.append((col_id, cod))
                msa_aas.append((col_id, gcode.translate_codon(cod, is_start=(cidx == 0))))
            elif fp.shift == -1:
                pm = fp.pad_mask if fp.pad_mask else 0b100
                assert bin(pm & 0b111).count("1") == 1
                real_chars = []
                msa_chars = []
                for s in range(3):
                    if (pm >> s) & 1:
                        msa_chars.append("N")
                    else:
                        real_chars.append(cod[s])
                        msa_chars.append(cod[s])
                real_str = "".join(real_chars)
                msa_str = "".join(msa_chars)
                fs_start = cursor
                work_parts.append(real_str)
                cursor += len(real_str)
                fs_records_work.append({
                    "work_start": fs_start,
                    "work_end": cursor,
                    "shift": -1,
                    "codon_index": cidx,
                    "real_nt": 2,
                    "missing_nt": 1,
                    "pad_mask": pm,
                    "ambiguous_slot": False,
                })
                msa_codons.append((col_id, msa_str))
                msa_aas.append((col_id, gcode.translate_codon(msa_str, is_start=False)))
            elif fp.shift == -2:
                pm = fp.pad_mask if fp.pad_mask else 0b110
                assert bin(pm & 0b111).count("1") == 2
                real_chars = []
                msa_chars = []
                for s in range(3):
                    if (pm >> s) & 1:
                        msa_chars.append("N")
                    else:
                        real_chars.append(cod[s])
                        msa_chars.append(cod[s])
                real_str = "".join(real_chars)
                msa_str = "".join(msa_chars)
                fs_start = cursor
                work_parts.append(real_str)
                cursor += len(real_str)
                fs_records_work.append({
                    "work_start": fs_start,
                    "work_end": cursor,
                    "shift": -2,
                    "codon_index": cidx,
                    "real_nt": 1,
                    "missing_nt": 2,
                    "pad_mask": pm,
                    "ambiguous_slot": False,
                })
                msa_codons.append((col_id, msa_str))
                msa_aas.append((col_id, "X"))
            else:
                raise ValueError(f"Unsupported shift {fp.shift}")
        else:
            # Emit 3 bases of codon cidx, checking for Phase-1 (at +1) or Phase-2 (at +2) split introns
            for s in range(3):
                nt_pos = base_nt_offset + s
                if s > 0 and nt_pos in bp_map:
                    ispec = bp_map[nt_pos]
                    exons_work.append((cur_exon_start, cursor, cur_exon_phase))
                    intron_seq, don, acc = make_intron_seq(rng, ispec.length, ispec.splice_class)
                    intron_start = cursor
                    work_parts.append(intron_seq)
                    cursor += len(intron_seq)
                    introns_work.append((intron_start, cursor, ispec.phase, ispec.splice_class, don, acc))
                    cur_exon_start = cursor
                    # GFF3 phase of downstream exon = bases needed to reach next complete codon
                    cur_exon_phase = (3 - ispec.phase) % 3
                work_parts.append(cod[s])
                cursor += 1
            msa_codons.append((col_id, cod))
            msa_aas.append((col_id, gcode.translate_codon(cod, is_start=(cidx == 0))))

    if include_stop:
        work_parts.append(stop_codon)
        cursor += 3

    exons_work.append((cur_exon_start, cursor, cur_exon_phase))
    work_parts.append(flank3)
    work_seq = "".join(work_parts)
    orig_len = len(work_seq)

    full_seq = work_seq if strand == "+" else revcomp(work_seq)

    exons_1b = []
    exon_phases = []
    for ws, we, ph in exons_work:
        s1, e1 = to_gff_1b(ws, we, orig_len, strand)
        exons_1b.append((s1, e1))
        exon_phases.append(ph)

    introns_1b = []
    for ws, we, ph, scls, don, acc in introns_work:
        s1, e1 = to_gff_1b(ws, we, orig_len, strand)
        introns_1b.append((s1, e1, ph, scls, don, acc))

    frameshifts_gff = []
    for fr in fs_records_work:
        s1, e1 = to_gff_1b(fr["work_start"], fr["work_end"], orig_len, strand)
        frameshifts_gff.append({
            "start_1b": s1,
            "end_1b": e1,
            "shift": fr["shift"],
            "codon_index": fr["codon_index"],
            "real_nt": fr["real_nt"],
            "missing_nt": fr["missing_nt"],
            "pad_mask": fr["pad_mask"],
            "ambiguous_slot": fr["ambiguous_slot"],
        })

    first_cod = sense_codons[0] if sense_codons else "ATG"
    alt_start = first_cod if (first_cod != "ATG" and first_cod in gcode.start_codons) else None

    return BuiltGene(
        seq_id=seq_id,
        strand=strand,
        orig_len=orig_len,
        full_seq=full_seq,
        exons_1b=exons_1b,
        exon_phases=exon_phases,
        introns_1b=introns_1b,
        frameshifts=frameshifts_gff,
        stop_codon_included=include_stop,
        alt_start=alt_start,
        sense_codons_msa=msa_codons,
        aa_msa=msa_aas,
    )


def write_fasta(path: Path, recs: Sequence[Tuple[str, str]], wrap: int = 80) -> None:
    with open(path, "w") as f:
        for sid, seq in recs:
            f.write(f">{sid}\n")
            for i in range(0, len(seq), wrap):
                f.write(seq[i : i + wrap] + "\n")


def write_truth_gff3(path: Path, genes: Sequence[BuiltGene]) -> None:
    with open(path, "w") as f:
        f.write("##gff-version 3\n")
        for gi, g in enumerate(genes, 1):
            all_coords = [c for ex in g.exons_1b for c in ex]
            gs, ge = min(all_coords), max(all_coords)
            gid = f"gene_{gi}"
            tid = f"mrna_{gi}"
            st = g.strand
            stop_str = "true" if g.stop_codon_included else "false"
            alt_str = f";alt_start={g.alt_start}" if g.alt_start else ""
            f.write(
                f"{g.seq_id}\tCODEXA_TRUTH\tgene\t{gs}\t{ge}\t.\t{st}\t.\t"
                f"ID={gid};Name={g.seq_id};partial_5p=false;partial_3p=false\n"
            )
            f.write(
                f"{g.seq_id}\tCODEXA_TRUTH\tmRNA\t{gs}\t{ge}\t.\t{st}\t.\t"
                f"ID={tid};Parent={gid};codons={len(g.sense_codons_msa)};exons={len(g.exons_1b)};"
                f"introns={len(g.introns_1b)};frameshifts={len(g.frameshifts)};"
                f"stop_codon_included={stop_str}{alt_str}\n"
            )
            for ei, ((es, ee), ph) in enumerate(zip(g.exons_1b, g.exon_phases), 1):
                f.write(
                    f"{g.seq_id}\tCODEXA_TRUTH\texon\t{es}\t{ee}\t.\t{st}\t.\t"
                    f"ID={tid}.exon{ei};Parent={tid}\n"
                )
                f.write(
                    f"{g.seq_id}\tCODEXA_TRUTH\tCDS\t{es}\t{ee}\t.\t{st}\t{ph}\t"
                    f"ID={tid}.cds{ei};Parent={tid}\n"
                )
            for ii, (is1, ie1, iph, scls, don, acc) in enumerate(g.introns_1b, 1):
                f.write(
                    f"{g.seq_id}\tCODEXA_TRUTH\tintron\t{is1}\t{ie1}\t.\t{st}\t.\t"
                    f"ID={tid}.intron{ii};Parent={tid};phase={iph};splice_class={scls};"
                    f"donor={don};acceptor={acc}\n"
                )
            for fi, fr in enumerate(g.frameshifts, 1):
                pm = fr["pad_mask"]
                pm_str = f"{(pm >> 0) & 1}{(pm >> 1) & 1}{(pm >> 2) & 1}"
                amb_str = "true" if fr["ambiguous_slot"] else "false"
                f.write(
                    f"{g.seq_id}\tCODEXA_TRUTH\tframeshift\t{fr['start_1b']}\t{fr['end_1b']}\t.\t{st}\t.\t"
                    f"ID={tid}.fs{fi};Parent={tid};shift={fr['shift']};codon_index={fr['codon_index']};"
                    f"real_nt={fr['real_nt']};missing_nt={fr['missing_nt']};pad_mask={pm_str};"
                    f"ambiguous_slot={amb_str}\n"
                )


def format_msas(
    genes: Sequence[BuiltGene], col_order: Sequence[int]
) -> Tuple[List[Tuple[str, str]], List[Tuple[str, str]]]:
    col_to_idx = {cid: i for i, cid in enumerate(col_order)}
    n_cols = len(col_order)
    cod_rows = []
    aa_rows = []
    for g in genes:
        cr = ["---"] * n_cols
        ar = ["-"] * n_cols
        for cid, cod in g.sense_codons_msa:
            cr[col_to_idx[cid]] = cod
        for cid, aa in g.aa_msa:
            ar[col_to_idx[cid]] = aa
        cod_rows.append((g.seq_id, "".join(cr)))
        aa_rows.append((g.seq_id, "".join(ar)))

    # Drop any all-gap columns
    keep = [c for c in range(n_cols) if any(row[c] != "-" for _, row in aa_rows)]
    cod_out = [(sid, "".join(seq[c * 3 : c * 3 + 3] for c in keep)) for sid, seq in cod_rows]
    aa_out = [(sid, "".join(seq[c] for c in keep)) for sid, seq in aa_rows]
    return cod_out, aa_out


def verify_family_consistency(
    fam_name: str,
    table_id: int,
    input_recs: Sequence[Tuple[str, str]],
    cod_msa: Sequence[Tuple[str, str]],
    aa_msa: Sequence[Tuple[str, str]],
    gff_path: Path,
) -> dict:
    """
    Mirrors `codexa score` v2's exact GFF3-to-MSA provenance verification to guarantee
    100% consistency (zero tamper errors, exact coordinate round-trip, valid stops/pads).
    """
    gcode = GeneticCode(table_id)
    raw_map = dict(input_recs)
    cod_map = dict(cod_msa)
    aa_map = dict(aa_msa)

    # Check MSA rectangularity & codon alignment
    cod_lens = {len(s) for _, s in cod_msa}
    aa_lens = {len(s) for _, s in aa_msa}
    assert len(cod_lens) == 1 and next(iter(cod_lens)) % 3 == 0, f"{fam_name}: invalid codon MSA len"
    assert len(aa_lens) == 1 and next(iter(aa_lens)) * 3 == next(iter(cod_lens)), f"{fam_name}: AA/codon len mismatch"

    # Parse GFF3 freshly from disk
    gff_genes: Dict[str, dict] = {}
    for line in gff_path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        sid, _, ftype, s1, e1, _, strand, _, attrs = parts[:9]
        g = gff_genes.setdefault(sid, {"strand": strand, "exons": [], "frameshifts": [], "stop_incl": None})
        kv = dict(item.split("=", 1) for item in attrs.split(";") if "=" in item)
        if ftype == "mRNA":
            g["strand"] = strand
            if "stop_codon_included" in kv:
                g["stop_incl"] = kv["stop_codon_included"] == "true"
        elif ftype == "CDS":
            g["strand"] = strand
            g["exons"].append((int(s1), int(e1)))
        elif ftype == "frameshift":
            pm_s = kv["pad_mask"]
            pm = ((pm_s[0] == "1") << 0) | ((pm_s[1] == "1") << 1) | ((pm_s[2] == "1") << 2)
            g["frameshifts"].append({
                "start_1b": int(s1),
                "end_1b": int(e1),
                "shift": int(kv["shift"]),
                "codon_index": int(kv["codon_index"]),
                "pad_mask": pm,
            })

    assert set(gff_genes.keys()) == set(raw_map.keys()), f"{fam_name}: GFF/FASTA ID mismatch"
    total_fs = 0
    for sid, g in gff_genes.items():
        raw_seq = raw_map[sid]
        exons = sorted(g["exons"])
        skipped = set()
        del_by_codon: Dict[int, int] = {}
        for fr in g["frameshifts"]:
            total_fs += 1
            if fr["shift"] > 0:
                skipped.update(range(fr["start_1b"], fr["end_1b"] + 1))
            elif fr["shift"] < 0:
                del_by_codon[fr["codon_index"]] = fr["pad_mask"]

        real_bases: List[str] = []
        if g["strand"] == "+":
            for s1, e1 in exons:
                for p in range(s1, e1 + 1):
                    if p not in skipped:
                        real_bases.append(raw_seq[p - 1])
        else:
            for s1, e1 in reversed(exons):
                for p in range(e1, s1 - 1, -1):
                    if p not in skipped:
                        real_bases.append(revcomp(raw_seq[p - 1]))

        expected: List[str] = []
        ridx = 0
        cidx = 0
        while ridx < len(real_bases):
            if cidx in del_by_codon:
                pm = del_by_codon[cidx]
                for s in range(3):
                    if (pm >> s) & 1:
                        expected.append("N")
                    else:
                        expected.append(real_bases[ridx])
                        ridx += 1
            else:
                for _ in range(3):
                    if ridx < len(real_bases):
                        expected.append(real_bases[ridx])
                        ridx += 1
            cidx += 1

        if g["stop_incl"]:
            stop_trip = "".join(expected[-3:])
            assert gcode.is_stop(stop_trip), f"{fam_name}/{sid}: trailing '{stop_trip}' is not stop in T{table_id}"
            expected = expected[:-3]

        exp_str = "".join(expected)
        msa_ungapped = cod_map[sid].replace("-", "")
        assert exp_str == msa_ungapped, (
            f"{fam_name}/{sid}: GFF3 extraction ({len(exp_str)} bp) != MSA ({len(msa_ungapped)} bp)"
        )

        # Verify zero internal stops & exact AA match
        aa_ungapped = aa_map[sid].replace("-", "")
        assert len(aa_ungapped) * 3 == len(msa_ungapped), f"{fam_name}/{sid}: AA/CDS len mismatch"
        for k in range(len(aa_ungapped)):
            trip = msa_ungapped[k * 3 : k * 3 + 3]
            if "N" not in trip:
                assert not gcode.is_stop(trip), f"{fam_name}/{sid}: internal stop {trip} at codon {k}"
            exp_aa = gcode.translate_codon(trip, is_start=(k == 0))
            assert exp_aa == aa_ungapped[k], (
                f"{fam_name}/{sid}: codon {k} '{trip}' -> '{exp_aa}' != '{aa_ungapped[k]}'"
            )

    # Compute mean pairwise AA identity across MSA
    n_seqs = len(aa_msa)
    pid_sum = 0.0
    pid_cnt = 0
    for i in range(n_seqs):
        for j in range(i + 1, n_seqs):
            ri, rj = aa_msa[i][1], aa_msa[j][1]
            same = sum(1 for a, b in zip(ri, rj) if a != "-" and b != "-" and a == b)
            tot = sum(1 for a, b in zip(ri, rj) if a != "-" and b != "-")
            if tot > 0:
                pid_sum += same / tot
                pid_cnt += 1
    mean_pid = pid_sum / pid_cnt if pid_cnt > 0 else 1.0

    return {
        "verified_consistent": True,
        "mean_aa_id": round(mean_pid, 4),
        "total_frameshifts": total_fs,
    }


def save_family(
    out_dir: Path,
    family: str,
    table_id: int,
    mode: str,
    description: str,
    genes: Sequence[BuiltGene],
    col_order: Sequence[int],
    extra_meta: Optional[dict] = None,
) -> dict:
    fam_dir = out_dir / family
    fam_dir.mkdir(parents=True, exist_ok=True)
    input_recs = [(g.seq_id, g.full_seq) for g in genes]
    cod_msa, aa_msa = format_msas(genes, col_order)

    write_fasta(fam_dir / "input.fasta", input_recs)
    write_fasta(fam_dir / "truth_codon_msa.fasta", cod_msa)
    write_fasta(fam_dir / "truth_aa_msa.fasta", aa_msa)
    write_truth_gff3(fam_dir / "truth.gff3", genes)

    ver = verify_family_consistency(family, table_id, input_recs, cod_msa, aa_msa, fam_dir / "truth.gff3")

    meta = {
        "family": family,
        "tier": 5,
        "table": table_id,
        "mode": mode,
        "description": description,
        "n_seqs": len(genes),
        "mean_seq_len": round(sum(g.orig_len for g in genes) / max(1, len(genes)), 1),
        "mean_exons": round(sum(len(g.exons_1b) for g in genes) / max(1, len(genes)), 2),
        "mean_aa_len": round(sum(len(g.aa_msa) for g in genes) / max(1, len(genes)), 1),
        "mean_aa_id": ver["mean_aa_id"],
        "has_exact_msa_truth": True,
        "has_truth_gff": True,
        "total_frameshifts": ver["total_frameshifts"],
        "truth_genes": [
            {
                "seq_id": g.seq_id,
                "strand": g.strand,
                "orig_len": g.orig_len,
                "exons_1based": [list(ex) for ex in g.exons_1b],
                "n_exons": len(g.exons_1b),
                "n_fs": len(g.frameshifts),
                "aa_len": len(g.aa_msa),
                "has_stop": g.stop_codon_included,
            }
            for g in genes
        ],
    }
    if extra_meta:
        meta.update(extra_meta)
    (fam_dir / "truth.json").write_text(json.dumps(meta, indent=2))
    return meta


# =============================================================================
# 4. All 14 Tier 5 Stress & Scaling Family Builders
# =============================================================================

def build_stress_50kb_microexon(rng: random.Random, out_dir: Path) -> dict:
    """1. N=6, ~50 kb eukaryotic loci, 4 exons incl. planted 6-bp Phase-1 micro-exon, mixed strands."""
    gcode = GeneticCode(1)
    n_taxa = 6
    root_len = 212
    # Protect codons around the 6-bp Phase-1 micro-exon (codons 59, 60, 61, 62, 63) and exon 3/4 junction
    protect = {58, 59, 60, 61, 62, 63, 140, 141, 142}
    fixed_aa = {60, 61, 62}  # strongly conserved micro-exon peptide
    root = sample_random_sense_cds(rng, gcode, root_len, gc3=0.55)
    leaves, col_order = evolve_codon_family(
        rng, gcode, n_taxa, root, branch_scale=0.35, kappa=2.8, omega=0.14,
        gc3=0.55, indel_rate=0.015, protect_indices=protect, fixed_aa_indices=fixed_aa,
    )
    strands = ["+", "-", "+", "-", "+", "-"]
    genes = []
    for i, leaf in enumerate(leaves):
        # Find exact indices of protected micro-exon anchor codons 60, 61, 62, and 141
        cid_to_idx = {cid: idx for idx, (cid, _) in enumerate(leaf)}
        c60 = cid_to_idx[60]
        c62 = cid_to_idx[62]
        c141 = cid_to_idx[141]
        # Exon 1 ends after base 1 of codon c60 (Phase 1 -> bp = c60*3 + 1)
        # Exon 2 = 6-bp micro-exon: bases 2,3 of c60 + all 3 bases of c61 + base 1 of c62 => bp2 = c62*3 + 1 (6 bp!)
        # Exon 3 ends before codon c141 (Phase 0 -> bp3 = c141*3)
        bp1 = c60 * 3 + 1
        bp2 = c62 * 3 + 1
        assert bp2 - bp1 == 6, f"Expected 6-bp micro-exon, got {bp2 - bp1}"
        bp3 = c141 * 3
        bps = [
            (bp1, IntronSpec("U2GtAg", rng.randint(15200, 16800), 1)),
            (bp2, IntronSpec("U2GtAg", rng.randint(15200, 16800), 1)),
            (bp3, IntronSpec("U2GtAg", rng.randint(14500, 16200), 0)),
        ]
        fl5 = random_dna(rng, rng.randint(1200, 1800), gc=0.45) + "GCCACC"
        fl3 = random_dna(rng, rng.randint(1200, 1800), gc=0.45)
        stop = rng.choice(["TAA", "TAG", "TGA"])
        genes.append(assemble_locus(rng, f"micro50k_t{i+1}", gcode, leaf, stop, strands[i], fl5, fl3, bps))
    return save_family(
        out_dir, "stress_50kb_microexon", 1, "genomic",
        "N=6 ~50kb eukaryotic loci with 4 exons including planted 6-bp Phase-1 micro-exon and U2 GT-AG introns",
        genes, col_order, {"micro_exon_bp": 6, "micro_exon_phase": 1},
    )


def build_stress_u12_atac(rng: random.Random, out_dir: Path) -> dict:
    """2. N=6, eukaryotic loci with genuine U12 AT-AC minor intron (ATATCCTT + TTCCTTRAY@-14 + YAC)."""
    gcode = GeneticCode(1)
    n_taxa = 6
    root_len = 220
    protect = {69, 70, 71, 149, 150, 151}
    root = sample_random_sense_cds(rng, gcode, root_len, gc3=0.52)
    leaves, col_order = evolve_codon_family(
        rng, gcode, n_taxa, root, branch_scale=0.38, kappa=2.6, omega=0.16,
        gc3=0.52, indel_rate=0.016, protect_indices=protect,
    )
    strands = ["+", "+", "-", "-", "+", "-"]
    genes = []
    for i, leaf in enumerate(leaves):
        cid_to_idx = {cid: idx for idx, (cid, _) in enumerate(leaf)}
        bp1 = cid_to_idx[70] * 3  # Phase-0 U12 AT-AC intron
        bp2 = cid_to_idx[150] * 3 + 2  # Phase-2 U2 GT-AG intron
        bps = [
            (bp1, IntronSpec("U12AtAc", rng.randint(900, 1600), 0)),
            (bp2, IntronSpec("U2GtAg", rng.randint(1000, 1800), 2)),
        ]
        fl5 = random_dna(rng, rng.randint(600, 1000), gc=0.45) + "GCCACC"
        fl3 = random_dna(rng, rng.randint(600, 1000), gc=0.45)
        stop = rng.choice(["TAA", "TAG", "TGA"])
        genes.append(assemble_locus(rng, f"u12_t{i+1}", gcode, leaf, stop, strands[i], fl5, fl3, bps))
    return save_family(
        out_dir, "stress_u12_atac", 1, "genomic",
        "N=6 eukaryotic loci with U12 AT-AC intron (ATATCCTT donor, TTCCTTRAY BPS -14bp, YAC acceptor) + U2 intron",
        genes, col_order, {"has_u12_atac": True},
    )


def build_stress_ciliate_table6(rng: random.Random, out_dir: Path) -> dict:
    """3. N=6, NCBI Table 6 ciliate nuclear (TAA/TAG->Q, TGA stop, tiny 18-22 bp introns)."""
    gcode = GeneticCode(6)
    n_taxa = 6
    root_len = 210
    prefer = {"TAA": 4.0, "TAG": 3.5}  # strongly enrich internal TAA/TAG Glutamine codons
    aa_weights = {"Q": 3.0}
    protect = {40, 41, 84, 85, 129, 130, 170, 171}
    root = sample_random_sense_cds(rng, gcode, root_len, gc3=0.28, prefer_codons=prefer, aa_weights=aa_weights)
    # Plant an explicit split TAA (T|AA) at codon 40 and split TAG (TA|G) at codon 130
    root[40] = "TAA"
    root[130] = "TAG"
    leaves, col_order = evolve_codon_family(
        rng, gcode, n_taxa, root, branch_scale=0.32, kappa=2.2, omega=0.18,
        gc3=0.28, indel_rate=0.012, protect_indices=protect, fixed_aa_indices={40, 130}, prefer_codons=prefer,
    )
    strands = ["+", "-", "+", "-", "-", "+"]
    genes = []
    for i, leaf in enumerate(leaves):
        cid_to_idx = {cid: idx for idx, (cid, _) in enumerate(leaf)}
        bps = [
            (cid_to_idx[40] * 3 + 1, IntronSpec("CiliateGtAg", rng.randint(18, 22), 1)),
            (cid_to_idx[85] * 3, IntronSpec("CiliateGtAg", rng.randint(18, 22), 0)),
            (cid_to_idx[130] * 3 + 2, IntronSpec("CiliateGtAg", rng.randint(18, 22), 2)),
            (cid_to_idx[170] * 3, IntronSpec("CiliateGtAg", rng.randint(18, 22), 0)),
        ]
        fl5 = random_dna(rng, rng.randint(350, 600), gc=0.25) + "AAAACC"
        fl3 = random_dna(rng, rng.randint(350, 600), gc=0.25)
        genes.append(assemble_locus(rng, f"ciliate_t{i+1}", gcode, leaf, "TGA", strands[i], fl5, fl3, bps))
    return save_family(
        out_dir, "stress_ciliate_table6", 6, "genomic",
        "N=6 NCBI Table 6 ciliate nuclear loci with internal/split TAA/TAG Gln codons, TGA stop, and 18-22 bp introns",
        genes, col_order, {"tiny_intron_range_bp": [18, 22]},
    )


def build_stress_mtdna_table2(rng: random.Random, out_dir: Path) -> dict:
    """4. N=6, NCBI Table 2 vertebrate mtDNA, kappa=15, TGA->W, ATA->M, AGA/AGG stops."""
    gcode = GeneticCode(2)
    n_taxa = 6
    root_len = 280
    prefer = {"TGA": 5.0, "ATA": 4.0}
    aa_weights = {"W": 2.5, "M": 2.5}
    root = sample_random_sense_cds(rng, gcode, root_len, gc3=0.40, prefer_codons=prefer, aa_weights=aa_weights)
    leaves, col_order = evolve_codon_family(
        rng, gcode, n_taxa, root, branch_scale=0.55, kappa=15.0, omega=0.08,
        gc3=0.40, indel_rate=0.008, prefer_codons=prefer,
    )
    strands = ["+", "-", "+", "+", "-", "-"]
    stops = ["AGA", "AGG", "TAA", "AGA", "AGG", "TAG"]
    genes = []
    for i, leaf in enumerate(leaves):
        fl5 = random_dna(rng, rng.randint(450, 800), gc=0.42)
        fl3 = random_dna(rng, rng.randint(450, 800), gc=0.42)
        genes.append(assemble_locus(rng, f"mtdna_t{i+1}", gcode, leaf, stops[i], strands[i], fl5, fl3, []))
    return save_family(
        out_dir, "stress_mtdna_table2", 2, "genomic",
        "N=6 NCBI Table 2 vertebrate mtDNA loci with kappa=15, TGA->W, ATA->M, AGA/AGG stops and non-coding flanks",
        genes, col_order, {"kappa": 15.0, "omega": 0.08},
    )


def build_stress_extreme_gc3(rng: random.Random, out_dir: Path) -> dict:
    """5. N=6, shared extreme GC3=0.90 compositional bias in spliced genomic loci."""
    gcode = GeneticCode(1)
    n_taxa = 6
    root_len = 240
    protect = {79, 80, 159, 160}
    root = sample_random_sense_cds(rng, gcode, root_len, gc3=0.92)
    leaves, col_order = evolve_codon_family(
        rng, gcode, n_taxa, root, branch_scale=0.55, kappa=2.5, omega=0.18,
        gc3=0.92, indel_rate=0.015, protect_indices=protect,
    )
    strands = ["+", "-", "-", "+", "+", "-"]
    genes = []
    for i, leaf in enumerate(leaves):
        cid_to_idx = {cid: idx for idx, (cid, _) in enumerate(leaf)}
        bps = [
            (cid_to_idx[80] * 3, IntronSpec("U2GtAg", rng.randint(700, 1200), 0)),
            (cid_to_idx[160] * 3 + 1, IntronSpec("U2GtAg", rng.randint(700, 1200), 1)),
        ]
        fl5 = random_dna(rng, rng.randint(500, 900), gc=0.55) + "GCCACC"
        fl3 = random_dna(rng, rng.randint(500, 900), gc=0.55)
        stop = rng.choice(["TAG", "TGA"])
        genes.append(assemble_locus(rng, f"gc3_90_t{i+1}", gcode, leaf, stop, strands[i], fl5, fl3, bps))
    # Compute realized GC3
    gc3_vals = []
    for g in genes:
        b3 = [cod[2] for _, cod in g.sense_codons_msa if "N" not in cod]
        gc3_vals.append(sum(1 for b in b3 if b in ("G", "C")) / max(1, len(b3)))
    return save_family(
        out_dir, "stress_extreme_gc3", 1, "genomic",
        "N=6 spliced genomic loci with shared extreme GC3~0.90 compositional bias",
        genes, col_order, {"mean_gc3": round(sum(gc3_vals) / len(gc3_vals), 4)},
    )


def build_stress_znf_repeats(rng: random.Random, out_dir: Path) -> dict:
    """6. N=6, 12-copy C2H2 zinc-finger tandem repeat protein in genomic loci (C-X2-C-X12-H-X3-H)."""
    gcode = GeneticCode(1)
    n_taxa = 6
    # Build 26-aa N-terminal leader + 12 copies of 28-aa C2H2 ZNF motif:
    # Linker TGEKPY (6 aa) + C X2 C X3 F X5 L X2 H X3 H (22 aa) = 28 aa/repeat!
    leader_aas = ["M"] + [rng.choice("ADEFGHIKLNPQRSTVY") for _ in range(25)]
    znf_template = list("TGEKPYKCPECGKSFSQSSNLQKHQRTH")
    assert len(znf_template) == 28
    assert znf_template[7] == "C" and znf_template[10] == "C"
    assert znf_template[23] == "H" and znf_template[27] == "H"

    root_aas = list(leader_aas)
    fixed_aa = {0}
    for rep_i in range(12):
        base_idx = len(root_aas)
        unit = list(znf_template)
        # Mild per-copy variation on DNA-contacting X positions so copies are real tandem homologs
        for var_pos in (12, 15, 16, 18, 21, 24):
            if rng.random() < 0.65:
                unit[var_pos] = rng.choice("ADEGHKNPQRSTVY")
        root_aas.extend(unit)
        # Conserve C2H2 zinc-chelating residues across all 12 copies
        for cpos in (7, 10, 23, 27):
            fixed_aa.add(base_idx + cpos)

    root = [
        "ATG" if i == 0 else sample_codon_for_aa(rng, gcode, aa, gc3_target=0.55)
        for i, aa in enumerate(root_aas)
    ]
    protect = {25, 26, 27}
    leaves, col_order = evolve_codon_family(
        rng, gcode, n_taxa, root, branch_scale=0.35, kappa=2.6, omega=0.15,
        gc3=0.55, indel_rate=0.008, protect_indices=protect, fixed_aa_indices=fixed_aa,
    )
    strands = ["+", "+", "-", "-", "+", "-"]
    genes = []
    for i, leaf in enumerate(leaves):
        cid_to_idx = {cid: idx for idx, (cid, _) in enumerate(leaf)}
        bp1 = cid_to_idx[26] * 3  # intron separating N-term exon 1 from the 12-ZNF exon 2 (classic vertebrate ZNF!)
        bps = [(bp1, IntronSpec("U2GtAg", rng.randint(1500, 2600), 0))]
        fl5 = random_dna(rng, rng.randint(600, 1000), gc=0.48) + "GCCACC"
        fl3 = random_dna(rng, rng.randint(600, 1000), gc=0.48)
        stop = rng.choice(["TAA", "TAG", "TGA"])
        genes.append(assemble_locus(rng, f"znf12_t{i+1}", gcode, leaf, stop, strands[i], fl5, fl3, bps))
    return save_family(
        out_dir, "stress_znf_repeats", 1, "genomic",
        "N=6 genomic loci encoding a 12-copy C2H2 zinc-finger tandem repeat protein (C-X2-C-X12-H-X3-H)",
        genes, col_order, {"znf_copies": 12},
    )


def _make_stop_free_orf(rng: random.Random, gcode: GeneticCode, n_codons: int, start_cod: str = "ATG") -> str:
    cods = [start_cod] + [rng.choice(gcode.sense_codons) for _ in range(n_codons - 1)]
    return "".join(cods)


def build_stress_bacterial_operon(rng: random.Random, out_dir: Path) -> dict:
    """
    7. N=6, Table 11 bacterial locus with:
       - longer unconserved upstream decoy ORF overlapping target's GTG start (with AGGAGG Shine-Dalgarno RBS)
       - target conserved ortholog using GTG alt start + AGGAGG RBS and ending in ATGA overlap
       - downstream decoy ORF starting at ATG inside ATGA!
    """
    gcode = GeneticCode(11)
    n_taxa = 6
    root_len = 200
    root = sample_random_sense_cds(rng, gcode, root_len, gc3=0.55, start_codon="GTG")
    # Ensure last sense codon ends with 'A' so target_last_base + 'TGA' forms exact 'ATGA' overlap!
    a_end_codons = [c for c in gcode.sense_codons if c[2] == "A"]
    root[-1] = rng.choice(a_end_codons)
    protect = {0, root_len - 1}
    leaves, col_order = evolve_codon_family(
        rng, gcode, n_taxa, root, branch_scale=0.35, kappa=2.6, omega=0.14,
        gc3=0.55, indel_rate=0.012, protect_indices=protect, keep_start_codon=True,
    )
    strands = ["+", "-", "+", "-", "+", "-"]
    genes = []
    for i, leaf in enumerate(leaves):
        # Force final sense codon to end in 'A' to preserve exact ATGA 3' overlap
        last_cid, last_cod = leaf[-1]
        if last_cod[2] != "A":
            same_aa_a = [c for c in gcode.aa_to_codons[gcode.codon_to_aa[last_cod]] if c[2] == "A"]
            leaf = list(leaf[:-1]) + [(last_cid, same_aa_a[0] if same_aa_a else "GCA")]

        # Upstream decoy ORF (~280 codons = 840 bp, unconserved random per taxon!)
        # Ends with "... AGGAGG [6 bp] G" right before target's "GTG" -> wait:
        # Let upstream decoy end with codons: ... AGG AGG [codA] [codB] TGA where TGA overlaps target's GTG!
        # Notice: target starts with "GTG..." so target's 1st base is 'G', 2nd-3rd are 'TG'.
        # If upstream decoy's last sense codon ends in 'G' (Wait: 'G' is target[0]!), then:
        #   upstream: ... [N N] + [G T G A] -> upstream last sense codon = NNG, upstream stop = TGA (at target[1..4]!)
        #   Let's check! If target starts with GTGA... (codon 0 = GTG, codon 1 starts with 'A'):
        #   Ensure codon 1 starts with 'A' so target[0:4] == 'GTGA', meaning upstream stop 'TGA' is target[1:4]!
        c1_cid, c1_cod = leaf[1]
        if c1_cod[0] != "A":
            leaf = [leaf[0], (c1_cid, "ATG" if c1_cod == "ATG" else "AAA")] + list(leaf[2:])

        # Build upstream flank containing: 250 bp intergenic + unconserved 270-codon upstream decoy ORF
        # whose tail holds AGGAGG (Shine-Dalgarno RBS) 7 bp upstream of target's GTG, and whose stop TGA
        # overlaps target's GTG via exact 4-bp GTGA overlap (and also embed an ATGA overlap at target's 3' stop!).
        lead_dna = random_dna(rng, rng.randint(240, 360), gc=0.50)
        decoy_body = _make_stop_free_orf(rng, gcode, 265, start_cod="ATG")
        # Tail of upstream decoy before target's GTG:
        # RBS "AGGAGG" (2 codons: AGG=R, AGG=R) + 7 bp spacer?Wait: to stay in frame with upstream decoy ending at
        # target[1:4] = TGA, upstream decoy needs 2 bases (NN) right before target[0] ('G'), making 1 codon (NN+G)
        # followed by TGA! So after "AGGAGG" (6 bp), put 6 bp (2 codons) + 2 bp = 8 bp spacer (classic 6-9 bp SD-start spacing!)
        decoy_tail = "AGGAGG" + "CTGATC" + "CA"  # total before target[0]='G': 6 + 6 + 2 = 14 bp (RBS is 8 bp upstream of GTG!)
        fl5 = lead_dna + decoy_body + decoy_tail

        # Downstream decoy ORF (~160 codons) overlapping target's 3' stop 'TGA' via exact 'ATGA'!
        # Target ends with "...A" + "TGA" -> the last 4 bases of target are "ATGA":
        # downstream ORF starts at "ATG" (target[-4:-1]), its 2nd codon begins with target[-1]='A' + first 2 bp of fl3!
        down_rest = "CC" + _make_stop_free_orf(rng, gcode, 155, start_cod="GCG")[3:] + "TAA"
        fl3 = down_rest + random_dna(rng, rng.randint(240, 360), gc=0.50)

        genes.append(assemble_locus(rng, f"operon_t{i+1}", gcode, leaf, "TGA", strands[i], fl5, fl3, []))

    # Verify RBS AGGAGG, GTG alt start, and ATGA overlap exist on oriented strand of every gene
    for g in genes:
        w = g.full_seq if g.strand == "+" else revcomp(g.full_seq)
        s0 = (g.exons_1b[0][0] - 1) if g.strand == "+" else (g.orig_len - g.exons_1b[0][1])
        e0 = g.exons_1b[0][1] if g.strand == "+" else (g.orig_len - g.exons_1b[0][0] + 1)
        assert w[s0 : s0 + 3] == "GTG", f"{g.seq_id}: expected GTG start"
        assert "AGGAGG" in w[max(0, s0 - 16) : s0], f"{g.seq_id}: missing AGGAGG RBS"
        assert w[e0 - 4 : e0] == "ATGA", f"{g.seq_id}: missing ATGA overlap at 3' stop"

    return save_family(
        out_dir, "stress_bacterial_operon", 11, "genomic",
        "N=6 Table 11 bacterial loci with longer upstream decoy ORF, GTG alt start + AGGAGG RBS, and ATGA/GTGA operon overlaps",
        genes, col_order, {"alt_start": "GTG", "rbs_motif": "AGGAGG", "overlap_motif": "ATGA"},
    )


def build_stress_tandem_paralog(rng: random.Random, out_dir: Path) -> dict:
    """8. N=6, ~10 kb genomic loci with a diverged tandem paralog decoy upstream of the true ortholog."""
    gcode = GeneticCode(1)
    n_taxa = 6
    root_len = 210
    protect = {69, 70, 139, 140}
    ancestral_root = sample_random_sense_cds(rng, gcode, root_len, gc3=0.52)

    # Evolve true ortholog clade (tighter ~75-82% AA ID)
    leaves_ortho, col_order = evolve_codon_family(
        rng, gcode, n_taxa, ancestral_root, branch_scale=0.22, kappa=2.6, omega=0.14,
        gc3=0.52, indel_rate=0.012, protect_indices=protect,
    )
    # Evolve a deeply diverged tandem paralog decoy from the same ancestral root (~35-45% AA ID, faster divergence)
    paralog_mut = CodonMutator(gcode, kappa=2.2, omega=0.45, gc3=0.48)
    paralog_root = [
        ancestral_root[0] if k == 0 else paralog_mut.mutate_codon(rng, c, 1.35)
        for k, c in enumerate(ancestral_root)
    ]
    leaves_para, _ = evolve_codon_family(
        rng, gcode, n_taxa, paralog_root, branch_scale=0.55, kappa=2.2, omega=0.35,
        gc3=0.48, indel_rate=0.020, protect_indices=protect,
    )

    strands = ["+", "-", "+", "-", "+", "-"]
    genes = []
    for i in range(n_taxa):
        # Build tandem paralog decoy locus (~3.5 kb spliced 3-exon gene) placed upstream of true ortholog
        p_leaf = leaves_para[i]
        p_cid = {cid: idx for idx, (cid, _) in enumerate(p_leaf)}
        p_bps = [
            (p_cid[70] * 3, IntronSpec("U2GtAg", rng.randint(700, 1100), 0)),
            (p_cid[140] * 3 + 1, IntronSpec("U2GtAg", rng.randint(700, 1100), 1)),
        ]
        para_built = assemble_locus(
            rng, f"para_{i+1}", gcode, p_leaf, "TAA", "+",
            random_dna(rng, rng.randint(600, 900), gc=0.45) + "GCCACC",
            random_dna(rng, rng.randint(1800, 2500), gc=0.45),
            p_bps,
        )
        # True ortholog (3 exons, ~4 kb) placed downstream of the tandem paralog
        o_leaf = leaves_ortho[i]
        o_cid = {cid: idx for idx, (cid, _) in enumerate(o_leaf)}
        o_bps = [
            (o_cid[70] * 3, IntronSpec("U2GtAg", rng.randint(900, 1400), 0)),
            (o_cid[140] * 3 + 1, IntronSpec("U2GtAg", rng.randint(900, 1400), 1)),
        ]
        fl5 = para_built.full_seq + "GCCACC"
        fl3 = random_dna(rng, rng.randint(800, 1200), gc=0.45)
        stop = rng.choice(["TAA", "TAG", "TGA"])
        genes.append(assemble_locus(rng, f"paralog_t{i+1}", gcode, o_leaf, stop, strands[i], fl5, fl3, o_bps))

    return save_family(
        out_dir, "stress_tandem_paralog", 1, "genomic",
        "N=6 ~10kb eukaryotic genomic loci with a diverged 3-exon tandem paralog decoy upstream of the true ortholog",
        genes, col_order, {"has_tandem_paralog_decoy": True},
    )


def build_stress_viral_positive_sel(rng: random.Random, out_dir: Path) -> dict:
    """9. N=6, fast-evolving viral coding family with omega=1.5, kappa=5.0."""
    gcode = GeneticCode(1)
    n_taxa = 6
    root_len = 250
    root = sample_random_sense_cds(rng, gcode, root_len, gc3=0.48)
    leaves, col_order = evolve_codon_family(
        rng, gcode, n_taxa, root, branch_scale=0.38, kappa=5.0, omega=1.50,
        gc3=0.48, indel_rate=0.015,
    )
    strands = ["+", "+", "-", "+", "-", "-"]
    genes = []
    for i, leaf in enumerate(leaves):
        fl5 = random_dna(rng, rng.randint(450, 750), gc=0.46) + "GCCACC"
        fl3 = random_dna(rng, rng.randint(450, 750), gc=0.46)
        stop = rng.choice(["TAA", "TAG", "TGA"])
        genes.append(assemble_locus(rng, f"viral_pos_t{i+1}", gcode, leaf, stop, strands[i], fl5, fl3, []))
    return save_family(
        out_dir, "stress_viral_positive_sel", 1, "genomic",
        "N=6 fast-evolving viral coding loci under positive selection (omega=1.5, kappa=5.0) with viral UTR flanks",
        genes, col_order, {"omega": 1.5, "kappa": 5.0},
    )


def build_stress_fs_4class(rng: random.Random, out_dir: Path) -> dict:
    """10. N=6, genomic loci with planted +1, +2, -1, -2 frameshifts annotated in truth.gff3."""
    gcode = GeneticCode(1)
    n_taxa = 6
    root_len = 240
    protect = {40, 41, 118, 119, 120, 121, 175, 176}
    root = sample_random_sense_cds(rng, gcode, root_len, gc3=0.52)
    leaves, col_order = evolve_codon_family(
        rng, gcode, n_taxa, root, branch_scale=0.30, kappa=2.6, omega=0.14,
        gc3=0.52, indel_rate=0.012, protect_indices=protect,
    )
    strands = ["+", "-", "+", "-", "+", "-"]
    # Plant all 4 classes across taxa 1..5, keeping taxon 6 intact as control
    fs_schedule = [
        [(40, +1, 0)],                     # taxon 1: +1 Ins1
        [(40, +2, 0)],                     # taxon 2: +2 Ins2
        [(175, -1, 0b100)],                # taxon 3: -1 Del1 (slot 2 padded -> 001)
        [(175, -2, 0b110)],                # taxon 4: -2 Del2 (slots 1,2 padded -> 011)
        [(40, +1, 0), (175, -1, 0b010)],   # taxon 5: +1 Ins1 AND -1 Del1 (slot 1 padded -> 010)
        [],                                # taxon 6: intact control
    ]
    genes = []
    for i, leaf in enumerate(leaves):
        cid_to_idx = {cid: idx for idx, (cid, _) in enumerate(leaf)}
        bp1 = cid_to_idx[120] * 3  # Phase-0 U2 GT-AG intron separating exons 1 and 2
        bps = [(bp1, IntronSpec("U2GtAg", rng.randint(600, 1000), 0))]
        plants = [
            FrameshiftPlant(codon_index=cid_to_idx[cid], shift=sh, pad_mask=pm)
            for cid, sh, pm in fs_schedule[i]
        ]
        fl5 = random_dna(rng, rng.randint(450, 700), gc=0.46) + "GCCACC"
        fl3 = random_dna(rng, rng.randint(450, 700), gc=0.46)
        stop = rng.choice(["TAA", "TAG", "TGA"])
        genes.append(
            assemble_locus(rng, f"fs4c_t{i+1}", gcode, leaf, stop, strands[i], fl5, fl3, bps, frameshift_plants=plants)
        )
    return save_family(
        out_dir, "stress_fs_4class", 1, "genomic",
        "N=6 spliced genomic loci with planted +1, +2, -1, -2 frameshifts and exact pad_mask annotations in truth.gff3",
        genes, col_order, {"fs_classes_planted": [1, 2, -1, -2]},
    )


def build_scale_n1_single(rng: random.Random, out_dir: Path) -> dict:
    """11. N=1, single eukaryotic spliced locus — tests N=1 graceful mode."""
    gcode = GeneticCode(1)
    root_len = 240
    root = sample_random_sense_cds(rng, gcode, root_len, gc3=0.55)
    leaf = [(i, c) for i, c in enumerate(root)]
    col_order = list(range(root_len))
    bps = [
        (80 * 3, IntronSpec("U2GtAg", 1150, 0)),
        (160 * 3 + 1, IntronSpec("U2GtAg", 1320, 1)),
    ]
    fl5 = random_dna(rng, 700, gc=0.46) + "GCCACC"
    fl3 = random_dna(rng, 700, gc=0.46)
    g = assemble_locus(rng, "single_euk_1", gcode, leaf, "TAA", "+", fl5, fl3, bps)
    return save_family(
        out_dir, "scale_n1_single", 1, "genomic",
        "N=1 single eukaryotic 3-exon spliced locus testing single-sequence discovery & Stage-3 short-circuit",
        [g], col_order,
    )


def build_scale_n2_pair(rng: random.Random, out_dir: Path) -> dict:
    """12. N=2, divergent eukaryotic spliced pair — tests N=2 mode."""
    gcode = GeneticCode(1)
    root_len = 240
    protect = {79, 80, 159, 160}
    root = sample_random_sense_cds(rng, gcode, root_len, gc3=0.52)
    leaves, col_order = evolve_codon_family(
        rng, gcode, 2, root, branch_scale=0.65, kappa=2.6, omega=0.22,
        gc3=0.52, indel_rate=0.018, protect_indices=protect,
    )
    strands = ["+", "-"]
    genes = []
    for i, leaf in enumerate(leaves):
        cid_to_idx = {cid: idx for idx, (cid, _) in enumerate(leaf)}
        bps = [
            (cid_to_idx[80] * 3, IntronSpec("U2GtAg", rng.randint(900, 1500), 0)),
            (cid_to_idx[160] * 3 + 2, IntronSpec("U2GtAg", rng.randint(900, 1500), 2)),
        ]
        fl5 = random_dna(rng, rng.randint(600, 900), gc=0.45) + "GCCACC"
        fl3 = random_dna(rng, rng.randint(600, 900), gc=0.45)
        stop = rng.choice(["TAA", "TAG", "TGA"])
        genes.append(assemble_locus(rng, f"pair_euk_t{i+1}", gcode, leaf, stop, strands[i], fl5, fl3, bps))
    return save_family(
        out_dir, "scale_n2_pair", 1, "genomic",
        "N=2 divergent eukaryotic 3-exon spliced pair on opposite strands testing N=2 discovery & alignment",
        genes, col_order,
    )


def build_scale_large_cds(rng: random.Random, out_dir: Path, family: str, n_taxa: int) -> dict:
    """13 & 14. N=100 / N=200 clean coding sequences (~450 nt) triggering Tier C Medoid Backbone."""
    gcode = GeneticCode(1)
    root_len = 150  # 450 nt
    root = sample_random_sense_cds(rng, gcode, root_len, gc3=0.54)
    leaves, col_order = evolve_codon_family(
        rng, gcode, n_taxa, root, branch_scale=0.14, kappa=2.8, omega=0.18,
        gc3=0.54, indel_rate=0.014,
    )
    genes = []
    for i, leaf in enumerate(leaves):
        stop = rng.choice(["TAA", "TAG", "TGA"])
        genes.append(
            assemble_locus(rng, f"{family}_t{i+1:03d}", gcode, leaf, stop, "+", "", "", [], include_stop=True)
        )
    return save_family(
        out_dir, family, 1, "clean_cds",
        f"N={n_taxa} clean coding sequences (~450 nt) testing Tier C Medoid Backbone scaling & peak RSS",
        genes, col_order,
    )


BUILDERS = [
    ("stress_50kb_microexon", build_stress_50kb_microexon),
    ("stress_u12_atac", build_stress_u12_atac),
    ("stress_ciliate_table6", build_stress_ciliate_table6),
    ("stress_mtdna_table2", build_stress_mtdna_table2),
    ("stress_extreme_gc3", build_stress_extreme_gc3),
    ("stress_znf_repeats", build_stress_znf_repeats),
    ("stress_bacterial_operon", build_stress_bacterial_operon),
    ("stress_tandem_paralog", build_stress_tandem_paralog),
    ("stress_viral_positive_sel", build_stress_viral_positive_sel),
    ("stress_fs_4class", build_stress_fs_4class),
    ("scale_n1_single", build_scale_n1_single),
    ("scale_n2_pair", build_scale_n2_pair),
    ("scale_n100_cds", lambda rng, d: build_scale_large_cds(rng, d, "scale_n100_cds", 100)),
    ("scale_n200_cds", lambda rng, d: build_scale_large_cds(rng, d, "scale_n200_cds", 200)),
]


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate deterministic Tier 5 stress & scaling benchmark suite for CODEXA v0.2."
    )
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR, help="Output directory")
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED, help="Master PRNG seed (default: 20260220)")
    parser.add_argument("--families", nargs="*", default=None, help="Optional subset of family names to build")
    args = parser.parse_args()

    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    selected = set(args.families) if args.families else None

    manifest_entries = []
    for idx, (fam_name, builder) in enumerate(BUILDERS):
        if selected is not None and fam_name not in selected:
            continue
        # Independent per-family deterministic seed derived from master seed + index
        fam_rng = random.Random(args.seed + idx * 10007)
        meta = builder(fam_rng, out_dir)
        manifest_entries.append(meta)
        print(
            f"  [OK] {fam_name:26s} | N={meta['n_seqs']:3d} | T={meta['table']:2d} | "
            f"len={meta['mean_seq_len']:7.1f} bp | exons={meta['mean_exons']:.1f} | "
            f"AA={meta['mean_aa_len']:5.1f} | ID={meta['mean_aa_id']:.1%} | fs={meta['total_frameshifts']}",
            flush=True,
        )

    manifest = {
        "schema_version": "tier5-stress-v2",
        "seed": args.seed,
        "n_families": len(manifest_entries),
        "tier5": manifest_entries,
    }
    manifest_path = out_dir / "manifest_tier5.json"
    manifest_path.write_text(json.dumps(manifest, indent=2))
    print(f"\nWrote {len(manifest_entries)} Tier 5 families and {manifest_path}", flush=True)


if __name__ == "__main__":
    main()
