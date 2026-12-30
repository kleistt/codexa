#!/usr/bin/env python3
"""
Deterministic Fresh Held-Out Adversarial Genomic Stress Benchmark Generator (`v0.3.1`).

Generates 8 never-seen-during-design held-out genomic stress families under
`benchmarks/data/heldout_stress/<family>/` with biologically degenerate splice/RBS motifs
(avoiding idealized textbook consensus motifs) and independent PRNG seed `20261231`.
"""

import argparse
import json
import random
import subprocess
import sys
from pathlib import Path
from typing import List, Optional, Tuple

BASE_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE_DIR))
import build_tier5_stress as t5  # noqa: E402

DEFAULT_OUT_DIR = BASE_DIR / "data" / "heldout_stress"
DEFAULT_SEED = 20261231


def make_degenerate_intron(rng: random.Random, length: int, kind: str) -> Tuple[str, str, str]:
    """Generates biologically degenerate U2, U12 AT-AC, and Ciliate introns."""
    if kind == "U2GtAg_deg":
        assert length >= 35
        donor = rng.choice(["GTAAGT", "GTGAGT", "GTAAGA", "GTAGGT", "GTACGT", "GTAAAT"])
        # Realistic imperfect polypyrimidine tract (~75% C/T, ~25% A/G)
        ppt = "".join(rng.choices("CTAG", weights=[0.35, 0.40, 0.13, 0.12], k=14))
        acc_tail = ppt + rng.choice(["C", "T", "A"]) + "AG"
        mid = t5.random_dna(rng, length - len(donor) - len(acc_tail), gc=0.43)
        seq = donor + mid + acc_tail
        assert len(seq) == length and seq[:2] == "GT" and seq[-2:] == "AG"
        return seq, "GT", "AG"
    if kind == "U12AtAc_deg":
        assert length >= 55
        donor = rng.choice(["ATATCCTT", "ATATCCTC", "ATATCCTA", "ATATCCTG"])
        bps = rng.choice(["TTCCTTAAC", "TTCCTTGAC", "ATCCTTAAC", "CTCCTTAAC"])
        sp_len = rng.randint(8, 12)  # variable branchpoint A distance (-11..-15 bp)
        spacer = "".join(rng.choices("ACGT", k=sp_len)).replace("AG", "AT").replace("AC", "AT")
        spacer = (spacer + "T" * sp_len)[:sp_len]
        acc_tail = bps + spacer + rng.choice(["CAC", "TAC", "AAC"])
        mid = t5.random_dna(rng, length - len(donor) - len(acc_tail), gc=0.45)
        seq = donor + mid + acc_tail
        assert len(seq) == length and seq[:2] == "AT" and seq[-2:] == "AC"
        return seq, "AT", "AC"
    if kind == "Ciliate_deg":
        assert 17 <= length <= 35
        donor = rng.choice(["GTAAG", "GTATG", "GTAAT", "GTAAA"])
        acc = rng.choice(["TAG", "CAG", "AAG"])
        mid = t5.random_dna(rng, length - len(donor) - len(acc), gc=0.22)
        seq = donor + mid + acc
        assert len(seq) == length and seq[:2] == "GT" and seq[-2:] == "AG"
        return seq, "GT", "AG"
    raise ValueError(f"Unknown degenerate intron kind: {kind}")


def assemble_deg_locus(
    rng: random.Random,
    seq_id: str,
    gcode: t5.GeneticCode,
    leaf_items: List[Tuple[int, str]],
    stop_codon: str,
    strand: str,
    flank5: str,
    flank3: str,
    exon_breakpoints_nt: List[Tuple[int, str, int, str]],  # (bp_nt, kind, length, gff_class)
    frameshift_plants: Optional[List[t5.FrameshiftPlant]] = None,
    include_stop: bool = True,
) -> t5.BuiltGene:
    """Wrapper over t5.assemble_locus injecting biologically degenerate intron sequences."""
    orig_fn = t5.make_intron_seq
    kind_by_class = {}
    specs = []
    for bp_nt, kind, ilen, gff_cls in exon_breakpoints_nt:
        tag = f"DEG_{kind}_{len(specs)}"
        kind_by_class[tag] = (kind, gff_cls)
        specs.append((bp_nt, t5.IntronSpec(tag, ilen, bp_nt % 3)))

    def _patched_make_intron(r, length, scls):
        if scls in kind_by_class:
            k, _ = kind_by_class[scls]
            return make_degenerate_intron(r, length, k)
        return orig_fn(r, length, scls)

    t5.make_intron_seq = _patched_make_intron
    try:
        bg = t5.assemble_locus(
            rng, seq_id, gcode, leaf_items, stop_codon, strand, flank5, flank3,
            specs, frameshift_plants=frameshift_plants, include_stop=include_stop,
        )
    finally:
        t5.make_intron_seq = orig_fn

    # Restore canonical GFF3 splice_class labels
    bg.introns_1b = [
        (s1, e1, ph, kind_by_class[cls][1] if cls in kind_by_class else cls, don, acc)
        for (s1, e1, ph, cls, don, acc) in bg.introns_1b
    ]
    return bg


def build_ho_viral_pos_sel_220(rng: random.Random, out_dir: Path) -> dict:
    gcode = t5.GeneticCode(1)
    root = t5.sample_random_sense_cds(rng, gcode, 220, gc3=0.50)
    leaves, col_order = t5.evolve_codon_family(
        rng, gcode, 6, root, branch_scale=0.38, kappa=2.2, omega=1.60, gc3=0.50, indel_rate=0.008,
    )
    strands = ["+", "-", "+", "-", "+", "-"]
    genes = []
    for i, leaf in enumerate(leaves):
        fl5 = t5.random_dna(rng, rng.randint(200, 380), gc=0.46)
        fl3 = t5.random_dna(rng, rng.randint(200, 380), gc=0.46)
        genes.append(t5.assemble_locus(rng, f"hovir_t{i+1}", gcode, leaf, rng.choice(["TAA", "TAG", "TGA"]), strands[i], fl5, fl3, []))
    return t5.save_family(
        out_dir, "ho_viral_pos_sel_220", 1, "genomic",
        "Held-out N=6 220-codon single-exon viral gene under positive selection (omega=1.6) with mixed strands",
        genes, col_order,
    )


def build_ho_mixed_strand_5050_t11(rng: random.Random, out_dir: Path) -> dict:
    gcode = t5.GeneticCode(11)
    root = t5.sample_random_sense_cds(rng, gcode, 160, gc3=0.55)
    leaves, col_order = t5.evolve_codon_family(
        rng, gcode, 6, root, branch_scale=0.22, kappa=2.5, omega=0.18, gc3=0.55, indel_rate=0.008,
    )
    strands = ["+", "+", "+", "-", "-", "-"]
    genes = []
    for i, leaf in enumerate(leaves):
        # Mix ATG and GTG starts across Table-11 sequences
        leaf_mod = [(leaf[0][0], "GTG" if i % 2 == 1 else "ATG")] + list(leaf[1:])
        stop = "TGA" if i % 2 == 0 else "TAG"
        genes.append(t5.assemble_locus(rng, f"homix11_t{i+1}", gcode, leaf_mod, stop, strands[i], "", "", [], include_stop=True))
    return t5.save_family(
        out_dir, "ho_mixed_strand_5050_t11", 11, "genomic",
        "Held-out N=6 50/50 mixed-strand Table-11 clean CDS cohort (ATG/GTG starts, TGA/TAG stops)",
        genes, col_order,
    )


def build_ho_u12_degenerate(rng: random.Random, out_dir: Path) -> dict:
    gcode = t5.GeneticCode(1)
    protect = {74, 75, 154, 155}
    root = t5.sample_random_sense_cds(rng, gcode, 230, gc3=0.52)
    leaves, col_order = t5.evolve_codon_family(
        rng, gcode, 6, root, branch_scale=0.30, kappa=2.6, omega=0.18, gc3=0.52, indel_rate=0.010, protect_indices=protect,
    )
    strands = ["+", "-", "+", "-", "-", "+"]
    genes = []
    for i, leaf in enumerate(leaves):
        c2i = {cid: idx for idx, (cid, _) in enumerate(leaf)}
        bps = [
            (c2i[75] * 3 + 1, "U12AtAc_deg", rng.randint(900, 1400), "U12AtAc"),
            (c2i[155] * 3 + 2, "U2GtAg_deg", rng.randint(800, 1300), "U2GtAg"),
        ]
        fl5 = t5.random_dna(rng, rng.randint(500, 750), gc=0.46)
        fl3 = t5.random_dna(rng, rng.randint(500, 750), gc=0.46)
        genes.append(assemble_deg_locus(rng, f"hou12_t{i+1}", gcode, leaf, rng.choice(["TAA", "TAG", "TGA"]), strands[i], fl5, fl3, bps))
    return t5.save_family(
        out_dir, "ho_u12_degenerate", 1, "genomic",
        "Held-out N=6 3-exon locus with biologically degenerate U12 AT-AC (variable BPS -11..-15) and degenerate U2 PPT",
        genes, col_order,
    )


def build_ho_ciliate_degenerate_t6(rng: random.Random, out_dir: Path) -> dict:
    gcode = t5.GeneticCode(6)
    protect = {54, 55, 114, 115, 174, 175}
    root = t5.sample_random_sense_cds(rng, gcode, 230, gc3=0.30)
    leaves, col_order = t5.evolve_codon_family(
        rng, gcode, 6, root, branch_scale=0.28, kappa=2.4, omega=0.16, gc3=0.30, indel_rate=0.008, protect_indices=protect,
    )
    strands = ["+", "-", "+", "-", "+", "-"]
    genes = []
    for i, leaf in enumerate(leaves):
        c2i = {cid: idx for idx, (cid, _) in enumerate(leaf)}
        bps = [
            (c2i[55] * 3, "Ciliate_deg", rng.randint(19, 28), "U2GtAg"),
            (c2i[115] * 3 + 1, "Ciliate_deg", rng.randint(20, 29), "U2GtAg"),
            (c2i[175] * 3 + 2, "Ciliate_deg", rng.randint(19, 27), "U2GtAg"),
        ]
        fl5 = t5.random_dna(rng, rng.randint(350, 550), gc=0.25)
        fl3 = t5.random_dna(rng, rng.randint(350, 550), gc=0.25)
        genes.append(assemble_deg_locus(rng, f"hocil_t{i+1}", gcode, leaf, "TGA", strands[i], fl5, fl3, bps))
    return t5.save_family(
        out_dir, "ho_ciliate_degenerate_t6", 6, "genomic",
        "Held-out N=6 Table-6 ciliate 4-exon locus with degenerate 19-29 bp AT-rich introns (TAA/TAG=Q)",
        genes, col_order,
    )


def build_ho_bact_operon_weak_sd_fs(rng: random.Random, out_dir: Path) -> dict:
    gcode = t5.GeneticCode(11)
    protect = {94, 95, 96}
    root = t5.sample_random_sense_cds(rng, gcode, 210, gc3=0.52)
    leaves, col_order = t5.evolve_codon_family(
        rng, gcode, 6, root, branch_scale=0.22, kappa=2.6, omega=0.16, gc3=0.52, indel_rate=0.008, protect_indices=protect,
    )
    up_root = t5.sample_random_sense_cds(rng, gcode, 110, gc3=0.52)
    dn_root = t5.sample_random_sense_cds(rng, gcode, 110, gc3=0.52)
    strands = ["+", "-", "+", "+", "-", "-"]
    genes = []
    for i, leaf in enumerate(leaves):
        c2i = {cid: idx for idx, (cid, _) in enumerate(leaf)}
        leaf_mod = [(leaf[0][0], "GTG" if i % 2 == 0 else "ATG")] + list(leaf[1:])
        sd = rng.choice(["AGGA", "GGAG", "GAGG", "AGGATG", "AGCAGG"])
        spacer = t5.random_dna(rng, rng.randint(6, 11), gc=0.45)
        up_cds = "".join(up_root) + "TAA"
        dn_cds = "".join(dn_root) + "TGA"
        fl5 = t5.random_dna(rng, 220, gc=0.50) + up_cds + t5.random_dna(rng, 18, gc=0.45) + sd + spacer
        fl3 = t5.random_dna(rng, 22, gc=0.45) + dn_cds + t5.random_dna(rng, 220, gc=0.50)
        plants = [t5.FrameshiftPlant(codon_index=c2i[95], shift=-1, pad_mask=0b100)] if i == 1 else []
        genes.append(t5.assemble_locus(rng, f"hoop_t{i+1}", gcode, leaf_mod, rng.choice(["TAA", "TGA"]), strands[i], fl5, fl3, [], frameshift_plants=plants))
    return t5.save_family(
        out_dir, "ho_bact_operon_weak_sd_fs", 11, "genomic",
        "Held-out N=6 Table-11 3-gene operon with weak/variable Shine-Dalgarno RBS and 1 planted -1 deletion frameshift",
        genes, col_order,
    )


def build_ho_gc3_high_spliced(rng: random.Random, out_dir: Path) -> dict:
    gcode = t5.GeneticCode(1)
    protect = {74, 75, 149, 150}
    root = t5.sample_random_sense_cds(rng, gcode, 220, gc3=0.85)
    leaves, col_order = t5.evolve_codon_family(
        rng, gcode, 6, root, branch_scale=0.35, kappa=3.0, omega=0.20, gc3=0.85, indel_rate=0.010, protect_indices=protect,
    )
    strands = ["-", "+", "-", "+", "+", "-"]
    genes = []
    for i, leaf in enumerate(leaves):
        c2i = {cid: idx for idx, (cid, _) in enumerate(leaf)}
        bps = [
            (c2i[75] * 3, "U2GtAg_deg", rng.randint(600, 1000), "U2GtAg"),
            (c2i[150] * 3 + 1, "U2GtAg_deg", rng.randint(600, 1000), "U2GtAg"),
        ]
        fl5 = t5.random_dna(rng, rng.randint(450, 700), gc=0.60)
        fl3 = t5.random_dna(rng, rng.randint(450, 700), gc=0.60)
        genes.append(assemble_deg_locus(rng, f"hogc3_t{i+1}", gcode, leaf, rng.choice(["TGA", "TAG"]), strands[i], fl5, fl3, bps))
    return t5.save_family(
        out_dir, "ho_gc3_high_spliced", 1, "genomic",
        "Held-out N=6 high-GC3 (0.85) 3-exon spliced locus on mixed strands with degenerate U2 introns",
        genes, col_order,
    )


def build_ho_multi_fs_div_utr(rng: random.Random, out_dir: Path) -> dict:
    gcode = t5.GeneticCode(1)
    protect = {49, 50, 51, 149, 150, 151}
    root = t5.sample_random_sense_cds(rng, gcode, 210, gc3=0.52)
    leaves, col_order = t5.evolve_codon_family(
        rng, gcode, 6, root, branch_scale=0.40, kappa=2.4, omega=0.22, gc3=0.52, indel_rate=0.012, protect_indices=protect,
    )
    strands = ["+", "-", "+", "-", "+", "-"]
    sched = [
        [(50, +1, 0)],
        [(50, -1, 0b100)],
        [(150, +2, 0)],
        [(150, -2, 0b110)],
        [(50, +1, 0), (150, -1, 0b010)],
        [],
    ]
    genes = []
    for i, leaf in enumerate(leaves):
        c2i = {cid: idx for idx, (cid, _) in enumerate(leaf)}
        plants = [t5.FrameshiftPlant(codon_index=c2i[c], shift=s, pad_mask=pm) for c, s, pm in sched[i]]
        fl5 = t5.random_dna(rng, rng.randint(300, 500), gc=0.46)
        fl3 = t5.random_dna(rng, rng.randint(300, 500), gc=0.46)
        genes.append(t5.assemble_locus(rng, f"homfs_t{i+1}", gcode, leaf, rng.choice(["TAA", "TAG", "TGA"]), strands[i], fl5, fl3, [], frameshift_plants=plants))
    return t5.save_family(
        out_dir, "ho_multi_fs_div_utr", 1, "genomic",
        "Held-out N=6 divergent (~40% AA ID) mixed-strand UTR-flanked locus with all 4 frameshift classes (+1/+2/-1/-2)",
        genes, col_order,
    )


def build_ho_long_intron_35kb(rng: random.Random, out_dir: Path) -> dict:
    gcode = t5.GeneticCode(1)
    protect = {74, 75, 149, 150}
    root = t5.sample_random_sense_cds(rng, gcode, 225, gc3=0.52)
    leaves, col_order = t5.evolve_codon_family(
        rng, gcode, 6, root, branch_scale=0.28, kappa=2.6, omega=0.18, gc3=0.52, indel_rate=0.008, protect_indices=protect,
    )
    strands = ["+", "-", "+", "-", "+", "-"]
    genes = []
    for i, leaf in enumerate(leaves):
        c2i = {cid: idx for idx, (cid, _) in enumerate(leaf)}
        bps = [
            (c2i[75] * 3 + 1, "U2GtAg_deg", rng.randint(14500, 16500), "U2GtAg"),
            (c2i[150] * 3 + 2, "U2GtAg_deg", rng.randint(14500, 16500), "U2GtAg"),
        ]
        fl5 = t5.random_dna(rng, rng.randint(1200, 1800), gc=0.45)
        fl3 = t5.random_dna(rng, rng.randint(1200, 1800), gc=0.45)
        genes.append(assemble_deg_locus(rng, f"holong_t{i+1}", gcode, leaf, rng.choice(["TAA", "TAG", "TGA"]), strands[i], fl5, fl3, bps))
    return t5.save_family(
        out_dir, "ho_long_intron_35kb", 1, "genomic",
        "Held-out N=6 ~35 kb 3-exon locus with 15 kb degenerate U2 introns and split-codon phases 1 and 2",
        genes, col_order,
    )


BUILDERS = [
    ("ho_viral_pos_sel_220", build_ho_viral_pos_sel_220),
    ("ho_mixed_strand_5050_t11", build_ho_mixed_strand_5050_t11),
    ("ho_u12_degenerate", build_ho_u12_degenerate),
    ("ho_ciliate_degenerate_t6", build_ho_ciliate_degenerate_t6),
    ("ho_bact_operon_weak_sd_fs", build_ho_bact_operon_weak_sd_fs),
    ("ho_gc3_high_spliced", build_ho_gc3_high_spliced),
    ("ho_multi_fs_div_utr", build_ho_multi_fs_div_utr),
    ("ho_long_intron_35kb", build_ho_long_intron_35kb),
]


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate fresh held-out adversarial genomic benchmark (n=8).")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    args = parser.parse_args()

    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    codexa_bin = BASE_DIR.parent / "target" / "release" / "codexa"

    entries = []
    for idx, (fam_name, builder) in enumerate(BUILDERS):
        fam_rng = random.Random(args.seed + idx * 10007)
        meta = builder(fam_rng, out_dir)
        meta["tier"] = "heldout"
        # Self-verify against compiled Rust `codexa score` v2.1 (tamper_passed + 1.0 self-score)
        fdir = out_dir / fam_name
        p = subprocess.run(
            [
                str(codexa_bin), "score",
                "--raw-input", str(fdir / "input.fasta"),
                "--ref-msa", str(fdir / "truth_codon_msa.fasta"),
                "--ref-gff", str(fdir / "truth.gff3"),
                "--pred-msa", str(fdir / "truth_codon_msa.fasta"),
                "--pred-gff", str(fdir / "truth.gff3"),
            ],
            capture_output=True, text=True, check=True,
        )
        sc = json.loads(p.stdout)
        assert (
            sc["schema_version"] == "codexa-score-v2.1"
            and abs(sc["e2e_hom_sp"]["f1"] - 1.0) < 1e-6
            and abs(sc["disc_nt"]["f1"] - 1.0) < 1e-6
        ), f"Self-verify failed on {fam_name}"
        entries.append(meta)
        print(
            f"  [OK+SCORE1.0] {fam_name:28s} | N={meta['n_seqs']} | T={meta['table']:2d} | "
            f"len={meta['mean_seq_len']:7.1f} bp | exons={meta['mean_exons']:.1f} | "
            f"AA={meta['mean_aa_len']:5.1f} | ID={meta['mean_aa_id']:.1%} | fs={meta['total_frameshifts']}",
            flush=True,
        )

    manifest = {
        "schema_version": "heldout-stress-v1",
        "seed": args.seed,
        "n_families": len(entries),
        "heldout": entries,
    }
    mpath = out_dir / "manifest_heldout.json"
    mpath.write_text(json.dumps(manifest, indent=2))
    print(f"\nWrote {len(entries)} fresh held-out families and {mpath}")


if __name__ == "__main__":
    main()
