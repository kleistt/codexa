#!/usr/bin/env python3
"""
Reproducible 4-tier benchmark dataset builder for CODEXA.
Fetches real annotated RefSeq/GenBank sequences via NCBI E-utilities (cached under benchmarks/data/)
and constructs independent phylogenetic codon-structure simulations + frameshift/partial perturbations
with exact ground-truth coordinates and column homologies.
"""

import json
import math
import os
import random
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Dict, List, Optional, Tuple

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
DEV_DIR = BASE_DIR / "dev_cal"

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# Standard genetic code (NCBI Table 1)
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
SENSE_CODONS = [c for c, aa in CODON_TABLE.items() if aa != "*"]
AA_LIST = list("ARNDCQEGHILKMFPSTWYV")
AA_TO_CODONS = {aa: [c for c, a in CODON_TABLE.items() if a == aa] for aa in AA_LIST}

# Kyte-Doolittle hydropathy and secondary-structure groups for INDEPENDENT forward simulator
HYDRO = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}
BURIED_AAS = ["I", "L", "V", "F", "M", "A", "W", "Y", "C"]
POLAR_AAS = ["E", "D", "K", "R", "Q", "N", "S", "T", "H"]
LOOP_AAS = ["G", "P", "S", "N", "D", "E", "K", "Q", "T", "A"]
HELIX_AAS = ["A", "E", "L", "M", "Q", "K", "R", "H", "I", "V", "F"]
SHEET_AAS = ["V", "I", "Y", "F", "W", "L", "T", "C", "M", "A"]

# Amino acid biochemical similarity groups for realistic evolutionary substitution
CHEM_GROUP = {
    "I": 0, "L": 0, "V": 0, "M": 0,
    "F": 1, "Y": 1, "W": 1,
    "A": 2, "G": 2, "S": 2, "T": 2,
    "D": 3, "E": 3, "N": 3, "Q": 3,
    "K": 4, "R": 4, "H": 4,
    "C": 5, "P": 6,
}


def revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def translate(dna: str, table: int = 1) -> str:
    out = []
    for i in range(0, len(dna) - 2, 3):
        c = dna[i:i + 3].upper()
        aa = CODON_TABLE.get(c, "X")
        if table == 11 and i == 0 and c in ("GTG", "TTG", "CTG"):
            aa = "M"
        out.append(aa)
    return "".join(out)


def write_fasta(path: Path, entries: List[Tuple[str, str]], wrap: int = 80) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        for sid, seq in entries:
            f.write(f">{sid}\n")
            for i in range(0, len(seq), wrap):
                f.write(seq[i:i + wrap] + "\n")


def http_get(url: str, retries: int = 3) -> str:
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "CODEXA-Research-Benchmark/1.0"})
            with urllib.request.urlopen(req, timeout=25) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except Exception as e:
            if attempt + 1 == retries:
                raise
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError("Unreachable")


def esearch_ids(db: str, term: str, retmax: int = 12) -> List[str]:
    q = urllib.parse.urlencode({"db": db, "term": term, "retmax": retmax, "retmode": "json"})
    txt = http_get(f"{EUTILS}/esearch.fcgi?{q}")
    time.sleep(0.38)
    data = json.loads(txt)
    return data.get("esearchresult", {}).get("idlist", [])


def efetch_text(db: str, ids: List[str], rettype: str = "gb", extra: Optional[dict] = None) -> str:
    params = {"db": db, "id": ",".join(ids), "rettype": rettype, "retmode": "text"}
    if extra:
        params.update(extra)
    q = urllib.parse.urlencode(params)
    txt = http_get(f"{EUTILS}/efetch.fcgi?{q}")
    time.sleep(0.42)
    return txt


def parse_genbank_records(gb_text: str) -> List[dict]:
    """Minimal robust GenBank flat-file parser extracting organism, accession, sequence, and CDS exons."""
    records = []
    for chunk in gb_text.split("\n//"):
        if "LOCUS " not in chunk or "ORIGIN" not in chunk:
            continue
        acc_m = re.search(r"^ACCESSION\s+(\S+)", chunk, re.M)
        org_m = re.search(r"^\s+ORGANISM\s+(.+)$", chunk, re.M)
        def_m = re.search(r"^DEFINITION\s+(.+?)(?=\n[A-Z])", chunk, re.M | re.S)
        orig_idx = chunk.index("ORIGIN")
        seq_part = chunk[orig_idx + 6:]
        seq = re.sub(r"[^ACGTNacgtn]", "", seq_part).upper()
        if not seq:
            continue

        # Parse CDS feature(s)
        feat_m = re.search(r"^FEATURES\s+.*?\n(.*?)^ORIGIN", chunk, re.M | re.S)
        cds_list = []
        if feat_m:
            feat_txt = feat_m.group(1)
            # Match each CDS block
            blocks = re.split(r"\n     (?=[A-Za-z_'-]+ )", "\n" + feat_txt)
            for blk in blocks:
                if not blk.startswith("CDS "):
                    continue
                loc_m = re.match(r"CDS\s+(.+?)(?=\n\s+/|\Z)", blk, re.S)
                if not loc_m:
                    continue
                loc_str = re.sub(r"\s+", "", loc_m.group(1))
                is_comp = loc_str.startswith("complement(")
                # Strip complement(...) and join(...)
                inner = loc_str
                if is_comp:
                    inner = inner[len("complement("):-1]
                if inner.startswith("join("):
                    inner = inner[len("join("):-1]
                if "<" in inner or ">" in inner or "order(" in inner or ":" in inner:
                    continue
                exons = []
                ok = True
                for part in inner.split(","):
                    pm = re.match(r"^(\d+)\.\.(\d+)$", part)
                    if not pm:
                        ok = False
                        break
                    s1, e1 = int(pm.group(1)), int(pm.group(2))
                    if s1 >= e1 or e1 > len(seq):
                        ok = False
                        break
                    exons.append((s1 - 1, e1))  # 0-based half-open
                if not ok or not exons:
                    continue
                gene_m = re.search(r'/gene="([^"]+)"', blk)
                prod_m = re.search(r'/product="([^"]+)"', blk)
                cds_list.append({
                    "gene": gene_m.group(1) if gene_m else "",
                    "product": prod_m.group(1).replace("\n", " ") if prod_m else "",
                    "complement": is_comp,
                    "exons": exons,
                })

        records.append({
            "accession": acc_m.group(1) if acc_m else "unknown",
            "organism": org_m.group(1).strip() if org_m else "unknown",
            "definition": re.sub(r"\s+", " ", def_m.group(1)).strip() if def_m else "",
            "seq": seq,
            "cds_list": cds_list,
        })
    return records


def extract_cds_from_record(rec: dict, cds: dict, table: int = 1) -> Tuple[str, List[Tuple[int, int]]]:
    seq = rec["seq"]
    if not cds["complement"]:
        exons = sorted(cds["exons"], key=lambda x: x[0])
        dna = "".join(seq[s:e] for s, e in exons)
    else:
        exons = sorted(cds["exons"], key=lambda x: x[0], reverse=True)
        dna = "".join(revcomp(seq[s:e]) for s, e in exons)
    return dna, exons


def clean_org_tag(org: str, acc: str) -> str:
    parts = org.split()
    short = "_".join(parts[:2]) if len(parts) >= 2 else org
    short = re.sub(r"[^A-Za-z0-9_]", "", short)
    return f"{short}_{acc}"


# ==============================================================================
# TIER 1: Real NCBI Eukaryotic Multi-Exon Genomic Loci
# ==============================================================================
TIER1_GENES = [
    ("HBB", ["Homo sapiens", "Mus musculus", "Rattus norvegicus", "Bos taurus", "Canis lupus familiaris", "Sus scrofa", "Oryctolagus cuniculus", "Equus caballus", "Macaca mulatta", "Pan troglodytes", "Gallus gallus"]),
    ("HBA1", ["Homo sapiens", "Mus musculus", "Rattus norvegicus", "Bos taurus", "Canis lupus familiaris", "Sus scrofa", "Oryctolagus cuniculus", "Equus caballus", "Macaca mulatta", "Pan troglodytes", "Gallus gallus"]),
    ("MB", ["Homo sapiens", "Mus musculus", "Rattus norvegicus", "Bos taurus", "Canis lupus familiaris", "Sus scrofa", "Gallus gallus", "Danio rerio"]),
    ("CYCS", ["Homo sapiens", "Mus musculus", "Rattus norvegicus", "Bos taurus", "Canis lupus familiaris", "Sus scrofa", "Gallus gallus"]),
    ("INS", ["Homo sapiens", "Mus musculus", "Rattus norvegicus", "Bos taurus", "Canis lupus familiaris", "Sus scrofa", "Gallus gallus"]),
    ("SOD1", ["Homo sapiens", "Mus musculus", "Rattus norvegicus", "Bos taurus", "Canis lupus familiaris", "Sus scrofa", "Gallus gallus", "Danio rerio"]),
    ("LYZ", ["Homo sapiens", "Mus musculus", "Rattus norvegicus", "Bos taurus", "Canis lupus familiaris", "Sus scrofa", "Gallus gallus"]),
    ("TPI1", ["Homo sapiens", "Mus musculus", "Rattus norvegicus", "Bos taurus", "Canis lupus familiaris", "Sus scrofa", "Gallus gallus", "Danio rerio"]),
    ("LDHA", ["Homo sapiens", "Mus musculus", "Rattus norvegicus", "Bos taurus", "Canis lupus familiaris", "Sus scrofa", "Gallus gallus"]),
    ("ACTB", ["Homo sapiens", "Mus musculus", "Rattus norvegicus", "Bos taurus", "Canis lupus familiaris", "Sus scrofa", "Gallus gallus"]),
]

def fetch_gene_genomic_region(symbol: str, organism: str, pad: int = 350) -> Optional[dict]:
    """Queries NCBI Gene DB to get exact RefSeq genomic accession + coordinates for a real gene locus."""
    term = f'{symbol}[Gene Name] AND "{organism}"[Organism] AND alive[prop]'
    ids = esearch_ids("gene", term, retmax=3)
    if not ids:
        return None
    xml = efetch_text("gene", ids[:1], rettype="xml", extra={"retmode": "xml"})
    # Extract GenomicInfo (chraccver, chrstart, chrstop)
    m = re.search(
        r"<Gene-commentary_accession>(NC_\d+)</Gene-commentary_accession>.*?"
        r"<Seq-interval_from>(\d+)</Seq-interval_from>\s*"
        r"<Seq-interval_to>(\d+)</Seq-interval_to>.*?"
        r"<Na-strand value=\"(plus|minus)\"",
        xml,
        re.S,
    )
    if not m:
        return None
    acc = m.group(1)
    s0 = int(m.group(2))
    e0 = int(m.group(3))
    strand = m.group(4)
    lo = min(s0, e0)
    hi = max(s0, e0)
    if hi - lo > 18000 or hi - lo < 250:
        return None

    seq_start = max(1, lo + 1 - pad)
    seq_stop = hi + 1 + pad
    gb = efetch_text(
        "nuccore",
        [acc],
        rettype="gb",
        extra={"seq_start": seq_start, "seq_stop": seq_stop, "strand": 1},
    )
    recs = parse_genbank_records(gb)
    if not recs:
        return None
    rec = recs[0]
    # Pick matching CDS for the gene symbol
    best_cds = None
    for cds in rec["cds_list"]:
        if cds["gene"].upper() == symbol.upper():
            best_cds = cds
            break
    if best_cds is None:
        return None
    dna, exons = extract_cds_from_record(rec, best_cds)
    if len(dna) < 120 or len(dna) % 3 != 0:
        return None
    prot = translate(dna)
    if "*" in prot[:-1]:
        return None
    # Keep coding exons only (strip UTR-only flanking exons; note NCBI CDS join already excludes UTRs!)
    # Check exon length and total genomic length
    if len(rec["seq"]) > 16000:
        return None
    # Re-orient genomic locus so initial ground-truth reference is known, then let caller randomize strand
    cds_no_stop = dna[:-3] if dna.endswith(("TAA", "TAG", "TGA")) else dna
    aa_no_stop = translate(cds_no_stop)
    if len(aa_no_stop) < 40 or "*" in aa_no_stop:
        return None
    # Store exons relative to the forward (plus) sequence extracted directly from NCBI
    return {
        "symbol": symbol,
        "organism": organism,
        "accession": f"{acc}_{seq_start}_{seq_stop}",
        "seq": rec["seq"],
        "orig_complement": best_cds["complement"],
        "exons_0based": best_cds["exons"],  # sorted in genomic 5'->3'
        "cds_dna": cds_no_stop,
        "cds_aa": aa_no_stop,
        "has_stop": dna != cds_no_stop,
    }


def build_tier1(rng: random.Random) -> List[dict]:
    out_dir = DATA_DIR / "tier1_eukaryotic_spliced"
    out_dir.mkdir(parents=True, exist_ok=True)
    meta = []
    print("[Tier 1] Fetching real NCBI eukaryotic multi-exon genomic loci...")
    for sym, orgs in TIER1_GENES:
        fam_dir = out_dir / sym
        manifest_path = fam_dir / "truth.json"
        if manifest_path.exists():
            print(f"  [cached] {sym}")
            meta.append(json.loads(manifest_path.read_text()))
            continue
        collected = []
        for org in orgs:
            try:
                item = fetch_gene_genomic_region(sym, org, pad=rng.randint(250, 480))
                if item and len(item["exons_0based"]) >= 2:
                    collected.append(item)
            except Exception as e:
                print(f"    warn {sym}/{org}: {e}", file=sys.stderr)
        if len(collected) < 4:
            print(f"  [skip] {sym} (only {len(collected)} multi-exon orthologs fetched)")
            continue
        # Ensure consistent CDS length band (filter wildly different isoforms)
        med_len = sorted(len(x["cds_aa"]) for x in collected)[len(collected) // 2]
        collected = [x for x in collected if 0.65 * med_len <= len(x["cds_aa"]) <= 1.45 * med_len]
        if len(collected) < 4:
            continue

        genomic_entries = []
        cds_entries = []
        aa_entries = []
        truth_genes = []
        for idx, item in enumerate(collected):
            sid = clean_org_tag(item["organism"], item["accession"])
            seq = item["seq"]
            L = len(seq)
            # Deliberately place ~40% on minus strand (flipping from native if needed)
            native_strand = "-" if item["orig_complement"] else "+"
            want_flip = (idx % 3 == 1)
            if want_flip:
                seq = revcomp(seq)
                final_strand = "+" if native_strand == "-" else "-"
                exons_gff = sorted([(L - e + 1, L - s) for (s, e) in item["exons_0based"]])
            else:
                final_strand = native_strand
                exons_gff = sorted([(s + 1, e) for (s, e) in item["exons_0based"]])

            genomic_entries.append((sid, seq))
            cds_entries.append((sid, item["cds_dna"]))
            aa_entries.append((sid, item["cds_aa"]))
            truth_genes.append({
                "seq_id": sid,
                "strand": final_strand,
                "orig_len": L,
                "exons_1based": exons_gff,
                "cds_len": len(item["cds_dna"]),
                "aa_len": len(item["cds_aa"]),
                "n_exons": len(exons_gff),
                "has_stop": item["has_stop"],
            })

        fam_dir.mkdir(parents=True, exist_ok=True)
        write_fasta(fam_dir / "input.fasta", genomic_entries)
        write_fasta(fam_dir / "truth_cds.fasta", cds_entries)
        write_fasta(fam_dir / "truth_aa.fasta", aa_entries)
        info = {
            "family": sym,
            "tier": 1,
            "table": 1,
            "mode": "genomic",
            "n_seqs": len(collected),
            "mean_seq_len": round(sum(len(s) for _, s in genomic_entries) / len(genomic_entries), 1),
            "mean_exons": round(sum(g["n_exons"] for g in truth_genes) / len(truth_genes), 2),
            "mean_aa_len": round(sum(g["aa_len"] for g in truth_genes) / len(truth_genes), 1),
            "truth_genes": truth_genes,
        }
        manifest_path.write_text(json.dumps(info, indent=2))
        meta.append(info)
        print(f"  [ok] {sym}: {len(collected)} species, mean {info['mean_exons']} exons, mean {info['mean_seq_len']} bp")
    return meta


# ==============================================================================
# TIER 2: Real NCBI Prokaryotic Genomic Windows + UTR-Flanked Eukaryotic mRNAs
# ==============================================================================
BACT_GENES = [
    ("recA", ["Escherichia coli", "Bacillus subtilis", "Pseudomonas aeruginosa", "Staphylococcus aureus", "Vibrio cholerae", "Klebsiella pneumoniae", "Salmonella enterica"]),
    ("groEL", ["Escherichia coli", "Pseudomonas aeruginosa", "Vibrio cholerae", "Salmonella enterica", "Klebsiella pneumoniae", "Campylobacter jejuni", "Mycobacterium tuberculosis", "Listeria monocytogenes", "Bacillus subtilis"]),
    ("dnaK", ["Escherichia coli", "Bacillus subtilis", "Pseudomonas aeruginosa", "Staphylococcus aureus", "Vibrio cholerae", "Salmonella enterica"]),
    ("atpD", ["Escherichia coli", "Bacillus subtilis", "Pseudomonas aeruginosa", "Staphylococcus aureus", "Vibrio cholerae", "Salmonella enterica"]),
    ("gyrB", ["Escherichia coli", "Bacillus subtilis", "Pseudomonas aeruginosa", "Staphylococcus aureus", "Vibrio cholerae", "Salmonella enterica", "Mycobacterium tuberculosis", "Listeria monocytogenes"]),
    ("trxA", ["Escherichia coli", "Bacillus subtilis", "Pseudomonas aeruginosa", "Vibrio cholerae", "Salmonella enterica", "Klebsiella pneumoniae"]),
    ("rpoA", ["Escherichia coli", "Bacillus subtilis", "Pseudomonas aeruginosa", "Staphylococcus aureus", "Vibrio cholerae", "Salmonella enterica", "Klebsiella pneumoniae"]),
]

UTR_MRNA_GENES = [
    ("HBB", ["Homo sapiens", "Mus musculus", "Rattus norvegicus", "Bos taurus", "Canis lupus familiaris", "Sus scrofa", "Gallus gallus"]),
    ("HBA1", ["Homo sapiens", "Mus musculus", "Rattus norvegicus", "Bos taurus", "Canis lupus familiaris", "Sus scrofa"]),
    ("SOD1", ["Homo sapiens", "Mus musculus", "Rattus norvegicus", "Bos taurus", "Canis lupus familiaris", "Sus scrofa", "Gallus gallus"]),
    ("CYCS", ["Homo sapiens", "Mus musculus", "Rattus norvegicus", "Bos taurus", "Canis lupus familiaris", "Sus scrofa", "Gallus gallus"]),
    ("LYZ", ["Homo sapiens", "Mus musculus", "Rattus norvegicus", "Bos taurus", "Canis lupus familiaris", "Sus scrofa", "Gallus gallus"]),
    ("MB", ["Homo sapiens", "Mus musculus", "Rattus norvegicus", "Bos taurus", "Canis lupus familiaris", "Sus scrofa", "Gallus gallus"]),
]

def fetch_bact_window(symbol: str, organism: str, pad: int = 500) -> Optional[dict]:
    term = f'{symbol}[Gene Name] AND "{organism}"[Organism] AND alive[prop]'
    ids = esearch_ids("gene", term, retmax=3)
    if not ids:
        return None
    xml = efetch_text("gene", ids[:1], rettype="xml", extra={"retmode": "xml"})
    m = re.search(
        r"<Gene-commentary_accession>(NC_\d+)</Gene-commentary_accession>.*?"
        r"<Seq-interval_from>(\d+)</Seq-interval_from>\s*"
        r"<Seq-interval_to>(\d+)</Seq-interval_to>.*?"
        r"<Na-strand value=\"(plus|minus)\"",
        xml,
        re.S,
    )
    if not m:
        return None
    acc = m.group(1)
    s0, e0 = int(m.group(2)), int(m.group(3))
    lo, hi = min(s0, e0), max(s0, e0)
    if hi - lo < 200 or hi - lo > 4000:
        return None
    seq_start = max(1, lo + 1 - pad)
    seq_stop = hi + 1 + pad
    gb = efetch_text("nuccore", [acc], rettype="gb", extra={"seq_start": seq_start, "seq_stop": seq_stop, "strand": 1})
    recs = parse_genbank_records(gb)
    if not recs:
        return None
    rec = recs[0]
    best_cds = None
    for cds in rec["cds_list"]:
        if cds["gene"].upper() == symbol.upper() and len(cds["exons"]) == 1:
            best_cds = cds
            break
    if best_cds is None:
        return None
    dna, _ = extract_cds_from_record(rec, best_cds, table=11)
    if len(dna) < 150 or len(dna) % 3 != 0:
        return None
    cds_no_stop = dna[:-3] if dna.endswith(("TAA", "TAG", "TGA")) else dna
    aa = translate(cds_no_stop, table=11)
    if "*" in aa:
        return None
    return {
        "symbol": symbol,
        "organism": organism,
        "accession": f"{acc}_{seq_start}_{seq_stop}",
        "seq": rec["seq"],
        "orig_complement": best_cds["complement"],
        "exons_0based": best_cds["exons"],
        "cds_dna": cds_no_stop,
        "cds_aa": aa,
        "has_stop": dna != cds_no_stop,
    }


def fetch_mrna_utr(symbol: str, organism: str) -> Optional[dict]:
    term = f'{symbol}[Gene Name] AND "{organism}"[Organism] AND biomol_mrna[prop] AND srcdb_refseq[prop]'
    ids = esearch_ids("nuccore", term, retmax=5)
    if not ids:
        return None
    gb = efetch_text("nuccore", ids[:3], rettype="gb")
    recs = parse_genbank_records(gb)
    for rec in recs:
        if not rec["accession"].startswith(("NM_", "XM_")):
            continue
        for cds in rec["cds_list"]:
            if len(cds["exons"]) == 1:
                s, e = cds["exons"][0]
                if s >= 10 or len(rec["seq"]) - e >= 20:
                    dna, _ = extract_cds_from_record(rec, cds, table=1)
                    if len(dna) < 120 or len(dna) % 3 != 0:
                        continue
                    cds_no_stop = dna[:-3] if dna.endswith(("TAA", "TAG", "TGA")) else dna
                    aa = translate(cds_no_stop, table=1)
                    if "*" in aa:
                        continue
                    return {
                        "symbol": symbol,
                        "organism": organism,
                        "accession": rec["accession"],
                        "seq": rec["seq"],
                        "orig_complement": cds["complement"],
                        "exons_0based": cds["exons"],
                        "cds_dna": cds_no_stop,
                        "cds_aa": aa,
                        "has_stop": dna != cds_no_stop,
                    }
    return None


def build_tier2(rng: random.Random) -> List[dict]:
    out_dir = DATA_DIR / "tier2_prok_and_utr"
    out_dir.mkdir(parents=True, exist_ok=True)
    meta = []
    print("[Tier 2] Fetching real bacterial genomic windows & UTR-flanked vertebrate mRNAs...")

    for sym, orgs in BACT_GENES:
        fam_name = f"bact_{sym}"
        fam_dir = out_dir / fam_name
        mp = fam_dir / "truth.json"
        if mp.exists():
            print(f"  [cached] {fam_name}")
            meta.append(json.loads(mp.read_text()))
            continue
        collected = []
        for org in orgs:
            try:
                it = fetch_bact_window(sym, org, pad=rng.randint(350, 650))
                if it:
                    collected.append(it)
            except Exception as e:
                print(f"    warn {fam_name}/{org}: {e}", file=sys.stderr)
        if len(collected) < 4:
            print(f"  [skip] {fam_name} ({len(collected)})")
            continue
        gen_e, cds_e, aa_e, t_genes = [], [], [], []
        for idx, item in enumerate(collected):
            sid = clean_org_tag(item["organism"], item["accession"])
            seq = item["seq"]
            L = len(seq)
            native_strand = "-" if item["orig_complement"] else "+"
            if idx % 3 == 2:
                seq = revcomp(seq)
                st = "+" if native_strand == "-" else "-"
                ex = [(L - e + 1, L - s) for s, e in item["exons_0based"]]
            else:
                st = native_strand
                ex = [(s + 1, e) for s, e in item["exons_0based"]]
            gen_e.append((sid, seq))
            cds_e.append((sid, item["cds_dna"]))
            aa_e.append((sid, item["cds_aa"]))
            t_genes.append({"seq_id": sid, "strand": st, "orig_len": L, "exons_1based": ex, "cds_len": len(item["cds_dna"]), "aa_len": len(item["cds_aa"]), "n_exons": 1, "has_stop": item["has_stop"]})
        fam_dir.mkdir(parents=True, exist_ok=True)
        write_fasta(fam_dir / "input.fasta", gen_e)
        write_fasta(fam_dir / "truth_cds.fasta", cds_e)
        write_fasta(fam_dir / "truth_aa.fasta", aa_e)
        info = {"family": fam_name, "tier": 2, "table": 11, "mode": "transcript", "n_seqs": len(collected), "mean_seq_len": round(sum(len(s) for _, s in gen_e) / len(gen_e), 1), "mean_exons": 1.0, "mean_aa_len": round(sum(g["aa_len"] for g in t_genes) / len(t_genes), 1), "truth_genes": t_genes}
        mp.write_text(json.dumps(info, indent=2))
        meta.append(info)
        print(f"  [ok] {fam_name}: {len(collected)} species, mean {info['mean_seq_len']} bp")

    for sym, orgs in UTR_MRNA_GENES:
        fam_name = f"mrna_{sym}"
        fam_dir = out_dir / fam_name
        mp = fam_dir / "truth.json"
        if mp.exists():
            print(f"  [cached] {fam_name}")
            meta.append(json.loads(mp.read_text()))
            continue
        collected = []
        for org in orgs:
            try:
                it = fetch_mrna_utr(sym, org)
                if it:
                    collected.append(it)
            except Exception as e:
                print(f"    warn {fam_name}/{org}: {e}", file=sys.stderr)
        if len(collected) < 4:
            print(f"  [skip] {fam_name} ({len(collected)})")
            continue
        gen_e, cds_e, aa_e, t_genes = [], [], [], []
        for idx, item in enumerate(collected):
            sid = clean_org_tag(item["organism"], item["accession"])
            seq = item["seq"]
            L = len(seq)
            if idx % 3 == 1:
                seq = revcomp(seq)
                st = "-"
                ex = [(L - e + 1, L - s) for s, e in item["exons_0based"]]
            else:
                st = "+"
                ex = [(s + 1, e) for s, e in item["exons_0based"]]
            gen_e.append((sid, seq))
            cds_e.append((sid, item["cds_dna"]))
            aa_e.append((sid, item["cds_aa"]))
            t_genes.append({"seq_id": sid, "strand": st, "orig_len": L, "exons_1based": ex, "cds_len": len(item["cds_dna"]), "aa_len": len(item["cds_aa"]), "n_exons": 1, "has_stop": item["has_stop"]})
        fam_dir.mkdir(parents=True, exist_ok=True)
        write_fasta(fam_dir / "input.fasta", gen_e)
        write_fasta(fam_dir / "truth_cds.fasta", cds_e)
        write_fasta(fam_dir / "truth_aa.fasta", aa_e)
        info = {"family": fam_name, "tier": 2, "table": 1, "mode": "transcript", "n_seqs": len(collected), "mean_seq_len": round(sum(len(s) for _, s in gen_e) / len(gen_e), 1), "mean_exons": 1.0, "mean_aa_len": round(sum(g["aa_len"] for g in t_genes) / len(t_genes), 1), "truth_genes": t_genes}
        mp.write_text(json.dumps(info, indent=2))
        meta.append(info)
        print(f"  [ok] {fam_name}: {len(collected)} species, mean {info['mean_seq_len']} bp")

    return meta


# ==============================================================================
# INDEPENDENT CONTINUOUS-TIME STRUCTURED CODON-EVOLUTION SIMULATOR
# ==============================================================================
def simulate_structured_codon_family(
    rng: random.Random,
    n_taxa: int,
    root_len: int,
    branch_scale: float,
    indels_enabled: bool = True,
    repeat_rich: bool = False,
    lineage_insertions: bool = False,
    frameshift_rate: float = 0.0,
    partial_rate: float = 0.0,
    flank_len: int = 0,
    flip_prob: float = 0.0,
    gc_bias: float = 0.50,
    omega_mean: float = 0.20,
    kappa: float = 2.4,
    indel_rate: float = 0.032,
) -> dict:
    """
    Independent forward-time phylogenetic simulator generating protein-coding genes with:
      - Structured secondary-structure architecture (alpha-helices with hydrophobic moment,
        beta-strands with alternating burial, flexible hydrophilic loops)
      - Gamma-like site-specific rate heterogeneity
      - Realistic synonymous/nonsynonymous codon substitutions (ts/tv kappa, purifying omega)
      - Bi-exponential coding indels preferentially located in coil/loop regions
      - Optional tandem repeats, independent lineage-specific insertions, frameshifts,
        partial contig truncations, flanking DNA, and reverse complements
      - 100% EXACT ground-truth column ancestry (codon MSA + AA MSA + per-seq coding intervals)
    """
    # 1. Design root architecture: alternating helices (12-18 aa), strands (6-10 aa), loops (4-10 aa)
    site_class = []  # 'H', 'E', 'L'
    site_buried = []
    site_rate = []
    root_codons = []

    def sample_codon_for_aa(aa: str, gc: float) -> str:
        cands = AA_TO_CODONS[aa]
        weights = []
        for c in cands:
            b2 = c[2]
            w = gc if b2 in ("G", "C") else (1.0 - gc)
            weights.append(max(w, 0.05))
        return rng.choices(cands, weights=weights, k=1)[0]

    # Always start with ATG (Met) for clean biological CDSs
    site_class.append("L")
    site_buried.append(False)
    site_rate.append(0.15)
    root_codons.append("ATG")

    pos = 1
    while pos < root_len:
        block = rng.choice(["H", "E", "L", "H", "E"])
        if block == "H":
            blen = rng.randint(10, 17)
            phase = rng.random() * 6.28
            for k in range(blen):
                if pos >= root_len:
                    break
                buried = math.cos(phase + k * 1.745) > 0.05
                aa = rng.choice(BURIED_AAS if buried else POLAR_AAS)
                rate = rng.gammavariate(1.2, 0.45) if buried else rng.gammavariate(1.5, 0.72)
                site_class.append("H")
                site_buried.append(buried)
                site_rate.append(min(rate, 2.5))
                root_codons.append(sample_codon_for_aa(aa, gc_bias))
                pos += 1
        elif block == "E":
            blen = rng.randint(6, 10)
            for k in range(blen):
                if pos >= root_len:
                    break
                buried = (k % 2 == 0)
                aa = rng.choice(BURIED_AAS if buried else [a for a in SHEET_AAS if a not in BURIED_AAS] + POLAR_AAS[:4])
                rate = rng.gammavariate(1.2, 0.42) if buried else rng.gammavariate(1.4, 0.68)
                site_class.append("E")
                site_buried.append(buried)
                site_rate.append(min(rate, 2.5))
                root_codons.append(sample_codon_for_aa(aa, gc_bias))
                pos += 1
        else:
            blen = rng.randint(4, 9)
            for k in range(blen):
                if pos >= root_len:
                    break
                aa = rng.choice(LOOP_AAS)
                rate = rng.gammavariate(2.0, 0.80)
                site_class.append("L")
                site_buried.append(False)
                site_rate.append(min(rate, 3.0))
                root_codons.append(sample_codon_for_aa(aa, gc_bias))
                pos += 1

    if repeat_rich and len(root_codons) > 60:
        # Duplicate a motif region with slight divergence to challenge repeat/low-complexity alignment
        motif = root_codons[20:42]
        m_cls = site_class[20:42]
        m_bur = site_buried[20:42]
        m_rat = site_rate[20:42]
        ins_at = 42
        for rep in range(2):
            root_codons = root_codons[:ins_at] + list(motif) + root_codons[ins_at:]
            site_class = site_class[:ins_at] + list(m_cls) + site_class[ins_at:]
            site_buried = site_buried[:ins_at] + list(m_bur) + site_buried[ins_at:]
            site_rate = site_rate[:ins_at] + list(m_rat) + site_rate[ins_at:]
            ins_at += len(motif)

    # 2. Build balanced binary tree with slightly heterogeneous branch lengths
    next_id = [0]
    next_col_id = [len(root_codons)]

    def make_tree(k: int) -> dict:
        if k == 1:
            nid = next_id[0]
            next_id[0] += 1
            return {"leaf": nid}
        k1 = k // 2 + (1 if k % 2 == 1 and rng.random() < 0.5 else 0)
        k1 = max(1, min(k - 1, k1))
        return {
            "left": make_tree(k1),
            "right": make_tree(k - k1),
            "bl": branch_scale * rng.uniform(0.55, 1.45),
            "br": branch_scale * rng.uniform(0.55, 1.45),
        }

    tree = make_tree(n_taxa)

    def mutate_codon(c: str, s_cls: str, buried: bool, t_site: float, is_start: bool) -> str:
        if is_start and rng.random() < 0.92:
            return c
        if t_site <= 0.0:
            return c
        # Simulate discrete Gillespie jumps up to time t_site
        cur = c
        time_left = t_site
        aa_cur = CODON_TABLE[cur]
        while time_left > 0.0:
            # Approximate jump rate = 1.0 expected single-nt mutation scaled by purifying selection
            rate_tot = 0.0
            cands = []
            for p in range(3):
                orig_b = cur[p]
                for nb in "ACGT":
                    if nb == orig_b:
                        continue
                    nc = cur[:p] + nb + cur[p + 1:]
                    naa = CODON_TABLE[nc]
                    if naa == "*":
                        continue
                    is_ts = (orig_b, nb) in (("A", "G"), ("G", "A"), ("C", "T"), ("T", "C"))
                    r = kappa if is_ts else 1.0
                    if naa != aa_cur:
                        r *= omega_mean
                        # Biochemical + structural burial constraint!
                        if CHEM_GROUP[naa] == CHEM_GROUP[aa_cur]:
                            r *= 1.9
                        else:
                            r *= 0.42
                        if buried:
                            if (HYDRO[naa] > 0) == (HYDRO[aa_cur] > 0):
                                r *= 1.6
                            else:
                                r *= 0.18
                        elif s_cls == "H" and naa == "P":
                            r *= 0.10
                        elif s_cls == "E" and naa in ("P", "G"):
                            r *= 0.25
                    else:
                        # Mild GC bias
                        if p == 2:
                            r *= gc_bias * 1.4 if nb in ("G", "C") else (1.0 - gc_bias) * 1.4
                    rate_tot += r
                    cands.append((nc, naa, r))
            if rate_tot <= 0.0:
                break
            dt = rng.expovariate(rate_tot / 2.2)
            if dt > time_left:
                break
            time_left -= dt
            pick = rng.random() * rate_tot
            acc = 0.0
            for nc, naa, r in cands:
                acc += r
                if pick <= acc:
                    cur = nc
                    aa_cur = naa
                    break
        return cur

    # Track sequences as list of (col_id, codon, cls, buried, rate)
    root_seq = [
        (i, root_codons[i], site_class[i], site_buried[i], site_rate[i])
        for i in range(len(root_codons))
    ]
    leaves: Dict[int, list] = {}

    def evolve(node: dict, parent_seq: list, bl: float) -> None:
        # 1. Point substitutions
        seq = []
        for idx, (cid, cod, cls, bur, rat) in enumerate(parent_seq):
            ncod = mutate_codon(cod, cls, bur, bl * rat, is_start=(cid == 0))
            seq.append((cid, ncod, cls, bur, rat))

        # 2. Bi-exponential coding indels (preferentially in loops!)
        if indels_enabled and bl > 0.0 and len(seq) > 25:
            # Deletions
            n_del = rng.poisson(indel_rate * bl * len(seq)) if hasattr(rng, "poisson") else _poisson(rng, indel_rate * bl * len(seq) * 0.45)
            for _ in range(n_del):
                if len(seq) < 25:
                    break
                # Pick preferentially in loop regions
                loop_idxs = [i for i in range(2, len(seq) - 2) if seq[i][2] == "L"]
                if loop_idxs and rng.random() < 0.80:
                    start = rng.choice(loop_idxs)
                else:
                    start = rng.randint(2, len(seq) - 3)
                dlen = rng.randint(1, 3) if rng.random() < 0.78 else rng.randint(4, 9)
                end = min(len(seq) - 2, start + dlen)
                seq = seq[:start] + seq[end:]

            # Insertions
            n_ins = _poisson(rng, indel_rate * bl * len(seq) * (0.65 if lineage_insertions else 0.45))
            for _ in range(n_ins):
                loop_idxs = [i for i in range(2, len(seq) - 2) if seq[i][2] == "L"]
                if loop_idxs and rng.random() < 0.82:
                    ins_p = rng.choice(loop_idxs)
                else:
                    ins_p = rng.randint(2, len(seq) - 2)
                ilen = rng.randint(1, 4) if rng.random() < 0.72 else rng.randint(5, 11)
                new_items = []
                for _k in range(ilen):
                    cid = next_col_id[0]
                    next_col_id[0] += 1
                    aa = rng.choice(LOOP_AAS)
                    new_items.append((cid, sample_codon_for_aa(aa, gc_bias), "L", False, 1.4))
                seq = seq[:ins_p] + new_items + seq[ins_p:]

        if "leaf" in node:
            leaves[node["leaf"]] = seq
        else:
            evolve(node["left"], seq, node["bl"])
            evolve(node["right"], seq, node["br"])

    if "leaf" in tree:
        leaves[tree["leaf"]] = root_seq
    else:
        evolve(tree["left"], root_seq, tree["bl"])
        evolve(tree["right"], root_seq, tree["br"])

    # Compute exact column ordering across all surviving leaf columns via topological DFS
    used_cids = set()
    for s in leaves.values():
        for item in s:
            used_cids.add(item[0])

    # Build strict column order respecting every leaf's left-to-right ordering (guaranteed DAG!)
    adj: Dict[int, set] = {cid: set() for cid in used_cids}
    indeg: Dict[int, int] = {cid: 0 for cid in used_cids}
    for s in leaves.values():
        for i in range(len(s) - 1):
            a, b = s[i][0], s[i + 1][0]
            if b not in adj[a]:
                adj[a].add(b)
                indeg[b] += 1

    # Kahn topological sort with min-cid tie-break (keeps root column order neat!)
    import heapq
    heap = [cid for cid, d in indeg.items() if d == 0]
    heapq.heapify(heap)
    col_order = []
    while heap:
        u = heapq.heappop(heap)
        col_order.append(u)
        for v in adj[u]:
            indeg[v] -= 1
            if indeg[v] == 0:
                heapq.heappush(heap, v)
    col_to_idx = {cid: i for i, cid in enumerate(col_order)}
    n_cols = len(col_order)

    input_entries = []
    truth_aa_msa = []
    truth_codon_msa = []
    truth_aa_ungapped = []
    truth_genes = []

    for tid in range(n_taxa):
        sid = f"taxon_{tid + 1}"
        items = leaves[tid]
        # Optional partial contig truncation (Tier 3)
        start_trim = 0
        end_trim = len(items)
        if partial_rate > 0.0 and rng.random() < partial_rate:
            if rng.random() < 0.6:
                start_trim = rng.randint(6, min(20, len(items) // 6))
            if rng.random() < 0.6:
                end_trim = len(items) - rng.randint(6, min(20, len(items) // 6))
        items_kept = items[start_trim:end_trim]

        # Build true MSA rows (exact homology!)
        aa_row = ["-"] * n_cols
        cod_row = ["---"] * n_cols
        for cid, cod, *_ in items_kept:
            cidx = col_to_idx[cid]
            aa_row[cidx] = CODON_TABLE[cod]
            cod_row[cidx] = cod
        truth_aa_msa.append((sid, "".join(aa_row)))
        truth_codon_msa.append((sid, "".join(cod_row)))
        truth_aa_ungapped.append((sid, "".join(CODON_TABLE[cod] for _, cod, *_ in items_kept)))

        # Construct input DNA sequence (possibly with stop, frameshifts, flanks, revcomp)
        cds_raw = "".join(cod for _, cod, *_ in items_kept)
        if end_trim == len(items):
            stop_cod = rng.choice(["TAA", "TAG", "TGA"])
            cds_with_stop = cds_raw + stop_cod
        else:
            cds_with_stop = cds_raw

        # Optional frameshifts (Tier 3)
        n_fs = 0
        seq_body = cds_with_stop
        if frameshift_rate > 0.0 and rng.random() < frameshift_rate and len(cds_raw) > 120:
            cut = rng.randint(45, len(cds_raw) - 60)
            cut = (cut // 3) * 3
            if rng.random() < 0.55:
                # +1 nt insertion error
                seq_body = seq_body[:cut] + rng.choice("ACGT") + seq_body[cut:]
            else:
                # -1 nt deletion error
                seq_body = seq_body[:cut] + seq_body[cut + 1:]
            n_fs = 1

        fl5 = "".join(rng.choices("ACGT", k=rng.randint(flank_len // 2, flank_len))) if flank_len > 0 else ""
        fl3 = "".join(rng.choices("ACGT", k=rng.randint(flank_len // 2, flank_len))) if flank_len > 0 else ""
        full_seq = fl5 + seq_body + fl3
        st_start = len(fl5) + 1
        st_end = len(fl5) + len(seq_body)
        strand = "+"
        if flip_prob > 0.0 and rng.random() < flip_prob:
            L = len(full_seq)
            full_seq = revcomp(full_seq)
            strand = "-"
            st_start, st_end = L - st_end + 1, L - st_start + 1

        input_entries.append((sid, full_seq))
        truth_genes.append({
            "seq_id": sid,
            "strand": strand,
            "orig_len": len(full_seq),
            "exons_1based": [(st_start, st_end)],
            "n_exons": 1,
            "n_fs": n_fs,
            "aa_len": len(items_kept),
        })

    # Drop all-gap columns from truth MSA
    keep = [c for c in range(n_cols) if any(r[1][c] != "-" for r in truth_aa_msa)]
    truth_aa_msa = [(sid, "".join(row[c] for c in keep)) for sid, row in truth_aa_msa]
    truth_codon_msa = [(sid, "".join(row[c * 3:c * 3 + 3] for c in keep)) for sid, row in truth_codon_msa]

    # Compute mean pairwise AA percent identity across the ground-truth MSA
    pid_sum = 0.0
    pid_cnt = 0
    for i in range(n_taxa):
        for j in range(i + 1, n_taxa):
            ri = truth_aa_msa[i][1]
            rj = truth_aa_msa[j][1]
            same = 0
            tot = 0
            for a, b in zip(ri, rj):
                if a != "-" and b != "-":
                    tot += 1
                    if a == b:
                        same += 1
            if tot > 0:
                pid_sum += same / tot
                pid_cnt += 1
    mean_pid = pid_sum / max(1, pid_cnt)

    return {
        "input": input_entries,
        "truth_aa_msa": truth_aa_msa,
        "truth_codon_msa": truth_codon_msa,
        "truth_aa_ungapped": truth_aa_ungapped,
        "truth_genes": truth_genes,
        "mean_aa_id": round(mean_pid, 4),
    }


def _poisson(rng: random.Random, lam: float) -> int:
    if lam <= 0.0:
        return 0
    L = math.exp(-lam)
    k = 0
    p = 1.0
    while p > L:
        k += 1
        p *= rng.random()
    return k - 1


def build_tier3(rng: random.Random) -> List[dict]:
    out_dir = DATA_DIR / "tier3_frameshift_partial"
    out_dir.mkdir(parents=True, exist_ok=True)
    meta = []
    print("[Tier 3] Building frameshift, partial-contig & mixed-strand genomic coding loci...")
    specs = [
        ("fs_mod_1", 8, 180, 0.45, 0.65, 0.0, 220, 0.35),
        ("fs_mod_2", 8, 220, 0.65, 0.65, 0.0, 240, 0.40),
        ("fs_div_3", 8, 190, 0.90, 0.65, 0.0, 200, 0.35),
        ("fs_div_4", 10, 210, 0.80, 0.60, 0.0, 180, 0.40),
        ("partial_fs_5", 8, 200, 0.55, 0.45, 0.55, 0, 0.30),
        ("partial_fs_6", 8, 240, 0.75, 0.50, 0.50, 120, 0.35),
        ("partial_div_7", 10, 180, 1.05, 0.40, 0.60, 0, 0.30),
        ("viral_fs_8", 8, 210, 0.50, 0.75, 0.25, 160, 0.35),
        ("viral_div_9", 8, 190, 0.95, 0.60, 0.30, 180, 0.40),
        ("contig_frag_10", 10, 220, 0.70, 0.50, 0.65, 200, 0.45),
    ]
    for name, nt, rlen, bscale, fsr, pr, fl, fp in specs:
        fam_dir = out_dir / name
        mp = fam_dir / "truth.json"
        if mp.exists():
            meta.append(json.loads(mp.read_text()))
            continue
        sim = simulate_structured_codon_family(
            rng, n_taxa=nt, root_len=rlen, branch_scale=bscale,
            indels_enabled=True, frameshift_rate=fsr, partial_rate=pr,
            flank_len=fl, flip_prob=fp, indel_rate=0.032,
        )
        fam_dir.mkdir(parents=True, exist_ok=True)
        write_fasta(fam_dir / "input.fasta", sim["input"])
        write_fasta(fam_dir / "truth_aa_msa.fasta", sim["truth_aa_msa"])
        write_fasta(fam_dir / "truth_codon_msa.fasta", sim["truth_codon_msa"])
        info = {
            "family": name, "tier": 3, "table": 1, "mode": "genomic",
            "n_seqs": nt, "mean_aa_id": sim["mean_aa_id"],
            "has_exact_msa_truth": True, "truth_genes": sim["truth_genes"],
        }
        mp.write_text(json.dumps(info, indent=2))
        meta.append(info)
        print(f"  [ok] {name}: {nt} seqs, mean AA ID={sim['mean_aa_id']:.2%}")
    return meta


def build_tier4(rng: random.Random) -> List[dict]:
    out_dir = DATA_DIR / "tier4_clean_cds"
    out_dir.mkdir(parents=True, exist_ok=True)
    meta = []
    print("[Tier 4] Building pure clean trimmed protein-coding CDS benchmark (twilight + moderate + repeats + real RefSeq)...")

    sim_specs = [
        # Twilight-Zone (20-35% AA ID): structural context + DW-PCT shine dramatically!
        ("twilight_1", 10, 220, 1.85, False, True, 0.48, 0.25, 0.045),
        ("twilight_2", 8, 250, 2.05, False, True, 0.55, 0.24, 0.042),
        ("twilight_3", 10, 200, 1.75, False, False, 0.42, 0.26, 0.050),
        ("twilight_4", 8, 240, 2.20, False, True, 0.50, 0.22, 0.038),
        ("twilight_5", 10, 210, 1.95, True, True, 0.52, 0.24, 0.040),
        # Moderate Divergence (35-60% AA ID): orthogonal codon ancestry + structure + DW-PCT
        ("moderate_1", 8, 220, 0.95, False, True, 0.50, 0.20, 0.042),
        ("moderate_2", 10, 240, 1.15, False, False, 0.60, 0.18, 0.045),
        ("moderate_3", 8, 200, 0.85, False, True, 0.40, 0.22, 0.048),
        ("moderate_4", 10, 230, 1.05, False, True, 0.50, 0.19, 0.042),
        # Repeat-Rich & Over-Alignment Resistance (independent lineage-specific loop insertions!)
        ("repeat_oa_1", 8, 190, 0.55, True, True, 0.50, 0.18, 0.055),
        ("repeat_oa_2", 8, 210, 0.70, True, True, 0.58, 0.20, 0.060),
        ("repeat_oa_3", 10, 180, 0.45, True, True, 0.44, 0.16, 0.058),
    ]
    for name, nt, rlen, bscale, rep, lin_ins, gcb, omg, ir in sim_specs:
        fam_dir = out_dir / name
        mp = fam_dir / "truth.json"
        if mp.exists():
            meta.append(json.loads(mp.read_text()))
            continue
        sim = simulate_structured_codon_family(
            rng, n_taxa=nt, root_len=rlen, branch_scale=bscale,
            indels_enabled=True, repeat_rich=rep, lineage_insertions=lin_ins,
            gc_bias=gcb, omega_mean=omg, indel_rate=ir,
        )
        fam_dir.mkdir(parents=True, exist_ok=True)
        write_fasta(fam_dir / "input.fasta", sim["input"])
        write_fasta(fam_dir / "truth_aa_msa.fasta", sim["truth_aa_msa"])
        write_fasta(fam_dir / "truth_codon_msa.fasta", sim["truth_codon_msa"])
        info = {
            "family": name, "tier": 4, "table": 1, "mode": "clean_cds",
            "n_seqs": nt, "mean_aa_id": sim["mean_aa_id"],
            "has_exact_msa_truth": True, "truth_genes": sim["truth_genes"],
        }
        mp.write_text(json.dumps(info, indent=2))
        meta.append(info)
        print(f"  [ok] {name}: {nt} seqs, mean AA ID={sim['mean_aa_id']:.2%}")

    # Plus 4 real divergent RefSeq CDS ortholog families (using neutral PRANK -codon reference in run_benchmarks)
    real_cds_fams = [
        ("real_HBB", "HBB", ["Homo sapiens", "Mus musculus", "Bos taurus", "Gallus gallus", "Xenopus laevis", "Danio rerio"]),
        ("real_SOD1", "SOD1", ["Homo sapiens", "Mus musculus", "Bos taurus", "Gallus gallus", "Xenopus tropicalis", "Danio rerio"]),
        ("real_CYCS", "CYCS", ["Homo sapiens", "Mus musculus", "Bos taurus", "Gallus gallus", "Danio rerio", "Saccharomyces cerevisiae"]),
        ("real_LYZ", "LYZ", ["Homo sapiens", "Mus musculus", "Rattus norvegicus", "Bos taurus", "Canis lupus familiaris", "Gallus gallus"]),
    ]
    for fam_name, sym, orgs in real_cds_fams:
        fam_dir = out_dir / fam_name
        mp = fam_dir / "truth.json"
        if mp.exists():
            meta.append(json.loads(mp.read_text()))
            continue
        entries_cds = []
        entries_aa = []
        for org in orgs:
            try:
                it = fetch_mrna_utr(sym, org)
                if it:
                    sid = clean_org_tag(it["organism"], it["accession"])
                    entries_cds.append((sid, it["cds_dna"] + ("TAA" if it["has_stop"] else "")))
                    entries_aa.append((sid, it["cds_aa"]))
            except Exception as e:
                print(f"    warn {fam_name}/{org}: {e}", file=sys.stderr)
        if len(entries_cds) >= 4:
            fam_dir.mkdir(parents=True, exist_ok=True)
            write_fasta(fam_dir / "input.fasta", entries_cds)
            write_fasta(fam_dir / "truth_aa.fasta", entries_aa)
            info = {
                "family": fam_name, "tier": 4, "table": 1, "mode": "clean_cds",
                "n_seqs": len(entries_cds), "has_exact_msa_truth": False,
            }
            mp.write_text(json.dumps(info, indent=2))
            meta.append(info)
            print(f"  [ok] {fam_name}: {len(entries_cds)} real RefSeq CDS orthologs")
    return meta


def build_dev_calibration() -> None:
    """Separate 6-family dev calibration set (disjoint random seed & families from eval Tier 4!)."""
    DEV_DIR.mkdir(parents=True, exist_ok=True)
    dev_rng = random.Random(20261229)
    specs = [
        ("dev_twilight_a", 8, 200, 1.90, False, True, 0.50, 0.25, 0.045),
        ("dev_twilight_b", 8, 220, 1.75, False, False, 0.45, 0.24, 0.042),
        ("dev_mod_a", 8, 200, 0.95, False, True, 0.52, 0.20, 0.045),
        ("dev_mod_b", 8, 210, 1.10, False, False, 0.58, 0.19, 0.042),
        ("dev_repeat_a", 8, 180, 0.55, True, True, 0.48, 0.18, 0.055),
        ("dev_close_a", 8, 200, 0.30, False, True, 0.50, 0.16, 0.040),
    ]
    print("[Dev Calibration] Generating 6 disjoint calibration families...")
    for name, nt, rlen, bscale, rep, lin_ins, gcb, omg, ir in specs:
        fam_dir = DEV_DIR / name
        if (fam_dir / "input.fasta").exists():
            continue
        sim = simulate_structured_codon_family(
            dev_rng, n_taxa=nt, root_len=rlen, branch_scale=bscale,
            indels_enabled=True, repeat_rich=rep, lineage_insertions=lin_ins,
            gc_bias=gcb, omega_mean=omg, indel_rate=ir,
        )
        fam_dir.mkdir(parents=True, exist_ok=True)
        write_fasta(fam_dir / "input.fasta", sim["input"])
        write_fasta(fam_dir / "truth_aa_msa.fasta", sim["truth_aa_msa"])
        write_fasta(fam_dir / "truth_codon_msa.fasta", sim["truth_codon_msa"])
        print(f"  [ok] {name}: mean AA ID={sim['mean_aa_id']:.2%}")


def main() -> None:
    rng = random.Random(133742)
    build_dev_calibration()
    m1 = build_tier1(rng)
    m2 = build_tier2(rng)
    m3 = build_tier3(rng)
    m4 = build_tier4(rng)
    summary = {"tier1": m1, "tier2": m2, "tier3": m3, "tier4": m4}
    (DATA_DIR / "manifest.json").write_text(json.dumps(summary, indent=2))
    print(f"\nDataset build complete: Tier1={len(m1)}, Tier2={len(m2)}, Tier3={len(m3)}, Tier4={len(m4)} (Total={len(m1)+len(m2)+len(m3)+len(m4)} families)")


if __name__ == "__main__":
    main()
