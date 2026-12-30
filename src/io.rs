use crate::genetic_code::{aa_to_char, DiscoveredGene};
use serde::{Deserialize, Serialize};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

#[derive(Clone, Debug)]
pub struct FastaRecord {
    pub id: String,
    pub description: String,
    pub seq: Vec<u8>,
}

fn is_valid_raw_iupac_nt(u: u8) -> bool {
    matches!(
        u,
        b'A' | b'C'
            | b'G'
            | b'T'
            | b'U'
            | b'N'
            | b'R'
            | b'Y'
            | b'S'
            | b'W'
            | b'K'
            | b'M'
            | b'B'
            | b'D'
            | b'H'
            | b'V'
    )
}

fn is_valid_aligned_char(u: u8) -> bool {
    is_valid_raw_iupac_nt(u)
        || matches!(
            u,
            b'-' | b'!'
                | b'*'
                | b'.'
                | b'X'
                | b'E'
                | b'F'
                | b'I'
                | b'L'
                | b'P'
                | b'Q'
                | b'Z'
                | b'J'
                | b'O'
        )
}

fn read_fasta_internal(path: &Path, allow_aligned_chars: bool) -> Result<Vec<FastaRecord>, String> {
    let file =
        File::open(path).map_err(|e| format!("Failed to open '{}': {}", path.display(), e))?;
    let reader = BufReader::new(file);
    let mut records = Vec::new();
    let mut seen_ids = std::collections::BTreeSet::new();
    let mut cur_id: Option<String> = None;
    let mut cur_desc = String::new();
    let mut cur_seq = Vec::new();

    for (line_no, line_res) in reader.lines().enumerate() {
        let line = line_res.map_err(|e| format!("Read error in '{}': {}", path.display(), e))?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix('>') {
            if let Some(id) = cur_id.take() {
                records.push(FastaRecord {
                    id,
                    description: std::mem::take(&mut cur_desc),
                    seq: std::mem::take(&mut cur_seq),
                });
            }
            let mut parts = rest.split_whitespace();
            let id = parts
                .next()
                .filter(|s| !s.is_empty())
                .ok_or_else(|| {
                    format!(
                        "Empty FASTA sequence header at {}:{}",
                        path.display(),
                        line_no + 1
                    )
                })?
                .to_string();
            if !seen_ids.insert(id.clone()) {
                return Err(format!(
                    "Duplicate FASTA sequence ID '{}' in '{}' (line {})",
                    id,
                    path.display(),
                    line_no + 1
                ));
            }
            cur_desc = rest.to_string();
            cur_id = Some(id);
        } else if let Some(ref active_id) = cur_id {
            for &b in trimmed.as_bytes() {
                if b.is_ascii_whitespace() {
                    continue;
                }
                let u = b.to_ascii_uppercase();
                let valid = if allow_aligned_chars {
                    is_valid_aligned_char(u)
                } else {
                    is_valid_raw_iupac_nt(u)
                };
                if !valid {
                    return Err(format!(
                        "Invalid character '{}' (0x{:02x}) in sequence '{}' at {}:{}",
                        if b.is_ascii_graphic() { b as char } else { '?' },
                        b,
                        active_id,
                        path.display(),
                        line_no + 1
                    ));
                }
                cur_seq.push(if u == b'U' { b'T' } else { u });
            }
        } else {
            return Err(format!(
                "Unexpected sequence data before first '>' FASTA header at {}:{}",
                path.display(),
                line_no + 1
            ));
        }
    }
    if let Some(id) = cur_id.take() {
        records.push(FastaRecord {
            id,
            description: cur_desc,
            seq: cur_seq,
        });
    }
    if records.is_empty() {
        return Err(format!("No FASTA records found in '{}'", path.display()));
    }
    Ok(records)
}

/// Reads raw nucleotide FASTA records, uppercasing nucleotides, converting RNA 'U' to 'T',
/// and strictly rejecting duplicate sequence IDs and non-IUPAC characters.
pub fn read_fasta(path: &Path) -> Result<Vec<FastaRecord>, String> {
    read_fasta_internal(path, false)
}

/// Reads an aligned FASTA file preserving '-' gap and '!' frameshift pad characters.
pub fn read_aligned_fasta(path: &Path) -> Result<Vec<(String, Vec<u8>)>, String> {
    let recs = read_fasta_internal(path, true)?;
    let aln_len = recs[0].seq.len();
    for r in &recs {
        if r.seq.len() != aln_len {
            return Err(format!(
                "Alignment length mismatch in '{}': '{}' has {} vs {}",
                path.display(),
                r.id,
                r.seq.len(),
                aln_len
            ));
        }
    }
    Ok(recs.into_iter().map(|r| (r.id, r.seq)).collect())
}

pub fn write_fasta_strings(
    path: &Path,
    entries: &[(String, String)],
    wrap: usize,
) -> Result<(), String> {
    let file =
        File::create(path).map_err(|e| format!("Failed to create '{}': {}", path.display(), e))?;
    let mut w = BufWriter::new(file);
    for (id, seq) in entries {
        writeln!(w, ">{}", id).map_err(|e| e.to_string())?;
        if wrap == 0 {
            writeln!(w, "{}", seq).map_err(|e| e.to_string())?;
        } else {
            for chunk in seq.as_bytes().chunks(wrap) {
                w.write_all(chunk).map_err(|e| e.to_string())?;
                writeln!(w).map_err(|e| e.to_string())?;
            }
        }
    }
    w.flush().map_err(|e| e.to_string())
}

pub fn write_clustal(path: &Path, entries: &[(String, String)]) -> Result<(), String> {
    let file =
        File::create(path).map_err(|e| format!("Failed to create '{}': {}", path.display(), e))?;
    let mut w = BufWriter::new(file);
    writeln!(w, "CLUSTAL W (CODEXA multiple sequence alignment)\n").map_err(|e| e.to_string())?;
    if entries.is_empty() {
        return Ok(());
    }
    let len = entries[0].1.len();
    let max_name = entries
        .iter()
        .map(|(n, _)| n.len().min(28))
        .max()
        .unwrap_or(10)
        + 2;
    let block = 60;
    let mut pos = 0usize;
    while pos < len {
        let end = (pos + block).min(len);
        for (name, seq) in entries {
            let short = if name.len() > 28 { &name[..28] } else { name };
            writeln!(w, "{:<width$}{}", short, &seq[pos..end], width = max_name)
                .map_err(|e| e.to_string())?;
        }
        writeln!(w).map_err(|e| e.to_string())?;
        pos = end;
    }
    w.flush().map_err(|e| e.to_string())
}

pub fn write_phylip(path: &Path, entries: &[(String, String)]) -> Result<(), String> {
    let file =
        File::create(path).map_err(|e| format!("Failed to create '{}': {}", path.display(), e))?;
    let mut w = BufWriter::new(file);
    let len = entries.first().map(|(_, s)| s.len()).unwrap_or(0);
    writeln!(w, "{} {}", entries.len(), len).map_err(|e| e.to_string())?;
    for (name, seq) in entries {
        writeln!(w, "{} {}", name, seq).map_err(|e| e.to_string())?;
    }
    w.flush().map_err(|e| e.to_string())
}

pub fn write_stockholm(
    path: &Path,
    entries: &[(String, String)],
    col_conf: Option<&[f32]>,
) -> Result<(), String> {
    let file =
        File::create(path).map_err(|e| format!("Failed to create '{}': {}", path.display(), e))?;
    let mut w = BufWriter::new(file);
    writeln!(w, "# STOCKHOLM 1.0").map_err(|e| e.to_string())?;
    let max_name = entries.iter().map(|(n, _)| n.len()).max().unwrap_or(10) + 2;
    for (name, seq) in entries {
        writeln!(w, "{:<width$}{}", name, seq, width = max_name).map_err(|e| e.to_string())?;
    }
    if let Some(conf) = col_conf {
        let mut s = String::with_capacity(conf.len());
        for &c in conf {
            let d = (c * 9.99).clamp(0.0, 9.0) as u8;
            s.push((b'0' + d) as char);
        }
        writeln!(w, "{:<width$}{}", "#=GC PP_cons", s, width = max_name)
            .map_err(|e| e.to_string())?;
    }
    writeln!(w, "//").map_err(|e| e.to_string())?;
    w.flush().map_err(|e| e.to_string())
}

/// Writes exact 1-based strand-corrected GFF3 gene, mRNA, exon, CDS, intron, and frameshift features.
pub fn write_gff3(path: &Path, genes: &[DiscoveredGene]) -> Result<(), String> {
    let file =
        File::create(path).map_err(|e| format!("Failed to create '{}': {}", path.display(), e))?;
    let mut w = BufWriter::new(file);
    writeln!(w, "##gff-version 3").map_err(|e| e.to_string())?;
    for (gi, g) in genes.iter().enumerate() {
        if g.exons.is_empty() {
            continue;
        }
        let gene_start = g.exons.first().unwrap().start;
        let gene_end = g
            .terminal_stop
            .map(|(_, se)| se)
            .unwrap_or_else(|| g.exons.last().unwrap().end);
        let (gs, ge) = g.to_gff_coords(gene_start, gene_end);
        let gid = format!("gene_{}", gi + 1);
        let tid = format!("mrna_{}", gi + 1);
        let st = g.strand.as_char();

        writeln!(
            w,
            "{}\tCODEXA\tgene\t{}\t{}\t{:.2}\t{}\t.\tID={};Name={};partial_5p={};partial_3p={};pass={}",
            g.seq_id, gs, ge, g.total_score, st, gid, g.seq_id, g.partial_5p, g.partial_3p, g.pass_used
        )
        .map_err(|e| e.to_string())?;

        let stop_incl = g.terminal_stop.is_some();
        let alt_start_attr = match g.alt_start_codon() {
            Some(c) => format!(";alt_start={}", c),
            None => String::new(),
        };
        writeln!(
            w,
            "{}\tCODEXA\tmRNA\t{}\t{}\t{:.2}\t{}\t.\tID={};Parent={};codons={};exons={};introns={};frameshifts={};stop_codon_included={}{}",
            g.seq_id,
            gs,
            ge,
            g.total_score,
            st,
            tid,
            gid,
            g.codons.len(),
            g.exons.len(),
            g.introns.len(),
            g.frameshifts.len(),
            stop_incl,
            alt_start_attr
        )
        .map_err(|e| e.to_string())?;

        // Emit exons and CDS in transcription order (5'->3')
        for (ei, ex) in g.exons.iter().enumerate() {
            let ex_end_incl_stop = if ei + 1 == g.exons.len() {
                g.terminal_stop.map(|(_, se)| se).unwrap_or(ex.end)
            } else {
                ex.end
            };
            let (es, ee) = g.to_gff_coords(ex.start, ex_end_incl_stop);
            writeln!(
                w,
                "{}\tCODEXA\texon\t{}\t{}\t{:.2}\t{}\t.\tID={}.exon{};Parent={}",
                g.seq_id,
                es,
                ee,
                ex.mean_homology,
                st,
                tid,
                ei + 1,
                tid
            )
            .map_err(|e| e.to_string())?;
            writeln!(
                w,
                "{}\tCODEXA\tCDS\t{}\t{}\t{:.2}\t{}\t{}\tID={}.cds{};Parent={}",
                g.seq_id,
                es,
                ee,
                ex.mean_homology,
                st,
                ex.phase,
                tid,
                ei + 1,
                tid
            )
            .map_err(|e| e.to_string())?;
        }

        for (ii, intr) in g.introns.iter().enumerate() {
            let (is, ie) = g.to_gff_coords(intr.start, intr.end);
            writeln!(
                w,
                "{}\tCODEXA\tintron\t{}\t{}\t{:.2}\t{}\t.\tID={}.intron{};Parent={};phase={};splice_class={};donor={};acceptor={}",
                g.seq_id,
                is,
                ie,
                intr.score,
                st,
                tid,
                ii + 1,
                tid,
                intr.phase,
                intr.splice_class.as_str(),
                intr.donor,
                intr.acceptor
            )
            .map_err(|e| e.to_string())?;
        }

        for (fi, fs) in g.frameshifts.iter().enumerate() {
            let span = match fs.kind {
                crate::genetic_code::FrameshiftKind::Ins1 => 1usize,
                crate::genetic_code::FrameshiftKind::Ins2 => 2usize,
                crate::genetic_code::FrameshiftKind::Del1 => 2usize,
                crate::genetic_code::FrameshiftKind::Del2 => 1usize,
            };
            let (fps, fpe) = g.to_gff_coords(fs.position, (fs.position + span).min(g.orig_len));
            let pm_str = format!(
                "{}{}{}",
                (fs.pad_mask >> 0) & 1,
                (fs.pad_mask >> 1) & 1,
                (fs.pad_mask >> 2) & 1
            );
            writeln!(
                w,
                "{}\tCODEXA\tframeshift\t{}\t{}\t.\t{}\t.\tID={}.fs{};Parent={};shift={};codon_index={};real_nt={};missing_nt={};pad_mask={};ambiguous_slot={}",
                g.seq_id,
                fps,
                fpe,
                st,
                tid,
                fi + 1,
                tid,
                fs.shift,
                fs.codon_index,
                fs.real_nt,
                fs.missing_nt,
                pm_str,
                fs.ambiguous_slot
            )
            .map_err(|e| e.to_string())?;
        }
    }
    w.flush().map_err(|e| e.to_string())
}

#[derive(Clone, Debug)]
pub struct ParsedGffFrameshift {
    pub start_1b: usize,
    pub end_1b: usize,
    pub shift: i8,
    pub codon_index: usize,
    pub real_nt: u8,
    pub missing_nt: u8,
    pub pad_mask: u8,
    pub ambiguous_slot: bool,
}

#[derive(Clone, Debug)]
pub struct ParsedGffGene {
    pub seq_id: String,
    pub strand: crate::genetic_code::Strand,
    /// 1-based inclusive CDS intervals sorted ascending on original sequence.
    pub cds_exons_1b: Vec<(usize, usize)>,
    /// 1-based inclusive intron intervals sorted ascending on original sequence.
    pub introns_1b: Vec<(usize, usize)>,
    pub frameshifts: Vec<ParsedGffFrameshift>,
    pub stop_codon_included: Option<bool>,
}

/// Parses a GFF3 file into per-sequence gene structures (supporting both CODEXA v0.1/v0.2 and standard RefSeq GFF3).
pub fn parse_gff3(path: &Path) -> Result<std::collections::BTreeMap<String, ParsedGffGene>, String> {
    let file =
        File::open(path).map_err(|e| format!("Failed to open GFF3 '{}': {}", path.display(), e))?;
    let reader = BufReader::new(file);
    let mut map: std::collections::BTreeMap<String, ParsedGffGene> = std::collections::BTreeMap::new();

    for line_res in reader.lines() {
        let line = line_res.map_err(|e| e.to_string())?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = trimmed.split('\t').collect();
        if parts.len() < 9 {
            continue;
        }
        let sid = parts[0].to_string();
        let ftype = parts[2];
        let s1: usize = parts[3]
            .parse()
            .map_err(|_| format!("Invalid GFF3 start '{}' in '{}'", parts[3], path.display()))?;
        let e1: usize = parts[4]
            .parse()
            .map_err(|_| format!("Invalid GFF3 end '{}' in '{}'", parts[4], path.display()))?;
        let strand = if parts[6] == "-" {
            crate::genetic_code::Strand::Minus
        } else {
            crate::genetic_code::Strand::Plus
        };
        let attrs = parts[8];

        let entry = map.entry(sid.clone()).or_insert_with(|| ParsedGffGene {
            seq_id: sid,
            strand,
            cds_exons_1b: Vec::new(),
            introns_1b: Vec::new(),
            frameshifts: Vec::new(),
            stop_codon_included: None,
        });

        let mut kv: std::collections::BTreeMap<&str, &str> = std::collections::BTreeMap::new();
        for item in attrs.split(';') {
            if let Some((k, v)) = item.split_once('=') {
                kv.insert(k.trim(), v.trim());
            }
        }

        match ftype {
            "gene" => {
                entry.strand = strand;
            }
            "mRNA" => {
                entry.strand = strand;
                if let Some(&v) = kv.get("stop_codon_included") {
                    entry.stop_codon_included = Some(v == "true");
                }
            }
            "CDS" => {
                entry.strand = strand;
                entry.cds_exons_1b.push((s1, e1));
            }
            "intron" => {
                entry.introns_1b.push((s1, e1));
            }
            "frameshift" => {
                let shift: i8 = kv.get("shift").and_then(|v| v.parse().ok()).unwrap_or(0);
                let codon_index: usize = kv.get("codon_index").and_then(|v| v.parse().ok()).unwrap_or(0);
                let kind = crate::genetic_code::FrameshiftKind::from_shift(shift);
                let real_nt: u8 = kv.get("real_nt").and_then(|v| v.parse().ok()).unwrap_or(kind.real_nt());
                let missing_nt: u8 = kv.get("missing_nt").and_then(|v| v.parse().ok()).unwrap_or(kind.missing_nt());
                let pad_mask: u8 = kv.get("pad_mask").map(|s| {
                    let b = s.as_bytes();
                    if b.len() == 3 {
                        ((b[0] == b'1') as u8) | (((b[1] == b'1') as u8) << 1) | (((b[2] == b'1') as u8) << 2)
                    } else {
                        s.parse::<u8>().unwrap_or(if shift == -1 { 0b100 } else if shift == -2 { 0b110 } else { 0 })
                    }
                }).unwrap_or(if shift == -1 { 0b100 } else if shift == -2 { 0b110 } else { 0 });
                let ambiguous_slot = kv.get("ambiguous_slot").map(|&v| v == "true").unwrap_or(false);
                entry.frameshifts.push(ParsedGffFrameshift {
                    start_1b: s1,
                    end_1b: e1,
                    shift,
                    codon_index,
                    real_nt,
                    missing_nt,
                    pad_mask,
                    ambiguous_slot,
                });
            }
            _ => {}
        }
    }

    for g in map.values_mut() {
        g.cds_exons_1b.sort_unstable();
        g.introns_1b.sort_unstable();
        // If introns were not explicitly listed in RefSeq GFF3, infer from consecutive sorted CDS intervals.
        if g.introns_1b.is_empty() && g.cds_exons_1b.len() >= 2 {
            for w in g.cds_exons_1b.windows(2) {
                if w[1].0 > w[0].1 + 1 {
                    g.introns_1b.push((w[0].1 + 1, w[1].0 - 1));
                }
            }
        }
    }
    Ok(map)
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct DiagnosticReport {
    pub num_sequences: usize,
    pub mode_detected: String,
    pub aligned_codons: usize,
    pub aligned_nucleotides: usize,
    pub mean_column_confidence: f32,
    pub column_confidence: Vec<f32>,
    pub runtime_ms: u64,
    pub discovery_ms: u64,
    pub alignment_ms: u64,
    pub global_expected_accuracy: f64,
    #[serde(default)]
    pub scaling_tier: String,
    #[serde(default)]
    pub n_pairs_computed: usize,
    #[serde(default)]
    pub kappa: f64,
    #[serde(default)]
    pub omega: f64,
    #[serde(default)]
    pub f_ns: f64,
    #[serde(default)]
    pub n_clusters: usize,
    pub genes: Vec<GeneSummary>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct GeneSummary {
    pub seq_id: String,
    pub strand: String,
    pub orig_len: usize,
    pub codons: usize,
    pub coding_nt: usize,
    pub exons: usize,
    pub introns: usize,
    pub frameshifts: usize,
    pub partial_5p: bool,
    pub partial_3p: bool,
    pub pass_used: u8,
    pub gc3: f64,
}

impl From<&DiscoveredGene> for GeneSummary {
    fn from(g: &DiscoveredGene) -> Self {
        Self {
            seq_id: g.seq_id.clone(),
            strand: g.strand.as_char().to_string(),
            orig_len: g.orig_len,
            codons: g.codons.len(),
            coding_nt: g.coding_nt_len(),
            exons: g.exons.len(),
            introns: g.introns.len(),
            frameshifts: g.frameshifts.len(),
            partial_5p: g.partial_5p,
            partial_3p: g.partial_3p,
            pass_used: g.pass_used,
            gc3: g.gc3(),
        }
    }
}

pub fn write_json_report(path: &Path, report: &DiagnosticReport) -> Result<(), String> {
    let file =
        File::create(path).map_err(|e| format!("Failed to create '{}': {}", path.display(), e))?;
    serde_json::to_writer_pretty(file, report).map_err(|e| e.to_string())
}

pub fn aa_vec_to_string(aas: &[u8]) -> String {
    aas.iter().map(|&a| aa_to_char(a) as char).collect()
}
