pub mod profile_refine;
pub mod sketch;
pub mod spliced_viterbi;

use crate::genetic_code::{DiscoveredGene, GeneticCode, Strand};
use crate::io::FastaRecord;
use crate::models::codon_ctmc::DualEvolutionModel;
use crate::models::signals::{CodingPotential, SpliceSignals};
use sketch::{build_homology_field, synchronize_strands, HomologyField, OrientedSeq};
use spliced_viterbi::{check_clean_cds_cohort, decode_gene_pass1, extract_clean_cds};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DiscoveryMode {
    Auto,
    Genomic,
    Transcript,
    CleanCds,
}

#[derive(Clone, Debug)]
pub struct DiscoveryConfig {
    pub mode: DiscoveryMode,
    pub allow_frameshifts: bool,
    pub allow_splicing: bool,
    pub min_intron_len: usize,
    pub force_plus_strand: bool,
}

impl Default for DiscoveryConfig {
    fn default() -> Self {
        Self {
            mode: DiscoveryMode::Auto,
            allow_frameshifts: true,
            allow_splicing: true,
            min_intron_len: 30,
            force_plus_strand: false,
        }
    }
}

pub struct DiscoveryOutput {
    pub genes: Vec<DiscoveredGene>,
    pub oriented_seqs: Vec<OrientedSeq>,
    pub mode_detected: String,
}

/// Runs CODEXA's two-pass comparative coding-region & exon discovery pipeline:
///  1. 6-frame seed indexing & spectral/max-cut strand synchronization
///  2. Cross-species LG homology potential field & wobble conservation contrast
///  3. Clean-CDS fast-path guard (when `--mode auto`)
///  4. Self-calibrated dicodon coding potential + Pass-1 Split-Codon Spliced/Frameshift Viterbi
///  5. Pass-2 Leave-One-Out Cohort-Profile-to-Genome Spliced Viterbi refinement
pub fn discover_genes(
    records: &[FastaRecord],
    gcode: &GeneticCode,
    model: &DualEvolutionModel,
    cfg: &DiscoveryConfig,
) -> DiscoveryOutput {
    let signals = SpliceSignals::new();

    // 1. Strand synchronization
    let oriented_seqs = if cfg.force_plus_strand {
        records
            .iter()
            .map(|r| OrientedSeq {
                id: r.id.clone(),
                seq: r.seq.clone(),
                strand: Strand::Plus,
                orig_len: r.seq.len(),
            })
            .collect()
    } else {
        synchronize_strands(records, gcode)
    };

    // 2. Check clean-CDS fast path
    let is_clean_cohort = match cfg.mode {
        DiscoveryMode::CleanCds => true,
        DiscoveryMode::Genomic | DiscoveryMode::Transcript => false,
        DiscoveryMode::Auto => {
            if oriented_seqs.len() == 1 {
                check_clean_cds_cohort(&oriented_seqs, gcode, None, &signals)
            } else {
                // Quick pre-check: all full-span single ORFs without internal stops
                check_clean_cds_cohort(&oriented_seqs, gcode, None, &signals)
            }
        }
    };

    if is_clean_cohort && cfg.mode != DiscoveryMode::Genomic {
        // Compute homology field briefly ONLY if Auto mode, to guard against disguised spliced intron
        let has_disguised_intron = if cfg.mode == DiscoveryMode::Auto && oriented_seqs.len() >= 2 {
            let hom = build_homology_field(&oriented_seqs, gcode, model);
            !check_clean_cds_cohort(&oriented_seqs, gcode, Some(&hom), &signals)
        } else {
            false
        };

        if !has_disguised_intron {
            let genes: Vec<DiscoveredGene> = oriented_seqs
                .iter()
                .map(|os| extract_clean_cds(os, gcode))
                .collect();
            return DiscoveryOutput {
                genes,
                oriented_seqs,
                mode_detected: "clean_cds".to_string(),
            };
        }
    }

    let effective_splicing =
        cfg.allow_splicing && cfg.mode != DiscoveryMode::Transcript && gcode.id != 11;
    let mode_label = match cfg.mode {
        DiscoveryMode::Transcript => "transcript_utr",
        DiscoveryMode::Genomic => "genomic_spliced",
        DiscoveryMode::Auto => {
            if effective_splicing {
                "auto_genomic_or_utr"
            } else {
                "auto_transcript"
            }
        }
        DiscoveryMode::CleanCds => "clean_cds",
    };

    // Helper encapsulating Steps 3-5 for a given global strand orientation.
    let run_pass1_for_orientation =
        |oriented: &[OrientedSeq]| -> (Vec<HomologyField>, CodingPotential, Vec<DiscoveredGene>) {
            let fields: Vec<HomologyField> = if oriented.len() >= 2 {
                build_homology_field(oriented, gcode, model)
            } else {
                oriented
                    .iter()
                    .map(|os| HomologyField::empty(os.seq.len()))
                    .collect()
            };

            let mut cpot = CodingPotential::universal_prior(gcode);
            let mut anchor_coding_slices: Vec<&[u8]> = Vec::new();
            let mut anchor_bg_slices: Vec<&[u8]> = Vec::new();
            for (m, os) in oriented.iter().enumerate() {
                let hf = &fields[m];
                for r in 0..3 {
                    let n_cod = os.seq.len().saturating_sub(r) / 3;
                    let mut run_start: Option<usize> = None;
                    let mut bg_start: Option<usize> = None;
                    for c in 0..n_cod {
                        let h = hf.score[r][c];
                        let p = r + c * 3;
                        if h >= 1.2 {
                            if let Some(bs) = bg_start.take() {
                                if p - bs >= 24 {
                                    anchor_bg_slices.push(&os.seq[bs..p]);
                                }
                            }
                            if run_start.is_none() {
                                run_start = Some(p);
                            }
                        } else {
                            if let Some(rs) = run_start.take() {
                                if p - rs >= 24 {
                                    anchor_coding_slices.push(&os.seq[rs..p]);
                                }
                            }
                            if h <= 0.05 && bg_start.is_none() {
                                bg_start = Some(p);
                            }
                        }
                    }
                    if let Some(rs) = run_start {
                        let end = r + n_cod * 3;
                        if end - rs >= 24 {
                            anchor_coding_slices.push(&os.seq[rs..end]);
                        }
                    }
                }
            }
            cpot.adapt_from_sequences(&anchor_coding_slices, &anchor_bg_slices);

            let genes: Vec<DiscoveredGene> = oriented
                .iter()
                .enumerate()
                .map(|(m, os)| {
                    decode_gene_pass1(
                        os,
                        &fields[m],
                        gcode,
                        &cpot,
                        &signals,
                        effective_splicing,
                        cfg.allow_frameshifts,
                        cfg.min_intron_len,
                    )
                })
                .collect();
            (fields, cpot, genes)
        };

    // Evaluate primary orientation and (for multi-sequence non-clean cohorts) flipped global orientation.
    let (hom_fields, coding_pot, genes_p1, oriented_seqs) =
        if !cfg.force_plus_strand && oriented_seqs.len() >= 2 {
            let (fields_p, cpot_p, genes_p) = run_pass1_for_orientation(&oriented_seqs);
            let sum_plus: f32 = genes_p.iter().map(|g| g.total_score).sum();

            let flipped_seqs: Vec<OrientedSeq> = oriented_seqs
                .iter()
                .map(|os| OrientedSeq {
                    id: os.id.clone(),
                    seq: crate::genetic_code::reverse_complement(&os.seq),
                    strand: match os.strand {
                        Strand::Plus => Strand::Minus,
                        Strand::Minus => Strand::Plus,
                    },
                    orig_len: os.orig_len,
                })
                .collect();
            let (fields_m, cpot_m, genes_m) = run_pass1_for_orientation(&flipped_seqs);
            let sum_minus: f32 = genes_m.iter().map(|g| g.total_score).sum();

            if sum_minus > sum_plus {
                (fields_m, cpot_m, genes_m, flipped_seqs)
            } else {
                (fields_p, cpot_p, genes_p, oriented_seqs)
            }
        } else {
            let (fields_p, cpot_p, genes_p) = run_pass1_for_orientation(&oriented_seqs);
            (fields_p, cpot_p, genes_p, oriented_seqs)
        };

    // 6. Pass 2: Closed-Loop Leave-One-Out Cohort-Profile-to-Genome Spliced Viterbi Refinement
    let genes_p2 = if oriented_seqs.len() >= 2 {
        profile_refine::refine_genes_pass2(
            &oriented_seqs,
            &genes_p1,
            &hom_fields,
            gcode,
            model,
            &coding_pot,
            &signals,
            effective_splicing,
            cfg.allow_frameshifts,
            cfg.min_intron_len,
        )
    } else {
        genes_p1
    };

    let any_introns = genes_p2.iter().any(|g| !g.introns.is_empty());
    let any_fs = genes_p2.iter().any(|g| !g.frameshifts.is_empty());
    let final_mode = if any_introns && any_fs {
        "genomic_spliced_frameshift"
    } else if any_introns {
        "genomic_spliced"
    } else if any_fs {
        "genomic_frameshift"
    } else {
        mode_label
    };

    DiscoveryOutput {
        genes: genes_p2,
        oriented_seqs,
        mode_detected: final_mode.to_string(),
    }
}
