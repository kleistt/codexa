use std::collections::BTreeMap;
use std::process::Command;

use codexa::align::lut::log_add_f64;
use codexa::align::pair_hmm::{pair_hmm_v2_symmetric, PairHmmV2Config, SparsePostCsr};
use codexa::align::{align_discovered_genes_v2, AlignConfigV2, ObjectivePreset};
use codexa::discovery::coding_contrast::CodingContrastEngine;
use codexa::discovery::sketch::OrientedSeq;
use codexa::discovery::spliced_viterbi::extract_clean_cds;
use codexa::discovery::{discover_genes_v2, DiscoveryConfigV2, DiscoveryMode};
use codexa::genetic_code::{
    reverse_complement, CodonObs, CodonSpan, FrameshiftKind, FsChar, GeneticCode, SpliceClass,
    Strand, NUM_AA,
};
use codexa::io::{parse_gff3, write_fasta_strings, write_gff3, FastaRecord};
use codexa::metrics::{score_v2, ScoreV2Config, ScoreV2Error};
use codexa::models::codon_ctmc::FamilyCodonModel;
use codexa::models::compositional::sinkhorn_adjust_pair;
use codexa::models::eb_estimator::{compute_empirical_pi_codon, solve_cf3x4};
use codexa::models::linalg::jacobi_eigen;
use codexa::models::signals::SpliceSignals;
use codexa::models::structure::{
    combine_profile_gap_perm, pdb_coil_z, rose_burial_z, StructuralProfile,
};
use codexa::models::vtml_lg::{build_lg_ctmc_with_pi, LG_PI};
use proptest::prelude::*;

fn rec(id: &str, seq: &str) -> FastaRecord {
    FastaRecord {
        id: id.to_string(),
        description: id.to_string(),
        seq: seq.as_bytes().to_vec(),
    }
}

fn syn_seq(seed: u64, n_codons: usize, gc3: f64, gcode: &GeneticCode) -> String {
    let mut state = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    let mut next_f = || -> f64 {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((state >> 11) as f64) / ((1u64 << 53) as f64)
    };
    let mut out = String::with_capacity(n_codons * 3);
    out.push_str("ATG");
    for _ in 1..n_codons {
        let aa = (next_f() * 20.0) as usize % 20;
        let senses = &gcode.aa_to_senses[aa];
        let mut gc_senses = Vec::new();
        let mut at_senses = Vec::new();
        for &s in senses {
            let b = codexa::genetic_code::codon64_bases(gcode.sense_to_codon64[s as usize]);
            if b[2] == b'G' || b[2] == b'C' {
                gc_senses.push(b);
            } else {
                at_senses.push(b);
            }
        }
        let chosen = if next_f() < gc3 && !gc_senses.is_empty() {
            gc_senses[(next_f() * gc_senses.len() as f64) as usize % gc_senses.len()]
        } else if !at_senses.is_empty() {
            at_senses[(next_f() * at_senses.len() as f64) as usize % at_senses.len()]
        } else {
            let s = senses[0];
            codexa::genetic_code::codon64_bases(gcode.sense_to_codon64[s as usize])
        };
        for &ch in &chosen {
            out.push(ch as char);
        }
    }
    out
}

fn mutate_cds(base_cds: &str, seed: u64, sub_prob: f64, gcode: &GeneticCode) -> String {
    let mut state = seed.wrapping_mul(2862933555777941757).wrapping_add(3037000493);
    let mut next_f = || -> f64 {
        state = state
            .wrapping_mul(2862933555777941757)
            .wrapping_add(3037000493);
        ((state >> 11) as f64) / ((1u64 << 53) as f64)
    };
    let bytes = base_cds.as_bytes();
    let n_cod = bytes.len() / 3;
    let mut out = Vec::with_capacity(bytes.len());
    for c in 0..n_cod {
        let b = [bytes[c * 3], bytes[c * 3 + 1], bytes[c * 3 + 2]];
        if c == 0 || next_f() >= sub_prob {
            out.extend_from_slice(&b);
            continue;
        }
        let aa = gcode.translate_codon(b[0], b[1], b[2]);
        if aa < 20 && next_f() < 0.75 && gcode.aa_to_senses[aa as usize].len() > 1 {
            let syns = &gcode.aa_to_senses[aa as usize];
            let s = syns[(next_f() * syns.len() as f64) as usize % syns.len()];
            let nb = codexa::genetic_code::codon64_bases(gcode.sense_to_codon64[s as usize]);
            out.extend_from_slice(&nb);
        } else {
            let s = (next_f() * gcode.n_sense as f64) as usize % gcode.n_sense;
            let nb = codexa::genetic_code::codon64_bases(gcode.sense_to_codon64[s]);
            out.extend_from_slice(&nb);
        }
    }
    String::from_utf8(out).unwrap()
}

// ============================================================================
// 1. Evolutionary CTMC, Sinkhorn RT-04, Jacobi RT-14, and Structure Invariants
// ============================================================================

#[test]
fn test_rt14_stiff_jacobi_and_all_8_tables_detailed_balance() {
    for &tid in &[1u32, 2, 4, 5, 6, 9, 11, 12] {
        let gcode = GeneticCode::from_id(tid).unwrap();
        // Extreme stiff regime: GC3=0.98, kappa=35.0, omega=0.01
        let pi_pos = [
            [0.24, 0.26, 0.26, 0.24],
            [0.25, 0.25, 0.25, 0.25],
            [0.01, 0.49, 0.49, 0.01],
        ];
        let pi_cod = solve_cf3x4(&pi_pos, &gcode);
        let sum_pi: f64 = pi_cod.iter().sum();
        assert!((sum_pi - 1.0).abs() < 1e-12, "Table {} CF3x4 sum={}", tid, sum_pi);

        let (ctmc, f_ns) =
            FamilyCodonModel::build_lg_mg_flux_ctmc(&gcode, 35.0, 0.01, 0.025, 0.0025, &pi_cod);
        assert!(f_ns > 0.0 && f_ns < 1.0, "Table {} invalid f_ns={}", tid, f_ns);

        let p = ctmc.transition_probs(0.8);
        let n = gcode.n_sense;
        for i in 0..n {
            let row_sum: f64 = p[i * n..(i + 1) * n].iter().sum();
            assert!((row_sum - 1.0).abs() < 1e-7, "Table {} row {} sum={}", tid, i, row_sum);
            for j in (i + 1)..n {
                let lhs = ctmc.pi[i] * p[i * n + j];
                let rhs = ctmc.pi[j] * p[j * n + i];
                assert!(
                    (lhs - rhs).abs() < 1e-8,
                    "Table {} detailed balance err at ({},{}): {} vs {}",
                    tid, i, j, lhs, rhs
                );
            }
        }
    }
}

#[test]
fn test_rt04_sinkhorn_nnn_neutrality_and_karlin_altschul_null() {
    let gcode = GeneticCode::from_id(1).unwrap();
    let fam = FamilyCodonModel::from_table_prior(&gcode, None);

    // Extreme compositional divergence: GC3=0.92 vs GC3=0.18
    let pi_x = solve_cf3x4(
        &[
            [0.25, 0.25, 0.25, 0.25],
            [0.25, 0.25, 0.25, 0.25],
            [0.04, 0.46, 0.46, 0.04],
        ],
        &gcode,
    );
    let pi_y = solve_cf3x4(
        &[
            [0.25, 0.25, 0.25, 0.25],
            [0.25, 0.25, 0.25, 0.25],
            [0.41, 0.09, 0.09, 0.41],
        ],
        &gcode,
    );

    let est = codexa::models::codon_ctmc::PairDistanceEstimate {
        t_hat: 1.2,
        tau_aa: 1.2 * fam.params.f_ns,
        fisher_info: 100.0,
        log_lik: -100.0,
        n_pairs: 120,
    };
    let psm = fam.pair_score_matrix(&pi_x, &pi_y, &est, 1.0);
    assert!(psm.sinkhorn_applied, "Sinkhorn must trigger on GC3 0.92 vs 0.18");

    // Verify exact NNN neutrality: S(Unknown, Exact(v)) == 0.0 and S(Exact(u), Unknown) == 0.0
    for u in 0..gcode.n_sense {
        let s1 = psm.score_obs(CodonObs::Unknown, CodonObs::Exact(u as u8), &gcode);
        let s2 = psm.score_obs(CodonObs::Exact(u as u8), CodonObs::Unknown, &gcode);
        assert!(s1.abs() < 1e-6, "S(NNN, {}) = {} (expected 0.0)", u, s1);
        assert!(s2.abs() < 1e-6, "S({}, NNN) = {} (expected 0.0)", u, s2);
    }

    // Verify Karlin-Altschul exact null expectation E_{H0}[exp(S)] == 1.0 under sequence-specific marginals
    let n = gcode.n_sense;
    let mut null_exp = 0.0f64;
    for u in 0..n {
        for v in 0..n {
            null_exp += psm.pi_x[u] * psm.pi_y[v] * (psm.s_exact[u * n + v] as f64).exp();
        }
    }
    assert!(
        (null_exp - 1.0).abs() < 1e-4,
        "Karlin-Altschul null expectation E[exp(S)] = {} (expected 1.0)",
        null_exp
    );
}

#[test]
fn test_rose_burial_and_pdb_coil_standardized_under_lg_pi_and_mean1_gap_perm() {
    let rz = rose_burial_z();
    let cz = pdb_coil_z();
    let (mut rm, mut rv, mut cm, mut cv) = (0.0, 0.0, 0.0, 0.0);
    let pi_sum: f64 = LG_PI.iter().sum();
    for a in 0..NUM_AA {
        let w = LG_PI[a] / pi_sum;
        rm += w * rz[a];
        cm += w * cz[a];
    }
    for a in 0..NUM_AA {
        let w = LG_PI[a] / pi_sum;
        rv += w * (rz[a] - rm).powi(2);
        cv += w * (cz[a] - cm).powi(2);
    }
    assert!(rm.abs() < 1e-10 && (rv - 1.0).abs() < 1e-10, "Rose Z failed: m={} v={}", rm, rv);
    assert!(cm.abs() < 1e-10 && (cv - 1.0).abs() < 1e-10, "Coil Z failed: m={} v={}", cm, cv);

    let gcode = GeneticCode::from_id(1).unwrap();
    let dna = syn_seq(42, 80, 0.5, &gcode);
    let gene = extract_clean_cds(
        &OrientedSeq {
            id: "s".into(),
            seq: dna.into_bytes(),
            strand: Strand::Plus,
            orig_len: 240,
        },
        &gcode,
    );
    let sp = StructuralProfile::from_codons_v2(&gene.codons, 0.45);
    let mean_phi: f64 =
        sp.gap_perm.iter().map(|&x| x as f64).sum::<f64>() / sp.gap_perm.len() as f64;
    assert!((mean_phi - 1.0).abs() < 1e-5, "Mean structural gap_perm = {}", mean_phi);

    let psgc = vec![1.0f32; sp.gap_perm.len()];
    let ent = vec![0.5f32; sp.gap_perm.len()];
    let combined = combine_profile_gap_perm(&psgc, &sp.gap_perm, &ent);
    let mean_comb: f64 =
        combined.iter().map(|&x| x as f64).sum::<f64>() / combined.len() as f64;
    assert!((mean_comb - 1.0).abs() < 1e-5, "Mean combined gap_perm = {}", mean_comb);

    // Family LG with empirical pi
    let mut emp_pi = LG_PI;
    emp_pi[0] += 0.02;
    emp_pi[1] -= 0.02;
    let lg_fam = build_lg_ctmc_with_pi(&emp_pi);
    let p_aa = lg_fam.transition_probs(0.5);
    for i in 0..NUM_AA {
        let s: f64 = p_aa[i * NUM_AA..(i + 1) * NUM_AA].iter().sum();
        assert!((s - 1.0).abs() < 1e-8);
    }
}

// ============================================================================
// 2. Pair-HMM v2 Symmetry, Banding, LUT, and 3-Tier Scaling
// ============================================================================

#[test]
fn test_pair_hmm_v2_exact_transpose_symmetry_and_marginal_conservation() {
    let gcode = GeneticCode::from_id(1).unwrap();
    let base = syn_seq(101, 75, 0.55, &gcode);
    let s1 = mutate_cds(&base, 202, 0.25, &gcode);
    let s2 = mutate_cds(&base, 303, 0.30, &gcode);
    let g1 = extract_clean_cds(
        &OrientedSeq {
            id: "a".into(),
            seq: s1.into_bytes(),
            strand: Strand::Plus,
            orig_len: 225,
        },
        &gcode,
    );
    let g2 = extract_clean_cds(
        &OrientedSeq {
            id: "b".into(),
            seq: s2.into_bytes(),
            strand: Strand::Plus,
            orig_len: 225,
        },
        &gcode,
    );
    let fam = FamilyCodonModel::from_table_prior(&gcode, None);
    let (pi1, _, _) = compute_empirical_pi_codon(&gcode, &g1.codons, &fam.params.pi_codon, 10.0);
    let (pi2, _, _) = compute_empirical_pi_codon(&gcode, &g2.codons, &fam.params.pi_codon, 10.0);
    let st1 = StructuralProfile::from_codons_v2(&g1.codons, 0.45);
    let st2 = StructuralProfile::from_codons_v2(&g2.codons, 0.45);
    let obs1: Vec<CodonObs> = g1.codons.iter().map(|c| c.to_codon_obs(&gcode)).collect();
    let obs2: Vec<CodonObs> = g2.codons.iter().map(|c| c.to_codon_obs(&gcode)).collect();
    let lg_lo = fam.s_aa_at(0.5);
    let mut cfg = PairHmmV2Config::default();
    cfg.min_posterior = 0.0;
    cfg.max_row_entries = 100;

    let res_ab = pair_hmm_v2_symmetric(
        0, &g1, &obs1, &st1, &pi1, 1, &g2, &obs2, &st2, &pi2, &fam, &gcode, &lg_lo, 0.35, &cfg,
    );
    let res_ba = pair_hmm_v2_symmetric(
        1, &g2, &obs2, &st2, &pi2, 0, &g1, &obs1, &st1, &pi1, &fam, &gcode, &lg_lo, 0.35, &cfg,
    );

    assert!((res_ab.z_fwd - res_ab.z_bwd).abs() < 1e-6);
    assert!((res_ab.z_fwd - res_ba.z_fwd).abs() < 1e-6);

    // Verify P(A, B) == P(B, A)^T identically!
    let ba_t: SparsePostCsr = res_ba.csr_ab.transpose(res_ba.csr_ab.ly);
    assert_eq!(res_ab.csr_ab.lx, ba_t.lx);
    assert_eq!(res_ab.csr_ab.ly, ba_t.ly);
    for i in 0..res_ab.csr_ab.lx {
        let mut ma = BTreeMap::new();
        let (cols_a, probs_a) = res_ab.csr_ab.row_entries(i);
        for (&j, &q) in cols_a.iter().zip(probs_a.iter()) {
            ma.insert(j, q as f64 / 65535.0);
        }
        let mut mb = BTreeMap::new();
        let (cols_b, probs_b) = ba_t.row_entries(i);
        for (&j, &q) in cols_b.iter().zip(probs_b.iter()) {
            mb.insert(j, q as f64 / 65535.0);
        }
        assert_eq!(ma.len(), mb.len());
        for (&j, &pa) in &ma {
            let pb = mb[&j];
            assert!((pa - pb).abs() < 1e-4, "Asymmetry at ({},{}): {} vs {}", i, j, pa, pb);
        }
        let row_sum: f64 =
            ma.values().copied().sum::<f64>() + res_ab.csr_ab.unaligned_f64(i);
        assert!((row_sum - 1.0).abs() < 2e-3, "Row {} sum={}", i, row_sum);
    }
}

#[test]
fn test_3tier_scaling_n1_n2_tier_a_tier_b_tier_c_and_presets() {
    let gcode = GeneticCode::from_id(1).unwrap();
    let base = syn_seq(777, 50, 0.50, &gcode);

    let make_genes = |n: usize| -> Vec<codexa::genetic_code::DiscoveredGene> {
        (0..n)
            .map(|i| {
                let s = mutate_cds(&base, 1000 + i as u64 * 17, 0.18, &gcode);
                extract_clean_cds(
                    &OrientedSeq {
                        id: format!("seq_{:03}", i),
                        seq: s.into_bytes(),
                        strand: Strand::Plus,
                        orig_len: 150,
                    },
                    &gcode,
                )
            })
            .collect()
    };

    // N=1 short-circuit
    let g1 = make_genes(1);
    let r1 = align_discovered_genes_v2(&g1, &gcode, &AlignConfigV2::default());
    assert_eq!(r1.codon_entries.len(), 1);
    assert_eq!(r1.codon_entries[0].1.len(), 150);

    // N=2 pair
    let g2 = make_genes(2);
    let r2 = align_discovered_genes_v2(&g2, &gcode, &AlignConfigV2::default());
    assert_eq!(r2.codon_entries.len(), 2);
    assert_eq!(r2.codon_entries[0].1.len(), r2.codon_entries[1].1.len());

    // Tier A (N=6) + all 3 objective presets
    let g6 = make_genes(6);
    for preset in [ObjectivePreset::Balanced, ObjectivePreset::Recall, ObjectivePreset::Precision] {
        let res = align_discovered_genes_v2(&g6, &gcode, &AlignConfigV2::from_preset(preset));
        assert!(res.scaling_tier.contains("tier_a"), "tier={}", res.scaling_tier);
        let cols = res.codon_entries[0].1.len();
        assert_eq!(cols % 3, 0);
        for (_, s) in &res.codon_entries {
            assert_eq!(s.len(), cols);
        }
    }

    // Tier B (N=20, triggers 16 < N <= 80)
    let g20 = make_genes(20);
    let r20 = align_discovered_genes_v2(&g20, &gcode, &AlignConfigV2::default());
    assert!(r20.scaling_tier.contains("tier_b"), "tier={}", r20.scaling_tier);
    assert_eq!(r20.codon_entries.len(), 20);
    let cols20 = r20.codon_entries[0].1.len();
    assert!(cols20 >= 150 && cols20 % 3 == 0);

    // Tier C (N=88, triggers N > 80 Medoid Backbone!)
    let g88 = make_genes(88);
    let mut cfg_c = AlignConfigV2::default();
    cfg_c.max_backbone = 24; // fast test trigger
    let r88 = align_discovered_genes_v2(&g88, &gcode, &cfg_c);
    assert!(r88.scaling_tier.contains("tier_c"), "tier={}", r88.scaling_tier);
    assert_eq!(r88.codon_entries.len(), 88);
    let cols88 = r88.codon_entries[0].1.len();
    assert!(cols88 >= 150 && cols88 % 3 == 0);
    for (_, s) in &r88.codon_entries {
        assert_eq!(s.len(), cols88);
    }
}

// ============================================================================
// 3. Biological Fixtures: U12 AT-AC, Table-6 Ciliate, Table-2 mtDNA, Table-11 GTG,
//    4-Class Non-Fabricating Frameshifts, and Coding-vs-UTR Contrast
// ============================================================================

#[test]
fn test_u12_atac_intron_recovery() {
    let gcode = GeneticCode::from_id(1).unwrap();
    let e1 = "ATGGTGCACCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGC";
    let e2 = "AGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAG";
    let cds = format!("{}{}TAA", e1, e2);
    // Genuine U12 AT-AC intron: ATATCCTT donor + TTCCTTAAC BPS 14 bp before TAC acceptor (60 bp)
    let u12_intron = "ATATCCTTAGTGCTAGTGCATGCTAGCTAAGTTCCTTAACCTGTCACTGTCCCTAC";
    assert!(u12_intron.len() >= 50);
    let f5_1 = "ACATTTGCTTCTGACACAACTGTGTTCACTAGCAACCTCAAACAGACACC";
    let f3_1 = "GCTCGCTTTCTTGCTGTCCAATTTCTATTAAAGGTTCCTTTGTTCCCTAAGTCCAACTAC";
    let f5_2 = "TGTTACCGAATAGGTTCAATGCTAGCACTAGTAATCCCATAAACAGCCAC";
    let f3_2 = "CTCAATACTTTAGAGACATAGGTGATCCTAGTTGTCAAGGCTAATTCCTGACGTTTATTA";
    let f5_3 = "GGCTAAACTTCTCATCGGTTAATCGGTACTTTGCACATAAGAAACCAGCC";
    let f3_3 = "ATTAGGTCTCCCATAACTGTACGATTCATATGTCCTGTAAGGTTTACTGAATCGGTAATA";
    let f5_4 = "CCTTGAATATCAATGGTACTCAAACTTTGTATAACCAATCTAAAGACACC";
    let f3_4 = "TAATCCGTTAAAGCTCACTAATTAGCGGTTTATCAACAGCGTTAATCTCATGAGACATAT";

    let records = vec![
        rec("s1", &format!("{}{}{}{}{}", f5_1, e1, u12_intron, e2, format!("TAA{}", f3_1))),
        rec("s2", &format!("{}{}{}{}{}", f5_2, e1, u12_intron, e2, format!("TAA{}", f3_2))),
        rec("s3", &format!("{}{}{}", f5_3, cds, f3_3)),
        rec("s4", &format!("{}{}{}{}{}", f5_4, e1, u12_intron, e2, format!("TAA{}", f3_4))),
    ];
    let mut cfg = DiscoveryConfigV2::default();
    cfg.mode = DiscoveryMode::Genomic;
    cfg.allow_u12 = true;
    let disc = discover_genes_v2(&records, &gcode, &cfg);
    let expected_aa = extract_clean_cds(
        &OrientedSeq {
            id: "e".into(),
            seq: cds.as_bytes().to_vec(),
            strand: Strand::Plus,
            orig_len: cds.len(),
        },
        &gcode,
    )
    .aa_string();
    assert_eq!(disc.genes[0].aa_string(), expected_aa, "U12 gene AA mismatch");
    assert_eq!(disc.genes[0].introns.len(), 1, "Expected 1 U12 intron");
    assert_eq!(disc.genes[0].introns[0].splice_class, SpliceClass::U12AtAc);
    assert_eq!(disc.genes[0].introns[0].donor, "AT");
    assert_eq!(disc.genes[0].introns[0].acceptor, "AC");
}

#[test]
fn test_table6_ciliate_tiny_intron_and_taa_tag_as_q() {
    let gcode = GeneticCode::from_id(6).unwrap();
    // In Table 6, TAA and TAG encode Q (Gln); only TGA is a stop codon!
    let e1 = "ATGTAACAGTACCAGTAGGAGAAGTCAGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGT";
    let e2 = "AGGCTGCTGGTGGTCACTCCGTAGACCCAATAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGAT";
    let tiny_intron = "GTAAGTTTATTTATTCCAG"; // 19 bp ciliate intron!
    assert_eq!(tiny_intron.len(), 19);
    let f5_1 = "TTGAACTAGCATCATCATCAGCATGCTATTT";
    let f3_1 = "CCCGTTACGTACGTACGTAATTTT";
    let f5_2 = "GCTGAACCGGTTAATTCCGGCATAGACACC";
    let f3_2 = "TAGGCTATTCGGAATTCGGATCCG";
    let f5_3 = "AATGACTGACTGCTAGTTCCGGAAACCAGC";
    let f3_3 = "GTTACGGTTAATGCCGGATCAATT";

    let cds = format!("{}{}TGA", e1, e2);
    let records = vec![
        rec("cil1", &format!("{}{}{}{}{}", f5_1, e1, tiny_intron, e2, format!("TGA{}", f3_1))),
        rec("cil2", &format!("{}{}{}{}{}", f5_2, e1, tiny_intron, e2, format!("TGA{}", f3_2))),
        rec("cil3", &format!("{}{}{}", f5_3, cds, f3_3)),
    ];
    let mut cfg = DiscoveryConfigV2::default();
    cfg.mode = DiscoveryMode::Genomic;
    let disc = discover_genes_v2(&records, &gcode, &cfg);
    let expected_aa = extract_clean_cds(
        &OrientedSeq {
            id: "e".into(),
            seq: cds.as_bytes().to_vec(),
            strand: Strand::Plus,
            orig_len: cds.len(),
        },
        &gcode,
    )
    .aa_string();
    assert!(expected_aa.contains('Q'), "Table 6 must translate TAA/TAG to Q");
    assert_eq!(disc.genes[0].aa_string(), expected_aa);
    assert_eq!(disc.genes[0].introns.len(), 1);
    assert_eq!(disc.genes[0].introns[0].end - disc.genes[0].introns[0].start, 19);
}

#[test]
fn test_table11_gtg_alt_start_and_rbs_render_m_while_keeping_gtg_codon() {
    let gcode = GeneticCode::from_id(11).unwrap();
    let signals = SpliceSignals::new();
    let body = "GTGCACCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTAA";
    let rbs_flank = "TTAACAGGAGGTAACATC"; // Strong AGGAGG Shine-Dalgarno 7 bp upstream of GTG
    let full = format!("{}{}", rbs_flank, body);
    let rbs_bonus = SpliceSignals::rbs_start_bonus(full.as_bytes(), rbs_flank.len());
    assert!(rbs_bonus > 0.5, "Expected positive RBS bonus, got {}", rbs_bonus);
    let start_sc = signals.start_codon_score_v2(full.as_bytes(), rbs_flank.len(), &gcode);
    assert!(start_sc > 0.0, "Expected positive GTG+RBS start score, got {}", start_sc);

    let span = CodonSpan::complete([b'G', b'T', b'G'], [0, 1, 2], &gcode, 0, false, 0, true);
    assert_eq!(span.render_codon(FsChar::IupacN), *b"GTG");
    assert_eq!(span.render_aa_char(&gcode, FsChar::IupacN), 'M');
    // CTMC observation keeps exact GTG sense index (Val), NOT Mutated to ATG!
    assert_eq!(span.to_codon_obs(&gcode), CodonObs::Exact(gcode.translate_sense_idx(b'G', b'T', b'G').unwrap()));
}

#[test]
fn test_non_fabricating_4class_frameshift_span_and_gff3_score_v2_roundtrip() {
    let gcode = GeneticCode::from_id(1).unwrap();
    // Test Del1 and Del2 partial codons NEVER fabricate A/C/G/T
    let del1 = CodonSpan::partial_del1([b'G', b'C'], [10, 11], Some(2), &gcode, 0);
    assert_eq!(del1.real_mask, 0b011);
    assert_eq!(del1.pad_mask(), 0b100);
    assert_eq!(del1.render_codon(FsChar::IupacN), *b"GCN");
    assert_eq!(del1.render_codon(FsChar::MacseBang), *b"GC!");
    assert_eq!(del1.render_aa_char(&gcode, FsChar::IupacN), 'A'); // GCN -> Ala cleanly!
    assert_eq!(del1.render_aa_char(&gcode, FsChar::MacseBang), '!');

    let del2 = CodonSpan::partial_del2(b'G', 20, Some(0), 0);
    assert_eq!(del2.real_mask, 0b001);
    assert_eq!(del2.pad_mask(), 0b110);
    assert_eq!(del2.render_codon(FsChar::IupacN), *b"GNN");
    assert_eq!(del2.render_codon(FsChar::MacseBang), *b"G!!");
    assert_eq!(del2.render_aa_char(&gcode, FsChar::IupacN), 'X');

    // Verify 4-class FS rescue on real cohort (+1, -1, -2 frameshifts)
    let base_cds = "ATGGTGCACCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGTGAACTGCACTGTGACTAA";
    let mut ins1 = base_cds.to_string();
    ins1.insert(90, 'A');
    let mut del1_s = base_cds.to_string();
    del1_s.remove(120);
    let mut del2_s = base_cds.to_string();
    del2_s.drain(150..152);

    let records = vec![
        rec("clean1", base_cds),
        rec("clean2", base_cds),
        rec("fs_ins1", &ins1),
        rec("fs_del1", &del1_s),
        rec("fs_del2", &del2_s),
    ];
    let disc = discover_genes_v2(&records, &gcode, &DiscoveryConfigV2::default());
    let aln = align_discovered_genes_v2(&disc.genes, &gcode, &AlignConfigV2::default());
    // Every predicted frameshift sequence must remain frame-aligned and pass tamper-proof score_v2!
    let tmp = std::env::temp_dir().join("codexa_qa_fs4_test");
    let _ = std::fs::create_dir_all(&tmp);
    let gff_path = tmp.join("pred.gff3");
    write_gff3(&gff_path, &disc.genes).unwrap();
    let parsed: Vec<_> = parse_gff3(&gff_path).unwrap().into_values().collect();
    let raw_pairs: Vec<(String, Vec<u8>)> =
        records.iter().map(|r| (r.id.clone(), r.seq.clone())).collect();
    let pred_msa: Vec<(String, Vec<u8>)> = aln
        .codon_entries
        .iter()
        .map(|(id, s)| (id.clone(), s.as_bytes().to_vec()))
        .collect();
    let rep = score_v2(
        &raw_pairs,
        &pred_msa,
        Some(&parsed),
        &pred_msa,
        Some(&parsed),
        &ScoreV2Config::default(),
    )
    .expect("Self-score must pass tamper check without fabricating bases");
    assert!(rep.sanity_checks.tamper_passed);
    assert!((rep.e2e_nt_sp.unwrap().f1 - 1.0).abs() < 1e-12);
    assert!((rep.e2e_codon_sp.unwrap().f1 - 1.0).abs() < 1e-12);
    // Verify at least the Ins1, Del1, and Del2 frameshifts were detected!
    assert!(
        disc.genes[2].frameshifts.iter().any(|f| f.kind == FrameshiftKind::Ins1),
        "Expected Ins1 in fs_ins1, got {:?}",
        disc.genes[2].frameshifts
    );
    assert!(
        disc.genes[3].frameshifts.iter().any(|f| f.kind == FrameshiftKind::Del1),
        "Expected Del1 in fs_del1, got {:?}",
        disc.genes[3].frameshifts
    );
    assert!(
        disc.genes[4].frameshifts.iter().any(|f| f.kind == FrameshiftKind::Del2),
        "Expected Del2 in fs_del2, got {:?}",
        disc.genes[4].frameshifts
    );
}

#[test]
fn test_coding_contrast_engine_viral_positive_sel_not_repelled() {
    let gcode = GeneticCode::from_id(1).unwrap();
    let base = syn_seq(555, 80, 0.50, &gcode);
    let sib = mutate_cds(&base, 666, 0.35, &gcode);
    let engine = CodingContrastEngine::new(&gcode, &[base.as_bytes(), sib.as_bytes()]);
    let mut sum_llr = 0.0f32;
    let n_cod = base.len() / 3;
    for c in 0..n_cod {
        let a = &base.as_bytes()[c * 3..c * 3 + 3];
        let b = &sib.as_bytes()[c * 3..c * 3 + 3];
        sum_llr += engine.llr_triplet_bytes([a[0], a[1], a[2]], [b[0], b[1], b[2]], 0.55, &gcode);
    }
    assert!(sum_llr > 0.0, "Coding contrast should be positive on coding pair, got {}", sum_llr);
}

// ============================================================================
// 4. Bit-Determinism (-j 1 vs -j 2 vs -j 4), Input Permutation Invariance,
//    and CLI Tamper Exit Code 2
// ============================================================================

#[test]
fn test_cli_bit_determinism_permutation_invariance_and_tamper_exit_code_2() {
    let bin = env!("CARGO_BIN_EXE_codexa");
    let gcode = GeneticCode::from_id(1).unwrap();
    let base = syn_seq(999, 60, 0.55, &gcode);
    let s1 = format!("AAATTTCCCGGGTAA{}TAAATGCCCGGGTTT", mutate_cds(&base, 11, 0.12, &gcode));
    let s2 = format!("GGGTTTCCCAAA{}TAATTTCCCAAAGGG", mutate_cds(&base, 22, 0.18, &gcode));
    let s3_fwd = format!("CCCAAAGGGTTT{}TAAGGGAAACCC", mutate_cds(&base, 33, 0.22, &gcode));
    let s3 = String::from_utf8(reverse_complement(s3_fwd.as_bytes())).unwrap();
    let s4 = format!("TTTCCCGGGAAA{}TAACCCGGGTTT", mutate_cds(&base, 44, 0.25, &gcode));

    let tmp = std::env::temp_dir().join("codexa_qa_cli_det");
    let _ = std::fs::create_dir_all(&tmp);
    let in_a = tmp.join("in_a.fa");
    let in_b = tmp.join("in_b_shuffled.fa");

    let entries_a = vec![
        ("sp1".to_string(), s1.clone()),
        ("sp2".to_string(), s2.clone()),
        ("sp3".to_string(), s3.clone()),
        ("sp4".to_string(), s4.clone()),
    ];
    let entries_b = vec![
        ("sp3".to_string(), s3),
        ("sp1".to_string(), s1),
        ("sp4".to_string(), s4),
        ("sp2".to_string(), s2),
    ];
    write_fasta_strings(&in_a, &entries_a, 80).unwrap();
    write_fasta_strings(&in_b, &entries_b, 80).unwrap();

    // Run with -j 1, -j 2, -j 4 on in_a
    let mut outputs_cod = Vec::new();
    let mut outputs_gff = Vec::new();
    for j in [1usize, 2, 4] {
        let oc = tmp.join(format!("out_j{}.cod.fa", j));
        let og = tmp.join(format!("out_j{}.gff3", j));
        let st = Command::new(bin)
            .args([
                "align",
                "-i", in_a.to_str().unwrap(),
                "--out-codon", oc.to_str().unwrap(),
                "--out-gff", og.to_str().unwrap(),
                "-j", &j.to_string(),
                "--quiet",
            ])
            .status()
            .expect("failed to launch codexa");
        assert!(st.success(), "codexa align -j {} failed", j);
        outputs_cod.push(std::fs::read_to_string(&oc).unwrap());
        outputs_gff.push(std::fs::read_to_string(&og).unwrap());
    }
    assert_eq!(outputs_cod[0], outputs_cod[1], "-j 1 vs -j 2 codon MSA mismatch!");
    assert_eq!(outputs_cod[0], outputs_cod[2], "-j 1 vs -j 4 codon MSA mismatch!");
    assert_eq!(outputs_gff[0], outputs_gff[1], "-j 1 vs -j 2 GFF3 mismatch!");
    assert_eq!(outputs_gff[0], outputs_gff[2], "-j 1 vs -j 4 GFF3 mismatch!");

    // Run on shuffled in_b -> sorted records must be 100% identical to in_a!
    let oc_shuf = tmp.join("out_shuf.cod.fa");
    let og_shuf = tmp.join("out_shuf.gff3");
    let st_s = Command::new(bin)
        .args([
            "align",
            "-i", in_b.to_str().unwrap(),
            "--out-codon", oc_shuf.to_str().unwrap(),
            "--out-gff", og_shuf.to_str().unwrap(),
            "-j", "2",
            "--quiet",
        ])
        .status()
        .unwrap();
    assert!(st_s.success());
    let map_a: BTreeMap<_, _> = codexa::io::read_aligned_fasta(&tmp.join("out_j1.cod.fa"))
        .unwrap()
        .into_iter()
        .collect();
    let map_b: BTreeMap<_, _> = codexa::io::read_aligned_fasta(&oc_shuf)
        .unwrap()
        .into_iter()
        .collect();
    assert_eq!(map_a, map_b, "Input FASTA shuffle changed aligned MSA!");

    // Run codexa score v2 (must exit 0 on valid self-score)
    let score_ok = Command::new(bin)
        .args([
            "score",
            "--raw-input", in_a.to_str().unwrap(),
            "--ref-msa", tmp.join("out_j1.cod.fa").to_str().unwrap(),
            "--ref-gff", tmp.join("out_j1.gff3").to_str().unwrap(),
            "--pred-msa", tmp.join("out_j1.cod.fa").to_str().unwrap(),
            "--pred-gff", tmp.join("out_j1.gff3").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(score_ok.status.code(), Some(0), "Valid score_v2 failed: {}", String::from_utf8_lossy(&score_ok.stderr));

    // Mutate one non-gap base in pred MSA -> codexa score MUST reject with exit code 2 (Tamper)!
    let mut tampered = std::fs::read_to_string(&tmp.join("out_j1.cod.fa")).unwrap();
    let pos = tampered.find("ATG").unwrap();
    tampered.replace_range(pos..pos + 3, "CCC");
    let tamp_path = tmp.join("tampered.cod.fa");
    std::fs::write(&tamp_path, tampered).unwrap();
    let score_tamp = Command::new(bin)
        .args([
            "score",
            "--raw-input", in_a.to_str().unwrap(),
            "--ref-msa", tmp.join("out_j1.cod.fa").to_str().unwrap(),
            "--ref-gff", tmp.join("out_j1.gff3").to_str().unwrap(),
            "--pred-msa", tamp_path.to_str().unwrap(),
            "--pred-gff", tmp.join("out_j1.gff3").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(
        score_tamp.status.code(),
        Some(2),
        "Tampered MSA did not exit with code 2! stdout={} stderr={}",
        String::from_utf8_lossy(&score_tamp.stdout),
        String::from_utf8_lossy(&score_tamp.stderr)
    );
}

// ============================================================================
// 5. Property-Based Invariants (`proptest`)
// ============================================================================

proptest! {
    #![proptest_config(ProptestConfig::with_cases(32))]

    #[test]
    fn prop_reverse_complement_is_involution(
        seq in proptest::collection::vec(prop_oneof![Just(b'A'), Just(b'C'), Just(b'G'), Just(b'T'), Just(b'N')], 0..200)
    ) {
        let rc = reverse_complement(&seq);
        let rc2 = reverse_complement(&rc);
        prop_assert_eq!(seq, rc2);
    }

    #[test]
    fn prop_log_add_lut_exact_and_commutative(a in -500.0f64..500.0, b in -500.0f64..500.0) {
        let l1 = log_add_f64(a, b);
        let l2 = log_add_f64(b, a);
        prop_assert!((l1 - l2).abs() < 1e-12);
        let exact = a.max(b) + (-(a - b).abs()).exp().ln_1p();
        prop_assert!((l1 - exact).abs() < 1e-9, "LUT={} exact={} diff={}", l1, exact, (l1 - exact).abs());
    }

    #[test]
    fn prop_cf3x4_valid_probability_simplex(
        w0 in prop::array::uniform4(0.05f64..1.0),
        w1 in prop::array::uniform4(0.05f64..1.0),
        w2 in prop::array::uniform4(0.05f64..1.0),
        tid_idx in 0usize..8
    ) {
        let tables = [1u32, 2, 4, 5, 6, 9, 11, 12];
        let gcode = GeneticCode::from_id(tables[tid_idx]).unwrap();
        let norm = |w: [f64; 4]| {
            let s: f64 = w.iter().sum();
            [w[0] / s, w[1] / s, w[2] / s, w[3] / s]
        };
        let pi_pos = [norm(w0), norm(w1), norm(w2)];
        let pi = solve_cf3x4(&pi_pos, &gcode);
        prop_assert_eq!(pi.len(), gcode.n_sense);
        let total: f64 = pi.iter().sum();
        prop_assert!((total - 1.0).abs() < 1e-10);
        for &x in &pi {
            prop_assert!(x > 0.0 && x.is_finite());
        }
    }

    #[test]
    fn prop_sinkhorn_exact_marginals_and_neutral_sum(
        px_raw in prop::collection::vec(0.1f64..2.0, 6..12),
        py_raw in prop::collection::vec(0.1f64..2.0, 6..12),
    ) {
        let n = px_raw.len().min(py_raw.len());
        let sx: f64 = px_raw[..n].iter().sum();
        let sy: f64 = py_raw[..n].iter().sum();
        let px: Vec<f64> = px_raw[..n].iter().map(|&v| v / sx).collect();
        let py: Vec<f64> = py_raw[..n].iter().map(|&v| v / sy).collect();
        let mut j = vec![0.0f64; n * n];
        for r in 0..n {
            for c in 0..n {
                j[r * n + c] = if r == c { 3.0 } else { 0.4 + 0.1 * ((r + c) % 3) as f64 };
            }
        }
        let adj = sinkhorn_adjust_pair(&j, &px, &py);
        prop_assert!(adj.max_marginal_err < 1e-9, "marginal err={}", adj.max_marginal_err);
        for r in 0..n {
            let mut e_col = 0.0;
            for c in 0..n {
                e_col += py[c] * adj.log_odds[r * n + c].exp();
            }
            prop_assert!((e_col - 1.0).abs() < 1e-7, "row {} null exp={}", r, e_col);
        }
    }

    #[test]
    fn prop_jacobi_eigen_symmetric_reconstruction(
        vals in prop::collection::vec(-10.0f64..10.0, 36..=36)
    ) {
        let n = 6usize;
        let mut a = vec![0.0f64; n * n];
        for i in 0..n {
            for j in i..n {
                let v = vals[i * n + j];
                a[i * n + j] = v;
                a[j * n + i] = v;
            }
        }
        let eig = jacobi_eigen(&a, n);
        // Reconstruct U * diag(lambda) * U^T
        for i in 0..n {
            for j in 0..n {
                let mut rec_ij = 0.0;
                for k in 0..n {
                    rec_ij += eig.vectors[i * n + k] * eig.values[k] * eig.vectors[j * n + k];
                }
                prop_assert!((rec_ij - a[i * n + j]).abs() < 1e-9);
            }
        }
    }

    #[test]
    fn prop_score_v2_tamper_always_caught(mut_idx in 0usize..12) {
        let raw = vec![
            ("s1".to_string(), b"ATGAAAGGGCCCTTTGGGAAACCCTTTGGGAAATAA".to_vec()),
            ("s2".to_string(), b"ATGAAAGGGCCCTTTGGGAAACCCTTTGGGAAATAA".to_vec()),
        ];
        let mut bad = raw.clone();
        let pos = (mut_idx * 3) % 33;
        bad[0].1[pos] = if bad[0].1[pos] == b'A' { b'C' } else { b'A' };
        let res = score_v2(&raw, &raw, None, &bad, None, &ScoreV2Config::default());
        prop_assert!(matches!(res, Err(ScoreV2Error::Tamper(_))));
    }
}

// ============================================================================
// 6. CODEXA v0.3 Adversarial Remediation Regression Tests (C1, C2, H5-H7, M1, M8)
// ============================================================================

#[test]
fn test_v03_c1_include_terminal_stop_never_fabricates_taa_strict_roundtrip() {
    let bin = env!("CARGO_BIN_EXE_codexa");
    // Sequence p ends in TGA; sequence m (minus strand) ends in TAG — NEVER TAA!
    let cds_body = "ATGGTGCACCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAG";
    let p_seq = format!("TTACTA{}TGACTTAG", cds_body);
    let m_fwd = format!("TTACTA{}TAGCTTAG", cds_body);
    let m_seq = String::from_utf8(reverse_complement(m_fwd.as_bytes())).unwrap();

    let tmp = std::env::temp_dir().join("codexa_v03_c1_stop");
    let _ = std::fs::create_dir_all(&tmp);
    let in_fa = tmp.join("in.fa");
    let out_cod = tmp.join("out.cod.fa");
    let out_gff = tmp.join("out.gff3");
    write_fasta_strings(
        &in_fa,
        &[("p".to_string(), p_seq.to_string()), ("m".to_string(), m_seq)],
        80,
    )
    .unwrap();

    let st = Command::new(bin)
        .args([
            "align",
            "-i", in_fa.to_str().unwrap(),
            "--out-codon", out_cod.to_str().unwrap(),
            "--out-gff", out_gff.to_str().unwrap(),
            "--include-terminal-stop",
            "-j", "2",
            "--quiet",
        ])
        .status()
        .unwrap();
    assert!(st.success(), "codexa align --include-terminal-stop failed");

    let aln = codexa::io::read_aligned_fasta(&out_cod).unwrap();
    let map: BTreeMap<String, String> = aln
        .into_iter()
        .map(|(k, v)| (k, String::from_utf8(v).unwrap()))
        .collect();
    assert!(
        map["p"].replace('-', "").ends_with("TGA"),
        "Expected exact TGA terminal stop on p, got {}",
        map["p"]
    );
    assert!(
        map["m"].replace('-', "").ends_with("TAG"),
        "Expected exact TAG terminal stop on m, got {}",
        map["m"]
    );
    assert!(!map["p"].replace('-', "").ends_with("TAA"));
    assert!(!map["m"].replace('-', "").ends_with("TAA"));

    // Must pass tamper-proof `codexa score --stop-policy strict` with exit code 0!
    let sc = Command::new(bin)
        .args([
            "score",
            "--raw-input", in_fa.to_str().unwrap(),
            "--ref-msa", out_cod.to_str().unwrap(),
            "--ref-gff", out_gff.to_str().unwrap(),
            "--pred-msa", out_cod.to_str().unwrap(),
            "--pred-gff", out_gff.to_str().unwrap(),
            "--stop-policy", "strict",
        ])
        .output()
        .unwrap();
    assert_eq!(
        sc.status.code(),
        Some(0),
        "strict score_v2 failed on --include-terminal-stop output: {}",
        String::from_utf8_lossy(&sc.stderr)
    );
}

#[test]
fn test_v03_h6_score_obs_beta_ne_1_exact_karlin_altschul_calibration() {
    let gcode = GeneticCode::from_id(1).unwrap();
    let fam = FamilyCodonModel::from_table_prior(&gcode, None);
    let pi = &fam.params.pi_codon;
    let est = codexa::models::codon_ctmc::PairDistanceEstimate {
        t_hat: 0.65,
        tau_aa: 0.65 * fam.params.f_ns,
        fisher_info: 80.0,
        log_lik: -50.0,
        n_pairs: 100,
    };
    let psm = fam.pair_score_matrix(pi, pi, &est, 0.75);
    assert!(psm.c_cod.abs() > 1e-4, "Expected non-zero c_cod at beta=0.75");

    // 1. Exact observations: E_{H0}[exp(S)] == 1.0
    let n = gcode.n_sense;
    let mut e_exact = 0.0f64;
    for u in 0..n {
        for v in 0..n {
            e_exact += psm.pi_x[u] * psm.pi_y[v] * (psm.s_exact[u * n + v] as f64).exp();
        }
    }
    assert!(
        (e_exact - 1.0).abs() < 1e-5,
        "Exact E[exp(S)] at beta=0.75 was {} (expected 1.0)",
        e_exact
    );

    // 2. Singleton IUPAC observation (exact triplet routed via Iupac([u8;3])) MUST match s_exact identically (including -c_cod)!
    for u in [0u8, 5, 17, 42] {
        let trip = codexa::genetic_code::codon64_bases(gcode.sense_to_codon64[u as usize]);
        let obs_single = CodonObs::Iupac(trip);
        for v in [0u8, 5, 19, 55] {
            let s_ex = psm.score_obs(CodonObs::Exact(u), CodonObs::Exact(v), &gcode);
            let s_iu = psm.score_obs(obs_single, CodonObs::Exact(v), &gcode);
            assert!(
                (s_ex - s_iu).abs() < 1e-4,
                "beta=0.75 mismatch Exact({}, {})={} vs singleton Iupac={} (c_cod dropped?)",
                u, v, s_ex, s_iu
            );
        }
    }

    // 3. Unknown (NNN) MUST remain strictly neutral (0.0) even when beta != 1.0!
    for v in 0..n {
        let s_u = psm.score_obs(CodonObs::Unknown, CodonObs::Exact(v as u8), &gcode);
        assert!(s_u.abs() < 1e-6, "Unknown(NNN) not neutral at beta=0.75: {}", s_u);
    }
}

#[test]
fn test_v03_h7_exact_gsc_1994_zero_leaf_init_clade_deweighting() {
    use codexa::align::tree::{gsc_weights, GuideNode, GuideTree};
    // Build 10 near-identical duplicates (bl=0.005 each inside a clade of stem 1.0) vs 1 outgroup (bl=1.0).
    // Under exact GSC (1994) with leaf init = 0.0, total clade weight / outgroup weight should be ~1.05,
    // NOT ~5.5 as caused by the erroneous w=1.0 leaf init!
    let mut clade = GuideNode::Leaf(0);
    let mut clade_leaves = vec![0usize];
    for k in 1..10usize {
        clade_leaves.push(k);
        clade = GuideNode::Internal {
            left: Box::new(clade),
            right: Box::new(GuideNode::Leaf(k)),
            left_len: if k == 1 { 0.005 } else { 0.001 },
            right_len: 0.005,
            leaves: clade_leaves.clone(),
        };
    }
    let mut all_leaves = clade_leaves;
    all_leaves.push(10);
    let root = GuideNode::Internal {
        left: Box::new(clade),
        right: Box::new(GuideNode::Leaf(10)),
        left_len: 1.0,
        right_len: 1.0,
        leaves: all_leaves,
    };
    let tree = GuideTree { root };
    let w = gsc_weights(&tree, 11);
    let clade_w: f64 = w[0..10].iter().sum();
    let out_w: f64 = w[10];
    assert!(
        (clade_w / out_w - 1.0).abs() < 0.15,
        "GSC failed to deweight 10 duplicates: clade_w={:.4} out_w={:.4} ratio={:.4}",
        clade_w, out_w, clade_w / out_w
    );
}

#[test]
fn test_v03_m1_fit_family_grouped_per_branch_map() {
    use codexa::models::codon_ctmc::SynMode;
    let gcode = GeneticCode::from_id(1).unwrap();
    let base = syn_seq(314, 90, 0.55, &gcode);
    let s1 = mutate_cds(&base, 101, 0.08, &gcode);
    let s2 = mutate_cds(&base, 202, 0.35, &gcode);
    let to_obs = |s: &str| -> Vec<u8> {
        s.as_bytes()
            .chunks_exact(3)
            .filter_map(|c| gcode.translate_sense_idx(c[0], c[1], c[2]))
            .collect()
    };
    let o0 = to_obs(&base);
    let o1 = to_obs(&s1);
    let o2 = to_obs(&s2);
    let g_short: Vec<(u8, u8)> = o0.iter().copied().zip(o1.iter().copied()).collect();
    let g_long: Vec<(u8, u8)> = o0.iter().copied().zip(o2.iter().copied()).collect();
    let genes = vec![
        extract_clean_cds(
            &OrientedSeq { id: "a".into(), seq: base.into_bytes(), strand: Strand::Plus, orig_len: 270 },
            &gcode,
        ),
        extract_clean_cds(
            &OrientedSeq { id: "b".into(), seq: s1.into_bytes(), strand: Strand::Plus, orig_len: 270 },
            &gcode,
        ),
        extract_clean_cds(
            &OrientedSeq { id: "c".into(), seq: s2.into_bytes(), strand: Strand::Plus, orig_len: 270 },
            &gcode,
        ),
    ];
    let slices: Vec<&[CodonSpan]> = genes.iter().map(|g| g.codons.as_slice()).collect();
    let fam = FamilyCodonModel::fit_family_grouped(
        &gcode,
        &slices,
        &[g_short, g_long],
        SynMode::default(),
        None,
    );
    assert!(fam.params.kappa.is_finite() && fam.params.kappa > 0.5);
    assert!(fam.params.omega.is_finite() && fam.params.omega > 0.01 && fam.params.omega < 2.0);
}

#[test]
fn test_v03_m8_input_validation_dup_headers_non_iupac_all_n_and_n1_force_fs() {
    let bin = env!("CARGO_BIN_EXE_codexa");
    let tmp = std::env::temp_dir().join("codexa_v03_m8_val");
    let _ = std::fs::create_dir_all(&tmp);

    // 1. Duplicate FASTA headers rejected with non-zero exit code
    let dup_fa = tmp.join("dup.fa");
    std::fs::write(&dup_fa, ">seq1\nATGAAAGGGTTT\n>seq1\nATGCCCGGGTTT\n").unwrap();
    let out_dup = Command::new(bin)
        .args(["align", "-i", dup_fa.to_str().unwrap(), "--out-codon", tmp.join("d.cod").to_str().unwrap(), "--quiet"])
        .output()
        .unwrap();
    assert!(!out_dup.status.success(), "Duplicate FASTA ID must be rejected");

    // 2. Non-IUPAC garbage bytes rejected with non-zero exit code
    let bad_fa = tmp.join("bad.fa");
    std::fs::write(&bad_fa, ">s1\nATG***123GGG\n>s2\nATGAAAGGGTTT\n").unwrap();
    let out_bad = Command::new(bin)
        .args(["align", "-i", bad_fa.to_str().unwrap(), "--out-codon", tmp.join("b.cod").to_str().unwrap(), "--quiet"])
        .output()
        .unwrap();
    assert!(!out_bad.status.success(), "Non-IUPAC bytes must be rejected");

    // 3. All-N sequences MUST NOT be classified as mode=clean_cds
    let alln_fa = tmp.join("alln.fa");
    let n180 = "N".repeat(180);
    write_fasta_strings(&alln_fa, &[("n1".into(), n180.clone()), ("n2".into(), n180)], 80).unwrap();
    let rep_alln = tmp.join("alln.json");
    let out_alln = Command::new(bin)
        .args([
            "align", "-i", alln_fa.to_str().unwrap(),
            "--out-codon", tmp.join("alln.cod").to_str().unwrap(),
            "--out-report", rep_alln.to_str().unwrap(),
            "--quiet",
        ])
        .output()
        .unwrap();
    assert!(out_alln.status.success());
    let rep_txt = std::fs::read_to_string(&rep_alln).unwrap();
    assert!(
        !rep_txt.contains("\"clean_cds\""),
        "All-N input was misclassified as clean_cds: {}",
        rep_txt
    );

    // 4. N=1 with --force-frameshifts runs cleanly without ignoring the flag
    let n1_fa = tmp.join("n1_fs.fa");
    let cds = "ATGGTGCACCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTAA";
    write_fasta_strings(&n1_fa, &[("solo".into(), cds.to_string())], 80).unwrap();
    let out_n1 = Command::new(bin)
        .args([
            "align", "-i", n1_fa.to_str().unwrap(),
            "--out-codon", tmp.join("n1.cod").to_str().unwrap(),
            "--force-frameshifts",
            "--quiet",
        ])
        .output()
        .unwrap();
    assert!(out_n1.status.success(), "N=1 --force-frameshifts failed");
}

#[test]
fn test_v03_h5_multi_gene_consistent_primary_and_sibling_files() {
    let bin = env!("CARGO_BIN_EXE_codexa");
    let gcode = GeneticCode::from_id(1).unwrap();
    // Build a 4-sequence locus with TWO distinct conserved single-exon genes separated by 600 bp
    let g1_base = syn_seq(1111, 80, 0.50, &gcode);
    let g2_base = syn_seq(2222, 75, 0.55, &gcode);
    let spacer = "TTACGATGCGTAACGTTAGCGATCGTAACCGGTTAA".repeat(17); // 612 bp stop-rich spacer
    let recs: Vec<(String, String)> = (0..4)
        .map(|i| {
            let a = mutate_cds(&g1_base, 10 + i as u64, 0.10, &gcode);
            let b = mutate_cds(&g2_base, 20 + i as u64, 0.10, &gcode);
            (format!("sp{}", i), format!("TTAGGC{}TAA{}{}TAAACC", a, spacer, b))
        })
        .collect();

    let tmp = std::env::temp_dir().join("codexa_v03_h5_mg");
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp).unwrap();
    let in_fa = tmp.join("in.fa");
    let out_cod = tmp.join("out.cod.fa");
    let out_gff = tmp.join("out.gff3");
    let out_rep = tmp.join("out.json");
    write_fasta_strings(&in_fa, &recs, 80).unwrap();

    let st = Command::new(bin)
        .args([
            "align",
            "-i", in_fa.to_str().unwrap(),
            "--multi-gene",
            "--no-splicing",
            "--out-codon", out_cod.to_str().unwrap(),
            "--out-gff", out_gff.to_str().unwrap(),
            "--out-report", out_rep.to_str().unwrap(),
            "-j", "2",
            "--quiet",
        ])
        .status()
        .unwrap();
    assert!(st.success(), "--multi-gene align failed");

    // Primary output MUST pass tamper-proof score_v2 with 0 errors (no cluster mismatch in primary GFF!)
    let sc0 = Command::new(bin)
        .args([
            "score",
            "--raw-input", in_fa.to_str().unwrap(),
            "--ref-msa", out_cod.to_str().unwrap(),
            "--ref-gff", out_gff.to_str().unwrap(),
            "--pred-msa", out_cod.to_str().unwrap(),
            "--pred-gff", out_gff.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(
        sc0.status.code(),
        Some(0),
        "Primary --multi-gene cluster failed score_v2: {}",
        String::from_utf8_lossy(&sc0.stderr)
    );

    // If sibling cluster_1 exists, its paired codon MSA and GFF3 MUST also pass score_v2!
    let c1_cod = tmp.join("out.cod.cluster_1.fa");
    let c1_gff = tmp.join("out.cluster_1.gff3");
    if c1_cod.exists() {
        assert!(c1_gff.exists(), "cluster_1 codon MSA emitted without matching cluster_1 GFF3");
        let sc1 = Command::new(bin)
            .args([
                "score",
                "--raw-input", in_fa.to_str().unwrap(),
                "--ref-msa", c1_cod.to_str().unwrap(),
                "--ref-gff", c1_gff.to_str().unwrap(),
                "--pred-msa", c1_cod.to_str().unwrap(),
                "--pred-gff", c1_gff.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert_eq!(
            sc1.status.code(),
            Some(0),
            "Sibling cluster_1 failed score_v2: {}",
            String::from_utf8_lossy(&sc1.stderr)
        );
    }
}

#[test]
fn test_v031_n1_unseen_viral_omega15_220cod_orientation_and_full_recovery() {
    // Reproduces the exact unseen adversarial viral_len_220 (omega=1.5, random 180-bp flanks)
    // cohort where v0.3.0 flipped 0/6 strands due to partial Pass-1 collapse (mean_cod_p = 160).
    let gcode = GeneticCode::from_id(1).unwrap();
    let mut st = 20261230u64;
    fn next_f(st: &mut u64) -> f64 {
        *st = st
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((*st >> 11) as f64) / ((1u64 << 53) as f64)
    }
    fn rand_flank(st: &mut u64, len: usize) -> String {
        let bases = [b'A', b'C', b'G', b'T'];
        let mut s = String::with_capacity(len);
        for _ in 0..len {
            s.push(bases[(next_f(st) * 4.0) as usize % 4] as char);
        }
        s
    }

    let root = syn_seq(20261230, 220, 0.50, &gcode);
    let mut recs: Vec<FastaRecord> = Vec::new();
    let mut expected_strands: Vec<Strand> = Vec::new();
    for i in 0..6 {
        // Mutate under strong positive selection (high nonsynonymous rate, no internal stops)
        let mut cds = String::with_capacity(root.len());
        cds.push_str(&root[0..3]);
        for c in 1..220 {
            let orig = &root[c * 3..c * 3 + 3];
            if next_f(&mut st) < 0.35 {
                // Pick a different sense codon (favoring nonsynonymous changes like omega=1.5)
                let idx = (next_f(&mut st) * gcode.n_sense as f64) as usize % gcode.n_sense;
                let b = codexa::genetic_code::codon64_bases(gcode.sense_to_codon64[idx]);
                cds.push(b[0] as char);
                cds.push(b[1] as char);
                cds.push(b[2] as char);
            } else {
                cds.push_str(orig);
            }
        }
        let f5 = rand_flank(&mut st, 180);
        let f3 = rand_flank(&mut st, 180);
        let full = format!("{}{}TAA{}", f5, cds, f3);
        let flip = i % 2 == 1;
        let seq = if flip {
            String::from_utf8(reverse_complement(full.as_bytes())).unwrap()
        } else {
            full
        };
        expected_strands.push(if flip { Strand::Minus } else { Strand::Plus });
        recs.push(rec(&format!("v{}", i), &seq));
    }

    let d_cfg = DiscoveryConfigV2::default();
    let disc = discover_genes_v2(&recs, &gcode, &d_cfg);
    assert_eq!(disc.genes.len(), 6);
    for (i, g) in disc.genes.iter().enumerate() {
        assert_eq!(
            g.strand, expected_strands[i],
            "Viral omega>1 taxon v{} flipped to wrong strand!",
            i
        );
        assert!(
            g.codons.len() >= 190,
            "Viral omega>1 taxon v{} collapsed to {} codons (expected ~220)",
            i,
            g.codons.len()
        );
        assert_eq!(g.introns.len(), 0, "Unexpected spurious intron on viral v{}", i);
        assert_eq!(g.frameshifts.len(), 0, "Unexpected spurious FS on viral v{}", i);
    }
}

#[test]
fn test_v031_n2_m9_5050_mixed_strand_clean_cds_tables_1_6_11() {
    // Verifies 50/50 mixed-strand clean CDS cohorts on Tables 1, 6, and 11 NEVER bypass
    // synchronize_strands even when reverse-complemented sequences lack frame-0 internal stops.
    for &(table_id, start_cod, stop_a, stop_b) in &[
        (1u32, "ATG", "TAA", "TGA"),
        (6u32, "ATG", "TGA", "TGA"),
        (11u32, "GTG", "TGA", "TAG"),
    ] {
        let gcode = GeneticCode::from_id(table_id).unwrap();
        // Construct a 60-codon ORF whose reverse complement also has zero internal frame-0 stops!
        let safe_codons = ["GCT", "GCC", "GGT", "GGC", "CCG", "ACG", "GTG", "CTG", "AAG", "GAG"];
        let mut body = String::from(start_cod);
        for k in 0..59 {
            body.push_str(safe_codons[k % safe_codons.len()]);
        }
        let s_fwd = format!("{}{}", body, stop_a);
        let s_rev_orig = format!("{}{}", body, stop_b);
        let s_rev = String::from_utf8(reverse_complement(s_rev_orig.as_bytes())).unwrap();

        let recs = vec![
            rec("fwd1", &s_fwd),
            rec("fwd2", &s_fwd),
            rec("rev1", &s_rev),
            rec("rev2", &s_rev),
        ];
        let disc = discover_genes_v2(&recs, &gcode, &DiscoveryConfigV2::default());
        assert_eq!(disc.genes[0].strand, Strand::Plus, "Table {} fwd1 wrong strand", table_id);
        assert_eq!(disc.genes[1].strand, Strand::Plus, "Table {} fwd2 wrong strand", table_id);
        assert_eq!(disc.genes[2].strand, Strand::Minus, "Table {} rev1 failed 50/50 strand sync!", table_id);
        assert_eq!(disc.genes[3].strand, Strand::Minus, "Table {} rev2 failed 50/50 strand sync!", table_id);
    }
}

#[test]
fn test_v031_n3_dec_band_preserves_widened_lower_and_upper_bounds() {
    // Reproduces Probe6 (lq=kc=1000): base_diag.lo[401]=241, widened CSR entry at row 400 col 100
    // (c_lo = 93) MUST NOT be clipped back up to 240!
    let lq = 1000usize;
    let kc = 1000usize;
    let mut rows: Vec<Vec<(u32, f64)>> = vec![Vec::new(); lq];
    rows[400].push((100, 0.90)); // c_lo = (100+1)-8 = 93 < base_diag.lo[401] (= 241)
    rows[200].push((850, 0.90)); // c_hi = (850+1)+8 = 859 > base_diag.hi[201] (= 361)
    let unal = vec![0.10f64; lq];
    let csr = SparsePostCsr::from_rows(lq, kc, &rows, &unal, 0.01, 16);
    let band = codexa::align::felsenstein_profile::build_widened_dec_band(lq, kc, &csr);

    assert!(!band.is_full);
    assert!(
        band.lo[401] <= 93,
        "Widened lower bound clipped! Expected lo[401] <= 93, got {}",
        band.lo[401]
    );
    assert!(
        band.hi[201] >= 859,
        "Widened upper bound clipped! Expected hi[201] >= 859, got {}",
        band.hi[201]
    );
    assert_eq!(band.lo[0], 0);
    assert_eq!(band.hi[lq], kc);
    for i in 0..=lq {
        assert!(band.lo[i] <= band.hi[i], "Invalid band interval at row {}", i);
        if i > 0 {
            assert!(band.lo[i] >= band.lo[i - 1], "Non-monotonic lo at row {}", i);
            assert!(band.hi[i] >= band.hi[i - 1], "Non-monotonic hi at row {}", i);
        }
    }
}

#[test]
fn test_v031_n4_discover_multi_gene_siblings_pass1_only_and_force_fs() {
    let bin = env!("CARGO_BIN_EXE_codexa");
    let gcode = GeneticCode::from_id(1).unwrap();
    let g1_base = syn_seq(5101, 90, 0.5, &gcode);
    let g2_base = syn_seq(5202, 85, 0.5, &gcode);
    let spacer = "TAATAGTGATAATAGTGATAA".repeat(20);
    let recs: Vec<(String, String)> = (0..4)
        .map(|i| {
            let a = mutate_cds(&g1_base, 10 + i as u64, 0.08, &gcode);
            let b = mutate_cds(&g2_base, 20 + i as u64, 0.08, &gcode);
            (format!("sp{}", i), format!("TTAGGC{}TAA{}{}TAAACC", a, spacer, b))
        })
        .collect();

    let tmp = std::env::temp_dir().join("codexa_v031_n4_disc");
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp).unwrap();
    let in_fa = tmp.join("in.fa");
    let out_gff = tmp.join("out.gff3");
    let out_aa = tmp.join("out.aa.fa");
    let out_cds = tmp.join("out.cds.fa");
    write_fasta_strings(&in_fa, &recs, 80).unwrap();

    // Test discover --multi-gene --discovery-pass1-only
    let st = Command::new(bin)
        .args([
            "discover",
            "-i", in_fa.to_str().unwrap(),
            "--multi-gene",
            "--no-splicing",
            "--discovery-pass1-only",
            "--out-gff", out_gff.to_str().unwrap(),
            "--out-aa", out_aa.to_str().unwrap(),
            "--out-cds", out_cds.to_str().unwrap(),
            "--quiet",
        ])
        .status()
        .unwrap();
    assert!(st.success(), "codexa discover --multi-gene failed");

    // Primary GFF3/AA/CDS must have clean plain headers (zero '|cluster_' pollution) and pass=1
    let gff0 = std::fs::read_to_string(&out_gff).unwrap();
    let aa0 = std::fs::read_to_string(&out_aa).unwrap();
    assert!(!aa0.contains("|cluster_"), "Primary AA FASTA leaked |cluster_ header!");
    assert!(!gff0.contains("pass=2"), "Primary GFF3 ran Pass-2 despite --discovery-pass1-only!");
    assert_eq!(gff0.matches("\tgene\t").count(), 4, "Primary GFF3 must contain exactly 4 cluster-0 genes");

    let c1_gff = tmp.join("out.cluster_1.gff3");
    let c1_aa = tmp.join("out.aa.cluster_1.fa");
    let c1_cds = tmp.join("out.cds.cluster_1.fa");
    assert!(c1_gff.exists(), "discover --multi-gene failed to emit cluster_1 GFF3 sibling!");
    assert!(c1_aa.exists(), "discover --multi-gene failed to emit cluster_1 AA sibling!");
    assert!(c1_cds.exists(), "discover --multi-gene failed to emit cluster_1 CDS sibling!");
    let gff1 = std::fs::read_to_string(&c1_gff).unwrap();
    let aa1 = std::fs::read_to_string(&c1_aa).unwrap();
    assert!(!aa1.contains("|cluster_"), "Sibling AA FASTA leaked |cluster_ header!");
    assert!(
        !gff1.contains("pass=2"),
        "Secondary cluster ran Pass-2 despite --discovery-pass1-only!"
    );

    // Also verify `codexa discover --force-frameshifts` CLI flag works on N=1
    let n1_fa = tmp.join("n1.fa");
    let n1_gff = tmp.join("n1.gff3");
    write_fasta_strings(&n1_fa, &[("only1".to_string(), format!("ATG{}TAA", &g1_base[3..]))], 80).unwrap();
    let st_fs = Command::new(bin)
        .args([
            "discover",
            "-i", n1_fa.to_str().unwrap(),
            "--force-frameshifts",
            "--out-gff", n1_gff.to_str().unwrap(),
            "--quiet",
        ])
        .status()
        .unwrap();
    assert!(st_fs.success(), "codexa discover --force-frameshifts failed");
}

#[test]
fn test_v031_m8_rejects_sequence_data_before_first_fasta_header() {
    let bin = env!("CARGO_BIN_EXE_codexa");
    let tmp = std::env::temp_dir().join("codexa_v031_m8_hdr");
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp).unwrap();
    let bad_fa = tmp.join("data_before_hdr.fa");
    std::fs::write(&bad_fa, "ATGAAACCCGGGTTT\n>seq1\nATGAAACCCGGGTTTTAA\n").unwrap();

    let out = Command::new(bin)
        .args(["align", "-i", bad_fa.to_str().unwrap(), "--quiet"])
        .output()
        .unwrap();
    assert!(
        !out.status.success(),
        "Expected non-zero exit on sequence data before first '>' header"
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("before first '>'"),
        "Unexpected error message: {}",
        stderr
    );
}


