use codexa::align::pair_hmm::{pair_hmm_forward_backward, PairHmmParams};
use codexa::align::{align_discovered_genes, AlignConfig};
use codexa::discovery::sketch::OrientedSeq;
use codexa::discovery::spliced_viterbi::extract_clean_cds;
use codexa::discovery::{discover_genes, DiscoveryConfig, DiscoveryMode};
use codexa::genetic_code::{reverse_complement, GeneticCode, Strand};
use codexa::io::FastaRecord;
use codexa::metrics::compute_frame_preservation;
use codexa::models::codon_ctmc::DualEvolutionModel;
use codexa::models::structure::StructuralProfile;

fn rec(id: &str, seq: &str) -> FastaRecord {
    FastaRecord {
        id: id.to_string(),
        description: id.to_string(),
        seq: seq.as_bytes().to_vec(),
    }
}

#[test]
fn test_ctmc_detailed_balance_and_row_sums() {
    let gcode = GeneticCode::from_id(1).unwrap();
    let model = DualEvolutionModel::new(&gcode);

    for &t in &[0.05, 0.5, 1.5, 3.0] {
        // AA CTMC
        let paa = model.aa_ctmc.transition_probs(t);
        let n = 20;
        for i in 0..n {
            let rs: f64 = paa[i * n..(i + 1) * n].iter().sum();
            assert!((rs - 1.0).abs() < 1e-8, "AA row {} sum = {}", i, rs);
            for j in (i + 1)..n {
                let lhs = model.aa_ctmc.pi[i] * paa[i * n + j];
                let rhs = model.aa_ctmc.pi[j] * paa[j * n + i];
                assert!(
                    (lhs - rhs).abs() < 1e-9,
                    "AA detailed balance failed at t={}, ({}, {}): {} vs {}",
                    t,
                    i,
                    j,
                    lhs,
                    rhs
                );
            }
        }

        // Codon 61x61 CTMC
        let pc = model.codon_ctmc.transition_probs(t);
        let m = model.n_sense;
        assert_eq!(m, 61);
        for i in 0..m {
            let rs: f64 = pc[i * m..(i + 1) * m].iter().sum();
            assert!((rs - 1.0).abs() < 1e-7, "Codon row {} sum = {}", i, rs);
            for j in (i + 1)..m {
                let lhs = model.codon_ctmc.pi[i] * pc[i * m + j];
                let rhs = model.codon_ctmc.pi[j] * pc[j * m + i];
                assert!(
                    (lhs - rhs).abs() < 1e-9,
                    "Codon detailed balance failed at t={}, ({}, {})",
                    t,
                    i,
                    j
                );
            }
        }
    }

    // Check synonymous delta boundedness even at very small t
    let sd_small = model.syn_delta_at(0.02);
    for &v in &sd_small {
        assert!(v.is_finite() && v >= -2.01 && v <= 2.01, "Unbounded syn_delta: {}", v);
    }
}

#[test]
fn test_iupac_degenerate_translation() {
    let gcode = GeneticCode::from_id(1).unwrap();
    assert_eq!(gcode.translate_codon(b'C', b'T', b'N'), codexa::genetic_code::char_to_aa(b'L'));
    assert_eq!(gcode.translate_codon(b'G', b'C', b'N'), codexa::genetic_code::char_to_aa(b'A'));
    assert_eq!(gcode.translate_codon(b'A', b'A', b'Y'), codexa::genetic_code::char_to_aa(b'N'));
    assert_eq!(gcode.translate_codon(b'A', b'A', b'R'), codexa::genetic_code::char_to_aa(b'K'));
    assert_eq!(gcode.translate_codon(b'G', b'A', b'Y'), codexa::genetic_code::char_to_aa(b'D'));
    assert_eq!(gcode.translate_codon(b'G', b'A', b'R'), codexa::genetic_code::char_to_aa(b'E'));
    assert_eq!(gcode.translate_codon(b'T', b'G', b'R'), codexa::genetic_code::AA_UNKNOWN); // TGA=* / TGG=W
}

#[test]
fn test_pair_hmm_partition_symmetry_and_marginal_conservation() {
    let gcode = GeneticCode::from_id(1).unwrap();
    let model = DualEvolutionModel::new(&gcode);
    let mut params = PairHmmParams::default();
    params.min_posterior = 0.0; // retain all match posteriors to check exact sum == 1.0

    let sx_dna = b"ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGAT";
    let sy_dna = b"ATGGTGCATCTGACTCCTGAAGAGAAGTCTGCTGTTACCGCCTTGTGGGGCAAAGTTAATGTCGATGAAGTAGGTGGCGAGGCCCTGGGAAGGCTGCTTGTGGTCTATCCTTGGACTCAGAGGTTCTTTGAAAGCTTTGGAGACCTGTCTTCTCCTGAC";
    let gx = extract_clean_cds(
        &OrientedSeq {
            id: "x".into(),
            seq: sx_dna.to_vec(),
            strand: Strand::Plus,
            orig_len: sx_dna.len(),
        },
        &gcode,
    );
    let gy = extract_clean_cds(
        &OrientedSeq {
            id: "y".into(),
            seq: sy_dna.to_vec(),
            strand: Strand::Plus,
            orig_len: sy_dna.len(),
        },
        &gcode,
    );
    let aax = gx.aa_sequence();
    let aay = gy.aa_sequence();
    let stx = StructuralProfile::from_aa_seq(&aax);
    let sty = StructuralProfile::from_aa_seq(&aay);

    let (post, ux, uy, zf, zb) = pair_hmm_forward_backward(
        &gx, &aax, &stx, &gy, &aay, &sty, &model, &params, 0.35, 0.70,
    );
    assert!(
        (zf - zb).abs() < 1e-6,
        "Forward/Backward partition mismatch: Z_F={} vs Z_B={} (diff={})",
        zf,
        zb,
        (zf - zb).abs()
    );

    // Check sum_j P(x_i ~ y_j) + P(x_i ~ -) == 1.0 for every i
    for i in 0..aax.len() {
        let pm_sum: f64 = post.rows[i].iter().map(|&(_, p)| p as f64).sum();
        let total = pm_sum + ux[i] as f64;
        assert!(
            (total - 1.0).abs() < 1e-4,
            "Row {} probability not conserved: match={} + unaln={} = {}",
            i,
            pm_sum,
            ux[i],
            total
        );
    }
    // Check column marginal conservation for y
    for j in 0..aay.len() {
        let mut pm_sum = 0.0f64;
        for i in 0..aax.len() {
            for &(jj, p) in &post.rows[i] {
                if jj as usize == j {
                    pm_sum += p as f64;
                }
            }
        }
        let total = pm_sum + uy[j] as f64;
        assert!(
            (total - 1.0).abs() < 1e-4,
            "Col {} probability not conserved: match={} + unaln={} = {}",
            j,
            pm_sum,
            uy[j],
            total
        );
    }
}

#[test]
fn test_split_codon_phase0_phase1_phase2_splicing_and_strand_recovery() {
    let gcode = GeneticCode::from_id(1).unwrap();
    let model = DualEvolutionModel::new(&gcode);

    // Build a realistic synthetic conserved coding gene split by:
    //  - Intron 1 in phase 1 (1 base before GT, 2 bases after AG)
    //  - Intron 2 in phase 2 (2 bases before GT, 1 base after AG)
    //  - Intron 3 in phase 0 (clean codon boundary)
    let exon1 = "ATGGTGCACCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGC";
    let exon2 = "AGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAG";
    let exon3 = "GTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGT";
    let exon4 = "GAACTGCACTGTGACAAGCTGCACGTGGATCCTGAGAACTTCAGGCTCCTGGGCAACGTGCTGGTCTGTGTGCTGGCCCATCACTTTGGC";
    let full_cds = format!("{}{}{}{}TAA", exon1, exon2, exon3, exon4);
    assert_eq!(full_cds.len() % 3, 0);

    let intron_p0 = "GTGAGTACCTTAACGTTGCAATAAGTTTTGTTTATCTAACTGTTTTCTCCCACCCTTAG"; // 59 bp GT..AG + PPT
    let intron_p1 = "GTAAGTCTTAATTAAGATGCATTTGACTAAGCTTAATTTCCTCTTTCCTCCCTTCCCAG"; // 59 bp
    let intron_p2 = "GTTGGTATCAAGGTTACAAGACAGGTTTAAGGAGACCAATAGAAACTGGGCATGTGGAGACAGAGAAGACTCTTGGGTTTCTGATAGGCACTGACTCTCTCTGCCTATTGGTCTATTTTCCCACCCTTAG"; // 130 bp HBB-like!

    // Construct sequences where:
    //  seq1: unspliced + flanking UTRs (plus strand)
    //  seq2: phase-1 intron splitting exon1/exon2 (1 nt from exon2 moved before intron -> ...A | GTAAGT...AG | GG...)
    //  seq3: phase-2 intron splitting exon2/exon3 (2 nt from exon3 moved before intron -> ...GT | GTTGGT...AG | G...)
    //  seq4: phase-0 intron between exon3/exon4, REVERSE COMPLEMENTED!
    let flank5_1 = "ACATTTGCTTCTGACACAACTGTGTTCACTAGCAACCTCAAACAGACACC";
    let flank3_1 = "GCTCGCTTTCTTGCTGTCCAATTTCTATTAAAGGTTCCTTTGTTCCCTAAGTCCAACTAC";
    let flank5_2 = "TGTTACCGAATAGGTTCAATGCTAGCACTAGTAATCCCATAAACAGCCAC";
    let flank3_2 = "CTCAATACTTTAGAGACATAGGTGATCCTAGTTGTCAAGGCTAATTCCTGACGTTTATTA";
    let flank5_3 = "GGCTAAACTTCTCATCGGTTAATCGGTACTTTGCACATAAGAAACCAGCC";
    let flank3_3 = "ATTAGGTCTCCCATAACTGTACGATTCATATGTCCTGTAAGGTTTACTGAATCGGTAATA";
    let flank5_4 = "CCTTGAATATCAATGGTACTCAAACTTTGTATAACCAATCTAAAGACACC";
    let flank3_4 = "TAATCCGTTAAAGCTCACTAATTAGCGGTTTATCAACAGCGTTAATCTCATGAGACATAT";

    let e1_plus_1 = format!("{}{}", exon1, &exon2[..1]);
    let e2_rem = &exon2[1..];
    let e2_plus_2 = format!("{}{}", exon2, &exon3[..2]);
    let e3_rem = &exon3[2..];

    let s1 = format!("{}{}{}", flank5_1, full_cds, flank3_1);
    let s2 = format!("{}{}{}{}{}{}{}", flank5_2, e1_plus_1, intron_p1, e2_rem, exon3, exon4, format!("TAA{}", flank3_2));
    let s3 = format!("{}{}{}{}{}{}{}", flank5_3, exon1, e2_plus_2, intron_p2, e3_rem, exon4, format!("TAA{}", flank3_3));
    let s4_fwd = format!("{}{}{}{}{}{}{}", flank5_4, exon1, exon2, exon3, intron_p0, exon4, format!("TAA{}", flank3_4));
    let s4_rc = String::from_utf8(reverse_complement(s4_fwd.as_bytes())).unwrap();

    let records = vec![
        rec("ref_unspliced", &s1),
        rec("phase1_sp", &s2),
        rec("phase2_sp", &s3),
        rec("phase0_revcomp", &s4_rc),
    ];

    let cfg = DiscoveryConfig {
        mode: DiscoveryMode::Genomic,
        allow_frameshifts: true,
        allow_splicing: true,
        min_intron_len: 30,
        force_plus_strand: false,
    };
    let disc = discover_genes(&records, &gcode, &model, &cfg);
    let expected_aa = extract_clean_cds(
        &OrientedSeq {
            id: "e".into(),
            seq: full_cds.as_bytes().to_vec(),
            strand: Strand::Plus,
            orig_len: full_cds.len(),
        },
        &gcode,
    )
    .aa_string();

    for g in &disc.genes {
        assert_eq!(
            g.aa_string(),
            expected_aa,
            "Gene '{}' (strand {:?}, introns {:?}) failed exact spliced AA recovery!\nGot: {}\nExp: {}",
            g.seq_id,
            g.strand,
            g.introns,
            g.aa_string(),
            expected_aa
        );
    }
    assert_eq!(disc.genes[1].introns.len(), 1);
    assert_eq!(disc.genes[1].introns[0].phase, 1);
    assert_eq!(disc.genes[2].introns.len(), 1);
    assert_eq!(disc.genes[2].introns[0].phase, 2);
    assert_eq!(disc.genes[3].introns.len(), 1);
    assert_eq!(disc.genes[3].introns[0].phase, 0);
    assert_eq!(disc.genes[3].strand, Strand::Minus);

    // Check full alignment preserves reading frame 100%
    let aln = align_discovered_genes(&disc.genes, &model, &AlignConfig::default());
    let cod_bytes: Vec<(String, Vec<u8>)> = aln
        .codon_entries
        .iter()
        .map(|(k, v)| (k.clone(), v.as_bytes().to_vec()))
        .collect();
    assert_eq!(compute_frame_preservation(&cod_bytes), 1.0);
    for ((_, aa), (_, cod)) in aln.aa_entries.iter().zip(aln.codon_entries.iter()) {
        assert_eq!(cod.len(), aa.len() * 3);
    }
}

#[test]
fn test_frameshift_rescue_and_terminal_stop_clean_cds() {
    let gcode = GeneticCode::from_id(1).unwrap();
    let model = DualEvolutionModel::new(&gcode);

    let cds = "ATGGTGCACCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGTTAA";
    // Insert 1 extra nucleotide 'C' in the middle (+1 frameshift)
    let fs_ins1 = format!("{}C{}", &cds[..120], &cds[120..]);
    // Delete 1 nucleotide in the middle (-1 frameshift)
    let fs_del1 = format!("{}{}", &cds[..150], &cds[151..]);

    let records = vec![
        rec("wt1", cds),
        rec("wt2", cds),
        rec("fs_ins1", &fs_ins1),
        rec("fs_del1", &fs_del1),
    ];

    let disc = discover_genes(&records, &gcode, &model, &DiscoveryConfig::default());
    assert!(
        disc.genes[2].frameshifts.len() >= 1,
        "Expected +1 frameshift rescue on fs_ins1"
    );
    assert!(
        disc.genes[3].frameshifts.len() >= 1,
        "Expected -1 frameshift rescue on fs_del1"
    );
    // All 4 genes must retain nearly the entire coding sequence in-frame
    for g in &disc.genes {
        assert!(
            g.codons.len() >= 88,
            "Gene '{}' lost too many codons: {}",
            g.seq_id,
            g.codons.len()
        );
    }
    let aln = align_discovered_genes(&disc.genes, &model, &AlignConfig::default());
    for ((_, aa), (_, cod)) in aln.aa_entries.iter().zip(aln.codon_entries.iter()) {
        assert_eq!(cod.len(), aa.len() * 3);
    }
    let cod_bytes: Vec<(String, Vec<u8>)> = aln
        .codon_entries
        .iter()
        .map(|(k, v)| (k.clone(), v.as_bytes().to_vec()))
        .collect();
    assert_eq!(compute_frame_preservation(&cod_bytes), 1.0);
}

#[test]
fn test_clean_cds_fast_path_no_false_splicing() {
    let gcode = GeneticCode::from_id(1).unwrap();
    let model = DualEvolutionModel::new(&gcode);
    let s1 = "ATGGTGCACCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGTTAA";
    let s2 = "ATGGTGCACCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGTTAG";
    let records = vec![rec("a", s1), rec("b", s2)];
    let disc = discover_genes(&records, &gcode, &model, &DiscoveryConfig::default());
    assert_eq!(disc.mode_detected, "clean_cds");
    assert!(disc.genes[0].introns.is_empty());
    assert!(disc.genes[1].introns.is_empty());
    assert_eq!(disc.genes[0].codons.len() * 3 + 3, s1.len());
    assert!(disc.genes[0].terminal_stop.is_some());
}
