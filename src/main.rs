use clap::{Parser, Subcommand, ValueEnum};
use codexa::align::{
    align_discovered_genes_v2_with_raw, AlignConfigV2, CtmcFitMode, ObjectivePreset,
};
use codexa::discovery::{discover_genes_v2, DiscoveryConfigV2, DiscoveryMode};
use codexa::genetic_code::{FsChar, GeneticCode, Strand};
use codexa::io::{
    parse_gff3, read_aligned_fasta, read_fasta, write_clustal, write_fasta_strings, write_gff3,
    write_json_report, write_phylip, write_stockholm, DiagnosticReport, GeneSummary,
    ParsedGffGene,
};
use codexa::metrics::{score_alignment, score_v2, ScoreV2Config, ScoreV2Error, StopPolicy};
use codexa::models::codon_ctmc::SynMode;
use std::fs::File;
use std::io::BufWriter;
use std::path::{Path, PathBuf};
use std::time::Instant;

#[derive(Parser)]
#[command(
    name = "codexa",
    version = "0.3.1",
    about = "CODEXA v0.3.1: Comparative Discovery of Exons & Dual-Alphabet Phylogenetic Alignment"
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Clone, Copy, ValueEnum)]
enum ModeArg {
    Auto,
    Genomic,
    Transcript,
    CleanCds,
}

impl From<ModeArg> for DiscoveryMode {
    fn from(m: ModeArg) -> Self {
        match m {
            ModeArg::Auto => DiscoveryMode::Auto,
            ModeArg::Genomic => DiscoveryMode::Genomic,
            ModeArg::Transcript => DiscoveryMode::Transcript,
            ModeArg::CleanCds => DiscoveryMode::CleanCds,
        }
    }
}

#[derive(Clone, Copy, ValueEnum)]
enum FormatArg {
    Fasta,
    Clustal,
    Phylip,
    Stockholm,
}

#[derive(Clone, Copy, ValueEnum)]
enum ObjectiveArg {
    Balanced,
    Recall,
    Precision,
}

impl From<ObjectiveArg> for ObjectivePreset {
    fn from(o: ObjectiveArg) -> Self {
        match o {
            ObjectiveArg::Balanced => ObjectivePreset::Balanced,
            ObjectiveArg::Recall => ObjectivePreset::Recall,
            ObjectiveArg::Precision => ObjectivePreset::Precision,
        }
    }
}

#[derive(Clone, Copy, ValueEnum)]
enum SynModeArg {
    #[value(alias = "unified")]
    Auto,
    #[value(alias = "aa-only")]
    Off,
    #[value(alias = "fixed")]
    Full,
}

impl From<SynModeArg> for SynMode {
    fn from(s: SynModeArg) -> Self {
        match s {
            SynModeArg::Auto => SynMode::Unified,
            SynModeArg::Off => SynMode::AaOnly,
            SynModeArg::Full => SynMode::Fixed,
        }
    }
}

#[derive(Clone, Copy, ValueEnum)]
enum CtmcParamsArg {
    Eb,
    Prior,
    Fixed,
}

impl From<CtmcParamsArg> for CtmcFitMode {
    fn from(c: CtmcParamsArg) -> Self {
        match c {
            CtmcParamsArg::Eb => CtmcFitMode::EmpiricalBayes,
            CtmcParamsArg::Prior => CtmcFitMode::TablePrior,
            CtmcParamsArg::Fixed => CtmcFitMode::Fixed,
        }
    }
}

#[derive(Clone, Copy, ValueEnum)]
enum StopPolicyArg {
    Reconcile,
    Strict,
    Exclude,
}

impl From<StopPolicyArg> for StopPolicy {
    fn from(p: StopPolicyArg) -> Self {
        match p {
            StopPolicyArg::Reconcile => StopPolicy::Reconcile,
            StopPolicyArg::Strict => StopPolicy::Strict,
            StopPolicyArg::Exclude => StopPolicy::Exclude,
        }
    }
}

fn parse_fs_char(s: &str) -> Result<FsChar, String> {
    match s.trim() {
        "N" | "n" | "iupac-n" | "iupac" => Ok(FsChar::IupacN),
        "!" | "bang" | "macse" | "macse-bang" => Ok(FsChar::MacseBang),
        other => Err(format!(
            "Invalid --fs-char '{}': expected 'N' or '!'",
            other
        )),
    }
}

#[derive(Subcommand)]
enum Commands {
    /// Discover protein-coding regions in raw genomes/transcripts/CDSs and align by encoded AA & codon ancestry
    Align {
        /// Input nucleotide FASTA file (genomes, spliced loci, UTR mRNAs, frameshifted contigs, or clean CDSs)
        #[arg(short, long)]
        input: PathBuf,

        /// Output aligned codon nucleotide FASTA (or format specified by --format)
        #[arg(long)]
        out_codon: Option<PathBuf>,

        /// Output aligned encoded amino acid FASTA (or format specified by --format)
        #[arg(long)]
        out_aa: Option<PathBuf>,

        /// Output GFF3 annotations with exact 1-based original-strand exon/CDS/intron/frameshift coordinates
        #[arg(long)]
        out_gff: Option<PathBuf>,

        /// Output JSON diagnostic report (per-column posterior reliability, CTMC parameters, scaling tier, timings)
        #[arg(long)]
        out_report: Option<PathBuf>,

        /// Discovery regime
        #[arg(long, value_enum, default_value_t = ModeArg::Auto)]
        mode: ModeArg,

        /// NCBI genetic code table (1, 2, 4, 5, 6, 9, 11, 12)
        #[arg(short = 't', long, default_value_t = 1)]
        table: u32,

        /// Output alignment format
        #[arg(long, value_enum, default_value_t = FormatArg::Fasta)]
        format: FormatArg,

        /// Decoding objective preset on the Precision-Recall-TC Pareto frontier
        #[arg(long, value_enum, default_value_t = ObjectiveArg::Balanced)]
        objective: ObjectiveArg,

        /// Explicit override for Balanced-MEA threshold tau (overrides --objective)
        #[arg(long)]
        mea_tau: Option<f32>,

        /// Explicit override for Plan-7 Felsenstein profile weight lambda_prof (overrides --objective)
        #[arg(long)]
        profile_weight: Option<f32>,

        /// Frameshift missing-slot pad character: 'N' (IUPAC, default) or '!' (MACSE-compatible)
        #[arg(long, alias = "fs-codon-mode", default_value = "N")]
        fs_char: String,

        /// Synonymous codon-ancestry mode: auto (m-geodesic), off (AA-only), or full (fixed)
        #[arg(long, value_enum, default_value_t = SynModeArg::Auto)]
        syn_mode: SynModeArg,

        /// Deprecated v0.1 alias: setting 0.0 maps to --syn-mode off
        #[arg(long, hide = true)]
        codon_weight: Option<f32>,

        /// Stage 3.0 CTMC parameterization: eb (Empirical Bayes MAP + CF3x4), prior, or fixed
        #[arg(long, value_enum, default_value_t = CtmcParamsArg::Eb)]
        ctmc_params: CtmcParamsArg,

        /// Deprecated v0.1 alias for --ctmc-params fixed
        #[arg(long, hide = true)]
        fixed_codon_params: bool,

        /// Pair-HMM emission inverse temperature beta (default 1.0 = exact Karlin-Altschul calibration)
        #[arg(long, default_value_t = 1.0)]
        beta: f64,

        /// Rose/DSSP structural boundary gap-open amplitude gamma_struct (default 0.0 calibrated on dev_cal; e.g. 0.45 enables)
        #[arg(long, alias = "struct-gap-mod", default_value_t = 0.0)]
        struct_gamma: f32,

        /// Optional ablation-only structural emission weight (default 0.0 = disabled)
        #[arg(long, alias = "struct-weight", default_value_t = 0.0)]
        struct_emit_weight: f32,

        /// Number of PC-DW-PCT consistency transformation rounds (0 disables)
        #[arg(long, default_value_t = 2)]
        consistency_rounds: usize,

        /// Path-intermediacy attenuation alpha for PC-DW-PCT
        #[arg(long, default_value_t = 0.90)]
        path_alpha: f64,

        /// Maximum deterministic hybrid tree-edge refinement sweeps (0 disables)
        #[arg(long, alias = "max-refine", default_value_t = 3)]
        max_refine_sweeps: usize,

        /// Tier B stratified Phylo-K neighbor degree (for 16 < N <= 80)
        #[arg(long, default_value_t = 20)]
        phylo_k: usize,

        /// Tier C maximum medoid backbone size (for N > 80)
        #[arg(long, default_value_t = 64)]
        max_backbone: usize,

        /// Minimum intron length override in bp (default: table-adaptive, 30bp Table 1, 15bp Table 6)
        #[arg(long)]
        min_intron: Option<usize>,

        /// Disable intron splicing transitions
        #[arg(long)]
        no_splicing: bool,

        /// Disable minor spliceosome U12 (AT-AC / U12 GT-AG) intron transitions
        #[arg(long)]
        no_u12: bool,

        /// Disable frameshift rescue transitions
        #[arg(long)]
        no_frameshifts: bool,

        /// Force frameshift rescue transitions enabled even in strict modes
        #[arg(long)]
        force_frameshifts: bool,

        /// Force input sequences to remain on the + strand
        #[arg(long)]
        no_revcomp: bool,

        /// Emit all orthologous gene clusters in multi-gene loci
        #[arg(long)]
        multi_gene: bool,

        /// Pass-2 corridor half-width in profile columns
        #[arg(long, default_value_t = 32)]
        corridor_width: usize,

        /// Ablation toggle: skip Pass-2 profile-to-genome refinement
        #[arg(long)]
        discovery_pass1_only: bool,

        /// Append trailing terminal stop codon column to codon/AA MSAs
        #[arg(long)]
        include_terminal_stop: bool,

        /// Number of worker threads (0 = all available)
        #[arg(short = 'j', long, default_value_t = 0)]
        threads: usize,

        /// Quiet mode (suppress stderr progress summary)
        #[arg(short, long)]
        quiet: bool,
    },

    /// Discover protein-coding regions, exons, U2/U12 split-codon introns, and 4-class frameshifts without MSA
    Discover {
        #[arg(short, long)]
        input: PathBuf,
        #[arg(long)]
        out_gff: PathBuf,
        #[arg(long)]
        out_aa: Option<PathBuf>,
        #[arg(long)]
        out_cds: Option<PathBuf>,
        #[arg(long, value_enum, default_value_t = ModeArg::Auto)]
        mode: ModeArg,
        #[arg(short = 't', long, default_value_t = 1)]
        table: u32,
        #[arg(long)]
        min_intron: Option<usize>,
        #[arg(long)]
        no_splicing: bool,
        #[arg(long)]
        no_u12: bool,
        #[arg(long)]
        no_frameshifts: bool,
        #[arg(long)]
        force_frameshifts: bool,
        #[arg(long)]
        no_revcomp: bool,
        #[arg(long)]
        multi_gene: bool,
        #[arg(long, default_value_t = 32)]
        corridor_width: usize,
        #[arg(long)]
        discovery_pass1_only: bool,
        #[arg(long, alias = "fs-codon-mode", default_value = "N")]
        fs_char: String,
        #[arg(short = 'j', long, default_value_t = 0)]
        threads: usize,
        #[arg(short, long)]
        quiet: bool,
    },

    /// Evaluate a predicted alignment & GFF3 against ground truth using tamper-proof unmasked `codexa score` v2
    /// (or legacy 2-file mode via --reference and --pred)
    Score {
        /// Raw unaligned input FASTA (enables full tamper-proof unmasked v2 evaluation)
        #[arg(long)]
        raw_input: Option<PathBuf>,

        /// Ground-truth reference codon/nt MSA FASTA (v2 mode)
        #[arg(long)]
        ref_msa: Option<PathBuf>,

        /// Optional ground-truth reference GFF3 (v2 mode)
        #[arg(long)]
        ref_gff: Option<PathBuf>,

        /// Predicted codon/nt MSA FASTA (v2 mode, or legacy mode)
        #[arg(long)]
        pred_msa: Option<PathBuf>,

        /// Optional predicted GFF3 (v2 mode)
        #[arg(long)]
        pred_gff: Option<PathBuf>,

        /// Policy for 3-bp terminal stop reconciliation between GFF3 CDS and MSA
        #[arg(long, value_enum, default_value_t = StopPolicyArg::Reconcile)]
        stop_policy: StopPolicyArg,

        /// Frameshift position tolerance in codons for fs_pos_f1_d2 (default 2)
        #[arg(long, default_value_t = 2)]
        fs_tol_codons: usize,

        /// Allow unoriented external MSA rows (without GFF or _R_ prefix) to match reverse-complement raw input
        #[arg(long)]
        allow_unoriented: bool,

        /// Treat input MSAs as raw nucleotide (not triplet codon) alignments in v2 mode
        #[arg(long)]
        non_codon: bool,

        /// Optional path to write JSON report (always prints JSON to stdout)
        #[arg(long)]
        out_json: Option<PathBuf>,

        /// Legacy v0.1 2-file reference alignment FASTA
        #[arg(long)]
        reference: Option<PathBuf>,

        /// Legacy v0.1 2-file predicted alignment FASTA
        #[arg(long)]
        pred: Option<PathBuf>,

        /// Legacy v0.1 nucleotide flag
        #[arg(long)]
        nucleotide: bool,
    },
}

fn write_alignment(
    path: &PathBuf,
    entries: &[(String, String)],
    format: FormatArg,
    col_conf: Option<&[f32]>,
) -> Result<(), String> {
    match format {
        FormatArg::Fasta => write_fasta_strings(path, entries, 80),
        FormatArg::Clustal => write_clustal(path, entries),
        FormatArg::Phylip => write_phylip(path, entries),
        FormatArg::Stockholm => write_stockholm(path, entries, col_conf),
    }
}

fn cluster_sibling_path(path: &Path, cid: usize) -> PathBuf {
    let parent = path.parent();
    let stem = path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("codexa");
    let ext = path.extension().and_then(|e| e.to_str());
    let file_name = match ext {
        Some(e) if !e.is_empty() => format!("{}.cluster_{}.{}", stem, cid, e),
        _ => format!("{}.cluster_{}", stem, cid),
    };
    match parent {
        Some(p) if !p.as_os_str().is_empty() => p.join(file_name),
        _ => PathBuf::from(file_name),
    }
}

enum CliError {
    General(String),
    Tamper(String),
}

impl From<String> for CliError {
    fn from(s: String) -> Self {
        CliError::General(s)
    }
}

fn main() {
    let cli = Cli::parse();
    match run(cli) {
        Ok(()) => {}
        Err(CliError::Tamper(msg)) => {
            eprintln!("codexa tamper error: {}", msg);
            std::process::exit(2);
        }
        Err(CliError::General(msg)) => {
            eprintln!("codexa error: {}", msg);
            std::process::exit(1);
        }
    }
}

fn configure_threads(threads: usize) {
    if threads > 0 {
        let _ = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build_global();
    }
}

fn run(cli: Cli) -> Result<(), CliError> {
    match cli.command {
        Commands::Align {
            input,
            out_codon,
            out_aa,
            out_gff,
            out_report,
            mode,
            table,
            format,
            objective,
            mea_tau,
            profile_weight,
            fs_char,
            syn_mode,
            codon_weight,
            ctmc_params,
            fixed_codon_params,
            beta,
            struct_gamma,
            struct_emit_weight,
            consistency_rounds,
            path_alpha,
            max_refine_sweeps,
            phylo_k,
            max_backbone,
            min_intron,
            no_splicing,
            no_u12,
            no_frameshifts,
            force_frameshifts,
            no_revcomp,
            multi_gene,
            corridor_width,
            discovery_pass1_only,
            include_terminal_stop,
            threads,
            quiet,
        } => {
            configure_threads(threads);
            let fs_char_mode = parse_fs_char(&fs_char)?;
            let t0 = Instant::now();
            let gcode = GeneticCode::from_id(table)?;
            let records = read_fasta(&input)?;
            let raw_slices: Vec<&[u8]> = records.iter().map(|r| r.seq.as_slice()).collect();

            let d_cfg = DiscoveryConfigV2 {
                mode: mode.into(),
                allow_frameshifts: if force_frameshifts {
                    true
                } else {
                    !no_frameshifts
                },
                force_frameshifts,
                allow_splicing: !no_splicing,
                allow_u12: !no_u12,
                min_intron_len: min_intron,
                force_plus_strand: no_revcomp,
                multi_gene,
                corridor_width,
                max_genes_per_seq: 4,
                pass1_only: discovery_pass1_only,
            };

            let t_disc = Instant::now();
            let disc = discover_genes_v2(&records, &gcode, &d_cfg);
            let discovery_ms = t_disc.elapsed().as_millis() as u64;

            let eff_syn_mode = match codon_weight {
                Some(w) if w <= 0.0 => SynMode::AaOnly,
                _ => syn_mode.into(),
            };
            let eff_ctmc_mode = if fixed_codon_params {
                CtmcFitMode::Fixed
            } else {
                ctmc_params.into()
            };

            let mut a_cfg = AlignConfigV2::from_preset(objective.into());
            a_cfg.mea_tau = mea_tau;
            a_cfg.profile_weight = profile_weight;
            a_cfg.syn_mode = eff_syn_mode;
            a_cfg.ctmc_fit_mode = eff_ctmc_mode;
            a_cfg.beta = beta;
            a_cfg.struct_gamma = struct_gamma;
            a_cfg.w_struct_emit = struct_emit_weight;
            a_cfg.consistency_rounds = consistency_rounds;
            a_cfg.path_alpha = path_alpha;
            a_cfg.max_refine_sweeps = max_refine_sweeps;
            a_cfg.phylo_k = phylo_k;
            a_cfg.max_backbone = max_backbone;
            a_cfg.fs_char = fs_char_mode;
            a_cfg.include_terminal_stop = include_terminal_stop;

            let t_aln = Instant::now();
            let result = align_discovered_genes_v2_with_raw(
                &disc.genes,
                &gcode,
                &a_cfg,
                Some(&raw_slices),
            );
            let alignment_ms = t_aln.elapsed().as_millis() as u64;
            let total_ms = t0.elapsed().as_millis() as u64;

            if let Some(p) = &out_codon {
                write_alignment(
                    p,
                    &result.codon_entries,
                    format,
                    Some(&result.column_confidence),
                )?;
            }
            if let Some(p) = &out_aa {
                write_alignment(
                    p,
                    &result.aa_entries,
                    format,
                    Some(&result.column_confidence),
                )?;
            }
            if out_codon.is_none() && out_aa.is_none() {
                for (id, seq) in &result.codon_entries {
                    println!(">{}", id);
                    for chunk in seq.as_bytes().chunks(80) {
                        println!("{}", std::str::from_utf8(chunk).unwrap());
                    }
                }
            }
            // Primary outputs (MSA, GFF3, report) strictly match cluster 0 so paired files
            // always satisfy 1-to-1 coordinate/sequence verification under `codexa score`.
            if let Some(p) = &out_gff {
                write_gff3(p, &disc.genes)?;
            }
            if let Some(p) = &out_report {
                let rep = DiagnosticReport {
                    num_sequences: disc.genes.len(),
                    mode_detected: disc.mode_detected.clone(),
                    aligned_codons: result.msa.num_cols(),
                    aligned_nucleotides: result.msa.num_cols() * 3,
                    mean_column_confidence: result.mean_column_confidence,
                    column_confidence: result.column_confidence.clone(),
                    runtime_ms: total_ms,
                    discovery_ms,
                    alignment_ms,
                    global_expected_accuracy: result.global_expected_accuracy,
                    scaling_tier: result.scaling_tier.clone(),
                    n_pairs_computed: result.n_pairs_computed,
                    kappa: result.ctmc_params.kappa,
                    omega: result.ctmc_params.omega,
                    f_ns: result.ctmc_params.f_ns,
                    n_clusters: disc.n_clusters,
                    genes: disc.genes.iter().map(GeneSummary::from).collect(),
                };
                write_json_report(p, &rep)?;
            }

            // Under `--multi-gene`, emit aligned sibling files `<stem>.cluster_<k>.<ext>` for
            // every secondary orthologous cluster so MSA, GFF3, and report stay 100% consistent.
            if multi_gene && !disc.extra_gene_clusters.is_empty() {
                let seq_by_id: std::collections::BTreeMap<&str, &[u8]> = records
                    .iter()
                    .map(|r| (r.id.as_str(), r.seq.as_slice()))
                    .collect();
                for (idx, cl_genes) in disc.extra_gene_clusters.iter().enumerate() {
                    if cl_genes.is_empty() {
                        continue;
                    }
                    let cid = idx + 1;
                    let cl_raws: Vec<&[u8]> = cl_genes
                        .iter()
                        .map(|g| seq_by_id.get(g.seq_id.as_str()).copied().unwrap_or(&[]))
                        .collect();
                    let cl_t0 = Instant::now();
                    let cl_res = align_discovered_genes_v2_with_raw(
                        cl_genes,
                        &gcode,
                        &a_cfg,
                        Some(&cl_raws),
                    );
                    let cl_aln_ms = cl_t0.elapsed().as_millis() as u64;
                    if let Some(p) = &out_codon {
                        let cp = cluster_sibling_path(p, cid);
                        write_alignment(
                            &cp,
                            &cl_res.codon_entries,
                            format,
                            Some(&cl_res.column_confidence),
                        )?;
                    }
                    if let Some(p) = &out_aa {
                        let cp = cluster_sibling_path(p, cid);
                        write_alignment(
                            &cp,
                            &cl_res.aa_entries,
                            format,
                            Some(&cl_res.column_confidence),
                        )?;
                    }
                    if let Some(p) = &out_gff {
                        let cp = cluster_sibling_path(p, cid);
                        write_gff3(&cp, cl_genes)?;
                    }
                    if let Some(p) = &out_report {
                        let cp = cluster_sibling_path(p, cid);
                        let cl_rep = DiagnosticReport {
                            num_sequences: cl_genes.len(),
                            mode_detected: disc.mode_detected.clone(),
                            aligned_codons: cl_res.msa.num_cols(),
                            aligned_nucleotides: cl_res.msa.num_cols() * 3,
                            mean_column_confidence: cl_res.mean_column_confidence,
                            column_confidence: cl_res.column_confidence.clone(),
                            runtime_ms: discovery_ms + cl_aln_ms,
                            discovery_ms,
                            alignment_ms: cl_aln_ms,
                            global_expected_accuracy: cl_res.global_expected_accuracy,
                            scaling_tier: cl_res.scaling_tier.clone(),
                            n_pairs_computed: cl_res.n_pairs_computed,
                            kappa: cl_res.ctmc_params.kappa,
                            omega: cl_res.ctmc_params.omega,
                            f_ns: cl_res.ctmc_params.f_ns,
                            n_clusters: disc.n_clusters,
                            genes: cl_genes.iter().map(GeneSummary::from).collect(),
                        };
                        write_json_report(&cp, &cl_rep)?;
                    }
                }
            }

            if !quiet {
                let total_introns: usize = disc.genes.iter().map(|g| g.introns.len()).sum();
                let total_fs: usize = disc.genes.iter().map(|g| g.frameshifts.len()).sum();
                let flipped: usize = disc
                    .genes
                    .iter()
                    .filter(|g| g.strand == Strand::Minus)
                    .count();
                eprintln!(
                    "[CODEXA v0.3.1] seqs={} mode={} tier={} cols={} codons ({} nt) kappa={:.2} omega={:.3} introns={} fs={} revcomp={} conf={:.3} time={}ms (disc={}ms, aln={}ms)",
                    disc.genes.len(),
                    disc.mode_detected,
                    result.scaling_tier,
                    result.msa.num_cols(),
                    result.msa.num_cols() * 3,
                    result.ctmc_params.kappa,
                    result.ctmc_params.omega,
                    total_introns,
                    total_fs,
                    flipped,
                    result.mean_column_confidence,
                    total_ms,
                    discovery_ms,
                    alignment_ms
                );
            }
            Ok(())
        }
        Commands::Discover {
            input,
            out_gff,
            out_aa,
            out_cds,
            mode,
            table,
            min_intron,
            no_splicing,
            no_u12,
            no_frameshifts,
            force_frameshifts,
            no_revcomp,
            multi_gene,
            corridor_width,
            discovery_pass1_only,
            fs_char,
            threads,
            quiet,
        } => {
            configure_threads(threads);
            let fs_char_mode = parse_fs_char(&fs_char)?;
            let t0 = Instant::now();
            let gcode = GeneticCode::from_id(table)?;
            let records = read_fasta(&input)?;
            let d_cfg = DiscoveryConfigV2 {
                mode: mode.into(),
                allow_frameshifts: if force_frameshifts {
                    true
                } else {
                    !no_frameshifts
                },
                force_frameshifts,
                allow_splicing: !no_splicing,
                allow_u12: !no_u12,
                min_intron_len: min_intron,
                force_plus_strand: no_revcomp,
                multi_gene,
                corridor_width,
                max_genes_per_seq: 4,
                pass1_only: discovery_pass1_only,
            };
            let disc = discover_genes_v2(&records, &gcode, &d_cfg);

            // Primary outputs (GFF3, AA, CDS) strictly match cluster 0 with clean plain seq_id headers.
            write_gff3(&out_gff, &disc.genes)?;
            if let Some(p) = &out_aa {
                let entries: Vec<(String, String)> = disc
                    .genes
                    .iter()
                    .map(|g| (g.seq_id.clone(), g.aa_string_with_mode(&gcode, fs_char_mode)))
                    .collect();
                write_fasta_strings(p, &entries, 80)?;
            }
            if let Some(p) = &out_cds {
                let entries: Vec<(String, String)> = disc
                    .genes
                    .iter()
                    .map(|g| (g.seq_id.clone(), g.cds_string_with_mode(fs_char_mode)))
                    .collect();
                write_fasta_strings(p, &entries, 80)?;
            }

            // Under `--multi-gene`, emit consistent sibling files `<stem>.cluster_<k>.<ext>` for
            // every secondary orthologous cluster (`k >= 1`), matching `codexa align --multi-gene`.
            if multi_gene && !disc.extra_gene_clusters.is_empty() {
                for (idx, cl_genes) in disc.extra_gene_clusters.iter().enumerate() {
                    if cl_genes.is_empty() {
                        continue;
                    }
                    let cid = idx + 1;
                    let gff_cp = cluster_sibling_path(&out_gff, cid);
                    write_gff3(&gff_cp, cl_genes)?;
                    if let Some(p) = &out_aa {
                        let cp = cluster_sibling_path(p, cid);
                        let entries: Vec<(String, String)> = cl_genes
                            .iter()
                            .map(|g| {
                                (g.seq_id.clone(), g.aa_string_with_mode(&gcode, fs_char_mode))
                            })
                            .collect();
                        write_fasta_strings(&cp, &entries, 80)?;
                    }
                    if let Some(p) = &out_cds {
                        let cp = cluster_sibling_path(p, cid);
                        let entries: Vec<(String, String)> = cl_genes
                            .iter()
                            .map(|g| (g.seq_id.clone(), g.cds_string_with_mode(fs_char_mode)))
                            .collect();
                        write_fasta_strings(&cp, &entries, 80)?;
                    }
                }
            }
            if !quiet {
                eprintln!(
                    "[CODEXA v0.3.1 discover] seqs={} mode={} clusters={} time={}ms",
                    disc.genes.len(),
                    disc.mode_detected,
                    disc.n_clusters,
                    t0.elapsed().as_millis()
                );
            }
            Ok(())
        }
        Commands::Score {
            raw_input,
            ref_msa,
            ref_gff,
            pred_msa,
            pred_gff,
            stop_policy,
            fs_tol_codons,
            allow_unoriented,
            non_codon,
            out_json,
            reference,
            pred,
            nucleotide,
        } => {
            if let Some(raw_path) = raw_input {
                let ref_msa_path = ref_msa
                    .or(reference)
                    .ok_or_else(|| "v2 score mode requires --ref-msa <PATH>".to_string())?;
                let pred_msa_path = pred_msa
                    .or(pred)
                    .ok_or_else(|| "v2 score mode requires --pred-msa <PATH>".to_string())?;

                let raw_recs = read_fasta(&raw_path)?;
                let raw_pairs: Vec<(String, Vec<u8>)> =
                    raw_recs.into_iter().map(|r| (r.id, r.seq)).collect();
                let ref_aln = read_aligned_fasta(&ref_msa_path)?;
                let pred_aln = read_aligned_fasta(&pred_msa_path)?;

                let ref_gff_vec: Option<Vec<ParsedGffGene>> = match ref_gff {
                    Some(p) => Some(parse_gff3(&p)?.into_values().collect()),
                    None => None,
                };
                let pred_gff_vec: Option<Vec<ParsedGffGene>> = match pred_gff {
                    Some(p) => Some(parse_gff3(&p)?.into_values().collect()),
                    None => None,
                };

                let cfg = ScoreV2Config {
                    stop_policy: stop_policy.into(),
                    fs_tol_codons,
                    allow_unoriented,
                    is_codon_msa: !non_codon,
                };

                match score_v2(
                    &raw_pairs,
                    &ref_aln,
                    ref_gff_vec.as_deref(),
                    &pred_aln,
                    pred_gff_vec.as_deref(),
                    &cfg,
                ) {
                    Ok(report) => {
                        let json_str = serde_json::to_string_pretty(&report)
                            .map_err(|e| format!("JSON serialization error: {}", e))?;
                        if let Some(out_p) = &out_json {
                            let file = File::create(out_p).map_err(|e| {
                                format!("Failed to create '{}': {}", out_p.display(), e)
                            })?;
                            let writer = BufWriter::new(file);
                            serde_json::to_writer_pretty(writer, &report)
                                .map_err(|e| format!("Failed writing JSON: {}", e))?;
                        }
                        println!("{}", json_str);
                        Ok(())
                    }
                    Err(ScoreV2Error::Tamper(msg)) => Err(CliError::Tamper(msg)),
                    Err(ScoreV2Error::InvalidInput(msg)) => Err(CliError::General(msg)),
                }
            } else {
                // Legacy 2-file mode
                let ref_path = reference
                    .or(ref_msa)
                    .ok_or_else(|| "score requires --raw-input (v2) or --reference <PATH> (legacy)".to_string())?;
                let pred_path = pred
                    .or(pred_msa)
                    .ok_or_else(|| "score requires --pred-msa (v2) or --pred <PATH> (legacy)".to_string())?;
                let r = read_aligned_fasta(&ref_path)?;
                let p = read_aligned_fasta(&pred_path)?;
                let m = score_alignment(&r, &p, nucleotide)?;
                let json_str = serde_json::to_string_pretty(&m)
                    .map_err(|e| format!("JSON serialization error: {}", e))?;
                if let Some(out_p) = &out_json {
                    let file = File::create(out_p)
                        .map_err(|e| format!("Failed to create '{}': {}", out_p.display(), e))?;
                    serde_json::to_writer_pretty(BufWriter::new(file), &m)
                        .map_err(|e| e.to_string())?;
                }
                println!("{}", json_str);
                Ok(())
            }
        }
    }
}
