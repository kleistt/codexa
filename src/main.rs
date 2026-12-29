use clap::{Parser, Subcommand, ValueEnum};
use codexa::align::{align_discovered_genes, AlignConfig};
use codexa::discovery::{discover_genes, DiscoveryConfig, DiscoveryMode};
use codexa::genetic_code::GeneticCode;
use codexa::io::{
    read_aligned_fasta, read_fasta, write_clustal, write_fasta_strings, write_gff3,
    write_json_report, write_phylip, write_stockholm, DiagnosticReport, GeneSummary,
};
use codexa::metrics::score_alignment;
use codexa::models::codon_ctmc::DualEvolutionModel;
use std::path::PathBuf;
use std::time::Instant;

#[derive(Parser)]
#[command(
    name = "codexa",
    version = "0.1.0",
    about = "CODEXA: Comparative Discovery of Exons & Dual-Alphabet Structural Consistency Alignment"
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

        /// Output JSON diagnostic report (per-column posterior reliability, discovered gene stats, timings)
        #[arg(long)]
        out_report: Option<PathBuf>,

        /// Discovery regime
        #[arg(long, value_enum, default_value_t = ModeArg::Auto)]
        mode: ModeArg,

        /// NCBI genetic code table (1=Standard, 2=VertMito, 4=MoldMito, 5=InvertMito, 11=Bacterial)
        #[arg(short = 't', long, default_value_t = 1)]
        table: u32,

        /// Output alignment format
        #[arg(long, value_enum, default_value_t = FormatArg::Fasta)]
        format: FormatArg,

        /// Disable intron splicing transitions
        #[arg(long)]
        no_splicing: bool,

        /// Disable frameshift rescue transitions
        #[arg(long)]
        no_frameshifts: bool,

        /// Force input sequences to remain on the + strand
        #[arg(long)]
        no_revcomp: bool,

        /// Minimum intron length (bp)
        #[arg(long, default_value_t = 30)]
        min_intron: usize,

        /// Number of worker threads (0 = all available)
        #[arg(short = 'j', long, default_value_t = 0)]
        threads: usize,

        /// Pair-HMM inverse temperature beta
        #[arg(long, default_value_t = 0.92)]
        beta: f64,

        /// Pair-HMM base short gap-open probability
        #[arg(long, default_value_t = 0.022)]
        delta_short: f64,

        /// Pair-HMM short gap extension probability
        #[arg(long, default_value_t = 0.56)]
        eps_short: f64,

        /// Pair-HMM base long gap-open probability
        #[arg(long, default_value_t = 0.0045)]
        delta_long: f64,

        /// Pair-HMM long gap extension probability
        #[arg(long, default_value_t = 0.89)]
        eps_long: f64,

        /// Weight of orthogonal synonymous codon-ancestry delta
        #[arg(long, default_value_t = 0.34)]
        codon_weight: f32,

        /// Weight of 4-channel structural context similarity
        #[arg(long, default_value_t = 0.42)]
        struct_weight: f32,

        /// Balanced-MEA over-alignment resistance threshold tau
        #[arg(long, default_value_t = 0.24)]
        mea_tau: f32,

        /// Consistency transformation rounds
        #[arg(long, default_value_t = 2)]
        consistency_rounds: usize,

        /// Path-intermediacy attenuation alpha for DW-PCT
        #[arg(long, default_value_t = 0.90)]
        path_alpha: f64,

        /// Maximum iterative refinement rounds
        #[arg(long, default_value_t = 64)]
        max_refine: usize,

        /// Quiet mode (suppress stderr progress summary)
        #[arg(short, long)]
        quiet: bool,
    },

    /// Discover protein-coding regions, exons, split-codon introns, and frameshifts without MSA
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
        #[arg(long, default_value_t = 30)]
        min_intron: usize,
        #[arg(long)]
        no_splicing: bool,
        #[arg(long)]
        no_frameshifts: bool,
        #[arg(long)]
        no_revcomp: bool,
    },

    /// Evaluate a predicted alignment against a ground-truth reference alignment (SP-F1, TC, frame integrity)
    Score {
        #[arg(long)]
        reference: PathBuf,
        #[arg(long)]
        pred: PathBuf,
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

fn main() {
    let cli = Cli::parse();
    if let Err(err) = run(cli) {
        eprintln!("codexa error: {}", err);
        std::process::exit(1);
    }
}

fn run(cli: Cli) -> Result<(), String> {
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
            no_splicing,
            no_frameshifts,
            no_revcomp,
            min_intron,
            threads,
            beta,
            delta_short,
            eps_short,
            delta_long,
            eps_long,
            codon_weight,
            struct_weight,
            mea_tau,
            consistency_rounds,
            path_alpha,
            max_refine,
            quiet,
        } => {
            if threads > 0 {
                let _ = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build_global();
            }
            let t0 = Instant::now();
            let gcode = GeneticCode::from_id(table)?;
            let records = read_fasta(&input)?;
            let model = DualEvolutionModel::new(&gcode);

            let d_cfg = DiscoveryConfig {
                mode: mode.into(),
                allow_frameshifts: !no_frameshifts,
                allow_splicing: !no_splicing,
                min_intron_len: min_intron,
                force_plus_strand: no_revcomp,
            };
            let t_disc = Instant::now();
            let disc = discover_genes(&records, &gcode, &model, &d_cfg);
            let discovery_ms = t_disc.elapsed().as_millis() as u64;

            let mut a_cfg = AlignConfig::default();
            a_cfg.pair_hmm.beta = beta;
            a_cfg.pair_hmm.delta_short = delta_short;
            a_cfg.pair_hmm.eps_short = eps_short;
            a_cfg.pair_hmm.delta_long = delta_long;
            a_cfg.pair_hmm.eps_long = eps_long;
            a_cfg.pair_hmm.codon_weight = codon_weight;
            a_cfg.pair_hmm.struct_weight = struct_weight;
            a_cfg.mea_tau = mea_tau;
            a_cfg.consistency_rounds = consistency_rounds;
            a_cfg.path_alpha = path_alpha;
            a_cfg.max_refine_iters = max_refine;

            let t_aln = Instant::now();
            let result = align_discovered_genes(&disc.genes, &model, &a_cfg);
            let alignment_ms = t_aln.elapsed().as_millis() as u64;
            let total_ms = t0.elapsed().as_millis() as u64;

            if let Some(p) = &out_codon {
                write_alignment(p, &result.codon_entries, format, Some(&result.column_confidence))?;
            }
            if let Some(p) = &out_aa {
                write_alignment(p, &result.aa_entries, format, Some(&result.column_confidence))?;
            }
            if out_codon.is_none() && out_aa.is_none() {
                for (id, seq) in &result.codon_entries {
                    println!(">{}", id);
                    for chunk in seq.as_bytes().chunks(80) {
                        println!("{}", std::str::from_utf8(chunk).unwrap());
                    }
                }
            }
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
                    genes: disc.genes.iter().map(GeneSummary::from).collect(),
                };
                write_json_report(p, &rep)?;
            }

            if !quiet {
                let total_introns: usize = disc.genes.iter().map(|g| g.introns.len()).sum();
                let total_fs: usize = disc.genes.iter().map(|g| g.frameshifts.len()).sum();
                let flipped: usize = disc
                    .genes
                    .iter()
                    .filter(|g| g.strand == codexa::genetic_code::Strand::Minus)
                    .count();
                eprintln!(
                    "[CODEXA] seqs={} mode={} cols={} codons ({} nt) introns={} frameshifts={} revcomp={} conf={:.3} time={}ms (disc={}ms, aln={}ms)",
                    disc.genes.len(),
                    disc.mode_detected,
                    result.msa.num_cols(),
                    result.msa.num_cols() * 3,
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
            no_frameshifts,
            no_revcomp,
        } => {
            let gcode = GeneticCode::from_id(table)?;
            let records = read_fasta(&input)?;
            let model = DualEvolutionModel::new(&gcode);
            let d_cfg = DiscoveryConfig {
                mode: mode.into(),
                allow_frameshifts: !no_frameshifts,
                allow_splicing: !no_splicing,
                min_intron_len: min_intron,
                force_plus_strand: no_revcomp,
            };
            let disc = discover_genes(&records, &gcode, &model, &d_cfg);
            write_gff3(&out_gff, &disc.genes)?;
            if let Some(p) = &out_aa {
                let entries: Vec<(String, String)> = disc
                    .genes
                    .iter()
                    .map(|g| (g.seq_id.clone(), g.aa_string()))
                    .collect();
                write_fasta_strings(p, &entries, 80)?;
            }
            if let Some(p) = &out_cds {
                let entries: Vec<(String, String)> = disc
                    .genes
                    .iter()
                    .map(|g| (g.seq_id.clone(), g.cds_string()))
                    .collect();
                write_fasta_strings(p, &entries, 80)?;
            }
            Ok(())
        }
        Commands::Score {
            reference,
            pred,
            nucleotide,
        } => {
            let r = read_aligned_fasta(&reference)?;
            let p = read_aligned_fasta(&pred)?;
            let m = score_alignment(&r, &p, nucleotide)?;
            println!("{}", serde_json::to_string_pretty(&m).unwrap());
            Ok(())
        }
    }
}
