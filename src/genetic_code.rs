use serde::{Deserialize, Serialize};

/// Canonical amino acid alphabet order matching LG / BLOSUM / PAM matrices.
pub const AA_CHARS: [u8; 22] = *b"ARNDCQEGHILKMFPSTWYV*X";
pub const AA_STOP: u8 = 20;
pub const AA_UNKNOWN: u8 = 21;
pub const NUM_AA: usize = 20;

/// Murphy-10 reduced amino acid alphabet mapping indexed by canonical AA (0..20).
/// 0:{L,V,I,M}, 1:{C}, 2:{A}, 3:{G}, 4:{S,T}, 5:{P}, 6:{F,Y,W}, 7:{E,D,N,Q}, 8:{K,R}, 9:{H}
pub const MURPHY10: [u8; 20] = [
    2, // A
    8, // R
    7, // N
    7, // D
    1, // C
    7, // Q
    7, // E
    3, // G
    9, // H
    0, // I
    0, // L
    8, // K
    0, // M
    6, // F
    5, // P
    4, // S
    4, // T
    6, // W
    6, // Y
    0, // V
];

#[inline]
pub fn base_to_idx(b: u8) -> Option<u8> {
    match b.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' | b'U' => Some(3),
        _ => None,
    }
}

#[inline]
pub fn idx_to_base(i: u8) -> u8 {
    match i & 3 {
        0 => b'A',
        1 => b'C',
        2 => b'G',
        _ => b'T',
    }
}

/// Bitmask of possible bases in {A=1, C=2, G=4, T=8} for IUPAC nucleotide codes.
#[inline]
pub fn iupac_mask(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => 0b0001,
        b'C' => 0b0010,
        b'G' => 0b0100,
        b'T' | b'U' => 0b1000,
        b'R' => 0b0101, // A, G
        b'Y' => 0b1010, // C, T
        b'S' => 0b0110, // G, C
        b'W' => 0b1001, // A, T
        b'K' => 0b1100, // G, T
        b'M' => 0b0011, // A, C
        b'B' => 0b1110, // C, G, T
        b'D' => 0b1101, // A, G, T
        b'H' => 0b1011, // A, C, T
        b'V' => 0b0111, // A, C, G
        b'N' | b'?' | b'-' => 0b1111,
        _ => 0b1111,
    }
}

#[inline]
pub fn complement_base(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'a' => b't',
        b'C' => b'G',
        b'c' => b'g',
        b'G' => b'C',
        b'g' => b'c',
        b'T' | b'U' => b'A',
        b't' | b'u' => b'a',
        b'R' => b'Y',
        b'r' => b'y',
        b'Y' => b'R',
        b'y' => b'r',
        b'S' => b'S',
        b's' => b's',
        b'W' => b'W',
        b'w' => b'w',
        b'K' => b'M',
        b'k' => b'm',
        b'M' => b'K',
        b'm' => b'k',
        b'B' => b'V',
        b'b' => b'v',
        b'V' => b'B',
        b'v' => b'b',
        b'D' => b'H',
        b'd' => b'h',
        b'H' => b'D',
        b'h' => b'd',
        b'N' => b'N',
        b'n' => b'n',
        other => other,
    }
}

pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        out.push(complement_base(b).to_ascii_uppercase());
    }
    out
}

#[inline]
pub fn aa_to_char(aa: u8) -> u8 {
    if (aa as usize) < AA_CHARS.len() {
        AA_CHARS[aa as usize]
    } else {
        b'X'
    }
}

#[inline]
pub fn char_to_aa(c: u8) -> u8 {
    match c.to_ascii_uppercase() {
        b'A' => 0,
        b'R' => 1,
        b'N' => 2,
        b'D' => 3,
        b'C' => 4,
        b'Q' => 5,
        b'E' => 6,
        b'G' => 7,
        b'H' => 8,
        b'I' => 9,
        b'L' => 10,
        b'K' => 11,
        b'M' => 12,
        b'F' => 13,
        b'P' => 14,
        b'S' => 15,
        b'T' => 16,
        b'W' => 17,
        b'Y' => 18,
        b'V' => 19,
        b'*' => AA_STOP,
        _ => AA_UNKNOWN,
    }
}

#[inline]
pub fn codon64_index(b0: u8, b1: u8, b2: u8) -> Option<u8> {
    let i0 = base_to_idx(b0)?;
    let i1 = base_to_idx(b1)?;
    let i2 = base_to_idx(b2)?;
    Some((i0 << 4) | (i1 << 2) | i2)
}

#[inline]
pub fn codon64_bases(c64: u8) -> [u8; 3] {
    [
        idx_to_base((c64 >> 4) & 3),
        idx_to_base((c64 >> 2) & 3),
        idx_to_base(c64 & 3),
    ]
}

#[inline]
pub fn murphy10(aa: u8) -> u8 {
    if aa < 20 {
        MURPHY10[aa as usize]
    } else {
        10
    }
}

/// Complete NCBI genetic code representation with fast 64-entry and sense-codon lookup tables.
#[derive(Clone, Debug)]
pub struct GeneticCode {
    pub id: u32,
    pub name: &'static str,
    pub codon64_to_aa: [u8; 64],
    pub codon64_to_sense: [i8; 64],
    pub sense_to_codon64: Vec<u8>,
    pub sense_to_aa: Vec<u8>,
    pub aa_to_senses: [Vec<u8>; 20],
    pub start_codons: [bool; 64],
    pub n_sense: usize,
}

impl GeneticCode {
    /// Constructs a genetic code from NCBI 64-character strings indexed in T=0,C=1,A=2,G=3 order
    /// (converted internally to A=0,C=1,G=2,T=3 indexing).
    fn from_ncbi_strings(id: u32, name: &'static str, aas_tcag: &str, starts_tcag: &str) -> Self {
        let aa_bytes = aas_tcag.as_bytes();
        let st_bytes = starts_tcag.as_bytes();
        assert_eq!(aa_bytes.len(), 64);
        assert_eq!(st_bytes.len(), 64);

        // Standard NCBI order: Base1/2/3 in "TCAG"
        let order = [b'T', b'C', b'A', b'G'];
        let mut codon64_to_aa = [AA_UNKNOWN; 64];
        let mut start_codons = [false; 64];

        for i in 0..4 {
            for j in 0..4 {
                for k in 0..4 {
                    let ncbi_idx = i * 16 + j * 4 + k;
                    let c64 = codon64_index(order[i], order[j], order[k]).unwrap() as usize;
                    codon64_to_aa[c64] = char_to_aa(aa_bytes[ncbi_idx]);
                    start_codons[c64] = st_bytes[ncbi_idx] == b'M';
                }
            }
        }

        let mut codon64_to_sense = [-1i8; 64];
        let mut sense_to_codon64 = Vec::with_capacity(64);
        let mut sense_to_aa = Vec::with_capacity(64);
        let mut aa_to_senses: [Vec<u8>; 20] = std::array::from_fn(|_| Vec::new());

        for c64 in 0..64u8 {
            let aa = codon64_to_aa[c64 as usize];
            if aa < 20 {
                let s = sense_to_codon64.len() as i8;
                codon64_to_sense[c64 as usize] = s;
                sense_to_codon64.push(c64);
                sense_to_aa.push(aa);
                aa_to_senses[aa as usize].push(s as u8);
            }
        }

        let n_sense = sense_to_codon64.len();
        Self {
            id,
            name,
            codon64_to_aa,
            codon64_to_sense,
            sense_to_codon64,
            sense_to_aa,
            aa_to_senses,
            start_codons,
            n_sense,
        }
    }

    pub fn from_id(id: u32) -> Result<Self, String> {
        // NCBI Base1: TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        //      Base2: TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        //      Base3: TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        match id {
            1 => Ok(Self::from_ncbi_strings(
                1,
                "Standard",
                "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
                "---M------**--*----M---------------M----------------------------",
            )),
            2 => Ok(Self::from_ncbi_strings(
                2,
                "Vertebrate Mitochondrial",
                "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
                "----------**--------------------MMMM----------**---M------------",
            )),
            4 => Ok(Self::from_ncbi_strings(
                4,
                "Mold, Protozoan, and Coelenterate Mitochondrial",
                "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
                "--MM------**-------M------------MMMM---------------M------------",
            )),
            5 => Ok(Self::from_ncbi_strings(
                5,
                "Invertebrate Mitochondrial",
                "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
                "---M------**--------------------MMMM---------------M------------",
            )),
            6 => Ok(Self::from_ncbi_strings(
                6,
                "Ciliate, Dasycladacean and Hexamita Nuclear",
                "FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
                "--------------*--------------------M----------------------------",
            )),
            9 => Ok(Self::from_ncbi_strings(
                9,
                "Echinoderm and Flatworm Mitochondrial",
                "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
                "----------**-----------------------M---------------M------------",
            )),
            11 => Ok(Self::from_ncbi_strings(
                11,
                "Bacterial, Archaeal and Plant Plastid",
                "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
                "---M------**--*----M------------MMMM---------------M------------",
            )),
            12 => Ok(Self::from_ncbi_strings(
                12,
                "Alternative Yeast Nuclear",
                "FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
                "----------**--*----M---------------M----------------------------",
            )),
            _ => Err(format!(
                "Unsupported NCBI genetic code table {} (supported: 1, 2, 4, 5, 6, 9, 11, 12)",
                id
            )),
        }
    }

    #[inline]
    pub fn is_stop_64(&self, c64: u8) -> bool {
        self.codon64_to_aa[c64 as usize] == AA_STOP
    }

    #[inline]
    pub fn is_stop_bases(&self, b0: u8, b1: u8, b2: u8) -> bool {
        match codon64_index(b0, b1, b2) {
            Some(c64) => self.is_stop_64(c64),
            None => false,
        }
    }

    #[inline]
    pub fn is_start_bases(&self, b0: u8, b1: u8, b2: u8) -> bool {
        match codon64_index(b0, b1, b2) {
            Some(c64) => self.start_codons[c64 as usize],
            None => false,
        }
    }

    #[inline]
    pub fn is_canonical_atg(b0: u8, b1: u8, b2: u8) -> bool {
        matches!(
            (
                b0.to_ascii_uppercase(),
                b1.to_ascii_uppercase(),
                b2.to_ascii_uppercase()
            ),
            (b'A', b'T' | b'U', b'G')
        )
    }

    /// Translate a codon including full degenerate IUPAC ambiguity resolution.
    /// E.g., CTN -> L, GCN -> A, AAY -> N, AAR -> K under the Standard table.
    #[inline]
    pub fn translate_codon(&self, b0: u8, b1: u8, b2: u8) -> u8 {
        if let Some(c64) = codon64_index(b0, b1, b2) {
            return self.codon64_to_aa[c64 as usize];
        }
        let m0 = iupac_mask(b0);
        let m1 = iupac_mask(b1);
        let m2 = iupac_mask(b2);
        let mut resolved: Option<u8> = None;
        for i0 in 0..4u8 {
            if (m0 & (1 << i0)) == 0 {
                continue;
            }
            for i1 in 0..4u8 {
                if (m1 & (1 << i1)) == 0 {
                    continue;
                }
                for i2 in 0..4u8 {
                    if (m2 & (1 << i2)) == 0 {
                        continue;
                    }
                    let c64 = (i0 << 4) | (i1 << 2) | i2;
                    let aa = self.codon64_to_aa[c64 as usize];
                    match resolved {
                        None => resolved = Some(aa),
                        Some(prev) if prev == aa => {}
                        Some(_) => return AA_UNKNOWN,
                    }
                }
            }
        }
        resolved.unwrap_or(AA_UNKNOWN)
    }

    /// Resolve a triplet to a sense codon index (0..n_sense) if unambiguous and non-stop.
    #[inline]
    pub fn translate_sense_idx(&self, b0: u8, b1: u8, b2: u8) -> Option<u8> {
        let c64 = codon64_index(b0, b1, b2)?;
        let s = self.codon64_to_sense[c64 as usize];
        if s >= 0 {
            Some(s as u8)
        } else {
            None
        }
    }

    /// Translate a slice of nucleotides in frame starting at offset 0 (floor(len/3) codons).
    pub fn translate_seq(&self, seq: &[u8]) -> Vec<u8> {
        let n = seq.len() / 3;
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            out.push(self.translate_codon(seq[3 * i], seq[3 * i + 1], seq[3 * i + 2]));
        }
        out
    }

    /// True if all sense codons encoding `aa` are identical when mutated at 3rd position
    /// (4-fold degenerate box, useful for wobble conservation scoring).
    pub fn is_fourfold_degenerate(&self, b0: u8, b1: u8) -> bool {
        let (Some(i0), Some(i1)) = (base_to_idx(b0), base_to_idx(b1)) else {
            return false;
        };
        let first = self.codon64_to_aa[((i0 << 4) | (i1 << 2)) as usize];
        if first >= 20 {
            return false;
        }
        for i2 in 1..4u8 {
            if self.codon64_to_aa[((i0 << 4) | (i1 << 2) | i2) as usize] != first {
                return false;
            }
        }
        true
    }

    /// Genetic-code-adaptive default splicing flag (disabled on animal mtDNA and prokaryotes).
    pub fn default_splicing_enabled(&self) -> bool {
        !matches!(self.id, 2 | 5 | 9 | 11)
    }

    /// Genetic-code-adaptive default minimum intron length (bp).
    /// Table 6 Ciliates have 15-25 bp introns; Table 4 fungal mtDNA introns are >= 100 bp.
    pub fn default_min_intron(&self) -> usize {
        match self.id {
            6 => 15,
            4 => 100,
            _ => 30,
        }
    }

    /// Genetic-code-adaptive optimal intron length where short-intron ramp finishes (bp).
    pub fn default_opt_intron(&self) -> usize {
        match self.id {
            6 => 24,
            4 => 250,
            _ => 65,
        }
    }

    /// Translates a slice of CodonSpan tokens to an amino-acid string, honoring `is_start_codon`
    /// (`GTG`/`TTG` -> 'M' in Table 11) and `fs_char` rendering for partial frameshift codons.
    pub fn translate_cds_tokens(&self, tokens: &[CodonSpan], fs_char: FsChar) -> String {
        let mut out = String::with_capacity(tokens.len());
        for tok in tokens {
            out.push(tok.render_aa_char(self, fs_char));
        }
        out
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Strand {
    Plus,
    Minus,
}

impl Strand {
    pub fn as_char(self) -> char {
        match self {
            Strand::Plus => '+',
            Strand::Minus => '-',
        }
    }

    pub fn flipped(self) -> Self {
        match self {
            Strand::Plus => Strand::Minus,
            Strand::Minus => Strand::Plus,
        }
    }
}

/// Spliceosome class and canonical dinucleotide pair.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum SpliceClass {
    U2GtAg,
    U2GcAg,
    U12AtAc,
    U12GtAg,
}

impl Default for SpliceClass {
    fn default() -> Self {
        SpliceClass::U2GtAg
    }
}

impl SpliceClass {
    pub fn as_str(self) -> &'static str {
        match self {
            SpliceClass::U2GtAg => "U2GtAg",
            SpliceClass::U2GcAg => "U2GcAg",
            SpliceClass::U12AtAc => "U12AtAc",
            SpliceClass::U12GtAg => "U12GtAg",
        }
    }
}

/// Complete 4-event frameshift algebra (+1, +2, -1, -2).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum FrameshiftKind {
    Ins1,
    Ins2,
    Del1,
    Del2,
}

impl FrameshiftKind {
    pub fn from_shift(shift: i8) -> Self {
        match shift {
            1 => FrameshiftKind::Ins1,
            2 => FrameshiftKind::Ins2,
            -2 => FrameshiftKind::Del2,
            _ => FrameshiftKind::Del1,
        }
    }

    pub fn shift(self) -> i8 {
        match self {
            FrameshiftKind::Ins1 => 1,
            FrameshiftKind::Ins2 => 2,
            FrameshiftKind::Del1 => -1,
            FrameshiftKind::Del2 => -2,
        }
    }

    pub fn real_nt(self) -> u8 {
        match self {
            FrameshiftKind::Ins1 | FrameshiftKind::Ins2 => 0,
            FrameshiftKind::Del1 => 2,
            FrameshiftKind::Del2 => 1,
        }
    }

    pub fn missing_nt(self) -> u8 {
        match self {
            FrameshiftKind::Ins1 | FrameshiftKind::Ins2 => 0,
            FrameshiftKind::Del1 => 1,
            FrameshiftKind::Del2 => 2,
        }
    }
}

/// Rendering character for deleted slots of -1/-2 partial codons in MSA outputs.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum FsChar {
    /// Standard IUPAC unknown 'N' (100% IQ-TREE / PAML / HyPhy compatible; default).
    IupacN,
    /// MACSE-compatible explicit frameshift pad '!'.
    MacseBang,
}

impl Default for FsChar {
    fn default() -> Self {
        FsChar::IupacN
    }
}

impl FsChar {
    pub fn pad_byte(self) -> u8 {
        match self {
            FsChar::IupacN => b'N',
            FsChar::MacseBang => b'!',
        }
    }
}

/// Boundary classification for 5' and 3' gene termini.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum BoundaryKind {
    Complete,
    ContigEdge,
    InternalHardBrk,
    InternalSoft,
}

impl Default for BoundaryKind {
    fn default() -> Self {
        BoundaryKind::Complete
    }
}

/// Pure probabilistic observation view consumed by `src/models/` CTMC likelihoods.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum CodonObs {
    /// Unambiguous sense codon index `0..n_sense` (O(1) fast path).
    Exact(u8),
    /// Degenerate 3-nt IUPAC codon bases (ASCII uppercase).
    Iupac([u8; 3]),
    /// -1 deletion frameshift: 2 observed real bases + optional resolved missing slot (0, 1, or 2).
    PartialDel1 {
        bases: [u8; 2],
        missing_slot: Option<u8>,
    },
    /// -2 deletion frameshift: 1 observed real base + optional resolved surviving slot (0, 1, or 2).
    PartialDel2 {
        base: u8,
        surviving_slot: Option<u8>,
    },
    /// Fully unknown (`NNN`) or internal premature stop (`*`) — exact neutral 0.0 log-odds.
    Unknown,
}

/// Exact non-fabricating coordinate projection record for a single translated codon.
/// Invariants:
///  - For slots where `(real_mask & (1 << s)) != 0`, `bases[s]` equals the verbatim genomic base
///    at `oriented_positions[s]`.
///  - For missing slots (`real_mask & (1 << s) == 0`), `bases[s]` is `b'N'` (never fabricated A/C/G/T).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CodonSpan {
    pub bases: [u8; 3],
    pub aa: u8,
    /// Sense codon index (0..n_sense) or None if ambiguous/partial/stop.
    pub sense_idx: Option<u8>,
    /// 0-based nucleotide positions on the oriented (sense) sequence (valid only where real_mask bit is 1).
    pub oriented_positions: [usize; 3],
    /// 3-bit mask of real genomic bases: 0b111 intact, 2 bits set for PartialDel1, 1 bit set for PartialDel2.
    pub real_mask: u8,
    /// True if the deleted/surviving slot of a partial codon is uncertain (triggers uniform 1/3 marginalization).
    pub ambiguous_slot: bool,
    /// True iff this is codon 0 of a complete gene (allows Table-11 GTG/TTG -> 'M' display while keeping exact CTMC codon).
    pub is_start_codon: bool,
    /// Index of the exon containing the majority/last base of this codon.
    pub exon_index: u16,
    /// True if an intron splits this codon across phase 1 or phase 2.
    pub split_by_intron: bool,
    /// Frameshift adjustment occurring immediately before/at this codon (+1, +2, -1, -2 nt).
    pub frameshift_before: i8,
}

impl CodonSpan {
    /// Constructs a complete 3-nt codon span.
    #[allow(clippy::too_many_arguments)]
    pub fn complete(
        bases: [u8; 3],
        positions: [usize; 3],
        gcode: &GeneticCode,
        exon_index: u16,
        split_by_intron: bool,
        frameshift_before: i8,
        is_start_codon: bool,
    ) -> Self {
        Self {
            bases,
            aa: gcode.translate_codon(bases[0], bases[1], bases[2]),
            sense_idx: gcode.translate_sense_idx(bases[0], bases[1], bases[2]),
            oriented_positions: positions,
            real_mask: 0b111,
            ambiguous_slot: false,
            is_start_codon,
            exon_index,
            split_by_intron,
            frameshift_before,
        }
    }

    /// Constructs a non-fabricating `-1` deletion partial codon (2 real contiguous bases + 1 missing slot).
    pub fn partial_del1(
        real_bases: [u8; 2],
        real_positions: [usize; 2],
        missing_slot: Option<u8>,
        gcode: &GeneticCode,
        exon_index: u16,
    ) -> Self {
        let slot = missing_slot.unwrap_or(2).min(2);
        let (bases, positions, real_mask) = match slot {
            0 => (
                [b'N', real_bases[0], real_bases[1]],
                [real_positions[0], real_positions[0], real_positions[1]],
                0b110,
            ),
            1 => (
                [real_bases[0], b'N', real_bases[1]],
                [real_positions[0], real_positions[0], real_positions[1]],
                0b101,
            ),
            _ => (
                [real_bases[0], real_bases[1], b'N'],
                [real_positions[0], real_positions[1], real_positions[1]],
                0b011,
            ),
        };
        let aa = if missing_slot.is_some() {
            let t = gcode.translate_codon(bases[0], bases[1], bases[2]);
            if t < 20 { t } else { AA_UNKNOWN }
        } else {
            AA_UNKNOWN
        };
        Self {
            bases,
            aa,
            sense_idx: None,
            oriented_positions: positions,
            real_mask,
            ambiguous_slot: missing_slot.is_none(),
            is_start_codon: false,
            exon_index,
            split_by_intron: false,
            frameshift_before: -1,
        }
    }

    /// Constructs a non-fabricating `-2` deletion partial codon (1 real base + 2 missing slots).
    pub fn partial_del2(
        real_base: u8,
        real_pos: usize,
        surviving_slot: Option<u8>,
        exon_index: u16,
    ) -> Self {
        let slot = surviving_slot.unwrap_or(0).min(2);
        let mut bases = [b'N'; 3];
        bases[slot as usize] = real_base;
        let real_mask = 1u8 << slot;
        Self {
            bases,
            aa: AA_UNKNOWN,
            sense_idx: None,
            oriented_positions: [real_pos, real_pos, real_pos],
            real_mask,
            ambiguous_slot: surviving_slot.is_none(),
            is_start_codon: false,
            exon_index,
            split_by_intron: false,
            frameshift_before: -2,
        }
    }

    #[inline]
    pub fn pad_mask(&self) -> u8 {
        (!self.real_mask) & 0b111
    }

    #[inline]
    pub fn is_partial(&self) -> bool {
        self.real_mask != 0b111
    }

    /// Converts this CodonSpan into the exact probabilistic `CodonObs` for CTMC & Felsenstein scoring.
    /// Keeps exact sense codon for alt starts (`GTG`/`TTG`) and maps premature stops `*` to `Unknown`.
    pub fn to_codon_obs(&self, gcode: &GeneticCode) -> CodonObs {
        let n_real = (self.real_mask & 0b111).count_ones();
        match n_real {
            3 => {
                if let Some(s) = self.sense_idx {
                    CodonObs::Exact(s)
                } else if self.aa == AA_STOP {
                    CodonObs::Unknown
                } else if self.bases == [b'N', b'N', b'N'] {
                    CodonObs::Unknown
                } else {
                    // Check if at least one sense codon is compatible
                    let m0 = iupac_mask(self.bases[0]);
                    let m1 = iupac_mask(self.bases[1]);
                    let m2 = iupac_mask(self.bases[2]);
                    let mut any_sense = false;
                    for i0 in 0..4u8 {
                        if (m0 & (1 << i0)) == 0 { continue; }
                        for i1 in 0..4u8 {
                            if (m1 & (1 << i1)) == 0 { continue; }
                            for i2 in 0..4u8 {
                                if (m2 & (1 << i2)) == 0 { continue; }
                                let c64 = (i0 << 4) | (i1 << 2) | i2;
                                if gcode.codon64_to_sense[c64 as usize] >= 0 {
                                    any_sense = true;
                                    break;
                                }
                            }
                            if any_sense { break; }
                        }
                        if any_sense { break; }
                    }
                    if any_sense {
                        CodonObs::Iupac(self.bases)
                    } else {
                        CodonObs::Unknown
                    }
                }
            }
            2 => {
                let mut obs = [b'N'; 2];
                let mut k = 0usize;
                let mut missing = 2u8;
                for s in 0..3u8 {
                    if (self.real_mask & (1 << s)) != 0 {
                        obs[k] = self.bases[s as usize];
                        k += 1;
                    } else {
                        missing = s;
                    }
                }
                CodonObs::PartialDel1 {
                    bases: obs,
                    missing_slot: if self.ambiguous_slot { None } else { Some(missing) },
                }
            }
            1 => {
                let mut surv = 0u8;
                let mut b = b'N';
                for s in 0..3u8 {
                    if (self.real_mask & (1 << s)) != 0 {
                        surv = s;
                        b = self.bases[s as usize];
                        break;
                    }
                }
                CodonObs::PartialDel2 {
                    base: b,
                    surviving_slot: if self.ambiguous_slot { None } else { Some(surv) },
                }
            }
            _ => CodonObs::Unknown,
        }
    }

    /// Renders 3 nucleotide characters for `--out-codon`, replacing missing pad slots with `fs_char`.
    pub fn render_codon(&self, fs_char: FsChar) -> [u8; 3] {
        let pad = fs_char.pad_byte();
        let mut out = self.bases;
        for s in 0..3u8 {
            if (self.real_mask & (1 << s)) == 0 {
                out[s as usize] = pad;
            }
        }
        out
    }

    /// Renders the single protein character for `--out-aa` under Patch U1 contract.
    pub fn render_aa_char(&self, gcode: &GeneticCode, fs_char: FsChar) -> char {
        if self.is_partial() {
            if fs_char == FsChar::MacseBang {
                return '!';
            }
            if !self.ambiguous_slot {
                let t = gcode.translate_codon(self.bases[0], self.bases[1], self.bases[2]);
                if t < 20 {
                    return aa_to_char(t) as char;
                }
            }
            return 'X';
        }
        if self.is_start_codon {
            return 'M';
        }
        aa_to_char(self.aa) as char
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ExonInterval {
    /// 0-based half-open [start, end) on the oriented (sense) sequence.
    pub start: usize,
    pub end: usize,
    /// GFF3 phase (0, 1, or 2): bases needed to reach the first complete codon.
    pub phase: u8,
    /// Mean homology potential over this exon.
    pub mean_homology: f32,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct IntronSpan {
    /// 0-based half-open [start, end) on the oriented (sense) sequence.
    pub start: usize,
    pub end: usize,
    /// Phase of the intron: 0 (between codons), 1 (after 1st base), 2 (after 2nd base).
    pub phase: u8,
    pub splice_class: SpliceClass,
    pub donor: String,
    pub acceptor: String,
    pub score: f32,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct FrameshiftEvent {
    /// 0-based position on the oriented sequence where the frameshift occurs.
    /// For Ins1/Ins2: start of skipped insertion; for Del1/Del2: start of partial codon.
    pub position: usize,
    /// Shift in nt: +1/+2 (inserted extra bases skipped) or -1/-2 (missing bases compensated).
    pub shift: i8,
    pub kind: FrameshiftKind,
    /// Codon index after (for Ins1/Ins2) or at (for Del1/Del2) the frameshift.
    pub codon_index: usize,
    pub real_nt: u8,
    pub missing_nt: u8,
    /// 3-bit pad mask of missing slot(s) for Del1/Del2 (0 for Ins1/Ins2).
    pub pad_mask: u8,
    pub ambiguous_slot: bool,
}

impl FrameshiftEvent {
    pub fn insertion(position: usize, shift: i8, codon_index: usize) -> Self {
        let kind = FrameshiftKind::from_shift(shift);
        Self {
            position,
            shift,
            kind,
            codon_index,
            real_nt: 0,
            missing_nt: 0,
            pad_mask: 0,
            ambiguous_slot: false,
        }
    }

    pub fn deletion(
        position: usize,
        kind: FrameshiftKind,
        codon_index: usize,
        pad_mask: u8,
        ambiguous_slot: bool,
    ) -> Self {
        Self {
            position,
            shift: kind.shift(),
            kind,
            codon_index,
            real_nt: kind.real_nt(),
            missing_nt: kind.missing_nt(),
            pad_mask,
            ambiguous_slot,
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct DiscoveredGene {
    pub seq_id: String,
    pub orig_len: usize,
    pub strand: Strand,
    pub oriented_seq_len: usize,
    pub codons: Vec<CodonSpan>,
    pub exons: Vec<ExonInterval>,
    pub introns: Vec<IntronSpan>,
    pub frameshifts: Vec<FrameshiftEvent>,
    /// Optional 0-based half-open [start, end) coordinates of the trailing terminal stop codon.
    pub terminal_stop: Option<(usize, usize)>,
    /// Verbatim uppercase 3-bp terminal stop bases extracted directly from the oriented input
    /// sequence when `terminal_stop` is `Some((st, en))` (zero base fabrication under
    /// `--include-terminal-stop`).
    #[serde(default)]
    pub terminal_stop_bases: Option<[u8; 3]>,
    pub partial_5p: bool,
    pub partial_3p: bool,
    pub boundary_5p: BoundaryKind,
    pub boundary_3p: BoundaryKind,
    pub total_score: f32,
    pub pass_used: u8,
}

/// Extracts exact uppercase 3-bp terminal stop bases from `oriented_seq` at `stop = Some((st, en))`.
#[inline]
pub fn extract_stop_bases(oriented_seq: &[u8], stop: Option<(usize, usize)>) -> Option<[u8; 3]> {
    let (st, en) = stop?;
    if en <= oriented_seq.len() && en.saturating_sub(st) == 3 {
        Some([
            oriented_seq[st].to_ascii_uppercase(),
            oriented_seq[st + 1].to_ascii_uppercase(),
            oriented_seq[st + 2].to_ascii_uppercase(),
        ])
    } else {
        None
    }
}

impl DiscoveredGene {
    pub fn aa_sequence(&self) -> Vec<u8> {
        self.codons.iter().map(|c| c.aa).collect()
    }

    pub fn aa_string(&self) -> String {
        self.codons
            .iter()
            .map(|c| {
                if c.is_start_codon && !c.is_partial() {
                    'M'
                } else {
                    aa_to_char(c.aa) as char
                }
            })
            .collect()
    }

    pub fn aa_string_with_mode(&self, gcode: &GeneticCode, fs_char: FsChar) -> String {
        gcode.translate_cds_tokens(&self.codons, fs_char)
    }

    pub fn cds_string(&self) -> String {
        self.cds_string_with_mode(FsChar::IupacN)
    }

    pub fn cds_string_with_mode(&self, fs_char: FsChar) -> String {
        let mut s = String::with_capacity(self.codons.len() * 3);
        for c in &self.codons {
            for &b in &c.render_codon(fs_char) {
                s.push(b as char);
            }
        }
        s
    }

    pub fn alt_start_codon(&self) -> Option<String> {
        let first = self.codons.first()?;
        if first.is_start_codon && !first.is_partial() && !GeneticCode::is_canonical_atg(first.bases[0], first.bases[1], first.bases[2]) {
            Some(String::from_utf8_lossy(&first.bases).to_string())
        } else {
            None
        }
    }

    pub fn gc3(&self) -> f64 {
        let mut gc = 0usize;
        let mut tot = 0usize;
        for c in &self.codons {
            if !c.is_partial() && c.aa < 20 {
                let b2 = c.bases[2];
                if b2 == b'G' || b2 == b'C' {
                    gc += 1;
                    tot += 1;
                } else if b2 == b'A' || b2 == b'T' {
                    tot += 1;
                }
            }
        }
        if tot == 0 {
            0.5
        } else {
            gc as f64 / tot as f64
        }
    }

    /// Maps a 0-based half-open [start, end) interval on the oriented sequence
    /// to 1-based inclusive (gff_start, gff_end) coordinates on the original sequence.
    pub fn to_gff_coords(&self, start: usize, end: usize) -> (usize, usize) {
        let end = end.max(start + 1).min(self.orig_len);
        let start = start.min(end - 1);
        match self.strand {
            Strand::Plus => (start + 1, end),
            Strand::Minus => {
                let gff_start = self.orig_len - end + 1;
                let gff_end = self.orig_len - start;
                (gff_start, gff_end)
            }
        }
    }

    pub fn coding_nt_len(&self) -> usize {
        self.exons.iter().map(|e| e.end - e.start).sum()
    }
}
