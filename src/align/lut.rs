//! Fast 2048-entry midpoint-centered polynomial `f64` lookup table for
//! `log_add(a, b) = max(a, b) + ln(1 + exp(-|a - b|))`.
//!
//! Uses degree-4 midpoint Taylor coefficients over `x in [0, 36.0]` (2048 uniform bins,
//! ~80 KB resident in L2 cache), achieving maximum absolute error `< 1e-13` across the
//! entire real line with zero `libm` calls inside the Pair-HMM inner loop.

use std::sync::OnceLock;

/// Number of uniform bins partitioning `[0, LUT_MAX_X]`.
pub const LUT_BINS: usize = 2048;

/// Cutoff beyond which `ln(1 + exp(-x)) < 2.32e-16` (below `f64` machine epsilon).
pub const LUT_MAX_X: f64 = 36.0;

const LUT_DX: f64 = LUT_MAX_X / (LUT_BINS as f64);
const LUT_INV_DX: f64 = (LUT_BINS as f64) / LUT_MAX_X;

#[derive(Clone, Copy)]
#[repr(C)]
struct LutBin {
    c0: f64,
    c1: f64,
    c2: f64,
    c3: f64,
    c4: f64,
}

static LOG_ADD_LUT: OnceLock<Box<[LutBin; LUT_BINS]>> = OnceLock::new();

#[inline]
fn init_lut() -> Box<[LutBin; LUT_BINS]> {
    let mut table = Vec::with_capacity(LUT_BINS);
    for i in 0..LUT_BINS {
        let x = (i as f64 + 0.5) * LUT_DX;
        let e = (-x).exp();
        let p = e / (1.0 + e); // sigmoid(-x)
        let q = 1.0 - p; // sigmoid(+x)
        let pq = p * q;
        table.push(LutBin {
            c0: e.ln_1p(),
            c1: -p,
            c2: 0.5 * pq,
            c3: -(pq * (q - p)) / 6.0,
            c4: (pq * (1.0 - 6.0 * pq)) / 24.0,
        });
    }
    table
        .into_boxed_slice()
        .try_into()
        .ok()
        .expect("LUT_BINS length invariant")
}

#[inline(always)]
fn table() -> &'static [LutBin; LUT_BINS] {
    LOG_ADD_LUT.get_or_init(init_lut)
}

/// Exact `libm`-backed `log(exp(a) + exp(b))` in `f64` (reference & verification).
#[inline]
pub fn log_add_exact_f64(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        return b;
    }
    if b == f64::NEG_INFINITY {
        return a;
    }
    let (hi, lo) = if a >= b { (a, b) } else { (b, a) };
    let diff = hi - lo;
    if diff >= 37.0 {
        hi
    } else {
        hi + (-diff).exp().ln_1p()
    }
}

/// Fast LUT-accelerated `log(exp(a) + exp(b))` in `f64` (`max |err| < 1e-13`).
#[inline(always)]
pub fn log_add_f64(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        return b;
    }
    if b == f64::NEG_INFINITY {
        return a;
    }
    let (hi, lo) = if a >= b { (a, b) } else { (b, a) };
    let x = hi - lo;
    if x >= LUT_MAX_X {
        return hi;
    }
    let pos = x * LUT_INV_DX;
    let idx = pos as usize;
    if idx >= LUT_BINS {
        return hi;
    }
    let h = (pos - (idx as f64) - 0.5) * LUT_DX;
    let bin = &table()[idx];
    hi + bin.c0 + h * (bin.c1 + h * (bin.c2 + h * (bin.c3 + h * bin.c4)))
}

/// Fast LUT-accelerated 3-way log-sum-exp in `f64`.
#[inline(always)]
pub fn log_add3_f64(a: f64, b: f64, c: f64) -> f64 {
    log_add_f64(log_add_f64(a, b), c)
}

/// Fast LUT-accelerated 4-way log-sum-exp in `f64`.
#[inline(always)]
pub fn log_add4_f64(a: f64, b: f64, c: f64, d: f64) -> f64 {
    log_add_f64(log_add_f64(a, b), log_add_f64(c, d))
}

/// Fast LUT-accelerated 5-way log-sum-exp in `f64`.
#[inline(always)]
pub fn log_add5_f64(a: f64, b: f64, c: f64, d: f64, e: f64) -> f64 {
    log_add_f64(log_add4_f64(a, b, c, d), e)
}
