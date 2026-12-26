// Written for solidcorex. Apache-2.0.
//! The fast paths of `sin`, `cos`, `sin_cos` and `tan`, proved in Rattle (`proofs/fmath_trig`).

use super::dd::at;
use super::trig::{cos_rare, sin_cos_rare, sin_rare, tan_rare};
use super::wave_table::WAVE;
use crate::eft::{fast_two_sum, two_prod_err};

/// `1.5 2^52`: the sum with it is a whole number, whose last bits are in the low bits.
const SHIFT: f64 = 6_755_399_441_055_744.0;
/// `128/pi`, and `pi/128` in three parts. The first two have 36 and 35 bits, so their products
/// with a whole number below `2^17` are exact.
const RATE: f64 = f64::from_bits(0x4044_5f30_6dc9_c883);
const STEP_HIGH: f64 = f64::from_bits(0x3f99_21fb_5444_0000);
const STEP_MIDDLE: f64 = f64::from_bits(0x3d26_8c23_4c50_0000);
const STEP_LOW: f64 = f64::from_bits(0xbafc_ceba_3f91_f197);
const SIXTH: f64 = f64::from_bits(0x3fc5_5555_5555_5555);
const OF_FIFTH: f64 = f64::from_bits(0x3f81_1111_1111_1111);
const OF_SEVENTH: f64 = f64::from_bits(0x3f2a_01a0_1a01_a01a);
const OF_FOURTH: f64 = f64::from_bits(0x3fa5_5555_5555_5555);
const OF_SIXTH: f64 = f64::from_bits(0x3f56_c16c_16c1_6c17);
const HALF: f64 = 0.5;
const ONE: f64 = 1.0;
/// `1 + 129 2^-14`: the factor of the low part in the rounding tests. It allows an error of
/// `127 2^-68` of the result, a little less than `2^-61`.
const CLEAR: f64 = f64::from_bits(0x3ff0_2040_0000_0000);
/// The largest argument of the fast paths, and `2^-27`, their smallest result.
const MOST: f64 = 2048.0;
const LEAST: f64 = 7.450_580_596_923_828e-9;

/// `(k mod 256, y, yl)` for `x = k pi/128 + (y + yl)`, where `y + yl` is about `pi/256` at most.
#[inline]
fn reduced(x: f64) -> (u64, f64, f64) {
    let shifted = x * RATE + SHIFT;
    let k = shifted - SHIFT;
    let (y, e) = fast_two_sum(x - k * STEP_HIGH, -(k * STEP_MIDDLE));
    (shifted.to_bits() & 255, y, e - k * STEP_LOW)
}

/// `sin(x + more pi/128)` as a pair.
///
/// With `s` and `c` the sine and the cosine of the multiple of `pi/128`, from the table, it is
/// `s + c y` and small terms: `c (sin(y) - y) - s (1 - cos(y))`.
#[inline]
fn wave(x: f64, more: u64) -> (f64, f64) {
    let (j, y, yl) = reduced(x);
    let [sh, sl] = at(&WAVE, ((j + more) & 255) as usize).map(f64::from_bits);
    let [ch, cl] = at(&WAVE, ((j + more + 64) & 255) as usize).map(f64::from_bits);
    let bend = yl - sine_bend(y);
    let drop = cosine_drop(y) + y * yl;
    let p = ch * y;
    let (h, e) = fast_two_sum(sh, p);
    let small = (sl + cl * y) + (ch * bend - sh * drop);
    fast_two_sum(h, (e + two_prod_err(ch, y, p)) + small)
}

/// `y - sin(y)`.
#[inline]
fn sine_bend(y: f64) -> f64 {
    let v = y * y;
    (y * v) * ((SIXTH - v * OF_FIFTH) + (v * v) * OF_SEVENTH)
}

/// `1 - cos(y)`.
#[inline]
fn cosine_drop(y: f64) -> f64 {
    let v = y * y;
    v * ((HALF - v * OF_FOURTH) + (v * v) * OF_SIXTH)
}

/// The sine, correctly rounded: [`wave`] when its rounding test passes, else [`sin_rare`].
#[inline]
pub(super) fn sin(x: f64) -> f64 {
    if x.abs() <= MOST {
        let (h, l) = wave(x, 0);
        if LEAST <= h.abs() && h + l * CLEAR == h {
            return h;
        }
    }
    sin_rare(x)
}

/// The cosine, correctly rounded, as [`sin`].
#[inline]
pub(super) fn cos(x: f64) -> f64 {
    if x.abs() <= MOST {
        let (h, l) = wave(x, 64);
        if LEAST <= h.abs() && h + l * CLEAR == h {
            return h;
        }
    }
    cos_rare(x)
}

/// The sine and the cosine. The compiler joins the common part of the two calls.
#[inline]
pub(super) fn sin_cos(x: f64) -> (f64, f64) {
    if x.abs() <= MOST {
        let (h, l) = wave(x, 0);
        let (g, m) = wave(x, 64);
        if LEAST <= h.abs() && h + l * CLEAR == h && LEAST <= g.abs() && g + m * CLEAR == g {
            return (h, g);
        }
    }
    sin_cos_rare(x)
}

/// `(h + l)/(g + m)` as a pair.
#[inline]
pub(super) fn quotient(h: f64, l: f64, g: f64, m: f64) -> (f64, f64) {
    let inverse = ONE / g;
    let q = h * inverse;
    let p = q * g;
    let rest = ((h - p) - two_prod_err(q, g, p)) + (l - q * m);
    fast_two_sum(q, rest * inverse)
}

/// The tangent, correctly rounded, as [`sin`].
#[inline]
pub(super) fn tan(x: f64) -> f64 {
    if x.abs() <= MOST {
        let (h, l) = wave(x, 0);
        let (g, m) = wave(x, 64);
        if LEAST <= h.abs() && LEAST <= g.abs() {
            let (q, r) = quotient(h, l, g, m);
            if q + r * CLEAR == q {
                return q;
            }
        }
    }
    tan_rare(x)
}

#[cfg(test)]
mod tests {
    use super::super::dd::pow2;
    use super::super::fast_check::{count, hard_cases, log_uniform, ulps, uniform};
    use super::*;
    use crate::hash::Rng;
    use core::f64::consts::PI;

    /// Each function against its slow path, bit for bit.
    fn run(n: u64) {
        let one = |x: f64| {
            for x in [x, -x] {
                assert_eq!(sin(x).to_bits(), sin_rare(x).to_bits(), "sin({x:e})");
                assert_eq!(cos(x).to_bits(), cos_rare(x).to_bits(), "cos({x:e})");
                assert_eq!(tan(x).to_bits(), tan_rare(x).to_bits(), "tan({x:e})");
                let (s, c) = sin_cos(x);
                assert_eq!(s.to_bits(), sin_rare(x).to_bits(), "sin_cos({x:e}).0");
                assert_eq!(c.to_bits(), cos_rare(x).to_bits(), "sin_cos({x:e}).1");
            }
        };
        let mut failed = 0;
        let mut r = Rng::new(0x0a7e_5123);
        for i in 0..n {
            let x = match i % 4 {
                0 => uniform(&mut r, -4.0, 4.0),
                1 => uniform(&mut r, -2100.0, 2100.0),
                2 => log_uniform(&mut r, -40.0, 14.0),
                // Near a multiple of pi/256: a table entry, or the limit between two.
                _ => {
                    let k = (r.next_u64() % 170_000) as f64;
                    ulps(k * (PI / 256.0), (r.next_u64() % 17) as i64 - 8)
                }
            };
            one(x);
            if x.abs() <= MOST {
                let (h, l) = wave(x, 0);
                failed += u64::from(h.abs() >= LEAST && h + l * CLEAR != h);
            }
        }
        println!("sin: the rounding test failed for {failed} of {n}");
        assert!(failed < n / 50 + 10);
        for x in [MOST, LEAST, PI, PI / 2.0, 1.0, pow2(-1000)] {
            for i in -200..=200 {
                one(ulps(x, i));
            }
        }
        for name in ["sin", "cos", "tan"] {
            for x in hard_cases(name) {
                one(x);
            }
        }
        for x in [
            0.0,
            5e-324,
            f64::MIN_POSITIVE,
            f64::MAX,
            f64::INFINITY,
            f64::NAN,
        ] {
            one(x);
        }
        assert_eq!(sin(-0.0).to_bits(), (-0.0_f64).to_bits());
        assert_eq!(tan(-0.0).to_bits(), (-0.0_f64).to_bits());
    }

    #[test]
    fn fast_path_changes_no_bit() {
        run(count(20_000));
    }

    #[test]
    #[ignore = "minutes; for release builds"]
    fn fast_path_changes_no_bit_long() {
        run(count(100_000_000));
    }
}
