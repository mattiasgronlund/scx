// Written for solidcorex. Apache-2.0.
//! The fast paths of `atan` and `atan2`, proved in Rattle (`proofs/fmath_angle`).

use super::atan_table::ATAN_PARTS;
use super::dd::at;
use super::inverse::{atan_rare, atan2_rare};
use crate::eft::{fast_two_sum, two_prod_err};

/// `1.5 2^46`: a double of at most 1 plus this is rounded to a multiple of 1/64, whose number is
/// in the low bits.
const SHIFT: f64 = 105_553_116_266_496.0;
const THIRD: f64 = f64::from_bits(0x3fd5_5555_5555_5555);
const FIFTH: f64 = f64::from_bits(0x3fc9_9999_9999_999a);
const SEVENTH: f64 = f64::from_bits(0x3fc2_4924_9249_2492);
const NINTH: f64 = f64::from_bits(0x3fbc_71c7_1c71_c71c);
/// `pi/2` and `pi` in two parts.
const QUARTER_HIGH: f64 = f64::from_bits(0x3ff9_21fb_5444_2d18);
const QUARTER_LOW: f64 = f64::from_bits(0x3c91_a626_3314_5c07);
const HALF_HIGH: f64 = f64::from_bits(0x4009_21fb_5444_2d18);
const HALF_LOW: f64 = f64::from_bits(0x3ca1_a626_3314_5c07);
/// `1 + 129 2^-14`: the factor of the low part in the rounding tests. It allows an error of
/// `127 2^-68` of the result, a little less than `2^-61`.
const CLEAR: f64 = f64::from_bits(0x3ff0_2040_0000_0000);

/// `high + low + sign atan(n/d)` as a pair, for `n <= d`: `high + low` is 0, `pi/2` or `pi`,
/// `sign` is 1 or -1, and it is 1 if `high` is 0.
///
/// With `t = n/d` and `c` the multiple of 1/64 nearest to it, `atan(t) = atan(c) + atan(u)` for
/// `u = (t - c)/(1 + t c)`. For `y = (t - c)/(1 + c^2)` and `s = c y` the divisor is
/// `(1 + c^2)(1 + s)`, so `u = y - y s/(1 + s)`, and `(1 - s)(1 + s^2)(1 + s^4)` is
/// `(1 - s^8)/(1 + s)`. So one division is enough.
#[inline]
fn turned(n: f64, d: f64, high: f64, low: f64, sign: f64) -> (f64, f64) {
    let (q, rest) = ratio(n, d);
    let shifted = q + SHIFT;
    let c = shifted - SHIFT;
    let [ah, al, gh, gl] = at(&ATAN_PARTS, (shifted.to_bits() & 127) as usize).map(f64::from_bits);
    let off = q - c;
    let y = off * gh;
    let yl = two_prod_err(off, gh, y) + (off * gl + rest * gh);
    let (h, e) = fast_two_sum(high, sign * ah);
    let (h, f) = fast_two_sum(h, sign * y);
    let small = al + beyond(c, y, yl);
    fast_two_sum(h, (e + f) + (low + sign * small))
}

/// `n/d` as a double and the rest.
#[inline]
fn ratio(n: f64, d: f64) -> (f64, f64) {
    let inverse = 1.0 / d;
    let q = n * inverse;
    let p = q * d;
    (q, ((n - p) - two_prod_err(q, d, p)) * inverse)
}

/// `atan(u) - y` for `u = z/(1 + c z)` and `z = y + yl`.
#[inline]
fn beyond(c: f64, y: f64, yl: f64) -> f64 {
    let s = c * y;
    let s2 = s * s;
    let bend = (y * s) * ((1.0 - s) * ((1.0 + s2) * (1.0 + s2 * s2)));
    let u = y - bend;
    let v = u * u;
    let cube = (u * v) * (THIRD - v * (FIFTH - v * (SEVENTH - v * NINTH)));
    (yl * (1.0 - 2.0 * s) - bend) - cube
}

/// The arctangent, correctly rounded: [`turned`] when its rounding test passes, else
/// [`atan_rare`].
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the two comparisons stay as in the copy that is proved"
)]
pub(super) fn atan(x: f64) -> f64 {
    let a = x.abs();
    if 7.450_580_596_923_828e-9 <= a && a <= 1.152_921_504_606_847e18 {
        let (h, l) = if a <= 1.0 {
            turned(a, 1.0, 0.0, 0.0, 1.0)
        } else {
            turned(1.0, a, QUARTER_HIGH, QUARTER_LOW, -1.0)
        };
        if h + l * CLEAR == h {
            return h.copysign(x);
        }
    }
    atan_rare(x)
}

/// The angle of the point `(x, y)`, correctly rounded, as [`atan`].
#[inline]
pub(super) fn atan2(y: f64, x: f64) -> f64 {
    let (a, b) = (y.abs(), x.abs());
    let steep = a > b;
    let (n, d) = if steep { (b, a) } else { (a, b) };
    if 3.054_936_363_499_605e-151 <= n
        && d <= 3.273_390_607_896_142e150
        && d * 8.673_617_379_884_035e-19 <= n
    {
        let (high, low) = if steep {
            (QUARTER_HIGH, QUARTER_LOW)
        } else if x < 0.0 {
            (HALF_HIGH, HALF_LOW)
        } else {
            (0.0, 0.0)
        };
        let sign = if steep == (x < 0.0) { 1.0 } else { -1.0 };
        let (h, l) = turned(n, d, high, low, sign);
        if h + l * CLEAR == h {
            return h.copysign(y);
        }
    }
    atan2_rare(y, x)
}

#[cfg(test)]
mod tests {
    use super::super::dd::pow2;
    use super::super::fast_check::{count, hard_cases, log_uniform, ulps};
    use super::*;
    use crate::hash::Rng;

    /// `atan` and `atan2` against the paths that they had alone before, bit for bit.
    fn run(n: u64) {
        let one = |x: f64| {
            assert_eq!(atan(x).to_bits(), atan_rare(x).to_bits(), "atan({x:e})");
        };
        // Each point with its mirror images.
        let two = |y: f64, x: f64| {
            for (y, x) in [(y, x), (-y, x), (y, -x), (-y, -x), (x, y), (x, -y)] {
                let (got, want) = (atan2(y, x), atan2_rare(y, x));
                assert_eq!(got.to_bits(), want.to_bits(), "atan2({y:e}, {x:e})");
            }
        };
        let mut failed = 0;
        let mut r = Rng::new(0x0a7a_4e20);
        for i in 0..n {
            let most = if i % 2 == 0 { 70.0 } else { 7.0 };
            let x = log_uniform(&mut r, -most, most);
            one(x);
            let a = x.abs();
            if a <= 1.0 {
                let (h, l) = turned(a, 1.0, 0.0, 0.0, 1.0);
                failed += u64::from(a >= 1e-8 && h + l * CLEAR != h);
            }
            let scale = log_uniform(&mut r, -400.0, 400.0);
            two(x * scale, scale);
        }
        println!("atan: the rounding test failed for {failed} of {n}");
        assert!(failed < n / 100 + 10);
        // Each entry of the table, the limits between two entries, and their inverses.
        for j in 0..=128 {
            for i in -3..=3_i64 {
                let t = ulps(f64::from(j) / 128.0, if j == 0 { i.abs() } else { i });
                one(t);
                one(1.0 / t);
                two(t, 1.0);
                two(3.0 * t, 3.0);
            }
        }
        // The limits of the fast paths.
        for x in [pow2(-27), pow2(60), f64::MAX, f64::MIN_POSITIVE] {
            (-200..=0).for_each(|i| one(ulps(x, i)));
        }
        for e in [-500, 0, 440, 500] {
            let d = pow2(e);
            for t in [1.0, pow2(-60), pow2(-61)] {
                (-5..=5).for_each(|i| two(ulps(d * t, i), d));
            }
        }
        for name in ["atan", "atan2"] {
            for x in hard_cases(name) {
                one(x);
                two(x, 1.0);
            }
        }
        let odd = [0.0, 1.0, 5e-324, f64::MAX, f64::INFINITY, f64::NAN];
        for y in odd {
            one(y);
            one(-y);
            for x in odd {
                two(y, x);
            }
        }
        assert_eq!(atan(-0.0).to_bits(), (-0.0_f64).to_bits());
        assert_eq!(atan2(0.0, -1.0).to_bits(), HALF_HIGH.to_bits());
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
