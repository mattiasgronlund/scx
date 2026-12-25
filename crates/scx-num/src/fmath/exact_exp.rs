// Written for solidcorex, from Rattle. Apache-2.0.
// Copyright 2026 Anthropic PBC
// SPDX-License-Identifier: Apache-2.0
//! `e^x` rounded to nearest by an exact search: the phase that always decides.
//!
//! From Rattle (<https://github.com/anthropics/rattle>, commit `3237c149`), the files `search`,
//! `curve`, `rough`, `unwind`, `limbs`, `series` and `marks` of
//! `rattle/library/core/src/num/elementary/nearest/`. Changed for solidcorex: only what `exp`
//! needs is kept, the contracts are left out, the guess is an argument, and Rattle's
//! intrinsics are Rust's own functions. The functions keep Rattle's names, expressions and
//! order of operations, because its proofs are about them; the proofs do not cover this copy.
//!
//! It compares `e^x` with the points halfway between doubles: in 128 bits, and where the two
//! agree in about 100 bits, by the sign of a difference of two power series, on integers of 7,
//! then 24, 48 and 16,400 limbs. The last count is enough for every `x`: `e^x` is no nearer
//! than `2^-1044000` to such a point (`exp_apart`,
//! `proofs/Numbers/Elementary/Analysis/Separation.antt`).

#![expect(
    clippy::indexing_slicing,
    reason = "each index is below the length by the test of its own loop, and the loops stay as proved in Rattle"
)]

/// Of a float's bits, which a mark leaves out.
const SIGN: u64 = 0x8000_0000_0000_0000;
// A mark is a float from 0 up, as twice its bits, or the point halfway to the next, as one more.
const ONE: u64 = 0x7fe0_0000_0000_0000;
const INFINITE: u64 = 0xffe0_0000_0000_0000;
/// `2^-54`.
const TINY: u64 = 0x7920_0000_0000_0000;
/// 745.5: from here on an exponential overflows or rounds to 0.
const HUGE: u64 = 0x810e_9800_0000_0000;

/// The mark is at `digits * 2^(twos - 1075)`.
fn digits_and_twos(mark: u64) -> (u64, u64) {
    let field = mark / 0x20_0000_0000_0000;
    let twos = if field > 0 { field - 1 } else { 0 };
    (mark - twos * 0x20_0000_0000_0000, twos)
}

/// `e^x`, correctly rounded, for any `x`. A poor `guess` at it only costs time.
#[cold]
#[inline(never)]
pub(super) fn exp(x: f64, guess: f64) -> f64 {
    let bits = x.to_bits();
    let (is_negative, mark) = (bits >= SIGN, bits % SIGN * 2);
    if mark > INFINITE {
        return f64::NAN;
    }
    if mark < TINY {
        return 1.0;
    }
    if mark >= HUGE {
        return f64::from_bits(if is_negative { 0 } else { INFINITE / 2 });
    }
    f64::from_bits(search(is_negative, mark, guess.to_bits()))
}

/// The bits of the float nearest to the exponential.
fn search(is_negative: bool, argument: u64, guess: u64) -> u64 {
    let mut bits = guess.min(INFINITE / 2);
    while bits < INFINITE / 2 && exp_exceeds(is_negative, argument, bits * 2 + 1) {
        bits += 1;
    }
    while bits > 0 && !exp_exceeds(is_negative, argument, bits * 2 - 1) {
        bits -= 1;
    }
    bits
}

/// Whether `e^t`, or `e^-t` if negative, for the mark `t` is above the mark `value`.
fn exp_exceeds(is_negative: bool, t: u64, value: u64) -> bool {
    let (digits, twos) = digits_and_twos(value);
    if let Some(it) = roughly_exceeds(is_negative, t, (u128::from(digits), twos)) {
        return it;
    }
    let (top, bottom) = if is_negative {
        (Series::One, Series::Exp)
    } else {
        (Series::Exp, Series::One)
    };
    exceeds(t, (top, ONE), (bottom, value))
}

// The comparison unless the two agree in about 100 bits. For a large exponent the series below
// need far more limbs than the result has bits, so this decides nearly every case.

/// `ln 2` with 116 places after the point.
const LN_2: u128 = 0xb_1721_7f7d_1cf7_9abc_9e3b_3980_3f2f;
/// `2^126 / 26!`.
const LAST_TERM: u128 = 210_940_721_364;
/// `LAST_TERM * 26!`, which stands for 1.
const UNIT: u128 = 0x3fff_ffff_ff33_cd94_ccee_945c_7e00_0000;
const ERROR: u128 = 0x100_0000;

/// [`exp_exceeds`] for a number that comes as digits and twos, like a mark's; `None` where they
/// are too near to tell (`exp_exceeds` of Rattle's `rough`).
fn roughly_exceeds(is_negative: bool, exponent: u64, number: (u128, u64)) -> Option<bool> {
    // The exponential is 2^(doublings - 1100) * e^rest.
    let (digits, twos) = digits_and_twos(exponent);
    let size = u128::from(digits) * (1 << (twos - 959));
    let moved = if is_negative {
        1100 * LN_2 - size
    } else {
        1100 * LN_2 + size
    };
    let (doublings, rest) = ((moved / LN_2) as u64, moved % LN_2);

    // The number over that power of two, with 126 places, fits if it is anywhere near.
    let (digits, twos) = number;
    if twos + 151 < doublings || twos + 23 >= doublings {
        return None;
    }
    let (goal, over) = wide_product(digits, 1 << (twos + 151 - doublings));
    if over > 0 {
        return None;
    }

    let (power, goal) = (series(rest * 4096), wide_product(goal, 4 * UNIT).1);
    if power.saturating_sub(goal) > ERROR {
        return Some(true);
    }
    if goal.saturating_sub(power) > ERROR {
        return Some(false);
    }
    None
}

/// `UNIT * e^x`, by 27 terms, where `x` has 128 places.
fn series(x: u128) -> u128 {
    let (mut sum, mut term, mut left): (u128, u128, u64) = (LAST_TERM, LAST_TERM, 26);
    while left > 0 {
        term *= u128::from(left);
        sum = term + wide_product(sum, x).1;
        left -= 1;
    }
    sum
}

/// `a * b` as its low and its high 128 bits (Rattle calls `carrying_mul_add_u128`).
fn wide_product(a: u128, b: u128) -> (u128, u128) {
    let low = u128::from(u64::MAX);
    let (al, ah, bl, bh) = (a & low, a >> 64, b & low, b >> 64);
    let (ll, lh, hl, hh) = (al * bl, al * bh, ah * bl, ah * bh);
    // each summand is below 2^64
    let middle = (ll >> 64) + (lh & low) + (hl & low);
    (
        (ll & low) | (middle << 64),
        hh + (lh >> 64) + (hl >> 64) + (middle >> 64),
    )
}

/// A sum of the terms `t^k / k!`, all of them or only the first.
#[derive(Clone, Copy)]
enum Series {
    One,
    Exp,
}

impl Series {
    fn has(self, k: u64) -> bool {
        match self {
            Series::One => k == 0,
            Series::Exp => true,
        }
    }
}

/// A series times a mark.
type Side = (Series, u64);

/// Digits, and the power of two that they are multiplied by.
type Weight = (u64, u64);

fn exceeds(t: u64, left: Side, right: Side) -> bool {
    if let Some(it) = compare::<7>(t, left, right) {
        return it;
    }
    if let Some(it) = compare::<24>(t, left, right) {
        return it;
    }
    if let Some(it) = compare::<48>(t, left, right) {
        return it;
    }
    exceeds_at_last::<16400>(t, left, right)
}

fn compare<const LIMBS: usize>(t: u64, left: Side, right: Side) -> Option<bool> {
    if surely_exceeds(&mut [0; LIMBS], t, left, right) {
        return Some(true);
    }
    if surely_exceeds(&mut [0; LIMBS], t, right, left) {
        return Some(false);
    }
    None
}

/// The sides are so far apart that this many limbs decide. The limbs take 131 kB of the stack.
#[inline(never)]
fn exceeds_at_last<const LIMBS: usize>(t: u64, left: Side, right: Side) -> bool {
    surely_exceeds(&mut [0; LIMBS], t, left, right)
}

/// Whether `left` exceeds `right`, or `false` if that is not sure: each step rounds down, so it
/// may miss an excess that is too small for the limbs. They start as 0.
///
/// The limbs hold the difference of the first `k` terms, over `t^k / k!`. That divisor falls to
/// 0, so they overflow at last, with the sign of the whole difference.
fn surely_exceeds(limbs: &mut [u64], t: u64, left: Side, right: Side) -> bool {
    let Some((gain, loss)) = weights(limbs.len(), t, left.1, right.1) else {
        return false;
    };
    let (digits, twos) = digits_and_twos(t);

    let (mut is_negative, mut k) = (false, 0);
    while k < 0x100_0000 {
        is_negative = add_term(limbs, is_negative, left.0, k, false, gain);
        is_negative = add_term(limbs, is_negative, right.0, k, true, loss);
        k += 1;
        add(limbs, u64::from(is_negative), 0);
        if !scale(limbs, 1075 - twos, k, digits) {
            return !is_negative;
        }
    }
    false
}

/// The two marks' digits, and how far up the limbs they go. The greater leaves room for a
/// factor of `e^t`, and another of the digits of `t`.
fn weights(limbs: usize, t: u64, left: u64, right: u64) -> Option<(Weight, Weight)> {
    let ((gain, up), (loss, down)) = (digits_and_twos(left), digits_and_twos(right));
    let growth: u64 = 1 << digits_and_twos(t).1.saturating_sub(1022);
    let highest = up.max(down) + 3 * growth + 110;
    let bits = limbs as u64 * 64;
    if bits + up.min(down) < highest {
        return None;
    }
    Some(((gain, bits + up - highest), (loss, bits + down - highest)))
}

/// Adds the weight with the sign of that term, or its opposite, and returns whether the sum is
/// negative. The limbs of a negative number hold its size less 1.
fn add_term(
    limbs: &mut [u64],
    is_negative: bool,
    series: Series,
    k: u64,
    is_opposite: bool,
    weight: Weight,
) -> bool {
    let (digits, twos) = weight;
    if !series.has(k) {
        return is_negative;
    }
    if is_opposite == is_negative {
        add(limbs, digits, twos);
        return is_negative;
    }

    complement(limbs);
    if add(limbs, digits, twos) > 0 {
        return !is_negative;
    }
    complement(limbs);
    is_negative
}

// Arithmetic on a number of many limbs, the lowest first. A `bool` says whether the result fits.

fn multiply(limbs: &mut [u64], factor: u64) -> bool {
    let (mut index, mut carry) = (0, 0u64);
    while index < limbs.len() {
        let wide = u128::from(limbs[index]) * u128::from(factor) + u128::from(carry);
        limbs[index] = wide as u64;
        carry = (wide >> 64) as u64;
        index += 1;
    }
    carry == 0
}

fn divide(limbs: &mut [u64], divisor: u64) {
    let (mut index, mut rest): (usize, u128) = (limbs.len(), 0);
    while index > 0 {
        index -= 1;
        let wide = rest * 0x1_0000_0000_0000_0000 + u128::from(limbs[index]);
        limbs[index] = (wide / u128::from(divisor)) as u64;
        rest = wide % u128::from(divisor);
    }
}

/// `limbs * 2^twos * factor / divisor`.
fn scale(limbs: &mut [u64], twos: u64, factor: u64, divisor: u64) -> bool {
    let mut rest = twos;
    while rest > 0 {
        let step = rest.min(63);
        if !multiply(limbs, 1 << step) {
            return false;
        }
        rest -= step;
    }
    if !multiply(limbs, factor) {
        return false;
    }
    divide(limbs, divisor);
    true
}

/// Adds `digits * 2^twos`, and returns what is carried out.
fn add(limbs: &mut [u64], digits: u64, twos: u64) -> u128 {
    let (mut index, mut carry) = (
        (twos / 64) as usize,
        u128::from(digits) * (1 << (twos % 64)),
    );
    while index < limbs.len() {
        let wide = u128::from(limbs[index]) + carry;
        limbs[index] = wide as u64;
        carry = wide >> 64;
        index += 1;
    }
    carry
}

fn complement(limbs: &mut [u64]) {
    let mut index = 0;
    while index < limbs.len() {
        limbs[index] = u64::MAX - limbs[index];
        index += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The last level alone, which no input is known to reach, on comparisons whose answer is
    /// known: `e` with the double nearest to it, 2.718281828459045 (below `e`), and the next.
    #[test]
    fn the_last_level_compares() {
        let e = core::f64::consts::E.to_bits() * 2;
        let at =
            |value: u64| exceeds_at_last::<16400>(ONE, (Series::Exp, ONE), (Series::One, value));
        assert!(at(e));
        assert!(!at(e + 1));
        assert!(!at(e + 2));
    }

    /// The search finds the nearest double from a guess on either side of it.
    #[test]
    fn a_guess_only_costs_time() {
        for x in [
            1.0f64,
            -1.0,
            700.0,
            -745.0,
            4.0 * f64::EPSILON,
            709.782_712_893_384,
        ] {
            let want = exp(x, super::super::exp(x));
            for k in [-3i64, -1, 1, 3] {
                let guess = f64::from_bits((want.to_bits() as i64 + k).max(0) as u64);
                assert_eq!(
                    exp(x, guess).to_bits(),
                    want.to_bits(),
                    "{x} from {guess:e}"
                );
            }
        }
    }
}
