// Written for solidcorex. Apache-2.0.
//! Exact predicates: the orientation of three points in the plane, whether a fourth lies
//! inside the circle through three, and the orientation of four points in space, as signs
//! that are exact for every finite double input.
//!
//! Each predicate has three stages, and each stage returns only a sign that it has proved:
//!
//! - **Filter.** The determinant in floats, its sign returned when it clears the static bound
//!   of Shewchuk's adaptive predicates ("Adaptive Precision Floating-Point Arithmetic and Fast
//!   Robust Geometric Predicates", 1997: `ccwerrboundA`, `iccerrboundA`, `o3derrboundA`). The
//!   bound assumes no product underflows. Skip this stage below [`FILTER_FLOOR`], scaled by the
//!   possible amplification of underflow in an intermediate product.
//! - **Whole numbers.** The coordinates as whole numbers of one power of two, each below `2^60`
//!   in size, and the determinant exactly, in integers. Almost all near-degenerate inputs of a
//!   model fit: the last bits of their coordinates are at most 60 places below the largest one.
//! - **Expansions.** The determinant exactly, in the crate's own expansions, whose terms carry
//!   their own exponents, so no difference or product rounds, overflows or underflows.
//!
//! So the result is the exact sign, a function of the input bits alone, the same on every
//! target.
//!
//! An input that is not finite is a caller's bug; the result is then unspecified (never a
//! panic).

use core::cmp::Ordering;

use crate::eft::two_sum;
use crate::expansion::Expansion as X;
use crate::vector2d::Point2;
use crate::vector3d::{Point3, Vec3};

/// Half the machine epsilon, `2^-53`.
const EPS: f64 = f64::EPSILON / 2.0;

/// Below this magnitude sum a product may have underflowed, so the static filter's bound
/// does not hold and the exact path decides.
pub const FILTER_FLOOR: f64 = 1e-250;

/// Minimum permanent for a filter that multiplies two products together
/// or a product by another difference. An underflow can lose at most a
/// least subnormal in a product. In either determinant, even 64 such errors
/// multiplied by twice this scale are below EPS^2 times the accepted
/// permanent (128 * 2^-1074 < 1e-250 * 2^-106). The extra 32 EPS^2 in
/// each bound leaves room for this in both the determinant and permanent.
/// Overflow of the scale sends the decision to the exact path.
fn product_floor(a: f64, b: f64, c: f64) -> f64 {
    FILTER_FLOOR * (1.0 + a + b + c)
}

/// The sign of the orientation of `a`, `b`, `c`: `Greater` when `c` lies left of the
/// directed line from `a` to `b` (the three counter-clockwise), `Less` when right, `Equal`
/// when the three are collinear. Exact.
#[must_use]
pub fn orient2d(a: Point2, b: Point2, c: Point2) -> Ordering {
    let l = (a.x - c.x) * (b.y - c.y);
    let r = (a.y - c.y) * (b.x - c.x);
    let det = l - r;
    let sum = l.abs() + r.abs();
    let bound = (3.0 + 16.0 * EPS) * EPS * sum;
    if sum >= FILTER_FLOOR && sum.is_finite() {
        if det > bound {
            return Ordering::Greater;
        }
        if -det > bound {
            return Ordering::Less;
        }
    }
    orient2d_whole(a, b, c).unwrap_or_else(|| orient2d_exact(a, b, c))
}

/// Orientation of the directed edge `a b` against `q + (ε, ε²)` for
/// infinitesimal positive ε. Use the same perturbation on every edge of a
/// projected mesh to assign boundary hits consistently. For finite input
/// only a zero-length edge returns `Equal`.
#[must_use]
pub fn orient2d_perturbed(a: Point2, b: Point2, q: Point2) -> Ordering {
    // After the constant determinant, the coefficients are ay - by and
    // bx - ax. Comparing the operands directly avoids overflow.
    orient2d(a, b, q).then_with(|| {
        // Opposite signed zeros are the same coordinate.
        if a.y != b.y {
            a.y.total_cmp(&b.y)
        } else if a.x != b.x {
            b.x.total_cmp(&a.x)
        } else {
            Ordering::Equal
        }
    })
}

/// [`orient2d`] in whole numbers, or `None` where the coordinates do not fit.
#[inline(never)]
fn orient2d_whole(a: Point2, b: Point2, c: Point2) -> Option<Ordering> {
    let scale = scale_of(&[a.x, a.y, b.x, b.y, c.x, c.y]);
    let at = |p: Point2| Some((whole(p.x, scale)?, whole(p.y, scale)?));
    let ((ax, ay), (bx, by), (cx, cy)) = (at(a)?, at(b)?, at(c)?);
    Some(mul(ax - cx, by - cy).cmp(&mul(ay - cy, bx - cx)))
}

/// [`orient2d`] by the exact path alone.
#[must_use]
pub fn orient2d_exact(a: Point2, b: Point2, c: Point2) -> Ordering {
    let (acx, acy) = (X::difference(a.x, c.x), X::difference(a.y, c.y));
    let (bcx, bcy) = (X::difference(b.x, c.x), X::difference(b.y, c.y));
    sign(&acx.mul(&bcy).sub(&acy.mul(&bcx)))
}

/// Whether `d` lies inside the circle through `a`, `b`, `c`, given counter-clockwise:
/// `Greater` inside, `Less` outside, `Equal` on it (or the three collinear). For `a`, `b`,
/// `c` clockwise the sign is reversed. Exact.
#[must_use]
pub fn incircle(a: Point2, b: Point2, c: Point2, d: Point2) -> Ordering {
    let (adx, ady) = (a.x - d.x, a.y - d.y);
    let (bdx, bdy) = (b.x - d.x, b.y - d.y);
    let (cdx, cdy) = (c.x - d.x, c.y - d.y);
    let (bdxcdy, cdxbdy) = (bdx * cdy, cdx * bdy);
    let (cdxady, adxcdy) = (cdx * ady, adx * cdy);
    let (adxbdy, bdxady) = (adx * bdy, bdx * ady);
    let alift = adx * adx + ady * ady;
    let blift = bdx * bdx + bdy * bdy;
    let clift = cdx * cdx + cdy * cdy;
    let det = alift * (bdxcdy - cdxbdy) + blift * (cdxady - adxcdy) + clift * (adxbdy - bdxady);
    let permanent = (bdxcdy.abs() + cdxbdy.abs()) * alift
        + (cdxady.abs() + adxcdy.abs()) * blift
        + (adxbdy.abs() + bdxady.abs()) * clift;
    // A cross product can underflow before multiplication by a lift.
    // The converse matters too: a square can underflow before multiplication
    // by a cross product. The sum of lifts bounds either multiplier (use
    // 2 |xy| <= x^2 + y^2). See `product_floor`.
    let floor = product_floor(alift, blift, clift);
    let bound = (10.0 + 128.0 * EPS) * EPS * permanent;
    if permanent >= floor && permanent.is_finite() {
        if det > bound {
            return Ordering::Greater;
        }
        if -det > bound {
            return Ordering::Less;
        }
    }
    // If both axes pair up exactly, the four rows are either the
    // corners of an axis-aligned rectangle or include a repeated point.
    // In both cases the determinant vanishes, in any vertex order.
    let paired = |w: f64, x: f64, y: f64, z: f64| {
        (w == x && y == z) || (w == y && x == z) || (w == z && x == y)
    };
    if paired(a.x, b.x, c.x, d.x) && paired(a.y, b.y, c.y, d.y) {
        return Ordering::Equal;
    }
    incircle_whole(a, b, c, d).unwrap_or_else(|| incircle_exact(a, b, c, d))
}

/// [`incircle`] in whole numbers, or `None` where the coordinates do not fit.
#[inline(never)]
fn incircle_whole(a: Point2, b: Point2, c: Point2, d: Point2) -> Option<Ordering> {
    let scale = scale_of(&[a.x, a.y, b.x, b.y, c.x, c.y, d.x, d.y]);
    let (dx, dy) = (whole(d.x, scale)?, whole(d.y, scale)?);
    let at = |p: Point2| Some((whole(p.x, scale)? - dx, whole(p.y, scale)? - dy));
    let ((ax, ay), (bx, by), (cx, cy)) = (at(a)?, at(b)?, at(c)?);
    // `(x * x + y * y) * (p * q - r * s)` for one row, as
    // `high * 2^124 + mid * 2^62 + low`.
    let row = |x: i64, y: i64, p: i64, q: i64, r: i64, s: i64| {
        let (l1, l0) = split(mul(x, x) + mul(y, y));
        let (m1, m0) = split(mul(p, q) - mul(r, s));
        (mul(l1, m1), mul(l1, m0) + mul(l0, m1), mul(l0, m0))
    };
    let (ah, am, al) = row(ax, ay, bx, cy, cx, by);
    let (bh, bm, bl) = row(bx, by, cx, ay, ax, cy);
    let (ch, cm, cl) = row(cx, cy, ax, by, bx, ay);
    let low = al + bl + cl;
    let mid = am + bm + cm + (low >> 62);
    let high = ah + bh + ch + (mid >> 62);
    Some(
        high.cmp(&0)
            .then((mid & LOW).cmp(&0))
            .then((low & LOW).cmp(&0)),
    )
}

/// [`incircle`] by the exact path alone.
#[must_use]
pub fn incircle_exact(a: Point2, b: Point2, c: Point2, d: Point2) -> Ordering {
    let diff = |p: Point2| (X::difference(p.x, d.x), X::difference(p.y, d.y));
    let ((adx, ady), (bdx, bdy), (cdx, cdy)) = (diff(a), diff(b), diff(c));
    let lift = |x: &X, y: &X| x.mul(x).add(&y.mul(y));
    let cross = |px: &X, py: &X, qx: &X, qy: &X| px.mul(qy).sub(&qx.mul(py));
    let det = lift(&adx, &ady)
        .mul(&cross(&bdx, &bdy, &cdx, &cdy))
        .add(&lift(&bdx, &bdy).mul(&cross(&cdx, &cdy, &adx, &ady)))
        .add(&lift(&cdx, &cdy).mul(&cross(&adx, &ady, &bdx, &bdy)));
    sign(&det)
}

/// The sign of the orientation of `a`, `b`, `c`, `d` in space: the sign of the determinant
/// whose rows are `a - d`, `b - d` and `c - d`, six times the signed volume of the
/// tetrahedron `d, a, b, c` (Shewchuk's convention). `Greater` when `d` lies below the plane
/// through `a`, `b`, `c`, "above" being the side from which the three appear
/// counter-clockwise; `Less` when above; `Equal` when the four are coplanar. Exact.
#[must_use]
pub fn orient3d(a: Point3, b: Point3, c: Point3, d: Point3) -> Ordering {
    let (adx, ady, adz) = (a.x - d.x, a.y - d.y, a.z - d.z);
    let (bdx, bdy, bdz) = (b.x - d.x, b.y - d.y, b.z - d.z);
    let (cdx, cdy, cdz) = (c.x - d.x, c.y - d.y, c.z - d.z);
    let (bdxcdy, cdxbdy) = (bdx * cdy, cdx * bdy);
    let (cdxady, adxcdy) = (cdx * ady, adx * cdy);
    let (adxbdy, bdxady) = (adx * bdy, bdx * ady);
    let det = adz * (bdxcdy - cdxbdy) + bdz * (cdxady - adxcdy) + cdz * (adxbdy - bdxady);
    let permanent = (bdxcdy.abs() + cdxbdy.abs()) * adz.abs()
        + (cdxady.abs() + adxcdy.abs()) * bdz.abs()
        + (adxbdy.abs() + bdxady.abs()) * cdz.abs();
    // Here a rounded xy product is multiplied by a z difference.
    let floor = product_floor(adz.abs(), bdz.abs(), cdz.abs());
    let bound = (7.0 + 88.0 * EPS) * EPS * permanent;
    if permanent >= floor && permanent.is_finite() {
        if det > bound {
            return Ordering::Greater;
        }
        if -det > bound {
            return Ordering::Less;
        }
    }
    orient3d_whole(a, b, c, d).unwrap_or_else(|| orient3d_exact(a, b, c, d))
}

/// [`orient3d`] in whole numbers, or `None` where the coordinates do not fit.
#[inline(never)]
fn orient3d_whole(a: Point3, b: Point3, c: Point3, d: Point3) -> Option<Ordering> {
    let scale = scale_of(&[a.x, a.y, a.z, b.x, b.y, b.z, c.x, c.y, c.z, d.x, d.y, d.z]);
    let (dx, dy, dz) = (whole(d.x, scale)?, whole(d.y, scale)?, whole(d.z, scale)?);
    let at = |p: Point3| {
        Some((
            whole(p.x, scale)? - dx,
            whole(p.y, scale)? - dy,
            whole(p.z, scale)? - dz,
        ))
    };
    let ((ax, ay, az), (bx, by, bz), (cx, cy, cz)) = (at(a)?, at(b)?, at(c)?);
    // `z * (p * q - r * s)` for one row, as `high * 2^62 + low`.
    let row = |z: i64, p: i64, q: i64, r: i64, s: i64| {
        let (m1, m0) = split(mul(p, q) - mul(r, s));
        (mul(z, m1), mul(z, m0))
    };
    let (ah, al) = row(az, bx, cy, cx, by);
    let (bh, bl) = row(bz, cx, ay, ax, cy);
    let (ch, cl) = row(cz, ax, by, bx, ay);
    let low = al + bl + cl;
    let high = ah + bh + ch + (low >> 62);
    Some(high.cmp(&0).then((low & LOW).cmp(&0)))
}

/// [`orient3d`] by the exact path alone.
#[must_use]
pub fn orient3d_exact(a: Point3, b: Point3, c: Point3, d: Point3) -> Ordering {
    let diff = |p: Point3| {
        (
            X::difference(p.x, d.x),
            X::difference(p.y, d.y),
            X::difference(p.z, d.z),
        )
    };
    let ((adx, ady, adz), (bdx, bdy, bdz), (cdx, cdy, cdz)) = (diff(a), diff(b), diff(c));
    let cross = |px: &X, py: &X, qx: &X, qy: &X| px.mul(qy).sub(&qx.mul(py));
    let det = adz
        .mul(&cross(&bdx, &bdy, &cdx, &cdy))
        .add(&bdz.mul(&cross(&cdx, &cdy, &adx, &ady)))
        .add(&cdz.mul(&cross(&adx, &ady, &bdx, &bdy)));
    sign(&det)
}

/// The sign of `(b - a) · v`: whether `b` lies ahead of `a` along `v` (`Greater`), behind it
/// (`Less`) or on the plane through `a` normal to `v` (`Equal`, also when `v` is zero).
/// Exact: a float filter first (its bound covers the rounding of the differences, the
/// products and the sum, and is skipped below [`FILTER_FLOOR`] or past overflow), then the
/// dot product in the crate's expansions.
#[must_use]
pub fn dot_sign(a: Point3, b: Point3, v: Vec3) -> Ordering {
    let (dx, dy, dz) = (b.x - a.x, b.y - a.y, b.z - a.z);
    let (px, py, pz) = (dx * v.x, dy * v.y, dz * v.z);
    let dot = px + py + pz;
    let permanent = px.abs() + py.abs() + pz.abs();
    let bound = (4.0 + 32.0 * EPS) * EPS * permanent;
    if permanent >= FILTER_FLOOR && permanent.is_finite() {
        if dot > bound {
            return Ordering::Greater;
        }
        if -dot > bound {
            return Ordering::Less;
        }
    }
    let term = |q: f64, p: f64, w: f64| X::difference(q, p).mul(&X::of(w));
    sign(
        &term(b.x, a.x, v.x)
            .add(&term(b.y, a.y, v.y))
            .add(&term(b.z, a.z, v.z)),
    )
}

/// Exact sign of `(a - origin) · (b - origin)` for finite points. A right
/// angle or a zero arm gives `Equal`, an acute angle gives `Greater`.
/// Forming a rounded direction before calling [`dot_sign`] can lose the
/// sign even when the dot product with that rounded vector is exact.
#[must_use]
pub fn angle_dot_sign(origin: Point3, a: Point3, b: Point3) -> Ordering {
    let (x, dx) = two_sum(b.x, -origin.x);
    let (y, dy) = two_sum(b.y, -origin.y);
    let (z, dz) = two_sum(b.z, -origin.z);
    if dx == 0. && dy == 0. && dz == 0. {
        return dot_sign(origin, a, Vec3::new(x, y, z));
    }
    let term = |o, p, q| X::difference(p, o).mul(&X::difference(q, o));
    sign(
        &term(origin.x, a.x, b.x)
            .add(&term(origin.y, a.y, b.y))
            .add(&term(origin.z, a.z, b.z)),
    )
}

/// Exact sign of `(numerator - weight * origin) · (b - origin)` for finite inputs.
/// For positive weight this is the sign of [`angle_dot_sign`] with first
/// endpoint `numerator / weight`, without rounding that quotient or the
/// translated numerator. A zero arm gives `Equal`.
#[must_use]
pub fn homogeneous_angle_dot_sign(
    origin: Point3,
    numerator: Point3,
    weight: f64,
    b: Point3,
) -> Ordering {
    if weight.to_bits() == 1_f64.to_bits() {
        return angle_dot_sign(origin, numerator, b);
    }
    let r = X::of(weight);
    let term = |o, h, q| X::of(h).sub(&r.mul(&X::of(o))).mul(&X::difference(q, o));
    sign(
        &term(origin.x, numerator.x, b.x)
            .add(&term(origin.y, numerator.y, b.y))
            .add(&term(origin.z, numerator.z, b.z)),
    )
}

/// Whether `(b - a) × v` is exactly zero: `b - a` parallel to `v` (or either zero). Exact:
/// a component whose float value clears its rounding bound proves `false` at once; the
/// rest are decided in the crate's expansions.
#[must_use]
pub fn cross_is_zero(a: Point3, b: Point3, v: Vec3) -> bool {
    let d = [b.x - a.x, b.y - a.y, b.z - a.z];
    let w = [v.x, v.y, v.z];
    let pairs = [(1_usize, 2_usize), (2, 0), (0, 1)];
    for &(i, j) in &pairs {
        let (Some(&di), Some(&dj), Some(&wi), Some(&wj)) = (d.get(i), d.get(j), w.get(i), w.get(j))
        else {
            continue;
        };
        let (p, q) = (di * wj, dj * wi);
        let permanent = p.abs() + q.abs();
        let bound = (3.0 + 24.0 * EPS) * EPS * permanent;
        if permanent >= FILTER_FLOOR && permanent.is_finite() && (p - q).abs() > bound {
            return false;
        }
    }
    let (ad, bd) = ([a.x, a.y, a.z], [b.x, b.y, b.z]);
    pairs.iter().all(|&(i, j)| {
        let at = |s: &[f64; 3], k: usize| s.get(k).copied().unwrap_or(0.0);
        let di = X::difference(at(&bd, i), at(&ad, i));
        let dj = X::difference(at(&bd, j), at(&ad, j));
        di.mul(&X::of(at(&w, j)))
            .sub(&dj.mul(&X::of(at(&w, i))))
            .sign()
            == 0
    })
}

fn sign(x: &X) -> Ordering {
    x.sign().cmp(&0)
}

/// The power of two for [`whole`]: it brings the largest of `v` to a size from `2^59` up to
/// `2^60`, or less where that is not possible with a finite power.
fn scale_of(v: &[f64]) -> f64 {
    const TOP: u64 = 59;
    let most = v
        .iter()
        .fold(TOP << 52, |m, x| m.max(x.to_bits() & (0x7ff << 52)));
    f64::from_bits(((2 * 1023 + TOP) << 52) - most)
}

/// `x * scale` where it is a whole number, for a `scale` from [`scale_of`]: exact, and below
/// `2^60` in size. A product that is not a whole number, that underflows or that is not finite
/// gives `None`.
#[allow(clippy::cast_possible_truncation, clippy::cast_precision_loss)]
fn whole(x: f64, scale: f64) -> Option<i64> {
    let w = x * scale;
    let n = w as i64;
    (n as f64 == w && (n != 0 || x == 0.0)).then_some(n)
}

/// The 62 low bits.
const LOW: i128 = (1 << 62) - 1;

/// `(high, low)` with `m = high * 2^62 + low` and `0 <= low < 2^62`. In the whole-number
/// stages `m` is a sum of two products of differences, below `2^123` in size.
#[allow(clippy::cast_possible_truncation)]
fn split(m: i128) -> (i64, i64) {
    ((m >> 62) as i64, (m & LOW) as i64)
}

fn mul(a: i64, b: i64) -> i128 {
    i128::from(a) * i128::from(b)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::float_cmp)]
    use super::*;
    use scx_base::hash::Rng;

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    /// `2^k` for a normal double.
    fn pow2(k: i32) -> f64 {
        f64::from_bits(((1023 + k) as u64) << 52)
    }

    /// The sign of a double, zero of either sign `Equal`.
    fn sgn(v: f64) -> Ordering {
        (v > 0.0).cmp(&(v < 0.0))
    }

    #[test]
    fn infinitesimal_orientation_breaks_only_ties() {
        let o = p(0., 0.);
        let x = p(1., 0.);
        let y = p(0., 1.);
        assert_eq!(orient2d_perturbed(o, x, o), Ordering::Greater);
        assert_eq!(orient2d_perturbed(o, y, y), Ordering::Less);
        assert_eq!(orient2d_perturbed(o, o, x), Ordering::Equal);
        assert_eq!(orient2d_perturbed(o, p(-0., -0.), x), Ordering::Equal);
        let q = p(0.5, 0.5);
        assert_eq!(orient2d_perturbed(x, y, q), Ordering::Less);
        assert_eq!(orient2d_perturbed(y, x, q), Ordering::Greater);
        assert_eq!(
            orient2d_perturbed(o, x, p(0., -f64::from_bits(1))),
            Ordering::Less
        );
    }

    #[test]
    fn orientation_signs() {
        let (a, b) = (p(0.0, 0.0), p(1.0, 0.0));
        assert_eq!(orient2d(a, b, p(0.5, 1.0)), Ordering::Greater);
        assert_eq!(orient2d(a, b, p(0.5, -1.0)), Ordering::Less);
        assert_eq!(orient2d(a, b, p(7.0, 0.0)), Ordering::Equal);
    }

    #[test]
    fn orientation_is_exact_on_the_classic_near_collinear_grid() {
        // Shewchuk's figure: points near (0.5, 0.5) on a grid of ulps, against the line
        // through (12, 12) and (24, 24). The float determinant gets many of these wrong.
        let (b, c) = (p(12.0, 12.0), p(24.0, 24.0));
        let ulp = 0.5_f64.next_up() - 0.5;
        for i in 0..64 {
            for j in 0..64 {
                let a = p(0.5 + f64::from(i) * ulp, 0.5 + f64::from(j) * ulp);
                // Exactly the sign of a.y - a.x: b and c lie on y = x, b before c.
                let truth = j.cmp(&i);
                assert_eq!(orient2d(a, b, c), truth, "{i} {j}");
                assert_eq!(orient2d_exact(a, b, c), truth);
            }
        }
    }

    #[test]
    fn orientation_holds_at_extreme_exponents() {
        let tiny = 5e-324;
        assert_eq!(
            orient2d(p(0.0, 0.0), p(tiny, 0.0), p(0.0, tiny)),
            Ordering::Greater
        );
        assert_eq!(
            orient2d(p(0.0, 0.0), p(tiny, tiny), p(2.0 * tiny, 2.0 * tiny)),
            Ordering::Equal
        );
        let big = 1e300;
        assert_eq!(
            orient2d(p(-big, -big), p(big, -big), p(0.0, big)),
            Ordering::Greater
        );
        assert_eq!(
            orient2d(p(-big, 0.0), p(big, 0.0), p(0.0, -tiny)),
            Ordering::Less
        );
    }

    #[test]
    fn grid_cells_and_near_misses_agree_with_the_exact_determinant() {
        for (lo, hi) in [
            (-0.0, 3.25),
            (1.0, 1.0_f64.next_up()),
            (-f64::MAX, f64::MAX),
            (0.0, f64::from_bits(1)),
        ] {
            let corners = [p(lo, -2.), p(hi, -2.), p(hi, 5.), p(lo, 5.)];
            for a in corners {
                for b in corners {
                    for c in corners {
                        for d in corners {
                            // Every permutation and repeated corners too.
                            assert_eq!(incircle(a, b, c, d), Ordering::Equal);
                            let moved = p(d.x, d.y.next_up());
                            assert_eq!(incircle(a, b, c, moved), incircle_exact(a, b, c, moved));
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn incircle_signs_and_cocircular_points() {
        let (a, b, c) = (p(1.0, 0.0), p(0.0, 1.0), p(-1.0, 0.0));
        assert_eq!(incircle(a, b, c, p(0.0, 0.0)), Ordering::Greater);
        assert_eq!(incircle(a, b, c, p(0.0, -1.0)), Ordering::Equal);
        assert_eq!(
            incircle(a, b, c, p(0.0, (-1.0_f64).next_down())),
            Ordering::Less
        );
        assert_eq!(incircle(c, b, a, p(0.0, 0.0)), Ordering::Less);
        // A unit square's corners, shifted far off: exactly cocircular.
        let o = 1e6 + 0.125;
        let sq = [p(o, o), p(o + 1.0, o), p(o + 1.0, o + 1.0), p(o, o + 1.0)];
        assert_eq!(incircle(sq[0], sq[1], sq[2], sq[3]), Ordering::Equal);
        let next = p(o, (o + 1.0).next_up());
        assert_eq!(incircle(sq[0], sq[1], sq[2], next), Ordering::Less);
        let prev = p(o, (o + 1.0).next_down());
        assert_eq!(incircle(sq[0], sq[1], sq[2], prev), Ordering::Greater);
    }

    /// Four points on one circle, and the last one moved one ulp to either side.
    #[test]
    fn whole_numbers_decide_a_tie_and_its_neighbours() {
        let (a, b, c) = (p(19.0, 20.0), p(12.0, 19.0), p(13.0, 12.0));
        for x in [20.0_f64.next_down(), 20.0, 20.0_f64.next_up()] {
            let d = p(x, 13.0);
            let want = incircle_exact(a, b, c, d);
            assert_eq!(want == Ordering::Equal, x == 20.0);
            assert_eq!(incircle_whole(a, b, c, d), Some(want));
        }
    }

    /// Determinants of 1 and 2 with a coordinate of `2^59`: only the low bits hold the sign.
    #[test]
    fn whole_numbers_keep_the_low_bits_of_a_determinant() {
        let far = pow2(59);
        for (y, want) in [
            (1.0, Ordering::Less),
            (0.0, Ordering::Equal),
            (-1.0, Ordering::Greater),
        ] {
            let got = incircle_whole(p(1.0, 0.0), p(2.0, 0.0), p(far, y), p(0.0, 0.0));
            assert_eq!(got, Some(want));
            let (a, b, o) = (q3(1.0, 0.0, 0.0), q3(0.0, 1.0, 0.0), q3(0.0, 0.0, 0.0));
            assert_eq!(orient3d_whole(b, a, q3(far, 0.0, y), o), Some(want));
            assert_eq!(
                orient2d_whole(p(far, y), p(1.0, 0.0), p(0.0, 0.0)),
                Some(want)
            );
        }
    }

    #[test]
    fn a_whole_number_is_exact_or_refused() {
        let scale = scale_of(&[1.5, -3.0]);
        assert_eq!(scale, pow2(58));
        assert_eq!(whole(-3.0, scale), Some(-3 << 58));
        assert_eq!(whole(pow2(-58), scale), Some(1));
        assert_eq!(whole(pow2(-59), scale), None);
        assert_eq!(whole(-0.0, scale), Some(0));
        // A product that underflows to zero is not zero.
        let large = scale_of(&[f64::MAX]);
        assert_eq!(whole(f64::MAX, large), Some(((1 << 53) - 1) << 7));
        assert_eq!(whole(f64::MIN_POSITIVE, large), None);
        assert_eq!(whole(f64::from_bits(1), large), None);
        // The scale stays finite for small values.
        let small = scale_of(&[f64::from_bits(1), 0.0]);
        assert_eq!(small, pow2(1023));
        assert_eq!(whole(f64::from_bits(1), small), None);
        assert_eq!(whole(pow2(-1000), small), Some(1 << 23));
        for bad in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            assert_eq!(whole(bad, scale_of(&[bad, 1.0])), None);
        }
    }

    /// Whole numbers up to the largest size, where the partial sums are the largest too, and
    /// coordinates of each spread around the limit of 60 places.
    #[test]
    fn whole_numbers_agree_with_the_exact_path_up_to_their_limit() {
        let mut rng = Rng::new(0x0060_b175);
        let mut fits = [0_usize; 3];
        for k in 0..20_000_i32 {
            let unit = pow2(k % 1900 - 950);
            let mut g = || {
                let most = if rng.next_f64() < 0.5 {
                    1.0
                } else {
                    rng.next_f64()
                };
                // From 53 bits at the top down to a last bit that is 62 places below it.
                let size = pow2(-((rng.next_u64() % 10) as i32));
                let v = most.next_down() * size * unit;
                if rng.next_f64() < 0.5 { v } else { -v }
            };
            let q: [Point3; 4] = [0; 4].map(|_| q3(g(), g(), g()));
            let [a, b, c, d] = q.map(|q| p(q.x, q.y));
            let answers = [
                (orient2d_whole(a, b, c), orient2d_exact(a, b, c)),
                (incircle_whole(a, b, c, d), incircle_exact(a, b, c, d)),
                (
                    orient3d_whole(q[0], q[1], q[2], q[3]),
                    orient3d_exact(q[0], q[1], q[2], q[3]),
                ),
            ];
            for ((got, want), n) in answers.into_iter().zip(&mut fits) {
                assert!(got.is_none_or(|got| got == want), "{q:?}");
                *n += usize::from(got.is_some());
            }
        }
        assert!(fits.iter().all(|n| (2_000..18_000).contains(n)), "{fits:?}");
    }

    #[test]
    fn the_filter_agrees_with_the_exact_path() {
        let mut rng = Rng::new(0x5eed_7e55);
        for k in 0..20_000 {
            // Some well spread, some on a lattice of near-degenerate points.
            let q = |rng: &mut Rng| {
                if k % 2 == 0 {
                    p(rng.next_signed_unit(), rng.next_signed_unit())
                } else {
                    let s = 1.0 / 1024.0;
                    p(
                        (rng.next_f64() * 8.0).floor() * s,
                        (rng.next_f64() * 8.0).floor() * s,
                    )
                }
            };
            let (a, b, c, d) = (q(&mut rng), q(&mut rng), q(&mut rng), q(&mut rng));
            assert_eq!(orient2d(a, b, c), orient2d_exact(a, b, c));
            assert_eq!(incircle(a, b, c, d), incircle_exact(a, b, c, d));
        }
    }

    #[test]
    fn the_adaptive_stages_agree_with_the_exact_path_near_degeneracy() {
        // Points rounded onto a circle and a line about the origin: the float determinants
        // are noise and the differences inexact, so the exact stages decide.
        let mut rng = Rng::new(0xc1c1e);
        let (cx, cy, r) = (0.3, -0.7, 50.0);
        let on_circle = |t: f64| p(cx + r * crate::fmath::cos(t), cy + r * crate::fmath::sin(t));
        for _ in 0..20_000 {
            let mut t = || rng.next_f64() * core::f64::consts::TAU;
            let (a, b, c, d) = (
                on_circle(t()),
                on_circle(t()),
                on_circle(t()),
                on_circle(t()),
            );
            assert_eq!(incircle(a, b, c, d), incircle_exact(a, b, c, d));
            let (u, v) = (rng.next_signed_unit(), rng.next_signed_unit());
            let on_line = |s: f64| p(cx + s * 3.0, cy - s * 7.0);
            let (a, b, c) = (on_line(u), on_line(v), on_line(u * v));
            assert_eq!(orient2d(a, b, c), orient2d_exact(a, b, c));
            let tiny = p(a.x * 1e-70, a.y * 1e-70);
            assert_eq!(orient2d(tiny, b, c), orient2d_exact(tiny, b, c));
        }
    }

    #[test]
    fn the_predicates_are_invariant_under_cyclic_order_and_flip_sign_on_a_swap() {
        let mut rng = Rng::new(17);
        for _ in 0..2_000 {
            let s = 1.0 / 16.0;
            let mut q = || {
                p(
                    (rng.next_f64() * 4.0).floor() * s,
                    (rng.next_f64() * 4.0).floor() * s,
                )
            };
            let (a, b, c, d) = (q(), q(), q(), q());
            assert_eq!(orient2d(a, b, c), orient2d(b, c, a));
            assert_eq!(orient2d(a, b, c), orient2d(b, a, c).reverse());
            assert_eq!(incircle(a, b, c, d), incircle(b, c, a, d));
            assert_eq!(incircle(a, b, c, d), incircle(b, a, c, d).reverse());
        }
    }

    fn q3(x: f64, y: f64, z: f64) -> Point3 {
        Point3 { x, y, z }
    }

    /// Lattice points `k * 2^-30` with `|k| < 2^35`. A combination below of up to 17 of
    /// them stays below `2^40`, so the differences are below `2^41` and a determinant below
    /// `2^126` in units of `2^-90`: `i128` holds it exactly.
    fn lattice(rng: &mut Rng) -> [i64; 3] {
        let k = |rng: &mut Rng| (rng.next_u64() >> 28) as i64 - (1_i64 << 35);
        [k(rng), k(rng), k(rng)]
    }

    fn at(k: [i64; 3]) -> Point3 {
        let s = 1.0 / f64::from(1_u32 << 30);
        q3(k[0] as f64 * s, k[1] as f64 * s, k[2] as f64 * s)
    }

    /// The exact sign of the orientation determinant of lattice points, in `i128`.
    fn truth(a: [i64; 3], b: [i64; 3], c: [i64; 3], d: [i64; 3]) -> Ordering {
        let r = |p: [i64; 3]| [0, 1, 2].map(|i| i128::from(p[i]) - i128::from(d[i]));
        let ([ax, ay, az], [bx, by, bz], [cx, cy, cz]) = (r(a), r(b), r(c));
        let det = az * (bx * cy - cx * by) + bz * (cx * ay - ax * cy) + cz * (ax * by - bx * ay);
        det.cmp(&0)
    }

    #[test]
    fn orient3d_signs_follow_shewchuks_convention() {
        let (a, b, c) = (q3(0.0, 0.0, 0.0), q3(1.0, 0.0, 0.0), q3(0.0, 1.0, 0.0));
        assert_eq!(orient3d(a, b, c, q3(0.2, 0.2, -1.0)), Ordering::Greater);
        assert_eq!(orient3d(a, b, c, q3(0.2, 0.2, 1.0)), Ordering::Less);
        assert_eq!(orient3d(a, b, c, q3(5.0, -3.0, 0.0)), Ordering::Equal);
        assert_eq!(
            orient3d_exact(a, b, c, q3(0.2, 0.2, -1.0)),
            Ordering::Greater
        );
    }

    #[test]
    fn orient3d_matches_exact_integers_on_random_and_degenerate_lattices() {
        let mut rng = Rng::new(0x03d0_7e57);
        let mut seen = [0_usize; 3];
        for k in 0..20_000 {
            let (a, b, c) = (lattice(&mut rng), lattice(&mut rng), lattice(&mut rng));
            let d = if k % 2 == 0 {
                lattice(&mut rng)
            } else {
                // On the plane through a, b, c (an integer combination), and for half of
                // these nudged by at most one lattice step along each axis.
                let mut small = |n: u64| (rng.next_u64() % n) as i64;
                let (s, t) = (small(5) - 2, small(5) - 2);
                let nudge = if k % 4 == 1 {
                    [0; 3]
                } else {
                    [small(3) - 1, small(3) - 1, small(3) - 1]
                };
                let mut d = a;
                for (((v, bi), ci), ni) in d.iter_mut().zip(b).zip(c).zip(nudge) {
                    let ai = *v;
                    *v = ai + s * (bi - ai) + t * (ci - ai) + ni;
                }
                d
            };
            let want = truth(a, b, c, d);
            let (pa, pb, pc, pd) = (at(a), at(b), at(c), at(d));
            assert_eq!(orient3d(pa, pb, pc, pd), want, "{a:?} {b:?} {c:?} {d:?}");
            assert_eq!(orient3d_exact(pa, pb, pc, pd), want);
            if let Some(n) = seen.get_mut(usize::from((want as i8 + 1) as u8)) {
                *n += 1;
            }
        }
        assert!(seen.iter().all(|&n| n > 100), "{seen:?}");
    }

    #[test]
    fn orient3d_is_exact_near_coplanar_points_off_the_lattice() {
        // Points rounded onto the plane x + 2y - 3z = 1 far from the origin: the float
        // determinant is noise, the differences inexact, so the exact stages decide.
        let mut rng = Rng::new(0x9_1a4e);
        let on = |u: f64, v: f64| q3(1e3 + u, 1e3 + v, (1e3 + u + 2.0 * (1e3 + v) - 1.0) / 3.0);
        for _ in 0..20_000 {
            let mut t = || rng.next_signed_unit() * 10.0;
            let (a, b, c, d) = (on(t(), t()), on(t(), t()), on(t(), t()), on(t(), t()));
            assert_eq!(orient3d(a, b, c, d), orient3d_exact(a, b, c, d));
            let up = q3(d.x, d.y, d.z.next_up());
            assert_eq!(orient3d(a, b, c, up), orient3d_exact(a, b, c, up));
            let tiny = q3(a.x * 1e-70, a.y * 1e-70, a.z * 1e-70);
            assert_eq!(orient3d(tiny, b, c, d), orient3d_exact(tiny, b, c, d));
        }
    }

    #[test]
    fn orient3d_holds_at_extreme_exponents_and_under_permutation() {
        let tiny = 5e-324;
        let o = q3(0.0, 0.0, 0.0);
        let (x, y, z) = (q3(tiny, 0.0, 0.0), q3(0.0, tiny, 0.0), q3(0.0, 0.0, tiny));
        assert_eq!(orient3d(x, y, o, z), Ordering::Less);
        assert_eq!(orient3d(x, y, o, q3(tiny, tiny, 0.0)), Ordering::Equal);
        let big = 1e300;
        let (bx, by, bz) = (q3(big, 0.0, 0.0), q3(0.0, big, 0.0), q3(0.0, 0.0, -big));
        assert_eq!(orient3d(bx, by, o, bz), Ordering::Greater);
        let mut rng = Rng::new(31);
        for _ in 0..2_000 {
            let mut q = || {
                let mut g = || (rng.next_f64() * 4.0).floor() / 16.0;
                q3(g(), g(), g())
            };
            let (a, b, c, d) = (q(), q(), q(), q());
            let s = orient3d(a, b, c, d);
            assert_eq!(s, orient3d(b, c, a, d));
            assert_eq!(s, orient3d(b, a, c, d).reverse());
            assert_eq!(s, orient3d(a, b, d, c).reverse());
        }
    }

    /// The pin's `orientation_filters_match_expansions` and
    /// `orientation_extremes_fall_back_and_duplicates_are_zero` (`mesh_reduce/collision.rs`),
    /// ported to `orient3d` (whose sign is the pin's `orient3`'s reversed: its rows are
    /// `a - d, b - d, c - d`, the pin's `b - a, c - a, d - a`).
    #[test]
    fn orient3d_ports_the_pins_orient3_tests() {
        let mut state = 0x1234_5678_9abc_def0_u64;
        let mut next = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            f64::from((state >> 32) as i32) / 1.0e8
        };
        for _ in 0..1000 {
            let a = q3(next(), next(), next());
            let b = q3(next(), next(), next());
            let c = q3(next(), next(), next());
            let d = q3(next(), next(), next());
            assert_eq!(orient3d(a, b, c, d), orient3d_exact(a, b, c, d));
        }
        let (a, b) = (q3(0.0, 0.0, 0.0), q3(1.0, 1.0, 0.0));
        let c = q3(2.0, 2.0 + f64::EPSILON * 2.0, 0.0);
        let d = q3(1.0, 1.0, f64::EPSILON);
        assert_eq!(orient3d(a, b, c, d), orient3d_exact(a, b, c, d));
        assert_ne!(orient3d(a, b, c, d), Ordering::Equal);
        let e = q3(3.0, 3.0, 0.0);
        assert_eq!(orient3d(a, b, c, e), orient3d_exact(a, b, c, e));
        assert_eq!(orient3d(a, b, c, e), Ordering::Equal);
        for scale in [1.0e-200, 1.0e200] {
            let b = q3(scale, 0.0, 0.0);
            let c = q3(0.0, scale, 0.0);
            let d = q3(0.0, 0.0, scale);
            assert_eq!(orient3d(a, b, c, d), orient3d_exact(a, b, c, d));
            // The pin's orient3 is +1 here; reversed, as above.
            assert_eq!(orient3d(a, b, c, d), Ordering::Less);
            assert_eq!(orient3d(a, b, c, b), Ordering::Equal);
        }
    }

    /// The exact `(b - a) · v` and `(b - a) × v` of lattice points, in `i128` (units of
    /// `2^-60`).
    fn dot_cross_truth(a: [i64; 3], b: [i64; 3], v: [i64; 3]) -> (Ordering, bool) {
        let d = [0, 1, 2].map(|i| i128::from(b[i]) - i128::from(a[i]));
        let w = v.map(i128::from);
        let dot = d[0] * w[0] + d[1] * w[1] + d[2] * w[2];
        let cross = [
            d[1] * w[2] - d[2] * w[1],
            d[2] * w[0] - d[0] * w[2],
            d[0] * w[1] - d[1] * w[0],
        ];
        (dot.cmp(&0), cross == [0; 3])
    }

    #[test]
    fn homogeneous_angles_match_integer_products() {
        let mut rng = Rng::new(0x51a9e);
        for _ in 0..10_000 {
            let (o, h, b) = (lattice(&mut rng), lattice(&mut rng), lattice(&mut rng));
            let r = lattice(&mut rng)[0];
            // Each term is below 2^107 in units of 2^-60.
            let dot = (0..3)
                .map(|i| {
                    (i128::from(h[i]) - i128::from(r) * i128::from(o[i])) * i128::from(b[i] - o[i])
                })
                .sum::<i128>();
            assert_eq!(
                homogeneous_angle_dot_sign(at(o), at(h), r as f64, at(b)),
                dot.cmp(&0)
            );
        }
    }

    #[test]
    fn homogeneous_angles_keep_product_residuals_and_extreme_exponents() {
        let x = |a| q3(a, 0., 0.);
        // Both 1/10 and 10 * 0.1 round to an apparent tie.
        let check = |b| homogeneous_angle_dot_sign(x(0.1), x(1.), 10., x(b));
        assert_eq!(check(0.), Ordering::Greater);
        assert_eq!(check(0.1), Ordering::Equal);
        assert_eq!(check(1.), Ordering::Less);
        let tiny = f64::from_bits(1);
        assert_eq!(
            homogeneous_angle_dot_sign(x(tiny), x(0.), tiny, x(0.)),
            Ordering::Greater
        );
        let m = f64::MAX;
        // The first two products overflow in binary64 and cancel exactly.
        let o = q3(m / 2., m / 2., 0.);
        let b = q3(m, 0., tiny);
        for z in [-tiny, 0., tiny] {
            assert_eq!(homogeneous_angle_dot_sign(o, q3(0., 0., z), m, b), sgn(z));
        }
    }

    #[test]
    fn both_arms_of_an_angle_keep_their_subtraction_residuals() {
        let mut rng = Rng::new(0xa461e);
        for _ in 0..10_000 {
            let (o, a, b) = (lattice(&mut rng), lattice(&mut rng), lattice(&mut rng));
            let v = [0, 1, 2].map(|i| b[i] - o[i]);
            assert_eq!(
                angle_dot_sign(at(o), at(a), at(b)),
                dot_cross_truth(o, a, v).0
            );
        }
        let (o, a) = (q3(1., 0., 0.), q3(2., 1., 0.));
        let tiny = f64::from_bits(1);
        for t in [-tiny, 0., tiny] {
            let b = q3(t, 1., 0.);
            assert_eq!(dot_sign(o, a, b - o), Ordering::Equal);
            assert_eq!(angle_dot_sign(o, a, b), sgn(t));
            assert_eq!(angle_dot_sign(o, b, a), sgn(t));
        }
        let far = q3(-f64::MAX, 0., 0.);
        assert_eq!(angle_dot_sign(o, o, far), Ordering::Equal);
        assert_eq!(
            angle_dot_sign(far, o, q3(f64::MAX, 0., 0.)),
            Ordering::Greater
        );
    }

    #[test]
    fn dot_sign_and_cross_is_zero_are_exact_on_lattices_and_near_degeneracy() {
        let mut rng = Rng::new(0xd07);
        for round in 0..20_000 {
            let (a, mut b, v) = (lattice(&mut rng), lattice(&mut rng), lattice(&mut rng));
            if round % 3 == 1 {
                // b - a square to v, then nudged by one lattice unit.
                let (vx, vy) = (v[0] >> 20, v[1] >> 20);
                b = [a[0] + vy, a[1] - vx, a[2] + (rng.next_u64() % 3) as i64 - 1];
                let vv = [vx, vy, (rng.next_u64() % 3) as i64 - 1];
                let (want, par) = dot_cross_truth(a, b, vv);
                let vec = Vec3::new(vv[0] as f64, vv[1] as f64, vv[2] as f64);
                assert_eq!(dot_sign(at(a), at(b), vec), want);
                assert_eq!(cross_is_zero(at(a), at(b), vec), par);
                continue;
            }
            if round % 3 == 2 {
                // b - a parallel to v, then perhaps nudged.
                let k = (rng.next_u64() % 7) as i64 - 3;
                let small = v.map(|x| x >> 12);
                let nudge = (rng.next_u64() % 2) as i64;
                b = [
                    a[0] + k * small[0] + nudge,
                    a[1] + k * small[1],
                    a[2] + k * small[2],
                ];
                let vec = Vec3::new(small[0] as f64, small[1] as f64, small[2] as f64);
                let (want, par) = dot_cross_truth(a, b, small);
                assert_eq!(dot_sign(at(a), at(b), vec), want);
                assert_eq!(
                    cross_is_zero(at(a), at(b), vec),
                    par,
                    "{a:?} {b:?} {small:?}"
                );
                continue;
            }
            let vec = Vec3::new(v[0] as f64, v[1] as f64, v[2] as f64);
            let (want, par) = dot_cross_truth(a, b, v);
            assert_eq!(dot_sign(at(a), at(b), vec), want);
            assert_eq!(cross_is_zero(at(a), at(b), vec), par);
        }
        // Extreme exponents, where the float filter is skipped.
        let tiny = q3(1e-300, -2e-300, 3e-300);
        let o = q3(0.0, 0.0, 0.0);
        assert_eq!(
            dot_sign(o, tiny, Vec3::new(1e-300, 1e-300, 1e-300)),
            Ordering::Greater
        );
        assert_eq!(
            dot_sign(o, tiny, Vec3::new(2e-300, 1e-300, 0.0)),
            Ordering::Equal
        );
        let fine = q3(1e-300, -2e-300, 4e-300);
        assert!(cross_is_zero(o, fine, Vec3::new(-1e300, 2e300, -4e300)));
        let off = f64::from_bits((-4e300_f64).to_bits() + 1);
        assert!(!cross_is_zero(o, fine, Vec3::new(-1e300, 2e300, off)));
        assert!(cross_is_zero(o, o, Vec3::new(1.0, 2.0, 3.0)));
        assert!(cross_is_zero(o, tiny, Vec3::new(0.0, 0.0, 0.0)));
        assert_eq!(dot_sign(o, o, Vec3::new(1.0, 2.0, 3.0)), Ordering::Equal);
    }

    #[test]
    fn a_tiny_product_can_decide_the_sign_after_scaling() {
        let pow = |e| crate::fmath::powi(2.0, e);
        let s = pow(-600);
        // s*s rounds to zero. The first term is 2^-400, larger than
        // the negative third term -2^-600. The second is positive.
        let (a, b, c, d) = (p(0.0, pow(400)), p(s, 0.0), p(pow(-200), s), p(0.0, 0.0));
        assert_eq!(incircle_exact(a, b, c, d), Ordering::Greater);
        assert_eq!(incircle(a, b, c, d), Ordering::Greater);
        assert_eq!(incircle(a, c, b, d), Ordering::Less);

        // The determinant is 2^700 * s*s - s = 2^-500 - 2^-600.
        let a = q3(0.0, 1.0, pow(700));
        let b = q3(s, 0.0, 0.0);
        let c = q3(0.0, s, 1.0);
        let d = q3(0.0, 0.0, 0.0);
        assert_eq!(orient3d_exact(a, b, c, d), Ordering::Greater);
        assert_eq!(orient3d(a, b, c, d), Ordering::Greater);
        assert_eq!(orient3d(a, c, b, d), Ordering::Less);
    }
}
