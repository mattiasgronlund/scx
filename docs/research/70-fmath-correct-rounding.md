# 70 - Correct rounding in `fmath`: the design and the error bounds

Written for solidcorex, 2026-11-27. **Status: done, for review.** This note covers the branch that
makes every `scx_num::fmath` function correctly rounded (round to nearest, ties to even). Before
it, `tests/fmath_worst.rs` (research 69, N1) found 3,174 misrounded results among CORE-MATH's
worst cases, and `powf` misrounded exact halfway points. After it, every count is 0, and the test
pins them there.

The proofs live in the code, on the constant each one justifies. This note gives the design, the
table of bounds with what was observed against them, and the arguments that are not about error
bounds: exactness and halfway points.

## 1. Sources

- A. Ziv, "Fast evaluation of elementary mathematical functions with correctly rounded last bit",
  ACM TOMS 17(3), 1991. The strategy: evaluate, test, evaluate more precisely.
- F. de Dinechin, C. Lauter, J.-M. Muller, "Fast and correctly rounded logarithms in
  double-precision", RAIRO-ITA 41, 2007, and the CRlibm documentation. The test
  `hi + fl(lo e) == hi` and its constant. `dd::rounds_to_hi` derives the constant afresh.
- J.-M. Muller et al., *Handbook of Floating-Point Arithmetic*, 2nd ed., 2018. Double-double
  error bounds, and Lindemann's theorem as used for exactness (§5).
- A. Sibidanov, P. Zimmermann, S. Glondu, "The CORE-MATH Project", ARITH 2022, and the project's
  code and `.wc` files (MIT). The overall shape: a fast double-double phase with a proven bound,
  then an accurate phase. The worst cases come from there too. No CORE-MATH code was copied: the
  polynomials, tables and reductions are `fmath`'s own, from before this branch.

## 2. Design

Each function takes up to three phases. Each phase ends in a rounding test with a proven radius.

1. **Fast.** This is the existing double-double evaluation, unchanged except that its low word is
   now kept. The rare paths of `cos`, `sin` and `tan` first run a plain-double kernel and test it.
2. **Precise** (trigonometric, inverse trigonometric). A tighter double-double: a longer
   series, or the series tail carried in double-double. It runs at under 2% of calls.
3. **Accurate** (`accurate.rs`, on `big.rs`). The value recomputed in `Big`, a binary float with
   1 to 8 limbs of 64 bits, using integer arithmetic only. Each operation truncates toward zero,
   so its relative error is under `2^(1 - 64p)`. `ziv` runs a ladder of precisions (128, then 512
   bits; `pow` starts at 192, §4.6). It rounds at the first precision whose ball
   (`2^(C - 1 - 64p)`, `C = 48`) rounds to one double. Exact and halfway results are decided
   apart from the ladder (§5).

The tests, in `dd.rs`:

- `rounds_to_hi(hi, lo, e)`: Ziv's test, three operations, for a relative radius. It is proved
  for `eps < 2^-54 (1 - (1 + 2^-53)/e)`.
- `round_or(hi, lo, r, acc)`: `rounds_to_hi` with `e = 1 + 2^54 r`, for `r <= 2^-56`. When that
  fails it tries `round_ball`: whether both ends of `hi + lo ± r|hi|` round to the same double.
  The ball is a little sharper. Only after both fail does it call `acc`.
- `round_ball_or(hi, lo, err, acc)`: the ball test alone, for an absolute radius.
- `round_scaled_or(hi, lo, r, k, acc)`: tests the unscaled pair, then rounds `(hi + lo) 2^k` once.
  That covers subnormal and overflowing results. When the unscaled test fails, or the scaled
  result is subnormal, it tries the ball of the scaled ends (`#[cold]`). It is
  `#[inline(always)]`, which saved 7 instructions on `powf`.

Every radius is at least twice the proven bound, so the tests' own roundings (under `2^-107`
relative) sit inside the margin. A passing test keeps the double the phase computed. Where the old
code was already correct, the bits are the same; no pinned hash changed (§7).

## 3. Determinism

The branch adds only `+ - * /`, `sqrt`, the `eft` transformations and integer arithmetic, so it
gives the same bits on every IEEE target. `big.rs` uses `u64`/`u128` limbs and an `i64` exponent,
so nothing overflows on the way. Which phase decides an input depends only on the input. The
golden hashes (`fmath_pin`, `xplat_pin`) pass unchanged on x86_64, and under wasmtime on
`wasm32-wasip1`.

## 4. Bounds

"Bound" is the proven error of the phase against the true value. "Radius" is what the test
receives (twice the bound, or more). "Seen" is the largest error a probe measured against
`scx_testkit::mp` on random and worst-case inputs, where one was run. All values are relative
unless marked absolute.

### 4.1 `exp`, `exp2`, `sinh`, `cosh`, `tanh`

| path | bound | radius |
|---|---|---|
| `exp_core`, `exp_reduced` | `2^-68` | `2^-67` (`EXP_ERR`) |
| `sinh`/`tanh` series, `|a|` small | `2^-68`, `2^-67` | `2^-67`, `2^-66` |
| `cosh` through `e^a` | `2^-68` | `2^-67` |
| `sinh`, `tanh` through `e^a` | `2^-68` of `e^a`, absolute | ball, times the cancellation (`coth a < 8.1`, `2q/tanh a < 7.1`), plus `2^-99` |

`sinh` and `tanh` state their error absolutely. The cost of cancellation then shows up as a
fallback only where it happens.

**12-25: `exp` has a fast path of its own.** It is that of `exp_rn` in Fushimi
(<https://github.com/mattiasgronlund/fushimi>, commit `2a14f1be`): the reduction
`x = k ln(2)/4096 + r`, two tables of 64 entries (the second is every other entry of `EXP2_J`),
a polynomial of degree 4, and a direct test of `lo` against half a gap less `2^-68`.

- **What is proved.** `fast_exp_near_correct` in Fushimi's `rocq/theories/FastExp.v`: a value that
  this path returns for a finite `x` is `e^x` rounded to nearest. The proof is about a
  transcription of Fushimi's Rust, which a reader compares with the code. It does not cover the
  copy here.
- **A second proof, in Rattle.** A copy of `fast_exp`, `round_near` and `exp` in Rattle is proved
  correctly rounded for every `x`. It is in `proofs/`, and `proofs/compare.py` (CI's `lint` job)
  refuses a Rust text that is not the same as the proved one. The proof does not cover three parts
  of the Rust code: the product without an FMA (wasm uses it), the path outside `[-707, 709]`, and
  `exact_exp.rs`. The copy calls Rattle's own `exp_nearest` in place of the last two.
- **What differs.** `fast_exp` counts its steps from `FROM`, not in the low 32 bits, because the
  Rattle proof needs a count that is never negative. The two forms agree on 20 million inputs and
  take the same time, on x86-64 and on wasm. `exp` returns infinity at once
  above 709.7827.., the last `x` with a finite result. Fushimi leaves `(709.7827.., 710)` to its
  slow phase. NaN results are the one quiet NaN.
- **What stays.** `exp_core` serves the rare paths of the hyperbolic functions, of `exp_m1` and of
  `powf`.

**12-25: `exp2` uses the same path.** `by_ln2` gives `x ln(2)` in two parts, within `2^-90`, and
`fast_exp` takes both. Its bound is `3 2^-70`, so the test for `2^-68` has room for that error. The copy
of `exp2` in Rattle is proved as that of `exp` is, and it has the same limits. Outside
`[-1019, 1022]` the Rust code uses `fast_exp_edge`. Where a test fails, `accurate::exp2` decides.

**12-25: the phase after it always decides.** `ziv` returns its last value where 512 bits do not
decide, so no proof can show that `exp` is always correctly rounded. `exact_exp.rs` takes its
place for `exp`. It is the search of `exp_nearest` in Rattle
(<https://github.com/anthropics/rattle>, commit `3237c149`): it compares `e^x` with the points
halfway between doubles, first in 128 bits, then with up to 16,400 limbs. Those are enough for
every `x`, by a bound that Rattle proves without a search for worst cases (`exp_apart`: `e^x` is
no nearer than `2^-1044000` to a double or to such a point). The proofs are about Rattle's code,
not this copy.

- **Cost.** 3 calls in 100,000 reach it. It takes 0.17 to 0.5 us on x86-64 and 1.6 to 4 us on
  wasm, also at the vendored worst cases; `accurate::exp` took over 1 us on x86-64.
  `accurate::exp` stays as the reference of the tests.
- **Rattle's own estimate is not used.** It has 12 fused multiply-adds. Independent calls in
  `[-10, 10]` take 4.9 ns with it and 8.4 ns with the path here on `x86-64-v3`, but 29.8 against
  10.9 ns on the default x86-64 target and 176 against 11.4 ns on wasm.
- **Seen.** The old and the new `exp` agree bit for bit on random inputs over the domain, on
  x86-64, `x86-64-v3` and `wasm32-wasip1`, and on the vendored worst cases; so does the exact
  search on its own. The `exp` row of §6 is of the code before both changes.

**12-26: `sinh`, `cosh`, `sinh_cosh`, `tanh` and `exp_m1` use the same path**, in `hyper_fast.rs`. A copy
in Rattle is proved, with all five functions (`proofs/fmath_exp`). The table above and the first two rows
of §4.2a now hold for the `*_rare` functions in `hyper.rs`. Those take over where the rounding test fails,
and for the arguments that the fast path does not take.

- **The estimate** is `e^a = (h + l) 2^e`, within `3 2^-70` of `2^e`, from `fast_exp`.
- **`sinh`, `cosh`.** `halves` gives `e^a/2` and `e^-a/2`, each as a pair. The second one is a reciprocal
  with one correction, so `(q + m)(h + l)` is within `2^-92` of 1. `joined` adds the two pairs.
- **`tanh`** is `(e^2a - 1)/(e^2a + 1)`, with both parts times `2^-e`. The errors are `40 2^-68` of the first
  part and `3 2^-68` of the second. The quotient is that of `tan`.
- **`exp_m1`** joins `e^x` and -1. The larger one comes first.
- **The bound** is `127 2^-68` of the result for each function, and the test allows for it.
- **The limits.** `|x|` is from `1/32` to 40 (`cosh`: from 0; `tanh`: to 20). Below `1/32` the difference
  loses too many digits.

### 4.2 `ln`, `log2`, `log10`

`split`'s reduced logarithm is within `2^-73.5` absolute plus `2^-100` relative everywhere. In the
two intervals next to 1 (`c = 1`, `|r| < 2^-7`) it is also within `2^-66.5` relative: the series
tail is evaluated to `2^-52.5 |r|^3`. The probe saw `2^-74.7` and `2^-66.95`. The old docs claimed
`2^-70` relative; that is untrue next to 1 and is corrected.

- For `e != 0`, `|h| >= 0.149`, so a relative test at `2^-70.75` covers the absolute bound.
- For `e = 0`, `|h| < 2^-9` gets a relative ball at `2^-65.5`. Elsewhere the ball is
  `abs + 2^-98 |h|`, with `abs` = `2^-72.5`, `2^-71.94` or `2^-73.68` in each function's units.

**12-25: `ln` has a fast path of its own**, `fast_ln`, within `2^-65` relative for every normal `x`
above 0. A copy in Rattle is proved, with `ln` (`proofs/fmath_log`). The text above now holds for
`ln_rare`, which takes over where the test of `fast_ln` fails (1 call in 2,000).

- **The table** has `c` with at most 9 significant bits, after Rattle's. So no step needs a fused
  multiply-add: `m` splits into 24 places and a rest, and both products with `c` are exact.
- **The series** goes to `r^9`, for `|r| < 0.0053`. The half square is exact for the 24 places, and the
  rest of it is below `2^-31`.
- **Next to 1** more logarithms are near a tie. For `x = 1 + d` with `d` below `2^-46`, 6 in 100 are
  within `2^-64` of one, because `d` has few bits. These calls take the rare path.
- **`log2` and `log10`** multiply the pair of `fast_ln` by `1/ln(2)` or `1/ln(10)` in two parts. The pair
  is in fact within `2^-66`, and the product adds less than `2^-98`, so the same test holds. Both are proved
  in the same crate. An exact result, such as `log2(8)`, passes the test.
- **`ln_1p`** (12-26) is `ln(s) + e/s`, with `1 + x = s + e` and the pair of `fast_ln` for `ln(s)`. The next
  term is below `2^-106`, and `|ln(s)|` is above `1/600`, so the same test holds. It is proved in the same
  crate. The path takes `|x|` from `2^-7` to `2^1000`. Below that, the series of `ln_1p_dd` is faster, and
  `ln_1p_rare` has it.
- **`log`** (12-26) divides the pair of `fast_ln` for `x` by that for the base, with the `quotient` of
  `tan`. The two logarithms are within `2^-66` each, and the result is within `2^-64.5`. The rounding test
  has the factor `1 + 129 2^-17`, which allows `2^-64`. It fails for 1 of 1,020 random inputs (19,599 of
  20,000,000). The path takes normal arguments above 0 that are not 1. `fast_log` is proved in the same
  crate. `log_rare` has the old code, and the row of §4.2a holds for it. Rattle's copy does not have that
  code. Its `log_rare` finds the result by comparisons of powers of the base with `x`, up to 4,096 bits. This
  search (`proofs/fmath_exact_log`) is proved too, but for a quotient within a part in `2^1000` of a tie.
- **`asinh`, `acosh`, `atanh`** (12-26, `hyper_inverse.rs`) take one logarithm of a pair `s + e` in the
  same way. All three are proved in the same crate. The rows of §4.2a now hold for their `*_rare` functions.
  - `asinh a` and `acosh a` are `ln(a + sqrt(W))` with `W = a^2 + 1` or `a^2 - 1`. The root is `r + c`, where
    `c` is the rest `W - r^2` divided by `2r`. Its error is below `2^-86`, and `|c| <= 2^-43 r`. The next term
    of the logarithm is below `2^-83`, and the result is above `2^-14`.
  - `asinh` takes `|x|` from `2^-12`, and `acosh` takes `x` from `1 + 2^-10`: nearer to 1, `a^2` is too large
    beside `W`. Both stop at `2^400`.
  - `atanh a` is half of `ln((1 + a)/(1 - a))`. Both sums are exact pairs. The error of the quotient and of
    the next term is below `2^-94`. It takes `|x|` from `2^-7`; below that, the old series is as fast.

### 4.2a `exp_m1`, `ln_1p`, `log`, `asinh`, `acosh`, `atanh` (12-22, PF5073)

| path | bound | radius |
|---|---|---|
| `exp_m1`, `|x| < 1/8`: `sinh x + (cosh x - 1)` | `2^-68 |h| + 2^-55.5 x^4` | ball, `2^-67 |h| + 2^-54 x^4` |
| `exp_m1` through `e^x` | `2^-68` of `e^x`, absolute | ball, `2^-67 e^x + 2^-99 (1 + e^x)` |
| `ln_1p_dd` | `2^-66.4` | `2^-65` |
| `asinh`, `acosh` below `2^28` | `ln_1p_dd` of an argument within `2^-98` | `2^-65` |
| `asinh`, `acosh` from `2^28` | `ln(2a) +- 1/(4a^2)`, the next term below `2^-114` | `2^-65` |
| `atanh`: `(ln(1 + a) - ln(1 - a)) / 2` | `2^-66.4` | `2^-65` |
| `log` | `2^-65.4` (two logarithms) | `2^-64` |

`ln_1p_dd(t)` is `split`'s series on `t` itself below `2^-7`, and `ln s + d/s` with `1 + t = s + d`
above, where `|d/s| <= 2^-52`. No sum cancels: `asinh` and `acosh` take `ln(1 + t)` of a `t` whose
terms are positive.

The accurate phase takes `ln(1 + t)` in `Big`, by `2 atanh(t/(t + 2))` below 1/4. None of the six has
a halfway value: five are transcendental, and `log`'s quotient could be `m / 2^q` with `m` odd above
`2^53` only if `x` were the `m`-th power of a rational other than 1.

Checked: 0 misrounded on the CORE-MATH subsets, on every 40th line of the full `expm1`, `log1p`,
`asinh`, `acosh` and `atanh` files (69,970 inputs), and on random inputs (`tests/fmath.rs`).

### 4.2b `erfc`, `ln_gamma` (issue 522)

| path | bound | radius |
|---|---|---|
| `erfc`, `|x| < 1/2`: `1 - erf x` | `2^-71.9` of `erf`'s series | `2^-70` |
| `erfc a`, `1/2 <= a <= 27.3`: `e^(-a^2) G(a)` | `2^-68.93` for `G` (`2^-69.48` left out, `2^-70.59` from the terms in doubles), `2^-68` for the exponential, `2^-67.39` together | `2^-66` |
| `erfc(-a)`, `1/2 <= a <= 6`: `2 - erfc a` | the same, of a part below a third of the value | `2^-67` |
| `ln_gamma` next to 2: `z B(z)`, `x = 2 + z` | `2^-70.5` | `2^-69` |
| `ln_gamma`, `-1/2 < x < 16` | `2^-70.5` of the series, the logarithms' own (§4.2, §4.2a) and `2^-97` of the parts, absolute | ball, twice each |
| `ln_gamma` from 16: Stirling | `2^-73.2`: `2^-74.3` from `ln x`, `2^-75.2` left out, `2^-75.1` from the terms in doubles | `2^-72` |

- `G(a) = e^(a^2) erfc a` is a Taylor series at the centre of each of 23 quarters of a binade, and
  `e^(-a^2)` is taken at the exact `a^2`. From about `x = 26.543` the result is subnormal: `round_scaled_or`
  rounds it once.
- `ln Gamma(x)` has zeros at 1 and 2 and, between the poles, two in each unit interval below -2.
  `z B(z)` and `ln(1 + z)` keep their relative accuracy at the first two. For `x <= -1/2` there is no
  double-double path: the accurate phase takes `ln(pi / (a sin(pi f))) - ln Gamma(a)` with `a = -x` and
  `f` the distance from `a` to an integer, which is a double.
- The accurate phase starts at 192 bits, as `pow`'s. `erfc` there is `1 - erf` below 6 and Laplace's
  continued fraction from 6; `ln_gamma` is the Stirling series after the recurrence has brought `x` to
  where it serves. `ln_gamma`'s error is stated against `max(|v|, 1)` and tested so (`ziv_abs`), so
  next to a zero the test fails rather than trusting cancelled digits.

Special values: `erfc` is 1 up to `2^-55` in size, 2 below -6 and 0 above 27.3. `ln_gamma` is `+inf` at
zero, at the negative integers and at both infinities, `+0` at 1 and 2, and `+inf` from `2^1015`.

The tables come from `mpmath` at 160 digits; tests in `erf.rs` and `gamma.rs` compute every entry
again from its definition at 512 bits and compare the bits. CORE-MATH's code was not used; its worst cases are
(`tests/data/core-math/erfc.wc` and `lgamma.wc`).

### 4.3 `sin`, `cos`, `sin_cos`, `tan`

The reduction: no double lies within `2^-60.89` of a multiple of `pi/2`. So the reduced argument's
relative error is at most `2^-66.4` for the fast kernel. For the precise kernel it is `2^-104`
relative plus `2^-127.3` absolute. The old module doc claimed `2^-120` absolute, which was untrue.

| path | bound | radius / test | seen |
|---|---|---|---|
| fast kernel (doubles) | `2^-61.93` with the reduction | `e = 1 + 2^-6`, good for `2^-60.02` | `2^-65.4` |
| precise double-double | `2^-82.6` | ball `2^-81.5 |h| + 2^-126` | |

The old `2^-63` middle kernel was replaced. As a middle stage its `2^-64.5` radius sent 0.2-0.5%
of calls to the fallback. `sin` now takes the fast path, which only `cos` had before. `tan`
divides the fast pair and runs the same test.

**12-26: the four functions have a fast path of their own**, in `wave.rs`, for `|x| <= 2048`. A copy in
Rattle is proved, with all four functions (`proofs/fmath_trig`). The text above now holds for the `*_rare`
functions in `trig.rs`, which take over where the rounding test fails (about 1 call in 130).

- **The reduction** is `x = k pi/128 + y + yl`, with `pi/128` in three parts. The first two products with `k`
  are exact, and so is the first difference. `y + yl` is within `2^-110` of the exact rest.
- **The table** has the sine of each multiple of `pi/128` for a full turn. The cosine is 64 entries further.
  So the quadrant needs no branch.
- **The sum** is `s + c y`, exact in two parts, and small terms: `c (sin(y) - y) - s (1 - cos(y))`. They are
  below `2^-12` of the result, so doubles are enough for them.
- **The bounds**, relative to the result: `80 2^-68` for `sin` and `cos`, and `127 2^-68` for `tan`. For `tan`,
  one of the sine and the cosine is at least about a half, and its bound is `33 2^-68`. So the sum fits.
- **The limits.** A result below `2^-27` goes to the rare path. Zero is one of them.
- **What the proof promises.** Rattle's own `sin_almost_nearest` decides the rare cases in the copy. It
  permits the second-nearest double if the value is within a part in `2^1000` of a tie. No such argument is
  known. A result of the fast path is always the nearest double.

**12-26: `sind`, `cosd` and `sincosd` use the same table and the same sum**, for `|x| <= 2^17` degrees. The
old code stays in `degrees.rs`, as the `*_rare` functions. They take over where the rounding test fails
(5,833 of 750,000 random arguments in `[-360, 360]`), above `2^17`, and where the result is below `2^-27`.

- **The reduction** is `x = k 45/32 + r`, because 45/32 degrees are `pi/128`. The product and the difference
  are exact. So only `r pi/180` has an error, and as a pair it is within `2^-110`.
- **Multiples of 90** are taken from a table of four entries. They are the only arguments with a result of zero.
- **`sind(30)`** and the other results of one half pass the rounding test.
- **What the proof promises.** A result of the fast path is the nearest double, and a zero has the sign of `x`
  (`cosd`: `+0`). The rare functions have no proof.
- **What a proof of the rare part needs.** Rattle's private `nearest/refined` has a comparison of `sin^2` with
  a tie, in 2, 4 or 64 limbs, and a search. A copy also needs its private proof files. New proofs are
  necessary for `pi/180` in many limbs, for the exact reduction by 90, and for tiny results, where fixed
  places are not enough. This work is not done.

### 4.4 `asin`, `acos`, `atan`, `atan2`

| path | bound | radius | seen |
|---|---|---|---|
| fast (`atan_dd` etc.) | `2^-65.3` | `2^-64.3` | `2^-67.28`, `2^-66.98`, `2^-67.24` (`atan`, `asin`, `atan2`) |
| precise (`finish_precise`) | `2^-79` | `2^-78` | `2^-81.62` to `2^-81.99` |

The fast bound covers four terms: the series truncation (`d^11/11`, under `2^-73.5 |d|`), the
ratio `d` (one corrected division of double-double sums), the table (within `2^-100`), and the
`pi/2 -` and `pi -` steps (`2^-104`).

`atan2`'s branch for a tiny ratio returned `y/x`, and that misrounds when the quotient is
subnormal: a midpoint is possible there, and a quotient just below `2^-1022` can round up to it.
Now only a quotient strictly above `2^-1022` is returned directly, and the rest go to the
fallback. On that branch `t^2/3 < 2^-121`. A normal `y/x` is not a midpoint, and it lies no
closer to one than `2^-108` of itself: a midpoint has 54 significant bits, so `y - m x` is a
nonzero multiple of a fixed unit. So `atan(y/x)` rounds as `y/x` does. The comment at the
branch in `inverse.rs` gives the proof. The worst-case counter-example was `y =
5.13067100162297e-290`, `x = 2.305843009213694e18`.

**12-26: the four functions have a fast path of their own**, in `angle.rs`, within `127 2^-68`
relative. A copy in Rattle is proved, with all four functions (`proofs/fmath_angle`). The text above now
holds for the `*_rare` functions in `inverse.rs`, which take over where the rounding test fails (about 1
call in 125 for `atan`, and 1 in 150 for `acos`). `acos_rare` starts with the precise path.

- **One division.** With `t = n/d` and `c` the nearest multiple of 1/64, `u = (t - c)/(1 + t c)` needs a
  second division. The code takes `y = (t - c)/(1 + c^2)`, with `1/(1 + c^2)` from the table. For
  `s = c y`, `(1 - s)(1 + s^2)(1 + s^4)` is `(1 - s^8)/(1 + s)`, and `u = y - y s/(1 + s)`.
- **The limits.** `atan` takes the fast path for `2^-27 <= |x| <= 2^60`. In `atan2` the shorter side is at
  least `2^-500`, the longer side is at most `2^500`, and their ratio is at least `2^-60`.
- **`asin` and `acos`.** For `a = |x|` and `c = sqrt(1 - a^2)`, both use the arctangent of `a/c` for `a` below
  `sqrt(1/2)`, and of `c/a` above it. The code takes the root as `s (1 + m)`, with `s` a double and `m`
  below `2^-51`. It gives the ratio with `s`, and `m` then corrects the low part of that ratio.
- **Near 1.** `1 - a^2` loses digits there. For `v = 1 - a`, which is exact from 1/2, it is `2 v - v^2`.
- **`acos` near 0.** Below `2^-27` the result is `pi/2 - x`, within `2^-70`.

### 4.5 `hypot`, `cbrt`

| path | bound | radius |
|---|---|---|
| `hypot` double-double root | `2^-66` | `e = 1 + 129 2^-18`, then the exact search |
| `cbrt` | `2^-65` | `e = 1 + 129 2^-18`, then the exact search |

Both were written again on 2026-12-25, and both are proved in Rattle (`proofs/fmath_root`).

`cbrt` takes a start `y` within `2^-16.2` from the bits of `a`. With `y^3 = a (1 + g)`, four terms of the
series of `(1 + g)^(-1/3)` give the root. The proof uses nothing about the start: the code tests that
`|y^3 - a| <= 3 2^-16 a`, and the bound follows from this test. Sizes in `[2^-290, 2^800]` need no scaling.
The other sizes, and the roots that fail the test (1 call in 3,000), go to an exact search on integers.

In `hypot`, a longer side in
`[2^-90, 2^300]` needs no scaling: its square and the square's error are normal numbers. A shorter side
whose square underflows loses less than the bound. The other sides, and the roots that fail the test, go to
an exact search on integers (`exact_root.rs`).

### 4.6 `powi`, `powf`

**12-26: `powi` has a fast path of its own**, in `whole_power.rs`. A copy in Rattle is proved
(`proofs/fmath_powi`). The bullet on `powi` below now holds for `powi_rare` in `pow.rs`.

- **The method** is repeated squaring from the top bit of `|n|`, on a pair `(h, l)`. A negative `n` ends
  with a reciprocal that has one correction.
- **The bound.** After the power `k`, `|l|` is at most `(k 2^-51 - 2^-52) |h|`. The error of the pair is
  within the square of that factor, times `|h|`: below `2^-78` for `k` up to 4,096.
- **The test** is that of `hypot`, `h + l (1 + 129 2^-18) == h`.
- **The limits.** `|n|` is at most 4,096, and `x^|n|` is from `2^-900` to `2^900`. Every step moves away
  from 1. So a last power in this range shows that no step before it lost bits or overflowed.
- **What is proved.** The result is the double nearest to `x^n` for `|n|` up to 17. For the other `n`,
  a power within a part in `2^1000` of a tie may count as that tie, as in Rattle's `powf_almost_nearest`.
- **Cost.** §6 has the old code. The `fmath` docs have the new times, also for the powers outside the
  range, which are slower than before.

- **`powi`.** The radius is `(|n| + 1) 2^-102`. Each `dd::mul` of normalised pairs is within
  `2^-103`. Squaring doubles a relative error, so the `j`-th square is within `(2^j - 1) 2^-103`.
  The products for the set bits of `|n|` sum to at most `|n| 2^-103`, and the reciprocal adds one
  more.
- **`powf`.** The radius is `2^-66.9 + 2^-72.5 |y|`. The first term is `exp_core`'s `2^-68`
  twice, plus `z`'s own roundings at `|z| <= 746`. The second is `ln_dd`'s global `2^-73.5`
  absolute bound, twice, times `|y|`: an absolute error in `z` is a relative error in `e^z`. The
  fast path has no branch. When the radius would pass `2^-56` (`|y|` above about `2^16.5`), a
  cold path uses the relative bound near 1. There, `|ln x| < 2^-9`, the error is at most `2^-52.5
  |r|^3 < 2^-70.4 |ln x|`, and the radius is `2^-66.9 + 2^-69.4 |z|`. Otherwise it goes straight
  to `accurate::pow`.

  Checked against `mp::pow` on 4,000 inputs with `x` within `2^-20` of 1 and `|y|` up to
  `2^56`: 0 mismatches (a scratch test, not committed).
- **12-26: `powf` has a fast path of its own**, `fast_power`. A copy in Rattle is proved, with `powf`
  (`proofs/fmath_power`). The text above now holds for `powf_rare`, which takes over where the test fails.
  - **The estimate.** `fast_ln` gives `ln x = h + l`, within `2^-66` relative. `z` is the double `y h`, and
    the low part is its error and `y l`. So the exponent has an error of at most `|z| (2^-66 + 2^-90)`.
    `fast_exp` takes both parts, and its bound is `3 2^-70`.
  - **The test grows with `|z|`.** The error of the result is `3 2^-69 + 129 2^-73 |z|` relative. The factor
    of the low part is `1 + 2^-12 + 1.25 2^-12 |z|`. With a constant factor, the limit for `|z| = 700` would
    send 1 call in 6 to the rare path for each `z`.
  - **The limits.** `x` is a normal number above 0, and `|z|` is from `2^-60` to 700. There the result is a
    normal number, so the product with `2^e` is exact. For `x = 1`, `z` is 0, which is outside.
  - **Calls that fall through.** About `2^-12 + 1.25 2^-12 |z|` of them: 1 in 390 for `x` in `[0, 10]` and `y`
    in `[-10, 10]` (seen), and 1 in 6 for `|z|` near 700 (by the formula).
  - **What the proof promises.** The rare path of the copy is Rattle's own `powf_almost_nearest`. As for
    `sin`, it permits the second-nearest double if the value is within a part in `2^1000` of a tie. A result
    of the fast path is always the nearest double.
- **The accurate ladder for `pow`.** It starts at 192 bits (`big::ziv_on(&[3, 8], C + 12, ...)`).
  At 128 bits the ball of `C + 12` is `2^-69`, wider than the fast radius, so it could never
  decide a case the fast test had failed, and every fallback paid for both levels. Starting at
  192 bits cut the fallback from 172k to 62.6k instructions.

## 5. Exact results and halfway points

A Ziv loop never ends on an input whose true result is a midpoint between two doubles, because no
precision separates it from the midpoint. A result that is itself a double is no problem: the
test passes once the ball is under half an ulp. So each function needs one of two things: an
argument that midpoints cannot occur, or an exact decision.

- **`exp`, `exp2`, `sinh`, `cosh`, `tanh`, `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, and
  `atan2` off its tiny branch.** By Lindemann's theorem, `e^x` is transcendental for algebraic
  `x != 0`, and so are the trigonometric and inverse trigonometric values at nonzero algebraic
  arguments. A double is rational, so none of these results is a midpoint (a dyadic rational).
  The exceptions are the arguments with rational results (`0` for all of them, and `acos(1) =
  0`), which come out exact. `exp2(x)` is rational only for integer `x`, where it is an exact power
  of two. `atan2(y, x)` with `y/x` rational is `atan` of a rational, which is transcendental
  unless the rational is 0.
- **`ln`, `log2`, `log10`.** `ln x` for a rational `x != 1` is transcendental. `log2 x` is
  rational only for a power of two, and is then an integer. `log10 x` is rational only for an
  integer power of 10, and is then an integer. Integers are doubles, never midpoints.
- **`hypot`.** `sqrt(a^2 + b^2)` can be a midpoint: `(3k, 4k)` with `5k` needing 54 bits. When
  the double-double test fails, `exact_root::diagonal` compares the sum of the squares with the squares
  of the midpoints next to the candidate, in 128 bits: the shorter square is rounded up to a whole number
  of the longer one's units, which changes no comparison. An equal case is a tie to even.
- **`cbrt`.** A midpoint is `m 2^k` with `m` odd and 54 bits wide. Its cube is `m^3 2^(3k)`,
  where `m^3` is odd and over 159 bits wide, so it is never a double. No tie arises. When the
  rounding test fails, `exact_root::cube` compares the cube of the midpoint with `x` in integers.
- **`powf`, `powi`.** `accurate::exact_pow` first checks whether `|x|^y` is a dyadic rational.
  Write `|x| = M 2^E` with `M` odd.
  - For `M = 1`, the result is `2^(Ey)`, dyadic only for an integer `Ey`.
  - Otherwise `y` must be `N/2^K` (`N` odd, `K <= 5`), `M` must be a perfect `2^K`-th power
    `R^(2^K)`, and `2^K` must divide `E`. The result is `R^N 2^(EN/2^K)`, computed exactly in
    `Big` and rounded once. Ties come out to even: `powf(1781, 5)` and `powf(194701.5625, 2.5)`
    are now right and are asserted in `tests/fmath.rs`.

  Any other `x^y` is irrational (Gelfond-Schneider for irrational algebraic `y`; a rational
  `y = N/D` in lowest terms with `D` not a power of two would need `x` to be a perfect `D`-th
  power of a rational whose root has a denominator other than a power of two). So it is not a
  midpoint. `powi` uses the same check before squaring in `Big`.
- **`erfc`, `ln_gamma`.** Here no theorem known to us excludes a midpoint: Lindemann's says nothing
  about either. What is known comes from search. CORE-MATH's files hold, by their headers, the doubles
  whose `erfc` agrees with a midpoint in at least 43 bits past the round bit and those whose
  `ln Gamma` does in at least 44 (commit `441f0ee772d5`, found with BaCSeL). The nearest of the
  `erfc` file is `0x1.32cf39dceda5ap-16`, at `2^-113` of the value (measured over the file with
  `mpmath`). The nearest for `ln Gamma` agrees in 64 bits, at `0x1.129b17eed6bebp+579`, so at
  `2^-118.05`, and in 61 below zero. The 192-bit rung resolves `2^-119` for `erfc` and `2^-143` for
  `ln_gamma` (of `max(|v|, 1)`), the last rung `2^-439` and `2^-463`. So each value is proved by its
  own rounding test, and that the ladder always ends in one rests on that search. If no rung decided,
  the 512-bit value would be rounded as it is (`big::undecided`): the ladder has two rungs and never
  goes on, and the result is one of the two doubles beside the true value, the same on every
  platform. For `ln_gamma`, whose last radius is `2^-464` absolute below 1, this holds as no result
  but the zeros at 1 and 2 is below `2^-54` in size (the argument is at `accurate::ln_gamma`; the
  least, `5.6e-17`, is found by a test). No input known ends there.

## 6. Cost

All figures were measured 2026-11-27 off the repository. Instructions per call are from callgrind
over the inputs of the `fmath` docs' speed table, fallbacks included. "Fallback" is the share of
calls that reached the accurate phase, out of 10^6. "Precise" is the share that reached the
middle double-double.

| function | before | after | fallback | precise |
|---|---|---|---|---|
| `exp` | 165.0 | 169.9 | 2.7e-4 | |
| `exp2` | 158.0 | 162.0 | 2.9e-4 | |
| `sinh` | 214.5 | 237.6 | 3.4e-4 | |
| `cosh` | 199.0 | 215.6 | 3.6e-4 | |
| `tanh` | 223.8 | 244.1 | 3.6e-5 | |
| `ln` | 189.5 | 194.8 | 2.4e-5 | |
| `log2` | 207.5 | 215.7 | 6e-6 | |
| `log10` | 213.5 | 225.7 | 3.2e-5 | |
| `sin` | 298.0 | 237.3 | 0 | 1.6e-2 |
| `cos` | 237.7 | 238.5 | 0 | 1.6e-2 |
| `tan` | 427.4 | 337.3 | 0 | 1.6e-2 |
| `sin_cos` | 397.4 | 356.3 | 0 | 1.6e-2 |
| `atan` | 195.8 | 206.0 | 0 | 5.6e-4 |
| `atan2` | 294.1 | 305.4 | 0 | 5.8e-4 |
| `asin` | 308.7 | 317.0 | 0 | 5.2e-4 |
| `acos` | 278.4 | 270.0 | 0 | 7.7e-3 |
| `hypot` | 188.0 | 179.0 | 0 | |
| `cbrt` | 123.3 | 114.4 | 0 | 2.0e-3 |
| `powf` | 443.5 | 466.2 | 1.4e-4 | |
| `powi` | 351.3 | 367.7 | 0 | |

- **Where the added instructions go.** The test itself costs 3 to 6 operations. Most of the rest
  is the low word, which the old `.0` results let the compiler drop.
- **Fallback costs.** About 4.7k instructions for `ln`, and 62.6k for `powf` (8.7 per call
  amortised).
- **Rewrites.** `sin`, `tan`, `sin_cos`, `acos`, `cbrt` and `hypot` got faster from the
  restructuring around the tests: the fast paths, and cold code moved out of line.

## 7. Pins

`tests/fmath_pin.rs` (24 hashes then) and `crates/scx-algo/tests/xplat_pin.rs` (6 hashes) are
unchanged. None of their inputs was misrounded before, and every correct result keeps its bits.
`tests/fmath_worst.rs` pins 0 for every function.

## 8. Open

- The full CORE-MATH `.wc` files (millions of inputs, the ignored test) were not run on this
  branch. Only the vendored subsets were. `erfc.wc` and `lgamma.wc` were run whole with the two
  functions of issue 522 (118,638 and 1,618,159 inputs, none misrounded).
- The accurate phase's `C = 48` is a single constant with room to spare (the largest budget is
  under `2^16`). Per-function constants would shorten the 512-bit runs, which no measured input
  reaches.
