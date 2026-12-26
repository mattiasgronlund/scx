# Proofs of `fmath`

`fmath` stays in Rust. This folder holds copies of some of its functions in
[Rattle](https://github.com/anthropics/rattle) with a proof, and a script that keeps the two texts the same.

**What is proved:** for all `f64` arguments, the Rattle function returns the double nearest to the true
value, ties to even. It ends, and it has no panic and no overflow. `sin`, `cos`, `sin_cos`, `tan`, `log` and
`powf` have one limit: if the true value is within a part in `2^1000` of a tie, the double on the other side of the
tie is permitted too. `powi` has the same limit where `|n|` is more than 17; for the other `n` the proof shows
that no power is so near a tie. Rattle proves no more for its own functions, which the rare paths call.

`sind`, `cosd` and `sincosd` are proved in part. The copy has `fast_sind` and `fast_cosd`, which return an
`Option`. For all arguments, a result that they return is the double nearest to the sine or the cosine of
that number of degrees, and a zero has the correct sign. The copy has no function for the arguments where
they return `None`.

The true value of `log(x, base)` is `ln(x) / ln(base)`. If one of the two logarithms is 0, an infinity or a
NaN, the promise is the quotient that IEEE 754 gives.

| Function | Folder | Proved in the Rust form |
|---|---|---|
| `exp` | `fmath_exp/` | the fast path; the rare path calls Rattle's own proved `exp_nearest` |
| `exp2` | `fmath_exp/` | the fast path, with that of `exp`; the rare path calls Rattle's own proved `exp2_nearest` |
| `sinh`, `cosh`, `sinh_cosh`, `tanh`, `exp_m1` | `fmath_exp/` | the fast paths, with that of `exp`; the rare paths call Rattle's own proved `sinh_nearest` and so on |
| `cbrt`, `hypot` | `fmath_root/` | all of both, with the exact searches of `fmath/exact_root.rs` |
| `ln`, `log2`, `log10`, `ln_1p` | `fmath_log/` | the fast paths; the rare paths call Rattle's own proved `ln_nearest` and so on |
| `log` | `fmath_log/` | the fast path, with that of `ln`; the rare path calls the proved search of `fmath_exact_log/`, which Rust does not have |
| `asinh`, `acosh`, `atanh` | `fmath_log/` | the fast paths, with that of `ln`; the rare paths call Rattle's own proved `asinh_nearest` and so on |
| `atan`, `atan2`, `asin`, `acos` | `fmath_angle/` | the fast paths; the rare paths call Rattle's own proved `atan_nearest` and so on |
| `sin`, `cos`, `sin_cos`, `tan` | `fmath_trig/` | the fast paths; the rare paths call Rattle's own `sin_almost_nearest` and so on |
| `powf` | `fmath_power/` | the fast path, with those of `ln` and `exp`; the rare path calls Rattle's own `powf_almost_nearest` |
| `powi` | `fmath_powi/` | the fast path; the rare path calls Rattle's own `powf_almost_nearest` |
| `sind`, `cosd`, `sincosd` | `fmath_trig/` | the fast paths only, with the table of `sin` |

| Path | What |
|---|---|
| `compare.py` | compares the Rust and the Rattle text; it needs only Python 3.9 or later; CI's `lint` job runs it |
| `units.py` | the files and the functions that `compare.py` compares |
| `check.sh` | runs `compare.py` and then checks the proofs; it needs Rattle, and CI does not run it |
| `gen_tables.py` | writes `src/tables.rt` and `specs/Tables.antt` of `fmath_exp`, `fmath_log`, `fmath_angle` and `fmath_trig` from the Rust tables |
| `fmath_shared/` | lemmas that more than one proof uses; it has no code |
| `fmath_exact_log/` | `log` by an exact search, for the rare path of `log`. Most files are parts of Rattle's `core`, which does not export them |
| `fmath_*/src/` | the copy of the code |
| `fmath_*/specs/` | what each function promises |
| `fmath_*/proofs/` | the proofs; `Lib.antt` lists them |
| `print/` | a program that prints 200,000 results of each proved function; it builds only with complete proofs |

## Change a proved function

1. Change the Rust code.
2. Run `python3 proofs/compare.py`. If the texts agree, stop here.
3. If a table changed, run `python3 proofs/gen_tables.py`.
4. Make the same change in the Rattle copy.
5. Run `proofs/check.sh RATTLE`, and correct the proofs until it passes.

If you change `compare.py` or `units.py`, run `compare.py` with `--self-test`. It changes each compared token
in turn, and it must refuse every change.

## Check the proofs

`RATTLE` is a checkout of Rattle at commit `3237c1496bb7566637d2bacf51c67d8c984d4e56`, on x86-64 Linux.
Rattle has no compiler in its repository: its `bootstrap.sh` builds one in four to six hours. After that,
the first run of `check.sh` takes about 5 minutes on 12 cores, and later runs take seconds.
`check.sh` uses `bazel`; set `BAZEL` to use another name, such as `bazelisk`.

## What the proofs do not cover

- **The Rust text itself.** `compare.py` makes the link, by eleven rules that its first lines give. The
  rules have no proof, so review a change to them with care.
- **The rare path of `exp` in Rust:** `fast_exp_edge`, `round_near_sub`, `round_near_wide` and
  `exact_exp.rs`.
- **The rare paths in Rust of `exp2`, `exp_m1`, `powf`, `powi`, the logarithms, and the trigonometric and the
  hyperbolic functions with their inverses.** `compare.py` prints their parts.
- **Which NaN a function returns.** The promise is only that the result is a NaN. In Rust it is always the one
  quiet NaN. The NaN of Rattle's `powf_almost_nearest` can have another sign, so `print` changes it.
- **`two_prod_err` without an FMA**, which wasm32 uses.
- **The rare paths of `sind`, `cosd` and `sincosd`.** They have no copy in Rattle, which has no function of
  an angle in degrees to call. About 1 call in 130 takes them, and so does each argument above `2^17`.
- **The rare path of `log` in Rust.** `log_rare` also decides all special values.
- **`erfc` and `ln_gamma`.** They have no copy in Rattle.

Tests cover these parts.

## Source

A file that has parts of Rattle (Apache-2.0, Copyright 2026 Anthropic PBC) says so in its first lines.
`fmath_root/proofs/Diagonal.antt` also has the notice of CORE-MATH (MIT). The other files were written for
solidcorex, Apache-2.0.
