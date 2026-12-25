# Proofs of `fmath`

`fmath::exp` stays in Rust. This folder holds a copy of it in [Rattle](https://github.com/anthropics/rattle)
with a proof, and a script that keeps the two texts the same.

**What is proved:** for every `f64`, the Rattle `exp` returns the double nearest to `e^x`, ties to even.
It ends, and it has no panic and no overflow.

| Path | What |
|---|---|
| `compare.py` | compares the Rust and the Rattle text; it needs only Python 3.9 or later; CI's `lint` job runs it |
| `check.sh` | runs `compare.py` and then checks the proofs; it needs Rattle, and CI does not run it |
| `gen_tables.py` | writes `src/tables.rt` and `specs/Tables.antt` from `fmath/tables.rs` |
| `fmath_exp/src/` | the copy of the code |
| `fmath_exp/specs/` | what each function promises |
| `fmath_exp/proofs/` | the proofs; `Lib.antt` lists them |
| `print/` | a program that prints 200,000 results of the proved `exp`; it builds only with complete proofs |

## Change `exp`

1. Change the Rust code.
2. Run `python3 proofs/compare.py`. If the texts agree, stop here.
3. If a table changed, run `python3 proofs/gen_tables.py`.
4. Make the same change in `fmath_exp/src/lib.rt`.
5. Run `proofs/check.sh RATTLE`, and correct the proofs until it passes.

If you change `compare.py`, run it with `--self-test`. It changes each compared token in turn, and it
must refuse every change.

## Check the proofs

`RATTLE` is a checkout of Rattle at commit `3237c1496bb7566637d2bacf51c67d8c984d4e56`, on x86-64 Linux.
Rattle has no compiler in its repository: its `bootstrap.sh` builds one in four to six hours. After that,
the first run of `check.sh` takes about 4 minutes on 12 cores, and later runs take seconds.
`check.sh` uses `bazel`; set `BAZEL` to use another name, such as `bazelisk`.

## What the proof does not cover

- **The Rust text itself.** `compare.py` makes the link, by nine rules that its first lines give. The
  rules have no proof, so review a change to them with care.
- **The rare path in Rust:** `fast_exp_edge`, `round_near_sub`, `round_near_wide` and `exact_exp.rs`.
  The Rattle copy calls Rattle's own proved `exp_nearest` there.
- **`two_prod_err` without an FMA**, which wasm32 uses.
- **The other functions of `fmath`.**

Tests cover these parts.

## Source

`fmath_exp/proofs/Basics.antt`, `Joined.antt`, `Reduced.antt`, `Root.antt` and `Rows.antt` have parts of
Rattle (Apache-2.0, Copyright 2026 Anthropic PBC). Each one names its source. The other files were written
for solidcorex, Apache-2.0.
