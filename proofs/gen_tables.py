#!/usr/bin/env python3
# Written for solidcorex. Apache-2.0.
"""Writes the two tables of `fmath::exp` for its proof: as Rattle code, and as an AnTT list."""
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parent.parent
SRC = ROOT / "crates/scx-num/src/fmath/tables.rs"
RT = ROOT / "proofs/fmath_exp/src/tables.rt"
ANTT = ROOT / "proofs/fmath_exp/specs/Tables.antt"
text = open(SRC).read()


def table(name):
    body = re.search(r"const %s: \[\(f64, f64\); (\d+)\] = \[(.*?)\n\];" % name, text, re.S)
    bits = re.findall(r"from_bits\(0x([0-9a-f]{16})\)", body[2])
    rows = list(zip(bits[::2], bits[1::2]))
    assert len(rows) == int(body[1]), name
    return rows


tables = {n: table(n) for n in ("EXP2_I", "EXP2_J")}
with open(RT, "w") as f:
    f.write("//! Generated from `fmath/tables.rs` by `gen_tables.py`: do not edit.\n")
    f.write("//! The bits of `2^(i/4096)` and of `2^(j/128)`, as (high, low) pairs.\n")
    for name, rows in tables.items():
        f.write(f"\npub(crate) const {name}: &[[u64; 2]; {len(rows)}] = &[\n")
        for a, b in rows:
            f.write(f"    [0x{a}, 0x{b}],\n")
        f.write("];\n")
with open(ANTT, "w") as f:
    f.write("-- Generated from `fmath/tables.rs` by `gen_tables.py`: do not edit.\n")
    f.write("from Prim.Native.Nat use ℕ\nfrom std.List use List, [], ◌∷◌\n")
    for name, rows in tables.items():
        low = name.lower()
        f.write(f"\nabbrev pub {low} : List (List ℕ)\n{low} = [\n    ")
        f.write(",\n    ".join(f"[ 0x{a}, 0x{b} ]" for a, b in rows))
        f.write("\n  ]\n")
