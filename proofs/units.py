# Written for solidcorex. Apache-2.0.
"""What `compare.py` compares: one `Unit` for each proved crate of `proofs/`."""
import dataclasses
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
FMATH = "crates/scx-num/src/fmath"
EFT = "crates/scx-num/src/eft.rs"
FMA_TEXT = "fn fma(a: f64, b: f64, c: f64) -> f64 { a.mul_add(b, c) }"
AT_TEXT = (
    "fn at<T: Copy + Default, const N: usize>(table: &[T; N], i: usize) -> T"
    " { table.get(i).copied().unwrap_or_default() }"
)


@dataclasses.dataclass(frozen=True)
class Unit:
    """A Rattle crate and the Rust files that it is a copy of. Each file has a short name here."""

    name: str
    rust: dict  # The path of each Rust file.
    rattle: dict  # The path of each Rattle file.
    functions: dict  # The compared functions: (Rattle file, name) and the Rust file.
    imports: dict  # Where a Rust file must take its names from: the file, then name and path.
    fixed: dict  # Helpers whose text is fixed: (file, name) and the text without contracts.
    heads: dict  # What a Rattle file has apart from functions and constants.
    not_proved: tuple = ()
    tables: tuple = ()
    table_files: tuple = ()  # The Rust file and the Rattle file of the tables.
    text: dict = dataclasses.field(default_factory=dict)

    def load(self):
        paths = {**self.rust, **self.rattle}
        return dataclasses.replace(self, text={k: (ROOT / p).read_text() for k, p in paths.items()})

    def changed(self, file, text):
        return dataclasses.replace(self, text={**self.text, file: text})


EXP = Unit(
    name="exp",
    rust={
        "exp": f"{FMATH}/exp.rs",
        "hyper_fast": f"{FMATH}/hyper_fast.rs",
        "wave": f"{FMATH}/wave.rs",
        "tables": f"{FMATH}/tables.rs",
        "dd": f"{FMATH}/dd.rs",
        "mod": f"{FMATH}/mod.rs",
        "eft": EFT,
    },
    rattle={"lib": "proofs/fmath_exp/src/lib.rt", "rt_tables": "proofs/fmath_exp/src/tables.rt"},
    functions={
        ("lib", "fast_two_sum"): "eft",
        ("lib", "two_prod_err"): "eft",
        ("lib", "pow2"): "dd",
        ("lib", "fast_exp"): "exp",
        ("lib", "round_near"): "exp",
        ("lib", "exp"): "exp",
        ("lib", "by_ln2"): "exp",
        ("lib", "exp2"): "exp",
        ("lib", "halves"): "hyper_fast",
        ("lib", "joined"): "hyper_fast",
        ("lib", "quotient"): "wave",
        ("lib", "sinh"): "hyper_fast",
        ("lib", "cosh"): "hyper_fast",
        ("lib", "sinh_cosh"): "hyper_fast",
        ("lib", "tanh"): "hyper_fast",
        ("lib", "exp_m1"): "hyper_fast",
    },
    imports={
        "exp": {
            "fast_two_sum": "crate::eft",
            "two_prod_err": "crate::eft",
            "pow2": "super::dd",
            "at": "super::dd",
            "EXP2_I": "super::tables",
            "EXP2_J": "super::tables",
        },
        "hyper_fast": {
            "fast_two_sum": "crate::eft",
            "two_prod_err": "crate::eft",
            "pow2": "super::dd",
            "fast_exp": "super::exp",
            "quotient": "super::wave",
            "sinh_rare": "super::hyper",
            "cosh_rare": "super::hyper",
            "sinh_cosh_rare": "super::hyper",
            "tanh_rare": "super::hyper",
            "exp_m1_rare": "super::hyper",
        },
        "wave": {"fast_two_sum": "crate::eft", "two_prod_err": "crate::eft"},
    },
    fixed={
        ("dd", "at"): AT_TEXT,
        ("eft", "fma"): FMA_TEXT,
        ("mod", "exp"): "fn exp(x: f64) -> f64 { exp::exp(x) }",
        ("mod", "exp2"): "fn exp2(x: f64) -> f64 { exp::exp2(x) }",
        ("mod", "sinh"): "fn sinh(x: f64) -> f64 { hyper_fast::sinh(x) }",
        ("mod", "cosh"): "fn cosh(x: f64) -> f64 { hyper_fast::cosh(x) }",
        ("mod", "sinh_cosh"): "fn sinh_cosh(x: f64) -> (f64, f64) { hyper_fast::sinh_cosh(x) }",
        ("mod", "tanh"): "fn tanh(x: f64) -> f64 { hyper_fast::tanh(x) }",
        ("mod", "exp_m1"): "fn exp_m1(x: f64) -> f64 { hyper_fast::exp_m1(x) }",
        ("lib", "sinh_rare"): "fn sinh_rare(x: f64) -> f64"
        " { if x.is_nan() { return f64::NAN; } x.sinh_nearest() }",
        ("lib", "cosh_rare"): "fn cosh_rare(x: f64) -> f64"
        " { if x.is_nan() { return f64::NAN; } x.cosh_nearest() }",
        ("lib", "sinh_cosh_rare"): "fn sinh_cosh_rare(x: f64) -> (f64, f64)"
        " { (sinh_rare(x), cosh_rare(x)) }",
        ("lib", "tanh_rare"): "fn tanh_rare(x: f64) -> f64"
        " { if x.is_nan() { return f64::NAN; } x.tanh_nearest() }",
        ("lib", "exp_m1_rare"): "fn exp_m1_rare(x: f64) -> f64"
        " { if x.is_nan() { return f64::NAN; } x.exp_m1_nearest() }",
        ("lib", "row"): "fn row(high: u64, low: u64) -> (Real, Real)"
        " { ( MaybeNan::new(f64::from_bits(high)), MaybeNan::new(f64::from_bits(low)), ) }",
        ("lib", "exp_rare"): "fn exp_rare(x: f64) -> f64"
        " { if x.is_nan() { return f64::NAN; } x.exp_nearest() }",
        ("lib", "exp2_rare"): "fn exp2_rare(x: f64) -> f64 { if x.is_nan() { return f64::NAN; }"
        " x.exp2_nearest() }",
    },
    heads={
        "lib": "mod tables; use core::num::MaybeNan; use tables::{EXP2_I, EXP2_J};"
        " type Real = MaybeNan<f64>;",
        "rt_tables": "",
    },
    tables=("EXP2_I", "EXP2_J"),
    table_files=("tables", "rt_tables"),
    not_proved=(
        "of `exp`, the Rust `exp_rare`: `fast_exp_edge`, `round_near_sub`, `round_near_wide` and"
        " `exact_exp.rs` (Rattle's copy calls its own proved `exp_nearest`)",
        "of `exp2`, the Rust `exp2_rare`: the same functions and `accurate.rs` (Rattle's copy calls"
        " its own proved `exp2_nearest`)",
        "of `sinh`, `cosh`, `sinh_cosh`, `tanh` and `exp_m1`, the Rust `sinh_rare`, `cosh_rare`,"
        " `sinh_cosh_rare`, `tanh_rare` and `exp_m1_rare` in `hyper.rs`, with `accurate.rs` (Rattle's"
        " copies call its own proved `sinh_nearest` and so on)",
    ),
)

ROOTS = Unit(
    name="root",
    rust={
        "root": f"{FMATH}/root.rs",
        "exact_root": f"{FMATH}/exact_root.rs",
        "mod": f"{FMATH}/mod.rs",
        "eft": EFT,
    },
    rattle={
        "lib": "proofs/fmath_root/src/lib.rt",
        "rt_exact_root": "proofs/fmath_root/src/exact_root.rt",
    },
    functions={
        ("lib", "fast_two_sum"): "eft",
        ("lib", "two_prod_err"): "eft",
        ("lib", "cube_start"): "root",
        ("lib", "cube_root"): "root",
        ("lib", "cbrt"): "root",
        ("lib", "cbrt_rare"): "root",
        ("lib", "diagonal"): "root",
        ("lib", "hypot"): "root",
        ("lib", "hypot_rare"): "root",
        ("rt_exact_root", "diagonal"): "exact_root",
        ("rt_exact_root", "cube"): "exact_root",
        ("rt_exact_root", "exceeds_cube"): "exact_root",
        ("rt_exact_root", "high_cube"): "exact_root",
        ("rt_exact_root", "rounds_above"): "exact_root",
        ("rt_exact_root", "digits_and_twos"): "exact_root",
        ("rt_exact_root", "exceeds_square"): "exact_root",
        ("rt_exact_root", "product"): "exact_root",
        ("rt_exact_root", "halved"): "exact_root",
    },
    imports={
        "root": {
            "fast_two_sum": "crate::eft",
            "two_prod_err": "crate::eft",
            "exact_root": "super",
        },
        "exact_root": {},
    },
    fixed={
        ("eft", "fma"): FMA_TEXT,
        ("mod", "cbrt"): "fn cbrt(x: f64) -> f64 { root::cbrt(x) }",
        ("mod", "hypot"): "fn hypot(x: f64, y: f64) -> f64 { root::hypot(x, y) }",
    },
    heads={
        "lib": "mod exact_root; use core::num::MaybeNan; type Real = MaybeNan<f64>;",
        "rt_exact_root": "",
    },
)

LOG = Unit(
    name="log",
    rust={
        "log": f"{FMATH}/log.rs",
        "hyper_inverse": f"{FMATH}/hyper_inverse.rs",
        "wave": f"{FMATH}/wave.rs",
        "ln_table": f"{FMATH}/ln_table.rs",
        "tables": f"{FMATH}/tables.rs",
        "dd": f"{FMATH}/dd.rs",
        "mod": f"{FMATH}/mod.rs",
        "eft": EFT,
    },
    rattle={"lib": "proofs/fmath_log/src/lib.rt", "rt_tables": "proofs/fmath_log/src/tables.rt"},
    functions={
        ("lib", "fast_two_sum"): "eft",
        ("lib", "fast_ln"): "log",
        ("lib", "ln"): "log",
        ("lib", "two_prod_err"): "eft",
        ("lib", "times"): "log",
        ("lib", "log2"): "log",
        ("lib", "log10"): "log",
        ("lib", "two_sum"): "eft",
        ("lib", "ln_1p"): "log",
        ("lib", "quotient"): "wave",
        ("lib", "fast_log"): "log",
        ("lib", "log"): "log",
        ("lib", "of_root"): "hyper_inverse",
        ("lib", "asinh"): "hyper_inverse",
        ("lib", "acosh"): "hyper_inverse",
        ("lib", "atanh"): "hyper_inverse",
    },
    imports={
        "log": {
            "fast_two_sum": "crate::eft",
            "two_prod_err": "crate::eft",
            "two_sum": "crate::eft",
            "at": "super::dd",
            "quotient": "super::wave",
            "LN_PARTS": "super::ln_table",
            "LN2_HI42": "super::tables",
            "LN2_LO42": "super::tables",
        },
        "wave": {"fast_two_sum": "crate::eft", "two_prod_err": "crate::eft"},
        "hyper_inverse": {
            "fast_two_sum": "crate::eft",
            "two_prod_err": "crate::eft",
            "two_sum": "crate::eft",
            "fast_ln": "super::log",
            "asinh_rare": "super::hyper",
            "acosh_rare": "super::hyper",
            "atanh_rare": "super::hyper",
        },
    },
    fixed={
        ("dd", "at"): AT_TEXT,
        ("eft", "fma"): FMA_TEXT,
        ("mod", "asinh"): "fn asinh(x: f64) -> f64 { hyper_inverse::asinh(x) }",
        ("mod", "acosh"): "fn acosh(x: f64) -> f64 { hyper_inverse::acosh(x) }",
        ("mod", "atanh"): "fn atanh(x: f64) -> f64 { hyper_inverse::atanh(x) }",
        ("mod", "ln"): "fn ln(x: f64) -> f64 { log::ln(x) }",
        ("mod", "log2"): "fn log2(x: f64) -> f64 { log::log2(x) }",
        ("mod", "log10"): "fn log10(x: f64) -> f64 { log::log10(x) }",
        ("mod", "log"): "fn log(x: f64, base: f64) -> f64 { log::log(x, base) }",
        ("lib", "log_rare"): "fn log_rare(x: f64, base: f64) -> f64"
        " { fmath_exact_log::log_almost_nearest(x, base) }",
        ("mod", "ln_1p"): "fn ln_1p(x: f64) -> f64 { log::ln_1p(x) }",
        ("lib", "row"): "fn row(number: u64, high: u64, low: u64) -> (Real, Real, Real)"
        " { ( MaybeNan::new(f64::from_bits(number)), MaybeNan::new(f64::from_bits(high)),"
        " MaybeNan::new(f64::from_bits(low)), ) }",
        ("lib", "ln_rare"): "fn ln_rare(x: f64) -> f64"
        " { if x.is_nan() { return f64::NAN; } if x < 0.0 { return f64::NAN; } x.ln_nearest() }",
        ("lib", "log2_rare"): "fn log2_rare(x: f64) -> f64"
        " { if x.is_nan() { return f64::NAN; } if x < 0.0 { return f64::NAN; } x.log2_nearest() }",
        ("lib", "log10_rare"): "fn log10_rare(x: f64) -> f64"
        " { if x.is_nan() { return f64::NAN; } if x < 0.0 { return f64::NAN; } x.log10_nearest() }",
        ("lib", "ln_1p_rare"): "fn ln_1p_rare(x: f64) -> f64"
        " { if x.is_nan() { return f64::NAN; } if x < -1.0 { return f64::NAN; } x.ln_1p_nearest() }",
        ("lib", "asinh_rare"): "fn asinh_rare(x: f64) -> f64"
        " { if x.is_nan() { return f64::NAN; } x.asinh_nearest() }",
        ("lib", "acosh_rare"): "fn acosh_rare(x: f64) -> f64"
        " { if x.is_nan() { return f64::NAN; } if x < 1.0 { return f64::NAN; } x.acosh_nearest() }",
        ("lib", "atanh_rare"): "fn atanh_rare(x: f64) -> f64"
        " { if x.is_nan() { return f64::NAN; } if x < -1.0 { return f64::NAN; }"
        " if x > 1.0 { return f64::NAN; } x.atanh_nearest() }",
    },
    heads={
        "lib": "mod tables; use core::num::MaybeNan; use tables::LN_PARTS; type Real = MaybeNan<f64>;",
        "rt_tables": "",
    },
    tables=("LN_PARTS",),
    table_files=("ln_table", "rt_tables"),
    not_proved=(
        "of `log`, the Rust `log_rare`, which also decides all special values: `special`, `ln_dd`, `dd::div`,"
        " `dd::round_or` and `accurate.rs` (Rattle's copy calls `fmath_exact_log`, a proved search with no Rust copy)",
        "of the logarithms, the Rust `ln_rare`, `log2_rare`, `log10_rare` and `ln_1p_rare`: `split`,"
        " `round_log`, `ln_1p_dd` and `accurate.rs` (Rattle's copies call its own proved `ln_nearest` and so on)",
        "of `asinh`, `acosh` and `atanh`, the Rust `asinh_rare`, `acosh_rare` and `atanh_rare` in `hyper.rs`,"
        " with `accurate.rs` (Rattle's copies call its own proved `asinh_nearest` and so on)",
    ),
)

ANGLE = Unit(
    name="angle",
    rust={
        "angle": f"{FMATH}/angle.rs",
        "atan_table": f"{FMATH}/atan_table.rs",
        "dd": f"{FMATH}/dd.rs",
        "mod": f"{FMATH}/mod.rs",
        "eft": EFT,
    },
    rattle={"lib": "proofs/fmath_angle/src/lib.rt", "rt_tables": "proofs/fmath_angle/src/tables.rt"},
    functions={
        ("lib", "fast_two_sum"): "eft",
        ("lib", "two_prod_err"): "eft",
        ("lib", "turned"): "angle",
        ("lib", "ratio"): "angle",
        ("lib", "beyond"): "angle",
        ("lib", "atan"): "angle",
        ("lib", "atan2"): "angle",
        ("lib", "placed"): "angle",
        ("lib", "other_leg"): "angle",
        ("lib", "flat"): "angle",
        ("lib", "steep"): "angle",
        ("lib", "asin"): "angle",
        ("lib", "obtuse_or_acute"): "angle",
        ("lib", "before_quarter"): "angle",
        ("lib", "acos"): "angle",
    },
    imports={
        "angle": {
            "fast_two_sum": "crate::eft",
            "two_prod_err": "crate::eft",
            "at": "super::dd",
            "ATAN_PARTS": "super::atan_table",
            "atan_rare": "super::inverse",
            "atan2_rare": "super::inverse",
            "asin_rare": "super::inverse",
            "acos_rare": "super::inverse",
        }
    },
    fixed={
        ("dd", "at"): AT_TEXT,
        ("eft", "fma"): FMA_TEXT,
        ("mod", "atan"): "fn atan(x: f64) -> f64 { angle::atan(x) }",
        ("mod", "atan2"): "fn atan2(y: f64, x: f64) -> f64 { angle::atan2(y, x) }",
        ("mod", "asin"): "fn asin(x: f64) -> f64 { angle::asin(x) }",
        ("mod", "acos"): "fn acos(x: f64) -> f64 { angle::acos(x) }",
        ("lib", "row"): "fn row(ah: u64, al: u64, gh: u64, gl: u64) -> (Real, Real, Real, Real)"
        " { ( MaybeNan::new(f64::from_bits(ah)), MaybeNan::new(f64::from_bits(al)),"
        " MaybeNan::new(f64::from_bits(gh)), MaybeNan::new(f64::from_bits(gl)), ) }",
        ("lib", "atan_rare"): "fn atan_rare(x: f64) -> f64"
        " { if x.is_nan() { return f64::NAN; } x.atan_nearest() }",
        ("lib", "atan2_rare"): "fn atan2_rare(y: f64, x: f64) -> f64"
        " { if x.is_nan() || y.is_nan() { return f64::NAN; } y.atan2_nearest(x) }",
        ("lib", "asin_rare"): "fn asin_rare(x: f64) -> f64"
        " { if x.is_nan() { return f64::NAN; } x.asin_nearest() }",
        ("lib", "acos_rare"): "fn acos_rare(x: f64) -> f64"
        " { if x.is_nan() { return f64::NAN; } x.acos_nearest() }",
    },
    heads={
        "lib": "mod tables; use core::num::MaybeNan; use tables::ATAN_PARTS; type Real = MaybeNan<f64>;",
        "rt_tables": "",
    },
    tables=("ATAN_PARTS",),
    table_files=("atan_table", "rt_tables"),
    not_proved=(
        "of `atan`, `atan2`, `asin` and `acos`, the Rust `atan_rare`, `atan2_rare`, `asin_rare` and"
        " `acos_rare` in `inverse.rs`, with `accurate.rs` (Rattle's copies call its own proved"
        " `atan_nearest` and so on)",
    ),
)

TRIG = Unit(
    name="trig",
    rust={
        "wave": f"{FMATH}/wave.rs",
        "wave_table": f"{FMATH}/wave_table.rs",
        "dd": f"{FMATH}/dd.rs",
        "mod": f"{FMATH}/mod.rs",
        "eft": EFT,
    },
    rattle={"lib": "proofs/fmath_trig/src/lib.rt", "rt_tables": "proofs/fmath_trig/src/tables.rt"},
    functions={
        ("lib", "fast_two_sum"): "eft",
        ("lib", "two_prod_err"): "eft",
        ("lib", "reduced"): "wave",
        ("lib", "degrees_reduced"): "wave",
        ("lib", "radians"): "wave",
        ("lib", "wave"): "wave",
        ("lib", "crest"): "wave",
        ("lib", "sine_bend"): "wave",
        ("lib", "cosine_drop"): "wave",
        ("lib", "sin"): "wave",
        ("lib", "cos"): "wave",
        ("lib", "sin_cos"): "wave",
        ("lib", "at_quarter"): "wave",
        ("lib", "fast_sind"): "wave",
        ("lib", "fast_cosd"): "wave",
        ("lib", "quotient"): "wave",
        ("lib", "tan"): "wave",
    },
    imports={
        "wave": {
            "fast_two_sum": "crate::eft",
            "two_prod_err": "crate::eft",
            "at": "super::dd",
            "QUARTERS": "super::wave_table",
            "WAVE": "super::wave_table",
            "sind_rare": "super::degrees",
            "cosd_rare": "super::degrees",
            "sincosd_rare": "super::degrees",
            "sin_rare": "super::trig",
            "cos_rare": "super::trig",
            "sin_cos_rare": "super::trig",
            "tan_rare": "super::trig",
        }
    },
    fixed={
        ("dd", "at"): AT_TEXT,
        ("eft", "fma"): FMA_TEXT,
        ("mod", "sin"): "fn sin(x: f64) -> f64 { wave::sin(x) }",
        ("mod", "cos"): "fn cos(x: f64) -> f64 { wave::cos(x) }",
        ("mod", "sin_cos"): "fn sin_cos(x: f64) -> (f64, f64) { wave::sin_cos(x) }",
        ("mod", "tan"): "fn tan(x: f64) -> f64 { wave::tan(x) }",
        ("mod", "sind"): "fn sind(x: f64) -> f64 { wave::sind(x) }",
        ("mod", "cosd"): "fn cosd(x: f64) -> f64 { wave::cosd(x) }",
        ("mod", "sincosd"): "fn sincosd(x: f64) -> (f64, f64) { wave::sincosd(x) }",
        ("wave", "sind"): "fn sind(x: f64) -> f64"
        " { match fast_sind(x) { Some(sine) => sine, None => sind_rare(x), } }",
        ("wave", "cosd"): "fn cosd(x: f64) -> f64"
        " { match fast_cosd(x) { Some(cosine) => cosine, None => cosd_rare(x), } }",
        ("wave", "sincosd"): "fn sincosd(x: f64) -> (f64, f64) { match (fast_sind(x), fast_cosd(x))"
        " { (Some(sine), Some(cosine)) => (sine, cosine), _ => sincosd_rare(x), } }",
        ("lib", "row"): "fn row(high: u64, low: u64) -> (Real, Real)"
        " { ( MaybeNan::new(f64::from_bits(high)), MaybeNan::new(f64::from_bits(low)), ) }",
        ("lib", "sin_rare"): "fn sin_rare(x: f64) -> f64"
        " { if x.is_nan() { return f64::NAN; } x.sin_almost_nearest() }",
        ("lib", "cos_rare"): "fn cos_rare(x: f64) -> f64"
        " { if x.is_nan() { return f64::NAN; } x.cos_almost_nearest() }",
        ("lib", "sin_cos_rare"): "fn sin_cos_rare(x: f64) -> (f64, f64) { (sin_rare(x), cos_rare(x)) }",
        ("lib", "tan_rare"): "fn tan_rare(x: f64) -> f64"
        " { if x.is_nan() { return f64::NAN; } x.tan_almost_nearest() }",
    },
    heads={
        "lib": "mod tables; use core::num::MaybeNan; use tables::{QUARTERS, WAVE}; type Real = MaybeNan<f64>;",
        "rt_tables": "",
    },
    tables=("WAVE", "QUARTERS"),
    table_files=("wave_table", "rt_tables"),
    not_proved=(
        "of `sin`, `cos`, `sin_cos` and `tan`, the Rust `sin_rare`, `cos_rare`, `sin_cos_rare` and"
        " `tan_rare` in `trig.rs`, with `accurate.rs` (Rattle's copies call its own"
        " `sin_almost_nearest` and so on, proved but for a value within a part in `2^1000` of a tie)",
        "of `sind`, `cosd` and `sincosd`, each result that the fast path does not give: `sind_rare`,"
        " `cosd_rare` and `sincosd_rare` in `degrees.rs`, with `accurate.rs`. They have no copy in"
        " Rattle, so only `fast_sind` and `fast_cosd` are proved",
    ),
)

POWER = Unit(
    name="power",
    rust={"pow": f"{FMATH}/pow.rs", "mod": f"{FMATH}/mod.rs"},
    rattle={"lib": "proofs/fmath_power/src/lib.rt"},
    functions={("lib", "fast_power"): "pow", ("lib", "powf"): "pow"},
    imports={
        "pow": {
            "two_prod_err": "crate::eft",
            "pow2": "super::dd",
            "fast_exp": "super::exp",
            "fast_ln": "super::log",
        },
    },
    fixed={
        ("mod", "powf"): "fn powf(x: f64, y: f64) -> f64 { pow::powf(x, y) }",
        ("lib", "powf_rare"): "fn powf_rare(x: f64, y: f64) -> f64 { x.powf_almost_nearest(y) }",
    },
    heads={
        "lib": "use core::num::MaybeNan; use fmath_exp::{fast_exp, pow2, two_prod_err};"
        " use fmath_log::fast_ln; type Real = MaybeNan<f64>;",
    },
    not_proved=(
        "of `powf`, the Rust `powf_rare` in `pow.rs`, with `ln_dd`, `exp_core` and `accurate.rs` (Rattle's"
        " copy calls its own `powf_almost_nearest`, proved but for a value within a part in `2^1000` of a tie)",
    ),
)

POWI = Unit(
    name="powi",
    rust={"whole_power": f"{FMATH}/whole_power.rs", "mod": f"{FMATH}/mod.rs", "eft": EFT},
    rattle={"lib": "proofs/fmath_powi/src/lib.rt"},
    functions={
        ("lib", "fast_two_sum"): "eft",
        ("lib", "two_prod_err"): "eft",
        ("lib", "power"): "whole_power",
        ("lib", "inverse"): "whole_power",
        ("lib", "powi"): "whole_power",
    },
    imports={
        "whole_power": {
            "fast_two_sum": "crate::eft",
            "two_prod_err": "crate::eft",
            "powi_rare": "super::pow",
        }
    },
    fixed={
        ("eft", "fma"): FMA_TEXT,
        ("mod", "powi"): "fn powi(x: f64, n: i32) -> f64 { whole_power::powi(x, n) }",
        ("lib", "powi_rare"): "fn powi_rare(x: f64, n: i32) -> f64 { x.powf_almost_nearest(n as f64) }",
    },
    heads={"lib": "use core::num::MaybeNan; type Real = MaybeNan<f64>;"},
    not_proved=(
        "of `powi`, the Rust `powi_rare` in `pow.rs`, with `accurate.rs` (Rattle's copy calls its own"
        " `powf_almost_nearest`, proved but for a value within a part in `2^1000` of a tie; the proof shows"
        " that no power with `|n|` of at most 17 is so near one)",
    ),
)

UNITS = (EXP, ROOTS, LOG, ANGLE, TRIG, POWER, POWI)
