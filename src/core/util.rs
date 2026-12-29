//! Assertion, rounding/math, string, curved-geometry guard, and progress utilities
//! matching GEOS 3.15.1 (`util.h`, `Assert`, `math`, `string`, `Progress`).

use std::fmt;

use crate::core::error::{GeosError, GeosResult};

/// Returns `Err(GeosError::UnsupportedOperation)` when `has_curved_components` is true.
///
/// Mirrors `geos::util::ensureNoCurvedComponents`.
#[inline]
pub fn ensure_no_curved_components(has_curved_components: bool) -> GeosResult<()> {
    if has_curved_components {
        Err(GeosError::unsupported_operation(
            "Curved geometry components are not supported.",
        ))
    } else {
        Ok(())
    }
}

/// Returns `Err(GeosError::UnsupportedOperation)` when `has_curved_types` is true.
///
/// Mirrors `geos::util::ensureNoCurvedTypes`.
#[inline]
pub fn ensure_no_curved_types(has_curved_types: bool) -> GeosResult<()> {
    if has_curved_types {
        Err(GeosError::unsupported_operation(
            "Curved geometry types are not supported.",
        ))
    } else {
        Ok(())
    }
}

/// Assertion helpers returning [`GeosError::AssertionFailed`] instead of panicking.
///
/// Mirrors `geos::util::Assert`.
pub struct Assert;

impl Assert {
    /// Returns `Ok(())` if `assertion` is true, else `Err(GeosError::AssertionFailed(""))`.
    #[inline]
    pub fn is_true(assertion: bool) -> GeosResult<()> {
        Self::is_true_msg(assertion, "")
    }

    /// Returns `Ok(())` if `assertion` is true, else `Err(GeosError::AssertionFailed(message))`.
    #[inline]
    pub fn is_true_msg(assertion: bool, message: &str) -> GeosResult<()> {
        if assertion {
            Ok(())
        } else {
            Err(GeosError::assertion_failed(message))
        }
    }

    /// Returns `Ok(())` if `value` is `Some`, else `Err(GeosError::AssertionFailed(message))`.
    ///
    /// Mirrors `geos::util::Assert::isNotNull`.
    #[inline]
    pub fn is_some<T>(value: Option<&T>, message: &str) -> GeosResult<()> {
        Self::is_true_msg(value.is_some(), message)
    }

    /// Checks value equality, returning an `AssertionFailed` error formatted like GEOS `Assert::equals`.
    pub fn equals<T: PartialEq + fmt::Display>(
        expected: &T,
        actual: &T,
        message: &str,
    ) -> GeosResult<()> {
        if actual == expected {
            Ok(())
        } else if message.is_empty() {
            Err(GeosError::assertion_failed(format!(
                "Expected {expected} but encountered {actual}"
            )))
        } else {
            Err(GeosError::assertion_failed(format!(
                "Expected {expected} but encountered {actual}: {message}"
            )))
        }
    }

    /// Checks 2D coordinate equality, matching `Assert::equals(CoordinateXY, CoordinateXY, message)`.
    pub fn equals_xy(expected: (f64, f64), actual: (f64, f64), message: &str) -> GeosResult<()> {
        if actual == expected {
            Ok(())
        } else if message.is_empty() {
            Err(GeosError::assertion_failed(format!(
                "Expected {} {} but encountered {} {}",
                expected.0, expected.1, actual.0, actual.1
            )))
        } else {
            Err(GeosError::assertion_failed(format!(
                "Expected {} {} but encountered {} {}: {message}",
                expected.0, expected.1, actual.0, actual.1
            )))
        }
    }

    /// Unconditionally returns `Err(GeosError::AssertionFailed("Should never reach here"))`.
    #[inline]
    pub fn should_never_reach_here() -> GeosError {
        Self::should_never_reach_here_msg("")
    }

    /// Unconditionally returns `Err`-ready `GeosError::AssertionFailed` with an optional suffix.
    #[inline]
    pub fn should_never_reach_here_msg(message: &str) -> GeosError {
        if message.is_empty() {
            GeosError::assertion_failed("Should never reach here")
        } else {
            GeosError::assertion_failed(format!("Should never reach here: {message}"))
        }
    }
}

/// Symmetric rounding algorithm (ties away from zero), matching `geos::util::sym_round`.
#[inline]
pub fn sym_round(val: f64) -> f64 {
    if !val.is_finite() {
        return val;
    }
    let n = val.trunc();
    let f = (val - n).abs();
    if val >= 0.0 {
        if f < 0.5 {
            val.floor()
        } else if f > 0.5 {
            val.ceil()
        } else {
            n + 1.0
        }
    } else if f < 0.5 {
        val.ceil()
    } else if f > 0.5 {
        val.floor()
    } else {
        n - 1.0
    }
}

/// Asymmetric rounding algorithm (ties toward +infinity), equivalent to Java `Math.round()`
/// and `geos::util::java_math_round`.
#[inline]
pub fn java_math_round(val: f64) -> f64 {
    if !val.is_finite() {
        return val;
    }
    let n = val.trunc();
    let f = (val - n).abs();
    if val >= 0.0 {
        if f < 0.5 {
            val.floor()
        } else if f > 0.5 {
            val.ceil()
        } else {
            n + 1.0
        }
    } else if f < 0.5 {
        val.ceil()
    } else if f > 0.5 {
        val.floor()
    } else {
        n
    }
}

/// Round-half-to-even implementation matching Java `Math.rint()` and `geos::util::rint_vc`.
#[inline]
pub fn rint_vc(val: f64) -> f64 {
    if !val.is_finite() {
        return val;
    }
    let n = val.trunc();
    let f = (val - n).abs();
    if val >= 0.0 {
        if f < 0.5 {
            val.floor()
        } else if f > 0.5 {
            val.ceil()
        } else if (n / 2.0).floor() == n / 2.0 {
            n
        } else {
            n + 1.0
        }
    } else if f < 0.5 {
        val.ceil()
    } else if f > 0.5 {
        val.floor()
    } else if (n / 2.0).floor() == n / 2.0 {
        n
    } else {
        n - 1.0
    }
}

/// Default GEOS rounding method (`geos::util::round`), delegating to [`java_math_round`].
#[inline]
pub fn round(val: f64) -> f64 {
    java_math_round(val)
}

/// Clamps `x` into `[min, max]` without panicking on unordered or `NaN` bounds,
/// matching `geos::util::clamp`.
#[inline]
#[allow(clippy::manual_clamp)]
pub fn clamp(x: f64, min: f64, max: f64) -> f64 {
    if x < min {
        min
    } else if x > max {
        max
    } else {
        x
    }
}

/// Returns `true` if `s` ends with `suffix` (`geos::util::endsWith`).
#[inline]
pub fn ends_with(s: &str, suffix: &str) -> bool {
    s.ends_with(suffix)
}

/// Returns `true` if `s` ends with `suffix` (`geos::util::endsWith(s, char)`).
#[inline]
pub fn ends_with_char(s: &str, suffix: char) -> bool {
    s.ends_with(suffix)
}

/// Returns `true` if `s` starts with `prefix` (`geos::util::startsWith`).
#[inline]
pub fn starts_with(s: &str, prefix: &str) -> bool {
    s.starts_with(prefix)
}

/// Returns `true` if `s` starts with `prefix` (`geos::util::startsWith(s, char)`).
#[inline]
pub fn starts_with_char(s: &str, prefix: char) -> bool {
    s.starts_with(prefix)
}

/// Returns an ASCII-uppercased copy of `s` (matching C-locale `std::toupper` in `geos::util::toUpper`).
#[inline]
pub fn to_upper(s: &str) -> String {
    s.to_ascii_uppercase()
}

/// Uppercases ASCII characters in `s` in place (`geos::util::toUpper`).
#[inline]
pub fn to_upper_in_place(s: &mut str) {
    s.make_ascii_uppercase();
}

/// Borrowed progress callback type mirroring `geos::util::ProgressFunction`.
///
/// The callback receives a progress ratio in `[0.0, 1.0]` and an optional message.
/// Returning `Err(GeosError::Interrupted(_))` requests cancellation.
pub type ProgressFn<'a> = &'a mut dyn FnMut(f64, Option<&str>) -> GeosResult<()>;

/// Invokes `progress_fn` every `notification_interval` iterations.
///
/// Mirrors `geos::util::ProgressFunctionIteration`.
pub fn progress_function_iteration<F>(
    progress_fn: &mut F,
    i: usize,
    iter_count: usize,
    i_notify: &mut usize,
    notification_interval: usize,
) -> GeosResult<()>
where
    F: FnMut(f64, Option<&str>) -> GeosResult<()> + ?Sized,
{
    if notification_interval <= 1 || *i_notify + 1 >= notification_interval {
        let ratio = (i + 1) as f64 / iter_count as f64;
        progress_fn(ratio, None)?;
        *i_notify = 0;
    } else {
        *i_notify += 1;
    }
    Ok(())
}

/// Creates a scaled progress callback mapping sub-operation `[0.0, 1.0]` into
/// `[ratio_min, ratio_max]` of the outer progress callback.
///
/// Mirrors `geos::util::CreateScaledProgressFunction`.
pub fn create_scaled_progress_function<'a, F>(
    ratio_min: f64,
    ratio_max: f64,
    progress_fn: &'a mut F,
) -> impl FnMut(f64, Option<&str>) -> GeosResult<()> + 'a
where
    F: FnMut(f64, Option<&str>) -> GeosResult<()> + ?Sized,
{
    move |ratio: f64, msg: Option<&str>| {
        progress_fn(ratio_min + (ratio_max - ratio_min) * ratio, msg)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn curved_guards() {
        assert!(ensure_no_curved_components(false).is_ok());
        assert_eq!(
            ensure_no_curved_components(true).unwrap_err().to_string(),
            "UnsupportedOperationException: Curved geometry components are not supported."
        );
        assert!(ensure_no_curved_types(false).is_ok());
        assert_eq!(
            ensure_no_curved_types(true).unwrap_err().to_string(),
            "UnsupportedOperationException: Curved geometry types are not supported."
        );
    }

    #[test]
    fn assert_helpers() {
        assert!(Assert::is_true(true).is_ok());
        assert_eq!(
            Assert::is_true(false).unwrap_err(),
            GeosError::AssertionFailed(String::new())
        );
        assert_eq!(
            Assert::is_true_msg(false, "invariant").unwrap_err(),
            GeosError::AssertionFailed("invariant".to_owned())
        );

        let val = 7;
        assert!(Assert::is_some(Some(&val), "must exist").is_ok());
        assert_eq!(
            Assert::is_some::<i32>(None, "missing").unwrap_err(),
            GeosError::AssertionFailed("missing".to_owned())
        );

        assert!(Assert::equals(&42, &42, "").is_ok());
        assert_eq!(
            Assert::equals(&1, &2, "").unwrap_err().message(),
            "Expected 1 but encountered 2"
        );
        assert_eq!(
            Assert::equals(&1, &2, "mismatch").unwrap_err().message(),
            "Expected 1 but encountered 2: mismatch"
        );

        assert!(Assert::equals_xy((1.0, 2.0), (1.0, 2.0), "").is_ok());
        assert_eq!(
            Assert::equals_xy((1.0, 2.0), (3.0, 4.0), "pt")
                .unwrap_err()
                .message(),
            "Expected 1 2 but encountered 3 4: pt"
        );

        assert_eq!(
            Assert::should_never_reach_here().message(),
            "Should never reach here"
        );
        assert_eq!(
            Assert::should_never_reach_here_msg("branch X").message(),
            "Should never reach here: branch X"
        );
    }

    #[test]
    fn rounding_modes_match_geos_cpp() {
        // sym_round: ties away from zero
        assert_eq!(sym_round(0.0), 0.0);
        assert_eq!(sym_round(0.4), 0.0);
        assert_eq!(sym_round(0.5), 1.0);
        assert_eq!(sym_round(1.5), 2.0);
        assert_eq!(sym_round(2.5), 3.0);
        assert_eq!(sym_round(-0.4), 0.0);
        assert_eq!(sym_round(-0.5), -1.0);
        assert_eq!(sym_round(-1.5), -2.0);
        assert_eq!(sym_round(-2.5), -3.0);
        // 0.5 - 1 ulp must round to 0.0, not 1.0
        let below_half = f64::from_bits(0.5_f64.to_bits() - 1);
        assert_eq!(sym_round(below_half), 0.0);
        assert_eq!(java_math_round(below_half), 0.0);
        assert_eq!(rint_vc(below_half), 0.0);

        // java_math_round / round: ties toward +infinity
        assert_eq!(java_math_round(0.5), 1.0);
        assert_eq!(java_math_round(1.5), 2.0);
        assert_eq!(java_math_round(2.5), 3.0);
        assert_eq!(java_math_round(-0.5), 0.0);
        assert_eq!(java_math_round(-1.5), -1.0);
        assert_eq!(java_math_round(-2.5), -2.0);
        assert_eq!(java_math_round(-1.6), -2.0);
        assert_eq!(round(-1.5), -1.0);

        // rint_vc: ties to even
        assert_eq!(rint_vc(0.5), 0.0);
        assert_eq!(rint_vc(1.5), 2.0);
        assert_eq!(rint_vc(2.5), 2.0);
        assert_eq!(rint_vc(3.5), 4.0);
        assert_eq!(rint_vc(-0.5), 0.0);
        assert_eq!(rint_vc(-1.5), -2.0);
        assert_eq!(rint_vc(-2.5), -2.0);
        assert_eq!(rint_vc(-3.5), -4.0);

        // Non-finite values
        assert!(sym_round(f64::NAN).is_nan());
        assert_eq!(sym_round(f64::INFINITY), f64::INFINITY);
        assert_eq!(sym_round(f64::NEG_INFINITY), f64::NEG_INFINITY);
        assert!(java_math_round(f64::NAN).is_nan());
        assert_eq!(java_math_round(f64::INFINITY), f64::INFINITY);
        assert_eq!(java_math_round(f64::NEG_INFINITY), f64::NEG_INFINITY);
        assert!(rint_vc(f64::NAN).is_nan());
        assert_eq!(rint_vc(f64::INFINITY), f64::INFINITY);
        assert_eq!(rint_vc(f64::NEG_INFINITY), f64::NEG_INFINITY);
    }

    #[test]
    fn clamp_semantics() {
        assert_eq!(clamp(5.0, 0.0, 10.0), 5.0);
        assert_eq!(clamp(-1.0, 0.0, 10.0), 0.0);
        assert_eq!(clamp(12.0, 0.0, 10.0), 10.0);
        assert!(clamp(f64::NAN, 0.0, 10.0).is_nan());
    }

    #[test]
    fn string_helpers() {
        assert!(ends_with("POINT ZM", "ZM"));
        assert!(!ends_with("ZM", "POINT ZM"));
        assert!(ends_with_char("POINT Z", 'Z'));
        assert!(!ends_with_char("", 'Z'));
        assert!(starts_with("POLYGON EMPTY", "POLYGON"));
        assert!(!starts_with("POLY", "POLYGON"));
        assert!(starts_with_char("POINT", 'P'));
        assert!(!starts_with_char("", 'P'));

        assert_eq!(to_upper("Point zM"), "POINT ZM");
        let mut s = String::from("LineString");
        to_upper_in_place(&mut s);
        assert_eq!(s, "LINESTRING");
    }

    #[test]
    fn progress_iteration_and_scaling() {
        let mut recorded: Vec<(f64, Option<String>)> = Vec::new();
        {
            let mut cb = |ratio: f64, msg: Option<&str>| -> GeosResult<()> {
                recorded.push((ratio, msg.map(str::to_owned)));
                Ok(())
            };

            let iter_count = 10;
            let interval = 2;
            let mut i_notify = 0;
            for i in 0..iter_count {
                progress_function_iteration(&mut cb, i, iter_count, &mut i_notify, interval)
                    .unwrap();
            }
        }
        assert_eq!(recorded.len(), 5);
        assert!((recorded[0].0 - 0.2).abs() < 1e-12);
        assert!((recorded[4].0 - 1.0).abs() < 1e-12);

        recorded.clear();
        {
            let mut cb = |ratio: f64, msg: Option<&str>| -> GeosResult<()> {
                recorded.push((ratio, msg.map(str::to_owned)));
                Ok(())
            };
            let mut scaled = create_scaled_progress_function(0.25, 0.75, &mut cb);
            scaled(0.0, Some("start")).unwrap();
            scaled(0.5, None).unwrap();
            scaled(1.0, Some("done")).unwrap();
        }
        assert_eq!(recorded.len(), 3);
        assert!((recorded[0].0 - 0.25).abs() < 1e-12);
        assert_eq!(recorded[0].1.as_deref(), Some("start"));
        assert!((recorded[1].0 - 0.50).abs() < 1e-12);
        assert_eq!(recorded[1].1, None);
        assert!((recorded[2].0 - 0.75).abs() < 1e-12);
        assert_eq!(recorded[2].1.as_deref(), Some("done"));

        // Interruption propagation
        let mut cancel_cb =
            |_ratio: f64, _msg: Option<&str>| -> GeosResult<()> { Err(GeosError::interrupted()) };
        let mut notify = 0;
        let res = progress_function_iteration(&mut cancel_cb, 0, 10, &mut notify, 1);
        assert_eq!(res.unwrap_err(), GeosError::interrupted());
    }
}
