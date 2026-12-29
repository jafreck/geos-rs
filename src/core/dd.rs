//! Exact non-FMA IEEE-754 106-bit DoubleDouble (`DD`) arithmetic matching GEOS 3.15.1
//! (`include/geos/math/DD.h` and `src/math/DD.cpp`).
//!
//! Each value is represented as an unevaluated sum `hi + lo` of two IEEE-754 `f64` numbers
//! where `|lo| <= 0.5 * ulp(hi)`. All operations strictly use standard non-FMA IEEE-754
//! arithmetic (`+`, `-`, `*`, `/`, never `mul_add`) with identical evaluation order to
//! C++ GEOS compiled with `-ffp-contract=off`.

use std::cmp::Ordering;
use std::fmt;
use std::ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Sub, SubAssign};

/// Dekker splitting constant `2^27 + 1` for IEEE-754 binary64.
const SPLIT: f64 = 134_217_729.0;

/// Extended-precision 106-bit floating-point number (`geos::math::DD`).
#[derive(Debug, Clone, Copy)]
pub struct DD {
    hi: f64,
    lo: f64,
}

impl DD {
    /// Zero (`0.0 + 0.0`).
    pub const ZERO: Self = Self { hi: 0.0, lo: 0.0 };

    /// One (`1.0 + 0.0`).
    pub const ONE: Self = Self { hi: 1.0, lo: 0.0 };

    /// Quiet NaN (`DD` with `hi = NaN`).
    pub const NAN: Self = Self {
        hi: f64::NAN,
        lo: 0.0,
    };

    /// Constructs a `DD` from explicit `(hi, lo)` components.
    #[inline]
    pub const fn new(hi: f64, lo: f64) -> Self {
        Self { hi, lo }
    }

    /// Constructs a `DD` from a single `f64` value `(x, 0.0)`.
    #[inline]
    pub const fn from_f64(x: f64) -> Self {
        Self { hi: x, lo: 0.0 }
    }

    /// Returns the high-order component.
    #[inline]
    pub const fn hi(self) -> f64 {
        self.hi
    }

    /// Returns the low-order component.
    #[inline]
    pub const fn lo(self) -> f64 {
        self.lo
    }

    /// Returns `true` if this value is infinite (`std::isinf(hi)`).
    #[inline]
    pub fn is_inf(self) -> bool {
        self.hi.is_infinite()
    }

    /// Returns `true` if this value is NaN (`std::isnan(hi)`).
    #[inline]
    pub fn is_nan(self) -> bool {
        self.hi.is_nan()
    }

    /// Returns `true` if this value is strictly less than zero.
    #[inline]
    pub fn is_negative(self) -> bool {
        self.hi < 0.0 || (self.hi == 0.0 && self.lo < 0.0)
    }

    /// Returns `true` if this value is strictly greater than zero.
    #[inline]
    pub fn is_positive(self) -> bool {
        self.hi > 0.0 || (self.hi == 0.0 && self.lo > 0.0)
    }

    /// Returns `true` if both `hi` and `lo` are zero.
    #[inline]
    pub fn is_zero(self) -> bool {
        self.hi == 0.0 && self.lo == 0.0
    }

    /// Returns `-1`, `0`, or `1` according to the sign of this value (`DD::signum`).
    #[inline]
    pub fn signum(self) -> i32 {
        if self.hi > 0.0 {
            return 1;
        }
        if self.hi < 0.0 {
            return -1;
        }
        if self.lo > 0.0 {
            return 1;
        }
        if self.lo < 0.0 {
            return -1;
        }
        0
    }

    /// Converts this value to the nearest `f64` (`hi + lo`, matching `DD::doubleValue`).
    #[inline]
    pub fn double_value(self) -> f64 {
        self.hi + self.lo
    }

    /// Alias for [`DD::double_value`] matching `DD::ToDouble`.
    #[inline]
    pub fn to_double(self) -> f64 {
        self.double_value()
    }

    /// Converts the high-order word to `i32` (`DD::intValue`).
    #[inline]
    pub fn int_value(self) -> i32 {
        self.hi as i32
    }

    /// Adds `(yhi, ylo)` to `self` in place (`DD::selfAdd(double, double)`).
    #[inline]
    pub fn self_add_parts(&mut self, yhi: f64, ylo: f64) {
        let s_big = self.hi + yhi;
        let t_big = self.lo + ylo;
        let mut e = s_big - self.hi;
        let f = t_big - self.lo;
        let mut s = s_big - e;
        let mut t = t_big - f;
        s = (yhi - e) + (self.hi - s);
        t = (ylo - f) + (self.lo - t);
        e = s + t_big;
        let h_big = s_big + e;
        let h = e + (s_big - h_big);
        e = t + h;

        let zhi = h_big + e;
        let zlo = e + (h_big - zhi);
        self.hi = zhi;
        self.lo = zlo;
    }

    /// Adds `y` to `self` in place (`DD::selfAdd(const DD&)`).
    #[inline]
    pub fn self_add(&mut self, y: Self) {
        self.self_add_parts(y.hi, y.lo);
    }

    /// Adds `y` to `self` in place (`DD::selfAdd(double)`).
    #[inline]
    pub fn self_add_f64(&mut self, y: f64) {
        let s_big = self.hi + y;
        let e = s_big - self.hi;
        let mut s = s_big - e;
        s = (y - e) + (self.hi - s);
        let f = s + self.lo;
        let h_big = s_big + f;
        let h = f + (s_big - h_big);
        self.hi = h_big + h;
        self.lo = h + (h_big - self.hi);
    }

    /// Subtracts `(p_hi, p_lo)` from `self` in place (`DD::selfSubtract(double, double)`).
    #[inline]
    pub fn self_subtract_parts(&mut self, p_hi: f64, p_lo: f64) {
        self.self_add_parts(-p_hi, -p_lo);
    }

    /// Subtracts `d` from `self` in place (`DD::selfSubtract(const DD&)`).
    #[inline]
    pub fn self_subtract(&mut self, d: Self) {
        self.self_add_parts(-d.hi, -d.lo);
    }

    /// Subtracts `y` from `self` in place (`DD::selfSubtract(double)`).
    #[inline]
    pub fn self_subtract_f64(&mut self, y: f64) {
        self.self_add_parts(-y, 0.0);
    }

    /// Multiplies `self` by `(yhi, ylo)` in place (`DD::selfMultiply(double, double)`).
    #[inline]
    pub fn self_multiply_parts(&mut self, yhi: f64, ylo: f64) {
        let mut c_big = SPLIT * self.hi;
        let mut hx = c_big - self.hi;
        let mut c = SPLIT * yhi;
        hx = c_big - hx;
        let tx = self.hi - hx;
        let mut hy = c - yhi;
        c_big = self.hi * yhi;
        hy = c - hy;
        let ty = yhi - hy;
        c = ((((hx * hy - c_big) + hx * ty) + tx * hy) + tx * ty) + (self.hi * ylo + self.lo * yhi);
        let zhi = c_big + c;
        hx = c_big - zhi;
        let zlo = c + hx;
        self.hi = zhi;
        self.lo = zlo;
    }

    /// Multiplies `self` by `d` in place (`DD::selfMultiply(const DD&)`).
    #[inline]
    pub fn self_multiply(&mut self, d: Self) {
        self.self_multiply_parts(d.hi, d.lo);
    }

    /// Multiplies `self` by `y` in place (`DD::selfMultiply(double)`).
    #[inline]
    pub fn self_multiply_f64(&mut self, y: f64) {
        self.self_multiply_parts(y, 0.0);
    }

    /// Divides `self` by `(yhi, ylo)` in place (`DD::selfDivide(double, double)`).
    #[inline]
    pub fn self_divide_parts(&mut self, yhi: f64, ylo: f64) {
        let c_big = self.hi / yhi;
        let mut c = SPLIT * c_big;
        let mut hc = c - c_big;
        let mut u = SPLIT * yhi;
        hc = c - hc;
        let tc = c_big - hc;
        let mut hy = u - yhi;
        let u_big = c_big * yhi;
        hy = u - hy;
        let ty = yhi - hy;
        u = (((hc * hy - u_big) + hc * ty) + tc * hy) + tc * ty;
        c = ((((self.hi - u_big) - u) + self.lo) - c_big * ylo) / yhi;
        u = c_big + c;
        self.hi = u;
        self.lo = (c_big - u) + c;
    }

    /// Divides `self` by `d` in place (`DD::selfDivide(const DD&)`).
    #[inline]
    pub fn self_divide(&mut self, d: Self) {
        self.self_divide_parts(d.hi, d.lo);
    }

    /// Divides `self` by `y` in place (`DD::selfDivide(double)`).
    #[inline]
    pub fn self_divide_f64(&mut self, y: f64) {
        self.self_divide_parts(y, 0.0);
    }

    /// Returns `-self` (preserving NaN, matching `DD::negate`).
    #[inline]
    pub fn negate(self) -> Self {
        if self.is_nan() {
            return self;
        }
        Self {
            hi: -self.hi,
            lo: -self.lo,
        }
    }

    /// Returns `1.0 / self` (`DD::reciprocal`).
    #[inline]
    pub fn reciprocal(self) -> Self {
        let c_big = 1.0 / self.hi;
        let mut c = SPLIT * c_big;
        let mut hc = c - c_big;
        let mut u = SPLIT * self.hi;
        hc = c - hc;
        let tc = c_big - hc;
        let mut hy = u - self.hi;
        let u_big = c_big * self.hi;
        hy = u - hy;
        let ty = self.hi - hy;
        u = (((hc * hy - u_big) + hc * ty) + tc * hy) + tc * ty;
        c = (((1.0 - u_big) - u) - c_big * self.lo) / self.hi;
        let zhi = c_big + c;
        let zlo = (c_big - zhi) + c;
        Self { hi: zhi, lo: zlo }
    }

    /// Returns the largest integral value less than or equal to `self` (`DD::floor`).
    #[inline]
    pub fn floor(self) -> Self {
        if self.is_nan() {
            return self;
        }
        let fhi = self.hi.floor();
        let mut flo = 0.0;
        if fhi == self.hi {
            flo = self.lo.floor();
        }
        Self { hi: fhi, lo: flo }
    }

    /// Returns the smallest integral value greater than or equal to `self` (`DD::ceil`).
    #[inline]
    pub fn ceil(self) -> Self {
        if self.is_nan() {
            return self;
        }
        let fhi = self.hi.ceil();
        let mut flo = 0.0;
        if fhi == self.hi {
            flo = self.lo.ceil();
        }
        Self { hi: fhi, lo: flo }
    }

    /// Returns the nearest integral value using `(self + 0.5).floor()` (`DD::rint`).
    #[inline]
    pub fn rint(self) -> Self {
        if self.is_nan() {
            return self;
        }
        (self + 0.5).floor()
    }

    /// Truncates toward zero (`DD::trunc`).
    #[inline]
    pub fn trunc(self) -> Self {
        if self.is_nan() {
            return self;
        }
        if self.is_positive() {
            self.floor()
        } else {
            self.ceil()
        }
    }

    /// Returns the absolute value (`DD::abs`).
    #[inline]
    pub fn abs(self) -> Self {
        if self.is_nan() {
            return self;
        }
        if self.is_negative() {
            self.negate()
        } else {
            self
        }
    }

    /// Computes the 2x2 determinant `x1 * y2 - y1 * x2` (`DD::determinant`).
    #[inline]
    pub fn determinant(x1: Self, y1: Self, x2: Self, y2: Self) -> Self {
        (x1 * y2) - (y1 * x2)
    }

    /// Computes the 2x2 determinant of four `f64` values in 106-bit precision.
    #[inline]
    pub fn determinant_f64(x1: f64, y1: f64, x2: f64, y2: f64) -> Self {
        Self::determinant(
            Self::from_f64(x1),
            Self::from_f64(y1),
            Self::from_f64(x2),
            Self::from_f64(y2),
        )
    }

    /// Raises `self` to an integer power using binary exponentiation (`DD::pow`).
    pub fn pow(self, exp: i32) -> Self {
        if exp == 0 {
            return Self::ONE;
        }

        let mut r = self;
        let mut s = Self::ONE;
        let mut n = exp.unsigned_abs();

        if n > 1 {
            while n > 0 {
                if n % 2 == 1 {
                    s.self_multiply(r);
                }
                n /= 2;
                if n > 0 {
                    r = r * r;
                }
            }
        } else {
            s = r;
        }

        if exp < 0 {
            return s.reciprocal();
        }
        s
    }
}

impl Default for DD {
    #[inline]
    fn default() -> Self {
        Self::ZERO
    }
}

impl From<f64> for DD {
    #[inline]
    fn from(x: f64) -> Self {
        Self::from_f64(x)
    }
}

impl From<i32> for DD {
    #[inline]
    fn from(x: i32) -> Self {
        Self::from_f64(f64::from(x))
    }
}

impl PartialEq for DD {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.hi == other.hi && self.lo == other.lo
    }
}

impl PartialOrd for DD {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        match self.hi.partial_cmp(&other.hi) {
            Some(Ordering::Equal) => self.lo.partial_cmp(&other.lo),
            ord => ord,
        }
    }
}

impl Add for DD {
    type Output = Self;

    #[inline]
    fn add(mut self, rhs: Self) -> Self::Output {
        self.self_add(rhs);
        self
    }
}

impl Add<f64> for DD {
    type Output = Self;

    #[inline]
    fn add(mut self, rhs: f64) -> Self::Output {
        self.self_add_f64(rhs);
        self
    }
}

impl Add<DD> for f64 {
    type Output = DD;

    #[inline]
    fn add(self, rhs: DD) -> Self::Output {
        DD::from_f64(self) + rhs
    }
}

impl AddAssign for DD {
    #[inline]
    fn add_assign(&mut self, rhs: Self) {
        self.self_add(rhs);
    }
}

impl AddAssign<f64> for DD {
    #[inline]
    fn add_assign(&mut self, rhs: f64) {
        self.self_add_f64(rhs);
    }
}

impl Sub for DD {
    type Output = Self;

    #[inline]
    fn sub(mut self, rhs: Self) -> Self::Output {
        self.self_subtract(rhs);
        self
    }
}

impl Sub<f64> for DD {
    type Output = Self;

    #[inline]
    fn sub(mut self, rhs: f64) -> Self::Output {
        self.self_subtract_f64(rhs);
        self
    }
}

impl Sub<DD> for f64 {
    type Output = DD;

    #[inline]
    fn sub(self, rhs: DD) -> Self::Output {
        DD::from_f64(self) - rhs
    }
}

impl SubAssign for DD {
    #[inline]
    fn sub_assign(&mut self, rhs: Self) {
        self.self_subtract(rhs);
    }
}

impl SubAssign<f64> for DD {
    #[inline]
    fn sub_assign(&mut self, rhs: f64) {
        self.self_subtract_f64(rhs);
    }
}

impl Mul for DD {
    type Output = Self;

    #[inline]
    fn mul(mut self, rhs: Self) -> Self::Output {
        self.self_multiply(rhs);
        self
    }
}

impl Mul<f64> for DD {
    type Output = Self;

    #[inline]
    fn mul(mut self, rhs: f64) -> Self::Output {
        self.self_multiply_f64(rhs);
        self
    }
}

impl Mul<DD> for f64 {
    type Output = DD;

    #[inline]
    fn mul(self, rhs: DD) -> Self::Output {
        DD::from_f64(self) * rhs
    }
}

impl MulAssign for DD {
    #[inline]
    fn mul_assign(&mut self, rhs: Self) {
        self.self_multiply(rhs);
    }
}

impl MulAssign<f64> for DD {
    #[inline]
    fn mul_assign(&mut self, rhs: f64) {
        self.self_multiply_f64(rhs);
    }
}

impl Div for DD {
    type Output = Self;

    #[inline]
    fn div(mut self, rhs: Self) -> Self::Output {
        self.self_divide(rhs);
        self
    }
}

impl Div<f64> for DD {
    type Output = Self;

    #[inline]
    fn div(mut self, rhs: f64) -> Self::Output {
        self.self_divide_f64(rhs);
        self
    }
}

impl Div<DD> for f64 {
    type Output = DD;

    #[inline]
    fn div(self, rhs: DD) -> Self::Output {
        DD::from_f64(self) / rhs
    }
}

impl DivAssign for DD {
    #[inline]
    fn div_assign(&mut self, rhs: Self) {
        self.self_divide(rhs);
    }
}

impl DivAssign<f64> for DD {
    #[inline]
    fn div_assign(&mut self, rhs: f64) {
        self.self_divide_f64(rhs);
    }
}

impl Neg for DD {
    type Output = Self;

    #[inline]
    fn neg(self) -> Self::Output {
        self.negate()
    }
}

impl fmt::Display for DD {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.double_value())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constructors_predicates_and_comparisons() {
        let z = DD::default();
        assert!(z.is_zero());
        assert!(!z.is_positive());
        assert!(!z.is_negative());
        assert_eq!(z.signum(), 0);
        assert_eq!(z.double_value(), 0.0);
        assert_eq!(z.to_double(), 0.0);
        assert_eq!(z.int_value(), 0);

        let pos_tiny = DD::new(0.0, 1e-30);
        assert!(pos_tiny.is_positive());
        assert!(!pos_tiny.is_negative());
        assert!(!pos_tiny.is_zero());
        assert_eq!(pos_tiny.signum(), 1);

        let neg_tiny = DD::new(0.0, -1e-30);
        assert!(neg_tiny.is_negative());
        assert!(!neg_tiny.is_positive());
        assert_eq!(neg_tiny.signum(), -1);
        assert!(neg_tiny < z);
        assert!(z < pos_tiny);
        assert!(pos_tiny > neg_tiny);
        assert!(DD::new(1.0, 1e-20) > DD::new(1.0, 0.0));
        assert!(DD::new(1.0, -1e-20) < DD::new(1.0, 0.0));

        assert!(DD::NAN.is_nan());
        assert_ne!(DD::NAN, DD::NAN);
        assert_eq!(DD::NAN.partial_cmp(&DD::ZERO), None);
        assert!(!DD::NAN.lt(&DD::ZERO));
        assert!(!DD::NAN.gt(&DD::ZERO));
        assert!(DD::from_f64(f64::INFINITY).is_inf());
        assert!(DD::from_f64(f64::NEG_INFINITY).is_inf());
    }

    #[test]
    fn precision_106_bit_add_sub_mul_div() {
        // Exact addition beyond 53-bit double precision: 1.0 + 2^-80 - 1.0 == 2^-80
        let eps = 2.0_f64.powi(-80);
        let sum = DD::ONE + eps;
        assert_eq!(sum.hi(), 1.0);
        assert_eq!(sum.lo(), eps);
        let diff = sum - 1.0;
        assert_eq!(diff.double_value(), eps);

        // Exact Dekker product: (1 + 2^-52)^2 - (1 + 2^-51) == 2^-104
        let a = DD::from_f64(1.0 + 2.0_f64.powi(-52));
        let prod = a * a;
        let rem = prod - DD::from_f64(1.0 + 2.0_f64.powi(-51));
        assert_eq!(rem.double_value(), 2.0_f64.powi(-104));

        // Division and reciprocal accuracy (~106 bits ~ 1e-32)
        let third = DD::ONE / 3.0;
        let err = (third * 3.0 - DD::ONE).abs().double_value();
        assert!(err < 1e-31, "1/3 * 3 error too large: {err:e}");

        let recip3 = DD::from_f64(3.0).reciprocal();
        let recip_err = (recip3 * 3.0 - DD::ONE).abs().double_value();
        assert!(
            recip_err < 1e-31,
            "reciprocal(3) * 3 error too large: {recip_err:e}"
        );

        // Division by DD
        let seventh = DD::ONE / DD::from_f64(7.0);
        let back = (DD::from_f64(22.0) / DD::from_f64(7.0)) - (seventh * 22.0);
        assert!(back.abs().double_value() < 1e-30);
    }

    #[test]
    fn determinant_avoids_catastrophic_cancellation() {
        // (1e15 + 1)*(1e15 + 4) - (1e15 + 2)*(1e15 + 3) = -2 exactly
        let base = 1e15_f64;
        let det = DD::determinant_f64(base + 1.0, base + 2.0, base + 3.0, base + 4.0);
        assert_eq!(det.double_value(), -2.0);
        assert_eq!(det.hi(), -2.0);
        assert_eq!(det.lo(), 0.0);

        // Collinear orientation determinant with huge coordinates
        let c = 1e12_f64;
        let det_zero = DD::determinant_f64(c + 1.0, c + 1.0, 2.0 * c + 2.0, 2.0 * c + 2.0);
        assert!(det_zero.is_zero());
    }

    #[test]
    fn unary_rounding_and_pow() {
        // Negate & abs
        let x = DD::new(3.0, 1e-20);
        assert_eq!((-x).hi(), -3.0);
        assert_eq!((-x).lo(), -1e-20);
        assert_eq!((-x).abs(), x);
        assert!(DD::NAN.negate().is_nan());
        assert!(DD::NAN.abs().is_nan());

        // Floor / ceil / trunc / rint
        assert_eq!(DD::new(2.0, -1e-20).floor(), DD::new(2.0, -1.0));
        assert_eq!(DD::new(2.0, 1e-20).floor(), DD::new(2.0, 0.0));
        assert_eq!(DD::new(2.0, 1e-20).ceil(), DD::new(2.0, 1.0));
        assert_eq!(DD::new(2.0, -1e-20).ceil(), DD::new(2.0, 0.0));
        assert_eq!(DD::from_f64(2.7).trunc(), DD::from_f64(2.0));
        assert_eq!(DD::from_f64(-2.7).trunc(), DD::from_f64(-2.0));
        assert_eq!(DD::from_f64(2.4).rint(), DD::from_f64(2.0));
        assert_eq!(DD::from_f64(2.5).rint(), DD::from_f64(3.0));
        assert_eq!(DD::from_f64(-2.5).rint(), DD::from_f64(-2.0));
        assert!(DD::NAN.floor().is_nan());
        assert!(DD::NAN.ceil().is_nan());
        assert!(DD::NAN.trunc().is_nan());
        assert!(DD::NAN.rint().is_nan());

        // Pow
        assert_eq!(DD::from_f64(3.0).pow(0), DD::ONE);
        assert_eq!(DD::from_f64(3.0).pow(1), DD::from_f64(3.0));
        assert_eq!(DD::from_f64(3.0).pow(5), DD::from_f64(243.0));
        assert_eq!(DD::from_f64(2.0).pow(-3), DD::from_f64(0.125));
        let p = (DD::ONE + 2.0_f64.powi(-40)).pow(2);
        let expected = DD::ONE + 2.0_f64.powi(-39) + 2.0_f64.powi(-80);
        assert_eq!(p, expected);
    }

    #[test]
    fn mixed_f64_and_assign_operators() {
        let mut v = DD::from_f64(10.0);
        v += 2.5;
        v -= DD::from_f64(0.5);
        v *= 2.0;
        v /= 4.0;
        assert_eq!(v.double_value(), 6.0);

        let a = 1.0 + DD::from_f64(2.0);
        let b = 5.0 - DD::from_f64(2.0);
        let c = 0.5 * DD::from_f64(6.0);
        let d = 9.0 / DD::from_f64(3.0);
        assert_eq!(a.double_value(), 3.0);
        assert_eq!(b.double_value(), 3.0);
        assert_eq!(c.double_value(), 3.0);
        assert_eq!(d.double_value(), 3.0);
        assert_eq!(format!("{a}"), "3");
    }

    #[test]
    fn non_fma_dekker_splitting_exactness() {
        // Verify Dekker splitting stays exact across tricky 53-bit mantissas
        // where unwanted FMA contraction would alter the low word.
        let pairs: &[(f64, f64)] = &[
            (1.0 + f64::EPSILON, 1.0 + 3.0 * f64::EPSILON),
            (std::f64::consts::PI, std::f64::consts::E),
            (1e10 + 0.123456789012345, 1e-10 + 0.987654321098765),
            (134_217_727.0, 134_217_729.0),
        ];
        for &(x, y) in pairs {
            let p = DD::from_f64(x) * DD::from_f64(y);
            let q = p / DD::from_f64(y);
            let rel_err = ((q - DD::from_f64(x)).abs() / DD::from_f64(x).abs()).double_value();
            assert!(
                rel_err < 1e-30,
                "round-trip (x*y)/y failed for ({x}, {y}): rel_err={rel_err:e}"
            );
        }
    }
}
