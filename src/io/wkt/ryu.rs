//! Zero-allocation, pure safe-Rust Ryu `d2s` formatter for WKT coordinates.
//!
//! Ports GEOS 3.15.1's `geos_d2sfixed_buffered_n` and `geos_d2sexp_buffered_n`
//! (derived from Ulf Adams's Ryu, Copyright 2018 Ulf Adams, incorporated under
//! the Boost Software License 1.0 — see `NOTICE`) so `WKTWriter` formats
//! trimmed coordinates directly into a stack buffer with zero heap allocations.

use super::ryu_tables::{
    DOUBLE_POW5_BITCOUNT, DOUBLE_POW5_INV_BITCOUNT, DOUBLE_POW5_INV_SPLIT, DOUBLE_POW5_SPLIT,
};

const DOUBLE_MANTISSA_BITS: u32 = 52;
const DOUBLE_EXPONENT_BITS: u32 = 11;
const DOUBLE_BIAS: i32 = 1023;

/// Two-digit ASCII lookup table (`"00"` through `"99"`).
const DIGIT_TABLE: &[u8; 200] = b"\
00010203040506070809\
10111213141516171819\
20212223242526272829\
30313233343536373839\
40414243444546474849\
50515253545556575859\
60616263646566676869\
70717273747576777879\
80818283848586878889\
90919293949596979899";

const POW10_TABLE: [u64; 18] = [
    1,
    10,
    100,
    1_000,
    10_000,
    100_000,
    1_000_000,
    10_000_000,
    100_000_000,
    1_000_000_000,
    10_000_000_000,
    100_000_000_000,
    1_000_000_000_000,
    10_000_000_000_000,
    100_000_000_000_000,
    1_000_000_000_000_000,
    10_000_000_000_000_000,
    100_000_000_000_000_000,
];

#[derive(Clone, Copy)]
struct FloatingDecimal64 {
    mantissa: u64,
    exponent: i32,
}

#[inline]
const fn pow5bits(e: i32) -> i32 {
    debug_assert!(e >= 0 && e <= 3528);
    ((((e as u32) * 1_217_359) >> 19) + 1) as i32
}

#[inline]
const fn log10_pow2(e: i32) -> u32 {
    debug_assert!(e >= 0 && e <= 1650);
    ((e as u32) * 78_913) >> 18
}

#[inline]
const fn log10_pow5(e: i32) -> u32 {
    debug_assert!(e >= 0 && e <= 2620);
    ((e as u32) * 732_923) >> 20
}

#[inline]
const fn pow5_factor(mut value: u64) -> u32 {
    let mut count = 0u32;
    loop {
        debug_assert!(value != 0);
        let q = value / 5;
        let r = (value as u32).wrapping_sub(5u32.wrapping_mul(q as u32));
        if r != 0 {
            break;
        }
        value = q;
        count += 1;
    }
    count
}

#[inline]
const fn multiple_of_power_of_5(value: u64, p: u32) -> bool {
    pow5_factor(value) >= p
}

#[inline]
const fn multiple_of_power_of_2(value: u64, p: u32) -> bool {
    debug_assert!(value != 0);
    (value & ((1u64 << p) - 1)) == 0
}

#[inline]
const fn mul_shift(m: u64, mul: [u64; 2], j: i32) -> u64 {
    let b0 = (m as u128) * (mul[0] as u128);
    let b2 = (m as u128) * (mul[1] as u128);
    (((b0 >> 64) + b2) >> (j - 64)) as u64
}

#[inline]
const fn mul_shift_all(m: u64, mul: [u64; 2], j: i32, mm_shift: u32) -> (u64, u64, u64) {
    let vp = mul_shift(4 * m + 2, mul, j);
    let vm = mul_shift(4 * m - 1 - mm_shift as u64, mul, j);
    let vr = mul_shift(4 * m, mul, j);
    (vr, vp, vm)
}

#[inline]
const fn decimal_length17(v: u64) -> u32 {
    debug_assert!(v < 100_000_000_000_000_000);
    if v >= 10_000_000_000_000_000 {
        17
    } else if v >= 1_000_000_000_000_000 {
        16
    } else if v >= 100_000_000_000_000 {
        15
    } else if v >= 10_000_000_000_000 {
        14
    } else if v >= 1_000_000_000_000 {
        13
    } else if v >= 100_000_000_000 {
        12
    } else if v >= 10_000_000_000 {
        11
    } else if v >= 1_000_000_000 {
        10
    } else if v >= 100_000_000 {
        9
    } else if v >= 10_000_000 {
        8
    } else if v >= 1_000_000 {
        7
    } else if v >= 100_000 {
        6
    } else if v >= 10_000 {
        5
    } else if v >= 1_000 {
        4
    } else if v >= 100 {
        3
    } else if v >= 10 {
        2
    } else {
        1
    }
}

#[inline]
fn d2d_small_int(ieee_mantissa: u64, ieee_exponent: u32) -> Option<FloatingDecimal64> {
    let m2 = (1u64 << DOUBLE_MANTISSA_BITS) | ieee_mantissa;
    let e2 = (ieee_exponent as i32) - DOUBLE_BIAS - (DOUBLE_MANTISSA_BITS as i32);

    if !(-52..=0).contains(&e2) {
        return None;
    }

    let shift = (-e2) as u32;
    let mask = (1u64 << shift) - 1;
    if (m2 & mask) != 0 {
        return None;
    }

    let mut mantissa = m2 >> shift;
    let mut exponent = 0i32;
    loop {
        let q = mantissa / 10;
        let r = (mantissa as u32).wrapping_sub(10u32.wrapping_mul(q as u32));
        if r != 0 {
            break;
        }
        mantissa = q;
        exponent += 1;
    }
    Some(FloatingDecimal64 { mantissa, exponent })
}

#[inline]
fn d2d(ieee_mantissa: u64, ieee_exponent: u32) -> FloatingDecimal64 {
    let (e2, m2) = if ieee_exponent == 0 {
        (
            1 - DOUBLE_BIAS - (DOUBLE_MANTISSA_BITS as i32) - 2,
            ieee_mantissa,
        )
    } else {
        (
            (ieee_exponent as i32) - DOUBLE_BIAS - (DOUBLE_MANTISSA_BITS as i32) - 2,
            (1u64 << DOUBLE_MANTISSA_BITS) | ieee_mantissa,
        )
    };
    let accept_bounds = (m2 & 1) == 0;

    let mv = 4 * m2;
    let mm_shift = u32::from(ieee_mantissa != 0 || ieee_exponent <= 1);

    let mut vr: u64;
    let mut vp: u64;
    let mut vm: u64;
    let e10: i32;
    let mut vm_is_trailing_zeros = false;
    let mut vr_is_trailing_zeros = false;

    if e2 >= 0 {
        let q = log10_pow2(e2) - u32::from(e2 > 3);
        e10 = q as i32;
        let k = DOUBLE_POW5_INV_BITCOUNT + pow5bits(q as i32) - 1;
        let i = -e2 + (q as i32) + k;
        (vr, vp, vm) = mul_shift_all(m2, DOUBLE_POW5_INV_SPLIT[q as usize], i, mm_shift);
        if q <= 21 {
            let mv_mod5 = (mv as u32).wrapping_sub(5u32.wrapping_mul((mv / 5) as u32));
            if mv_mod5 == 0 {
                vr_is_trailing_zeros = multiple_of_power_of_5(mv, q);
            } else if accept_bounds {
                vm_is_trailing_zeros = multiple_of_power_of_5(mv - 1 - mm_shift as u64, q);
            } else {
                vp -= u64::from(multiple_of_power_of_5(mv + 2, q));
            }
        }
    } else {
        let q = log10_pow5(-e2) - u32::from(-e2 > 1);
        e10 = (q as i32) + e2;
        let i = -e2 - (q as i32);
        let k = pow5bits(i) - DOUBLE_POW5_BITCOUNT;
        let j = (q as i32) - k;
        (vr, vp, vm) = mul_shift_all(m2, DOUBLE_POW5_SPLIT[i as usize], j, mm_shift);
        if q <= 1 {
            vr_is_trailing_zeros = true;
            if accept_bounds {
                vm_is_trailing_zeros = mm_shift == 1;
            } else {
                vp -= 1;
            }
        } else if q < 63 {
            vr_is_trailing_zeros = multiple_of_power_of_2(mv, q);
        }
    }

    let mut removed = 0i32;
    let mut last_removed_digit = 0u8;

    let output = if vm_is_trailing_zeros || vr_is_trailing_zeros {
        loop {
            let vp_div10 = vp / 10;
            let vm_div10 = vm / 10;
            if vp_div10 <= vm_div10 {
                break;
            }
            let vm_mod10 = (vm as u32).wrapping_sub(10u32.wrapping_mul(vm_div10 as u32));
            let vr_div10 = vr / 10;
            let vr_mod10 = (vr as u32).wrapping_sub(10u32.wrapping_mul(vr_div10 as u32));
            vm_is_trailing_zeros &= vm_mod10 == 0;
            vr_is_trailing_zeros &= last_removed_digit == 0;
            last_removed_digit = vr_mod10 as u8;
            vr = vr_div10;
            vp = vp_div10;
            vm = vm_div10;
            removed += 1;
        }
        if vm_is_trailing_zeros {
            loop {
                let vm_div10 = vm / 10;
                let vm_mod10 = (vm as u32).wrapping_sub(10u32.wrapping_mul(vm_div10 as u32));
                if vm_mod10 != 0 {
                    break;
                }
                let vp_div10 = vp / 10;
                let vr_div10 = vr / 10;
                let vr_mod10 = (vr as u32).wrapping_sub(10u32.wrapping_mul(vr_div10 as u32));
                vr_is_trailing_zeros &= last_removed_digit == 0;
                last_removed_digit = vr_mod10 as u8;
                vr = vr_div10;
                vp = vp_div10;
                vm = vm_div10;
                removed += 1;
            }
        }
        if vr_is_trailing_zeros && last_removed_digit == 5 && vr % 2 == 0 {
            last_removed_digit = 4;
        }
        vr + u64::from(
            (vr == vm && (!accept_bounds || !vm_is_trailing_zeros)) || last_removed_digit >= 5,
        )
    } else {
        let mut round_up = false;
        let vp_div100 = vp / 100;
        let vm_div100 = vm / 100;
        if vp_div100 > vm_div100 {
            let vr_div100 = vr / 100;
            let vr_mod100 = (vr as u32).wrapping_sub(100u32.wrapping_mul(vr_div100 as u32));
            round_up = vr_mod100 >= 50;
            vr = vr_div100;
            vp = vp_div100;
            vm = vm_div100;
            removed += 2;
        }
        loop {
            let vp_div10 = vp / 10;
            let vm_div10 = vm / 10;
            if vp_div10 <= vm_div10 {
                break;
            }
            let vr_div10 = vr / 10;
            let vr_mod10 = (vr as u32).wrapping_sub(10u32.wrapping_mul(vr_div10 as u32));
            round_up = vr_mod10 >= 5;
            vr = vr_div10;
            vp = vp_div10;
            vm = vm_div10;
            removed += 1;
        }
        vr + u64::from(vr == vm || round_up)
    };

    FloatingDecimal64 {
        mantissa: output,
        exponent: e10 + removed,
    }
}

#[inline]
fn decode_finite_nonzero(d: f64) -> (bool, FloatingDecimal64) {
    let bits = d.to_bits();
    let sign = ((bits >> (DOUBLE_MANTISSA_BITS + DOUBLE_EXPONENT_BITS)) & 1) != 0;
    let ieee_mantissa = bits & ((1u64 << DOUBLE_MANTISSA_BITS) - 1);
    let ieee_exponent =
        ((bits >> DOUBLE_MANTISSA_BITS) & ((1u64 << DOUBLE_EXPONENT_BITS) - 1)) as u32;

    let fd = match d2d_small_int(ieee_mantissa, ieee_exponent) {
        Some(v) => v,
        None => d2d(ieee_mantissa, ieee_exponent),
    };
    (sign, fd)
}

#[inline]
fn write_2digits(buf: &mut [u8], pos: usize, idx: usize) {
    buf[pos] = DIGIT_TABLE[idx];
    buf[pos + 1] = DIGIT_TABLE[idx + 1];
}

#[inline]
fn to_chars_u64(mut output: u64, olength: usize, result: &mut [u8]) -> usize {
    let mut i = 0usize;

    if (output >> 32) != 0 {
        let q = output / 100_000_000;
        let mut output2 = (output as u32).wrapping_sub(100_000_000u32.wrapping_mul(q as u32));
        output = q;

        let c = output2 % 10_000;
        output2 /= 10_000;
        let d = output2 % 10_000;
        let c0 = ((c % 100) << 1) as usize;
        let c1 = ((c / 100) << 1) as usize;
        let d0 = ((d % 100) << 1) as usize;
        let d1 = ((d / 100) << 1) as usize;
        write_2digits(result, olength - i - 2, c0);
        write_2digits(result, olength - i - 4, c1);
        write_2digits(result, olength - i - 6, d0);
        write_2digits(result, olength - i - 8, d1);
        i += 8;
    }

    let mut output2 = output as u32;
    while output2 >= 10_000 {
        let q = output2 / 10_000;
        let c = output2 - 10_000 * q;
        output2 = q;
        let c0 = ((c % 100) << 1) as usize;
        let c1 = ((c / 100) << 1) as usize;
        write_2digits(result, olength - i - 2, c0);
        write_2digits(result, olength - i - 4, c1);
        i += 4;
    }

    if output2 >= 100 {
        let q = output2 / 100;
        let c = ((output2 - 100 * q) << 1) as usize;
        output2 = q;
        write_2digits(result, olength - i - 2, c);
        i += 2;
    }

    if output2 >= 10 {
        let c = (output2 << 1) as usize;
        write_2digits(result, olength - i - 2, c);
        i += 2;
    } else {
        result[0] = b'0' + (output2 as u8);
        i += 1;
    }

    i
}

#[inline]
fn to_chars_fixed(
    v: FloatingDecimal64,
    sign: bool,
    precision: u32,
    result: &mut [u8; 32],
) -> usize {
    let mut output = v.mantissa;
    let mut olength = decimal_length17(output);
    let mut exp = v.exponent;

    let integer_part: u64;
    let integer_part_length: u32;
    let decimal_part: u64;
    let mut decimal_part_length = 0u32;
    let mut trailing_integer_zeros = 0u32;
    let mut leading_decimal_zeros = 0u32;

    if exp >= 0 {
        integer_part = output;
        integer_part_length = olength;
        trailing_integer_zeros = exp as u32;
        decimal_part = 0;
    } else {
        let neg_exp = (-exp) as u32;
        if precision < neg_exp {
            let digits_to_trim = neg_exp - precision;
            if digits_to_trim > olength {
                result[0] = b'0';
                return 1;
            }
            let divisor = POW10_TABLE[digits_to_trim as usize];
            let divisor_half = divisor / 2;
            let output_div = output / divisor;
            let remainder = output - output_div * divisor;

            output = output_div;
            exp += digits_to_trim as i32;

            if remainder > divisor_half || (remainder == divisor_half && (output & 1) != 0) {
                output += 1;
                olength = decimal_length17(output);
            } else {
                olength -= digits_to_trim;
            }

            if output == 0 {
                result[0] = b'0';
                return 1;
            }

            while output % 10 == 0 {
                output /= 10;
                exp += 1;
                olength -= 1;
            }
        }

        if exp >= 0 {
            integer_part = output;
            integer_part_length = olength;
            trailing_integer_zeros = exp as u32;
            decimal_part = 0;
        } else {
            let nexp = (-exp) as u32;
            if nexp < olength {
                let p = POW10_TABLE[nexp as usize];
                integer_part = output / p;
                decimal_part = output % p;
                integer_part_length = olength - nexp;
                decimal_part_length = nexp;
                if decimal_part != 0
                    && decimal_part < POW10_TABLE[(decimal_part_length - 1) as usize]
                {
                    decimal_part_length = decimal_length17(decimal_part);
                    leading_decimal_zeros = olength - integer_part_length - decimal_part_length;
                }
            } else {
                integer_part = 0;
                integer_part_length = 1;
                decimal_part = output;
                decimal_part_length = olength;
                leading_decimal_zeros = nexp - olength;
            }
        }
    }

    let mut index = 0usize;
    if sign && (integer_part != 0 || decimal_part != 0) {
        result[index] = b'-';
        index += 1;
    }

    index += to_chars_u64(
        integer_part,
        integer_part_length as usize,
        &mut result[index..],
    );
    for _ in 0..trailing_integer_zeros {
        result[index] = b'0';
        index += 1;
    }

    if decimal_part != 0 {
        result[index] = b'.';
        index += 1;
        for _ in 0..leading_decimal_zeros {
            result[index] = b'0';
            index += 1;
        }
        index += to_chars_u64(
            decimal_part,
            decimal_part_length as usize,
            &mut result[index..],
        );
    }

    index
}

/// Formats finite non-zero `d` in trimmed fixed-point notation (`1e-4 <= |d| < 1e17`).
#[inline]
pub(super) fn format_trimmed_fixed_buf(d: f64, precision: u32, buf: &mut [u8; 32]) -> usize {
    debug_assert!(d.is_finite() && d != 0.0);
    let (sign, v) = decode_finite_nonzero(d);
    to_chars_fixed(v, sign, precision, buf)
}

/// Formats finite non-zero `d` in trimmed scientific notation (`|d| < 1e-4` or `|d| >= 1e17`).
#[inline]
pub(super) fn format_trimmed_exp_buf(d: f64, precision: u32, buf: &mut [u8; 32]) -> usize {
    debug_assert!(d.is_finite() && d != 0.0);
    let (sign, mut v) = decode_finite_nonzero(d);

    let olength = decimal_length17(v.mantissa) as i32;
    let mut exp10 = v.exponent + olength - 1;
    v.exponent = 1 - olength;

    // Handle rounding in scientific notation cleanly (including carry 9.999 -> 1e+k).
    let neg_exp = (olength - 1) as u32;
    if precision < neg_exp {
        let digits_to_trim = neg_exp - precision;
        let divisor = POW10_TABLE[digits_to_trim as usize];
        let divisor_half = divisor / 2;
        let output_div = v.mantissa / divisor;
        let remainder = v.mantissa - output_div * divisor;

        let mut rounded = output_div;
        let mut new_len = (olength as u32) - digits_to_trim;
        if remainder > divisor_half || (remainder == divisor_half && (rounded & 1) != 0) {
            rounded += 1;
            let len_after = decimal_length17(rounded);
            if len_after > new_len {
                // Carry increased leading digit power (e.g., 9.99 -> 10.0 => 1e+1)
                exp10 += 1;
                new_len = len_after;
            }
        }
        let mut new_exp = 1 - (new_len as i32);
        while rounded > 0 && rounded % 10 == 0 {
            rounded /= 10;
            new_exp += 1;
        }
        v.mantissa = rounded;
        v.exponent = new_exp;
    }

    let mut index = to_chars_fixed(v, sign, u32::MAX, buf);

    buf[index] = b'e';
    index += 1;
    let abs_exp = if exp10 < 0 {
        buf[index] = b'-';
        index += 1;
        (-exp10) as u32
    } else {
        buf[index] = b'+';
        index += 1;
        exp10 as u32
    };

    if abs_exp >= 100 {
        let c = (abs_exp % 10) as u8;
        write_2digits(buf, index, ((abs_exp / 10) << 1) as usize);
        buf[index + 2] = b'0' + c;
        index += 3;
    } else if abs_exp >= 10 {
        write_2digits(buf, index, (abs_exp << 1) as usize);
        index += 2;
    } else {
        buf[index] = b'0' + (abs_exp as u8);
        index += 1;
    }

    index
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::wkt::WKTWriter;

    #[test]
    fn ryu_roundtrip_and_edge_cases() {
        let values = [
            f64::from_bits(1),
            f64::MIN_POSITIVE,
            f64::MAX,
            -f64::MAX,
            1e-308,
            1e-100,
            1e-5,
            1e-4,
            0.00012345678901234567,
            0.1,
            0.2,
            0.1 + 0.2,
            0.5,
            1.0,
            -1.0,
            42.0,
            9_007_199_254_740_991.0, // 2^53 - 1
            9_007_199_254_740_992.0, // 2^53
            99_999_999_999_999_984.0,
            1e16,
            1e17,
            -1.2345678901234567e17,
            1.7976931348623157e308,
            std::f64::consts::PI,
            -std::f64::consts::E,
        ];
        for v in values {
            let s = WKTWriter::write_trimmed_number(v, 16);
            let parsed: f64 = s
                .parse()
                .unwrap_or_else(|e| panic!("failed {v:?} -> {s}: {e}"));
            if v.abs() >= 1e-4 && v.abs() < 1e17 {
                // With precision=16 fixed formatting, values with >16 fractional digits are rounded.
                assert!(
                    (parsed - v).abs() <= 1e-15 * v.abs().max(1.0),
                    "{v:?} -> {s}"
                );
            } else {
                assert_eq!(parsed.to_bits(), v.to_bits(), "{v:?} -> {s}");
            }
        }

        // Exact rounding and carry cases
        assert_eq!(WKTWriter::write_trimmed_number(9.999e20, 2), "1e+21");
        assert_eq!(WKTWriter::write_trimmed_number(-9.999e20, 2), "-1e+21");
        assert_eq!(WKTWriter::write_trimmed_number(0.006, 2), "0.006");
        assert_eq!(WKTWriter::write_trimmed_number(0.006, 4), "0.006");
        assert_eq!(WKTWriter::write_trimmed_number(1.005, 2), "1");
        assert_eq!(WKTWriter::write_trimmed_number(1.015, 2), "1.02");
        assert_eq!(WKTWriter::write_trimmed_number(1.025, 2), "1.02");
        assert_eq!(WKTWriter::write_trimmed_number(0.4, 0), "0.4");
        assert_eq!(WKTWriter::write_trimmed_number(1.5, 0), "2");
        assert_eq!(WKTWriter::write_trimmed_number(2.5, 0), "2");
        assert_eq!(WKTWriter::write_trimmed_number(-0.00001, 2), "-1e-5");
    }

    #[test]
    fn ryu_sweep_matches_std_shortest_decimal() {
        let mut x = 0x1234_5678_9abc_def0u64;
        for _ in 0..2_000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let bits = (x & 0x800f_ffff_ffff_ffff) | ((((x >> 52) % 2046) + 1) << 52);
            let v = f64::from_bits(bits);
            if v.is_finite() && v != 0.0 {
                let mut buf = [0u8; 32];
                let len = format_trimmed_exp_buf(v, 16, &mut buf);
                let s = std::str::from_utf8(&buf[..len]).unwrap();
                let parsed: f64 = s.parse().unwrap();
                assert_eq!(
                    parsed.to_bits(),
                    v.to_bits(),
                    "roundtrip mismatch for {v:?} -> {s}"
                );
            }
        }
    }
}
