//! Robust 2x2 determinant sign algorithm matching GEOS 3.15.1
//! (`include/geos/algorithm/RobustDeterminant.h` and `src/algorithm/RobustDeterminant.cpp`).
//!
//! Direct translation of Olivier Devillers's exact floating-point 2x2 determinant sign algorithm.

use crate::core::error::{GeosError, GeosResult};

/// Computes the sign of a 2x2 determinant for IEEE-754 double precision values robustly
/// (`geos::algorithm::RobustDeterminant`).
pub struct RobustDeterminant;

impl RobustDeterminant {
    /// Computes the sign of the determinant of the 2x2 matrix `[[x1, y1], [x2, y2]]`
    /// (`x1 * y2 - y1 * x2`) robustly.
    ///
    /// Returns:
    /// - `Ok(-1)` if the determinant is negative,
    /// - `Ok(1)` if the determinant is positive,
    /// - `Ok(0)` if the determinant is zero,
    /// - `Err(GeosError::IllegalArgument)` if any input is `NaN` or infinite.
    #[allow(clippy::collapsible_else_if)]
    pub fn sign_of_det2x2(mut x1: f64, mut y1: f64, mut x2: f64, mut y2: f64) -> GeosResult<i32> {
        let mut sign: i32 = 1;

        // Protect against non-finite numbers
        if !x1.is_finite() || !y1.is_finite() || !x2.is_finite() || !y2.is_finite() {
            return Err(GeosError::illegal_argument(
                "RobustDeterminant encountered non-finite numbers ",
            ));
        }

        // Testing null entries
        if x1 == 0.0 || y2 == 0.0 {
            if y1 == 0.0 || x2 == 0.0 {
                return Ok(0);
            } else if y1 > 0.0 {
                if x2 > 0.0 {
                    return Ok(-sign);
                } else {
                    return Ok(sign);
                }
            } else if x2 > 0.0 {
                return Ok(sign);
            } else {
                return Ok(-sign);
            }
        }
        if y1 == 0.0 || x2 == 0.0 {
            if y2 > 0.0 {
                if x1 > 0.0 {
                    return Ok(sign);
                } else {
                    return Ok(-sign);
                }
            } else if x1 > 0.0 {
                return Ok(-sign);
            } else {
                return Ok(sign);
            }
        }

        // Making y coordinates positive and permuting the entries
        // so that y2 is the biggest one
        if 0.0 < y1 {
            if 0.0 < y2 {
                if y1 <= y2 {
                    // already ordered
                } else {
                    sign = -sign;
                    std::mem::swap(&mut x1, &mut x2);
                    std::mem::swap(&mut y1, &mut y2);
                }
            } else if y1 <= -y2 {
                sign = -sign;
                x2 = -x2;
                y2 = -y2;
            } else {
                let swap_x = x1;
                x1 = -x2;
                x2 = swap_x;
                let swap_y = y1;
                y1 = -y2;
                y2 = swap_y;
            }
        } else if 0.0 < y2 {
            if -y1 <= y2 {
                sign = -sign;
                x1 = -x1;
                y1 = -y1;
            } else {
                let swap_x = -x1;
                x1 = x2;
                x2 = swap_x;
                let swap_y = -y1;
                y1 = y2;
                y2 = swap_y;
            }
        } else if y1 >= y2 {
            x1 = -x1;
            y1 = -y1;
            x2 = -x2;
            y2 = -y2;
        } else {
            sign = -sign;
            let swap_x = -x1;
            x1 = -x2;
            x2 = swap_x;
            let swap_y = -y1;
            y1 = -y2;
            y2 = swap_y;
        }

        // Making x coordinates positive; if |x2| < |x1| one can conclude
        if 0.0 < x1 {
            if 0.0 < x2 {
                if x1 <= x2 {
                    // proceed to Euclidean loop
                } else {
                    return Ok(sign);
                }
            } else {
                return Ok(sign);
            }
        } else if 0.0 < x2 {
            return Ok(-sign);
        } else if x1 >= x2 {
            sign = -sign;
            x1 = -x1;
            x2 = -x2;
        } else {
            return Ok(-sign);
        }

        // All entries strictly positive: x1 <= x2 and y1 <= y2
        loop {
            let mut k = (x2 / x1).floor();
            x2 -= k * x1;
            y2 -= k * y1;

            // Testing if R (new U2) is in U1 rectangle
            if y2 < 0.0 {
                return Ok(-sign);
            }
            if y2 > y1 {
                return Ok(sign);
            }

            // Finding R'
            if x1 > x2 + x2 {
                if y1 < y2 + y2 {
                    return Ok(sign);
                }
            } else if y1 > y2 + y2 {
                return Ok(-sign);
            } else {
                x2 = x1 - x2;
                y2 = y1 - y2;
                sign = -sign;
            }
            if y2 == 0.0 {
                if x2 == 0.0 {
                    return Ok(0);
                } else {
                    return Ok(-sign);
                }
            }
            if x2 == 0.0 {
                return Ok(sign);
            }

            // Exchange 1 and 2 role
            k = (x1 / x2).floor();
            x1 -= k * x2;
            y1 -= k * y2;

            // Testing if R (new U1) is in U2 rectangle
            if y1 < 0.0 {
                return Ok(sign);
            }
            if y1 > y2 {
                return Ok(-sign);
            }

            // Finding R'
            if x2 > x1 + x1 {
                if y2 < y1 + y1 {
                    return Ok(-sign);
                }
            } else if y2 > y1 + y1 {
                return Ok(sign);
            } else {
                x1 = x2 - x1;
                y1 = y2 - y1;
                sign = -sign;
            }
            if y1 == 0.0 {
                if x1 == 0.0 {
                    return Ok(0);
                } else {
                    return Ok(sign);
                }
            }
            if x1 == 0.0 {
                return Ok(-sign);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn basic_and_zero_entries() {
        assert_eq!(
            RobustDeterminant::sign_of_det2x2(1.0, 0.0, 0.0, 1.0).unwrap(),
            1
        );
        assert_eq!(
            RobustDeterminant::sign_of_det2x2(0.0, 1.0, 1.0, 0.0).unwrap(),
            -1
        );
        assert_eq!(
            RobustDeterminant::sign_of_det2x2(0.0, 0.0, 5.0, -3.0).unwrap(),
            0
        );
        assert_eq!(
            RobustDeterminant::sign_of_det2x2(2.0, 4.0, 3.0, 6.0).unwrap(),
            0
        );
        assert_eq!(
            RobustDeterminant::sign_of_det2x2(-2.0, 0.0, 0.0, 3.0).unwrap(),
            -1
        );
        assert_eq!(
            RobustDeterminant::sign_of_det2x2(0.0, -2.0, -3.0, 0.0).unwrap(),
            -1
        );
        assert_eq!(
            RobustDeterminant::sign_of_det2x2(0.0, -2.0, 3.0, 0.0).unwrap(),
            1
        );
    }

    #[test]
    fn all_sign_combinations_and_cancellation() {
        // Classic catastrophic cancellation: (1e15+1)*(1e15+4) - (1e15+2)*(1e15+3) = -2 < 0
        let base = 1e15_f64;
        assert_eq!(
            RobustDeterminant::sign_of_det2x2(base + 1.0, base + 2.0, base + 3.0, base + 4.0)
                .unwrap(),
            -1
        );
        assert_eq!(
            RobustDeterminant::sign_of_det2x2(base + 3.0, base + 4.0, base + 1.0, base + 2.0)
                .unwrap(),
            1
        );

        // Fibonacci-like ratios that exercise deep Euclidean iterations
        assert_eq!(
            RobustDeterminant::sign_of_det2x2(377.0, 610.0, 610.0, 987.0).unwrap(),
            -1
        );
        assert_eq!(
            RobustDeterminant::sign_of_det2x2(610.0, 987.0, 987.0, 1597.0).unwrap(),
            1
        );

        // Exhaustive sign permutations for (3, 5) vs (7, 11) -> det = 33 - 35 = -2
        for sx1 in [-1.0, 1.0] {
            for sy1 in [-1.0, 1.0] {
                for sx2 in [-1.0, 1.0] {
                    for sy2 in [-1.0, 1.0] {
                        let x1 = sx1 * 3.0;
                        let y1 = sy1 * 5.0;
                        let x2 = sx2 * 7.0;
                        let y2 = sy2 * 11.0;
                        let exact = x1 * y2 - y1 * x2;
                        let expected = if exact > 0.0 {
                            1
                        } else if exact < 0.0 {
                            -1
                        } else {
                            0
                        };
                        assert_eq!(
                            RobustDeterminant::sign_of_det2x2(x1, y1, x2, y2).unwrap(),
                            expected,
                            "mismatch for ({x1}, {y1}, {x2}, {y2})"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn non_finite_inputs_return_error() {
        assert!(RobustDeterminant::sign_of_det2x2(f64::NAN, 1.0, 2.0, 3.0).is_err());
        assert!(RobustDeterminant::sign_of_det2x2(1.0, f64::INFINITY, 2.0, 3.0).is_err());
        assert!(RobustDeterminant::sign_of_det2x2(1.0, 2.0, f64::NEG_INFINITY, 3.0).is_err());
        assert!(RobustDeterminant::sign_of_det2x2(1.0, 2.0, 3.0, f64::NAN).is_err());
    }
}
