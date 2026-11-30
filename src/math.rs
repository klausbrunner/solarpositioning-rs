//! Mathematical utilities for solar position calculations.

#![allow(clippy::many_single_char_names)]

#[cfg(not(feature = "std"))]
pub use libm::{
    acos, asin, atan, atan2, cos, floor, fma as mul_add, sin, sincos as sin_cos, sqrt, tan,
};
#[cfg(feature = "std")]
pub use native::*;

#[cfg(feature = "std")]
mod native {
    #[inline]
    pub fn sin(x: f64) -> f64 {
        x.sin()
    }

    #[inline]
    pub fn cos(x: f64) -> f64 {
        x.cos()
    }

    #[inline]
    pub fn sin_cos(x: f64) -> (f64, f64) {
        x.sin_cos()
    }

    #[inline]
    pub fn tan(x: f64) -> f64 {
        x.tan()
    }

    #[inline]
    pub fn asin(x: f64) -> f64 {
        x.asin()
    }

    #[inline]
    pub fn acos(x: f64) -> f64 {
        x.acos()
    }

    #[inline]
    pub fn atan(x: f64) -> f64 {
        x.atan()
    }

    #[inline]
    pub fn atan2(y: f64, x: f64) -> f64 {
        y.atan2(x)
    }

    #[inline]
    pub fn sqrt(x: f64) -> f64 {
        x.sqrt()
    }

    #[inline]
    pub fn floor(x: f64) -> f64 {
        x.floor()
    }

    #[inline]
    pub fn mul_add(x: f64, a: f64, b: f64) -> f64 {
        x.mul_add(a, b)
    }
}

/// Computes the Euclidean remainder, mapping a rounded upper boundary to zero.
pub fn rem_euclid(x: f64, modulus: f64) -> f64 {
    let remainder = x % modulus;
    let positive = if remainder < 0.0 {
        remainder + modulus.abs()
    } else {
        remainder
    };
    if positive == modulus.abs() {
        0.0
    } else {
        positive
    }
}

/// Normalizes an angle in degrees to the range [0, 360).
pub fn normalize_degrees_0_to_360(degrees: f64) -> f64 {
    rem_euclid(degrees, 360.0)
}

/// Computes a polynomial using Horner's method for numerical stability.
///
/// Coefficients are ordered [a₀, a₁, a₂, ...] for a₀ + a₁x + a₂x² + ...
pub fn polynomial(coeffs: &[f64], x: f64) -> f64 {
    let Some(&last) = coeffs.last() else {
        return 0.0;
    };

    // Horner's method: reverse iteration for numerical stability
    let mut result = last;
    for &coeff in coeffs.iter().rev().skip(1) {
        result = mul_add(result, x, coeff);
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    const EPSILON: f64 = 1e-10;

    #[test]
    fn test_normalize_degrees_0_to_360() {
        assert_eq!(normalize_degrees_0_to_360(0.0), 0.0);
        assert_eq!(normalize_degrees_0_to_360(90.0), 90.0);
        assert_eq!(normalize_degrees_0_to_360(360.0), 0.0);
        assert_eq!(normalize_degrees_0_to_360(450.0), 90.0);
        assert_eq!(normalize_degrees_0_to_360(-90.0), 270.0);
        assert_eq!(normalize_degrees_0_to_360(-360.0), 0.0);
    }

    #[test]
    fn test_polynomial() {
        // Test empty coefficients
        assert_eq!(polynomial(&[], 5.0), 0.0);

        // Test constant polynomial
        assert_eq!(polynomial(&[3.0], 5.0), 3.0);

        // Test linear polynomial: 2 + 3x
        assert_eq!(polynomial(&[2.0, 3.0], 4.0), 14.0);

        // Test quadratic polynomial: 1 + 2x + 3x²
        assert!((polynomial(&[1.0, 2.0, 3.0], 2.0) - 17.0).abs() < EPSILON);
    }
}
