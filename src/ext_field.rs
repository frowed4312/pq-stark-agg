//! Quadratic Extension Field F_{p^2} = F_p[u] / (u^2 - 7) over the Goldilocks prime.
//!
//! Because 7 is a multiplicative generator of F_p^*, 7^((p-1)/2) ≡ -1 (mod p),
//! proving u^2 - 7 is irreducible over F_p. F_{p^2} provides 128-bit challenge space
//! for Fiat-Shamir, DEEP out-of-domain sampling, and FRI folding.

use crate::field::Goldilocks;
use core::fmt;
use core::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg, Sub, SubAssign};

/// Non-residue W = 7 for F_{p^2} = F_p[u] / (u^2 - 7).
pub const NON_RESIDUE: Goldilocks = Goldilocks(7);

#[derive(Copy, Clone, Default, Eq, PartialEq, Hash)]
pub struct GoldilocksExt2 {
    pub c0: Goldilocks,
    pub c1: Goldilocks,
}

impl GoldilocksExt2 {
    pub const ZERO: Self = Self {
        c0: Goldilocks::ZERO,
        c1: Goldilocks::ZERO,
    };
    pub const ONE: Self = Self {
        c0: Goldilocks::ONE,
        c1: Goldilocks::ZERO,
    };

    #[inline(always)]
    pub const fn new(c0: Goldilocks, c1: Goldilocks) -> Self {
        Self { c0, c1 }
    }

    #[inline(always)]
    pub const fn from_base(c0: Goldilocks) -> Self {
        Self {
            c0,
            c1: Goldilocks::ZERO,
        }
    }

    #[inline(always)]
    pub fn to_le_bytes(self) -> [u8; 16] {
        let mut out = [0u8; 16];
        out[0..8].copy_from_slice(&self.c0.to_le_bytes());
        out[8..16].copy_from_slice(&self.c1.to_le_bytes());
        out
    }

    #[inline(always)]
    pub fn mul_base(self, rhs: Goldilocks) -> Self {
        Self {
            c0: self.c0 * rhs,
            c1: self.c1 * rhs,
        }
    }

    pub fn pow(self, mut exp: u64) -> Self {
        let mut base = self;
        let mut acc = Self::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                acc *= base;
            }
            base *= base;
            exp >>= 1;
        }
        acc
    }

    /// Multiplicative inverse in F_{p^2}: (c0 - c1*u) / (c0^2 - 7*c1^2).
    pub fn inv(self) -> Option<Self> {
        let norm = self.c0 * self.c0 - NON_RESIDUE * self.c1 * self.c1;
        let norm_inv = norm.inv()?;
        Some(Self {
            c0: self.c0 * norm_inv,
            c1: -self.c1 * norm_inv,
        })
    }

    /// Batch inversion in F_{p^2} via Montgomery's trick.
    pub fn batch_inv(values: &[Self]) -> Option<Vec<Self>> {
        if values.is_empty() {
            return Some(Vec::new());
        }
        let mut prefix = Vec::with_capacity(values.len());
        let mut acc = Self::ONE;
        for &v in values {
            if v == Self::ZERO {
                return None;
            }
            prefix.push(acc);
            acc *= v;
        }
        let mut inv_acc = acc.inv()?;
        let mut out = vec![Self::ZERO; values.len()];
        for i in (0..values.len()).rev() {
            out[i] = inv_acc * prefix[i];
            inv_acc *= values[i];
        }
        Some(out)
    }
}

/// Evaluate a base-field polynomial at an extension-field point z in F_{p^2}.
pub fn eval_base_poly_at_ext(coeffs: &[Goldilocks], z: GoldilocksExt2) -> GoldilocksExt2 {
    let mut acc = GoldilocksExt2::ZERO;
    for &c in coeffs.iter().rev() {
        acc = acc * z + GoldilocksExt2::from_base(c);
    }
    acc
}

impl Add for GoldilocksExt2 {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        Self {
            c0: self.c0 + rhs.c0,
            c1: self.c1 + rhs.c1,
        }
    }
}

impl AddAssign for GoldilocksExt2 {
    #[inline(always)]
    fn add_assign(&mut self, rhs: Self) {
        *self = *self + rhs;
    }
}

impl Sub for GoldilocksExt2 {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        Self {
            c0: self.c0 - rhs.c0,
            c1: self.c1 - rhs.c1,
        }
    }
}

impl SubAssign for GoldilocksExt2 {
    #[inline(always)]
    fn sub_assign(&mut self, rhs: Self) {
        *self = *self - rhs;
    }
}

impl Neg for GoldilocksExt2 {
    type Output = Self;
    #[inline(always)]
    fn neg(self) -> Self {
        Self {
            c0: -self.c0,
            c1: -self.c1,
        }
    }
}

impl Mul for GoldilocksExt2 {
    type Output = Self;
    #[inline(always)]
    fn mul(self, rhs: Self) -> Self {
        let c0 = self.c0 * rhs.c0 + NON_RESIDUE * self.c1 * rhs.c1;
        let c1 = self.c0 * rhs.c1 + self.c1 * rhs.c0;
        Self { c0, c1 }
    }
}

impl MulAssign for GoldilocksExt2 {
    #[inline(always)]
    fn mul_assign(&mut self, rhs: Self) {
        *self = *self * rhs;
    }
}

impl Div for GoldilocksExt2 {
    type Output = Self;
    #[inline(always)]
    fn div(self, rhs: Self) -> Self {
        self * rhs.inv().expect("division by zero in F_{p^2}")
    }
}

impl fmt::Debug for GoldilocksExt2 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "F2({}, {})", self.c0.0, self.c1.0)
    }
}
