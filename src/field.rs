//! Goldilocks Prime Field: F_p where p = 2^64 - 2^32 + 1 = 0xFFFF_FFFF_0000_0001.
//!
//! This prime has high 2-adicity (2^32 divides p - 1), enabling ultra-fast radix-2 NTTs
//! up to domain size 2^32, and fast modular reduction using 2^64 ≡ 2^32 - 1 (mod p).

use core::fmt;
use core::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg, Sub, SubAssign};

/// Goldilocks prime p = 2^64 - 2^32 + 1.
pub const MODULUS: u64 = 0xFFFF_FFFF_0000_0001;
/// EPSILON = 2^32 - 1, satisfying 2^64 ≡ EPSILON (mod p).
pub const EPSILON: u64 = 0xFFFF_FFFF;
/// Multiplicative generator of F_p^*.
pub const GENERATOR: u64 = 7;
/// Two-adicity of p - 1: 2^32 | (p - 1).
pub const TWO_ADICITY: u32 = 32;
/// Primitive 2^32-th root of unity: 7^((p - 1) / 2^32) mod p = 1753635133440165772.
pub const TWO_ADIC_ROOT: u64 = 1_753_635_133_440_165_772;

#[derive(Copy, Clone, Default, Eq, PartialEq, Hash)]
pub struct Goldilocks(pub u64);

impl Goldilocks {
    pub const ZERO: Self = Self(0);
    pub const ONE: Self = Self(1);

    #[inline(always)]
    pub const fn new(val: u64) -> Self {
        if val >= MODULUS {
            Self(val - MODULUS)
        } else {
            Self(val)
        }
    }

    #[inline(always)]
    pub const fn from_u128(x: u128) -> Self {
        Self((x % (MODULUS as u128)) as u64)
    }

    #[inline(always)]
    pub const fn as_u64(self) -> u64 {
        self.0
    }

    #[inline(always)]
    pub const fn to_le_bytes(self) -> [u8; 8] {
        self.0.to_le_bytes()
    }

    #[inline(always)]
    pub const fn from_le_bytes(bytes: [u8; 8]) -> Self {
        Self::new(u64::from_le_bytes(bytes))
    }

    /// Constant-time equality returning 1u8 if equal, 0u8 otherwise.
    #[inline(always)]
    pub fn ct_eq(self, other: Self) -> u8 {
        let diff = self.0 ^ other.0;
        let is_nonzero = ((diff | diff.wrapping_neg()) >> 63) as u8;
        1 ^ is_nonzero
    }

    /// Constant-time conditional select: returns `a` if choice == 1, `b` if choice == 0.
    #[inline(always)]
    pub fn ct_select(choice: u8, a: Self, b: Self) -> Self {
        let mask = 0u64.wrapping_sub((choice & 1) as u64);
        Self((a.0 & mask) | (b.0 & !mask))
    }

    /// Fast Goldilocks reduction of a 128-bit product using 2^64 ≡ 2^32 - 1 (mod p).
    #[inline(always)]
    pub const fn reduce_u128(x: u128) -> Self {
        let x_lo = x as u64;
        let x_hi = (x >> 64) as u64;
        let x_hi_hi = x_hi >> 32;
        let x_hi_lo = x_hi & EPSILON;

        let (t0, borrow) = x_lo.overflowing_sub(x_hi_hi);
        let t0 = if borrow {
            t0.wrapping_sub(EPSILON)
        } else {
            t0
        };
        let t1 = x_hi_lo * EPSILON;
        let (res, carry) = t0.overflowing_add(t1);
        let res = if carry {
            res.wrapping_add(EPSILON)
        } else {
            res
        };
        Self::new(res)
    }

    /// Exponentiation by squaring: self^exp mod p.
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

    /// Multiplicative inverse via Fermat's Little Theorem: a^(p-2) mod p.
    pub fn inv(self) -> Option<Self> {
        if self.0 == 0 {
            None
        } else {
            Some(self.pow(MODULUS - 2))
        }
    }

    /// Returns a primitive 2^log_n-th root of unity in F_p.
    pub fn primitive_root_of_unity(log_n: u32) -> Self {
        assert!(log_n <= TWO_ADICITY, "domain exceeds 2^32 Goldilocks 2-adicity");
        let mut root = Self(TWO_ADIC_ROOT);
        for _ in log_n..TWO_ADICITY {
            root = root * root;
        }
        root
    }

    /// Batch inversion using Montgomery's trick (1 inversion + 3n multiplications).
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

impl Add for Goldilocks {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        let (sum, carry) = self.0.overflowing_add(rhs.0);
        let sum = if carry { sum.wrapping_add(EPSILON) } else { sum };
        Self::new(sum)
    }
}

impl AddAssign for Goldilocks {
    #[inline(always)]
    fn add_assign(&mut self, rhs: Self) {
        *self = *self + rhs;
    }
}

impl Sub for Goldilocks {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        let (diff, borrow) = self.0.overflowing_sub(rhs.0);
        if borrow {
            Self::new(diff.wrapping_sub(EPSILON))
        } else {
            Self(diff)
        }
    }
}

impl SubAssign for Goldilocks {
    #[inline(always)]
    fn sub_assign(&mut self, rhs: Self) {
        *self = *self - rhs;
    }
}

impl Neg for Goldilocks {
    type Output = Self;
    #[inline(always)]
    fn neg(self) -> Self {
        if self.0 == 0 {
            Self::ZERO
        } else {
            Self(MODULUS - self.0)
        }
    }
}

impl Mul for Goldilocks {
    type Output = Self;
    #[inline(always)]
    fn mul(self, rhs: Self) -> Self {
        Self::reduce_u128((self.0 as u128) * (rhs.0 as u128))
    }
}

impl MulAssign for Goldilocks {
    #[inline(always)]
    fn mul_assign(&mut self, rhs: Self) {
        *self = *self * rhs;
    }
}

impl Div for Goldilocks {
    type Output = Self;
    #[inline(always)]
    fn div(self, rhs: Self) -> Self {
        self * rhs.inv().expect("division by zero in Goldilocks field")
    }
}

impl fmt::Debug for Goldilocks {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "F({})", self.0)
    }
}

impl fmt::Display for Goldilocks {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.0)
    }
}
