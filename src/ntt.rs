//! Radix-2 Cooley-Tukey NTT, INTT, polynomial evaluation, and Coset Low-Degree Extension (LDE).

use crate::field::{Goldilocks, GENERATOR};

/// In-place bit-reversal permutation.
fn bit_reverse_permute(a: &mut [Goldilocks]) {
    let n = a.len();
    let log_n = n.trailing_zeros();
    for i in 0..n {
        let j = (i as u32).reverse_bits() >> (32 - log_n);
        if i < j as usize {
            a.swap(i, j as usize);
        }
    }
}

/// Forward Radix-2 Number Theoretic Transform (in-place).
/// Maps polynomial coefficients -> evaluations on <omega>.
pub fn ntt(a: &mut [Goldilocks]) {
    let n = a.len();
    assert!(n.is_power_of_two(), "NTT length must be a power of two");
    if n <= 1 {
        return;
    }
    bit_reverse_permute(a);

    let mut len = 2;
    while len <= n {
        let half = len / 2;
        let log_len = len.trailing_zeros();
        let w_len = Goldilocks::primitive_root_of_unity(log_len);
        for start in (0..n).step_by(len) {
            let mut w = Goldilocks::ONE;
            for j in 0..half {
                let u = a[start + j];
                let v = a[start + j + half] * w;
                a[start + j] = u + v;
                a[start + j + half] = u - v;
                w *= w_len;
            }
        }
        len <<= 1;
    }
}

/// Inverse Radix-2 Number Theoretic Transform (in-place).
/// Maps evaluations on <omega> -> polynomial coefficients.
pub fn intt(a: &mut [Goldilocks]) {
    let n = a.len();
    assert!(n.is_power_of_two(), "INTT length must be a power of two");
    if n <= 1 {
        return;
    }
    bit_reverse_permute(a);

    let mut len = 2;
    while len <= n {
        let half = len / 2;
        let log_len = len.trailing_zeros();
        let w_len = Goldilocks::primitive_root_of_unity(log_len).inv().unwrap();
        for start in (0..n).step_by(len) {
            let mut w = Goldilocks::ONE;
            for j in 0..half {
                let u = a[start + j];
                let v = a[start + j + half] * w;
                a[start + j] = u + v;
                a[start + j + half] = u - v;
                w *= w_len;
            }
        }
        len <<= 1;
    }

    let n_inv = Goldilocks::new(n as u64).inv().unwrap();
    for x in a.iter_mut() {
        *x *= n_inv;
    }
}

/// Evaluate polynomial (given in coefficient form) on the coset `shift * <omega_lde>`
/// of size `lde_size = coeffs.len() * blowup`.
pub fn coset_lde_from_coeffs(coeffs: &[Goldilocks], lde_size: usize, coset_shift: Goldilocks) -> Vec<Goldilocks> {
    assert!(lde_size.is_power_of_two() && lde_size >= coeffs.len());
    let mut buf = vec![Goldilocks::ZERO; lde_size];
    let mut shift_pow = Goldilocks::ONE;
    for (dst, &c) in buf.iter_mut().zip(coeffs.iter()) {
        *dst = c * shift_pow;
        shift_pow *= coset_shift;
    }
    ntt(&mut buf);
    buf
}

/// Evaluate polynomial given as evaluations on trace domain `<omega_trace>` onto coset LDE domain.
pub fn coset_lde(trace_evals: &[Goldilocks], blowup: usize, coset_shift: Goldilocks) -> (Vec<Goldilocks>, Vec<Goldilocks>) {
    let mut coeffs = trace_evals.to_vec();
    intt(&mut coeffs);
    let lde = coset_lde_from_coeffs(&coeffs, trace_evals.len() * blowup, coset_shift);
    (coeffs, lde)
}

/// Horner's method polynomial evaluation at a single point `z`.
pub fn eval_poly(coeffs: &[Goldilocks], z: Goldilocks) -> Goldilocks {
    let mut acc = Goldilocks::ZERO;
    for &c in coeffs.iter().rev() {
        acc = acc * z + c;
    }
    acc
}

/// Default coset shift generator (7) outside the 2-adic subgroup so coset and trace domains are disjoint.
pub const COSET_SHIFT: Goldilocks = Goldilocks(GENERATOR);
