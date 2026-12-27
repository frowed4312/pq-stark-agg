//! DEEP-STARK Prover & Verifier over F_{p^2} (128-bit Security) for Genuine WOTS+ Aggregation.
//!
//! Upgrades over v0.1:
//! 1. Verifies genuine WOTS+ signatures against FIXED public keys + Winternitz checksums.
//! 2. Lifts Fiat-Shamir composition weights, DEEP out-of-domain point z, and FRI folding
//!    into quadratic extension field F_{p^2} = F_p[u]/(u^2 - 7) for 128-bit security.
//! 3. Implements DEEP-ALI out-of-domain polynomial consistency + PoW grinding.

use crate::ext_field::{eval_base_poly_at_ext, GoldilocksExt2};
use crate::field::Goldilocks;
use crate::fri::{estimated_soundness_bits, fri_prove, fri_verify, FriProof};
use crate::hash::{Digest, Transcript};
use crate::merkle::{MerkleProof, MerkleTree};
use crate::ntt::{coset_lde, coset_lde_from_coeffs, intt, COSET_SHIFT};
use crate::wots::{
    chain_step, encode_message_with_checksum, round_constant, verify_wots_single, WotsPublicKey,
    WotsSignature, PADDED_CHAINS, TOTAL_CHAINS, WOTS_W,
};

/// LDE blowup factor (32x gives FRI rate rho = 8/32 = 1/4 for degree-7 AIR constraints).
pub const BLOWUP_FACTOR: usize = 32;
/// Degree bound multiplier for Q(X) and DEEP quotient D(X): deg < 8 * T.
pub const COMPOSITION_DEGREE_MULT: usize = 8;
/// Trace rows per WOTS+ signature: 32 padded chain slots * 16 steps = 512 rows.
pub const ROWS_PER_WOTS: usize = PADDED_CHAINS * WOTS_W;

#[derive(Clone, Debug)]
pub struct WotsBatchStatement {
    pub public_keys: Vec<WotsPublicKey>,
    pub signatures: Vec<WotsSignature>,
}

#[derive(Clone, Debug)]
pub struct DeepQueryOpening {
    pub trace_val: Goldilocks,
    pub trace_proof: MerkleProof,
    pub comp_val: GoldilocksExt2,
    pub comp_proof: MerkleProof,
}

#[derive(Clone, Debug)]
pub struct StarkProof {
    pub trace_root: Digest,
    pub comp_root: Digest,
    /// Out-of-domain DEEP evaluations at z in F_{p^2}.
    pub ood_t_z: GoldilocksExt2,
    pub ood_t_wz: GoldilocksExt2,
    pub ood_q_z: GoldilocksExt2,
    pub fri_proof: FriProof,
    pub query_openings: Vec<DeepQueryOpening>,
    pub num_queries: usize,
    pub grinding_bits: u32,
}

impl StarkProof {
    pub fn size_bytes(&self) -> usize {
        let mut total = 32 + 32 + 16 * 3; // roots + 3 OOD F_{p^2} values
        total += self.fri_proof.layer_roots.len() * 32 + 16 + 8;
        for qp in &self.fri_proof.query_proofs {
            total += 8;
            for lo in &qp.layer_openings {
                total += 32 + lo.merkle_proof.siblings.len() * 32;
            }
        }
        for qo in &self.query_openings {
            total += 8 + 16 + (qo.trace_proof.siblings.len() + qo.comp_proof.siblings.len()) * 32;
        }
        total
    }

    pub fn estimated_soundness_bits(&self, trace_len: usize) -> f64 {
        let lde_size = trace_len * BLOWUP_FACTOR;
        let max_deg = trace_len * COMPOSITION_DEGREE_MULT;
        estimated_soundness_bits(lde_size, max_deg, self.num_queries, self.grinding_bits)
    }
}

/// Public AIR column polynomials derived deterministically from the WOTS+ statement.
struct PublicColumns {
    s_coeffs: Vec<Goldilocks>,
    c_coeffs: Vec<Goldilocks>,
    start_sel_coeffs: Vec<Goldilocks>,
    start_val_coeffs: Vec<Goldilocks>,
    end_sel_coeffs: Vec<Goldilocks>,
    end_val_coeffs: Vec<Goldilocks>,
}

fn build_public_columns(stmt: &WotsBatchStatement) -> PublicColumns {
    let k = stmt.public_keys.len();
    let t = k * ROWS_PER_WOTS;
    let mut s = vec![Goldilocks::ZERO; t];
    let mut c = vec![Goldilocks::ZERO; t];
    let mut start_sel = vec![Goldilocks::ZERO; t];
    let mut start_val = vec![Goldilocks::ZERO; t];
    let mut end_sel = vec![Goldilocks::ZERO; t];
    let mut end_val = vec![Goldilocks::ZERO; t];

    for sig_idx in 0..k {
        let pk = &stmt.public_keys[sig_idx];
        let sig = &stmt.signatures[sig_idx];
        let digits = encode_message_with_checksum(&pk.pk_root, &sig.message);
        let sig_base = sig_idx * ROWS_PER_WOTS;

        for j in 0..TOTAL_CHAINS {
            let chain_base = sig_base + j * WOTS_W;
            let d_j = digits[j];
            start_sel[chain_base + d_j] = Goldilocks::ONE;
            start_val[chain_base + d_j] = sig.sig_values[j];

            for step in d_j..(WOTS_W - 1) {
                s[chain_base + step] = Goldilocks::ONE;
                c[chain_base + step] = round_constant(j, step);
            }

            end_sel[chain_base + (WOTS_W - 1)] = Goldilocks::ONE;
            end_val[chain_base + (WOTS_W - 1)] = pk.endpoints[j];
        }
    }

    intt(&mut s);
    intt(&mut c);
    intt(&mut start_sel);
    intt(&mut start_val);
    intt(&mut end_sel);
    intt(&mut end_val);

    PublicColumns {
        s_coeffs: s,
        c_coeffs: c,
        start_sel_coeffs: start_sel,
        start_val_coeffs: start_val,
        end_sel_coeffs: end_sel,
        end_val_coeffs: end_val,
    }
}

/// Build the execution trace of length T = K * 512 for K genuine WOTS+ signatures.
pub fn build_wots_aggregation_trace(
    public_keys: Vec<WotsPublicKey>,
    signatures: Vec<WotsSignature>,
) -> Result<(Vec<Goldilocks>, WotsBatchStatement), &'static str> {
    let k = public_keys.len();
    if k == 0 || !k.is_power_of_two() || signatures.len() != k {
        return Err("number of WOTS+ signatures must be a nonzero power of two");
    }

    let mut trace = vec![Goldilocks::ZERO; k * ROWS_PER_WOTS];
    for sig_idx in 0..k {
        let pk = &public_keys[sig_idx];
        let sig = &signatures[sig_idx];
        if !verify_wots_single(pk, sig) {
            return Err("invalid WOTS+ signature rejected before STARK aggregation");
        }
        let digits = encode_message_with_checksum(&pk.pk_root, &sig.message);
        let sig_base = sig_idx * ROWS_PER_WOTS;

        for j in 0..TOTAL_CHAINS {
            let chain_base = sig_base + j * WOTS_W;
            let d_j = digits[j];
            let mut state = sig.sig_values[j];
            trace[chain_base + d_j] = state;
            for step in d_j..(WOTS_W - 1) {
                state = chain_step(state, round_constant(j, step));
                trace[chain_base + step + 1] = state;
            }
        }
    }

    Ok((trace, WotsBatchStatement { public_keys, signatures }))
}

fn absorb_statement(transcript: &mut Transcript, stmt: &WotsBatchStatement) {
    transcript.absorb_bytes(b"num_wots", &(stmt.public_keys.len() as u64).to_le_bytes());
    for (pk, sig) in stmt.public_keys.iter().zip(stmt.signatures.iter()) {
        transcript.absorb_digest(b"pk_root", &pk.pk_root);
        transcript.absorb_bytes(b"msg", &sig.message);
        for &v in &sig.sig_values {
            transcript.absorb_field(b"sig_val", v);
        }
    }
}

/// Evaluate base-field polynomial on coset LDE domain.
fn eval_ext_poly_at_z(coeffs_c0: &[Goldilocks], coeffs_c1: &[Goldilocks], z: GoldilocksExt2) -> GoldilocksExt2 {
    let v0 = eval_base_poly_at_ext(coeffs_c0, z);
    let v1 = eval_base_poly_at_ext(coeffs_c1, z);
    v0 + GoldilocksExt2::new(Goldilocks::ZERO, Goldilocks::ONE) * v1
}

/// Recover coefficients of an F_{p^2} polynomial from its coset LDE evaluations.
fn coset_lde_ext_to_coeffs(evals: &[GoldilocksExt2], coset_shift: Goldilocks) -> (Vec<Goldilocks>, Vec<Goldilocks>) {
    let mut c0: Vec<Goldilocks> = evals.iter().map(|e| e.c0).collect();
    let mut c1: Vec<Goldilocks> = evals.iter().map(|e| e.c1).collect();
    intt(&mut c0);
    intt(&mut c1);
    let shift_inv = coset_shift.inv().unwrap();
    let mut pow = Goldilocks::ONE;
    for i in 0..evals.len() {
        c0[i] *= pow;
        c1[i] *= pow;
        pow *= shift_inv;
    }
    (c0, c1)
}

/// Generate a 128-bit DEEP-STARK proof over F_{p^2} aggregating K WOTS+ signatures.
pub fn stark_prove(
    trace: &[Goldilocks],
    stmt: &WotsBatchStatement,
    num_queries: usize,
    grinding_bits: u32,
) -> StarkProof {
    let k = stmt.public_keys.len();
    let t = k * ROWS_PER_WOTS;
    assert_eq!(trace.len(), t);
    let lde_size = t * BLOWUP_FACTOR;

    let mut transcript = Transcript::new(b"PQ-DEEP-STARK-WOTS-V2");
    absorb_statement(&mut transcript, stmt);

    // 1. Commit to trace LDE on coset D.
    let (trace_coeffs, trace_lde) = coset_lde(trace, BLOWUP_FACTOR, COSET_SHIFT);
    let trace_tree = MerkleTree::from_field_leaves(&trace_lde);
    let trace_root = trace_tree.root();
    transcript.absorb_digest(b"trace_root", &trace_root);

    // 2. Sample 128-bit F_{p^2} AIR composition weights.
    let alpha_trans = transcript.squeeze_ext(b"alpha_trans");
    let alpha_start = transcript.squeeze_ext(b"alpha_start");
    let alpha_end = transcript.squeeze_ext(b"alpha_end");

    // 3. Evaluate public columns on LDE coset.
    let cols = build_public_columns(stmt);
    let s_lde = coset_lde_from_coeffs(&cols.s_coeffs, lde_size, COSET_SHIFT);
    let c_lde = coset_lde_from_coeffs(&cols.c_coeffs, lde_size, COSET_SHIFT);
    let start_sel_lde = coset_lde_from_coeffs(&cols.start_sel_coeffs, lde_size, COSET_SHIFT);
    let start_val_lde = coset_lde_from_coeffs(&cols.start_val_coeffs, lde_size, COSET_SHIFT);
    let end_sel_lde = coset_lde_from_coeffs(&cols.end_sel_coeffs, lde_size, COSET_SHIFT);
    let end_val_lde = coset_lde_from_coeffs(&cols.end_val_coeffs, lde_size, COSET_SHIFT);

    let omega_lde = Goldilocks::primitive_root_of_unity(lde_size.trailing_zeros());
    let mut denom_z_h = Vec::with_capacity(lde_size);
    let mut xs = Vec::with_capacity(lde_size);
    let mut x = COSET_SHIFT;
    for _ in 0..lde_size {
        xs.push(x);
        denom_z_h.push(x.pow(t as u64) - Goldilocks::ONE);
        x *= omega_lde;
    }
    let inv_z_h = Goldilocks::batch_inv(&denom_z_h).expect("coset disjoint from H");

    // 4. Compute F_{p^2} composition polynomial Q(X) on LDE coset and commit to it.
    let mut comp_lde = Vec::with_capacity(lde_size);
    for i in 0..lde_size {
        let cur = trace_lde[i];
        let next = trace_lde[(i + BLOWUP_FACTOR) % lde_size];
        let c_trans = s_lde[i] * (next - chain_step(cur, c_lde[i]));
        let c_start = start_sel_lde[i] * (cur - start_val_lde[i]);
        let c_end = end_sel_lde[i] * (cur - end_val_lde[i]);

        let num = alpha_trans.mul_base(c_trans)
            + alpha_start.mul_base(c_start)
            + alpha_end.mul_base(c_end);
        comp_lde.push(num.mul_base(inv_z_h[i]));
    }

    let comp_tree = MerkleTree::from_ext_leaves(&comp_lde);
    let comp_root = comp_tree.root();
    transcript.absorb_digest(b"comp_root", &comp_root);

    // 5. DEEP Out-of-Domain Sampling: draw z in F_{p^2} \ (H U D).
    let z = loop {
        let cand = transcript.squeeze_ext(b"deep_z");
        if cand.c1 != Goldilocks::ZERO {
            // Guaranteed outside base-field domains H and D!
            break cand;
        }
    };
    let omega_t = Goldilocks::primitive_root_of_unity(t.trailing_zeros());
    let wz = z.mul_base(omega_t);

    let ood_t_z = eval_base_poly_at_ext(&trace_coeffs, z);
    let ood_t_wz = eval_base_poly_at_ext(&trace_coeffs, wz);

    // Recover Q(X) coefficients (degree < 8*T) to evaluate Q(z) cleanly.
    let (q_c0, q_c1) = coset_lde_ext_to_coeffs(&comp_lde, COSET_SHIFT);
    let max_deg = t * COMPOSITION_DEGREE_MULT;
    let ood_q_z = eval_ext_poly_at_z(&q_c0[..max_deg], &q_c1[..max_deg], z);

    transcript.absorb_ext(b"ood_t_z", ood_t_z);
    transcript.absorb_ext(b"ood_t_wz", ood_t_wz);
    transcript.absorb_ext(b"ood_q_z", ood_q_z);

    // 6. Build DEEP quotient polynomial D(X) in F_{p^2} (degree < 8*T).
    let gamma_0 = transcript.squeeze_ext(b"deep_g0");
    let gamma_1 = transcript.squeeze_ext(b"deep_g1");
    let gamma_2 = transcript.squeeze_ext(b"deep_g2");

    let x_minus_z: Vec<GoldilocksExt2> = xs.iter().map(|&xi| GoldilocksExt2::from_base(xi) - z).collect();
    let x_minus_wz: Vec<GoldilocksExt2> = xs.iter().map(|&xi| GoldilocksExt2::from_base(xi) - wz).collect();
    let inv_x_z = GoldilocksExt2::batch_inv(&x_minus_z).expect("z outside D");
    let inv_x_wz = GoldilocksExt2::batch_inv(&x_minus_wz).expect("w*z outside D");

    let mut deep_lde = Vec::with_capacity(lde_size);
    for i in 0..lde_size {
        let tx = GoldilocksExt2::from_base(trace_lde[i]);
        let qx = comp_lde[i];
        let term0 = gamma_0 * (tx - ood_t_z) * inv_x_z[i];
        let term1 = gamma_1 * (tx - ood_t_wz) * inv_x_wz[i];
        let term2 = gamma_2 * (qx - ood_q_z) * inv_x_z[i];
        deep_lde.push(term0 + term1 + term2);
    }

    // 7. Run F_{p^2}-FRI with PoW grinding on D(X).
    let (fri_proof, query_indices) = fri_prove(
        deep_lde,
        max_deg,
        COSET_SHIFT,
        num_queries,
        grinding_bits,
        &mut transcript,
    );

    let mut query_openings = Vec::with_capacity(num_queries);
    for &idx in &query_indices {
        query_openings.push(DeepQueryOpening {
            trace_val: trace_lde[idx],
            trace_proof: trace_tree.open(idx),
            comp_val: comp_lde[idx],
            comp_proof: comp_tree.open(idx),
        });
    }

    StarkProof {
        trace_root,
        comp_root,
        ood_t_z,
        ood_t_wz,
        ood_q_z,
        fri_proof,
        query_openings,
        num_queries,
        grinding_bits,
    }
}

/// Verify a 128-bit DEEP-STARK proof over F_{p^2} against the WOTS+ batch statement.
pub fn stark_verify(
    proof: &StarkProof,
    stmt: &WotsBatchStatement,
    min_grinding_bits: u32,
) -> Result<(), &'static str> {
    let k = stmt.public_keys.len();
    if k == 0 || !k.is_power_of_two() || stmt.signatures.len() != k {
        return Err("invalid WOTS+ statement dimensions");
    }
    let t = k * ROWS_PER_WOTS;
    let lde_size = t * BLOWUP_FACTOR;

    let mut transcript = Transcript::new(b"PQ-DEEP-STARK-WOTS-V2");
    absorb_statement(&mut transcript, stmt);
    transcript.absorb_digest(b"trace_root", &proof.trace_root);

    let alpha_trans = transcript.squeeze_ext(b"alpha_trans");
    let alpha_start = transcript.squeeze_ext(b"alpha_start");
    let alpha_end = transcript.squeeze_ext(b"alpha_end");

    transcript.absorb_digest(b"comp_root", &proof.comp_root);

    let z = loop {
        let cand = transcript.squeeze_ext(b"deep_z");
        if cand.c1 != Goldilocks::ZERO {
            break cand;
        }
    };
    let omega_t = Goldilocks::primitive_root_of_unity(t.trailing_zeros());
    let wz = z.mul_base(omega_t);

    // 1. Out-of-Domain DEEP AIR Identity Check at z in F_{p^2}!
    let cols = build_public_columns(stmt);
    let s_z = eval_base_poly_at_ext(&cols.s_coeffs, z);
    let c_z = eval_base_poly_at_ext(&cols.c_coeffs, z);
    let start_sel_z = eval_base_poly_at_ext(&cols.start_sel_coeffs, z);
    let start_val_z = eval_base_poly_at_ext(&cols.start_val_coeffs, z);
    let end_sel_z = eval_base_poly_at_ext(&cols.end_sel_coeffs, z);
    let end_val_z = eval_base_poly_at_ext(&cols.end_val_coeffs, z);

    let step_in = proof.ood_t_z + c_z;
    let step_in2 = step_in * step_in;
    let step_in4 = step_in2 * step_in2;
    let step_out = step_in4 * step_in2 * step_in; // (t(z) + c(z))^7 in F_{p^2}

    let c_trans_z = s_z * (proof.ood_t_wz - step_out);
    let c_start_z = start_sel_z * (proof.ood_t_z - start_val_z);
    let c_end_z = end_sel_z * (proof.ood_t_z - end_val_z);

    let lhs = proof.ood_q_z * (z.pow(t as u64) - GoldilocksExt2::ONE);
    let rhs = alpha_trans * c_trans_z + alpha_start * c_start_z + alpha_end * c_end_z;
    if lhs != rhs {
        return Err("DEEP out-of-domain AIR identity failed at z in F_{p^2}");
    }

    transcript.absorb_ext(b"ood_t_z", proof.ood_t_z);
    transcript.absorb_ext(b"ood_t_wz", proof.ood_t_wz);
    transcript.absorb_ext(b"ood_q_z", proof.ood_q_z);

    let gamma_0 = transcript.squeeze_ext(b"deep_g0");
    let gamma_1 = transcript.squeeze_ext(b"deep_g1");
    let gamma_2 = transcript.squeeze_ext(b"deep_g2");

    // 2. Verify F_{p^2}-FRI low-degree proof & PoW grinding.
    let max_deg = t * COMPOSITION_DEGREE_MULT;
    let layer0_deep = fri_verify(
        &proof.fri_proof,
        lde_size,
        max_deg,
        COSET_SHIFT,
        proof.num_queries,
        min_grinding_bits,
        &mut transcript,
    )?;

    if proof.query_openings.len() != proof.num_queries {
        return Err("DEEP query opening count mismatch");
    }

    // 3. Verify trace & composition Merkle proofs and DEEP quotient consistency at every query.
    let omega_lde = Goldilocks::primitive_root_of_unity(lde_size.trailing_zeros());
    for (q_idx, &(idx, d_from_fri)) in layer0_deep.iter().enumerate() {
        let qo = &proof.query_openings[q_idx];
        if qo.trace_proof.index != idx || qo.comp_proof.index != idx {
            return Err("DEEP Merkle proof index mismatch");
        }
        if !MerkleTree::verify_field(&proof.trace_root, qo.trace_val, &qo.trace_proof) {
            return Err("trace Merkle proof invalid");
        }
        if !MerkleTree::verify_ext(&proof.comp_root, qo.comp_val, &qo.comp_proof) {
            return Err("composition Merkle proof invalid");
        }

        let x = GoldilocksExt2::from_base(COSET_SHIFT * omega_lde.pow(idx as u64));
        let tx = GoldilocksExt2::from_base(qo.trace_val);
        let expected_d = gamma_0 * (tx - proof.ood_t_z) / (x - z)
            + gamma_1 * (tx - proof.ood_t_wz) / (x - wz)
            + gamma_2 * (qo.comp_val - proof.ood_q_z) / (x - z);

        if expected_d != d_from_fri {
            return Err("DEEP quotient consistency mismatch at query point");
        }
    }

    Ok(())
}
