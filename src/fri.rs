//! FRI (Fast Reed-Solomon IOP of Proximity) over the 128-bit Quadratic Extension Field F_{p^2},
//! with Proof-of-Work grinding for 128-bit conjectured security.

use crate::ext_field::GoldilocksExt2;
use crate::field::Goldilocks;
use crate::hash::{Digest, Transcript};
use crate::merkle::{MerkleProof, MerkleTree};

#[derive(Clone, Debug)]
pub struct FriLayerOpening {
    pub pair: (GoldilocksExt2, GoldilocksExt2),
    pub merkle_proof: MerkleProof,
}

#[derive(Clone, Debug)]
pub struct FriQueryProof {
    pub index: usize,
    pub layer_openings: Vec<FriLayerOpening>,
}

#[derive(Clone, Debug)]
pub struct FriProof {
    pub layer_roots: Vec<Digest>,
    pub final_constant: GoldilocksExt2,
    pub pow_nonce: u64,
    pub grinding_bits: u32,
    pub query_proofs: Vec<FriQueryProof>,
}

/// Conjectured FRI soundness over 128-bit F_{p^2}: q * log2(N / d) + grinding_bits (capped at 128).
pub fn estimated_soundness_bits(
    domain_size: usize,
    max_degree: usize,
    num_queries: usize,
    grinding_bits: u32,
) -> f64 {
    let inv_rate = (domain_size as f64) / (max_degree as f64);
    let total = (num_queries as f64) * inv_rate.log2() + (grinding_bits as f64);
    total.min(128.0)
}

/// FRI Prover over F_{p^2} with PoW grinding before query sampling.
pub fn fri_prove(
    mut evals: Vec<GoldilocksExt2>,
    max_degree: usize,
    mut coset_shift: Goldilocks,
    num_queries: usize,
    grinding_bits: u32,
    transcript: &mut Transcript,
) -> (FriProof, Vec<usize>) {
    let initial_domain_size = evals.len();
    assert!(initial_domain_size.is_power_of_two());
    assert!(max_degree.is_power_of_two());
    assert!(initial_domain_size > max_degree);

    let num_folds = max_degree.trailing_zeros() as usize;
    let inv_two = Goldilocks::new(2).inv().unwrap();

    let mut trees = Vec::with_capacity(num_folds);
    let mut layer_pairs: Vec<Vec<(GoldilocksExt2, GoldilocksExt2)>> = Vec::with_capacity(num_folds);
    let mut layer_roots = Vec::with_capacity(num_folds);

    for round in 0..num_folds {
        let n = evals.len();
        let half = n / 2;
        let omega = Goldilocks::primitive_root_of_unity(n.trailing_zeros());

        let mut pairs = Vec::with_capacity(half);
        for i in 0..half {
            pairs.push((evals[i], evals[i + half]));
        }

        let tree = MerkleTree::from_ext_pair_leaves(&pairs);
        let root = tree.root();
        transcript.absorb_digest(format!("fri_root_{round}").as_bytes(), &root);
        let alpha = transcript.squeeze_ext(format!("fri_alpha_{round}").as_bytes());

        let mut xs = Vec::with_capacity(half);
        let mut x = coset_shift;
        for _ in 0..half {
            xs.push(x);
            x *= omega;
        }
        let inv_xs = Goldilocks::batch_inv(&xs).expect("coset points are nonzero");

        let mut next_evals = Vec::with_capacity(half);
        for i in 0..half {
            let (f_pos, f_neg) = pairs[i];
            let f_even = (f_pos + f_neg).mul_base(inv_two);
            let f_odd = (f_pos - f_neg).mul_base(inv_two * inv_xs[i]);
            next_evals.push(f_even + alpha * f_odd);
        }

        trees.push(tree);
        layer_pairs.push(pairs);
        layer_roots.push(root);
        evals = next_evals;
        coset_shift = coset_shift * coset_shift;
    }

    let final_constant = evals[0];
    transcript.absorb_ext(b"fri_final_const", final_constant);

    // Proof-of-Work grinding before drawing FRI query indices.
    let pow_nonce = transcript.grind_pow(grinding_bits);
    let query_indices = transcript.squeeze_indices(b"fri_queries", num_queries, initial_domain_size);
    let mut query_proofs = Vec::with_capacity(num_queries);

    for &init_idx in &query_indices {
        let mut idx = init_idx;
        let mut domain_n = initial_domain_size;
        let mut layer_openings = Vec::with_capacity(num_folds);

        for round in 0..num_folds {
            let half = domain_n / 2;
            let pos = idx % half;
            layer_openings.push(FriLayerOpening {
                pair: layer_pairs[round][pos],
                merkle_proof: trees[round].open(pos),
            });
            idx = pos;
            domain_n = half;
        }

        query_proofs.push(FriQueryProof {
            index: init_idx,
            layer_openings,
        });
    }

    (
        FriProof {
            layer_roots,
            final_constant,
            pow_nonce,
            grinding_bits,
            query_proofs,
        },
        query_indices,
    )
}

/// FRI Verifier over F_{p^2}: checks PoW grinding, Merkle paths, folding algebra, and final constant.
pub fn fri_verify(
    proof: &FriProof,
    initial_domain_size: usize,
    max_degree: usize,
    initial_coset_shift: Goldilocks,
    num_queries: usize,
    expected_grinding_bits: u32,
    transcript: &mut Transcript,
) -> Result<Vec<(usize, GoldilocksExt2)>, &'static str> {
    let num_folds = max_degree.trailing_zeros() as usize;
    if proof.layer_roots.len() != num_folds {
        return Err("FRI layer root count mismatch");
    }
    if proof.query_proofs.len() != num_queries {
        return Err("FRI query proof count mismatch");
    }
    if proof.grinding_bits < expected_grinding_bits {
        return Err("FRI PoW grinding bits below policy threshold");
    }

    let mut alphas = Vec::with_capacity(num_folds);
    for (round, root) in proof.layer_roots.iter().enumerate() {
        transcript.absorb_digest(format!("fri_root_{round}").as_bytes(), root);
        alphas.push(transcript.squeeze_ext(format!("fri_alpha_{round}").as_bytes()));
    }
    transcript.absorb_ext(b"fri_final_const", proof.final_constant);

    if !transcript.verify_pow(proof.pow_nonce, proof.grinding_bits) {
        return Err("FRI PoW grinding nonce invalid");
    }

    let expected_indices = transcript.squeeze_indices(b"fri_queries", num_queries, initial_domain_size);
    let inv_two = Goldilocks::new(2).inv().unwrap();
    let mut layer0_evals = Vec::with_capacity(num_queries);

    for (q_idx, q_proof) in proof.query_proofs.iter().enumerate() {
        if q_proof.index != expected_indices[q_idx] {
            return Err("FRI query index mismatch");
        }
        if q_proof.layer_openings.len() != num_folds {
            return Err("FRI query opening depth mismatch");
        }

        let mut idx = q_proof.index;
        let mut domain_n = initial_domain_size;
        let mut shift = initial_coset_shift;
        let mut expected_val: Option<GoldilocksExt2> = None;

        for round in 0..num_folds {
            let half = domain_n / 2;
            let pos = idx % half;
            let opening = &q_proof.layer_openings[round];

            if opening.merkle_proof.index != pos {
                return Err("FRI Merkle proof index mismatch");
            }
            if !MerkleTree::verify_ext_pair(&proof.layer_roots[round], opening.pair, &opening.merkle_proof) {
                return Err("FRI Merkle proof invalid");
            }

            let val_at_idx = if idx < half {
                opening.pair.0
            } else {
                opening.pair.1
            };

            if round == 0 {
                layer0_evals.push((q_proof.index, val_at_idx));
            } else if Some(val_at_idx) != expected_val {
                return Err("FRI folding consistency failed");
            }

            let omega = Goldilocks::primitive_root_of_unity(domain_n.trailing_zeros());
            let x = shift * omega.pow(pos as u64);
            let x_inv = x.inv().ok_or("zero coset point")?;

            let (f_pos, f_neg) = opening.pair;
            let f_even = (f_pos + f_neg).mul_base(inv_two);
            let f_odd = (f_pos - f_neg).mul_base(inv_two * x_inv);
            expected_val = Some(f_even + alphas[round] * f_odd);

            idx = pos;
            domain_n = half;
            shift = shift * shift;
        }

        if expected_val != Some(proof.final_constant) {
            return Err("FRI final constant check failed");
        }
    }

    Ok(layer0_evals)
}
