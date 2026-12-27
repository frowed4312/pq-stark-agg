//! Genuine Winternitz One-Time Signature Plus (WOTS+) over the Goldilocks Field.
//!
//! Fixes the classic hash-chain pitfall:
//! - Public key is FIXED at keygen() (never changes per message).
//! - Message is encoded into base-W (W=16) digits PLUS Winternitz checksum digits
//!   C = sum(W - 1 - d_i), preventing forward-chain forgery attacks.
//! - Uses the Goldilocks degree-7 bijection S-box F(x, c) = (x + c)^7 mod p.

use crate::field::Goldilocks;
use crate::hash::{sha3_256, shake256, Digest};

/// Winternitz parameter W = 16 (4-bit digits, max chain steps = W - 1 = 15).
pub const WOTS_W: usize = 16;
/// 16 message digits (64-bit bound digest) + 3 checksum digits = 19 active chains.
pub const MSG_CHAINS: usize = 16;
pub const CSUM_CHAINS: usize = 3;
pub const TOTAL_CHAINS: usize = MSG_CHAINS + CSUM_CHAINS;
/// Power-of-two padded chain slots per WOTS+ signature (for NTT alignment).
pub const PADDED_CHAINS: usize = 32;

/// Deterministic domain-separated round constant for (chain_idx, step).
pub fn round_constant(chain_idx: usize, step: usize) -> Goldilocks {
    let mut input = b"PQ-WOTS-PLUS-RC-V2:".to_vec();
    input.extend_from_slice(&(chain_idx as u32).to_le_bytes());
    input.extend_from_slice(&(step as u32).to_le_bytes());
    let bytes = shake256(&input, 8);
    Goldilocks::new(u64::from_le_bytes(bytes.try_into().unwrap()))
}

/// Goldilocks degree-7 S-box permutation: F(x, c) = (x + c)^7 mod p (gcd(7, p-1) = 1).
#[inline(always)]
pub fn chain_step(x: Goldilocks, c: Goldilocks) -> Goldilocks {
    let t = x + c;
    let t2 = t * t;
    let t4 = t2 * t2;
    let t6 = t4 * t2;
    t6 * t
}

/// Advance chain `chain_idx` from `start_step` by `steps` rounds.
pub fn eval_chain(mut state: Goldilocks, chain_idx: usize, start_step: usize, steps: usize) -> Goldilocks {
    for r in 0..steps {
        state = chain_step(state, round_constant(chain_idx, start_step + r));
    }
    state
}

/// Encode a message bound to `pk_root` into 16 base-16 message digits + 3 checksum digits.
pub fn encode_message_with_checksum(pk_root: &Digest, message: &[u8]) -> [usize; TOTAL_CHAINS] {
    let mut buf = Vec::with_capacity(16 + 32 + message.len());
    buf.extend_from_slice(b"WOTS-PLUS-MSG-V2:");
    buf.extend_from_slice(pk_root);
    buf.extend_from_slice(message);
    let digest = sha3_256(&buf);

    let mut digits = [0usize; TOTAL_CHAINS];
    let mut checksum = 0usize;
    for i in 0..8 {
        let hi = ((digest[i] >> 4) & 0x0F) as usize;
        let lo = (digest[i] & 0x0F) as usize;
        digits[2 * i] = hi;
        digits[2 * i + 1] = lo;
        checksum += (WOTS_W - 1 - hi) + (WOTS_W - 1 - lo);
    }
    // Checksum <= 16 * 15 = 240 < 16^3 = 4096; encode in 3 base-16 digits (MSB first).
    digits[16] = (checksum >> 8) & 0x0F;
    digits[17] = (checksum >> 4) & 0x0F;
    digits[18] = checksum & 0x0F;
    digits
}

#[derive(Clone, Debug)]
pub struct WotsPublicKey {
    /// Fixed endpoints pk_j = F^(15)(sk_j) for j = 0..19.
    pub endpoints: [Goldilocks; TOTAL_CHAINS],
    /// SHA3-256 commitment to all 19 endpoints.
    pub pk_root: Digest,
}

#[derive(Clone)]
pub struct WotsKeyPair {
    secret_seeds: [Goldilocks; TOTAL_CHAINS],
    pub public_key: WotsPublicKey,
}

#[derive(Clone, Debug)]
pub struct WotsSignature {
    /// Revealed chain values sigma_j = F^(d_j)(sk_j) for j = 0..19.
    pub sig_values: [Goldilocks; TOTAL_CHAINS],
    pub message: Vec<u8>,
}

impl WotsKeyPair {
    /// Generate a FIXED WOTS+ keypair from a 32-byte master seed.
    pub fn keygen(seed: &[u8; 32]) -> Self {
        let mut secret_seeds = [Goldilocks::ZERO; TOTAL_CHAINS];
        let mut endpoints = [Goldilocks::ZERO; TOTAL_CHAINS];
        let mut pk_bytes = Vec::with_capacity(TOTAL_CHAINS * 8);

        for j in 0..TOTAL_CHAINS {
            let mut in_buf = Vec::with_capacity(40);
            in_buf.extend_from_slice(seed);
            in_buf.extend_from_slice(&(j as u64).to_le_bytes());
            let sk_bytes = shake256(&in_buf, 8);
            let sk_j = Goldilocks::new(u64::from_le_bytes(sk_bytes.try_into().unwrap()));
            secret_seeds[j] = sk_j;

            let pk_j = eval_chain(sk_j, j, 0, WOTS_W - 1);
            endpoints[j] = pk_j;
            pk_bytes.extend_from_slice(&pk_j.to_le_bytes());
        }

        let pk_root = sha3_256(&pk_bytes);
        Self {
            secret_seeds,
            public_key: WotsPublicKey { endpoints, pk_root },
        }
    }

    /// Sign an arbitrary message under the FIXED public key.
    /// (As a One-Time Signature, each keypair must sign at most one message.)
    pub fn sign(&self, message: &[u8]) -> WotsSignature {
        let digits = encode_message_with_checksum(&self.public_key.pk_root, message);
        let mut sig_values = [Goldilocks::ZERO; TOTAL_CHAINS];
        for j in 0..TOTAL_CHAINS {
            sig_values[j] = eval_chain(self.secret_seeds[j], j, 0, digits[j]);
        }
        WotsSignature {
            sig_values,
            message: message.to_vec(),
        }
    }
}

/// Standalone verification of a WOTS+ signature against its FIXED public key.
pub fn verify_wots_single(pk: &WotsPublicKey, sig: &WotsSignature) -> bool {
    let digits = encode_message_with_checksum(&pk.pk_root, &sig.message);
    for j in 0..TOTAL_CHAINS {
        let remaining = (WOTS_W - 1) - digits[j];
        let end = eval_chain(sig.sig_values[j], j, digits[j], remaining);
        if end != pk.endpoints[j] {
            return false;
        }
    }
    true
}
