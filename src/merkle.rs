//! Domain-separated SHA3-256 Merkle Tree for STARK & F_{p^2}-FRI commitments.

use crate::ext_field::GoldilocksExt2;
use crate::field::Goldilocks;
use crate::hash::{sha3_256, Digest};

#[derive(Clone, Debug)]
pub struct MerkleProof {
    pub index: usize,
    pub siblings: Vec<Digest>,
}

#[derive(Clone, Debug)]
pub struct MerkleTree {
    nodes: Vec<Digest>,
    num_leaves: usize,
}

fn hash_leaf(data: &[u8]) -> Digest {
    let mut buf = Vec::with_capacity(1 + data.len());
    buf.push(0x00);
    buf.extend_from_slice(data);
    sha3_256(&buf)
}

fn hash_internal(left: &Digest, right: &Digest) -> Digest {
    let mut buf = [0u8; 65];
    buf[0] = 0x01;
    buf[1..33].copy_from_slice(left);
    buf[33..65].copy_from_slice(right);
    sha3_256(&buf)
}

impl MerkleTree {
    pub fn from_field_leaves(leaves: &[Goldilocks]) -> Self {
        let n = leaves.len();
        assert!(n.is_power_of_two());
        let mut nodes = vec![[0u8; 32]; 2 * n];
        for i in 0..n {
            nodes[n + i] = hash_leaf(&leaves[i].to_le_bytes());
        }
        for i in (1..n).rev() {
            nodes[i] = hash_internal(&nodes[2 * i], &nodes[2 * i + 1]);
        }
        Self { nodes, num_leaves: n }
    }

    pub fn from_ext_leaves(leaves: &[GoldilocksExt2]) -> Self {
        let n = leaves.len();
        assert!(n.is_power_of_two());
        let mut nodes = vec![[0u8; 32]; 2 * n];
        for i in 0..n {
            nodes[n + i] = hash_leaf(&leaves[i].to_le_bytes());
        }
        for i in (1..n).rev() {
            nodes[i] = hash_internal(&nodes[2 * i], &nodes[2 * i + 1]);
        }
        Self { nodes, num_leaves: n }
    }

    pub fn from_ext_pair_leaves(pairs: &[(GoldilocksExt2, GoldilocksExt2)]) -> Self {
        let n = pairs.len();
        assert!(n.is_power_of_two());
        let mut nodes = vec![[0u8; 32]; 2 * n];
        for i in 0..n {
            let mut bytes = [0u8; 32];
            bytes[0..16].copy_from_slice(&pairs[i].0.to_le_bytes());
            bytes[16..32].copy_from_slice(&pairs[i].1.to_le_bytes());
            nodes[n + i] = hash_leaf(&bytes);
        }
        for i in (1..n).rev() {
            nodes[i] = hash_internal(&nodes[2 * i], &nodes[2 * i + 1]);
        }
        Self { nodes, num_leaves: n }
    }

    pub fn root(&self) -> Digest {
        self.nodes[1]
    }

    pub fn open(&self, index: usize) -> MerkleProof {
        assert!(index < self.num_leaves);
        let mut idx = self.num_leaves + index;
        let mut siblings = Vec::new();
        while idx > 1 {
            siblings.push(self.nodes[idx ^ 1]);
            idx >>= 1;
        }
        MerkleProof { index, siblings }
    }

    pub fn verify_field(root: &Digest, leaf: Goldilocks, proof: &MerkleProof) -> bool {
        Self::verify_bytes(root, &leaf.to_le_bytes(), proof)
    }

    pub fn verify_ext(root: &Digest, leaf: GoldilocksExt2, proof: &MerkleProof) -> bool {
        Self::verify_bytes(root, &leaf.to_le_bytes(), proof)
    }

    pub fn verify_ext_pair(root: &Digest, pair: (GoldilocksExt2, GoldilocksExt2), proof: &MerkleProof) -> bool {
        let mut bytes = [0u8; 32];
        bytes[0..16].copy_from_slice(&pair.0.to_le_bytes());
        bytes[16..32].copy_from_slice(&pair.1.to_le_bytes());
        Self::verify_bytes(root, &bytes, proof)
    }

    fn verify_bytes(root: &Digest, leaf_bytes: &[u8], proof: &MerkleProof) -> bool {
        let mut cur = hash_leaf(leaf_bytes);
        let mut idx = proof.index;
        for sibling in &proof.siblings {
            cur = if idx & 1 == 0 {
                hash_internal(&cur, sibling)
            } else {
                hash_internal(sibling, &cur)
            };
            idx >>= 1;
        }
        &cur == root
    }
}
