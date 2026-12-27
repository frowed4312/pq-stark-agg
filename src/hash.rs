//! NIST FIPS 202 Keccak-f[1600], SHA3-256, SHAKE256, and domain-separated Fiat-Shamir Transcript.
//! Zero external dependencies; verified against official NIST FIPS 202 test vectors.

use crate::ext_field::GoldilocksExt2;
use crate::field::Goldilocks;

const RC: [u64; 24] = [
    0x0000_0000_0000_0001, 0x0000_0000_0000_8082, 0x8000_0000_0000_808A, 0x8000_0000_8000_8000,
    0x0000_0000_0000_808B, 0x0000_0000_8000_0001, 0x8000_0000_8000_8081, 0x8000_0000_0000_8009,
    0x0000_0000_0000_008A, 0x0000_0000_0000_0088, 0x0000_0000_8000_8009, 0x0000_0000_8000_000A,
    0x0000_0000_8000_808B, 0x8000_0000_0000_008B, 0x8000_0000_0000_8089, 0x8000_0000_0000_8003,
    0x8000_0000_0000_8002, 0x8000_0000_0000_0080, 0x0000_0000_0000_800A, 0x8000_0000_8000_000A,
    0x8000_0000_8000_8081, 0x8000_0000_0000_8080, 0x0000_0000_8000_0001, 0x8000_0000_8000_8008,
];

const RHO: [u32; 25] = [
    0, 1, 62, 28, 27, 36, 44, 6, 55, 20, 3, 10, 43, 25, 39, 41, 45, 15, 21, 8, 18, 2, 61, 56, 14,
];

const PI: [usize; 25] = [
    0, 10, 20, 5, 15, 16, 1, 11, 21, 6, 7, 17, 2, 12, 22, 23, 8, 18, 3, 13, 14, 24, 9, 19, 4,
];

pub fn keccak_f1600(state: &mut [u64; 25]) {
    for &rc in &RC {
        let mut c = [0u64; 5];
        for x in 0..5 {
            c[x] = state[x] ^ state[x + 5] ^ state[x + 10] ^ state[x + 15] ^ state[x + 20];
        }
        let mut d = [0u64; 5];
        for x in 0..5 {
            d[x] = c[(x + 4) % 5] ^ c[(x + 1) % 5].rotate_left(1);
        }
        for y in 0..5 {
            for x in 0..5 {
                state[x + 5 * y] ^= d[x];
            }
        }

        let mut b = [0u64; 25];
        for i in 0..25 {
            b[PI[i]] = state[i].rotate_left(RHO[i]);
        }

        for y in 0..5 {
            let base = 5 * y;
            for x in 0..5 {
                state[base + x] = b[base + x] ^ ((!b[base + (x + 1) % 5]) & b[base + (x + 2) % 5]);
            }
        }
        state[0] ^= rc;
    }
}

fn sponge(input: &[u8], rate: usize, pad_byte: u8, output: &mut [u8]) {
    let mut state = [0u64; 25];
    let mut offset = 0;

    while offset + rate <= input.len() {
        for i in 0..(rate / 8) {
            let chunk = u64::from_le_bytes(input[offset + 8 * i..offset + 8 * i + 8].try_into().unwrap());
            state[i] ^= chunk;
        }
        keccak_f1600(&mut state);
        offset += rate;
    }

    let mut block = [0u8; 200];
    let rem = input.len() - offset;
    block[..rem].copy_from_slice(&input[offset..]);
    block[rem] ^= pad_byte;
    block[rate - 1] ^= 0x80;

    for i in 0..(rate / 8) {
        let chunk = u64::from_le_bytes(block[8 * i..8 * i + 8].try_into().unwrap());
        state[i] ^= chunk;
    }
    keccak_f1600(&mut state);

    let mut out_off = 0;
    while out_off < output.len() {
        let take = (output.len() - out_off).min(rate);
        let mut bytes = [0u8; 200];
        for i in 0..(rate / 8) {
            bytes[8 * i..8 * i + 8].copy_from_slice(&state[i].to_le_bytes());
        }
        output[out_off..out_off + take].copy_from_slice(&bytes[..take]);
        out_off += take;
        if out_off < output.len() {
            keccak_f1600(&mut state);
        }
    }
}

pub type Digest = [u8; 32];

/// NIST FIPS 202 SHA3-256 (rate = 136 bytes, domain pad = 0x06).
pub fn sha3_256(input: &[u8]) -> Digest {
    let mut out = [0u8; 32];
    sponge(input, 136, 0x06, &mut out);
    out
}

/// NIST FIPS 202 SHAKE256 XOF (rate = 136 bytes, domain pad = 0x1F).
pub fn shake256(input: &[u8], out_len: usize) -> Vec<u8> {
    let mut out = vec![0u8; out_len];
    sponge(input, 136, 0x1F, &mut out);
    out
}

/// Domain-separated Fiat-Shamir transcript backed by SHAKE256.
#[derive(Clone)]
pub struct Transcript {
    buf: Vec<u8>,
    counter: u64,
}

impl Transcript {
    pub fn new(domain_separator: &[u8]) -> Self {
        let mut buf = Vec::with_capacity(256);
        buf.extend_from_slice(b"PQ-STARK-FS-V1:");
        buf.extend_from_slice(&(domain_separator.len() as u64).to_le_bytes());
        buf.extend_from_slice(domain_separator);
        Self { buf, counter: 0 }
    }

    pub fn absorb_bytes(&mut self, label: &[u8], data: &[u8]) {
        self.buf.extend_from_slice(b"ABS:");
        self.buf.extend_from_slice(&(label.len() as u32).to_le_bytes());
        self.buf.extend_from_slice(label);
        self.buf.extend_from_slice(&(data.len() as u64).to_le_bytes());
        self.buf.extend_from_slice(data);
    }

    pub fn absorb_digest(&mut self, label: &[u8], digest: &Digest) {
        self.absorb_bytes(label, digest);
    }

    pub fn absorb_field(&mut self, label: &[u8], x: Goldilocks) {
        self.absorb_bytes(label, &x.to_le_bytes());
    }

    pub fn absorb_ext(&mut self, label: &[u8], x: GoldilocksExt2) {
        self.absorb_bytes(label, &x.to_le_bytes());
    }

    /// Squeeze a uniform 128-bit extension field element in F_{p^2}.
    pub fn squeeze_ext(&mut self, label: &[u8]) -> GoldilocksExt2 {
        let c0 = self.squeeze_field(label);
        let c1 = self.squeeze_field(label);
        GoldilocksExt2::new(c0, c1)
    }

    /// Proof-of-Work grinding: find a 64-bit nonce such that SHA3-256(transcript || nonce)
    /// has at least `grinding_bits` leading zero bits.
    pub fn grind_pow(&mut self, grinding_bits: u32) -> u64 {
        if grinding_bits == 0 {
            return 0;
        }
        let mut nonce = 0u64;
        loop {
            if self.check_pow_nonce(nonce, grinding_bits) {
                self.absorb_bytes(b"pow_nonce", &nonce.to_le_bytes());
                return nonce;
            }
            nonce += 1;
        }
    }

    /// Verify a Proof-of-Work grinding nonce and absorb it into the transcript.
    pub fn verify_pow(&mut self, nonce: u64, grinding_bits: u32) -> bool {
        if grinding_bits == 0 {
            return true;
        }
        if !self.check_pow_nonce(nonce, grinding_bits) {
            return false;
        }
        self.absorb_bytes(b"pow_nonce", &nonce.to_le_bytes());
        true
    }

    fn check_pow_nonce(&self, nonce: u64, grinding_bits: u32) -> bool {
        let mut input = self.buf.clone();
        input.extend_from_slice(b"POW:");
        input.extend_from_slice(&nonce.to_le_bytes());
        let d = sha3_256(&input);
        let top = u64::from_be_bytes(d[0..8].try_into().unwrap());
        top.leading_zeros() >= grinding_bits
    }

    /// Squeeze a uniform Goldilocks field element using rejection sampling.
    pub fn squeeze_field(&mut self, label: &[u8]) -> Goldilocks {
        loop {
            let mut input = self.buf.clone();
            input.extend_from_slice(b"SQZ-F:");
            input.extend_from_slice(label);
            input.extend_from_slice(&self.counter.to_le_bytes());
            self.counter += 1;

            let bytes = shake256(&input, 8);
            let candidate = u64::from_le_bytes(bytes.try_into().unwrap());
            if candidate < crate::field::MODULUS {
                return Goldilocks(candidate);
            }
        }
    }

    /// Squeeze `count` query indices in `[0, domain_size)`.
    pub fn squeeze_indices(&mut self, label: &[u8], count: usize, domain_size: usize) -> Vec<usize> {
        assert!(domain_size.is_power_of_two());
        let mask = (domain_size - 1) as u64;
        let mut indices = Vec::with_capacity(count);
        for _ in 0..count {
            let mut input = self.buf.clone();
            input.extend_from_slice(b"SQZ-I:");
            input.extend_from_slice(label);
            input.extend_from_slice(&self.counter.to_le_bytes());
            self.counter += 1;

            let bytes = shake256(&input, 8);
            let idx = (u64::from_le_bytes(bytes.try_into().unwrap()) & mask) as usize;
            indices.push(idx);
        }
        indices
    }
}
