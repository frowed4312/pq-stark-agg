# `pq-stark-agg` (v0.2) — Pure-Rust 128-Bit DEEP-STARK / $\mathbb{F}_{p^2}$-FRI Prover & WOTS+ Aggregation

[![CI](https://github.com/frowed4312/pq-stark-agg/actions/workflows/ci.yml/badge.svg)](https://github.com/frowed4312/pq-stark-agg/actions/workflows/ci.yml)
![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)

A zero-dependency, from-scratch Pure-Rust implementation of a **128-bit post-quantum DEEP-STARK/FRI prover** over the **Goldilocks field** ($\mathbb{F}_p, p = 2^{64} - 2^{32} + 1$) and its **quadratic extension $\mathbb{F}_{p^2} = \mathbb{F}_p[u]/(u^2 - 7)$**, aggregating genuine **Winternitz One-Time Signatures (WOTS+)** with fixed public keys and checksum chains.

## Key Upgrades in v0.2
- **Genuine WOTS+ (`src/wots.rs`):** Fixed public key generated once at `keygen()`, base-16 ($W = 16$) message encoding bound to `pk_root` + **3 Winternitz checksum chains** preventing forward-chain forgery.
- **128-Bit Quadratic Extension Field (`src/ext_field.rs`):** Lifts all Fiat-Shamir composition weights, DEEP out-of-domain point $z \in \mathbb{F}_{p^2} \setminus (H \cup D)$, and FRI folding challenges into $\mathbb{F}_{p^2}$.
- **DEEP-ALI Out-of-Domain Sampling + PoW Grinding (`src/stark.rs`, `src/fri.rs`):** Verifies the exact AIR constraint identity at out-of-domain point $z \in \mathbb{F}_{p^2}$, forms DEEP quotient $D(X)$, and enforces 16-bit SHA3-256 PoW grinding + 56 FRI queries ($\rho = 1/4$) for **128-bit conjectured security**.

## Verified Benchmarks (`cargo run --release --bin bench_stark`)

| Operation / Batch Size | Trace Length $T$ | Prove Time | Verify Time | Proof Size | Soundness |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **NTT $2^{16}$ (65,536 elems)** | — | 2.61 ms (fwd) | 2.74 ms (inv) | — | — |
| **1 WOTS+ Signature (19 chains)** | 512 | 677.45 ms* | 3.20 ms | 229.76 KB | 128 bits |
| **2 WOTS+ Signatures (38 chains)** | 1024 | 276.16 ms* | 3.56 ms | 259.54 KB | 128 bits |
| **4 WOTS+ Signatures (76 chains)** | 2048 | 1230.96 ms* | 5.36 ms | 291.07 KB | 128 bits |

*\*Includes 16-bit SHA3-256 Proof-of-Work grinding variance ($2^{16}$ expected hashes).*

## Security Tests (`cargo test --release` — 8/8 Passed)
- NIST FIPS 202 SHA3-256 KAT, $\mathbb{F}_{p^2}$ field & NTT roundtrip invariants
- Real WOTS+ fixed-PK verification & cross-message / cross-PK forgery rejection
- **Negative STARK tests:** Corrupted interior trace cell, tampered DEEP OOD evaluation $t(z)$, and invalid PoW grinding nonce — all rejected.
