//! Benchmark runner for v0.2 DEEP-STARK over F_{p^2} (128-bit Security) + Real WOTS+ Aggregation.

use pq_stark_agg::field::Goldilocks;
use pq_stark_agg::ntt::{intt, ntt};
use pq_stark_agg::stark::{build_wots_aggregation_trace, stark_prove, stark_verify};
use pq_stark_agg::wots::WotsKeyPair;
use std::time::Instant;

fn main() {
    println!("=== Pure-Rust 128-Bit DEEP-STARK / F_p2-FRI + Real WOTS+ Benchmark ===\n");

    for log_n in [12u32, 14, 16] {
        let n = 1usize << log_n;
        let mut data: Vec<Goldilocks> = (0..n).map(|i| Goldilocks::new(i as u64 + 1)).collect();
        let t0 = Instant::now();
        ntt(&mut data);
        let fwd_ms = t0.elapsed().as_secs_f64() * 1000.0;
        let t1 = Instant::now();
        intt(&mut data);
        let inv_ms = t1.elapsed().as_secs_f64() * 1000.0;
        println!("NTT 2^{log_n} ({n:>6} elems): forward = {fwd_ms:7.2} ms | inverse = {inv_ms:7.2} ms");
    }

    // 56 queries * 2 bits/query + 16-bit PoW grinding = 128-bit conjectured security over F_{p^2}!
    let num_queries = 56;
    let grinding_bits = 16;

    println!("\n--- Real WOTS+ (Fixed PK + Checksum) Aggregation (F_p2, 56 queries + 16-bit PoW = 128-bit) ---");
    println!(
        "{:<10} | {:<8} | {:<12} | {:<12} | {:<12} | {:<10}",
        "WOTS+ (K)", "Trace T", "Prove (ms)", "Verify (ms)", "Proof (KB)", "Soundness"
    );
    println!("{}", "-".repeat(78));

    for k in [1usize, 2, 4] {
        let mut pks = Vec::with_capacity(k);
        let mut sigs = Vec::with_capacity(k);
        for i in 0..k {
            let mut seed = [0u8; 32];
            seed[0..8].copy_from_slice(&(i as u64 + 700).to_le_bytes());
            let kp = WotsKeyPair::keygen(&seed);
            let sig = kp.sign(format!("lean-eth-slot-{i}").as_bytes());
            pks.push(kp.public_key);
            sigs.push(sig);
        }

        let (trace, stmt) = build_wots_aggregation_trace(pks, sigs).unwrap();
        let t_prove = Instant::now();
        let proof = stark_prove(&trace, &stmt, num_queries, grinding_bits);
        let prove_ms = t_prove.elapsed().as_secs_f64() * 1000.0;

        let t_ver = Instant::now();
        stark_verify(&proof, &stmt, grinding_bits).expect("honest 128-bit DEEP-STARK must verify");
        let verify_ms = t_ver.elapsed().as_secs_f64() * 1000.0;

        let proof_kb = proof.size_bytes() as f64 / 1024.0;
        let bits = proof.estimated_soundness_bits(trace.len());
        println!(
            "{:<10} | {:<8} | {:<12.2} | {:<12.2} | {:<12.2} | {:.0} bits",
            k,
            trace.len(),
            prove_ms,
            verify_ms,
            proof_kb,
            bits
        );
    }
}
