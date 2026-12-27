//! Positive & Negative Security Test Suite for v0.2 DEEP-STARK over F_{p^2} + Real WOTS+.

use pq_stark_agg::ext_field::GoldilocksExt2;
use pq_stark_agg::field::{Goldilocks, MODULUS};
use pq_stark_agg::hash::sha3_256;
use pq_stark_agg::ntt::{intt, ntt};
use pq_stark_agg::stark::{build_wots_aggregation_trace, stark_prove, stark_verify};
use pq_stark_agg::wots::{verify_wots_single, WotsKeyPair};

#[test]
fn test_fips202_sha3_256_kat() {
    let digest = sha3_256(b"");
    let expected: [u8; 32] = [
        0xa7, 0xff, 0xc6, 0xf8, 0xbf, 0x1e, 0xd7, 0x66,
        0x51, 0xc1, 0x47, 0x56, 0xa0, 0x61, 0xd6, 0x62,
        0xf5, 0x80, 0xff, 0x4d, 0xe4, 0x3b, 0x49, 0xfa,
        0x82, 0xd8, 0x0a, 0x4b, 0x80, 0xf8, 0x43, 0x4a,
    ];
    assert_eq!(digest, expected);
}

#[test]
fn test_ext2_field_invariants() {
    let a = GoldilocksExt2::new(Goldilocks::new(123456789), Goldilocks::new(987654321));
    let b = GoldilocksExt2::new(Goldilocks::new(MODULUS - 5), Goldilocks::new(42));
    assert_eq!(a * a.inv().unwrap(), GoldilocksExt2::ONE);
    assert_eq!((a + b) - b, a);
    assert_eq!((a * b) / b, a);
}

#[test]
fn test_ntt_intt_roundtrip() {
    let original: Vec<Goldilocks> = (0..256).map(|i| Goldilocks::new(i * 37 + 13)).collect();
    let mut buf = original.clone();
    ntt(&mut buf);
    intt(&mut buf);
    assert_eq!(buf, original);
}

#[test]
fn test_real_wots_fixed_pk_and_forgery_rejection() {
    let kp = WotsKeyPair::keygen(&[7u8; 32]);
    let sig = kp.sign(b"authentic-message");
    // Must verify against the FIXED public key generated at keygen().
    assert!(verify_wots_single(&kp.public_key, &sig));

    // Negative: replaying the same signature on a different message must fail (checksum protection!).
    let mut forged = sig.clone();
    forged.message = b"forged-message".to_vec();
    assert!(!verify_wots_single(&kp.public_key, &forged));

    // Negative: verifying against a different fixed PK must fail.
    let kp2 = WotsKeyPair::keygen(&[8u8; 32]);
    assert!(!verify_wots_single(&kp2.public_key, &sig));
}

#[test]
fn test_deep_stark_128bit_honest_wots_batch_verifies() {
    let mut pks = Vec::new();
    let mut sigs = Vec::new();
    for i in 0..2 {
        let kp = WotsKeyPair::keygen(&[i as u8 + 1; 32]);
        let sig = kp.sign(format!("validator-attestation-{i}").as_bytes());
        pks.push(kp.public_key);
        sigs.push(sig);
    }

    let (trace, stmt) = build_wots_aggregation_trace(pks, sigs).unwrap();
    let proof = stark_prove(&trace, &stmt, 56, 12);
    assert!(stark_verify(&proof, &stmt, 12).is_ok());
    assert!(proof.estimated_soundness_bits(trace.len()) >= 124.0);
}

#[test]
fn test_negative_forged_trace_cell_rejected_by_deep_stark() {
    let kp = WotsKeyPair::keygen(&[30u8; 32]);
    let sig = kp.sign(b"trace-forge-test");
    let (mut trace, stmt) = build_wots_aggregation_trace(vec![kp.public_key], vec![sig]).unwrap();

    // Corrupt an interior active chain cell.
    trace[15] += Goldilocks::new(1337);
    let proof = stark_prove(&trace, &stmt, 32, 8);
    assert!(
        stark_verify(&proof, &stmt, 8).is_err(),
        "DEEP-STARK verifier must reject corrupted execution trace"
    );
}

#[test]
fn test_negative_tampered_ood_evaluation_rejected() {
    let kp = WotsKeyPair::keygen(&[40u8; 32]);
    let sig = kp.sign(b"ood-tamper");
    let (trace, stmt) = build_wots_aggregation_trace(vec![kp.public_key], vec![sig]).unwrap();
    let mut proof = stark_prove(&trace, &stmt, 24, 8);
    proof.ood_t_z += GoldilocksExt2::ONE;
    assert!(stark_verify(&proof, &stmt, 8).is_err());
}

#[test]
fn test_negative_invalid_pow_grinding_rejected() {
    let kp = WotsKeyPair::keygen(&[50u8; 32]);
    let sig = kp.sign(b"pow-tamper");
    let (trace, stmt) = build_wots_aggregation_trace(vec![kp.public_key], vec![sig]).unwrap();
    let mut proof = stark_prove(&trace, &stmt, 24, 12);
    proof.fri_proof.pow_nonce ^= 1;
    assert!(stark_verify(&proof, &stmt, 12).is_err());
}
