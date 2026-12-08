use std::sync::LazyLock;

use ark_bls12_381::{Bls12_381, Fq, Fq12, Fr, G1Projective, G2Projective};
use ark_ec::{PrimeGroup, pairing::Pairing};
use ark_ff::{BigInteger, Field, PrimeField};

/// Powers of 2 of e(G, H)
pub static TARGET_GENERATOR_POW_2: LazyLock<Vec<Fq12>> = LazyLock::new(|| {
    let target_generator = Bls12_381::multi_pairing(
        vec![<G1Projective as PrimeGroup>::generator()],
        vec![G2Projective::generator()],
    )
    .0;

    let mut powers = Vec::with_capacity(Fr::MODULUS_BIT_SIZE as usize);
    let mut p = target_generator;
    powers.push(p);
    for _ in 1..Fr::MODULUS_BIT_SIZE {
        p.square_in_place();
        powers.push(p);
    }
    powers
});

/// `Fq::MODULUS^2 mod r` (shared by `G1` and `G2`, which have the same base
/// prime field `Fq` and scalar field `Fr`).
pub static P_SQ_MOD_R: LazyLock<Fr> = LazyLock::new(|| {
    let p_mod_r = Fr::from_le_bytes_mod_order(&Fq::MODULUS.to_bytes_le());
    p_mod_r.square()
});
