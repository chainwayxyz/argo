use std::marker::PhantomData;

use ark_bls12_381::{Fr, G1Projective, G2Projective, g1, g2};
use ark_ec::{PrimeGroup, ScalarMul, scalar_mul::glv::GLVConfig, short_weierstrass::Affine};
use ark_ff::{AdditiveGroup, PrimeField, UniformRand, Zero};
use num_bigint::BigInt;
use rand_core::CryptoRngCore;

use crate::{
    garble::groth16_verifier::{KAPPA_A, KAPPA_B},
    mac::{
        Random,
        ddh::DDHMacKey,
        endo::{ENDO_SIZE, EndoMacKey, EndoScalar, PSqModR},
    },
    utils::error::GarbleError,
};

fn derive_phis_from_x(x: Fr) -> Result<[EndoScalar<g1::Config>; KAPPA_A], GarbleError> {
    let phi_components = |z: u8| match z {
        0 => (0, 0),
        1 => (1, 0),
        2 => (0, 1),
        3 => (1, 1),
        4 => (-1, -1),
        5 => (0, -1),
        6 => (-1, 0),
        _ => unreachable!(),
    };

    let phi_mapping = |z: u8| match z {
        0 => EndoScalar::NegInf(PhantomData),
        1 => EndoScalar::Zero(PhantomData),
        2 => EndoScalar::Four(PhantomData),
        3 => EndoScalar::Five(PhantomData),
        4 => EndoScalar::Two(PhantomData),
        5 => EndoScalar::One(PhantomData),
        6 => EndoScalar::Three(PhantomData),
        _ => unreachable!(),
    };

    let mut endoscalars = Vec::with_capacity(KAPPA_A);

    // `a`, `b` are signed bigints
    let (mut a, mut b) = {
        let (a, b) = g1::Config::scalar_decomposition(x);

        let mut a_signed = BigInt::from(a.1.into_bigint());
        if !a.0 {
            a_signed = -a_signed
        };

        let mut b_signed = BigInt::from(b.1.into_bigint());
        if !b.0 {
            b_signed = -b_signed
        };

        // On BLS12-381 G1, `-LAMBDA == p^2 mod r == omega_scalar`, so our
        // recoding basis `w = omega_scalar^4 = -omega_scalar` equals `LAMBDA`
        // directly: `scalar_decomposition` yields `x = a_signed + b_signed * w (mod r)`.
        debug_assert_eq!(-g1::Config::LAMBDA, g1::Config::p_sq_mod_r());
        (a_signed, b_signed)
    };

    for _ in 0..KAPPA_A {
        let z: BigInt = (&a + 2 * &b) % ENDO_SIZE;
        let z = (BigInt::from(ENDO_SIZE) + z) % ENDO_SIZE;

        let z = z.to_bytes_le().1[0];
        let (d, e) = phi_components(z);

        let phi = phi_mapping(z);
        endoscalars.push(phi);

        let a_prime: BigInt = a - d;
        let b_prime: BigInt = b - e;

        let u: BigInt = 3 * &a_prime - &b_prime;
        let v: BigInt = 2 * b_prime + a_prime;

        a = u / ENDO_SIZE;
        b = v / ENDO_SIZE;
    }

    if !a.is_zero() || !b.is_zero() {
        return Err(GarbleError::ScalarRecodingOverflow);
    }

    // This unwrap cannot fail since `endoscalars` was constructed in a for
    // loop ranging from 0..KAPPA_A.
    Ok(endoscalars.try_into().unwrap_or_else(|_| panic!()))
}

pub(crate) fn a_ec_mac_key(
    rng: &mut impl CryptoRngCore,
    x: Fr,
) -> Result<[EndoMacKey<g1::Config, Affine<g1::Config>>; KAPPA_A], GarbleError> {
    let A_phis = derive_phis_from_x(x)?;

    // Sample A_ks_scalar directly into array
    let mut A_ks_scalar = [Fr::ZERO; KAPPA_A];
    for A_k_scalar in A_ks_scalar.iter_mut() {
        *A_k_scalar = Fr::rand(rng);
    }

    let A_ks = G1Projective::generator().batch_mul(&A_ks_scalar);

    #[cfg(test)]
    {
        let A_phis_scalar = A_phis.iter().map(|A_phi| A_phi.as_scalar());
        let expected_x = {
            use crate::utils::bits::pow_n_lincomb;

            pow_n_lincomb::<_, Fr, Fr>(A_phis_scalar, EndoScalar::<g1::Config>::two_minus_omega())
        };
        assert_eq!(x, expected_x);
    }

    // Build A_mac_key
    let mut A_mac_key = Vec::with_capacity(KAPPA_A);
    for ((&phi, &k_scalar), &k) in A_phis.iter().zip(A_ks_scalar.iter()).zip(A_ks.iter()) {
        A_mac_key.push(EndoMacKey {
            phi,
            k_scalar: Some(k_scalar),
            k,
        });
    }
    // This unwrap cannot fail because `A_phis`, `A_ks_scalar`, `A_ks` are
    // all fixed-size arrays of length `KAPPA_A`.
    Ok(A_mac_key.try_into().unwrap_or_else(|_| panic!()))
}

pub(crate) fn b_mac_key(
    rng: &mut impl CryptoRngCore,
    x: Fr,
    rs: [Fr; KAPPA_B],
) -> (
    DDHMacKey<g2::Config, KAPPA_B>,
    [EndoMacKey<g2::Config, Affine<g2::Config>>; KAPPA_B],
) {
    // Compute g2_B_ks_scalar
    let mut g2_B_ks_scalar = [Fr::ZERO; KAPPA_B];
    g2_B_ks_scalar
        .iter_mut()
        .zip(rs.iter())
        .for_each(|(val, r)| *val = -*r * x);

    let B_ks = G2Projective::generator().batch_mul(&g2_B_ks_scalar);

    let B_phis: [EndoScalar<g2::Config>; KAPPA_B] =
        std::array::from_fn(|_| EndoScalar::random(rng));

    // This is a DDHMacKey
    // scalar is x, public vector is [r_i]G
    let ddh_mac_key = DDHMacKey {
        // This unwrap cannot fail since `rs` is a fixed array of
        // length `KAPPA_B`.
        T: G2Projective::generator().batch_mul(&rs).try_into().unwrap(),
        phis: B_phis,
        a: -x,
    };

    // Build B_mac_key
    let mut B_mac_key = Vec::with_capacity(KAPPA_B);
    for ((&phi, &k_scalar), &k) in B_phis.iter().zip(g2_B_ks_scalar.iter()).zip(B_ks.iter()) {
        B_mac_key.push(EndoMacKey {
            phi,
            k_scalar: Some(k_scalar),
            k,
        });
    }
    // This unwrap cannot fail because `B_phis`, `g2_B_ks_scalar`, `B_ks`
    // are all of length `KAPPA_B`.
    let b_ec_mac_key = B_mac_key.try_into().unwrap_or_else(|_| panic!());

    (ddh_mac_key, b_ec_mac_key)
}

#[test]
fn test_derive_phis_from_x() {
    use crate::utils::bits::pow_n_lincomb;
    use ark_ff::Field;
    use ark_std::rand::{SeedableRng, rngs::StdRng};

    let mut rng = StdRng::seed_from_u64(0);
    // Boundary scalars near the corners of BLS12-381's GLV decomposition box
    // `a in [-u^2/2, u^2/2], b in [-(u^2 - 1), 0]`, which reach step 92.
    let u2 = Fr::from(0xd201_0000_0001_0000u64).square();
    let half_u2 = u2 * Fr::from(2u64).inverse().unwrap();
    let glv_corners = [
        half_u2 - (u2 - Fr::from(2u64)) * g1::Config::LAMBDA,
        half_u2 - (u2 - Fr::from(1u64)) * g1::Config::LAMBDA,
        -half_u2 - (u2 - Fr::from(1u64)) * g1::Config::LAMBDA,
    ];
    let edge_scalars = [
        Fr::ZERO,
        Fr::from(1u64),
        -Fr::from(1u64),
        Fr::from(u64::MAX),
        -Fr::from(u64::MAX),
    ];

    let mut hit_max_step = false;
    for x in edge_scalars
        .into_iter()
        .chain(glv_corners)
        .chain((0..200).map(|_| Fr::rand(&mut rng)))
    {
        let phis = derive_phis_from_x(x).unwrap();
        if !matches!(phis[KAPPA_A - 1], EndoScalar::NegInf(_)) {
            hit_max_step = true;
        }
        let reconstructed = pow_n_lincomb::<_, Fr, Fr>(
            phis.iter().map(|phi| phi.as_scalar()),
            EndoScalar::<g1::Config>::two_minus_omega(),
        );
        assert_eq!(x, reconstructed);
    }
    assert!(
        hit_max_step,
        "expected a corner scalar to reach step {KAPPA_A}"
    );
}
