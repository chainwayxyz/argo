//! Since the endoscalar assumes existence of sixth roots of unity, this works
//! only for curves with j-invariant = 0.
//!
//! Here, we fix the implementation to be for Bls12_381.

use std::{marker::PhantomData, ops::Neg};

use ark_bls12_381::{Bls12_381, Fq, Fq12, Fr, g1, g2};
use ark_ec::{
    AdditiveGroup, AffineRepr, CurveGroup, PrimeGroup,
    pairing::Pairing,
    scalar_mul::glv::GLVConfig,
    short_weierstrass::{Affine, Projective},
};
use ark_ff::{BigInt, BigInteger, Field, PrimeField, UniformRand};
use ark_serialize::{CanonicalDeserialize, CanonicalSerialize};
use ark_std::rand::Rng;
use derive_more::Deref;
use rand_core::CryptoRngCore;

use crate::{
    garble::bivariate::Poly,
    mac::{IteratedMac, Mac, MacKey, Random, RandomFromPhi},
    utils::{aes_hash::LEN_PER_BASE_ELEM, bits::pow_n_lincomb, constants::P_SQ_MOD_R},
};

pub(crate) const ENDO_SIZE: usize = 7;

pub enum EndoScalar<G> {
    Zero(PhantomData<G>),
    One(PhantomData<G>),
    Two(PhantomData<G>),
    Three(PhantomData<G>),
    Four(PhantomData<G>),
    Five(PhantomData<G>),
    NegInf(PhantomData<G>),
}

impl<G> Clone for EndoScalar<G> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<G> Copy for EndoScalar<G> {}

impl<G> Default for EndoScalar<G> {
    fn default() -> Self {
        Self::Zero(PhantomData)
    }
}

impl<G: GLVConfig> Random for EndoScalar<G> {
    /// Draws a `u64`: a `usize` draw takes a `u32` on 32-bit targets, which
    /// would garble a different instance there from the same seed.
    fn random(rng: &mut impl CryptoRngCore) -> EndoScalar<G> {
        let exp = rng.gen_range(0..ENDO_SIZE as u64);
        Self::from_u8(exp as u8)
    }
}

impl<G> PartialEq for EndoScalar<G> {
    fn eq(&self, other: &Self) -> bool {
        matches!(
            (self, other),
            (Self::Zero(_), Self::Zero(_))
                | (Self::One(_), Self::One(_))
                | (Self::Two(_), Self::Two(_))
                | (Self::Three(_), Self::Three(_))
                | (Self::Four(_), Self::Four(_))
                | (Self::Five(_), Self::Five(_))
                | (Self::NegInf(_), Self::NegInf(_))
        )
    }
}

impl<G> Eq for EndoScalar<G> {}

impl From<EndoScalar<g2::Config>> for EndoScalar<g1::Config> {
    fn from(value: EndoScalar<g2::Config>) -> Self {
        match value {
            EndoScalar::Zero(_) => EndoScalar::Zero(PhantomData),
            EndoScalar::One(_) => EndoScalar::One(PhantomData),
            EndoScalar::Two(_) => EndoScalar::Two(PhantomData),
            EndoScalar::Three(_) => EndoScalar::Three(PhantomData),
            EndoScalar::Four(_) => EndoScalar::Four(PhantomData),
            EndoScalar::Five(_) => EndoScalar::Five(PhantomData),
            EndoScalar::NegInf(_) => EndoScalar::NegInf(PhantomData),
        }
    }
}

impl From<EndoScalar<g1::Config>> for EndoScalar<g2::Config> {
    fn from(value: EndoScalar<g1::Config>) -> Self {
        match value {
            EndoScalar::Zero(_) => EndoScalar::Zero(PhantomData),
            EndoScalar::One(_) => EndoScalar::One(PhantomData),
            EndoScalar::Two(_) => EndoScalar::Two(PhantomData),
            EndoScalar::Three(_) => EndoScalar::Three(PhantomData),
            EndoScalar::Four(_) => EndoScalar::Four(PhantomData),
            EndoScalar::Five(_) => EndoScalar::Five(PhantomData),
            EndoScalar::NegInf(_) => EndoScalar::NegInf(PhantomData),
        }
    }
}

pub trait PSqModR: GLVConfig {
    fn p_sq_mod_r() -> Self::ScalarField;
}

impl PSqModR for g1::Config {
    fn p_sq_mod_r() -> Self::ScalarField {
        *P_SQ_MOD_R
    }
}

impl PSqModR for g2::Config {
    fn p_sq_mod_r() -> Self::ScalarField {
        *P_SQ_MOD_R
    }
}

pub(crate) trait Endo<G, Gt> {
    fn endo(&self, value: Gt) -> Gt;
}

impl<G> Endo<Affine<G>, Affine<G>> for EndoScalar<G>
where
    G: GLVConfig + PSqModR,
{
    fn endo(&self, point: Affine<G>) -> Affine<G> {
        match self {
            Self::NegInf(_) => Affine::identity(),
            _ if point.is_zero() => point,
            _ => {
                let phi = Self::omega_base().pow([self.as_u8() as u64]);
                let (a, b) = {
                    let phi_sq = phi.square();
                    // (phi^4, phi^3)
                    (phi_sq.square(), phi_sq * phi)
                };

                Affine::new_unchecked(a * point.x, b * point.y)
            }
        }
    }
}

impl Endo<Affine<g2::Config>, Fq12> for EndoScalar<g2::Config> {
    fn endo(&self, value: Fq12) -> Fq12 {
        match self {
            EndoScalar::NegInf(_) => Fq12::ONE,
            _ => value.frobenius_map(2 * self.as_u8() as usize),
        }
    }
}

impl<G: GLVConfig> EndoScalar<G>
where
    G: PSqModR,
{
    #[inline]
    pub(crate) fn two_minus_omega() -> G::ScalarField {
        let two = G::ScalarField::ONE + G::ScalarField::ONE;
        let neg_omega = EndoScalar::One(PhantomData::<G>).as_scalar();
        two + neg_omega
    }

    #[inline]
    fn omega_scalar() -> G::ScalarField {
        // We need multiplication by this scalar to equal Frobenius squared
        // The same LAMBDA does not correspond to the same ENDO_COEFFS in G1
        // and G2
        // So, if you fix ENDO_COEFFS you get different LAMBDA (as BN254 does)
        // This reverses that and has the effect of fixing the endomorphism to
        // be multiplication by p^2.
        if -G::LAMBDA == G::p_sq_mod_r() {
            -G::LAMBDA
        } else {
            -(G::LAMBDA.square())
        }
    }

    #[inline]
    pub(crate) fn omega_base() -> G::BaseField {
        if -G::LAMBDA == G::p_sq_mod_r() {
            -G::ENDO_COEFFS[0]
        } else {
            -(G::ENDO_COEFFS[0].square())
        }
    }

    pub(crate) fn as_scalar(&self) -> G::ScalarField {
        match self {
            // When self = NEGINF, return ZERO
            EndoScalar::NegInf(_) => G::ScalarField::ZERO,
            _ => {
                let exp = self.as_u8() as u64;
                Self::omega_scalar().pow([exp])
            }
        }
    }

    /// Takes a quadratic polynomial from the function field of an elliptic
    /// curve:
    ///                        f : E/F -> F, f(X, Y)
    /// in coefficient form in the following monomial order
    ///                        [1, X, Y, X^2, XY, Y^2]
    /// and composes an endomorphism with it
    pub(crate) fn endo_biquadratic_poly(&self, poly: Poly<G::BaseField>) -> Poly<G::BaseField> {
        match self {
            Self::NegInf(_) => {
                let mut coeffs: [Option<G::BaseField>; 6] = poly.to_biquadratic_coeffs();
                coeffs.iter_mut().for_each(|coeff| {
                    if coeff.is_some() {
                        *coeff = Some(G::BaseField::ZERO);
                    }
                });

                coeffs[0] = Some(poly.leading_coeff());
                Poly::biquadratic(coeffs)
            }
            _ => {
                let (a, b) = {
                    let phi = Self::omega_base().pow([self.as_u8() as u64]);

                    let phi_sq = phi.square();
                    (phi_sq.square(), phi_sq * phi)
                };

                // [1, a, b, a^2, a b, b^2]
                let mut coeffs = [None; 6];
                let scalars = [G::BaseField::ONE, a, b, a.square(), a * b, b.square()];
                coeffs
                    .iter_mut()
                    .zip(scalars.iter())
                    .zip(poly.iter())
                    .for_each(|((coeff, scalar), poly)| *coeff = Some(*scalar * poly.1));

                Poly::biquadratic(coeffs)
            }
        }
    }
}

impl<G: GLVConfig> EndoScalar<G> {
    pub(crate) const ALL: [Self; ENDO_SIZE] = [
        EndoScalar::Zero(PhantomData),
        EndoScalar::One(PhantomData),
        EndoScalar::Two(PhantomData),
        EndoScalar::Three(PhantomData),
        EndoScalar::Four(PhantomData),
        EndoScalar::Five(PhantomData),
        EndoScalar::NegInf(PhantomData),
    ];

    /// Multiplicative inverse in the 6th-root-of-unity subgroup (`None` for
    /// `NegInf`, which maps every point to the identity).
    pub(crate) fn inverse(&self) -> Option<Self> {
        match self {
            Self::Zero(_) => Some(Self::Zero(PhantomData)),
            Self::One(_) => Some(Self::Five(PhantomData)),
            Self::Two(_) => Some(Self::Four(PhantomData)),
            Self::Three(_) => Some(Self::Three(PhantomData)),
            Self::Four(_) => Some(Self::Two(PhantomData)),
            Self::Five(_) => Some(Self::One(PhantomData)),
            Self::NegInf(_) => None,
        }
    }

    fn from_u8(value: u8) -> Self {
        match value {
            0 => Self::Zero(PhantomData),
            1 => Self::One(PhantomData),
            2 => Self::Two(PhantomData),
            3 => Self::Three(PhantomData),
            4 => Self::Four(PhantomData),
            5 => Self::Five(PhantomData),
            6 => Self::NegInf(PhantomData),
            _ => panic!(),
        }
    }

    fn as_u8(&self) -> u8 {
        match self {
            EndoScalar::Zero(_) => 0,
            EndoScalar::One(_) => 1,
            EndoScalar::Two(_) => 2,
            EndoScalar::Three(_) => 3,
            EndoScalar::Four(_) => 4,
            EndoScalar::Five(_) => 5,
            EndoScalar::NegInf(_) => 6,
        }
    }

    pub(crate) fn pack<I>(endoscalars: I) -> Fq
    where
        I: IntoIterator<Item = Self>,
        I::IntoIter: DoubleEndedIterator,
    {
        pow_n_lincomb::<_, Fq, Fq>(
            endoscalars.into_iter().map(|phi| Fq::from(phi.as_u8())),
            Fq::from(BigInt::from(ENDO_SIZE as u8)),
        )
    }

    pub(crate) fn hash_packed<I>(endoscalars: I) -> Fq
    where
        I: IntoIterator<Item = Self>,
        I::IntoIter: DoubleEndedIterator,
    {
        let packed = Self::pack(endoscalars);
        hash_to_fq(&packed.into_bigint().to_bytes_le())
    }
}

/// expand_message_xmd with blake3 and an empty DST, reduced into `Fq`. This is
/// ark-ff's `DefaultFieldHasher<blake3::Hasher>`, whose zero pad is
/// `LEN_PER_BASE_ELEM` bytes rather than the hash block size.
fn hash_to_fq(msg: &[u8]) -> Fq {
    // The empty DST, then its length.
    const DST: [u8; 1] = [0];
    let b0 = blake3::Hasher::new()
        .update(&[0; LEN_PER_BASE_ELEM])
        .update(msg)
        .update(&(LEN_PER_BASE_ELEM as u16).to_be_bytes())
        .update(&[0])
        .update(&DST)
        .finalize();
    let b1 = blake3::Hasher::new()
        .update(b0.as_bytes())
        .update(&[1])
        .update(&DST)
        .finalize();
    let b0_xor_b1: [u8; 32] = std::array::from_fn(|i| b0.as_bytes()[i] ^ b1.as_bytes()[i]);
    let b2 = blake3::Hasher::new()
        .update(&b0_xor_b1)
        .update(&[2])
        .update(&DST)
        .finalize();

    let mut uniform_bytes = [0; 64];
    uniform_bytes[..32].copy_from_slice(b1.as_bytes());
    uniform_bytes[32..].copy_from_slice(b2.as_bytes());
    Fq::from_be_bytes_mod_order(&uniform_bytes[..LEN_PER_BASE_ELEM])
}

#[derive(Clone, Copy, PartialEq, CanonicalSerialize, CanonicalDeserialize, Deref)]
pub struct EndoMac<G, Gt>
where
    G: GLVConfig,
    Gt: Sync + CanonicalSerialize + CanonicalDeserialize + Neg,
{
    #[deref]
    mac: Gt,
    _marker: PhantomData<G>,
}

impl<G, Gt> Neg for EndoMac<G, Gt>
where
    G: GLVConfig,
    Gt: Sync + CanonicalSerialize + CanonicalDeserialize + Neg<Output = Gt>,
{
    type Output = Self;

    fn neg(self) -> Self::Output {
        Self {
            mac: -self.mac,
            _marker: PhantomData,
        }
    }
}

impl<G, Gt> From<Gt> for EndoMac<G, Gt>
where
    G: GLVConfig,
    Gt: Sync + CanonicalSerialize + CanonicalDeserialize + Neg,
{
    fn from(mac: Gt) -> Self {
        Self {
            mac,
            _marker: PhantomData,
        }
    }
}

pub(crate) type IteratedEndoMac<G, Gt, const N: usize> = IteratedMac<Gt, EndoMac<G, Gt>, N>;

#[derive(Clone, Copy)]
pub struct EndoMacKey<G: GLVConfig, Gt> {
    pub(crate) phi: EndoScalar<G>,
    pub(crate) k_scalar: Option<G::ScalarField>,
    pub(crate) k: Gt,
}

pub(crate) type EndoMacG1 = EndoMac<g1::Config, Affine<g1::Config>>;
pub(crate) type EndoMacKeyG1 = EndoMacKey<g1::Config, Affine<g1::Config>>;
pub(crate) type IteratedEndoMacG1<const N: usize> =
    IteratedEndoMac<g1::Config, Affine<g1::Config>, N>;

pub(crate) type EndoMacG2 = EndoMac<g2::Config, Affine<g2::Config>>;
pub(crate) type EndoMacKeyG2 = EndoMacKey<g2::Config, Affine<g2::Config>>;
pub(crate) type IteratedEndoMacG2<const N: usize> =
    IteratedEndoMac<g2::Config, Affine<g2::Config>, N>;

pub(crate) type EndoMacFq12 = EndoMac<g2::Config, Fq12>;
pub(crate) type EndoMacKeyFq12 = EndoMacKey<g2::Config, Fq12>;
pub(crate) type IteratedEndoMacFq12<const N: usize> = IteratedEndoMac<g2::Config, Fq12, N>;

impl<G> Mac<Affine<G>> for EndoMac<G, Affine<G>>
where
    G: GLVConfig + Clone,
    EndoMacKey<G, Affine<G>>: RandomFromPhi<Affine<G>, Self>,
{
    type Key = EndoMacKey<G, Affine<G>>;

    #[cfg(test)]
    fn random_input(rng: &mut impl CryptoRngCore) -> Affine<G> {
        use ark_std::rand::{distributions::Standard, prelude::Distribution as _};

        Standard.sample(rng)
    }
}

impl RandomFromPhi<Affine<g1::Config>, EndoMacG1> for EndoMacKeyG1 {
    type Phi = EndoScalar<g1::Config>;

    fn random_from_phi(rng: &mut impl CryptoRngCore, phi: &EndoScalar<g1::Config>) -> Self {
        let k_scalar = Fr::rand(rng);
        let k = (Projective::<g1::Config>::generator() * k_scalar).into_affine();

        Self {
            phi: *phi,
            k_scalar: Some(k_scalar),
            k,
        }
    }
}

impl RandomFromPhi<Affine<g2::Config>, EndoMacG2> for EndoMacKeyG2 {
    type Phi = EndoScalar<g2::Config>;

    fn random_from_phi(rng: &mut impl CryptoRngCore, phi: &EndoScalar<g2::Config>) -> Self {
        let k_scalar = Fr::rand(rng);
        let k = (Projective::<g2::Config>::generator() * k_scalar).into_affine();

        Self {
            phi: *phi,
            k_scalar: Some(k_scalar),
            k,
        }
    }
}

impl RandomFromPhi<Fq12, EndoMacFq12> for EndoMacKeyFq12 {
    type Phi = EndoScalar<g2::Config>;

    fn random_from_phi(rng: &mut impl CryptoRngCore, phi: &EndoScalar<g2::Config>) -> Self {
        Self {
            phi: *phi,
            k_scalar: None,
            k: Bls12_381::pairing(
                Affine::<g1::Config>::rand(rng),
                Affine::<g2::Config>::rand(rng),
            )
            .0,
        }
    }
}

impl<G> MacKey<Affine<G>, EndoMac<G, Affine<G>>> for EndoMacKey<G, Affine<G>>
where
    G: GLVConfig + Clone,
    G: PSqModR,
    Self: RandomFromPhi<Affine<G>, EndoMac<G, Affine<G>>, Phi = EndoScalar<G>>,
{
    fn encode(&self, value: &Affine<G>) -> EndoMac<G, Affine<G>> {
        let phi_mul_value = self.phi.endo(*value);
        EndoMac {
            mac: (phi_mul_value + self.k).into_affine(),
            _marker: PhantomData,
        }
    }

    #[cfg(test)]
    fn decode(&self, _mac: &EndoMac<G, Affine<G>>) -> Affine<G> {
        unimplemented!()
    }

    fn random_key(rng: &mut impl CryptoRngCore) -> Self {
        let phi = EndoScalar::random(rng);
        Self::random_from_phi(rng, &phi)
    }
}

impl Mac<Fq12> for EndoMacFq12
where
    EndoMacKeyFq12: RandomFromPhi<Fq12, Self>,
{
    type Key = EndoMacKeyFq12;

    #[cfg(test)]
    fn random_input(rng: &mut impl CryptoRngCore) -> Fq12 {
        use ark_std::rand::{distributions::Standard, prelude::Distribution as _};

        Standard.sample(rng)
    }
}

impl MacKey<Fq12, EndoMacFq12> for EndoMacKeyFq12
where
    Self: RandomFromPhi<Fq12, EndoMacFq12, Phi = EndoScalar<g2::Config>>,
{
    fn encode(&self, value: &Fq12) -> EndoMacFq12 {
        let phi_mul_value = self.phi.endo(*value);
        EndoMac {
            mac: phi_mul_value * self.k,
            _marker: PhantomData,
        }
    }

    #[cfg(test)]
    fn decode(&self, _mac: &EndoMacFq12) -> Fq12 {
        unimplemented!()
    }

    fn random_key(rng: &mut impl CryptoRngCore) -> Self {
        let phi = EndoScalar::random(rng);
        Self::random_from_phi(rng, &phi)
    }
}

#[test]
fn test_endo() {
    use ark_ec::CurveConfig;
    use ark_ff::{BigInteger, PrimeField};

    let p = <<g1::Config as CurveConfig>::BaseField as PrimeField>::MODULUS;
    let p_mod_r = Fr::from_le_bytes_mod_order(&p.to_bytes_le());
    let p_sq = p_mod_r.square();

    assert_eq!(-g1::Config::LAMBDA, p_sq);
    assert_eq!(-(g2::Config::LAMBDA.square()), p_sq);
    assert_eq!(EndoScalar::<g1::Config>::omega_scalar(), p_sq);
    assert_eq!(EndoScalar::<g2::Config>::omega_scalar(), p_sq);
}

#[test]
fn test_gt_mac_commute() {
    use ark_bls12_381::g1::Config as G;
    use ark_bls12_381::{Bls12_381, G1Affine, G2Affine};
    use ark_ec::{AffineRepr, pairing::Pairing};
    use ark_std::rand::{SeedableRng, rngs::StdRng};

    const SEED: u64 = 0;

    let mut rng = StdRng::seed_from_u64(SEED);

    let point = G1Affine::rand(&mut rng);
    let g1_mac_key = EndoMacKey::<G, Affine<G>>::random_key(&mut rng);
    let g1_mac = g1_mac_key.encode(&point);

    let gt_point = Bls12_381::pairing(point, G2Affine::generator()).0;
    let gt_mac_key = EndoMacKeyFq12 {
        phi: g1_mac_key.phi.into(),
        k_scalar: None,
        k: Bls12_381::pairing(g1_mac_key.k, G2Affine::generator()).0,
    };
    let gt_mac = gt_mac_key.encode(&gt_point);

    assert_eq!(
        *gt_mac,
        Bls12_381::pairing(*g1_mac, G2Affine::generator()).0
    )
}

/// Each draw takes whole `u64`s from the RNG on every target, so a seed
/// garbles the same instance on 32-bit and 64-bit platforms.
#[test]
fn endoscalar_draws_take_u64s() {
    use rand_chacha::{ChaCha20Rng, rand_core::SeedableRng};

    let mut rng = ChaCha20Rng::from_seed([0; 32]);
    for draw in 0..100 {
        EndoScalar::<g1::Config>::random(&mut rng);
        assert!(rng.get_word_pos() % 2 == 0, "draw {draw}");
    }
}
