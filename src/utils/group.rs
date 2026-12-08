use std::sync::LazyLock;

use ark_bls12_381::{Bls12_381, Fq, Fq12, Fr};
use ark_ec::pairing::Pairing;
use ark_ff::{BigInt, PrimeField};

use crate::utils::{aes_hash::LEN_PER_BASE_ELEM, error::EvalError};

/// `Bls12_381::multi_pairing` without its panic on a zero Miller loop output,
/// which points decoded from a malformed table can cause.
pub(crate) fn checked_multi_pairing(
    a: impl IntoIterator<Item = impl Into<<Bls12_381 as Pairing>::G1Prepared>>,
    b: impl IntoIterator<Item = impl Into<<Bls12_381 as Pairing>::G2Prepared>>,
) -> Result<Fq12, EvalError> {
    Bls12_381::final_exponentiation(Bls12_381::multi_miller_loop(a, b))
        .map(|output| output.0)
        .ok_or(EvalError::DegeneratePairing)
}

/// A 17-byte offset in Bls12_381::Fq, i.e. Fq(2^{8 * 17}).
/// Used in optimised from_le_bytes_mod_order for hash_to_field (64 = 17 + 47).
/// This unwrap cannot fail as the value is smaller than the field modulus.
pub static FQ_LO_BYTES_OFFSET: LazyLock<Fq> =
    LazyLock::new(|| Fq::from_bigint(BigInt::one() << (8 * 17)).unwrap());

/// A 22-byte offset in Bls12_381::Fr, i.e. Fr(2^{8 * 22}).
/// Used in optimised from_le_bytes_mod_order for hash_to_field (64 = 22 + 22 + 20).
/// This unwrap cannot fail as the value is smaller than the field modulus.
pub static FR_CHUNK_OFFSET: LazyLock<Fr> =
    LazyLock::new(|| Fr::from_bigint(BigInt::one() << (8 * 22)).unwrap());

fn to_u64_array<const N: usize>(bytes: &[u8]) -> [u64; N] {
    let mut result = [0u64; N];

    for (i, word) in result.iter_mut().enumerate() {
        let offset = i * 8;
        if offset + 8 <= bytes.len() {
            // Fast path: read full u64
            // This unwrap cannot fail since it is hard-coded to 8 bytes
            *word = u64::from_le_bytes(bytes[offset..offset + 8].try_into().unwrap());
        } else if offset < bytes.len() {
            // Slow path: partial bytes
            let remaining = bytes.len() - offset;
            let mut u64_bytes = [0u8; 8];
            u64_bytes[..remaining].copy_from_slice(&bytes[offset..]);
            *word = u64::from_le_bytes(u64_bytes);
        }
    }

    result
}

/// Maps the little-endian integer w of the bytes to w · R⁻¹, where R is the
/// field's Montgomery constant, and not to w mod p as
/// `PrimeField::from_le_bytes_mod_order` does: the bytes go straight into the
/// Montgomery representation, which saves a multiplication. `hash_to_field`
/// only needs the output to be close to uniform, and a fixed nonzero factor
/// keeps it so. The input length is fixed because the conversion splits at
/// the byte offsets above.
pub trait FromLeBytesModOrder {
    fn from_le_bytes_mod_order(bytes: &[u8; LEN_PER_BASE_ELEM]) -> Self;
}

impl FromLeBytesModOrder for Fq {
    /// w · R⁻¹ in Bls12_381::Fq for the bytes' integer w.
    #[inline]
    fn from_le_bytes_mod_order(bytes: &[u8; LEN_PER_BASE_ELEM]) -> Fq {
        let num_modulus_bytes = Fq::MODULUS_BIT_SIZE.div_ceil(8) as usize;
        let num_bytes_to_directly_convert = ark_std::cmp::min(num_modulus_bytes - 1, bytes.len());

        // Copy the leading little-endian bytes directly into a field element.
        // The number of bytes directly converted must be less than the
        // number of bytes needed to represent the modulus, as we must begin
        // modular reduction once the data is of the same number of bytes as the
        // modulus.

        let (lo, hi) = bytes.split_at(bytes.len() - num_bytes_to_directly_convert);

        let lo: Fq = Fq::new_unchecked(BigInt::new(to_u64_array::<6>(lo)));
        let mut hi = Fq::new_unchecked(BigInt::new(to_u64_array::<6>(hi)));

        hi *= *FQ_LO_BYTES_OFFSET;
        hi += lo;

        // `new_unchecked(R2)` has value R, so this checks hi · R = w mod p.
        #[cfg(test)]
        assert_eq!(
            hi * Fq::new_unchecked(Fq::R2),
            <Fq as PrimeField>::from_le_bytes_mod_order(bytes)
        );

        hi
    }
}

impl FromLeBytesModOrder for Fr {
    /// w · R⁻¹ in Bls12_381::Fr for the bytes' integer w.
    #[inline]
    fn from_le_bytes_mod_order(bytes: &[u8; LEN_PER_BASE_ELEM]) -> Fr {
        // Split 64 bytes into three chunks strictly shorter than Fr's 32-byte modulus:
        // lo = bytes[0..22], mid = bytes[22..44], hi = bytes[44..64].
        let (lo, rest) = bytes.split_at(22);
        let (mid, hi) = rest.split_at(22);

        let lo = Fr::new_unchecked(BigInt::new(to_u64_array::<4>(lo)));
        let mid = Fr::new_unchecked(BigInt::new(to_u64_array::<4>(mid)));
        let mut acc = Fr::new_unchecked(BigInt::new(to_u64_array::<4>(hi)));

        acc *= *FR_CHUNK_OFFSET;
        acc += mid;
        acc *= *FR_CHUNK_OFFSET;
        acc += lo;

        // `new_unchecked(R2)` has value R, so this checks acc · R = w mod r.
        #[cfg(test)]
        assert_eq!(
            acc * Fr::new_unchecked(Fr::R2),
            <Fr as PrimeField>::from_le_bytes_mod_order(bytes)
        );

        acc
    }
}

#[cfg(test)]
pub(crate) fn get_curve_point_not_in_g2(
    rng: &mut impl rand_core::CryptoRngCore,
) -> ark_ec::short_weierstrass::Affine<ark_bls12_381::g2::Config> {
    use ark_bls12_381::Fq2;
    use ark_ec::{AffineRepr, short_weierstrass::Affine};
    use ark_ff::UniformRand;
    use ark_std::Zero;

    loop {
        let x = Fq2::rand(rng);
        if let Some(point) = Affine::get_point_from_x_unchecked(x, false)
            && !point.mul_bigint(Fr::MODULUS).is_zero()
        {
            return point;
        }
    }
}
