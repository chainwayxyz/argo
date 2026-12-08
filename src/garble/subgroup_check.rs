//! Subgroup checks for BLS12-381 `G1` (`A`, `C`) and `G2` (`B`) points.
//!
//! On BLS12-381:
//! - `E(Fq)` has order `r * h_1` where `h_1 = 3 * m^2` and `m = (1 - u) / 3`
//!   satisfies `gcd(m, 6) = 1`, so `E(Fq)[h_1] ~= Z/3 x (Z/m x Z/m)`.
//!   - [`ThreeTorsionTable`] catches any affine curve point with a non-trivial
//!     3-torsion component via the 3-Tate pairing with `(0, 2)`:
//!     `P in 3 E(Fq) <=> (P.y - 2)^((q - 1) / 3) == 1`.
//!   - [`reveal_g1_m_torsion`] catches any remaining `m`-torsion component after
//!     `field_mac_to_ec_mac` conversion via `3r * M_i = phi_i(3r * P)`.
//! - `E'(Fq2)` has order `r * h_2` where `gcd(h_2, 6) = 1`.
//!   - [`reveal_g2_cofactor`] catches any off-`G2` point after conversion via
//!     `r * M_i = phi_i(r * P)`.

use ark_bls12_381::{Fq, Fr, G1Affine, G2Affine};
use ark_ec::{AffineRepr, CurveGroup, scalar_mul::glv::GLVConfig, short_weierstrass::Affine};
use ark_ff::{AdditiveGroup, Field, PrimeField, UniformRand, Zero};
use ark_serialize::{CanonicalDeserialize, CanonicalSerialize};
use rand_core::CryptoRngCore;

use crate::{
    garble::{Circuit, Nonce, digit_adaptor, groth16_verifier::KAPPA_B},
    mac::endo::{
        ENDO_SIZE, Endo, EndoMac, EndoScalar, IteratedEndoMacG1, IteratedEndoMacG2, PSqModR,
    },
    utils::{
        aes_hash::LEN_PER_BASE_ELEM,
        error::{EvalError, GarbleError},
        serde::{BoundedVec, Len},
    },
};

/// Number of independent 3-torsion test replicas (128-bit security).
const THREE_TORSION_REPLICAS: usize = 128;
const THREE_TORSION_BYTES: usize = THREE_TORSION_REPLICAS / 8;

/// `(Fq::MODULUS - 1) / 3` for BLS12-381, in little-endian 64-bit limbs.
const Q_MINUS_1_DIV_3: [u64; 6] = [
    0x9354_ffff_ffff_e38e,
    0x0a39_5554_e5c6_aaaa,
    0xcd10_4635_a790_520c,
    0xcc27_c3d6_fbd7_063f,
    0x1909_37e7_6bc3_e447,
    0x08ab_05f8_bdd5_4cde,
];

fn hash_3_torsion_bits(bits: &[u8; THREE_TORSION_BYTES]) -> Fq {
    let mut uniform_bytes = [0u8; LEN_PER_BASE_ELEM];
    blake3::Hasher::new_derive_key("argo g1 3-torsion v1")
        .update(bits)
        .finalize_xof()
        .fill(&mut uniform_bytes);
    Fq::from_be_bytes_mod_order(&uniform_bytes)
}

/// Returns whether an affine point on `y^2 = x^3 + 4` has trivial 3-torsion
/// component (equivalently `P in 3 E(Fq)`).
fn has_trivial_3_torsion(y: Fq) -> bool {
    (y - Fq::from(2u64)).pow(Q_MINUS_1_DIV_3) == Fq::ONE
}

/// Computes `3 * r * P` in affine coordinates, clearing both `G1` and the
/// 3-torsion subgroup while preserving any `m`-torsion component.
fn mul_3r(point: &G1Affine) -> G1Affine {
    let r_p = point.mul_bigint(Fr::MODULUS);
    (r_p.double() + r_p).into_affine()
}

/// Computes `r * P` in affine coordinates, clearing `G2` while preserving any
/// cofactor component.
fn mul_r(point: &G2Affine) -> G2Affine {
    point.mul_bigint(Fr::MODULUS).into_affine()
}

/// Recovers `KAPPA` endoscalars from full-Jacobian MACs `M_i = phi_i(P) + K_i`
/// (with `K_i` in the prime-order subgroup) whenever `clear(P) != O` has order
/// coprime to 6, unmasking `enc_s`.
fn reveal_cofactor<C>(
    enc_s: Fq,
    point: &Affine<C>,
    ec_macs: &[EndoMac<C, Affine<C>>],
    clear: impl Fn(&Affine<C>) -> Affine<C>,
) -> Result<Option<Fq>, EvalError>
where
    C: GLVConfig + Clone + PSqModR,
{
    if point.is_in_correct_subgroup_assuming_on_curve() {
        return Ok(None);
    }

    let q = clear(point);
    if q.is_zero() {
        return Ok(None);
    }

    let phis = EndoScalar::<C>::ALL;
    let phi_q: [Affine<C>; ENDO_SIZE] = std::array::from_fn(|i| phis[i].endo(q));

    let mut recovered_phis = Vec::with_capacity(ec_macs.len());
    for mac in ec_macs {
        let target = clear(mac);
        let idx = phi_q
            .iter()
            .position(|&candidate| candidate == target)
            .ok_or(EvalError::MalformedTable)?;
        recovered_phis.push(phis[idx]);
    }

    Ok(Some(enc_s - EndoScalar::hash_packed(recovered_phis)))
}

/// Garbled 3-torsion check on a `G1` point's `y`-coordinate.
///
/// For each of the 128 replicas with secret bit `e_i`, samples a uniformly
/// random nonzero cubic residue `c_i = u_i^3` and garbles the linear function
/// `f_i(y) = c_i * (y - 2)` if `e_i = 1`, or `f_i(y) = c_i` if `e_i = 0`.
/// When `P in 3 E(Fq)`, `y - 2` is a nonzero cubic residue so both branches
/// output a uniform nonzero cubic residue; otherwise `f_i(y)^((q-1)/3) != 1`
/// iff `e_i = 1`, recovering all 128 bits and revealing `secret`.
#[derive(CanonicalSerialize, CanonicalDeserialize)]
pub(crate) struct ThreeTorsionTable {
    enc_s: Fq,
    pub(crate) replicas: BoundedVec<(Fq, digit_adaptor::Table<Fq>), Len<THREE_TORSION_REPLICAS>>,
}

impl ThreeTorsionTable {
    pub(crate) fn has_garbled_shape(&self) -> bool {
        self.replicas.len() == THREE_TORSION_REPLICAS
            && self
                .replicas
                .iter()
                .all(|(_, adaptor)| adaptor.has_garbled_shape())
    }

    pub(crate) fn garble(
        parent_nonce: &mut Nonce,
        rng: &mut impl CryptoRngCore,
        secret: Fq,
        y_mac_key: &digit_adaptor::InputMacKey<Fq>,
    ) -> Result<Self, GarbleError> {
        let mut nonce = parent_nonce.fork()?;

        let mut bit_bytes = [0u8; THREE_TORSION_BYTES];
        rng.fill_bytes(&mut bit_bytes);

        let mut replicas = Vec::with_capacity(THREE_TORSION_REPLICAS);
        for i in 0..THREE_TORSION_REPLICAS {
            let e_i = ((bit_bytes[i / 8] >> (i % 8)) & 1) == 1;
            let u = loop {
                let u = Fq::rand(rng);
                if !u.is_zero() {
                    break u;
                }
            };
            let c_i = u.square() * u;

            let (y_coeff, target_const) = if e_i {
                (c_i, -c_i.double())
            } else {
                (Fq::ZERO, c_i)
            };

            let (adaptor, output_mac_key) =
                digit_adaptor::Table::<Fq>::garble(&mut nonce, rng, Some(y_coeff), y_mac_key)?;
            let constant = target_const - output_mac_key.from_bits_k()?;
            replicas.push((constant, adaptor));
        }

        let enc_s = secret + hash_3_torsion_bits(&bit_bytes);
        Ok(Self {
            enc_s,
            replicas: replicas.into(),
        })
    }

    /// Evaluates the 3-torsion check on an on-curve affine `y`-coordinate.
    ///
    /// Always forks `parent_nonce` so subsequent tables stay synchronized,
    /// returning `Ok(None)` immediately when `has_trivial_3_torsion(*y)`.
    pub(crate) fn evaluate(
        &self,
        parent_nonce: &mut Nonce,
        y: &Fq,
        y_mac: &digit_adaptor::InputMac<Fq>,
    ) -> Result<Option<Fq>, EvalError> {
        let mut nonce = parent_nonce.fork()?;

        if has_trivial_3_torsion(*y) {
            return Ok(None);
        }

        if self.replicas.len() != THREE_TORSION_REPLICAS {
            return Err(EvalError::MalformedTable);
        }

        let mut bit_bytes = [0u8; THREE_TORSION_BYTES];
        for (i, (constant, adaptor)) in self.replicas.iter().enumerate() {
            let output_mac = adaptor.evaluate(&mut nonce, y, y_mac)?.1;
            let val = *output_mac.try_into_group_mac()? + *constant;
            if val.pow(Q_MINUS_1_DIV_3) != Fq::ONE {
                bit_bytes[i / 8] |= 1 << (i % 8);
            }
        }

        Ok(Some(self.enc_s - hash_3_torsion_bits(&bit_bytes)))
    }
}

/// Returns `Ok(Some(secret))` if `point` has a non-trivial `m`-torsion
/// component, or `Ok(None)` if `3r * point == O`.
pub(crate) fn reveal_g1_m_torsion<const KAPPA: usize>(
    enc_s: Fq,
    point: &G1Affine,
    ec_mac: &IteratedEndoMacG1<KAPPA>,
) -> Result<Option<Fq>, EvalError> {
    reveal_cofactor(enc_s, point, &ec_mac.value, mul_3r)
}

/// Returns `Ok(Some(secret))` if `point` is outside `G2`, or `Ok(None)` if
/// `point in G2`.
pub(crate) fn reveal_g2_cofactor(
    enc_s: Fq,
    point: &G2Affine,
    ec_mac: &IteratedEndoMacG2<KAPPA_B>,
) -> Result<Option<Fq>, EvalError> {
    reveal_cofactor(enc_s, point, &ec_mac.value, mul_r)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        garble::{
            bit_adaptor::clear_set as bit_adaptor_clear_set,
            groth16_verifier::{KAPPA_A, KAPPA_B},
        },
        mac::{
            MacKey,
            endo::{EndoMacKeyG1, EndoMacKeyG2},
        },
        utils::{
            aes_hash::aes_ctr::clear_set as aes_ctr_clear_set, group::get_curve_point_not_in_g2,
        },
    };
    use ark_bls12_381::{G1Projective, G2Projective, g1, g2};
    use ark_ec::{CurveConfig, short_weierstrass::SWCurveConfig};
    use ark_ff::{BigInt, BigInteger};
    use ark_std::rand::{SeedableRng, rngs::StdRng};
    use num_bigint::BigUint;

    /// `(0, 2)` and `(0, -2)` are the two non-trivial 3-torsion points on `E(Fq)`.
    fn three_torsion_point(positive: bool) -> G1Affine {
        let y = if positive {
            Fq::from(2u64)
        } else {
            -Fq::from(2u64)
        };
        let p = G1Affine::new_unchecked(Fq::ZERO, y);
        assert!(p.is_on_curve());
        assert!(!p.is_in_correct_subgroup_assuming_on_curve());
        assert!((p.into_group().double() + p).is_zero());
        p
    }

    /// Generates an on-curve point in `E(Fq)` with non-trivial `m`-torsion and
    /// trivial 3-torsion (by multiplying a random on-curve point by `3r`).
    fn m_torsion_point(rng: &mut impl CryptoRngCore) -> G1Affine {
        loop {
            let x = Fq::rand(rng);
            if let Some(p) = G1Affine::get_point_from_x_unchecked(x, false) {
                let q = mul_3r(&p);
                if !q.is_zero() {
                    assert!(q.is_on_curve());
                    assert!(!q.is_in_correct_subgroup_assuming_on_curve());
                    assert!(has_trivial_3_torsion(q.y));
                    return q;
                }
            }
        }
    }

    /// Generates an exact 11-torsion point on `E(Fq)` (smallest prime factor of `m`).
    fn eleven_torsion_point(rng: &mut impl CryptoRngCore) -> G1Affine {
        // m = (1 - u) / 3 = 11 * 10177 * 859267 * 52437899
        const M_DIV_11: u64 = 10_177 * 859_267 * 52_437_899;
        loop {
            let q = m_torsion_point(rng);
            let p11 = q.mul_bigint(BigInt::<1>::from(M_DIV_11)).into_affine();
            if !p11.is_zero() {
                assert!(p11.mul_bigint(BigInt::<1>::from(11u64)).is_zero());
                assert!(has_trivial_3_torsion(p11.y));
                return p11;
            }
        }
    }

    #[test]
    fn test_q_minus_1_div_3_constant() {
        let e = BigInt::<6>::new(Q_MINUS_1_DIV_3);
        let mut three_e = e;
        three_e.add_with_carry(&e);
        three_e.add_with_carry(&e);
        three_e.add_with_carry(&BigInt::<6>::from(1u64));
        assert_eq!(three_e, Fq::MODULUS);
    }

    #[test]
    fn test_three_torsion_check() {
        let mut rng = StdRng::seed_from_u64(0);
        let secret = Fq::rand(&mut rng);
        let y_mac_key = digit_adaptor::InputMacKey::<Fq>::random_key(&mut rng);

        let table =
            ThreeTorsionTable::garble(&mut Nonce::new(), &mut rng, secret, &y_mac_key).unwrap();
        aes_ctr_clear_set();
        bit_adaptor_clear_set();
        assert!(table.has_garbled_shape());

        // Valid G1 point hits fast-path None.
        let valid = G1Affine::rand(&mut rng);
        let valid_mac = y_mac_key.encode(&valid.y);
        assert_eq!(
            table
                .evaluate(&mut Nonce::new(), &valid.y, &valid_mac)
                .unwrap(),
            None
        );

        // Even if an evaluator skips the fast path and opens all 128 replicas
        // on a valid G1 point, every replica yields a nonzero cubic residue
        // regardless of e_i, leaking no secret bits.
        let mut root_nonce = Nonce::new();
        let mut child_nonce = root_nonce.fork().unwrap();
        for (constant, adaptor) in table.replicas.iter() {
            let output_mac = adaptor
                .evaluate(&mut child_nonce, &valid.y, &valid_mac)
                .unwrap()
                .1;
            let val = *output_mac.try_into_group_mac().unwrap() + *constant;
            assert!(!val.is_zero());
            assert_eq!(val.pow(Q_MINUS_1_DIV_3), Fq::ONE);
        }
        aes_ctr_clear_set();
        bit_adaptor_clear_set();

        // Pure m-torsion point is in 3E(Fq), so 3-torsion check returns None.
        let pm = m_torsion_point(&mut rng);
        let pm_mac = y_mac_key.encode(&pm.y);
        assert_eq!(
            table.evaluate(&mut Nonce::new(), &pm.y, &pm_mac).unwrap(),
            None
        );
        aes_ctr_clear_set();
        bit_adaptor_clear_set();

        // Off-3E(Fq) points all reveal `secret`: (0, 2), (0, -2), G1 + (0, 2), G1 + (0, 2) + Pm.
        let t_pos = three_torsion_point(true);
        let t_neg = three_torsion_point(false);
        let cases = [
            t_pos,
            t_neg,
            (G1Projective::from(valid) + t_pos).into_affine(),
            (G1Projective::from(valid) + t_neg).into_affine(),
            (G1Projective::from(valid) + t_pos + pm).into_affine(),
        ];
        for point in cases {
            let mac = y_mac_key.encode(&point.y);
            let recovered = table.evaluate(&mut Nonce::new(), &point.y, &mac).unwrap();
            aes_ctr_clear_set();
            bit_adaptor_clear_set();
            assert_eq!(recovered, Some(secret));
        }

        // Truncated replica list fails closed with MalformedTable on off-3E(Fq) points.
        let mut truncated = table;
        truncated.replicas.pop();
        let t_mac = y_mac_key.encode(&t_pos.y);
        assert!(matches!(
            truncated.evaluate(&mut Nonce::new(), &t_pos.y, &t_mac),
            Err(EvalError::MalformedTable)
        ));
    }

    #[test]
    fn test_m_torsion_check() {
        let mut rng = StdRng::seed_from_u64(1);
        let secret = Fq::rand(&mut rng);

        let a_key = <[EndoMacKeyG1; KAPPA_A]>::random_key(&mut rng);
        let c_key = <[EndoMacKeyG1; KAPPA_B]>::random_key(&mut rng);

        let a_enc_s = secret + EndoScalar::hash_packed(a_key.iter().map(|key| key.phi));
        let c_enc_s = secret + EndoScalar::hash_packed(c_key.iter().map(|key| key.phi));

        // Valid G1 point returns None.
        let valid = G1Affine::rand(&mut rng);
        assert_eq!(
            reveal_g1_m_torsion(a_enc_s, &valid, &a_key.encode(&valid)).unwrap(),
            None
        );
        assert_eq!(
            reveal_g1_m_torsion(c_enc_s, &valid, &c_key.encode(&valid)).unwrap(),
            None
        );

        // Pure 3-torsion point returns None from m-torsion check (caught by ThreeTorsionTable).
        let t_pos = three_torsion_point(true);
        assert_eq!(
            reveal_g1_m_torsion(a_enc_s, &t_pos, &a_key.encode(&t_pos)).unwrap(),
            None
        );

        // m-torsion, 11-torsion, G1 + m-torsion, and G1 + 11-torsion all reveal `secret`.
        let pm = m_torsion_point(&mut rng);
        let p11 = eleven_torsion_point(&mut rng);
        let cases = [
            pm,
            p11,
            (G1Projective::from(valid) + pm).into_affine(),
            (G1Projective::from(valid) + p11).into_affine(),
            (G1Projective::from(valid) + t_pos + pm).into_affine(),
        ];
        for point in cases {
            assert_eq!(
                reveal_g1_m_torsion(a_enc_s, &point, &a_key.encode(&point)).unwrap(),
                Some(secret)
            );
            assert_eq!(
                reveal_g1_m_torsion(c_enc_s, &point, &c_key.encode(&point)).unwrap(),
                Some(secret)
            );
        }

        // Corrupted MAC with unrelated m-torsion component fails closed.
        let mut bad_mac = c_key.encode(&p11);
        bad_mac.value[0] = EndoMac::from(pm);
        assert!(matches!(
            reveal_g1_m_torsion(c_enc_s, &p11, &bad_mac),
            Err(EvalError::MalformedTable)
        ));

        // Verify COEFF_B == 4 assumption holds on BLS12-381 G1.
        assert_eq!(g1::Config::COEFF_B, Fq::from(4u64));
    }

    #[test]
    fn test_g2_subgroup_check() {
        let mut rng = StdRng::seed_from_u64(0);
        let secret = Fq::rand(&mut rng);

        let input_mac_key = <[EndoMacKeyG2; KAPPA_B]>::random_key(&mut rng);
        let enc_s = secret + EndoScalar::hash_packed(input_mac_key.iter().map(|key| key.phi));

        // Valid G2 point returns None.
        let g2_point = G2Affine::rand(&mut rng);
        assert_eq!(
            reveal_g2_cofactor(enc_s, &g2_point, &input_mac_key.encode(&g2_point)).unwrap(),
            None
        );

        // General off-G2 curve point reveals `secret`.
        let input = get_curve_point_not_in_g2(&mut rng);
        assert_eq!(
            reveal_g2_cofactor(enc_s, &input, &input_mac_key.encode(&input)).unwrap(),
            Some(secret)
        );

        // Corrupted MAC with unrelated twist cofactor fails closed.
        let mut bad_mac = input_mac_key.encode(&input);
        bad_mac.value[0] = EndoMac::from(get_curve_point_not_in_g2(&mut rng));
        assert!(matches!(
            reveal_g2_cofactor(enc_s, &input, &bad_mac),
            Err(EvalError::MalformedTable)
        ));

        // Small cofactor torsion points (13-torsion and 23-torsion) also reveal `secret`.
        let cofactor = BigUint::from_slice(
            &g2::Config::COFACTOR
                .iter()
                .flat_map(|&limb| [limb as u32, (limb >> 32) as u32])
                .collect::<Vec<u32>>(),
        );

        for small_prime in [13u64, 23u64] {
            // The 13- and 23-Sylow subgroups of E'(Fq2) are Z/p x Z/p (p^2 || h2).
            let prime_sq = small_prime * small_prime;
            assert_eq!(&cofactor % prime_sq, BigUint::from(0u32));
            let factor = (&cofactor / prime_sq).to_u64_digits();
            let small_torsion = loop {
                let p = get_curve_point_not_in_g2(&mut rng);
                let q = mul_r(&p).mul_bigint(&factor).into_affine();
                if !q.is_zero() {
                    assert!(q.mul_bigint(BigInt::<1>::from(small_prime)).is_zero());
                    break q;
                }
            };

            for point in [
                small_torsion,
                (G2Projective::from(g2_point) + small_torsion).into_affine(),
            ] {
                assert_eq!(
                    reveal_g2_cofactor(enc_s, &point, &input_mac_key.encode(&point)).unwrap(),
                    Some(secret)
                );
            }
        }
    }
}
