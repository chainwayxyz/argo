use ark_bls12_381::{Fq, Fq2, Fr, g1, g2};
use ark_ec::{CurveConfig, short_weierstrass::SWCurveConfig};
use ark_ff::{AdditiveGroup, BigInteger, Field, PrimeField};
use ark_serialize::{CanonicalDeserialize, CanonicalSerialize};

use crate::{
    garble::{
        Circuit,
        binary::less_than,
        bivariate::{self, Monomial, Poly},
        groth16_verifier::{GID, Input, InputBits, InputMac, InputMacKey},
        subgroup_check,
    },
    mac::{Random, digit::bytes::DigitMac},
    utils::{
        bits::{FromBits, NumBits, ToBits},
        error::{EvalError, GarbleError},
        serde::Array,
    },
};

/// Monomials of the curve membership polynomial B + x^3 - y^2.
const CURVE_MONOMIALS: [Monomial; 3] = [
    Monomial::constant(),
    Monomial::new(3, 0),
    Monomial::new(0, 2),
];

/// `(B + x^3 - y^2) * secret`
fn curve_membership_poly<C: SWCurveConfig>(secret: C::BaseField) -> Poly<C::BaseField> {
    let mut poly = Poly::default();
    let [constant, x3, y2] = CURVE_MONOMIALS;
    poly.insert(constant, secret * C::COEFF_B);
    poly.insert(x3, secret);
    poly.insert(y2, -secret);

    poly
}

/// `B + x^3 - y^2`
fn curve_check_offset<C: SWCurveConfig>(point: bivariate::Input<C::BaseField>) -> C::BaseField {
    C::COEFF_B + point.x.square() * point.x - point.y.square()
}

/// Range-checks one component on its raw bits, returning it as a field
/// element, or `Err(secret)` if it is not canonical.
fn range_check<F>(
    table: &less_than::Table<F>,
    parent_nonce: &mut crate::garble::Nonce,
    bits: &[bool],
    input_mac: &DigitMac<F>,
) -> Result<Result<F, Fq>, EvalError>
where
    F: PrimeField + FromBits<F, F> + Random + ToBits + NumBits,
{
    let secret = table.evaluate_bits(parent_nonce, bits, input_mac)?;
    Ok(F::from_bigint(F::BigInt::from_bits_le(bits)).ok_or(secret))
}

macro_rules! or_reveal {
    ($checked:expr) => {
        match $checked {
            Ok(value) => value,
            Err(secret) => return Ok(Err(secret)),
        }
    };
}

#[derive(CanonicalSerialize, CanonicalDeserialize)]
pub(crate) struct G1Checks {
    range: Array<less_than::Table<Fq>, 2>,
    curve: bivariate::Table<<g1::Config as CurveConfig>::BaseField>,
    pub(crate) three_torsion: subgroup_check::ThreeTorsionTable,
}

impl G1Checks {
    fn has_garbled_shape(&self, gid: &GID) -> bool {
        self.range.iter().all(|t| t.has_garbled_shape(gid))
            && self.curve.has_garbled_shape(&CURVE_MONOMIALS)
            && self.three_torsion.has_garbled_shape()
    }

    fn garble(
        parent_nonce: &mut crate::garble::Nonce,
        rng: &mut impl rand_core::CryptoRngCore,
        secret: Fq,
        gid: GID,
        input_mac_key: &bivariate::InputMacKey<Fq>,
    ) -> Result<Self, GarbleError> {
        let mut range = Vec::with_capacity(2);
        for coord_mac_key in [&input_mac_key.x, &input_mac_key.y] {
            let table = less_than::Table::<Fq>::garble(
                parent_nonce,
                rng,
                Some((secret, gid)),
                coord_mac_key,
            )?
            .0;
            range.push(table);
        }
        let range = range.try_into().unwrap();

        let curve = bivariate::Table::garble(
            parent_nonce,
            rng,
            Some(curve_membership_poly::<g1::Config>(secret)),
            input_mac_key,
        )?
        .0;

        let three_torsion =
            subgroup_check::ThreeTorsionTable::garble(parent_nonce, rng, secret, &input_mac_key.y)?;

        Ok(Self {
            range,
            curve,
            three_torsion,
        })
    }

    fn evaluate_coordinates(
        &self,
        parent_nonce: &mut crate::garble::Nonce,
        x_bits: &[bool],
        y_bits: &[bool],
        input_mac: &bivariate::InputMac<Fq>,
    ) -> Result<Result<bivariate::Input<Fq>, Fq>, EvalError> {
        let [x_table, y_table] = &*self.range;
        let point = bivariate::Input {
            x: or_reveal!(range_check(x_table, parent_nonce, x_bits, &input_mac.x)?),
            y: or_reveal!(range_check(y_table, parent_nonce, y_bits, &input_mac.y)?),
        };

        let curve_check = self.curve.evaluate(parent_nonce, &point, input_mac)?.0;
        if let Some(inv_offset) = curve_check_offset::<g1::Config>(point).inverse() {
            return Ok(Err(curve_check * inv_offset));
        }

        if let Some(secret) = self
            .three_torsion
            .evaluate(parent_nonce, &point.y, &input_mac.y)?
        {
            return Ok(Err(secret));
        }

        Ok(Ok(point))
    }
}

#[derive(CanonicalSerialize, CanonicalDeserialize)]
pub struct Table<const N: usize> {
    // Checks that each garbled `x_l` is a valid Fr element
    x_range_check: Array<less_than::Table<Fr>, N>,
    // Checks that A has canonical coordinates, lies on E(Fq), and has trivial 3-torsion
    pub(crate) a: G1Checks,
    // Checks that `B.x`, `B.y` are valid Fq2 elements
    b_range_check: Array<less_than::Table<Fq>, 4>,
    // Checks that B is a valid curve point, leaking `secret` if not
    b_curve_check: bivariate::Table<<g2::Config as CurveConfig>::BaseField>,
    // Checks that C has canonical coordinates, lies on E(Fq), and has trivial 3-torsion
    pub(crate) c: G1Checks,
    // Global ID of this instance
    gid: GID,
}

// TODO refactor to use Circuit trait?
impl<const N: usize> Table<N> {
    pub(crate) fn has_garbled_shape(&self, gid: &GID) -> bool {
        self.gid == *gid
            && self.x_range_check.iter().all(|t| t.has_garbled_shape(gid))
            && self.a.has_garbled_shape(gid)
            && self.b_range_check.iter().all(|t| t.has_garbled_shape(gid))
            && self.b_curve_check.has_garbled_shape(&CURVE_MONOMIALS)
            && self.c.has_garbled_shape(gid)
    }

    pub(crate) fn garble(
        parent_nonce: &mut crate::garble::Nonce,
        rng: &mut impl rand_core::CryptoRngCore,
        secret: Fq,
        gid: GID,
        input_mac_key: &InputMacKey<N>,
    ) -> Result<Self, GarbleError> {
        let a = G1Checks::garble(parent_nonce, rng, secret, gid, &input_mac_key.A)?;

        let mut b_range_check = Vec::with_capacity(4);
        {
            let x0_bits = input_mac_key.B.x[..Fq::NUM_BITS].to_vec().into();
            let x1_bits = input_mac_key.B.x[Fq::NUM_BITS..].to_vec().into();

            let y0_bits = input_mac_key.B.y[..Fq::NUM_BITS].to_vec().into();
            let y1_bits = input_mac_key.B.y[Fq::NUM_BITS..].to_vec().into();

            for input_mac_key in [x0_bits, x1_bits, y0_bits, y1_bits].iter() {
                let table = less_than::Table::<Fq>::garble(
                    parent_nonce,
                    rng,
                    Some((secret, gid)),
                    input_mac_key,
                )?
                .0;
                b_range_check.push(table);
            }
        };
        // This unwrap cannot fail because `input_mac_key` is a fixed array of
        // length 4.
        let b_range_check = b_range_check.try_into().unwrap();

        // Garbling table to check that `B` is a valid curve point.
        // This table leaks `secret` if `B` is not a valid curve point.
        let b_curve_check = bivariate::Table::garble(
            parent_nonce,
            rng,
            Some(curve_membership_poly::<g2::Config>(
                Fq2::from_base_prime_field(secret),
            )),
            // Input MAC key for the (x, y) coordinates of `B`
            &input_mac_key.B,
        )?
        .0;

        let c = G1Checks::garble(parent_nonce, rng, secret, gid, &input_mac_key.C)?;

        // Garbling tables to check each `x_l` is a valid Fr element.
        // These tables leak `secret` if `x_l` is not a valid Fr element.
        let mut x_range_check = Vec::with_capacity(N);
        for input_mac_key in &input_mac_key.x {
            let table = less_than::Table::<Fr>::garble(
                parent_nonce,
                rng,
                Some((secret, gid)),
                input_mac_key,
            )?
            .0;
            x_range_check.push(table);
        }
        // This unwrap cannot fail because there is one table per garbled input.
        let x_range_check = x_range_check.try_into().unwrap_or_else(|_| panic!());

        let table = Self {
            x_range_check,
            a,
            b_range_check,
            b_curve_check,
            c,
            gid,
        };

        Ok(table)
    }

    /// Check raw coordinates before any operation that assumes a curve point.
    /// Returns the proof as field elements, or `Err(secret)` if a component is
    /// at or above its modulus, a point is off its curve, or `A`/`C` has a
    /// non-trivial 3-torsion component. The secret may be zero.
    pub(crate) fn evaluate_coordinates(
        &self,
        parent_nonce: &mut crate::garble::Nonce,
        bits: &InputBits<N>,
        input_mac: &InputMac<N>,
    ) -> Result<Result<Input<N>, Fq>, EvalError> {
        let A = or_reveal!(self.a.evaluate_coordinates(
            parent_nonce,
            bits.point_component(0),
            bits.point_component(1),
            &input_mac.A,
        )?);

        // Checks that B.x, B.y are valid Fq2 elements, returning the `secret`
        // otherwise.
        let B = {
            let input_macs: [DigitMac<Fq>; 4] = [
                input_mac.B.x[..Fq::NUM_BITS].to_vec().into(),
                input_mac.B.x[Fq::NUM_BITS..].to_vec().into(),
                input_mac.B.y[..Fq::NUM_BITS].to_vec().into(),
                input_mac.B.y[Fq::NUM_BITS..].to_vec().into(),
            ];

            let mut values = [Fq::ZERO; 4];
            for (i, ((value, input_mac), table)) in values
                .iter_mut()
                .zip(input_macs.iter())
                .zip(self.b_range_check.iter())
                .enumerate()
            {
                *value = or_reveal!(range_check(
                    table,
                    parent_nonce,
                    bits.point_component(2 + i),
                    input_mac
                )?);
            }
            let [x0, x1, y0, y1] = values;
            bivariate::Input {
                x: Fq2::new(x0, x1),
                y: Fq2::new(y0, y1),
            }
        };

        // Evaluate the curve validity check table for `B`. This evaluates to
        // `secret` if `B` is not a valid curve point.
        let b_curve_check = self
            .b_curve_check
            .evaluate(parent_nonce, &B, &input_mac.B)?
            .0;
        // If `B` is not a valid curve point, return `secret` early
        if let Some(inv_curve_check_offset) = curve_check_offset::<g2::Config>(B).inverse() {
            let secret = b_curve_check * inv_curve_check_offset;
            // The committed secret was embedded in Fq2's base-field component.
            return Ok(Err(secret.c0));
        }

        let C = or_reveal!(self.c.evaluate_coordinates(
            parent_nonce,
            bits.point_component(6),
            bits.point_component(7),
            &input_mac.C,
        )?);

        // Evaluate the range check for each `x_l`.
        let mut x = [Fr::ZERO; N];
        for (l, ((x, table), input_mac)) in x
            .iter_mut()
            .zip(self.x_range_check.iter())
            .zip(&input_mac.x)
            .enumerate()
        {
            *x = or_reveal!(range_check(
                table,
                parent_nonce,
                bits.input_component(l),
                input_mac
            )?);
        }

        Ok(Ok(Input { A, B, C, x }))
    }
}

#[test]
/// If any input component is out of range, off its curve, or has non-trivial
/// 3-torsion, pre-conversion coordinate checks must leak `secret`.
fn test_malformed_curve_points() {
    use ark_bls12_381::{G1Affine, G2Affine};
    use ark_ff::PrimeField;
    use ark_std::{
        UniformRand,
        rand::{SeedableRng, rngs::StdRng},
    };

    use crate::garble::Nonce;
    use crate::mac::{Mac, MacKey, Random};
    use crate::utils::aes_hash::{
        aes_ctr::clear_set as aes_ctr_clear_set, aes_mitccr::clear_set as aes_mitccr_clear_set,
    };

    const SEED: u64 = 0;

    let mut rng = StdRng::seed_from_u64(SEED);
    let secret = Fq::rand(&mut rng);
    let gid = GID::random(&mut rng);

    let fq_modulus = Fq::new_unchecked(Fq::MODULUS);

    // Evaluate the same circuit on differently malformed inputs, check that
    // we recover the same secret.
    let input = InputMac::random_input(&mut rng);
    let input_mac_key = InputMacKey::random_key(&mut rng);

    let table = Table::garble(&mut Nonce::new(), &mut rng, secret, gid, &input_mac_key).unwrap();
    assert!(table.has_garbled_shape(&gid));
    aes_ctr_clear_set();
    aes_mitccr_clear_set();

    let three_torsion = G1Affine::new_unchecked(Fq::ZERO, Fq::from(2u64));

    let inputs = {
        let malformed_a: Vec<_> = {
            let invalid_x = G1Affine::new_unchecked(fq_modulus, Fq::rand(&mut rng));
            let invalid_y = G1Affine::new_unchecked(Fq::rand(&mut rng), fq_modulus);
            let invalid_curve_point =
                G1Affine::new_unchecked(Fq::rand(&mut rng), Fq::rand(&mut rng));

            [invalid_x, invalid_y, invalid_curve_point, three_torsion]
        }
        .iter()
        .map(|A| {
            let mut input = input;
            input.A = (*A).into();
            input
        })
        .collect();

        let malformed_b: Vec<_> = {
            let invalid_x0 = {
                let x = Fq2 {
                    c0: fq_modulus,
                    c1: Fq::rand(&mut rng),
                };
                let y = Fq2::rand(&mut rng);

                G2Affine::new_unchecked(x, y)
            };

            let invalid_x1 = {
                let x = Fq2 {
                    c0: Fq::rand(&mut rng),
                    c1: fq_modulus,
                };
                let y = Fq2::rand(&mut rng);

                G2Affine::new_unchecked(x, y)
            };

            let invalid_y0 = {
                let x = Fq2::rand(&mut rng);
                let y = Fq2 {
                    c0: fq_modulus,
                    c1: Fq::rand(&mut rng),
                };

                G2Affine::new_unchecked(x, y)
            };

            let invalid_y1 = {
                let x = Fq2::rand(&mut rng);
                let y = Fq2 {
                    c0: Fq::rand(&mut rng),
                    c1: fq_modulus,
                };

                G2Affine::new_unchecked(x, y)
            };

            let invalid_curve_point =
                G2Affine::new_unchecked(Fq2::rand(&mut rng), Fq2::rand(&mut rng));

            [
                invalid_x0,
                invalid_x1,
                invalid_y0,
                invalid_y1,
                invalid_curve_point,
            ]
        }
        .iter()
        .map(|B| {
            let mut input = input;
            input.B = (*B).into();
            input
        })
        .collect();

        let malformed_c: Vec<_> = {
            let invalid_x = G1Affine::new_unchecked(fq_modulus, Fq::rand(&mut rng));
            let invalid_y = G1Affine::new_unchecked(Fq::rand(&mut rng), fq_modulus);
            let invalid_curve_point =
                G1Affine::new_unchecked(Fq::rand(&mut rng), Fq::rand(&mut rng));

            [invalid_x, invalid_y, invalid_curve_point, three_torsion]
        }
        .iter()
        .map(|C| {
            let mut input = input;
            input.C = (*C).into();
            input
        })
        .collect();

        let malformed_x = {
            let mut input = input;
            input.x = [Fr::new_unchecked(Fr::MODULUS)];
            input
        };

        malformed_a
            .into_iter()
            .chain(malformed_b)
            .chain(malformed_c)
            .chain(Some(malformed_x))
    };

    let mut secrets = inputs.map(|input| {
        aes_ctr_clear_set();
        aes_mitccr_clear_set();

        let input_mac = input_mac_key.encode(&input);
        let mut nonce = Nonce::new();
        table
            .evaluate_coordinates(&mut nonce, &InputBits::from(&input), &input_mac)
            .unwrap()
            .unwrap_err()
    });

    assert!(secrets.all(|recovered_secret| recovered_secret == secret));
}
