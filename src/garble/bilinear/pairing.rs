//! Given the input MACs of (A, B): (G1, G2), returns the MAC of e(A, B).

use core::panic;

use ark_bls12_381::{Fq12, Fr, g1, g2};
use ark_ec::{AffineRepr, short_weierstrass::Affine};
use ark_ff::{AdditiveGroup, Field, PrimeField};
use ark_serialize::{CanonicalDeserialize, CanonicalSerialize};
#[cfg(test)]
use ark_std::UniformRand;
use rand_core::CryptoRngCore;

#[cfg(test)]
use crate::utils::group::checked_multi_pairing;
use crate::{
    garble::groth16_verifier::{KAPPA_A, KAPPA_B},
    mac::{
        Mac, MacKey,
        ddh::{DDHMac, DDHMacKey},
        endo::{EndoMacKeyFq12, EndoMacKeyG1, EndoScalar, IteratedEndoMacFq12, IteratedEndoMacG1},
        group::GroupMac,
    },
    utils::{bits::pow_n_lincomb, constants::TARGET_GENERATOR_POW_2, error::GarbleError},
};

pub(crate) type Input = (Affine<g1::Config>, Affine<g2::Config>);
pub(crate) type InputMacKey = ([EndoMacKeyG1; KAPPA_A], DDHMacKey<g2::Config, KAPPA_B>);
pub(crate) type InputMac = (IteratedEndoMacG1<KAPPA_A>, DDHMac<g2::Config, KAPPA_B>);

pub(crate) type Output = Fq12;
pub(crate) type OutputMac = IteratedEndoMacFq12<KAPPA_B>;

impl Mac<Input> for InputMac {
    type Key = InputMacKey;

    #[cfg(test)]
    fn random_input(rng: &mut impl CryptoRngCore) -> Input {
        use ark_bls12_381::{G1Affine, G2Affine};

        (G1Affine::rand(rng), G2Affine::rand(rng))
    }
}

impl MacKey<Input, InputMac> for InputMacKey {
    fn encode(&self, value: &Input) -> InputMac {
        (self.0.encode(&value.0), self.1.encode(&value.1))
    }

    #[cfg(test)]
    fn decode(&self, mac: &InputMac) -> Input {
        (self.0.decode(&mac.0), self.1.decode(&mac.1))
    }

    fn random_key(_rng: &mut impl CryptoRngCore) -> Self {
        unimplemented!()
    }
}

#[derive(CanonicalSerialize, CanonicalDeserialize)]
pub(crate) struct Table(pub(crate) super::Table<Affine<g1::Config>, g2::Config, Fq12, KAPPA_B>);

impl Table {
    pub(crate) fn garble(
        rs: [Fr; KAPPA_B],
        input_mac_key: &<InputMac as Mac<Input>>::Key,
    ) -> Result<(Self, <OutputMac as Mac<Output>>::Key), GarbleError> {
        let (A_mac_key, B_mac_key) = input_mac_key;

        let A_ks_scalar: Result<Vec<_>, GarbleError> = A_mac_key
            .iter()
            .map(|key| {
                key.k_scalar
                    .ok_or(GarbleError::MissingKScalar("a_ec_mac_key"))
            })
            .collect();
        let A_ks_scalar = A_ks_scalar?;

        let k =
            pow_n_lincomb::<_, Fr, Fr>(A_ks_scalar, EndoScalar::<g1::Config>::two_minus_omega());

        // Compute output_ks
        let mut output_ks = [Fq12::ZERO; KAPPA_B];
        for (output_k, r) in output_ks.iter_mut().zip(rs.iter()) {
            let exp = (*r * k).into_bigint();
            // This unwrap cannot fail because we compute enough `powers_of_2`
            // for `Fr`.
            *output_k = Fq12::pow_with_table(&TARGET_GENERATOR_POW_2, exp).unwrap();
        }

        // Build output_mac_key
        let mut output_mac_key = Vec::with_capacity(KAPPA_B);
        for (&phi, k_val) in B_mac_key.phis.iter().zip(output_ks.iter()) {
            output_mac_key.push(EndoMacKeyFq12 {
                phi,
                k_scalar: None,
                k: *k_val,
            });
        }
        // This unwrap cannot fail because `B_phis`, `output_ks` are of length
        // `KAPPA_B`.
        let output_mac_key: [EndoMacKeyFq12; KAPPA_B] =
            output_mac_key.try_into().unwrap_or_else(|_| panic!());

        let bilinear_table = super::Table {
            T: B_mac_key.T,
            _marker: std::marker::PhantomData,
        };

        Ok((Self(bilinear_table), output_mac_key.clone()))
    }

    pub(crate) fn evaluate(
        &self,
        input: &Input,
        input_mac: &InputMac,
    ) -> Result<OutputMac, crate::utils::error::EvalError> {
        let (A, _) = input;
        let (A_mac, B_mac) = input_mac;

        let S = GroupMac::<Affine<g1::Config>>(
            pow_n_lincomb(
                A_mac.iter().map(|mac| mac.into_group()),
                EndoScalar::<g1::Config>::two_minus_omega(),
            )
            .into(),
        );

        let output_mac = self.0.evaluate(A, &S, B_mac)?;

        Ok(output_mac.into())
    }
}

#[test]
fn test_pairing_circuit() {
    use crate::garble::keys::{a_ec_mac_key, b_mac_key};
    use ark_std::rand::{SeedableRng, rngs::StdRng};

    for seed in 0..100 {
        let mut rng = StdRng::seed_from_u64(seed);

        // Sample `KAPPA_B` random `r`s
        let mut rs = Box::new([Fr::ZERO; KAPPA_B]);
        for r in rs.iter_mut() {
            *r = Fr::rand(&mut rng);
        }

        // Sample x uniformly at random
        let x = Fr::rand(&mut rng);
        let a_ec_mac_key = a_ec_mac_key(&mut rng, x).unwrap();
        let (b_ddh_mac_key, _) = b_mac_key(&mut rng, x, *rs);

        let input = InputMac::random_input(&mut rng);
        let input_mac_key = (a_ec_mac_key, b_ddh_mac_key);

        let input_mac = input_mac_key.encode(&input);

        let output = checked_multi_pairing([input.0], [input.1]).unwrap();

        let (circuit, output_mac_key) = Table::garble(*rs, &input_mac_key).unwrap();
        let expected_output_mac = output_mac_key.encode(&output);

        let output_mac = circuit.evaluate(&input, &input_mac).unwrap();

        for (expected, mac) in expected_output_mac.iter().zip(output_mac.iter()) {
            assert!(expected == mac);
        }
    }
}
