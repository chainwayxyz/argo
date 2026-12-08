//! Golden vectors: hashes of instances garbled from fixed seeds. A change to
//! sampling, nonce order or serialization fails here, before garblers and
//! evaluators running different versions disagree on an instance.

use ark_bls12_381::{Bls12_381, G1Affine, G2Affine};
use ark_ec::{AffineRepr, pairing::Pairing};
use ark_serialize::CanonicalSerialize;
use ark_std::UniformRand;

use super::*;

fn verifier_key<const N: usize>(seed: u8) -> VerifierKey<N> {
    let mut rng = ChaCha20Rng::from_seed([!seed; 32]);
    VerifierKey {
        G1: std::array::from_fn(|_| G1Affine::rand(&mut rng)),
        H1: G2Affine::rand(&mut rng),
        H2: G2Affine::rand(&mut rng),
        c: Bls12_381::pairing(G1Affine::rand(&mut rng), G2Affine::generator()).0,
    }
}

/// Hashes the table, the secret and every label pair garbled from `seed`.
fn instance_hash<const N: usize>(seed: u8) -> String {
    let garbling = garble(&verifier_key::<N>(seed), [seed; 32]).unwrap();

    let mut bytes = Vec::new();
    garbling.table.serialize_compressed(&mut bytes).unwrap();
    garbling.secret.serialize_compressed(&mut bytes).unwrap();
    for pair in garbling.input_mac_key.label_pairs() {
        bytes.extend(pair.as_flattened());
    }
    blake3::hash(&bytes).to_hex().to_string()
}

#[test]
fn golden_instance_hashes() {
    let hashes: Vec<_> = [0, 1].into_iter().map(instance_hash::<1>).collect();
    assert_eq!(
        hashes,
        [
            "62333060315e370020c6d6247785501c5d34c653e847937a049bde21eb3e5a1d",
            "feecd468673b548977f5a01c06068f04081bd8efee0106b5bbffc366205d6b51",
        ]
    );
}

/// Deserialization stops at `garbled_size`, so it must be the exact length
/// of every garbled table, for each `N` and both encodings.
#[test]
fn garbled_size_is_the_serialized_size() {
    fn check<const N: usize>() {
        let table = garble(&verifier_key::<N>(0), [0; 32]).unwrap().table;
        for compress in [Compress::Yes, Compress::No] {
            let mut bytes = Vec::new();
            table.serialize_with_mode(&mut bytes, compress).unwrap();
            assert_eq!(bytes.len(), Table::<N>::garbled_size(compress));
            let decoded =
                Table::<N>::deserialize_with_mode(&bytes[..], compress, Validate::Yes).unwrap();
            let mut again = Vec::new();
            decoded.serialize_with_mode(&mut again, compress).unwrap();
            assert!(again == bytes);
        }
    }
    check::<0>();
    check::<1>();
    check::<2>();
}

#[test]
fn golden_instance_hashes_without_garbled_inputs() {
    let hashes: Vec<_> = [0, 1].into_iter().map(instance_hash::<0>).collect();
    assert_eq!(
        hashes,
        [
            "de5c310e509bb4c32d29b45f024aa5d3d020e3d2c6ac4886901837f027f70af2",
            "5f099a2673f4cda1f1e9b5984e364da595328dc1e30388ccd74733183b4069e5",
        ]
    );
}
