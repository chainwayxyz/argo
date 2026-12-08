//! Utility methods

/// Bit composition and bitwise operations
pub mod bits;

/// Constants
pub mod constants;

/// Error types
pub mod error;

/// Group operations
pub mod group;

/// Hash function used in half-gates
pub(crate) mod aes_hash;

/// Serialization and deserialization
pub(crate) mod serde;
