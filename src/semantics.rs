//! Model-specific averaging provenance for instantaneous orbital coordinates.
//!
//! The payload S carries its representation, frame and center (for example
//! Cartesian or equinoctial coordinates). E must identify an exact epoch
//! including time scale. Use distinct marker types for distinct theories.
//! A model adapter must check the complete context before using the payload.
//! Construction asserts caller-supplied provenance and performs no averaging.
//! See Brouwer (1959), Solution of the problem of artificial satellite theory,
//! for an example of theory-dependent mean elements.
//!
//! ```compile_fail
//! use apside::semantics::{Mean, Osculating};
//! fn wrong<S,E,M>(state: Mean<S,E,M>) -> Osculating<S,E> { state }
//! ```
//! ```compile_fail
//! use apside::semantics::Mean;
//! struct Sgp4;
//! struct Dsst;
//! fn wrong<S,E>(state: Mean<S,E,Sgp4>) -> Mean<S,E,Dsst> { state }
//! ```
use core::marker::PhantomData;

/// Coordinates tangent to the physical trajectory at the given epoch.
#[derive(Debug, Clone, Copy)]
pub struct Osculating<S, E> {
    /// Instantaneous coordinates with their static frame and center.
    pub coordinates: S,
    /// Epoch including time scale.
    pub epoch: E,
}

/// Averaging contract for theory marker M. Use canonical, versioned IDs
/// for runtime choices. Perturbations are a model-defined bit mask (zero
/// means none). Truncation is the model's retained expansion order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MeanContext<E, M> {
    /// Epoch and scale, compared exactly.
    pub epoch: E,
    /// Theory revision and averaging convention.
    pub convention: &'static str,
    /// Identity of remaining model settings including gravity constants.
    pub configuration: &'static str,
    /// Effective perturbations after model selection.
    pub perturbations: u64,
    /// Retained order under this convention.
    pub truncation: u16,
    /// Runtime realization of the reference frame.
    pub frame: &'static str,
    /// Runtime identity of the origin.
    pub center: &'static str,
    theory: PhantomData<M>,
}

/// Incomplete or incompatible scientific provenance.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum ContextError {
    /// Empty identifiers cannot establish compatibility.
    #[error("missing model or reference identifier")]
    Missing,
    /// At least one required context component differs.
    #[error("incompatible mean state context")]
    Mismatch,
}

impl<E, M> MeanContext<E, M> {
    /// Identify an averaging convention and its effective configuration.
    pub fn new(
        epoch: E,
        convention: &'static str,
        configuration: &'static str,
        perturbations: u64,
        truncation: u16,
        frame: &'static str,
        center: &'static str,
    ) -> Result<Self, ContextError> {
        let context = Self {
            epoch,
            convention,
            configuration,
            perturbations,
            truncation,
            frame,
            center,
            theory: PhantomData,
        };
        context.validate()?;
        Ok(context)
    }
    fn validate(&self) -> Result<(), ContextError> {
        if [self.convention, self.configuration, self.frame, self.center]
            .iter()
            .any(|id| id.trim().is_empty())
        {
            return Err(ContextError::Missing);
        }
        Ok(())
    }
}

/// Coordinates averaged under exactly one model. Access requires a matching
/// context, even when two theories use identical numeric representations.
#[derive(Clone, Copy)]
pub struct Mean<S, E, M> {
    coordinates: S,
    context: MeanContext<E, M>,
}

impl<S, E: Eq, M: Eq> Mean<S, E, M> {
    /// Attach explicit model provenance to already averaged coordinates.
    pub fn new(coordinates: S, context: MeanContext<E, M>) -> Result<Self, ContextError> {
        context.validate()?;
        Ok(Self {
            coordinates,
            context,
        })
    }
    /// Inspect the actual configuration for reporting or diagnostics.
    pub fn context(&self) -> &MeanContext<E, M> {
        &self.context
    }
    /// Borrow coordinates for a model operation only after exact comparison.
    pub fn checked(&self, expected: &MeanContext<E, M>) -> Result<&S, ContextError> {
        expected.validate()?;
        if expected != &self.context {
            return Err(ContextError::Mismatch);
        }
        Ok(&self.coordinates)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[derive(Clone, Copy, Eq, PartialEq)]
    struct Theory;
    #[test]
    fn every_context_component_is_required() {
        let context =
            MeanContext::<_, Theory>::new(42, "v1", "constants-A", 3, 2, "ICRS", "Earth").unwrap();
        let mean = Mean::new(7, context).unwrap();
        assert_eq!(mean.checked(&context), Ok(&7));
        for changed in [
            MeanContext {
                epoch: 43,
                ..context
            },
            MeanContext {
                convention: "v2",
                ..context
            },
            MeanContext {
                configuration: "constants-B",
                ..context
            },
            MeanContext {
                perturbations: 1,
                ..context
            },
            MeanContext {
                truncation: 3,
                ..context
            },
            MeanContext {
                frame: "GCRS",
                ..context
            },
            MeanContext {
                center: "Moon",
                ..context
            },
        ] {
            assert_eq!(mean.checked(&changed), Err(ContextError::Mismatch));
        }
        assert!(MeanContext::<_, Theory>::new(0, " ", "x", 0, 0, "f", "c").is_err());
    }
}
