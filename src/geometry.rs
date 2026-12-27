// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Typed Cartesian helpers built on Affn vectors and Qtty units.
//!
//! Affn supplies same-unit vector algebra. Mixed products such as `r × v`
//! keep their Qtty units here so Keplerian conversions do not drop to raw
//! `[f64; 3]` arrays.

use affn::cartesian::{Displacement, Position, Vector};
use affn::centers::ReferenceCenter;
use affn::frames::ReferenceFrame;
use affn::qtty::dimensionless::Ratio;
use affn::qtty::length::Kilometer;
use affn::qtty::unit::{UnitDiv, UnitMul};
#[cfg(not(any(feature = "std", test)))]
use affn::qtty::Real;
use affn::qtty::{Quantity, Unit};

/// Displacement from the reference center to a Cartesian position.
#[inline]
pub(crate) fn displacement<C, F>(position: &Position<C, F, Kilometer>) -> Displacement<F, Kilometer>
where
    C: ReferenceCenter,
    F: ReferenceFrame,
{
    Displacement::from_array(*position.as_array())
}

/// Mixed-unit cross product that preserves the Qtty product unit.
#[inline]
pub(crate) fn cross<F, A, B>(
    left: &Vector<F, A>,
    right: &Vector<F, B>,
) -> Vector<F, <A as UnitMul<B>>::Output>
where
    F: ReferenceFrame,
    A: Unit + UnitMul<B>,
    B: Unit,
    <A as UnitMul<B>>::Output: Unit,
{
    Vector::new(
        left.y() * right.z() - left.z() * right.y(),
        left.z() * right.x() - left.x() * right.z(),
        left.x() * right.y() - left.y() * right.x(),
    )
}

/// Mixed-unit dot product that preserves the Qtty product unit.
#[inline]
pub(crate) fn dot<F, A, B>(
    left: &Vector<F, A>,
    right: &Vector<F, B>,
) -> Quantity<<A as UnitMul<B>>::Output>
where
    F: ReferenceFrame,
    A: Unit + UnitMul<B>,
    B: Unit,
    <A as UnitMul<B>>::Output: Unit,
{
    left.x() * right.x() + left.y() * right.y() + left.z() * right.z()
}

/// Divides every component by a typed quantity.
#[inline]
pub(crate) fn div_quantity<F, N, D>(
    vector: &Vector<F, N>,
    quantity: Quantity<D>,
) -> Vector<F, <N as UnitDiv<D>>::Output>
where
    F: ReferenceFrame,
    N: Unit + UnitDiv<D>,
    D: Unit,
    <N as UnitDiv<D>>::Output: Unit,
{
    Vector::new(
        vector.x() / quantity,
        vector.y() / quantity,
        vector.z() / quantity,
    )
}

/// Euclidean magnitude in the vector's unit.
///
/// Uses `sqrt` of the sum of squared component values. Affn `magnitude` folds
/// `hypot`, and Miri does not keep that fold within the 1e-12 tolerances used
/// by the Keplerian conversion tests.
#[inline]
pub(crate) fn euclidean_magnitude<F, U>(vector: &Vector<F, U>) -> Quantity<U>
where
    F: ReferenceFrame,
    U: Unit,
{
    let components = vector.as_array();
    let x = components[0].value();
    let y = components[1].value();
    let z = components[2].value();
    Quantity::new((x * x + y * y + z * z).sqrt())
}

/// Unit vector of a non-zero typed vector, expressed as a Ratio vector.
#[inline]
pub(crate) fn unit_vector<F, U>(vector: &Vector<F, U>) -> Vector<F, Ratio>
where
    F: ReferenceFrame,
    U: Unit,
{
    *vector / euclidean_magnitude(vector)
}

/// Converts a dimensionless vector to Ratio components.
#[inline]
pub(crate) fn as_ratio<F, U>(vector: &Vector<F, U>) -> Vector<F, Ratio>
where
    F: ReferenceFrame,
    U: Unit<Dim = affn::qtty::Dimensionless>,
{
    Vector::new(
        Quantity::<Ratio>::new(vector.x().value()),
        Quantity::<Ratio>::new(vector.y().value()),
        Quantity::<Ratio>::new(vector.z().value()),
    )
}

/// Equatorial node `k̂ × h` for a specific-angular-momentum vector.
#[inline]
pub(crate) fn equatorial_node<F, U>(momentum: &Vector<F, U>) -> Vector<F, U>
where
    F: ReferenceFrame,
    U: Unit,
{
    Vector::new(-momentum.y(), momentum.x(), Quantity::<U>::zero())
}

/// Builds a dimensionless vector from a basis triple.
#[inline]
pub(crate) fn from_ratio_array<F>(components: [f64; 3]) -> Vector<F, Ratio>
where
    F: ReferenceFrame,
{
    Vector::new(
        Quantity::<Ratio>::new(components[0]),
        Quantity::<Ratio>::new(components[1]),
        Quantity::<Ratio>::new(components[2]),
    )
}
