// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Analytic transfer and invariant helpers for two-body motion.
//!
//! ## Scientific scope
//! This module provides textbook two-body helpers such as Hohmann transfer
//! estimates, vis-viva speed, escape speed, and the classical energy and
//! angular-momentum invariants.
//!
//! Prefer [`try_orbital_period`], [`try_hohmann_delta_v`], [`try_vis_viva_speed`]
//! and [`try_escape_speed`] for external inputs. The unchecked variants
//! assume valid inputs and representable intermediate quantities.
//!
//! ## Technical scope
//! Public functions consume typed states and typed quantities. Returned orbital
//! invariants use [`apside::qtty::dynamics`](crate::qtty::dynamics) aliases for specific energy and
//! specific angular momentum.
//!
//! ## References
//! - Hohmann, W. (1925). *Die Erreichbarkeit der Himmelskörper*.
//! - Vallado, D. A. (2013). *Fundamentals of Astrodynamics and Applications*.

use crate::qtty::dynamics::{
    GravitationalParameter, KmPerSecond, KmPerSeconds, KmSquaredPerSecond,
    KmSquaredPerSecondSquared, SpecificAngularMomentum, SpecificOrbitalEnergy,
};
use crate::qtty::length::Kilometers;
use crate::qtty::Second;
use crate::qtty::{dimensionless::Ratio, time::Second as SecondUnit, Prod, Quantity};
use affn::centers::ReferenceCenter;
use affn::frames::ReferenceFrame;

use crate::geometry;
use crate::problem::KeplerProblem;
use crate::state::CartesianState;

/// Errors returned by fallible transfer helpers.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
pub enum TransferError {
    /// Gravitational parameter is not strictly positive or not finite.
    #[error("invalid gravitational parameter: {0}")]
    InvalidGravitationalParameter(f64),
    /// A radius argument is not strictly positive or not finite.
    #[error("invalid {0} radius: {1}")]
    InvalidRadius(&'static str, f64),
    /// Semi-major axis is not strictly positive or not finite.
    #[error("invalid semi-major axis: {0}")]
    InvalidSemiMajorAxis(f64),
    /// Computation produced a non-finite result.
    #[error("non-finite result")]
    NonFiniteResult,
    /// A positive period or transfer time underflowed to zero.
    #[error("orbital time underflow")]
    TimeUnderflow,
}

/// Result of an ideal coplanar Hohmann transfer between circular orbits.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HohmannResult {
    /// Departure impulse magnitude in km/s.
    pub dv_departure: KmPerSeconds,
    /// Arrival circularization impulse magnitude in km/s.
    pub dv_arrival: KmPerSeconds,
    /// Sum of departure and arrival impulse magnitudes in km/s.
    pub total: KmPerSeconds,
    /// Half-period of the transfer ellipse in seconds.
    pub transfer_time: Second,
}

/// Returns the elliptic orbital period, or `None` on any [`try_orbital_period`] error.
///
/// # Examples
///
/// ```
/// use apside::problem::KeplerProblem;
/// use apside::transfer::orbital_period;
/// use apside::qtty::dynamics::GravitationalParameter;
/// use apside::qtty::length::Kilometers;
///
/// #[derive(Debug, Clone, Copy)] struct C; impl apside::affn::centers::ReferenceCenter for C { type Params = (); fn center_name() -> &'static str { "C" } }
/// #[derive(Debug, Clone, Copy)] struct F; impl apside::affn::frames::ReferenceFrame for F { fn frame_name() -> &'static str { "F" } }
///
/// let mu = GravitationalParameter::new(398600.4418);
/// let p = KeplerProblem::<C, F>::new(mu);
/// let t = orbital_period(&p, Kilometers::new(6678.0)).unwrap();
/// assert!((t.value() - 5431.0).abs() < 10.0);
/// ```
#[must_use]
pub fn orbital_period<C: ReferenceCenter, F: ReferenceFrame>(
    problem: &KeplerProblem<C, F>,
    semi_major_axis: Kilometers,
) -> Option<Second> {
    try_orbital_period(problem, semi_major_axis).ok()
}

fn period(mu: GravitationalParameter, a: Kilometers) -> Second {
    (a * a * a / mu).to::<Prod<SecondUnit, SecondUnit>>().sqrt() * core::f64::consts::TAU
}

pub(super) fn circular_speed(mu: GravitationalParameter, radius: Kilometers) -> KmPerSeconds {
    (mu / radius).to::<Prod<KmPerSecond, KmPerSecond>>().sqrt()
}

pub(super) fn energy(
    mu: GravitationalParameter,
    radius: Kilometers,
    speed: KmPerSeconds,
) -> SpecificOrbitalEnergy {
    (speed * 0.5 * speed).to::<KmSquaredPerSecondSquared>()
        - (mu / radius).to::<KmSquaredPerSecondSquared>()
}

/// Computes specific orbital energy `ε = v²/2 - μ/r` in km²/s².
///
/// # Examples
///
/// ```
/// use apside::transfer::specific_orbital_energy;
/// use apside::state::CartesianState;
/// use apside::qtty::dynamics::{GravitationalParameter, KmPerSecond};
/// use apside::qtty::length::Kilometer;
/// use apside::affn::cartesian::{Position, Velocity};
///
/// #[derive(Debug, Clone, Copy)] struct C; impl apside::affn::centers::ReferenceCenter for C { type Params = (); fn center_name() -> &'static str { "C" } }
/// #[derive(Debug, Clone, Copy)] struct F; impl apside::affn::frames::ReferenceFrame for F { fn frame_name() -> &'static str { "F" } }
///
/// let pos = Position::new(6678.0, 0.0, 0.0);
/// let vel = Velocity::new(0.0, 7.72, 0.0);
/// let state = CartesianState::<C, F>::new(pos, vel);
/// let mu = GravitationalParameter::new(398600.4418);
/// let e = specific_orbital_energy(&state, mu);
/// assert!(e.value() < 0.0); // bound orbit
/// ```
#[must_use]
pub fn specific_orbital_energy<C: ReferenceCenter, F: ReferenceFrame>(
    state: &CartesianState<C, F>,
    mu: GravitationalParameter,
) -> SpecificOrbitalEnergy {
    let radius = geometry::euclidean_magnitude(&geometry::displacement(state.position()));
    let speed = geometry::euclidean_magnitude(state.velocity());
    energy(mu, radius, speed)
}

/// Computes specific angular momentum magnitude `|r × v|` in km²/s.
///
/// # Examples
///
/// ```
/// use apside::transfer::specific_angular_momentum;
/// use apside::state::CartesianState;
/// use apside::affn::cartesian::{Position, Velocity};
///
/// #[derive(Debug, Clone, Copy)] struct C; impl apside::affn::centers::ReferenceCenter for C { type Params = (); fn center_name() -> &'static str { "C" } }
/// #[derive(Debug, Clone, Copy)] struct F; impl apside::affn::frames::ReferenceFrame for F { fn frame_name() -> &'static str { "F" } }
///
/// let pos = Position::new(6678.0, 0.0, 0.0);
/// let vel = Velocity::new(0.0, 7.72, 0.0);
/// let state = CartesianState::<C, F>::new(pos, vel);
/// let h = specific_angular_momentum(&state);
/// assert!((h.value() - 6678.0 * 7.72).abs() < 0.01);
/// ```
#[must_use]
pub fn specific_angular_momentum<C: ReferenceCenter, F: ReferenceFrame>(
    state: &CartesianState<C, F>,
) -> SpecificAngularMomentum {
    let momentum = geometry::cross(&geometry::displacement(state.position()), state.velocity())
        .to_unit::<KmSquaredPerSecond>();
    geometry::euclidean_magnitude(&momentum)
}

/// Computes ideal Hohmann transfer impulses between coplanar circular orbits.
///
/// # Examples
///
/// ```
/// use apside::transfer::hohmann_delta_v;
/// use apside::qtty::dynamics::GravitationalParameter;
/// use apside::qtty::length::Kilometers;
///
/// let mu = GravitationalParameter::new(398600.4418);
/// let h = hohmann_delta_v(mu, Kilometers::new(6678.0), Kilometers::new(42164.0));
/// assert!((h.total.value() - 3.91).abs() < 0.1);
/// ```
#[must_use]
pub fn hohmann_delta_v(
    mu: GravitationalParameter,
    r1: Kilometers,
    r2: Kilometers,
) -> HohmannResult {
    let a = (r1 + r2) * 0.5;
    let dv_departure = (vis_viva_speed(mu, r1, a) - circular_speed(mu, r1)).abs();
    let dv_arrival = (circular_speed(mu, r2) - vis_viva_speed(mu, r2, a)).abs();
    HohmannResult {
        dv_departure,
        dv_arrival,
        total: dv_departure + dv_arrival,
        transfer_time: period(mu, a) * 0.5,
    }
}

/// Computes vis-viva speed `sqrt(μ(2/r - 1/a))` in km/s.
///
/// # Examples
///
/// ```
/// use apside::transfer::vis_viva_speed;
/// use apside::qtty::dynamics::GravitationalParameter;
/// use apside::qtty::length::Kilometers;
///
/// let mu = GravitationalParameter::new(398600.4418);
/// let v = vis_viva_speed(mu, Kilometers::new(6678.0), Kilometers::new(6678.0));
/// assert!((v.value() - 7.726).abs() < 0.01);
/// ```
#[must_use]
pub fn vis_viva_speed(mu: GravitationalParameter, r: Kilometers, a: Kilometers) -> KmPerSeconds {
    (mu * (Quantity::<Ratio>::new(2.0) / r - Quantity::<Ratio>::new(1.0) / a))
        .to::<Prod<KmPerSecond, KmPerSecond>>()
        .sqrt()
}

/// Computes two-body escape speed `sqrt(2μ/r)` in km/s.
///
/// # Examples
///
/// ```
/// use apside::transfer::{escape_speed, vis_viva_speed};
/// use apside::qtty::dynamics::GravitationalParameter;
/// use apside::qtty::length::Kilometers;
///
/// let mu = GravitationalParameter::new(398600.4418);
/// let r = Kilometers::new(6678.0);
/// let v_esc = escape_speed(mu, r);
/// assert!(v_esc.value() > vis_viva_speed(mu, r, r).value());
/// ```
#[must_use]
pub fn escape_speed(mu: GravitationalParameter, r: Kilometers) -> KmPerSeconds {
    circular_speed(mu * 2.0, r)
}

/// Fallible version of [`orbital_period`].
///
/// # Errors
///
/// Returns [`TransferError`] if `mu ≤ 0`, `a ≤ 0`, or the period is non-finite or underflows.
///
/// # Examples
///
/// ```
/// use apside::problem::KeplerProblem;
/// use apside::transfer::try_orbital_period;
/// use apside::qtty::dynamics::GravitationalParameter;
/// use apside::qtty::length::Kilometers;
///
/// #[derive(Debug, Clone, Copy)] struct C; impl apside::affn::centers::ReferenceCenter for C { type Params = (); fn center_name() -> &'static str { "C" } }
/// #[derive(Debug, Clone, Copy)] struct F; impl apside::affn::frames::ReferenceFrame for F { fn frame_name() -> &'static str { "F" } }
///
/// let p = KeplerProblem::<C, F>::new(GravitationalParameter::new(398600.4418));
/// let t = try_orbital_period(&p, Kilometers::new(7000.0)).unwrap();
/// assert!((t.value() - 5840.0).abs() < 200.0);
/// ```
pub fn try_orbital_period<C: ReferenceCenter, F: ReferenceFrame>(
    problem: &KeplerProblem<C, F>,
    semi_major_axis: Kilometers,
) -> Result<Second, TransferError> {
    let mu = problem.mu().value();
    if !mu.is_finite() || mu <= 0.0 {
        return Err(TransferError::InvalidGravitationalParameter(mu));
    }
    let a = semi_major_axis.value();
    if !a.is_finite() || a <= 0.0 {
        return Err(TransferError::InvalidSemiMajorAxis(a));
    }
    let t = period(problem.mu(), semi_major_axis);
    if t.value() == 0.0 {
        return Err(TransferError::TimeUnderflow);
    }
    if !t.value().is_finite() {
        return Err(TransferError::NonFiniteResult);
    }
    Ok(t)
}

/// Fallible version of [`hohmann_delta_v`].
///
/// # Errors
///
/// Returns [`TransferError`] for invalid inputs, non-finite results or time underflow.
///
/// # Examples
///
/// ```
/// use apside::transfer::try_hohmann_delta_v;
/// use apside::qtty::dynamics::GravitationalParameter;
/// use apside::qtty::length::Kilometers;
///
/// let h = try_hohmann_delta_v(
///     GravitationalParameter::new(398600.4418),
///     Kilometers::new(6678.0),
///     Kilometers::new(42164.0),
/// ).unwrap();
/// assert!((h.total.value() - 3.91).abs() < 0.1);
/// ```
pub fn try_hohmann_delta_v(
    mu: GravitationalParameter,
    r1: Kilometers,
    r2: Kilometers,
) -> Result<HohmannResult, TransferError> {
    let mu_val = mu.value();
    if !mu_val.is_finite() || mu_val <= 0.0 {
        return Err(TransferError::InvalidGravitationalParameter(mu_val));
    }
    let r1_val = r1.value();
    if !r1_val.is_finite() || r1_val <= 0.0 {
        return Err(TransferError::InvalidRadius("r1", r1_val));
    }
    let r2_val = r2.value();
    if !r2_val.is_finite() || r2_val <= 0.0 {
        return Err(TransferError::InvalidRadius("r2", r2_val));
    }
    let result = hohmann_delta_v(mu, r1, r2);
    if !result.total.value().is_finite() || !result.transfer_time.value().is_finite() {
        return Err(TransferError::NonFiniteResult);
    }
    if result.transfer_time.value() == 0.0 {
        return Err(TransferError::TimeUnderflow);
    }
    Ok(result)
}

/// Fallible version of [`vis_viva_speed`].
///
/// # Errors
///
/// Returns [`TransferError`] for invalid μ or radius, zero or non-finite axis, or non-finite speed.
///
/// # Examples
///
/// ```
/// use apside::transfer::try_vis_viva_speed;
/// use apside::qtty::dynamics::GravitationalParameter;
/// use apside::qtty::length::Kilometers;
///
/// let v = try_vis_viva_speed(
///     GravitationalParameter::new(398600.4418),
///     Kilometers::new(7000.0),
///     Kilometers::new(7000.0),
/// ).unwrap();
/// assert!((v.value() - 7.546).abs() < 0.01);
/// ```
pub fn try_vis_viva_speed(
    mu: GravitationalParameter,
    r: Kilometers,
    a: Kilometers,
) -> Result<KmPerSeconds, TransferError> {
    let mu_val = mu.value();
    if !mu_val.is_finite() || mu_val <= 0.0 {
        return Err(TransferError::InvalidGravitationalParameter(mu_val));
    }
    let r_val = r.value();
    if !r_val.is_finite() || r_val <= 0.0 {
        return Err(TransferError::InvalidRadius("r", r_val));
    }
    let a_val = a.value();
    if !a_val.is_finite() || a_val == 0.0 {
        return Err(TransferError::InvalidSemiMajorAxis(a_val));
    }
    let v = vis_viva_speed(mu, r, a);
    if !v.value().is_finite() {
        return Err(TransferError::NonFiniteResult);
    }
    Ok(v)
}

/// Fallible version of [`escape_speed`].
///
/// # Errors
///
/// Returns [`TransferError`] if inputs are non-positive or the result is not finite.
///
/// # Examples
///
/// ```
/// use apside::transfer::try_escape_speed;
/// use apside::qtty::dynamics::GravitationalParameter;
/// use apside::qtty::length::Kilometers;
///
/// let v = try_escape_speed(
///     GravitationalParameter::new(398600.4418),
///     Kilometers::new(6378.0),
/// ).unwrap();
/// assert!((v.value() - 11.18).abs() < 0.1);
/// ```
pub fn try_escape_speed(
    mu: GravitationalParameter,
    r: Kilometers,
) -> Result<KmPerSeconds, TransferError> {
    let mu_val = mu.value();
    if !mu_val.is_finite() || mu_val <= 0.0 {
        return Err(TransferError::InvalidGravitationalParameter(mu_val));
    }
    let r_val = r.value();
    if !r_val.is_finite() || r_val <= 0.0 {
        return Err(TransferError::InvalidRadius("r", r_val));
    }
    let v = escape_speed(mu, r);
    if !v.value().is_finite() {
        return Err(TransferError::NonFiniteResult);
    }
    Ok(v)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::qtty::dynamics::KmPerSecond;
    use crate::qtty::length::Kilometer;
    use affn::cartesian::{Position, Velocity};

    #[derive(Debug, Copy, Clone)]
    struct C;
    impl ReferenceCenter for C {
        type Params = ();
        fn center_name() -> &'static str {
            "C"
        }
    }
    #[derive(Debug, Copy, Clone)]
    struct F;
    impl ReferenceFrame for F {
        fn frame_name() -> &'static str {
            "F"
        }
    }

    #[test]
    fn checked_times_reject_underflow() {
        let r = Kilometers::new(1e-120);
        let mu = GravitationalParameter::new(1.);
        let problem = KeplerProblem::<C, F>::new(mu);
        assert_eq!(
            try_orbital_period(&problem, r),
            Err(TransferError::TimeUnderflow)
        );
        assert_eq!(orbital_period(&problem, r), None);
        assert_eq!(
            try_hohmann_delta_v(mu, r, r),
            Err(TransferError::TimeUnderflow)
        );
    }

    #[test]
    fn hohmann_rejects_unrepresentable_time_with_finite_impulses() {
        let r = Kilometers::new(1e110);
        let mu = GravitationalParameter::new(1.);
        assert!(hohmann_delta_v(mu, r, r).total.value().is_finite());
        assert_eq!(
            try_hohmann_delta_v(mu, r, r),
            Err(TransferError::NonFiniteResult)
        );
    }

    #[test]
    fn hohmann_matches_analytic_apsis_speeds_in_both_directions() {
        // μ = 1 km³/s², apsides 1 and 3 km imply a = 2 km, h² = 3/2 km⁴/s².
        // Compare h/r with circular speeds, allowing for floating-point roundoff.
        let mu = GravitationalParameter::new(1.);
        let (r1, r2) = (Kilometers::new(1.), Kilometers::new(3.));
        let out = try_hohmann_delta_v(mu, r1, r2).unwrap();
        let back = try_hohmann_delta_v(mu, r2, r1).unwrap();
        let h = 1.5_f64.sqrt();
        assert!((out.dv_departure.value() - (h - 1.)).abs() < 1e-14);
        assert!((out.dv_arrival.value() - (1. / 3_f64.sqrt() - h / 3.)).abs() < 1e-14);
        assert!((out.transfer_time.value() - core::f64::consts::TAU * 2_f64.sqrt()).abs() < 1e-13);
        assert_eq!(out.dv_departure, back.dv_arrival);
        assert_eq!(out.dv_arrival, back.dv_departure);
        assert_eq!(out.transfer_time, back.transfer_time);
    }

    #[test]
    fn helper_values_are_reasonable() {
        let mu = GravitationalParameter::new(398600.4418);
        let h = hohmann_delta_v(mu, Kilometers::new(6678.0), Kilometers::new(42164.0));
        assert!((h.total.value() - 3.91).abs() < 0.2);
        assert!((escape_speed(mu, Kilometers::new(6378.0)).value() - 11.18).abs() < 0.1);
        assert!(
            (vis_viva_speed(mu, Kilometers::new(7000.0), Kilometers::new(7000.0)).value() - 7.546)
                .abs()
                < 0.01
        );
    }

    #[test]
    fn invariants_compute() {
        let s = CartesianState::<C, F>::new(
            Position::<C, F, Kilometer>::new(7000.0, 0.0, 0.0),
            Velocity::<F, KmPerSecond>::new(0.0, 7.5, 0.0),
        );
        assert!(
            specific_orbital_energy(&s, GravitationalParameter::new(398600.4418)).value() < 0.0
        );
        assert!((specific_angular_momentum(&s).value() - 52500.0).abs() < 1e-12);
    }

    #[test]
    fn specific_orbital_energy_and_period() {
        let mu = GravitationalParameter::new(398600.4418);
        let problem = KeplerProblem::<C, F>::new(mu);
        let state = CartesianState::<C, F>::new(
            Position::<C, F, Kilometer>::new(7000.0, 0.0, 0.0),
            Velocity::<F, KmPerSecond>::new(0.0, 7.546, 0.0),
        );

        assert!(specific_orbital_energy(&state, mu).value() < 0.0);
        assert!(specific_angular_momentum(&state).value() > 0.0);

        let t = orbital_period(&problem, Kilometers::new(7000.0)).unwrap();
        assert!((t.value() - 5840.0).abs() < 200.0);
    }

    #[test]
    fn orbital_period_negative_sma_returns_none() {
        let problem = KeplerProblem::<C, F>::new(GravitationalParameter::new(398600.4418));
        assert!(orbital_period(&problem, Kilometers::new(-7000.0)).is_none());
    }

    #[test]
    fn try_orbital_period_validates_inputs() {
        let problem = KeplerProblem::<C, F>::new(GravitationalParameter::new(398600.4418));
        let t = try_orbital_period(&problem, Kilometers::new(7000.0)).unwrap();
        assert!((t.value() - 5840.0).abs() < 200.0);
        assert!(matches!(
            try_orbital_period(&problem, Kilometers::new(0.0)),
            Err(TransferError::InvalidSemiMajorAxis(_))
        ));
        assert!(matches!(
            try_orbital_period(&problem, Kilometers::new(-7000.0)),
            Err(TransferError::InvalidSemiMajorAxis(_))
        ));
    }

    #[test]
    fn try_hohmann_delta_v_validates_inputs() {
        let mu = GravitationalParameter::new(398600.4418);
        let result =
            try_hohmann_delta_v(mu, Kilometers::new(6678.0), Kilometers::new(42164.0)).unwrap();
        assert!((result.total.value() - 3.91).abs() < 0.3);

        assert!(matches!(
            try_hohmann_delta_v(
                GravitationalParameter::new(-1.0),
                Kilometers::new(6678.0),
                Kilometers::new(42164.0)
            ),
            Err(TransferError::InvalidGravitationalParameter(_))
        ));
        assert!(matches!(
            try_hohmann_delta_v(
                GravitationalParameter::new(0.0),
                Kilometers::new(6678.0),
                Kilometers::new(42164.0)
            ),
            Err(TransferError::InvalidGravitationalParameter(_))
        ));
        assert!(matches!(
            try_hohmann_delta_v(mu, Kilometers::new(0.0), Kilometers::new(42164.0)),
            Err(TransferError::InvalidRadius(_, _))
        ));
        assert!(matches!(
            try_hohmann_delta_v(mu, Kilometers::new(-6678.0), Kilometers::new(42164.0)),
            Err(TransferError::InvalidRadius(_, _))
        ));
        assert!(matches!(
            try_hohmann_delta_v(mu, Kilometers::new(6678.0), Kilometers::new(-1.0)),
            Err(TransferError::InvalidRadius(_, _))
        ));
    }

    #[test]
    fn try_vis_viva_speed_validates_inputs() {
        let mu = GravitationalParameter::new(398600.4418);
        let v = try_vis_viva_speed(mu, Kilometers::new(7000.0), Kilometers::new(7000.0)).unwrap();
        assert!((v.value() - 7.546).abs() < 0.05);

        assert!(matches!(
            try_vis_viva_speed(
                GravitationalParameter::new(-1.0),
                Kilometers::new(7000.0),
                Kilometers::new(7000.0)
            ),
            Err(TransferError::InvalidGravitationalParameter(_))
        ));
        assert!(matches!(
            try_vis_viva_speed(mu, Kilometers::new(0.0), Kilometers::new(7000.0)),
            Err(TransferError::InvalidRadius(_, _))
        ));
        assert!(matches!(
            try_vis_viva_speed(mu, Kilometers::new(7000.0), Kilometers::new(0.0)),
            Err(TransferError::InvalidSemiMajorAxis(_))
        ));
    }

    #[test]
    fn try_escape_speed_validates_inputs() {
        let mu = GravitationalParameter::new(398600.4418);
        let v = try_escape_speed(mu, Kilometers::new(6378.0)).unwrap();
        assert!((v.value() - 11.18).abs() < 0.1);

        assert!(matches!(
            try_escape_speed(GravitationalParameter::new(0.0), Kilometers::new(6378.0)),
            Err(TransferError::InvalidGravitationalParameter(_))
        ));
        assert!(matches!(
            try_escape_speed(mu, Kilometers::new(-1.0)),
            Err(TransferError::InvalidRadius(_, _))
        ));
        assert!(matches!(
            try_escape_speed(
                GravitationalParameter::new(f64::NAN),
                Kilometers::new(6378.0)
            ),
            Err(TransferError::InvalidGravitationalParameter(_))
        ));
    }
}
