// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Typed Keplerian orbital elements and Cartesian conversions.
//!
//! ## Scientific scope
//! This module models the classical six-element representation of a two-body
//! conic and its conversion to and from Cartesian state vectors. The formulas
//! assume a point-mass central field.
//!
//! ## Technical scope
//! [`KeplerianElements`] stores typed distances and angles, plus the semantic
//! [`crate::eccentricity::Eccentricity`] newtype. Conversions operate on
//! [`crate::state::CartesianState`] and typed gravitational parameters.
//!
//! ## References
//! - Battin, R. H. (1999). *An Introduction to the Mathematics and Methods of
//!   Astrodynamics*.
//! - Vallado, D. A. (2013). *Fundamentals of Astrodynamics and Applications*.

use core::f64::consts::PI;
use core::marker::PhantomData;

use crate::qtty::angular::Degree;
use crate::qtty::angular::Radians;
use crate::qtty::dynamics::{GravitationalParameter, KmPerSecond};
use crate::qtty::length::{Kilometer, Kilometers};
#[cfg(not(any(feature = "std", test)))]
use crate::qtty::Transcendental;
use affn::cartesian::{Displacement, Position, Velocity};
use affn::centers::ReferenceCenter;
use affn::conic::{ConicOrientation, ConicValidationError, OrientedConic, SemiMajorAxisParam};
use affn::frames::ReferenceFrame;
use affn::ops::Rotation3;

use crate::anomaly::wrap_two_pi_raw;
use crate::eccentricity::Eccentricity;
use crate::geometry;
use crate::state::CartesianState;

pub use crate::eccentricity::ConicRegime;

const EPS: f64 = 1.0e-10;

/// Errors returned by element validation and Cartesian conversion.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
pub enum ConversionError {
    /// Eccentricity is negative, non-finite, or otherwise invalid.
    #[error("invalid eccentricity {0}")]
    InvalidEccentricity(f64),
    /// Inclination is outside `[0, π]` or non-finite.
    #[error("invalid inclination {0}")]
    InvalidInclination(f64),
    /// A named scalar field is not finite.
    #[error("non-finite {field}: {value}")]
    NonFiniteValue {
        /// Field name.
        field: &'static str,
        /// Rejected value.
        value: f64,
    },
    /// The conversion encountered a degenerate geometry.
    #[error("degenerate orbital geometry: {0}")]
    Degenerate(&'static str),
    /// Semi-major axis sign is inconsistent with the eccentricity regime.
    #[error("semi-major axis {sma} km is incoherent with eccentricity {ecc}")]
    IncoherentRegime {
        /// Semi-major axis value.
        sma: f64,
        /// Eccentricity value.
        ecc: f64,
    },
}

/// Classical Keplerian elements relative to center `C` in frame `F`.
/// The caller supplies μ for that center. Changing the center requires a
/// physical transformation of the Cartesian state.
///
/// ```compile_fail,E0308
/// use apside::{affn::{centers::ReferenceCenter, frames::ICRS},
///     elements::KeplerianElements, qtty::dynamics::GravitationalParameter,
///     state::CartesianState};
/// fn relabel<A: ReferenceCenter<Params = ()>, B: ReferenceCenter<Params = ()>>(
///     state: &CartesianState<A, ICRS>, mu: GravitationalParameter,
/// ) -> CartesianState<B, ICRS> {
///     KeplerianElements::from_cartesian(state, mu).unwrap().try_to_cartesian(mu).unwrap()
/// }
/// ```
#[derive(Debug, Clone, Copy)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct KeplerianElements<C: ReferenceCenter, F: ReferenceFrame> {
    /// Semi-major axis in kilometres; negative for hyperbolic trajectories.
    pub semi_major_axis: Kilometers,
    /// Dimensionless eccentricity.
    pub eccentricity: Eccentricity,
    /// Inclination in radians.
    pub inclination: Radians,
    /// Right ascension of ascending node in radians.
    pub raan: Radians,
    /// Argument of periapsis in radians.
    pub arg_periapsis: Radians,
    /// True anomaly in radians.
    pub true_anomaly: Radians,
    _frame: PhantomData<(C, F)>,
}

impl<C: ReferenceCenter, F: ReferenceFrame> KeplerianElements<C, F> {
    /// Creates validated Keplerian elements.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError`] if any field is non-finite, `eccentricity < 0`,
    /// or `inclination ∉ [0, π]`.
    ///
    /// # Examples
    ///
    /// ```
    /// use apside::elements::KeplerianElements;
    /// use apside::Eccentricity;
    /// use apside::qtty::angular::Radians;
    /// use apside::qtty::length::Kilometers;
    ///
    /// #[derive(Debug, Clone, Copy)] struct F; impl apside::affn::frames::ReferenceFrame for F { fn frame_name() -> &'static str { "F" } }
    ///
    /// let el = KeplerianElements::<(), F>::new(
    ///     Kilometers::new(7000.0),
    ///     Eccentricity::new_unchecked(0.01),
    ///     Radians::new(0.5),
    ///     Radians::new(0.0),
    ///     Radians::new(0.0),
    ///     Radians::new(0.0),
    /// ).unwrap();
    /// assert_eq!(el.semi_major_axis.value(), 7000.0);
    /// ```
    pub fn new(
        semi_major_axis: Kilometers,
        eccentricity: Eccentricity,
        inclination: Radians,
        raan: Radians,
        arg_periapsis: Radians,
        true_anomaly: Radians,
    ) -> Result<Self, ConversionError> {
        validate_finite("semi_major_axis", semi_major_axis.value())?;
        validate_finite("eccentricity", eccentricity.value())?;
        validate_finite("inclination", inclination.value())?;
        validate_finite("raan", raan.value())?;
        validate_finite("arg_periapsis", arg_periapsis.value())?;
        validate_finite("true_anomaly", true_anomaly.value())?;
        if eccentricity.value() < 0.0 {
            return Err(ConversionError::InvalidEccentricity(eccentricity.value()));
        }
        if !(0.0..=PI).contains(&inclination.value()) {
            return Err(ConversionError::InvalidInclination(inclination.value()));
        }
        let e = eccentricity.value();
        let a = semi_major_axis.value();
        if e < 1.0 - EPS && a <= 0.0 {
            return Err(ConversionError::IncoherentRegime { sma: a, ecc: e });
        }
        if e > 1.0 + EPS && a >= 0.0 {
            return Err(ConversionError::IncoherentRegime { sma: a, ecc: e });
        }
        Ok(Self {
            semi_major_axis,
            eccentricity,
            inclination,
            raan: Radians::new(wrap_two_pi_raw(raan.value())),
            arg_periapsis: Radians::new(wrap_two_pi_raw(arg_periapsis.value())),
            true_anomaly: Radians::new(wrap_two_pi_raw(true_anomaly.value())),
            _frame: PhantomData,
        })
    }

    /// Projects into affn geometry without storing a second copy of the elements.
    ///
    /// Affn uses a positive semi-major-axis magnitude for both conic families;
    /// Apside uses a negative signed axis for hyperbolas. Affn rejects exactly
    /// parabolic shapes, zero axes and non-finite geometry. Its exact `e == 1`
    /// classification intentionally differs from [`Self::conic_kind`]'s tolerance.
    /// Public mutable fields are revalidated by affn here.
    ///
    /// # Errors
    /// Returns affn's validation error for unrepresentable geometry.
    pub fn to_geometry(
        &self,
    ) -> Result<OrientedConic<SemiMajorAxisParam<Kilometer>, F>, ConicValidationError> {
        let a = self.semi_major_axis.value();
        let e = self.eccentricity.value();
        if (e < 1.0 && a <= 0.0) || (e > 1.0 && a >= 0.0) {
            return Err(ConicValidationError::InvalidSemiMajorAxis);
        }
        Ok(OrientedConic::new(
            SemiMajorAxisParam::try_new(self.semi_major_axis.abs(), self.eccentricity.value())?,
            ConicOrientation::try_new_strict(
                self.inclination.to::<Degree>(),
                self.raan.to::<Degree>(),
                self.arg_periapsis.to::<Degree>(),
            )?,
        ))
    }

    /// Returns the eccentricity-based conic regime.
    #[must_use]
    pub fn conic_kind(&self) -> ConicRegime {
        if self.eccentricity.is_parabolic(EPS) {
            ConicRegime::Parabolic
        } else if self.eccentricity.is_elliptic() {
            ConicRegime::Elliptic
        } else {
            ConicRegime::Hyperbolic
        }
    }

    /// Converts elements to a typed Cartesian state.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError`] if `mu` is non-finite or non-positive,
    /// the semi-latus rectum `p ≤ 0`, the orbit denominator `1 + e cos(ν) ≤ ε`,
    /// or the orbital orientation cannot form a rotation.
    ///
    /// # Examples
    ///
    /// ```
    /// use apside::elements::KeplerianElements;
    /// use apside::Eccentricity;
    /// use apside::qtty::angular::Radians;
    /// use apside::qtty::length::Kilometers;
    /// use apside::qtty::dynamics::GravitationalParameter;
    ///
    /// #[derive(Debug, Clone, Copy)] struct C; impl apside::affn::centers::ReferenceCenter for C { type Params = (); fn center_name() -> &'static str { "C" } }
    /// #[derive(Debug, Clone, Copy)] struct F; impl apside::affn::frames::ReferenceFrame for F { fn frame_name() -> &'static str { "F" } }
    ///
    /// // Circular orbit: radius equals semi-major axis at every true anomaly.
    /// let el = KeplerianElements::<C, F>::new(
    ///     Kilometers::new(7000.0),
    ///     Eccentricity::new_unchecked(0.0),
    ///     Radians::new(0.5),
    ///     Radians::new(0.0),
    ///     Radians::new(0.0),
    ///     Radians::new(0.0),
    /// ).unwrap();
    /// let state = el.try_to_cartesian(GravitationalParameter::new(398600.4418)).unwrap();
    /// let r = state.position();
    /// assert!((r.x().value().hypot(r.y().value()).hypot(r.z().value()) - 7000.0).abs() < 1.0);
    /// ```
    pub fn try_to_cartesian(
        &self,
        mu: GravitationalParameter,
    ) -> Result<CartesianState<C, F>, ConversionError>
    where
        C: ReferenceCenter<Params = ()>,
    {
        let mu_val = mu.value();
        if !mu_val.is_finite() || mu_val <= 0.0 {
            return Err(ConversionError::Degenerate(
                "non-positive or non-finite gravitational parameter",
            ));
        }
        let e = self.eccentricity.value();
        let nu = self.true_anomaly.value();
        let p = self.semi_major_axis * (1.0 - e * e);
        if p.value() <= 0.0 {
            return Err(ConversionError::Degenerate(
                "non-positive semi-latus rectum",
            ));
        }
        let denom = 1.0 + e * nu.cos();
        if denom <= EPS {
            return Err(ConversionError::Degenerate("degenerate orbit denominator"));
        }
        let r = p / denom;
        let root = super::transfer::circular_speed(mu, p);
        let rotation = Rotation3::from_euler_zxz(self.arg_periapsis, self.inclination, self.raan)
            .map_err(|_| ConversionError::Degenerate("invalid orbital orientation"))?;
        let r_ijk = rotation.apply_vec(Displacement::<F, Kilometer>::new(
            r * nu.cos(),
            r * nu.sin(),
            0.0.into(),
        ));
        let v_ijk = rotation.apply_vec(Velocity::<F, KmPerSecond>::new(
            -root * nu.sin(),
            root * (e + nu.cos()),
            0.0.into(),
        ));
        Ok(CartesianState::new(
            Position::<C, F, Kilometer>::new(r_ijk.x(), r_ijk.y(), r_ijk.z()),
            v_ijk,
        ))
    }

    /// Converts a typed Cartesian state into classical Keplerian elements.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError`] for degenerate geometry (zero r, zero h,
    /// parabolic orbit) or non-finite inputs.
    ///
    /// # Examples
    ///
    /// ```
    /// use apside::elements::KeplerianElements;
    /// use apside::state::CartesianState;
    /// use apside::Eccentricity;
    /// use apside::qtty::angular::Radians;
    /// use apside::qtty::length::Kilometers;
    /// use apside::qtty::dynamics::GravitationalParameter;
    /// use apside::affn::cartesian::{Position, Velocity};
    ///
    /// #[derive(Debug, Clone, Copy)] struct C; impl apside::affn::centers::ReferenceCenter for C { type Params = (); fn center_name() -> &'static str { "C" } }
    /// #[derive(Debug, Clone, Copy)] struct F; impl apside::affn::frames::ReferenceFrame for F { fn frame_name() -> &'static str { "F" } }
    ///
    /// let pos = Position::new(7000.0, 0.0, 0.0);
    /// let vel = Velocity::new(0.0, 7.546, 0.0);
    /// let state = CartesianState::<C, F>::new(pos, vel);
    /// let mu = GravitationalParameter::new(398600.4418);
    /// let el = KeplerianElements::<C, F>::from_cartesian(&state, mu).unwrap();
    /// assert!((el.semi_major_axis.value() - 7000.0).abs() < 10.0);
    /// ```
    pub fn from_cartesian(
        state: &CartesianState<C, F>,
        mu: GravitationalParameter,
    ) -> Result<Self, ConversionError> {
        let r = geometry::displacement(state.position());
        let v = *state.velocity();
        validate_finite("mu", mu.value())?;
        if mu.value() <= 0.0 {
            return Err(ConversionError::Degenerate(
                "non-positive gravitational parameter",
            ));
        }
        let rmag = geometry::euclidean_magnitude(&r);
        let vmag = geometry::euclidean_magnitude(&v);
        if rmag.value() <= EPS {
            return Err(ConversionError::Degenerate("zero position"));
        }
        let h = geometry::cross(&r, &v).to_unit::<super::KmSquaredPerSecond>();
        let hmag = geometry::euclidean_magnitude(&h);
        if hmag.value() <= EPS {
            return Err(ConversionError::Degenerate("zero angular momentum"));
        }
        let n = geometry::equatorial_node(&h);
        let nmag = geometry::euclidean_magnitude(&n);
        let e_vec = super::eccentricity_vector(&r, &v, &h, mu);
        let ecc_value = geometry::euclidean_magnitude(&e_vec).value();
        let energy = super::transfer::energy(mu, rmag, vmag);
        if energy.abs().value() <= EPS {
            return Err(ConversionError::Degenerate("parabolic orbit"));
        }
        let a = (-mu / (energy * 2.0)).to::<Kilometer>();
        let inc = (h.z() / hmag).value().clamp(-1.0, 1.0).acos();
        let raan = if nmag.value() > EPS {
            wrap_two_pi_raw(n.y().value().atan2(n.x().value()))
        } else {
            0.0
        };
        let hhat = geometry::unit_vector(&h);
        let argp = if nmag.value() > EPS && ecc_value > EPS {
            wrap_two_pi_raw(
                geometry::dot(&geometry::cross(&n, &e_vec), &hhat)
                    .value()
                    .atan2(geometry::dot(&n, &e_vec).value()),
            )
        } else if ecc_value > EPS {
            // Equatorial orbit: periapsis direction is e_vec projected to the equatorial plane.
            wrap_two_pi_raw(e_vec.y().value().atan2(e_vec.x().value()))
        } else {
            0.0
        };
        let nu = if ecc_value > EPS {
            wrap_two_pi_raw(
                (geometry::dot(&geometry::cross(&e_vec, &r), &hhat).value()
                    / (ecc_value * rmag.value()))
                .atan2(geometry::dot(&e_vec, &r).value() / (ecc_value * rmag.value())),
            )
        } else if nmag.value() > EPS {
            wrap_two_pi_raw(
                (geometry::dot(&geometry::cross(&n, &r), &hhat).value()
                    / (nmag.value() * rmag.value()))
                .atan2(geometry::dot(&n, &r).value() / (nmag.value() * rmag.value())),
            )
        } else {
            wrap_two_pi_raw(r.y().value().atan2(r.x().value()))
        };
        let eccentricity =
            Eccentricity::new(ecc_value).ok_or(ConversionError::InvalidEccentricity(ecc_value))?;
        Self::new(
            a,
            eccentricity,
            Radians::new(inc),
            Radians::new(raan),
            Radians::new(argp),
            Radians::new(nu),
        )
    }
}

fn validate_finite(field: &'static str, value: f64) -> Result<(), ConversionError> {
    if value.is_finite() {
        Ok(())
    } else {
        Err(ConversionError::NonFiniteValue { field, value })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[derive(Debug, Copy, Clone)]
    struct Center;
    impl ReferenceCenter for Center {
        type Params = ();
        fn center_name() -> &'static str {
            "C"
        }
    }
    #[derive(Debug, Copy, Clone)]
    struct Frame;
    impl ReferenceFrame for Frame {
        fn frame_name() -> &'static str {
            "F"
        }
    }

    #[test]
    fn circular_equatorial_case() {
        let state = CartesianState::<Center, Frame>::new(
            Position::new(7000.0, 0.0, 0.0),
            Velocity::new(0.0, (398600.4418_f64 / 7000.0).sqrt(), 0.0),
        );
        let el =
            KeplerianElements::from_cartesian(&state, GravitationalParameter::new(398600.4418))
                .unwrap();
        assert!(el.eccentricity.value() < 1e-12);
        assert!(el.inclination.value().abs() < 1e-12);
        assert!((el.semi_major_axis.value() - 7000.0).abs() < 1e-8);
    }

    #[test]
    fn round_trip_moderate_eccentricity() {
        let el = KeplerianElements::<Center, Frame>::new(
            Kilometers::new(12000.0),
            Eccentricity::new(0.2).unwrap(),
            Radians::new(0.4),
            Radians::new(0.3),
            Radians::new(0.7),
            Radians::new(1.1),
        )
        .unwrap();
        let st = el
            .try_to_cartesian(GravitationalParameter::new(398600.4418))
            .unwrap();
        let back = KeplerianElements::from_cartesian(&st, GravitationalParameter::new(398600.4418))
            .unwrap();
        assert!((back.semi_major_axis.value() - el.semi_major_axis.value()).abs() < 1e-8);
        assert!((back.eccentricity.value() - el.eccentricity.value()).abs() < 1e-12);
    }

    #[test]
    fn new_rejects_negative_eccentricity() {
        let err = KeplerianElements::<Center, Frame>::new(
            Kilometers::new(7000.0),
            Eccentricity::new_unchecked(-0.1),
            Radians::new(0.0),
            Radians::new(0.0),
            Radians::new(0.0),
            Radians::new(0.0),
        );
        assert!(matches!(err, Err(ConversionError::InvalidEccentricity(_))));
    }

    #[test]
    fn new_rejects_inclination_out_of_range() {
        let err = KeplerianElements::<Center, Frame>::new(
            Kilometers::new(7000.0),
            Eccentricity::new_unchecked(0.1),
            Radians::new(PI + 0.1),
            Radians::new(0.0),
            Radians::new(0.0),
            Radians::new(0.0),
        );
        assert!(matches!(err, Err(ConversionError::InvalidInclination(_))));
    }

    #[test]
    fn conic_kind_classifies_parabolic_and_hyperbolic() {
        let parabolic = KeplerianElements::<Center, Frame>::new(
            Kilometers::new(7000.0),
            Eccentricity::new_unchecked(1.0),
            Radians::new(0.0),
            Radians::new(0.0),
            Radians::new(0.0),
            Radians::new(0.0),
        )
        .unwrap();
        assert_eq!(parabolic.conic_kind(), ConicRegime::Parabolic);

        let hyperbolic = KeplerianElements::<Center, Frame>::new(
            Kilometers::new(-40000.0),
            Eccentricity::new_unchecked(1.5),
            Radians::new(0.0),
            Radians::new(0.0),
            Radians::new(0.0),
            Radians::new(0.0),
        )
        .unwrap();
        assert_eq!(hyperbolic.conic_kind(), ConicRegime::Hyperbolic);
    }

    #[test]
    fn from_cartesian_rejects_degenerate_states() {
        let mu = GravitationalParameter::new(398600.4418);
        let zero_position = CartesianState::<Center, Frame>::new(
            Position::<Center, Frame, Kilometer>::new(0.0, 0.0, 0.0),
            Velocity::<Frame, KmPerSecond>::new(0.0, 7.5, 0.0),
        );
        assert!(KeplerianElements::<Center, Frame>::from_cartesian(&zero_position, mu).is_err());

        let zero_angular_momentum = CartesianState::<Center, Frame>::new(
            Position::<Center, Frame, Kilometer>::new(7000.0, 0.0, 0.0),
            Velocity::<Frame, KmPerSecond>::new(7.5, 0.0, 0.0),
        );
        assert!(
            KeplerianElements::<Center, Frame>::from_cartesian(&zero_angular_momentum, mu).is_err()
        );
    }

    #[test]
    fn from_cartesian_equatorial_eccentric_orbit() {
        let mu = GravitationalParameter::new(398600.4418);
        let state = CartesianState::<Center, Frame>::new(
            Position::<Center, Frame, Kilometer>::new(7000.0, 0.0, 0.0),
            Velocity::<Frame, KmPerSecond>::new(0.0, 6.5, 0.0),
        );
        let el = KeplerianElements::<Center, Frame>::from_cartesian(&state, mu);
        assert!(el.is_ok(), "{el:?}");
    }

    #[test]
    fn new_rejects_incoherent_regime_signs() {
        let elliptic = KeplerianElements::<Center, Frame>::new(
            Kilometers::new(-7000.0),
            Eccentricity::new_unchecked(0.5),
            Radians::new(0.0),
            Radians::new(0.0),
            Radians::new(0.0),
            Radians::new(0.0),
        );
        assert!(matches!(
            elliptic,
            Err(ConversionError::IncoherentRegime { .. })
        ));

        let hyperbolic = KeplerianElements::<Center, Frame>::new(
            Kilometers::new(7000.0),
            Eccentricity::new_unchecked(1.5),
            Radians::new(0.0),
            Radians::new(0.0),
            Radians::new(0.0),
            Radians::new(0.0),
        );
        assert!(matches!(
            hyperbolic,
            Err(ConversionError::IncoherentRegime { .. })
        ));
    }

    #[test]
    fn try_to_cartesian_rejects_invalid_mu_and_degenerate_geometry() {
        let el = KeplerianElements::<Center, Frame>::new(
            Kilometers::new(-10000.0),
            Eccentricity::new_unchecked(1.5),
            Radians::new(0.0),
            Radians::new(0.0),
            Radians::new(0.0),
            Radians::new(0.0),
        )
        .unwrap();
        assert!(matches!(
            el.try_to_cartesian(GravitationalParameter::new(-1.0)),
            Err(ConversionError::Degenerate(_))
        ));

        let parabolic = KeplerianElements::<Center, Frame>::new(
            Kilometers::new(7000.0),
            Eccentricity::new_unchecked(1.0),
            Radians::new(0.0),
            Radians::new(0.0),
            Radians::new(0.0),
            Radians::new(0.0),
        )
        .unwrap();
        assert!(matches!(
            parabolic.try_to_cartesian(GravitationalParameter::new(398600.4418)),
            Err(ConversionError::Degenerate(_))
        ));
    }

    #[test]
    fn try_to_cartesian_rejects_non_finite_orientation() {
        let mut elements = KeplerianElements::<Center, Frame>::new(
            Kilometers::new(7000.0),
            Eccentricity::new_unchecked(0.1),
            Radians::new(0.5),
            Radians::new(0.0),
            Radians::new(0.0),
            Radians::new(0.0),
        )
        .unwrap();
        elements.raan = Radians::new(f64::NAN);

        assert!(matches!(
            elements.try_to_cartesian(GravitationalParameter::new(398600.4418)),
            Err(ConversionError::Degenerate("invalid orbital orientation"))
        ));
    }

    #[test]
    fn try_to_cartesian_rejects_degenerate_orbit_denominator() {
        let nu = (-1.0_f64 / 1.5).acos();
        let el = KeplerianElements::<Center, Frame>::new(
            Kilometers::new(-10000.0),
            Eccentricity::new_unchecked(1.5),
            Radians::new(0.0),
            Radians::new(0.0),
            Radians::new(0.0),
            Radians::new(nu),
        )
        .unwrap();
        assert!(el
            .try_to_cartesian(GravitationalParameter::new(398600.4418))
            .is_err());
    }

    #[test]
    fn from_cartesian_rejects_invalid_mu() {
        let state = CartesianState::<Center, Frame>::new(
            Position::<Center, Frame, Kilometer>::new(7000.0, 0.0, 0.0),
            Velocity::<Frame, KmPerSecond>::new(0.0, 7.5, 0.0),
        );
        assert!(KeplerianElements::<Center, Frame>::from_cartesian(
            &state,
            GravitationalParameter::new(-1.0)
        )
        .is_err());
        assert!(matches!(
            KeplerianElements::<Center, Frame>::from_cartesian(
                &state,
                GravitationalParameter::new(f64::NAN)
            ),
            Err(ConversionError::NonFiniteValue { .. })
        ));
    }

    #[test]
    fn from_cartesian_circular_inclined_orbit() {
        let mu = GravitationalParameter::new(398600.4418);
        let r = 7000.0_f64;
        let v_circ = (mu.value() / r).sqrt();
        let vy = v_circ * core::f64::consts::FRAC_1_SQRT_2;
        let vz = v_circ * core::f64::consts::FRAC_1_SQRT_2;
        let state = CartesianState::<Center, Frame>::new(
            Position::<Center, Frame, Kilometer>::new(r, 0.0, 0.0),
            Velocity::<Frame, KmPerSecond>::new(0.0, vy, vz),
        );
        let el = KeplerianElements::<Center, Frame>::from_cartesian(&state, mu);
        assert!(el.is_ok(), "{el:?}");
    }

    #[test]
    fn try_to_cartesian_produces_finite_state() {
        let mu = GravitationalParameter::new(398600.4418);
        let el = KeplerianElements::<Center, Frame>::new(
            Kilometers::new(7000.0),
            Eccentricity::new_unchecked(0.1),
            Radians::new(0.5),
            Radians::new(1.0),
            Radians::new(0.3),
            Radians::new(0.7),
        )
        .unwrap();
        let state = el.try_to_cartesian(mu).unwrap();
        assert!(state.position().x().value().is_finite());
    }
}
