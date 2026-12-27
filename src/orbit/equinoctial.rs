// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Prograde equinoctial chart for instantaneous elliptic states.
//!
//! Following Walker, Ireland & Owens (1985), use the modified equinoctial
//! basis but store semi-major axis a (km) instead of p = a(1-e²).
//! The eccentricity pair is e(cos ϖ, sin ϖ), ϖ = Ω + ω. The inclination
//! pair is tan(i/2)(cos Ω, sin Ω). The default L = ϖ + true anomaly.
//! Mean longitude λ = ϖ + mean anomaly. Both wrap into [0, 2π).
//! Changing longitude parameterizes the same ellipse at the same instant.
//! Averaging perturbations is a separate, theory-specific operation.
//! Projecting directly onto the basis avoids choosing a node or periapsis
//! at circular and equatorial limits. Use an inertial F relative to C,
//! with μ in km³/s² at the same instant. No epoch evolution is performed.
//! Reject 1 + cos i ≤ 1e-12 where the inverse chart is ill-conditioned.
//! Round trips lose precision near this cutoff and as e approaches one.
//!
//! ```compile_fail
//! use apside::{equinoctial::Equinoctial, affn::frames::{ICRS, ECEF}};
//! fn wrong(x: Equinoctial<(), ICRS>) -> Equinoctial<(), ECEF> { x }
//! ```
use crate::qtty::{angular::Radians, dynamics::GravitationalParameter, length::Kilometers};
#[cfg(not(any(feature = "std", test)))]
use crate::qtty::{Real, Transcendental};
use crate::{
    anomaly::{
        mean_from_true, true_from_mean, AnomalyError, AnomalyOptions, MeanAnomaly, TrueAnomaly,
    },
    Eccentricity,
};
use crate::{geometry, state::CartesianState};
use affn::{
    cartesian::{Position, Velocity},
    centers::ReferenceCenter,
    frames::ReferenceFrame,
};
use core::marker::PhantomData;

/// Invalid elliptic coordinates or an unrepresentable state.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
pub enum ElementError {
    /// Invalid scale, non-finite arithmetic or singular Cartesian input.
    #[error("invalid state or gravitational parameter")]
    Invalid,
    /// Eccentricity must be below one.
    #[error("expected an ellipse")]
    NonElliptic,
    /// The prograde chart does not resolve the retrograde pole.
    #[error("retrograde chart singularity")]
    Retrograde,
}

/// True longitude convention, L = ϖ + ν.
#[derive(Debug, Clone, Copy)]
pub struct TrueLongitude;

/// Mean longitude convention, λ = ϖ + M.
#[derive(Debug, Clone, Copy)]
pub struct MeanLongitude;

/// Dimensionless [e cos ϖ, e sin ϖ]. Orbit construction checks e < 1.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EccentricityVector(pub [f64; 2]);

/// Dimensionless [tan(i/2) cos Ω, tan(i/2) sin Ω]. Orbit construction checks the pole.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct InclinationVector(pub [f64; 2]);

/// Validated elements tied to a center, frame and central gravity parameter.
#[derive(Debug, Clone, Copy)]
pub struct Equinoctial<C: ReferenceCenter<Params = ()>, F: ReferenceFrame, L = TrueLongitude> {
    axis: Kilometers,
    eccentricity: EccentricityVector,
    inclination: InclinationVector,
    longitude: Radians,
    mu: GravitationalParameter,
    tags: PhantomData<(C, F, L)>,
}

pub(crate) fn basis([h, k]: [f64; 2]) -> Result<[[f64; 3]; 2], ElementError> {
    let d = 1.0 + h * h + k * k;
    if !d.is_finite() || 2.0 / d <= 1e-12 {
        return Err(ElementError::Retrograde);
    }
    Ok([
        [(1.0 + h * h - k * k) / d, (2.0 * h * k) / d, (-2.0 * k) / d],
        [(2.0 * h * k) / d, (1.0 - h * h + k * k) / d, (2.0 * h) / d],
    ])
}

impl<C: ReferenceCenter<Params = ()>, F: ReferenceFrame, L> Equinoctial<C, F, L> {
    /// Validate positive a and μ, finite pairs and longitude, and wrap L.
    fn validated(
        axis: Kilometers,
        eccentricity: EccentricityVector,
        inclination: InclinationVector,
        longitude: Radians,
        mu: GravitationalParameter,
    ) -> Result<Self, ElementError> {
        if ![axis.value(), mu.value()]
            .iter()
            .all(|x| x.is_finite() && *x > 0.0)
            || !longitude.value().is_finite()
            || !eccentricity
                .0
                .iter()
                .chain(&inclination.0)
                .all(|x| x.is_finite())
        {
            return Err(ElementError::Invalid);
        }
        let [f, g] = eccentricity.0;
        if f * f + g * g >= 1.0 {
            return Err(ElementError::NonElliptic);
        }
        basis(inclination.0)?;
        let longitude = wrapped(longitude.value());
        Ok(Self {
            axis,
            eccentricity,
            inclination,
            longitude,
            mu,
            tags: PhantomData,
        })
    }
    /// Semi-major axis in km.
    pub fn semi_major_axis(&self) -> Kilometers {
        self.axis
    }
    /// Dimensionless eccentricity pair.
    pub fn eccentricity(&self) -> EccentricityVector {
        self.eccentricity
    }
    /// Dimensionless inclination pair.
    pub fn inclination(&self) -> InclinationVector {
        self.inclination
    }
    /// Wrapped longitude in the convention selected by L.
    pub fn longitude(&self) -> Radians {
        self.longitude
    }
    /// Central gravitational parameter.
    pub fn mu(&self) -> GravitationalParameter {
        self.mu
    }

    fn periapsis(&self) -> (f64, Eccentricity) {
        let [f, g] = self.eccentricity.0;
        // The circular limit uses the same longitude in both conventions.
        let e = (f * f + g * g).sqrt();
        let varpi = if e == 0.0 { 0.0 } else { g.atan2(f) };
        (varpi, Eccentricity::new_unchecked(e))
    }
    fn with_longitude<T>(&self, angle: f64) -> Equinoctial<C, F, T> {
        Equinoctial {
            axis: self.axis,
            eccentricity: self.eccentricity,
            inclination: self.inclination,
            longitude: wrapped(angle),
            mu: self.mu,
            tags: PhantomData,
        }
    }
}
fn wrapped(value: f64) -> Radians {
    let angle = crate::anomaly::wrap_two_pi_raw(value);
    Radians::new(if angle == core::f64::consts::TAU {
        0.0
    } else {
        angle
    })
}

impl<C: ReferenceCenter<Params = ()>, F: ReferenceFrame> Equinoctial<C, F, MeanLongitude> {
    /// Validate positive a and μ, finite pairs and longitude, and wrap λ.
    pub fn from_mean_longitude(
        axis: Kilometers,
        eccentricity: EccentricityVector,
        inclination: InclinationVector,
        longitude: Radians,
        mu: GravitationalParameter,
    ) -> Result<Self, ElementError> {
        Self::validated(axis, eccentricity, inclination, longitude, mu)
    }
    /// Solve elliptic Kepler's equation for M = λ − ϖ using the supplied
    /// solver policy. Propagate convergence and input errors.
    pub fn to_true_longitude(
        &self,
        options: AnomalyOptions,
    ) -> Result<Equinoctial<C, F>, AnomalyError> {
        let (varpi, e) = self.periapsis();
        let mut m = self.longitude.value() - varpi;
        if m > core::f64::consts::PI {
            m -= core::f64::consts::TAU;
        }
        // dM/dν has its minimum at periapsis. Tighten the residual
        // there, retaining a roundoff floor at larger mean anomalies.
        let gap = 1. - e.value();
        let scale = gap * (gap / (1. + e.value())).sqrt();
        let tol = options
            .tol()
            .min((options.tol() * scale).max(4. * f64::EPSILON * m.abs()));
        let nu = true_from_mean(
            MeanAnomaly::from_value(m),
            e,
            AnomalyOptions::try_new(options.max_iter(), tol)?,
        )?;
        Ok(self.with_longitude(varpi + nu.value()))
    }
}

impl<C: ReferenceCenter<Params = ()>, F: ReferenceFrame> Equinoctial<C, F> {
    /// Validate positive a and μ, finite pairs and longitude, and wrap L.
    ///
    /// ```compile_fail,E0308
    /// use apside::{affn::frames::ICRS, equinoctial::*};
    /// fn swapped(x: Equinoctial<(), ICRS>) {
    ///     let _ = Equinoctial::<(), ICRS>::new(x.semi_major_axis(),
    ///         x.inclination(), x.eccentricity(), x.longitude(), x.mu());
    /// }
    /// ```
    pub fn new(
        axis: Kilometers,
        eccentricity: EccentricityVector,
        inclination: InclinationVector,
        longitude: Radians,
        mu: GravitationalParameter,
    ) -> Result<Self, ElementError> {
        Self::validated(axis, eccentricity, inclination, longitude, mu)
    }
    /// Convert ν = L − ϖ to eccentric anomaly E, then M = E − e sin E.
    /// This changes the angular coordinate only.
    ///
    /// ```compile_fail,E0308
    /// use apside::{affn::frames::ICRS,equinoctial::{Equinoctial,MeanLongitude}};
    /// fn wrong(x:Equinoctial<(),ICRS,MeanLongitude>)->Equinoctial<(),ICRS>{x}
    /// ```
    pub fn to_mean_longitude(&self) -> Equinoctial<C, F, MeanLongitude> {
        let (varpi, e) = self.periapsis();
        let m = mean_from_true(TrueAnomaly::from_value(self.longitude.value() - varpi), e);
        self.with_longitude(varpi + m.value())
    }
    /// Recover the pole and project the eccentricity and radius vectors.
    /// Reject radial states, invalid scales and unsupported conics.
    pub fn from_cartesian(
        state: &CartesianState<C, F>,
        mu: GravitationalParameter,
    ) -> Result<Self, ElementError> {
        let r = geometry::displacement(&state.position);
        let v = state.velocity;
        let radius = geometry::euclidean_magnitude(&r);
        let momentum = geometry::cross(&r, &v).to_unit::<super::KmSquaredPerSecond>();
        let magnitude = geometry::euclidean_magnitude(&momentum);
        if ![radius.value(), magnitude.value(), mu.value()]
            .iter()
            .all(|x| x.is_finite() && *x > 0.0)
        {
            return Err(ElementError::Invalid);
        }
        let pole = geometry::unit_vector(&momentum);
        let d = 1.0 + pole.z().value();
        if d <= 1e-12 {
            return Err(ElementError::Retrograde);
        }
        let inclination = [-pole.y().value() / d, pole.x().value() / d];
        let [x, y] = basis(inclination)?;
        let x = geometry::from_ratio_array::<F>(x);
        let y = geometry::from_ratio_array::<F>(y);
        let e = super::eccentricity_vector(&r, &v, &momentum, mu);
        let (f, g) = (e.dot(&x).value(), e.dot(&y).value());
        let complement = 1.0 - (f * f + g * g);
        if complement <= 0.0 {
            return Err(ElementError::NonElliptic);
        }
        let axis = (magnitude * magnitude / mu / complement).to::<crate::qtty::length::Kilometer>();
        Self::new(
            axis,
            EccentricityVector([f, g]),
            InclinationVector(inclination),
            Radians::new(
                geometry::dot(&r, &y)
                    .value()
                    .atan2(geometry::dot(&r, &x).value()),
            ),
            mu,
        )
    }

    /// Reconstruct position and velocity. Reject overflow or collapsed scales.
    pub fn to_cartesian(&self) -> Result<CartesianState<C, F>, ElementError> {
        let [x, y] = basis(self.inclination.0)?;
        let [f, g] = self.eccentricity.0;
        let (s, c) = self.longitude.value().sin_cos();
        let p = self.axis * (1.0 - (f * f + g * g));
        let radius = p / (1.0 + (f * c + g * s));
        let speed = super::transfer::circular_speed(self.mu, p);
        let position = Position::new(
            radius * (c * x[0] + s * y[0]),
            radius * (c * x[1] + s * y[1]),
            radius * (c * x[2] + s * y[2]),
        );
        let velocity = Velocity::new(
            speed * ((f + c) * y[0] - (g + s) * x[0]),
            speed * ((f + c) * y[1] - (g + s) * x[1]),
            speed * ((f + c) * y[2] - (g + s) * x[2]),
        );
        if ![
            radius.value(),
            speed.value(),
            position.distance().value(),
            geometry::euclidean_magnitude(&velocity).value(),
        ]
        .iter()
        .all(|x| x.is_finite() && *x > 0.0)
        {
            return Err(ElementError::Invalid);
        }
        Ok(CartesianState::new(position, velocity))
    }
}
