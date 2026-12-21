//! Prograde equinoctial chart for instantaneous elliptic states.
//!
//! Following Walker, Ireland & Owens (1985), use the modified equinoctial
//! basis but store semi-major axis a (km) instead of p = a(1-e²).
//! The eccentricity pair is e(cos ϖ, sin ϖ), ϖ = Ω + ω. The inclination
//! pair is tan(i/2)(cos Ω, sin Ω). L = ϖ + true anomaly in [0, 2π).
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
#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Transcendental};
use crate::{
    state::CartesianState,
    vec3::{cross, dot, norm, scale, sub},
};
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

/// Validated elements tied to a center, frame and central gravity parameter.
#[derive(Debug, Clone, Copy)]
pub struct Equinoctial<C: ReferenceCenter<Params = ()>, F: ReferenceFrame> {
    axis: Kilometers,
    eccentricity: [f64; 2],
    inclination: [f64; 2],
    longitude: Radians,
    mu: GravitationalParameter,
    tags: PhantomData<(C, F)>,
}

fn basis([h, k]: [f64; 2]) -> Result<[[f64; 3]; 2], ElementError> {
    let d = 1.0 + h * h + k * k;
    if !d.is_finite() || 2.0 / d <= 1e-12 {
        return Err(ElementError::Retrograde);
    }
    Ok([
        scale([1.0 + h * h - k * k, 2.0 * h * k, -2.0 * k], 1.0 / d),
        scale([2.0 * h * k, 1.0 - h * h + k * k, 2.0 * h], 1.0 / d),
    ])
}

impl<C: ReferenceCenter<Params = ()>, F: ReferenceFrame> Equinoctial<C, F> {
    /// Validate positive a and μ, finite pairs and longitude, and wrap L.
    pub fn new(
        axis: Kilometers,
        eccentricity: [f64; 2],
        inclination: [f64; 2],
        longitude: Radians,
        mu: GravitationalParameter,
    ) -> Result<Self, ElementError> {
        if ![axis.value(), mu.value()]
            .iter()
            .all(|x| x.is_finite() && *x > 0.0)
            || !longitude.value().is_finite()
            || !eccentricity
                .iter()
                .chain(&inclination)
                .all(|x| x.is_finite())
        {
            return Err(ElementError::Invalid);
        }
        let [f, g] = eccentricity;
        if f * f + g * g >= 1.0 {
            return Err(ElementError::NonElliptic);
        }
        basis(inclination)?;
        let angle = crate::anomaly::wrap_two_pi_raw(longitude.value());
        let longitude = Radians::new(if angle == core::f64::consts::TAU {
            0.0
        } else {
            angle
        });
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
    pub fn eccentricity(&self) -> [f64; 2] {
        self.eccentricity
    }
    /// Dimensionless inclination pair.
    pub fn inclination(&self) -> [f64; 2] {
        self.inclination
    }
    /// Wrapped true longitude.
    pub fn longitude(&self) -> Radians {
        self.longitude
    }
    /// Central gravitational parameter.
    pub fn mu(&self) -> GravitationalParameter {
        self.mu
    }

    /// Recover the pole and project the eccentricity and radius vectors.
    /// Reject radial states, invalid scales and unsupported conics.
    pub fn from_cartesian(
        state: &CartesianState<C, F>,
        mu: GravitationalParameter,
    ) -> Result<Self, ElementError> {
        let r = state.position.as_array().map(|x| x.value());
        let v = state.velocity.as_array().map(|x| x.value());
        let radius = norm(r);
        let momentum = cross(r, v);
        let magnitude = norm(momentum);
        if ![radius, magnitude, mu.value()]
            .iter()
            .all(|x| x.is_finite() && *x > 0.0)
        {
            return Err(ElementError::Invalid);
        }
        let pole = scale(momentum, 1.0 / magnitude);
        let d = 1.0 + pole[2];
        if d <= 1e-12 {
            return Err(ElementError::Retrograde);
        }
        let inclination = [-pole[1] / d, pole[0] / d];
        let [x, y] = basis(inclination)?;
        let e = sub(
            scale(cross(v, momentum), 1.0 / mu.value()),
            scale(r, 1.0 / radius),
        );
        let (f, g) = (dot(e, x), dot(e, y));
        let complement = 1.0 - (f * f + g * g);
        if complement <= 0.0 {
            return Err(ElementError::NonElliptic);
        }
        let axis = Kilometers::new(magnitude * magnitude / mu.value() / complement);
        Self::new(
            axis,
            [f, g],
            inclination,
            Radians::new(dot(r, y).atan2(dot(r, x))),
            mu,
        )
    }

    /// Reconstruct position and velocity. Reject overflow or collapsed scales.
    pub fn to_cartesian(&self) -> Result<CartesianState<C, F>, ElementError> {
        let [x, y] = basis(self.inclination)?;
        let [f, g] = self.eccentricity;
        let (s, c) = self.longitude.value().sin_cos();
        let p = self.axis.value() * (1.0 - (f * f + g * g));
        let radius = p / (1.0 + (f * c + g * s));
        let speed = (self.mu.value() / p).sqrt();
        let r = core::array::from_fn::<_, 3, _>(|i| radius * (c * x[i] + s * y[i]));
        let v = core::array::from_fn::<_, 3, _>(|i| speed * ((f + c) * y[i] - (g + s) * x[i]));
        if ![radius, speed, norm(r), norm(v)]
            .iter()
            .all(|x| x.is_finite() && *x > 0.0)
        {
            return Err(ElementError::Invalid);
        }
        Ok(CartesianState::new(
            Position::new(r[0], r[1], r[2]),
            Velocity::new(v[0], v[1], v[2]),
        ))
    }
}
