//! Instantaneous free-vector impulses in a caller-supplied inertial frame.
//!
//! Right-handed axes follow Principia (Vallado §3.3). RTN uses radial,
//! transverse and orbit normal W = unit(r × v). VNC uses velocity T, W,
//! and T × W. TNW uses T, W × T and W. Thus transverse and velocity
//! differ for nonzero radial speed. Components are evaluated on the
//! explicitly selected side of the impulse at the supplied event epoch.
//! A post-event state must already be known. This is a free vector
//! rotation without transport terms or an implicit post-event solve.
//! The [Orekit LOF conventions](https://javadoc.io/static/org.orekit/orekit/12.2.1/org/orekit/frames/LOFType.html) give the same TNW axis ordering.
//!
//! ```compile_fail
//! use apside::{affn::{frames::ICRS,centers::NoCenter},maneuver::EventState};
//! fn wrong(s: EventState<'_, (), ICRS>) -> EventState<'_, NoCenter, ICRS> {s}
//! ```
//!
//! ```compile_fail
//! use apside::{affn::{frames::{ICRS,ECEF},cartesian::Direction},maneuver::impulse,qtty::dynamics::KmPerSeconds};
//! fn wrong(d: Direction<ECEF>) { impulse::<ICRS>(d,KmPerSeconds::new(1.)).unwrap(); }
//! ```
use crate::{
    qtty::dynamics::{KmPerSecond, KmPerSeconds},
    state::CartesianState,
};
use affn::{
    cartesian::{Direction, Velocity},
    centers::ReferenceCenter,
    frames::ReferenceFrame,
    ops::Rotation3,
};

/// Local basis used for a maneuver.
#[derive(Debug, Clone, Copy)]
pub enum Axes {
    /// Radial, transverse, orbit normal.
    Rtn,
    /// Velocity, orbit normal, co-normal.
    Vnc,
    /// Velocity, in-plane left normal, orbit normal.
    Tnw,
}

/// Select the state at the event, expressed relative to C in inertial F.
pub enum EventState<'a, C: ReferenceCenter, F: ReferenceFrame> {
    /// Immediately before the impulse.
    Before(&'a CartesianState<C, F>),
    /// Immediately after the impulse.
    After(&'a CartesianState<C, F>),
}

/// Direction resolution failed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum ManeuverError {
    /// Invalid axis, magnitude or singular local basis.
    #[error("invalid maneuver geometry or magnitude")]
    Invalid,
    /// Missing attitude or an attitude evaluated at a different epoch.
    #[error("attitude unavailable at event epoch")]
    Unavailable,
}

// Principia 0.7 uses an older Affn. Its array API retains the caller's
// axes and units. Keep the legacy frame marker private to this boundary.
#[derive(Debug, Clone, Copy)]
struct Components<F>(core::marker::PhantomData<F>);
impl<F: ReferenceFrame> legacy_affn::frames::ReferenceFrame for Components<F> {
    fn frame_name() -> &'static str {
        F::frame_name()
    }
}

impl<C: ReferenceCenter, F: ReferenceFrame> EventState<'_, C, F> {
    /// Resolve nonzero, finite local direction ratios into inertial F.
    /// Principia rejects radii ≤ 1e-9 km and zero angular momentum.
    /// VNC and TNW additionally require speed above 1e-9 km/s.
    /// Reject a numerically non-orthogonal basis through Affn.
    pub fn resolve(&self, axes: Axes, ratios: [f64; 3]) -> Result<Direction<F>, ManeuverError> {
        let state = match self {
            Self::Before(s) | Self::After(s) => s,
        };
        let r = state.position.as_array().map(|x| x.value());
        let v = state.velocity.as_array().map(|x| x.value());
        let rows = match axes {
            Axes::Rtn => *principia::rtn_from_raw_km_km_s::<Components<F>>(r, v)
                .map_err(|_| ManeuverError::Invalid)?
                .dcm
                .as_array(),
            Axes::Vnc | Axes::Tnw => {
                let frame = principia::vnc_from_raw_km_km_s::<Components<F>>(r, v)
                    .map_err(|_| ManeuverError::Invalid)?;
                let [t, w, c] = *frame.dcm.as_array();
                if matches!(axes, Axes::Tnw) {
                    [t, c.map(|x| -x), w]
                } else {
                    [t, w, c]
                }
            }
        };
        let rotation = Rotation3::try_from_matrix(rows).map_err(|_| ManeuverError::Invalid)?;
        Direction::from_array(rotation.transpose().apply_array(ratios))
            .map_err(|_| ManeuverError::Invalid)
    }
}

/// Apply a nonnegative finite speed in km/s along a resolved direction in F.
pub fn impulse<F: ReferenceFrame>(
    direction: Direction<F>,
    speed: KmPerSeconds,
) -> Result<Velocity<F, KmPerSecond>, ManeuverError> {
    if !speed.value().is_finite() || speed.value() < 0. {
        return Err(ManeuverError::Invalid);
    }
    let [x, y, z] = direction.as_array().map(|x| x * speed.value());
    Ok(Velocity::new(x, y, z))
}

/// Resolve a body axis with an explicit caller-supplied attitude operation.
/// E identifies an exact epoch and scale. The provider maps B to F and
/// returns the actual sample epoch, or None outside its validity domain.
/// This adapter only requests a direction, without angular derivatives.
pub fn body_direction<B: ReferenceFrame, F: ReferenceFrame, E: Eq>(
    direction: Direction<B>,
    epoch: &E,
    provider: impl FnOnce(&E, Direction<B>) -> Option<(E, Direction<F>)>,
) -> Result<Direction<F>, ManeuverError> {
    match provider(epoch, direction) {
        Some((actual, resolved)) if actual == *epoch => Ok(resolved),
        _ => Err(ManeuverError::Unavailable),
    }
}
