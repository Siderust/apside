// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Prescribed attitude switches at localized orbital events. Supply
//! one incoming trajectory sample per event, including dated switches.
//! Rebuild for a different trajectory or to rearm. The shared sequence
//! plan orders coincident jumps by increasing priority when explicitly
//! enabled. All see the same incoming translation. The last jump wins.
//! A slew starts after those jumps. Interruption and overlapping turns
//! are rejected. Only inertial holds have known rest derivatives here.
//! Force consumers must restart at every reported boundary and choose
//! the side before or after the entire coincident group. No interpolation
//! across jumps, autonomous event search or control torque is implied.
use crate::{
    alignment::{point, Law, Pair, State},
    impulsive::{ContinuousScale, DynamicsState, InertialFrame, Time, Trigger},
    sequence::{Action, Conflict, Plan, Policy},
};
use affn::{centers::ReferenceCenter, frames::ReferenceFrame, transform::BasisChange};
use alloc::vec::Vec;
pub use principia::slew::{Limit, Speed};
use principia::{attitude::Provider, pointing::Fixed, slew::Slew, PrincipiaError};
/// Static hold or moving pointing law with primary and roll axes.
pub enum Mode<B: ReferenceFrame, F: InertialFrame> {
    /// Inertial body-to-parent basis.
    Hold(BasisChange<B, F>),
    /// Recompute from the supplied trajectory on each evaluation.
    Track(Law, Pair<B>),
}
impl<B: ReferenceFrame, F: InertialFrame> Mode<B, F> {
    fn at<S: ContinuousScale, C: ReferenceCenter>(
        &self,
        x: &DynamicsState<S, C, F>,
    ) -> Result<State<B, F, S>, PrincipiaError> {
        match self {
            Self::Hold(map) => Fixed(*map).sample(x.epoch),
            Self::Track(l, p) => point(x, x.epoch, Pair(p.0, p.1), *l),
        }
    }
}
/// A bounded rest-to-rest slew. Absence means an instantaneous jump.
pub struct Turn<S: ContinuousScale> {
    /// Exact arrival epoch.
    pub end: Time<S>,
    /// Angular speed limit.
    pub speed: Speed,
    /// Angular acceleration limit.
    pub acceleration: Limit,
}
/// Incoming localized switch and outgoing mode. Slice index is the ID.
pub struct Switch<S: ContinuousScale, C: ReferenceCenter, F: InertialFrame, B: ReferenceFrame> {
    /// Incoming event state.
    pub incoming: DynamicsState<S, C, F>,
    /// Date or directed radius guard.
    pub trigger: Trigger<S>,
    /// Tie breaker for instantaneous changes.
    pub priority: u32,
    /// Mode after this event or turn.
    pub target: Mode<B, F>,
    /// Optional continuous turn between fixed holds.
    pub turn: Option<Turn<S>>,
}
/// Side of all instantaneous changes at the sample epoch.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Side {
    /// Incoming limit.
    Before,
    /// Outgoing limit.
    After,
}
/// Invalid schedule or attitude context.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// Shared scheduling conflict.
    #[error(transparent)]
    Conflict(#[from] Conflict),
    /// Missing event, stale trajectory or wrong origin.
    #[error("invalid switching context")]
    Context,
    /// Infeasible geometry or unavailable derivatives.
    #[error(transparent)]
    Attitude(#[from] PrincipiaError),
}
struct Entry<'a, S: ContinuousScale, B: ReferenceFrame, F: InertialFrame> {
    start: Time<S>,
    target: &'a Mode<B, F>,
    slew: Option<(Time<S>, Slew<B, F, S>)>,
}
/// Validated, repeatable law history.
pub struct Program<'a, S: ContinuousScale, C: ReferenceCenter, F: InertialFrame, B: ReferenceFrame>
{
    initial: &'a Mode<B, F>,
    center: C::Params,
    entries: Vec<Entry<'a, S, B, F>>,
}
impl<'a, S: ContinuousScale, C: ReferenceCenter, F: InertialFrame, B: ReferenceFrame>
    Program<'a, S, C, F, B>
{
    /// Validate the full plan before making it available for sampling.
    pub fn new(
        initial: &'a Mode<B, F>,
        center: C::Params,
        switches: &'a [Switch<S, C, F, B>],
        policy: Policy,
    ) -> Result<Self, Error> {
        let mut actions = Vec::new();
        for (i, event) in switches.iter().enumerate() {
            let x = &event.incoming;
            if x.position.center_params() != &center
                || !event.trigger.matches(x).map_err(|_| Error::Context)?
            {
                return Err(Error::Context);
            }
            actions.push(match &event.turn {
                None => Action::impulse(i as u64, x.epoch, event.priority),
                Some(t) => Action::burn(i as u64, x.epoch, t.end),
            });
        }
        let plan = Plan::new(actions, policy)?;
        let mut entries = Vec::new();
        let mut active = initial;
        let mut previous: Option<&DynamicsState<S, C, F>> = None;
        for a in plan.actions() {
            let event = &switches[a.id as usize];
            let x = &event.incoming;
            if previous.is_some_and(|p| {
                p.epoch == x.epoch
                    && (p.velocity.as_array() != x.velocity.as_array()
                        || p.position.as_array() != x.position.as_array())
            }) {
                return Err(Error::Context);
            }
            previous = Some(x);
            let slew = if let Some(t) = &event.turn {
                let (Mode::Hold(from), Mode::Hold(to)) = (active, &event.target) else {
                    return Err(Error::Context);
                };
                Some((
                    t.end,
                    Slew::new(
                        Fixed(*from).sample(a.start)?,
                        Fixed(*to).sample(t.end)?,
                        t.speed,
                        t.acceleration,
                    )?,
                ))
            } else {
                event.target.at(x)?;
                None
            };
            entries.push(Entry {
                start: a.start,
                target: &event.target,
                slew,
            });
            active = &event.target;
        }
        Ok(Self {
            initial,
            center,
            entries,
        })
    }
    /// Ordered split epochs. Coincident changes can repeat an epoch.
    pub fn boundaries(&self) -> impl Iterator<Item = Time<S>> + '_ {
        self.entries
            .iter()
            .flat_map(|e| core::iter::once(e.start).chain(e.slew.as_ref().map(|t| t.0)))
    }
    /// Evaluate the prescribed law at the exact supplied trajectory epoch.
    pub fn sample(&self, x: &DynamicsState<S, C, F>, side: Side) -> Result<State<B, F, S>, Error> {
        if x.position.center_params() != &self.center || !x.is_finite() {
            return Err(Error::Context);
        }
        let mut active = self.initial;
        for e in &self.entries {
            if x.epoch < e.start || (x.epoch == e.start && side == Side::Before) {
                break;
            }
            if let Some((end, turn)) = &e.slew {
                if x.epoch < *end {
                    return Ok(turn.sample(x.epoch)?);
                }
            }
            active = e.target;
        }
        Ok(active.at(x)?)
    }
}
