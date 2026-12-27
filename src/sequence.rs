// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Forward-only schedules of localized actions, independent of the stepper.
//! Finite burns own [start, stop). Complete the old burn first, then apply
//! impulses in ascending priority order, then start a touching burn. Each
//! callback sees the last committed state, including same-epoch changes.
//! Re-evaluate conditions there and return Skipped if no longer applicable.
//! A run visits each ID at most once. Only a fresh run rearms the plan.
//!
//! ```
//! use apside::{sequence::*,qtty::Second};
//! let t=Time::<TT>::from_raw_j2000_seconds(Second::zero()).unwrap();
//! let plan=Plan::new(vec![Action::impulse(1,t,0)],Policy::Reject).unwrap();
//! let run=plan.run(0,|count,a| Ok::<_,()>(
//! (count+1,Receipt::instant(a.start,Kg::new(0.),Speed::new(0.1))))).unwrap();
//! assert_eq!(run.state,1);
//! ```
use alloc::vec::Vec;
pub use principia::mass::Kg;
pub use qtty::{dynamics::KmPerSeconds as Speed, Second};
pub use tempoch_core::{ContinuousScale, Time, TT};
/// Policy for multiple instantaneous resets. Finite overlaps and impulses
/// strictly inside a burn always require splitting the burn first.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Policy {
    /// Reject coincident impulses.
    Reject,
    /// Explicitly opt into unique priorities, smallest first.
    Priority,
}
/// Stable ID and scheduled boundaries, independent of input order.
#[derive(Clone, Copy, Debug)]
pub struct Action<S: ContinuousScale> {
    /// Key into the caller's maneuver definitions.
    pub id: u64,
    /// Activation epoch.
    pub start: Time<S>,
    /// Exclusive stop for finite burns. None is instantaneous.
    pub stop: Option<Time<S>>,
    /// Ordering for simultaneous impulses.
    pub priority: u32,
}
impl<S: ContinuousScale> Action<S> {
    /// One instantaneous reset.
    pub fn impulse(id: u64, start: Time<S>, priority: u32) -> Self {
        Self {
            id,
            start,
            stop: None,
            priority,
        }
    }
    /// One finite interval. Plan construction validates its extent.
    pub fn burn(id: u64, start: Time<S>, stop: Time<S>) -> Self {
        Self {
            id,
            start,
            stop: Some(stop),
            priority: 0,
        }
    }
}
/// Rejected plan.
#[derive(thiserror::Error, Debug, PartialEq, Eq)]
pub enum Conflict {
    /// IDs cannot be reused.
    #[error("duplicate maneuver identity")]
    Duplicate,
    /// Empty, nonfinite or backward interval.
    #[error("invalid maneuver boundaries")]
    Interval,
    /// Incompatible active spans or ambiguous priority.
    #[error("overlap or simultaneous reset")]
    Overlap,
}
/// Outcome supplied by the mechanical executor.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Outcome {
    /// Reached the planned endpoint.
    Complete,
    /// Condition failed on reevaluation. No active time or delivery.
    Skipped,
    /// Propellant exhausted. Terminate at the supplied actual epoch.
    Exhausted,
    /// Terminal event inside the planned interval.
    Terminal,
}
/// Measured execution. The start is the scheduled localized epoch.
/// Use the integral of thrust acceleration magnitude, never the norm
/// of the net velocity change. A finite burn stopped at activation delivers zero mass and delta-v.
/// Include no coast or gravity terms.
#[derive(Debug, Clone, Copy)]
pub struct Receipt<S: ContinuousScale> {
    /// Actual end of activity, inclusive for reporting.
    pub end: Time<S>,
    /// Nonnegative consumed mass in kg.
    pub propellant: Kg,
    /// Nonnegative integrated scalar delta-v in km/s.
    pub scalar_delta_v: Speed,
    /// Continue only for Complete or Skipped.
    pub outcome: Outcome,
}
impl<S: ContinuousScale> Receipt<S> {
    /// A completed impulse with zero duration.
    pub fn instant(end: Time<S>, propellant: Kg, scalar_delta_v: Speed) -> Self {
        Self {
            end,
            propellant,
            scalar_delta_v,
            outcome: Outcome::Complete,
        }
    }
    fn valid(&self, a: &Action<S>) -> bool {
        let stop = a.stop.unwrap_or(a.start);
        self.propellant.is_finite()
            && self.propellant >= Kg::zero()
            && self.scalar_delta_v.is_finite()
            && self.scalar_delta_v >= Speed::zero()
            && self.end >= a.start
            && self.end <= stop
            && match self.outcome {
                Outcome::Complete => self.end == stop,
                Outcome::Skipped => {
                    self.end == a.start
                        && self.propellant == Kg::zero()
                        && self.scalar_delta_v == Speed::zero()
                }
                Outcome::Terminal | Outcome::Exhausted => {
                    a.stop.is_none()
                        || self.end > a.start
                        || (self.propellant == Kg::zero() && self.scalar_delta_v == Speed::zero())
                }
            }
    }
}
/// Committed action and its active interval.
#[derive(Debug)]
pub struct Report<S: ContinuousScale> {
    /// Stable ID.
    pub id: u64,
    /// Actual start.
    pub start: Time<S>,
    /// Active seconds, excluding coasts.
    pub elapsed: Second,
    /// Measured delivery and end epoch.
    pub receipt: Receipt<S>,
}
/// Final or last committed state and reports in execution order.
#[derive(Debug)]
pub struct Run<S: ContinuousScale, X> {
    /// State at the last committed boundary.
    pub state: X,
    /// Ordered execution trace.
    pub reports: Vec<Report<S>>,
}
/// An action failed before commit. None indicates an invalid receipt.
#[derive(Debug)]
pub struct Failure<S: ContinuousScale, X, E> {
    /// Failed action.
    pub id: u64,
    /// Executor error if present.
    pub cause: Option<E>,
    /// State and history before the failed action.
    pub committed: Run<S, X>,
}
/// Immutable validated sequence.
pub struct Plan<S: ContinuousScale>(Vec<Action<S>>);
impl<S: ContinuousScale> Plan<S> {
    /// Validate the complete schedule before allowing any execution.
    pub fn new(mut actions: Vec<Action<S>>, policy: Policy) -> Result<Self, Conflict> {
        let mut ids = alloc::collections::BTreeSet::new();
        for a in &actions {
            if !ids.insert(a.id) {
                return Err(Conflict::Duplicate);
            }
            let (hi, lo) = a.start.raw_seconds_pair();
            if !hi.is_finite()
                || !lo.is_finite()
                || a.stop
                    .is_some_and(|end| end <= a.start || !(end - a.start).is_finite())
            {
                return Err(Conflict::Interval);
            }
        }
        actions.sort_by(|a, b| {
            a.start
                .partial_cmp(&b.start)
                .expect("finite epochs")
                .then(a.stop.is_some().cmp(&b.stop.is_some()))
                .then(a.priority.cmp(&b.priority))
        });
        for pair in actions.windows(2) {
            let (a, b) = (&pair[0], &pair[1]);
            if a.stop.is_some_and(|end| end > b.start)
                || (a.start == b.start
                    && b.stop.is_none()
                    && (policy == Policy::Reject || a.priority == b.priority))
            {
                return Err(Conflict::Overlap);
            }
        }
        Ok(Self(actions))
    }
    /// Validated execution order, including stop-before-start precedence.
    pub fn actions(&self) -> impl Iterator<Item = &Action<S>> {
        self.0.iter()
    }
    /// Execute each action as an atomic transition. The callback advances
    /// from the previous state to the scheduled start, rechecks guards and
    /// returns a candidate state at the receipt epoch. Keep external effects
    /// out of the callback. Failed transitions retain the last committed state.
    pub fn run<X, E>(
        &self,
        initial: X,
        mut execute: impl FnMut(&X, &Action<S>) -> Result<(X, Receipt<S>), E>,
    ) -> Result<Run<S, X>, Failure<S, X, E>> {
        let mut run = Run {
            state: initial,
            reports: Vec::new(),
        };
        for a in &self.0 {
            let (state, receipt) = match execute(&run.state, a) {
                Ok((x, r)) if r.valid(a) => (x, r),
                err => {
                    return Err(Failure {
                        id: a.id,
                        cause: err.err(),
                        committed: run,
                    })
                }
            };
            let terminal = matches!(receipt.outcome, Outcome::Exhausted | Outcome::Terminal);
            run.state = state;
            run.reports.push(Report {
                id: a.id,
                start: a.start,
                elapsed: receipt.end - a.start,
                receipt,
            });
            if terminal {
                break;
            }
        }
        Ok(run)
    }
}
