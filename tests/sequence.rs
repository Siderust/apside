// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Ordering, terminal progress and transaction boundaries.
#![cfg(feature = "maneuvers")]
use apside::sequence::*;
fn t(x: f64) -> Time<TT> {
    Time::try_from_raw_j2000_seconds_split(Second::new(8e8), Second::new(x)).unwrap()
}
fn burn(id: u64, a: f64, b: f64) -> Action<TT> {
    Action::burn(id, t(a), t(b))
}
fn pulse(id: u64, p: u32) -> Action<TT> {
    Action::impulse(id, t(1.), p)
}
#[test]
fn conflicts() {
    for (actions, error) in [
        (vec![burn(1, 2., 1.)], Conflict::Interval),
        (vec![burn(1, 1., 1.)], Conflict::Interval),
        (vec![burn(1, 0., 1.), pulse(1, 0)], Conflict::Duplicate),
        (vec![burn(1, 0., 2.), pulse(2, 1)], Conflict::Overlap),
        (vec![burn(1, 0., 2.), burn(2, 1., 3.)], Conflict::Overlap),
        (vec![pulse(1, 1), pulse(2, 2)], Conflict::Overlap),
    ] {
        assert_eq!(Plan::new(actions, Policy::Reject).err(), Some(error));
    }
    assert!(Plan::new(vec![pulse(1, 1), pulse(2, 1)], Policy::Priority).is_err());
}
fn schedule() -> Plan<TT> {
    Plan::new(
        vec![pulse(3, 3), burn(4, 1., 2.), pulse(2, 2), burn(1, 0., 1.)],
        Policy::Priority,
    )
    .unwrap()
}
fn done(a: &Action<TT>) -> Receipt<TT> {
    Receipt {
        outcome: Outcome::Complete,
        end: a.stop.unwrap_or(a.start),
        propellant: Kg::new(0.5),
        scalar_delta_v: Speed::new(0.125),
    }
}
#[test]
fn ordered() {
    let plan = schedule();
    for _ in 0..2 {
        let r = plan
            .run(0, |x, a| {
                let mut receipt = done(a);
                if *x == 12 && a.id == 3 {
                    receipt = Receipt {
                        outcome: Outcome::Skipped,
                        ..Receipt::instant(a.start, Kg::zero(), Speed::zero())
                    };
                    return Ok((*x, receipt));
                }
                Ok::<_, ()>((10 * x + a.id, receipt))
            })
            .unwrap();
        assert_eq!(r.state, 124);
        assert_eq!(
            r.reports.iter().map(|r| r.id).collect::<Vec<_>>(),
            [1, 2, 3, 4]
        );
        assert_eq!(r.reports[2].receipt.outcome, Outcome::Skipped);
        assert_eq!(r.reports[1].elapsed, Second::zero());
        assert_eq!(r.reports[3].elapsed, Second::new(1.));
    }
}
#[test]
fn terminal_and_failure() {
    for outcome in [Outcome::Exhausted, Outcome::Terminal] {
        let r = schedule()
            .run(0, |_, a| {
                Ok::<_, ()>((
                    1,
                    Receipt {
                        outcome,
                        end: t(1e-9),
                        ..done(a)
                    },
                ))
            })
            .unwrap();
        assert_eq!(r.reports.len(), 1);
        assert!((r.reports[0].elapsed.value() - 1e-9).abs() < 1e-20);
    }
    let e = schedule()
        .run(0, |x, a| {
            if a.id == 2 {
                Err("dry")
            } else {
                Ok((x + 1, done(a)))
            }
        })
        .unwrap_err();
    assert_eq!(e.id, 2);
    assert_eq!(e.cause, Some("dry"));
    assert_eq!(e.committed.state, 1);
    for bad in [f64::NAN, -1.] {
        let e = schedule()
            .run(0, |_, a| {
                Ok::<_, ()>((
                    1,
                    Receipt {
                        scalar_delta_v: Speed::new(bad),
                        ..done(a)
                    },
                ))
            })
            .unwrap_err();
        assert!(e.cause.is_none());
        assert!(e.committed.reports.is_empty());
    }
}

#[test]
fn no_delivery_at_activation() {
    let p = Plan::new(vec![burn(1, 0., 10.)], Policy::Reject).unwrap();
    for outcome in [Outcome::Exhausted, Outcome::Terminal] {
        for (mass, dv) in [(0., 0.), (1., 0.), (0., 1.)] {
            let result = p.run(0, |_, _| {
                Ok::<_, ()>((
                    1,
                    Receipt {
                        end: t(0.),
                        outcome,
                        propellant: Kg::new(mass),
                        scalar_delta_v: Speed::new(dv),
                    },
                ))
            });
            if mass + dv == 0. {
                assert!(result.is_ok())
            } else {
                assert_eq!(result.unwrap_err().committed.state, 0)
            }
        }
    }
}
