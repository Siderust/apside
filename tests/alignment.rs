// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Independent Orekit 13.1.9 LOFType.rotationFromInertial(PVCoordinates)
//! rows for the inclined eccentric sample. Compare unit axes to 2e-14
//! to allow roundoff in normalization and quaternion conversion.
#![cfg(feature = "maneuvers")]
use apside::{
    affn::{cartesian::*, frames::ICRS},
    alignment::*,
    qtty::Second,
};
fn axes() -> Pair<RTN> {
    Pair(
        Direction::new(1., 0., 0.).unwrap(),
        Direction::new(0., 1., 0.).unwrap(),
    )
}
#[test]
fn orekit() {
    let t = Time::<TT>::from_raw_j2000_seconds(Second::zero()).unwrap();
    let mut s = DynamicsState::<TT, (), ICRS>::new(
        t,
        Position::new(2000., -3000., 6000.),
        Velocity::new(5., 4., -2.),
    );
    let r = [0.2857142857142858, -0.4285714285714286, 0.8571428571428572];
    let tr = [
        0.8701109590936624,
        0.4908318230784763,
        -0.044621074825315965,
    ];
    let w = [-0.40158967342784413, 0.7585582720303724, 0.5131423604911343];
    let v = [0.7453559924999298, 0.596284793999944, -0.2981423969999719];
    let n = [-0.5321373682053929, 0.2627428255514128, -0.8048577694106567];
    for (law, x, y) in [
        (Law::Rtn, r, tr),
        (Law::Tnw, v, n),
        (Law::Vnc, v, w),
        (Law::Velocity, v, w),
        (Law::LvlhCcsds, tr, w.map(|a| -a)),
        (Law::Lvlh, tr.map(|a| -a), w),
        (Law::Center, r.map(|a| -a), tr),
    ] {
        let a = point(&s, t, axes(), law).unwrap();
        assert!(a.acceleration().is_none() && require_rate(&a).is_err());
        for (axis, row) in [(axes().0, x), (axes().1, y)] {
            for (u, b) in a
                .basis()
                .apply_direction(axis)
                .as_array()
                .into_iter()
                .zip(row)
            {
                assert!((u - b).abs() < 2e-14, "{law:?}");
            }
        }
    }
    assert!(point(&s, t + Second::new(1e-9), axes(), Law::Center).is_err());
    assert!(point(&s, t, Pair(axes().0, axes().0), Law::Velocity).is_err());
    s.position = Position::new(7000., 0., 0.);
    s.velocity = Velocity::new(0., 7.5, 0.);
    let b = point(&s, t, Pair(axes().1, axes().0), Law::Center).unwrap();
    assert_eq!(
        b.basis().apply_direction(axes().1).as_array(),
        [-1., 0., 0.]
    );
    s.velocity = Velocity::new(1., 0., 0.);
    assert!(point(&s, t, axes(), Law::Center).is_err());
}
