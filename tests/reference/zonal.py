# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 Vallés Puig, Ramon

# Independent J2 fixture. Run with orekit-jpype==13.1.9.1 and a JVM. No data downloads.
import orekit_jpype as o
o.initVM()
from org.orekit.forces.gravity.potential import GravityFieldFactory as G
from org.orekit.propagation.semianalytical.dsst.forces import DSSTZonal
from org.orekit.propagation.semianalytical.dsst import DSSTPropagator
from org.orekit.orbits import EquinoctialOrbit,PositionAngleType
from org.orekit.frames import FramesFactory
from org.orekit.time import AbsoluteDate
from org.orekit.propagation import SpacecraftState
from org.orekit.forces.gravity.potential import TideSystem
from java.util import ArrayList
c=[[1.],[0.],[-0.001]]
s=[[0.],[0.],[0.]]
g=G.getUnnormalizedProvider(6378000.,398600e9,TideSystem.UNKNOWN,c,s)
z=DSSTZonal(g,2,1,5)
models=ArrayList()
models.add(z)
x=EquinoctialOrbit(8e6,.1,0.,.5,0.,.3,PositionAngleType.MEAN,FramesFactory.getGCRF(),AbsoluteDate.J2000_EPOCH,398600e9)
y=DSSTPropagator.computeOsculatingState(SpacecraftState(x),None,models).getOrbit()
print(y.getA()/1000,y.getEquinoctialEx(),y.getEquinoctialEy(),y.getHx(),y.getHy(),y.getLM())
