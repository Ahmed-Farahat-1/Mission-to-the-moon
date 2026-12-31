"""Attach to the working STK session. Set MISSION_STK_PID when multiple sessions exist."""
import os, sys, tempfile
from pathlib import Path

from agi.stk12.stkdesktop import STKDesktop
from agi.stk12.stkobjects import astrogator as ag
ROOT=Path(__file__).resolve().parents[1]
SC=ROOT/'scenario'/'Earth_tomoon.sc'
app=STKDesktop.AttachToApplication(int(os.environ['MISSION_STK_PID']) if 'MISSION_STK_PID' in os.environ else None)
r=app.Root
if r.CurrentScenario is None: r.LoadScenario(str(SC))

location=r.ExecuteCommand('GetDirectory / Scenario').Item(0)
if Path(location).resolve()!=SC.parent.resolve(): raise RuntimeError('Attach to the separate working scenario: '+location)
for dim,unit in [('DateFormat','EpSec'),('Distance','km'),('Time','sec'),('Angle','deg')]: r.UnitPreferences.SetCurrentUnit(dim,unit)
sat=r.GetObjectFromPath('Satellite/Satellite1')
moon=r.GetObjectFromPath('Planet/Moon')
drv=sat.Propagator
target=drv.MainSequence.Item(0)
seg=target.Segments
ins,park,tli,tr,ap=[seg.Item(i) for i in range(5)]
def names(x):return [a for a in dir(x) if not a.startswith('_')]
if __name__=='__main__':
 print(location, r.ExecuteCommand('GetSTKVersion /').Item(0))
 for obj in (target,ins,ins.Element,park,park.StoppingConditions.Item(0),tli.Maneuver.AttitudeControl,tr,ap,ap.FinalState):
  print(type(obj).__name__,names(obj))
 for ob in [moon,sat]: print(ob.InstanceName, [x.Name for x in ob.DataProviders])


