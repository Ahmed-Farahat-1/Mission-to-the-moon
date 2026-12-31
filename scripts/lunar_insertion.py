"""Append the physical lunar insertion and a 72 h propagation to the saved transfer."""
from design_transfer import *
from agi.stk12.utilities.colors import Color
def insert():
 sol=json.loads((ROOT/'data/solution.json').read_text());apply([sol['raan_deg'],sol['coast_s'],sol['tli_km_s']])
 target.Action=0
 tr.StoppingConditions.Item(0).Active=True;tr.StoppingConditions.Item('Duration').Active=False
 for c in ap.StoppingConditions:c.Active=True
 ap.StoppingConditions.Item('Duration').Properties.Trip=6*86400
 assert drv.RunMCS2()==0
 y=state(ap.FinalState);k=pole(float(ap.FinalState.Epoch));rad=unit(y[:3]);u=unit(k-rad*(rad@k))
 if u@y[3:]<0:u=-u
 dv=u*np.sqrt(4902.8003055554/norm(y[:3]))-y[3:]
 assert 1836<norm(y[:3])<1839 and abs(rad@y[3:])<.001
 def get_or_insert(kind,name):
  for s in drv.MainSequence:
   if s.Name==name:return s
  return drv.MainSequence.Insert(kind,name,'-')
 loi=get_or_insert(2,'Lunar Orbit Insertion');loi.Maneuver.SetAttitudeControlType(4)
 ctrl=loi.Maneuver.AttitudeControl;ctrl.ThrustAxesName='CentralBody/Moon J2000';ctrl.AssignCartesian(*map(float,1000*dv));loi.Maneuver.UpdateMass=False
 final=get_or_insert(5,'Final Lunar Polar Orbit');final.PropagatorName='Moon HPOP Default v10'
 final.StoppingConditions.Item('Duration').Properties.Trip=3*86400
 for s,col in [(ins,(208,208,208)),(park,(208,208,208)),(tli,(255,255,255)),(tr,(219,48,48)),(ap,(219,48,48)),(loi,(255,255,255)),(final,(245,245,245))]:s.Properties.Color=Color.FromRGB(*col)
 final.Properties.DisplayCoordinateSystem='CentralBody/Moon Inertial'
 drv.Options.EnableTrajectorySegmentColors=True; drv.Options.GenerateEphemeris=True
 drv.Options.DrawTrajectoryIn2D=True;drv.Options.DrawTrajectoryIn3D=True
 code=drv.RunMCS2();print('MCS',code,'LOI',dv,'final',state(final.FinalState), 'duration',float(final.FinalState.Epoch)-float(loi.FinalState.Epoch))
 assert code==0 and abs(float(final.FinalState.Epoch)-float(loi.FinalState.Epoch)-259200)<.02
 assert norm(state(loi.FinalState)[3:]-u*np.sqrt(4902.8003055554/norm(y[:3])))<1e-5
 r.SaveScenario()
if __name__=='__main__':insert()


