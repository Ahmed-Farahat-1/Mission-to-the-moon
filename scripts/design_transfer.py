"""Differential shooting with STK 12.1 as the forward dynamics evaluator."""
from stk_session import *
import numpy as np, json,csv
from numpy.linalg import norm
from scipy.optimize import brentq
import pandas as pd
MU=4902.800066
def unit(v): return np.array(v)/norm(v)
def state(s,body='Moon'):
 e=s.GetInFrameName('CentralBody/'+body+' J2000').Element
 return np.array([e.X,e.Y,e.Z,e.Vx,e.Vy,e.Vz])
def pole(t):
 g=r.CentralBodies.Item('Moon').Vgt
 v=g.Vectors.Item('NorthPole').FindInAxes(float(t),g.Axes.Item('J2000')).Vector
 return unit(v.ToArray()[:3])
def lunar(t,kind):
 return np.array(moon.DataProviders.Item('Cartesian '+kind).Group.Item('J2000').ExecSingle(float(t)).DataSets.ToArray()[0][1:4])
def bplane(y,k):
 p,v=y[:3],y[3:];h=np.cross(p,v);E=np.cross(v,h)/MU-unit(p); ecc=norm(E)
 vinf=np.sqrt(max(1e-12,np.dot(v,v)-2*MU/norm(p)))
 P=unit(E); Q=np.cross(unit(h),P)
 S=(P+np.sqrt(max(0,ecc*ecc-1))*Q)/max(1,ecc)
 T=unit(np.cross(S,k)); R=np.cross(S,T); B=np.cross(S,h)/vinf
 return np.array([B@T,B@R,vinf]),S
def apply(x):
 ins.Element.RAAN=float(x[0]%360)
 park.StoppingConditions.Item('Duration').Properties.Trip=float(x[1])
 tli.Maneuver.AttitudeControl.DeltaVMagnitude=float(x[2])
def options():
 target.Action=0
 drv.Options.DrawTrajectoryIn2D=False;drv.Options.DrawTrajectoryIn3D=False
 drv.Options.EnableLogging=False
def design():
 options()
 # During initial shooting, stop the approach at a fixed duration after the 300,000 km crossing.
 # Instead fix the transfer duration and use a short continuation for an unambiguous final state.
 dur=tr.StoppingConditions.Item('Duration') if any(c.Name=='Duration' for c in tr.StoppingConditions) else tr.StoppingConditions.Add('Duration')
 tr.StoppingConditions.Item(0).Active=False
 tof=3.75*86400;dur.Active=True;dur.Properties.Trip=tof
 for c in ap.StoppingConditions: c.Active=c.Name=='Duration'
 ap.StoppingConditions.Item('Duration').Properties.Trip=60
 n=2*np.pi/5309.64;inc=np.radians(28.5);r0=6578.137;mu=398600.4418
 dest=lunar(tof+5300,'Position')+30000*unit(lunar(tof+5300,'Velocity'))
 def el(a):
  e=1-r0/a; M=np.sqrt(mu/a**3)*tof
  E=brentq(lambda E:E-e*np.sin(E)-M,0,2*np.pi)
  return a*(1-e*np.cos(E)),np.arctan2(np.sqrt(1-e*e)*np.sin(E),np.cos(E)-e)
 a=brentq(lambda a:el(a)[0]-norm(dest),195000,380000)
 f=el(a)[1];u=np.arcsin(np.clip(unit(dest)[2]/np.sin(inc),-1,1))
 O=np.arctan2(dest[1],dest[0])-np.arctan2(np.cos(inc)*np.sin(u),np.cos(u))
 x=np.array([np.degrees(O)%360,((u-f)%(2*np.pi))/n+5309.64,np.sqrt(mu*(2/r0-1/a))-np.sqrt(mu/r0)])
 log=[]
 def solve(stage,x,fun,limit=15):
  def val(x,tag):
   apply(x);code=drv.RunMCS2();s=(ap if stage=='periselene' else tr).FinalState;t=float(s.Epoch);y=state(s)
   res=fun(y,t); log.append([stage,tag,*x,t,*res,norm(res),int(code)])
   pd.DataFrame(log,columns=['stage','evaluation','raan_deg','coast_s','tli_km_s','epoch_s','residual_1_km','residual_2_km','residual_3_km','norm_km','MCS_code']).to_csv(ROOT/'data/csv/shooting.csv',index=False)
   return res
  for i in range(limit):
   f=val(x,'iterate');print(stage,i,x,norm(f),f,flush=True)
   if norm(f)<0.025:return x
   step=np.array([.001,.01,.000001]);J=np.array([(val(x+np.eye(3)[j]*step[j],'partial')-f)/step[j] for j in range(3)]).T
   d=np.linalg.lstsq(J,-f,rcond=None)[0]
   for k in range(9):
    z=x+d*0.5**k
    if norm(val(z,'trial'))<norm(f): x=z;break
   else: raise RuntimeError('No descent')
  raise RuntimeError('Iteration limit')
 x=solve('waypoint',x,lambda y,t:y[:3]-30000*unit(lunar(t,'Velocity')))
 def bres(y,t):
  b,_=bplane(y,pole(t));want=np.sqrt(1837.4**2+2*MU*1837.4/b[2]**2)
  return np.array([b[0],b[1]-want,norm(y[:3])-30000])
 x=solve('incoming B-plane',x,bres)
 # Restore original 300,000 km transfer handoff. Require a lunar periapsis.
 tr.StoppingConditions.Item(0).Active=True;dur.Active=False
 for c in ap.StoppingConditions:c.Active=True
 ap.StoppingConditions.Item('Duration').Properties.Trip=6*86400
 aim=float(tr.FinalState.Epoch)+30000/max(.8,norm(state(tr.FinalState)[3:]))
 def peri(y,t):
  p,v=y[:3],y[3:]
  return np.array([norm(p)-1837.4,1837.4*unit(np.cross(p,v))@pole(t),(t-aim)*0.05])
 x=solve('periselene',x,peri)
 s=ap.FinalState;y=state(s)
 assert abs(y[:3]@y[3:]/norm(y[:3]))<0.001
 out=dict(raan_deg=x[0],coast_s=x[1],tli_km_s=x[2],arrival_s=float(s.Epoch),moon_j2000=y.tolist(),pole=pole(float(s.Epoch)).tolist())
 (ROOT/'data/solution.json').write_text(json.dumps(out,indent=2))
 print(out,flush=True)
if __name__=='__main__': design()



