"""Refine small altitude margins and bound swept distances between ephemeris samples."""
from export_mission import *
from scipy.signal import find_peaks
from scipy.optimize import minimize_scalar
D=pd.read_csv(out/'trajectory.csv');st=pd.read_csv(out/'lunar_stability.csv');ts=D.epoch_s.to_numpy()
def positions(t):
 p=series(sat,'Cartesian Position','J2000',t,['x','y','z']);m=series(moon,'Cartesian Position','J2000',t,['x','y','z'])
 return norm(p,axis=1)-6378.137,norm(p-m,axis=1)-1737.4
# Distance to enclosing spheres. Bound travel from the nearer time endpoint.
# 12 km/s safely exceeds the recorded speeds in either frame; acceleration allowance 0.012 km/s².
def deficit(alt,t):
 h=np.diff(t)/2
 return np.minimum(alt[:-1],alt[1:])-12*h-.5*.012*h*h
e0=D.earth_range_km.to_numpy()-6378.137;m0=D.moon_altitude_km.to_numpy()
bad=np.where(np.minimum(deficit(e0,ts),deficit(m0,ts))<=0)[0]
# Use 8 s steps in candidate intervals, sufficient for global 12 km/s speed envelope near the Moon.
extra=np.concatenate([np.arange(ts[i]+8,ts[i+1]-.0001,8) for i in bad]) if len(bad) else np.array([])
ee,mm=positions(extra) if len(extra) else ([],[])
t=np.r_[ts,extra];order=np.argsort(t);t=t[order];ee=np.r_[e0,ee][order];mm=np.r_[m0,mm][order]
assert np.all(np.isfinite(ee)) and np.all(np.isfinite(mm))
be=deficit(ee,t);bm=deficit(mm,t);assert be.min()>0 and bm.min()>0
# Refine every local maximum close to the eccentricity limit using fresh STK state samples.
pks=find_peaks(st.eccentricity)[0];pks=pks[st.eccentricity.iloc[pks].to_numpy()>.0040]
probe=np.unique(np.concatenate([st.epoch_s.iloc[i]+np.arange(-35,36) for i in pks]))
def rel(kind):return series(sat,'Cartesian '+kind,'J2000',probe,['x','y','z'])-series(moon,'Cartesian '+kind,'J2000',probe,['x','y','z'])
p=rel('Position');vel=rel('Velocity');ecc=norm(np.cross(vel,np.cross(p,vel))/4902.8003055554-p/norm(p,axis=1)[:,None],axis=1)
pd.DataFrame(dict(epoch_s=probe,utc=[utc(x) for x in probe],eccentricity=ecc)).to_csv(out/'eccentricity_peak_refinement.csv',index=False)
rpt=dict(samples=len(t),refined_intervals=len(bad),minimum_earth_sphere_clearance_bound_km=float(be.min()),minimum_moon_sphere_clearance_bound_km=float(bm.min()),max_recorded_speed_km_s=float(max(D.earth_speed_km_s.max(),D.moon_speed_km_s.max())),speed_allowance_km_s=12,acceleration_allowance_km_s2=.012,refined_peak_e=float(max(ecc.max(),st.eccentricity.max())),peak_epoch_s=float(probe[np.argmax(ecc)]),refined_peak_samples=len(probe))
assert rpt['max_recorded_speed_km_s']<12 and rpt['refined_peak_e']<.005
(logs/'clearance_and_peak_check.json').write_text(json.dumps(rpt,indent=2));print(rpt)

