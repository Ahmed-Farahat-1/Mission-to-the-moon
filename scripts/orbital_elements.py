"""Classical elements from exported J2000 inertial state vectors for both translating origins."""
from pathlib import Path
import numpy as np,pandas as pd
from numpy.linalg import norm
root=Path(__file__).resolve().parents[1];p=root/'data/csv';d=pd.read_csv(p/'trajectory.csv')
out=d[['epoch_s','utc']].copy()
for b,mu in [('earth',398600.4418),('moon',4902.8003055554)]:
 r=d[[b+'_'+a+'_km' for a in 'xyz']].to_numpy();v=d[[b+'_v'+a+'_km_s' for a in 'xyz']].to_numpy()
 rr=norm(r,axis=1);h=np.cross(r,v);hz=h/norm(h,axis=1)[:,None];node=np.cross([0,0,1],hz)
 evec=np.cross(v,h)/mu-r/rr[:,None];ecc=norm(evec,axis=1);energy=norm(v,axis=1)**2/2-mu/rr
 def angle(a,c):return np.degrees(np.arctan2(np.sum(np.cross(a,c)*hz,axis=1),np.sum(a*c,axis=1)))%360
 out[b+'_sma_km']=-mu/(2*energy);out[b+'_ecc']=ecc;out[b+'_inc_j2000_deg']=np.degrees(np.arccos(np.clip(hz[:,2],-1,1)));out[b+'_raan_deg']=np.where(norm(node,axis=1)>1e-9,np.degrees(np.arctan2(node[:,1],node[:,0]))%360,np.nan)
 out[b+'_aop_deg']=np.where((ecc>1e-7)&(norm(node,axis=1)>1e-9),angle(node,evec),np.nan);out[b+'_true_anomaly_deg']=np.where(ecc>1e-7,angle(evec,r),np.nan)
out.to_csv(p/'osculating_elements.csv',index=False,float_format='%.12g')

