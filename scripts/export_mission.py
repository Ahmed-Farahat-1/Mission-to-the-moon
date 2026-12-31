"""Export states directly from the reopened STK scenario and evaluate osculating elements."""
from design_transfer import *
from datetime import datetime,timedelta
out=ROOT/'data/csv'; logs=ROOT/'data'
def utc(t):return (datetime(2027,1,1)+timedelta(seconds=float(t))).isoformat(timespec='milliseconds')+'Z'
def allsegments(): return [ins,park,tli,tr,ap,drv.MainSequence.Item(1),drv.MainSequence.Item(2)]
def series(o,group,frame,t,fields):
 d=o.DataProviders.Item(group).Group.Item(frame);rows=[]
 for batch in np.array_split(t,max(1,len(t)//1000)):
  z=d.ExecSingleElementsArray(batch.tolist(),fields)
  rows.extend(np.array([z.GetArray(i) for i in range(len(fields))],dtype=float).T)
 return np.array(rows)
def export():
 code=drv.RunMCS2();assert code==0
 segments=allsegments(); events=[];burns=[]
 for s in segments:
  a,b=s.InitialState,s.FinalState
  lines=s.ExecSummary.DataSets.Item(0).GetValues()
  (logs/(s.Name.replace(' ','_')+'_summary.txt')).write_text('\n'.join(i.rstrip() for i in lines),encoding='utf-8')
  e=state(b,'Earth');m=state(b);tt=float(b.Epoch)
  events.append([s.Name,float(a.Epoch),tt,utc(tt),int(s.Properties.LastRunCode),*e,*m])
  if s.Name in [tli.Name,'Lunar Orbit Insertion']:
   delta=state(b,'Earth')[3:]-state(a,'Earth')[3:]
   burns.append([s.Name,tt,utc(tt),*delta,norm(delta)])
 scols=['x_km','y_km','z_km','vx_km_s','vy_km_s','vz_km_s']
 pd.DataFrame(events,columns=['segment','start_s','stop_s','stop_utc','run_code']+[b+'_'+c for b in ['earth','moon'] for c in scols]).to_csv(out/'segment_events.csv',index=False)
 pd.DataFrame(burns,columns=['maneuver','epoch_s','utc','dvx_j2000_km_s','dvy_j2000_km_s','dvz_j2000_km_s','dv_km_s']).to_csv(out/'maneuvers.csv',index=False)
 injection=burns[0][1];arr=burns[1][1];end=events[-1][2]
 t=np.unique(np.round(np.concatenate([np.arange(0,injection-60,15),np.arange(injection-60,injection+60,1),np.arange(injection+60,arr-21600,240),np.arange(arr-21600,arr-120,20),np.arange(arr-120,arr+120,1),np.arange(arr+120,end,30),[injection,arr,end]]),3))
 df=pd.DataFrame({'epoch_s':t,'utc':[utc(a) for a in t]})
 for obj,tag in [(sat,'earth'),(moon,'lunar_ephem')]:
  for typ,cols in [('Position',scols[:3]),('Velocity',scols[3:])]:
   df[[tag+'_'+k for k in cols]]=series(obj,'Cartesian '+typ,'J2000',t,['x','y','z'])
 for col in scols:df['moon_'+col]=df['earth_'+col]-df['lunar_ephem_'+col]
 # A boundary at the resolution of the EpSec display may select either side. Use exact MCS endpoints at impulses.
 for s in [tli,segments[-2],segments[-1]]:
  j=np.argmin(abs(t-float(s.FinalState.Epoch)))
  for frame in ['Earth','Moon']:df.loc[j,[frame.lower()+'_'+c for c in scols]]=state(s.FinalState,frame)
 for tag in ['earth','moon']:
  xyz=df[[tag+'_'+c for c in scols[:3]]].to_numpy();vel=df[[tag+'_'+c for c in scols[3:]]].to_numpy()
  df[tag+'_range_km']=norm(xyz,axis=1);df[tag+'_speed_km_s']=norm(vel,axis=1)
 df['earth_altitude_km']=series(sat,'LLA State','Fixed',np.minimum(t,end-0.001),['Alt'])[:,0]
 df['moon_altitude_km']=df.moon_range_km-1737.4
 assert np.isfinite(df.select_dtypes('number')).all().all()
 df.to_csv(out/'trajectory.csv',index=False,float_format='%.12g')
 l=df[t>=arr].copy();tt=l.epoch_s.to_numpy();xyz=l[['moon_'+c for c in scols[:3]]].to_numpy();vel=l[['moon_'+c for c in scols[3:]]].to_numpy()
 rr=norm(xyz,axis=1);vv=norm(vel,axis=1);H=np.cross(xyz,vel);mu=4902.8003055554
 pt=np.linspace(arr,end,74);pk=np.array([pole(a) for a in pt]);k=np.array([np.interp(tt,pt,pk[:,j]) for j in range(3)]).T;k/=norm(k,axis=1)[:,None]
 energy=vv**2/2-mu/rr;a=-mu/(2*energy);ecc=norm(np.cross(vel,H)/mu-xyz/rr[:,None],axis=1);inc=np.degrees(np.arccos(np.sum(k*H,axis=1)/norm(H,axis=1)))
 stability=pd.DataFrame(dict(epoch_s=tt,utc=l.utc,altitude_km=rr-1737.4,sma_km=a,eccentricity=ecc,inclination_deg=inc,energy_km2_s2=energy,period_min=2*np.pi*np.sqrt(a**3/mu)/60))
 stability.to_csv(out/'lunar_stability.csv',index=False)
 inbound=df[(df.epoch_s>injection)&(df.epoch_s<arr)]; idx=(inbound.moon_range_km-30000).abs().idxmin();row=df.loc[idx];yv=row[['moon_'+c for c in scols]].to_numpy(dtype=float);b,S=bplane(yv,pole(row.epoch_s));ba,Sa=bplane(state(ap.FinalState),pole(arr))
 pd.DataFrame([[label,et,utc(et),norm(yy[:3]),*bb,*ss] for label,et,yy,bb,ss in [('inbound sample',row.epoch_s,yv,b,S),('periselene osculating',arr,state(ap.FinalState),ba,Sa)]],columns=['evaluation','epoch_s','utc','moon_range_km','BdotT_km','BdotR_km','vinf_km_s','incoming_Sx','incoming_Sy','incoming_Sz']).to_csv(out/'bplane.csv',index=False)
 stats=dict(code=int(code),samples=len(df),arrival_utc=utc(arr),end_utc=utc(end),tli_s=injection,arrival_s=arr,end_s=end,tof_days=(arr-injection)/86400,mean_alt=float(np.trapz(l.moon_altitude_km,tt)/(end-arr)),min_alt=float(l.moon_altitude_km.min()),max_alt=float(l.moon_altitude_km.max()),min_earth_alt=float(df.earth_altitude_km.min()),max_e=float(ecc.max()),min_e=float(ecc.min()),min_i=float(inc.min()),max_i=float(inc.max()),max_energy=float(energy.max()),period_min=float(stability.period_min.mean()),dv_tli=burns[0][-1],dv_loi=burns[1][-1],total_dv=sum(z[-1] for z in burns),arrival_alt=norm(state(ap.FinalState)[:3])-1737.4,vinf=ba[2],end_state=state(segments[-1].FinalState).tolist())
 (logs/'validation.json').write_text(json.dumps(stats,indent=2))
 print(stats)
if __name__=='__main__': export()



