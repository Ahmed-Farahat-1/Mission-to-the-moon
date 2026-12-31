"""Analytical reference, archived failure analysis and publication figures from exported STK states."""
from pathlib import Path
import json,re
import numpy as np,pandas as pd
from numpy.linalg import norm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
ROOT=Path(__file__).resolve().parents[1];C=ROOT/'data/csv';G=ROOT/'figures/plots';A=ROOT/'data/csv';L=ROOT/'data'
d=pd.read_csv(C/'trajectory.csv');st=pd.read_csv(C/'lunar_stability.csv');ev=pd.read_csv(C/'segment_events.csv');bu=pd.read_csv(C/'maneuvers.csv');bp=pd.read_csv(C/'bplane.csv')
v=json.loads((L/'validation.json').read_text());sol=json.loads((L/'solution.json').read_text());shoot=pd.read_csv(C/'shooting.csv')
mu=398600.4418;r1=6578.137;r2=384400.;a=(r1+r2)/2;e=(r2-r1)/(r2+r1)
vc=np.sqrt(mu/r1);vp=np.sqrt(mu*(2/r1-1/a));tof=np.pi*np.sqrt(a**3/mu);phase=180-np.degrees(np.sqrt(mu/r2**3)*tof)
def unit(x):return x/norm(x)
def vec(tab,p,speed=False):
 cols=['vx_km_s','vy_km_s','vz_km_s'] if speed else ['x_km','y_km','z_km']
 return tab[[p+'_'+c for c in cols]].to_numpy(float)
t=d.epoch_s.to_numpy();ti=v['tli_s'];ta=v['arrival_s'];ie=np.argmin(abs(t-ti));ia=np.argmin(abs(t-ta))
P=vec(d,'earth');M=vec(d,'lunar_ephem');U=vec(d,'moon');Vel=vec(d,'earth',True)
rad,along=unit(P[ie]),unit(Vel[ie]);normal=unit(np.cross(rad,along));along=np.cross(normal,rad);E=np.column_stack((rad,along))
P2=P@E;M2=M@E;U2=np.column_stack((U[:,0],U[:,2]))
phase3=np.degrees(np.arccos(unit(M[ie])@rad))
energy=norm(Vel[ie])**2/2-mu/norm(P[ie]);sma=-mu/(2*energy)
ecc=norm(np.cross(Vel[ie],np.cross(P[ie],Vel[ie]))/mu-rad)
period=2*np.pi*np.sqrt(r1**3/mu);circle=2*np.pi*norm(P[0])/norm(Vel[0])
ref=[('Earth GM','km3/s2',mu),('Parking radius','km',r1),('Reference lunar distance','km',r2),('Transfer semimajor axis','km',a),('Transfer eccentricity','1',e),('Perigee radius','km',r1),('Apogee radius','km',r2),('Specific energy','km2/s2',-mu/(2*a)),('Circular speed','km/s',vc),('Parking period','s',period),('Transfer perigee speed','km/s',vp),('TLI impulse','km/s',vp-vc),('Transfer duration','day',tof/86400),('Departure phase angle','deg',phase)]
pd.DataFrame(ref,columns=['parameter','unit','value']).to_csv(A/'analytical_reference.csv',index=False)
comparison=[('Parking speed','km/s',vc,norm(Vel[0])),('Parking period','s',period,circle),('TLI impulse','km/s',vp-vc,v['dv_tli']),('Flight time','day',tof/86400,v['tof_days']),('Departure phase angle','deg',phase,phase3),('Post-TLI osculating SMA','km',a,sma),('Post-TLI osculating eccentricity','1',e,ecc),('Post-TLI specific energy','km2/s2',-mu/(2*a),energy)]
cp=pd.DataFrame(comparison,columns=['parameter','unit','analytical','numerical']);cp['difference']=cp.numerical-cp.analytical;cp['relative_percent']=100*cp.difference/cp.analytical;cp.to_csv(C/'comparison.csv',index=False)
old=(ROOT/'data/Satellite1_Log.txt').read_text();hist=[]
for n,block in re.findall(r'Iteration =\s*(\d+)(.*?)(?=Iteration =|\Z)',old,re.S):
 block=block.split('Step final values:')[-1]
 def first(p):return float(re.search(p+r'\s+([-\d.]+)',block).group(1))
 hist.append([int(n),first('InitialState.Keplerian.RAAN'),first('Duration.TripValue'),first('Delta_Declination'),first('Delta_Right_Asc')])
hist=pd.DataFrame([[0,0,5309.64,-12.586370060502,-39.893062548475]]+hist,columns=['iteration','raan_deg','coast_s','delta_dec_deg','delta_ra_deg']);hist.to_csv(L/'original_dc_iterations.csv',index=False)
plt.rcParams.update({'font.size':11,'axes.titlesize':14,'axes.labelcolor':'#252525','axes.edgecolor':'#888888','axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'figure.facecolor':'white','svg.fonttype':'none','axes.axisbelow':True})
blue='#626262';orange='#b62222';green='#161616';purple='#801414';gray='#909090';ink='#181818'
def fig(title,n=1):
 f,axes=plt.subplots(1,n,figsize=(9.2,4.8) if n==1 else (11.1,4.9),layout='constrained',squeeze=False)
 f.suptitle(title,fontsize=17,fontweight='semibold',color=ink,x=.06,ha='left')
 for ax in axes[0]:ax.grid(alpha=.18)
 return (f,*axes[0])
def save(f,name): 
 for ext in ('png','svg'):f.savefig(G/(name+'.'+ext),dpi=300,bbox_inches='tight')
 plt.close(f)
def key(ax):ax.legend(loc='best',fontsize=9)
def xy(ax,x,y):ax.set(xlabel=x,ylabel=y,aspect='equal')
def disk(ax,R,body):ax.add_patch(Circle((0,0),R,color='#e2e2e2',zorder=1,label=body))
def unitvecplot(ax,arr,start,which,scale,col):
 z=np.asarray(arr);ax.annotate('',xy=start+z*scale,xytext=start,arrowprops={'arrowstyle':'-|>','color':col,'lw':2.7,'mutation_scale':16});ax.plot([],[],lw=3,color=col,label=which)
tr=(t>=ti)&(t<=ta);final=t>=ta
f,ax=fig('From a 200 km Earth orbit to lunar capture')
ax.plot(M2[:,0]/1000,M2[:,1]/1000,c=gray,lw=2,label='Moon ephemeris');ax.plot(*P2[tr].T/1000,c=orange,lw=2,label='Translunar coast');ax.plot(*P2[final].T/1000,c=green,lw=.8,label='Captured spacecraft');disk(ax,6.378,'Earth');ax.scatter(*P2[ia]/1000,c=purple,s=48,label='LOI');xy(ax,'Departure radial axis (10³ km)','Departure transverse axis (10³ km)');key(ax);save(f,'01_Mission_architecture')
f,ax=fig('Circular Earth parking orbit');disk(ax,6378.137,'Earth equatorial radius');ax.plot(*P2[t<=ti].T,c=blue,lw=2,label='STK parking arc');ax.scatter(*P2[ie],c=purple,label='Injection point',zorder=5);xy(ax,'Departure radial axis (km)','Departure transverse axis (km)');key(ax);save(f,'02_Earth_parking_orbit')
f,ax=fig('Tangential injection raises Earth-relative speed')
y0=vec(ev.iloc[[1]],'earth',True)[0]@E;y1=Vel[ie]@E
for xx,y,lab,col in [(0,y0,'Before TLI',blue),(1,y1,'After TLI',orange),(2,y1-y0,'Applied impulse',purple)]:unitvecplot(ax,y,np.array([xx*2,0]),lab,1,col)
ax.set(xlim=(-1,6),ylim=(-.8,12),ylabel='Transverse velocity (km/s)',xticks=[0,2,4],xticklabels=['Before','After','Impulse']);key(ax);save(f,'03_TLI_velocity_vectors')
f,ax=fig('Ideal half ellipse and targeted flight to periselene');q=np.linspace(0,np.pi,500);rr=a*(1-e**2)/(1+e*np.cos(q));ax.plot(rr*np.cos(q)/1000,rr*np.sin(q)/1000,'--',color=blue,label='Two-body reference');ax.plot(*P2[tr].T/1000,c=orange,label='STK transfer');ax.scatter(*P2[ia]/1000,c=purple,label='Lunar arrival');disk(ax,6.378,'Earth');xy(ax,'Departure radial axis (10³ km)','Departure transverse axis (10³ km)');key(ax);save(f,'04_Transfer_comparison')
f,ax=fig('Earth–Moon departure geometry in the parking plane');ax.plot(*M2[ie:ia+1].T/1000,c=gray,label='Moon during transfer')
for pt,label,col in [(M2[ie]/1000,'Moon at TLI',blue),(M2[ia]/1000,'Moon at LOI',green)]:
 ax.plot([0,pt[0]],[0,pt[1]],'--',c=col,lw=1);ax.scatter(*pt,c=col,label=label)
ax.annotate('Departure radius direction',xy=(36,0),xytext=(1,0),arrowprops={'arrowstyle':'->','color':purple},va='bottom',fontsize=9);ax.scatter(0,0,c=ink,label='Earth');xy(ax,'Departure radial axis (10³ km)','Departure transverse axis (10³ km)');key(ax);save(f,'05_Departure_geometry')
f,ax,ax2=fig('Angular convergence and physical targeting',2);ax.semilogy(hist.iteration,abs(hist.delta_ra_deg),'o-',ms=3,c=blue,label='Right ascension');ax.semilogy(hist.iteration,abs(hist.delta_dec_deg),'s-',ms=3,c=purple,label='Declination');ax.axhline(.1,c=gray,ls='--',label='Tolerance');ax.set(xlabel='Original DC iteration',ylabel='Absolute angular residual (deg)');key(ax)
for (stage,group),col in zip(shoot[shoot.evaluation=='iterate'].groupby('stage',sort=False),[blue,orange,green]):ax2.semilogy(np.arange(len(group)),group.norm_km,'o-',ms=4,color=col,label=stage)
ax2.set(xlabel='Iteration within stage',ylabel='Residual vector norm (km)');key(ax2);save(f,'06_Targeting_convergence')
f,ax=fig('Incoming lunar B-plane at two evaluation epochs')
for (_,s),col,m in zip(bp.iterrows(),[orange,purple],['o','x']):ax.scatter(s.BdotT_km,s.BdotR_km,label=s.evaluation,s=85,marker=m,color=col);ax.plot([0,s.BdotT_km],[0,s.BdotR_km],c=col,alpha=.6)
theta=np.linspace(0,2*np.pi,400);bs=np.sqrt(1737.4**2+2*4902.800066*1737.4/bp.iloc[0].vinf_km_s**2);ax.plot(bs*np.cos(theta),bs*np.sin(theta),'--',color=gray,label='Grazing impact parameter at inbound excess speed');ax.axhline(0,c=gray,lw=.6);ax.axvline(0,c=gray,lw=.6);xy(ax,'B · T (km)','B · R (km)');key(ax);save(f,'07_Lunar_B_plane')
f,ax=fig('Lunar-relative approach to the insertion point');s=(t<=ta)&(d.moon_range_km<25000);ax.plot(*U2[s].T,c=orange,label='Inbound STK trajectory');disk(ax,1737.4,'Moon');ax.scatter(*U2[ia],c=purple,label='Periselene');xy(ax,'Moon J2000 x (km)','Moon J2000 z (km)');key(ax);save(f,'08_Lunar_approach')
f,ax=fig('Lunar insertion in the local radial–tangential plane');pr=unit(U[ia]);vin=vec(ev.iloc[[4]],'moon',True)[0];vout=vec(ev.iloc[[5]],'moon',True)[0];tang=unit(vin-pr*(vin@pr))
for j,(vel,lab,col) in enumerate([(vin,'Inbound',orange),(vout,'Captured',green),(vout-vin,'LOI',purple)]):
 unitvecplot(ax,np.array([vel@pr,vel@tang]),np.array([j,0]),lab,1,col)
ax.axhline(0,c=gray,lw=.7);ax.set(xlim=(-.6,2.6),ylim=(-1.12,2.8),xlabel='Vectors offset horizontally for clarity',ylabel='Tangential velocity (km/s)',xticks=[0,1,2],xticklabels=['Inbound','Captured','LOI impulse']);key(ax);save(f,'09_LOI_velocity_vectors')
f,ax=fig('Lunar polar orbit after insertion');k=np.array(sol['pole']);horizontal=unit(pr-(pr@k)*k);x=U@horizontal;z=U@k;disk(ax,1737.4,'Moon');s=(t>=ta)&(t<=ta+7200);ax.plot(x[s],z[s],c=green,lw=2,label='First orbit');ax.axvline(0,c=gray,ls='--',lw=.8,label='Lunar spin axis');xy(ax,'Equatorial projection (km)','Lunar north (km)');key(ax);save(f,'10_Final_polar_orbit')
for body,num in [('earth','11'),('moon','12')]:
 f,ax=fig(body.title()+'-centered distance through capture')
 for mask,col,name in [(t<=ti,blue,'Parking'),(tr,orange,'Transfer'),(final,green,'Lunar orbit')]:ax.plot(t[mask]/86400,d[body+'_range_km'][mask]/1000,c=col,label=name)
 ax.axvline(ta/86400,c=purple,ls=':',label='LOI');ax.set(xlabel='Days since 1 Jan 2027 00:00 UTC',ylabel='Center-to-center distance (10³ km)');key(ax);save(f,num+'_'+body+'_range')
f,ax=fig('Spacecraft speed in two inertial frames');ax.plot(t/86400,d.earth_speed_km_s,c=blue,label='Earth J2000');ax.plot(t/86400,d.moon_speed_km_s,c=orange,alpha=.8,label='Moon J2000');ax.set(xlabel='Days since epoch',ylabel='Speed (km/s)');key(ax);save(f,'13_Relative_speeds')
hr=(st.epoch_s-ta)/3600
f,ax=fig('Altitude over the 72-hour lunar coast');ax.plot(hr,st.altitude_km,c=green,lw=1,label='STK state minus 1,737.4 km radius');ax.axhline(100,ls='--',color=gray,label='Design altitude');ax.set(xlabel='Hours after LOI',ylabel='Lunar altitude (km)');key(ax);save(f,'14_Lunar_altitude')
f,ax,ax2=fig('Osculating lunar elements during the 72-hour coast',2);ax.plot(hr,st.eccentricity,c=green,lw=.9,label='Osculating e');ax.axhline(.005,ls='--',c=purple,label='Acceptance ceiling');ax.set(xlabel='Hours after LOI',ylabel='Eccentricity');key(ax);ax2.plot(hr,st.inclination_deg,c=blue,lw=1,label='Relative to lunar equator of date');ax2.set(xlabel='Hours after LOI',ylabel='Inclination (deg)');key(ax2);save(f,'15_Orbital_elements')
f,ax=fig('Impulsive maneuver budget');vals=[v['dv_tli'],v['dv_loi'],v['total_dv']];bars=ax.barh(['Translunar injection','Lunar orbit insertion','Mission total'],vals,color=[orange,purple,ink]);ax.bar_label(bars,labels=[f'{x:.4f}' for x in vals],padding=5);ax.set(xlim=(0,4.7),xlabel='Velocity increment (km/s)');save(f,'16_Delta_v_budget')
f,ax=fig('Departure and flight time against the two-body reference');tab=cp.iloc[[2,3,4,5]];ax.barh(tab.parameter,tab.relative_percent,color=[orange,blue,green,purple]);ax.axvline(0,c=ink,lw=.8);ax.set(xlabel='Difference from analytical reference (%)');save(f,'17_Analytical_numerical_comparison')
f,ax=fig('Control changes during incoming B-plane targeting');grp=shoot[(shoot.stage=='incoming B-plane')&(shoot.evaluation=='iterate')];ax.plot(grp.raan_deg,grp.coast_s,'o-',c=purple,label='Accepted iterate');ax.set(xlabel='Parking RAAN (deg)',ylabel='Parking coast duration (s)');key(ax);save(f,'18_Targeting_controls')
print(cp.to_string(index=False));print('Figures:',len(list(G.glob('*.png'))))

