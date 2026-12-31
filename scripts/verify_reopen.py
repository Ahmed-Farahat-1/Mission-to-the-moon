"""Reopen the saved working .sc, rerun the sequence and compare states to the exported endpoints."""
from design_transfer import *
from export_mission import out,logs
from importlib import reload
import stk_session
baseline=pd.read_csv(out/'segment_events.csv')
r.CloseScenario();r.LoadScenario(str(SC))
session=reload(stk_session);code=session.drv.RunMCS2()
segs=[session.seg.Item(j) for j in range(5)]+[session.drv.MainSequence.Item(j) for j in (1,2)]
rows=[]
for s,(_,row) in zip(segs,baseline.iterrows()):
 y=state(s.FinalState);ref=row[['moon_'+c for c in ['x_km','y_km','z_km','vx_km_s','vy_km_s','vz_km_s']]].to_numpy(float)
 rows.append([s.Name,int(s.Properties.LastRunCode),float(s.FinalState.Epoch)-row.stop_s,norm(y[:3]-ref[:3]),norm(y[3:]-ref[3:])])
check=pd.DataFrame(rows,columns=['segment','run_code','epoch_difference_s','position_difference_km','velocity_difference_km_s'])
check.to_csv(logs/'reopen_verification.csv',index=False)
print(check.to_string(index=False),flush=True);assert code==0 and (check.run_code==0).all() and check.position_difference_km.max()<.01 and check.velocity_difference_km_s.max()<1e-5

