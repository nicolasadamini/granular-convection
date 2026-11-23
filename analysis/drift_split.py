#!/usr/bin/env python3
"""Split the wall-layer drift into flight lag and landing (note 06, section 8).

From the phase-resolved wall-layer and centre velocities (mid-bed, 20-80% of the depth):
  L_fl  = lag displacement of the wall layer behind the bulk accumulated in flight
          (flight = floor force < 5% of the weight)
  recov = share of L_fl given back at landing (1 - total/L_fl; negative = landing adds drift)
  Mf    = memory integral of the measured wall friction over the real flight window
usage: drift_split.py   (all runs in runs/stress and runs/sweep)
"""
import sys, glob, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import load_meta, load_phase, wall_drift, roll_flux
from breathing import flight_bins
from bball import flight
def split(r):
    m=load_meta(r); ph=load_phase(r,m); NPH=m['NPH']; dt=m['T']/NPH; om=m['omega']
    cnt=ph['cnt'][:,:1]; mass=np.sum(m['radii']**2*4); floor=ph['floor'][:,0]/cnt[:,0]/mass
    h=2*roll_flux(r)['com']; hs=slice(int(.2*h),int(.8*h))
    with np.errstate(invalid='ignore',divide='ignore'):
        VW=np.nansum(ph['VW'][:,hs],1)/np.nansum(ph['NW'][:,hs],1)
        VC=np.nansum(ph['VC'][:,hs],1)/np.nansum(ph['NC'][:,hs],1)
    rel=np.nan_to_num(VW-VC)
    a=((ph['FtL']+ph['FtR'])/cnt)[:,hs].sum(1)/np.maximum((ph['NW']/cnt)[:,hs].sum(1),1e-9)
    Fn=(ph['FnW']/cnt)[:,hs].sum(1)/np.maximum((ph['NW']/cnt)[:,hs].sum(1),1e-9)
    idx=flight_bins(floor<0.05)
    L=np.sum(rel[idx])*dt + 0.5*rel[(idx[0]-1)%NPH]*dt   # lag displacement accumulated in flight
    tot=np.sum(rel)*dt
    mem=(np.arange(len(idx))[::-1]+0.5)*dt
    Mf=np.sum(mem*a[idx])*dt          # memory integral of measured friction over real flight
    MN=np.sum(mem*Fn[idx]*np.sign(VC[idx]+1e-12)*-1)*dt   # memory of N with real sign of motion
    u,e=wall_drift(r)
    return dict(name=os.path.basename(r),G=m['Gamma'],om=om,muw=m['muw'],mu=m['mu'],u=u,e=e,L=L,tot=tot,r=1-tot/L if L else np.nan,Mf=Mf,MN=MN,tf=len(idx)*dt)
if __name__=="__main__":
    rows=[split(p[:-6]) for p in sorted(glob.glob('runs/stress/q_*.phase'))+sorted(glob.glob('runs/sweep/s_*.phase')) if 'q_per' not in p and 'mw0.1' not in p and 'q_mw0' not in p]
    print(f"{'run':9s} {'Γ':>4s} {'ω':>4s} {'u':>7s} {'Σrel':>7s} {'L_fl':>7s} {'recov':>6s} {'L/Mf':>6s} {'L/MN':>6s}")
    for d in rows:
        print(f"{d['name']:9s} {d['G']:4.1f} {d['om']:4.1f} {d['u']:+7.3f} {d['tot']:+7.3f} {d['L']:+7.3f} {d['r']:6.2f} {d['L']/d['Mf']:6.3f} {d['L']/d['MN']:6.3f}")
