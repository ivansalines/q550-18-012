#!/usr/bin/env python3
"""Q550 v18.55e — overlap-defect slope, curvature and event convergence.

Diagnostic of instantaneous SVD principal-vector overlap only. No material impulse
or invariant connection is inferred. See SCIENTIFIC_DECISION_RULES.md.
"""
import argparse,csv,hashlib,json,zipfile
from pathlib import Path
from contextlib import ExitStack
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
import audit_c as C
import run_audit_d as D
from parent_i import ROOT,CFG,load_parent
from trajectory_j import PhysicalData
OUT=ROOT/'results'

def verify_d():
 p=ROOT/'inputs'/CFG['parent_d_filename']; assert hashlib.sha256(p.read_bytes()).hexdigest()==CFG['parent_d_sha256'],'PARENT_D_HASH'
 with zipfile.ZipFile(p) as z:
  assert z.testzip() is None,'PARENT_D_CRC'
  mname=next(x for x in z.namelist() if x.endswith('/OUTPUT_MANIFEST.json'))
  prefix=mname.rsplit('/',1)[0]+'/';m=json.loads(z.read(mname))['files']
  for rel,h in m.items(): assert hashlib.sha256(z.read(prefix+rel)).hexdigest()==h,'PARENT_D_OUTPUT_'+rel
  report=json.loads(z.read(prefix+'results/report.json'))
  assert report['version']=='v18.55d'
 print('V1855E_AUTHENTIC_PARENT_D_PASS',len(m),'outputs',flush=True)

def profiles(edges,sigma):
 # The overlap on edge i compares SVD directions on adjacent edges i-1 and i.
 # Its natural location is their common node, NOT the current edge midpoint.
 x=np.array([.5*(edges[i-1]['xi_mid']+edges[i]['xi_mid']) for i in range(1,len(edges))],float)
 d=np.array([max(1-edges[i]['shared_node_overlap_0'],1-edges[i]['shared_node_overlap_1']) for i in range(1,len(edges))],float)
 h=float(np.median(np.diff(x)))
 # A finite-step overlap defect tends to zero as the step shrinks.
 # Divide by h² to compare a local squared turning-rate diagnostic.
 y=d/h**2
 sm=gaussian_filter1d(y,sigma/max(h,1e-15),mode='nearest')
 first=np.gradient(sm,x,edge_order=2)
 second=np.gradient(first,x,edge_order=2)
 small=np.array([.5*(edges[i-1]['channel_0_rate_deg_xi']+edges[i]['channel_0_rate_deg_xi']) for i in range(1,len(edges))])
 # If SVD order changes, report non-comparable; current parent shows no swaps.
 return dict(x=x,raw=d,normalized=y,smoothed=sm,slope=first,curvature=second,small=small,h=h)

def peaks_for(p):
 x=p['x'];span=np.ptp(p['smoothed']);prom=CFG['e_event_prominence_fraction']*span
 dist=max(1,round(CFG['e_event_min_distance_xi']/p['h']))
 idx,_=find_peaks(p['smoothed'],prominence=prom,distance=dist)
 smallidx,_=find_peaks(-p['small'],prominence=max(.03*np.ptp(p['small']),1e-7),distance=dist)
 return idx,smallidx

def savecsv(name,rows):
 if not rows:return
 with (OUT/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)

def visualize(case,allp,eventrows):
 import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
 colors={129:'C0',257:'C1',513:'C2'}
 for typ,title,unit in [('raw','Raw overlap defect','1 - overlap'),('normalized','Step-normalized overlap defect','(1 - overlap)/h²'),('slope','Slope at fixed smoothing length','derivative per xi'),('curvature','Curvature at fixed smoothing length','second derivative per xi²')]:
  fig,ax=plt.subplots(figsize=(11,5))
  for n,p in allp.items():ax.plot(p['x'],p[typ],color=colors[n],label=f'{n} nodes',lw=1.5)
  if typ in ('slope','curvature'):ax.axhline(0,color='gray',lw=.7)
  ax.set(xlabel='xi',ylabel=unit,title=f'{case}: {title}');ax.grid(alpha=.22);ax.legend();fig.tight_layout();fig.savefig(OUT/f'{case}_{typ}_refinement.png',dpi=170);plt.close(fig)
 fig,ax=plt.subplots(figsize=(11,5));p=allp[257]
 ax.plot(p['x'],p['smoothed'],label='normalized overlap defect',color='C0')
 pp,ss=peaks_for(p)
 for i in pp:ax.axvline(p['x'][i],color='C0',alpha=.20)
 ax2=ax.twinx();ax2.plot(p['x'],p['small'],label='small principal rate',color='C3',alpha=.85)
 for i in ss:ax2.axvline(p['x'][i],color='C3',alpha=.13,linestyle='--')
 ax.set(xlabel='xi',ylabel='smoothed normalized defect',title=f'{case}: overlap events versus small-channel minima')
 ax2.set_ylabel('small-channel rate (deg / xi)');ax.grid(alpha=.22);fig.tight_layout();fig.savefig(OUT/f'{case}_event_small_channel_overlay.png',dpi=170);plt.close(fig)

def run(smoke):
 verify_d();D.verify_parent_c();C.parent_check();C.check_z();C.smoke_test();C.synthetic();D.synthetic()
 from run_b_parent_check import check_a
 check_a()
 with ExitStack() as stack:
  parent=load_parent(stack,light=smoke)
  if smoke:
   x=np.linspace(0,8,257); y=np.sin(x)*.001
   assert np.max(np.abs(np.gradient(np.gradient(gaussian_filter1d(y,4),x),x)))>0
   print('V1855E_SYNTHETIC_DERIVATIVE_PASS');print('V1855E_PREFLIGHT_PASS',flush=True);return
  model=PhysicalData(parent,float(CFG['phase_probe_start']),float(CFG['phase_probe_stop']))
  OUT.mkdir(exist_ok=True);profilesrows=[];events=[];summaries=[]
  for case in CFG['cases']:
   allp={}
   for n in CFG['e_grids']:
    pts=C.get_points(parent,model,case,n)
    edges,s=D.analyze(case,pts,n)
    # Use a physical smoothing length, not fixed index-width; central sigma 0.18 xi.
    p=profiles(edges,.18);allp[n]=p
    peaks,mins=peaks_for(p)
    for j,x in enumerate(p['x']):
     profilesrows.append(dict(case=case,n_nodes=n,xi=float(x),overlap_defect=float(p['raw'][j]),step_normalized_defect=float(p['normalized'][j]),smoothed_defect=float(p['smoothed'][j]),slope=float(p['slope'][j]),curvature=float(p['curvature'][j]),small_channel_rate=float(p['small'][j])))
    for i in peaks:
     dd=abs(p['x'][mins]-p['x'][i]) if len(mins) else np.array([])
     events.append(dict(case=case,n_nodes=n,kind='overlap_defect_peak',xi=float(p['x'][i]),amplitude=float(p['smoothed'][i]),slope=float(p['slope'][i]),curvature=float(p['curvature'][i]),nearest_small_min_xi=float(p['x'][mins[np.argmin(dd)]]) if len(dd) else None,small_min_distance=float(np.min(dd)) if len(dd) else None))
    for i in mins:
     events.append(dict(case=case,n_nodes=n,kind='small_rate_minimum',xi=float(p['x'][i]),amplitude=float(p['small'][i]),slope=None,curvature=None,nearest_small_min_xi=None,small_min_distance=None))
    summaries.append(dict(case=case,n_nodes=n,h=p['h'],raw_defect_max=float(np.max(p['raw'])),normalized_defect_max=float(np.max(p['normalized'])),slope_abs_max=float(np.max(abs(p['slope']))),curvature_abs_max=float(np.max(abs(p['curvature']))),peak_count=len(peaks),small_min_count=len(mins),swaps=s['total_channel_swaps'],min_singular_gap=s['min_singular_value_gap']))
   visualize(case,allp,events)
   # Independent check of smoothing-width sensitivity on primary grid.
   fig_data=[]
   pts=C.get_points(parent,model,case,257);edges,_=D.analyze(case,pts,257)
   import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
   fig,ax=plt.subplots(figsize=(11,5))
   for sig in CFG['e_smooth_sigmas_xi']:
    p=profiles(edges,sig);ax.plot(p['x'],p['curvature'],label=f'sigma={sig} xi')
   ax.set(xlabel='xi',ylabel='second derivative of normalized defect',title=f'{case}: curvature smoothing sensitivity');ax.grid(alpha=.25);ax.legend();fig.tight_layout();fig.savefig(OUT/f'{case}_curvature_smoothing_sensitivity.png',dpi=170);plt.close(fig)
  for e in events:
   if e['kind']!='overlap_defect_peak' or e['n_nodes']!=257:continue
   for other in (129,513):
    arr=[t for t in events if t['case']==e['case'] and t['kind']==e['kind'] and t['n_nodes']==other]
    closest=min(arr,key=lambda t:abs(t['xi']-e['xi'])) if arr else None
    e['match_'+str(other)+'_xi']=closest['xi'] if closest else None
    e['match_'+str(other)+'_distance']=abs(closest['xi']-e['xi']) if closest else None
    e['match_'+str(other)+'_within_tolerance']=bool(closest and abs(closest['xi']-e['xi'])<=CFG['e_match_tolerance_xi'])
  # Avoid mixed-field CSV: union keys, omit nullable extras for non-primary rows.
  if events:
   keys=list(dict.fromkeys(k for row in events for k in row))
   with (OUT/'overlap_events.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(events)
  savecsv('overlap_profiles.csv',profilesrows);savecsv('sampling_summary.csv',summaries)
  report=dict(version='v18.55e',classification='OVERLAP_DEFECT_GEOMETRIC_EVENT_NUMERICAL_DIAGNOSTIC_ONLY',parent_authenticated=True,summary=summaries,
   primary_event_matches=[e for e in events if e['kind']=='overlap_defect_peak' and e['n_nodes']==257],
   limitations=['The SVD shared-node overlap is not a material acceleration, impulse or constitutive connection.',
   'Overlap defect shrinks with grid step: compare h-normalized profiles and fixed physical smoothing lengths.',
   'Principal-vector continuation and event detection conventions may affect apparent peaks.',
   'Smoothing is a controlled measurement operator; curvature extrema must survive changes in sigma and grid.',
   'An event near a small-channel minimum is an association, not causation.'])
  (OUT/'report.json').write_text(json.dumps(report,indent=2)+'\n')
  md=['# v18.55e — Overlap Defect, Slope, Curvature & Event Convergence','',f"Classification: `{report['classification']}`",'','## Per-grid summaries','']
  md.extend(f"- {s['case']} N={s['n_nodes']}: max normalized defect={s['normalized_defect_max']:.8g}; peaks={s['peak_count']}; small minima={s['small_min_count']}; swaps={s['swaps']}" for s in summaries)
  md+=['','## Limitations']+['- '+x for x in report['limitations']]
  (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('\n'.join(md)+'\n')
  print('V1855E_AUDIT_COMPLETE',len(profilesrows),'profile rows',len(events),'events',flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--smoke',action='store_true');run(ap.parse_args().smoke)
