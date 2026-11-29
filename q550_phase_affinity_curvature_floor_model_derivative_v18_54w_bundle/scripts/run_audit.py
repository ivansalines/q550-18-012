#!/usr/bin/env python3
"""v18.54w — discriminate phase curvature from numerical floor.
Never infer constitutive phase dynamics from a reconstructed phase callback alone.
"""
import argparse,csv,json,zipfile,hashlib,inspect
from contextlib import ExitStack
import numpy as np
from scipy.interpolate import PchipInterpolator
from parent_i import ROOT,CFG,load_parent
from trajectory_j import PhysicalData
OUT=ROOT/'results'
def sha(x):return hashlib.sha256(x).hexdigest()
def parent_v():
 p=ROOT/'inputs'/CFG['parent_v_filename']
 assert sha(p.read_bytes())==CFG['parent_v_sha256'],'V_PARENT_SHA_FAIL'
 with zipfile.ZipFile(p) as z:
  assert z.testzip() is None,'V_PARENT_CRC'
  mf=[n for n in z.namelist() if n.endswith('/OUTPUT_MANIFEST.json')]
  assert len(mf)==1,'V_MANIFEST_AMBIGUOUS'
  pre=mf[0].rsplit('/',1)[0]+'/'
  entries=json.loads(z.read(mf[0]))['files']
  for rel,expect in entries.items():assert sha(z.read(pre+rel))==expect,'V_PARENT_MANIFEST '+rel
  rep=json.loads(z.read(pre+'results/report.json'))
  assert rep['version']=='v18.54v' and rep['successful_ivps']==96 and rep['failed_ivps']==0
 print('V1854W_PARENT_V_PASS',len(entries),'outputs',flush=True)
def csvwrite(name,rows):
 if rows:
  with (OUT/name).open('w',newline='') as f:
   w=csv.DictWriter(f,list(rows[0].keys()));w.writeheader();w.writerows(rows)
def phase_eval(fn,x):return float(fn(float(x)))
def central_1(f,x,h):return (f(x-2*h)-8*f(x-h)+8*f(x+h)-f(x+2*h))/(12*h)
def central_2(f,x,h):return (-f(x-2*h)+16*f(x-h)-30*f(x)+16*f(x+h)-f(x+2*h))/(12*h*h)
def backward_1(f,x,h):return (3*f(x)-4*f(x-h)+f(x-2*h))/(2*h)
def backward_2(f,x,h):return (2*f(x)-5*f(x-h)+4*f(x-2*h)-f(x-3*h))/(h*h)
def sample(m):
 rows=[];aff=[];provenance=[]
 for name in CFG['cases']:
  case=m.cases[name]; f=lambda x:phase_eval(case['phase'],x)
  # Source is a callable derived from authenticated observation, not assumed constitutive.
  code='UNAVAILABLE'
  try:code=inspect.getsource(case['phase'])
  except Exception:pass
  provenance.append(dict(case=name,phase_callable_type=type(case['phase']).__name__,phase_callable_repr=repr(case['phase']),source=code[:3500],phase_source_module=getattr(m.zmod,'__file__','unknown')))
  for anchor in CFG['anchors']:
   for h in CFG['steps']:
    if anchor-3*h<CFG['xi_start'] or anchor+2*h>CFG['xi_end']:continue
    d1=central_1(f,anchor,h);d2=central_2(f,anchor,h)
    b1=backward_1(f,anchor,h);b2=backward_2(f,anchor,h)
    rows.append(dict(case=name,anchor=anchor,h=h,central_slope=d1,backward_slope=b1,slope_disagreement=abs(d1-b1),central_curvature=d2,backward_curvature=b2,curvature_disagreement=abs(d2-b2),phase0=f(anchor)))
  start=float(CFG['phase_probe_anchor']);stop=start+float(CFG['phase_probe_span'])
  grid=np.linspace(start,stop,int(CFG['scan_nodes']));y=np.array([f(x) for x in grid]);
  # Independent affine tests: initial secant and global L2 line. No future data in a prospective law; this is diagnostic metrology.
  sec=(y[-1]-y[0])/(grid[-1]-grid[0]);glob=np.polyfit(grid-grid[0],y,1)
  yp=y[0]+sec*(grid-grid[0]);yl=np.polyval(glob,grid-grid[0]);
  pchip=PchipInterpolator(grid,y)
  for x,phi,linear,global_line in zip(grid,y,yp,yl):
   aff.append(dict(case=name,xi=float(x),elapsed=float(x-start),phase=float(phi),secant_line=float(linear),global_l2_line=float(global_line),secant_residual=float(phi-linear),global_residual=float(phi-global_line),pchip_second=float(pchip.derivative(2)(x)),pchip_first=float(pchip.derivative(1)(x))))
 return rows,aff,provenance
def save_plots(rows,aff):
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 for case in CFG['cases']:
  fig,ax=plt.subplots(figsize=(10,6));
  for anchor in CFG['anchors']:
   z=[r for r in rows if r['case']==case and r['anchor']==anchor]
   ax.plot([r['h'] for r in z],[abs(r['central_curvature']) for r in z],marker='o',label=f'xi={anchor:g}')
  ax.set_xscale('log');ax.set_yscale('symlog',linthresh=1e-13);ax.set(xlabel='Difference step h',ylabel='Absolute fourth-order centered curvature',title=case+' — curvature versus stencil step')
  ax.grid(alpha=.3);ax.legend(fontsize=8);fig.tight_layout();fig.savefig(OUT/(case+'_curvature_step_sweep.png'),dpi=180);plt.close(fig)
  fig,ax=plt.subplots(figsize=(10,6));
  for anchor in CFG['anchors']:
   z=[r for r in rows if r['case']==case and r['anchor']==anchor]
   ax.loglog([r['h'] for r in z],[max(abs(r['curvature_disagreement']),1e-17) for r in z],marker='o',label=f'xi={anchor:g}')
  ax.set(xlabel='Difference step h',ylabel='|centered - backward curvature|',title=case+' — method disagreement versus step')
  ax.grid(alpha=.3);ax.legend(fontsize=8);fig.tight_layout();fig.savefig(OUT/(case+'_curvature_method_disagreement.png'),dpi=180);plt.close(fig)
  zz=[r for r in aff if r['case']==case];fig,ax=plt.subplots(figsize=(10,6))
  ax.plot([r['elapsed'] for r in zz],[r['secant_residual'] for r in zz],label='secant residual')
  ax.plot([r['elapsed'] for r in zz],[r['global_residual'] for r in zz],label='global least-squares residual')
  ax.set(xlabel='Elapsed xi',ylabel='Phase minus affine fit [rad]',title=case+' — phase affinity residual over Delta xi=8');ax.grid(alpha=.3);ax.legend();fig.tight_layout();fig.savefig(OUT/(case+'_global_affinity_residual.png'),dpi=180);plt.close(fig)
 fig,ax=plt.subplots(figsize=(10,6))
 for case in CFG['cases']:
  zz=[r for r in aff if r['case']==case];ax.plot([r['elapsed'] for r in zz],[r['pchip_second'] for r in zz],label=case)
 ax.set(xlabel='Elapsed xi',ylabel='PCHIP interpolation second derivative',title='Interpolation-dependent curvature control');ax.grid(alpha=.3);ax.legend();fig.tight_layout();fig.savefig(OUT/'pchip_curvature_control.png',dpi=180);plt.close(fig)
def run(smoke):
 parent_v()
 with ExitStack() as stack:
  p=load_parent(stack,light=smoke)
  if smoke:
   f=lambda x:1+3*x+0.2*x*x
   assert abs(central_1(f,1,.01)-3.4)<1e-9
   assert abs(central_2(f,1,.01)-.4)<1e-9
   assert abs(backward_2(f,1,.001)-.4)<1e-7
   print('V1854W_PREFLIGHT_PASS',flush=True);return
  m=PhysicalData(p,float(CFG['xi_start']),float(CFG['xi_end']))
  rows,aff,prov=sample(m);OUT.mkdir(exist_ok=True)
  csvwrite('phase_curvature_step_sweep.csv',rows)
  csvwrite('phase_affinity_scan.csv',aff)
  save_plots(rows,aff)
  summaries=[]
  for case in CFG['cases']:
   cr=[r for r in rows if r['case']==case];ar=[r for r in aff if r['case']==case]
   selected=[r for r in cr if .001<=r['h']<=.03]
   summaries.append(dict(case=case,n_derivative_checks=len(cr),n_affinity_nodes=len(ar),
    max_abs_secant_residual=max(abs(r['secant_residual']) for r in ar),max_abs_global_fit_residual=max(abs(r['global_residual']) for r in ar),
    max_abs_curvature_stable_step_band=max(abs(r['central_curvature']) for r in selected),
    median_curvature_stable_step_band=float(np.median([r['central_curvature'] for r in selected])),
    max_abs_curvature_full_step_sweep=max(abs(r['central_curvature']) for r in cr),
    max_slope_disagreement=max(r['slope_disagreement'] for r in cr),
    phase_range=[ar[0]['phase'],ar[-1]['phase']]))
  report=dict(version='v18.54w',classification='RECONSTRUCTED_PHASE_AFFINITY_AND_NUMERICAL_FLOOR_DIAGNOSTIC_ONLY',
   parent_v_verified=True,parent_i_verified=True,summary=summaries,provenance=prov,
   caution='This analysis interrogates the recovered phase callable, not an independently model-derived phase ODE. Spline and fit choices may impose affinity.',
   no_certificates=['constitutive affine phase equation','autonomous phase dynamics','material memory','global physical phase linearity'])
  (OUT/'report.json').write_text(json.dumps(report,indent=2)+'\n')
  msg=['# Q550 v18.54w — Phase affinity and curvature floor','', 'No constitutive phase certificate: reconstruction-only diagnostic.','']
  for r in summaries:msg.append('## '+r['case']+'\n\n```json\n'+json.dumps(r,indent=2)+'\n```\n')
  msg.append('Source callable diagnostics recorded in report.json. Check the actual ancestry implementation before attributing physics to fitted affine phase.')
  (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('\n'.join(msg)+'\n')
  print('V1854W_AUDIT_COMPLETE',len(rows),'stencil rows',len(aff),'affinity nodes',flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--smoke',action='store_true');a=ap.parse_args();run(a.smoke)
