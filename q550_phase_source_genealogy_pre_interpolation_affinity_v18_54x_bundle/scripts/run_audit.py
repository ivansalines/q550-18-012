#!/usr/bin/env python3
"""Q550 v18.54x: phase-source genealogy, direct nodal inversion and spline audit.

The nodal source is the authenticated 10D array; phase is recovered from a 2x2
forcing-basis inverse before any interpolation. No constitutive phase ODE is claimed.
"""
import argparse,csv,hashlib,inspect,json,zipfile
from contextlib import ExitStack
import numpy as np
from scipy.interpolate import CubicSpline,PchipInterpolator
from parent_i import ROOT,CFG,load_parent
from trajectory_j import PhysicalData
OUT=ROOT/'results'
def sha(b):return hashlib.sha256(b).hexdigest()
def verify_w():
 # v18.54w parent is authenticated by hash; no regeneration from descendant reports
 p=ROOT/'inputs'/CFG['parent_v_filename']
 assert sha(p.read_bytes())==CFG['parent_v_sha256']
 with zipfile.ZipFile(p) as z:
  assert z.testzip() is None
  manifest=next(n for n in z.namelist() if n.endswith('/OUTPUT_MANIFEST.json'))
  pref=manifest.rsplit('/',1)[0]+'/'
  files=json.loads(z.read(manifest))['files']
  for rel,digest in files.items():assert sha(z.read(pref+rel))==digest,rel
  assert json.loads(z.read(pref+'results/report.json'))['version']=='v18.54v'
 print('V1854X_PARENT_V_AUTHENTIC_PASS',len(files),flush=True)
def save(name,records):
 if not records:return
 with (OUT/name).open('w',newline='') as fh:
  w=csv.DictWriter(fh,list(records[0]));w.writeheader();w.writerows(records)
def phase_nodes(p,name,omega_multiplier=1):
 """Independent, direct pre-interpolation inversion at authenticated input nodes.

 Formula recovered from historic tangent_source.reconstruct_phase; inversion is
 rewritten here and independently compared to historical spline at all nodes.
 """
 t,z,_,g=p['traces'][name]
 m=p['zmod']; gl=m.reconstruct_phase.__globals__
 expit=gl['expit'];biv=gl['biv'];forces=gl['parametric_forces']
 omega,od=m.infer_omega(t,z);omega*=omega_multiplier
 kappa=m.CFG['kappa_rules'][name.split('__')[1]]
 q,pot,fc,fs=forces(z,kappa,m.CFG['parameters'],p['torque'])
 rhs=g/(omega/expit(z[:,8]))[:,None]-biv(q,pot)
 a=biv(q,fc);b=biv(q,fs)
 aa=np.einsum('ij,ij->i',a,a);bb=np.einsum('ij,ij->i',b,b);ab=np.einsum('ij,ij->i',a,b)
 det=aa*bb-ab*ab
 if np.min(det/np.maximum(aa*bb,1e-30))<1e-11:raise RuntimeError('PHASE_BASIS_SINGULAR')
 ar=np.einsum('ij,ij->i',a,rhs);br=np.einsum('ij,ij->i',b,rhs)
 c=(bb*ar-ab*br)/det;s=(aa*br-ab*ar)/det
 D=np.unwrap(np.arctan2(s,c))
 phi=z[:,2]+z[:,6]-m.CFG['parameters']['phi0']-D
 unit=np.max(np.abs(np.hypot(c,s)-1))
 return np.asarray(t),np.asarray(phi),float(omega),float(unit),float(np.min(det/np.maximum(aa*bb,1e-30)))
def diagnostic(t,phi,spl,anchor,span):
 sel=(t>=anchor-1e-10)&(t<=anchor+span+1e-10)
 x=t[sel];y=phi[sel];X=x-x[0]
 a,b=np.polyfit(X,y,1);res=y-(a*X+b)
 sec=y[0]+(y[-1]-y[0])*X/(X[-1]);res_sec=y-sec
 return dict(n=int(len(x)),slope=float(a),residual_max=float(np.max(abs(res))),residual_rms=float(np.sqrt(np.mean(res**2))),secant_residual_max=float(np.max(abs(res_sec))),spline_on_nodes_max=float(np.max(abs(y-spl(x)))),node_spacing_min=float(np.min(np.diff(x))),node_spacing_max=float(np.max(np.diff(x))))
def plots(rows,metrics,detail):
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 for case in CFG['cases']:
  pts=[a for a in rows if a['case']==case and a['is_scan']]
  fig,ax=plt.subplots(figsize=(10,5.5))
  ax.plot([r['elapsed'] for r in pts],[r['raw_residual'] for r in pts],'.-',ms=2,label='raw forcing-inverted nodes')
  ax.plot([r['elapsed'] for r in pts],[r['spline_residual'] for r in pts],'-',lw=1,label='historical CubicSpline')
  ax.plot([r['elapsed'] for r in pts],[r['pchip_residual'] for r in pts],'--',lw=1,label='PCHIP on raw nodes')
  ax.set(xlabel='Elapsed xi',ylabel='Phase minus nodal least-squares affine fit [rad]',title=case+' — pre-interpolation phase affinity');ax.legend();ax.grid(alpha=.3);fig.tight_layout();fig.savefig(OUT/(case+'_raw_vs_spline_affinity.png'),dpi=180);plt.close(fig)
  ss=[r for r in metrics if r['case']==case and r['family']=='decimation'];fig,ax=plt.subplots(figsize=(9,5))
  ax.loglog([r['decimation'] for r in ss],[max(r['residual_max'],1e-18) for r in ss],'o-',label='max affine residual')
  ax.set(xlabel='Nodal decimation factor',ylabel='Max raw affine residual [rad]',title=case+' — raw nodal decimation check');ax.grid(alpha=.3);fig.tight_layout();fig.savefig(OUT/(case+'_raw_decimation_stability.png'),dpi=180);plt.close(fig)
 fig,ax=plt.subplots(figsize=(10,5.5))
 for case in CFG['cases']:
  rr=[r for r in metrics if r['case']==case and r['family']=='omega_sensitivity']
  ax.plot([r['omega_relative_change'] for r in rr],[r['residual_max'] for r in rr],'o-',label=case)
 ax.set(xlabel='Relative perturbation in inferred omega',ylabel='Max pre-spline affine residual [rad]',title='Phase source sensitivity to omega inference');ax.grid(alpha=.3);ax.legend();fig.tight_layout();fig.savefig(OUT/'omega_inference_sensitivity.png',dpi=180);plt.close(fig)
def run(smoke):
 verify_w()
 with ExitStack() as stack:
  p=load_parent(stack,light=smoke)
  if smoke:
   t=np.linspace(0,1,101);ph=.3+2.1*t;sp=CubicSpline(t,ph)
   assert np.max(abs(sp(t)-ph))<1e-14
   assert diagnostic(t,ph,sp,0,1)['residual_max']<1e-14
   print('V1854X_PREFLIGHT_PASS',flush=True);return
  m=PhysicalData(p,float(CFG['xi_start']),float(CFG['xi_end']))
  OUT.mkdir(exist_ok=True)
  anchor=float(CFG['phase_probe_anchor']);span=float(CFG['phase_probe_span'])
  rows=[];metrics=[];provenance=[]
  for name in CFG['cases']:
   t,phi,omega,unit,condition=phase_nodes(p,name)
   spl=m.cases[name]['phase'];nodal_spline_max=float(np.max(abs(spl(t)-phi)))
   if nodal_spline_max>1e-9:raise RuntimeError('NODAL_PHASE_GENEALOGY_MISMATCH '+name+' '+str(nodal_spline_max))
   d=diagnostic(t,phi,spl,anchor,span)
   provenance.append(dict(case=name,trace_nodes=len(t),phase_inversion_input='authenticated trace z(t), g10(t), inferred omega, parametric forcing fc/fs',omega=omega,unit_circle_defect=unit,min_basis_condition=condition,pre_spline_nodal_vs_historical_cubic_max=nodal_spline_max,raw_metrics=d,phase_source_file=inspect.getsourcefile(m.zmod.reconstruct_phase),phase_source_hash=sha(inspect.getsource(m.zmod.reconstruct_phase).encode()),phase_formula='phi = z2 + z6 - phi0 - unwrap(atan2(s,c)); [c,s] solve 2x2 Gram forcing basis.'))
   subset=(t>=anchor-1e-10)&(t<=anchor+span+1e-10)
   xx=t[subset];yy=phi[subset];a,b=np.polyfit(xx-xx[0],yy,1)
   # PCHIP is independent interpolation on the same recovered raw nodes, not independent physics.
   pc=PchipInterpolator(t,phi)
   for x,y in zip(xx,yy):
    lin=a*(x-xx[0])+b
    rows.append(dict(case=name,is_scan=1,xi=float(x),elapsed=float(x-anchor),raw_phase=float(y),historical_spline=float(spl(x)),pchip=float(pc(x)),raw_residual=float(y-lin),spline_residual=float(spl(x)-lin),pchip_residual=float(pc(x)-lin)))
   for skip in CFG['raw_node_decimation']:
    # Phase nodes are not refit before decimation. Measures sampling sensitivity, not omega uncertainty.
    xxx=xx[::int(skip)];yyy=yy[::int(skip)]
    if xxx[-1]<xx[-1]-1e-12:xxx=np.r_[xxx,xx[-1]];yyy=np.r_[yyy,yy[-1]]
    aa,bb=np.polyfit(xxx-xxx[0],yyy,1)
    residual=yyy-(aa*(xxx-xxx[0])+bb)
    metrics.append(dict(case=name,family='decimation',decimation=int(skip),omega_relative_change=0.,n=len(xxx),residual_max=float(np.max(abs(residual))),residual_rms=float(np.sqrt(np.mean(residual**2))),slope=float(aa)))
   for perturb in CFG['omega_perturbation']:
    _,pert_phi,_,_,_=phase_nodes(p,name,1+float(perturb))
    y2=pert_phi[subset];a2,b2=np.polyfit(xx-xx[0],y2,1);res=y2-(a2*(xx-xx[0])+b2)
    metrics.append(dict(case=name,family='omega_sensitivity',decimation=1,omega_relative_change=perturb,n=len(xx),residual_max=float(np.max(abs(res))),residual_rms=float(np.sqrt(np.mean(res**2))),slope=float(a2)))
  save('pre_interpolation_phase_nodes.csv',rows)
  save('raw_affinity_decimation_and_omega_sensitivity.csv',metrics)
  plots(rows,metrics,provenance)
  maxraw=max(r['raw_metrics']['residual_max'] for r in provenance)
  report=dict(version='v18.54x',classification='PRE_INTERPOLATION_FORCING_INVERSION_PHASE_GENEALOGY_DIAGNOSTIC_ONLY',parent_i_authenticated=True,parent_v_authenticated=True,provenance=provenance,raw_affinity_max=maxraw,scientific_cautions=['The authenticated 10D source used to invert the phase may itself encode a prescribed external driving phase.','Pre-spline raw phase is source-inverted, not an independently observed dynamical phase.','Small residuals establish affinity of the reconstructed nodal phase, not a constitutive phase law.','Omega is estimated from authenticated trajectory clock and is not a standalone identified physical constant.','Spline and PCHIP exactly match raw recovered node values; comparison between interpolators tests only interpolation.'])
  (OUT/'report.json').write_text(json.dumps(report,indent=2)+'\n')
  (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('# Q550 v18.54x — Pre-interpolation phase genealogy\n\n'+ '\n'.join('## '+q['case']+'\n\n```json\n'+json.dumps(q['raw_metrics'],indent=2)+'\n```\n' for q in provenance)+'\nNo constitutive phase-affinity certificate. See report.json for provenance and limitations.\n')
  print('V1854X_AUDIT_COMPLETE',len(rows),'nodal rows',len(metrics),'sensitivity rows',flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--smoke',action='store_true');run(ap.parse_args().smoke)
