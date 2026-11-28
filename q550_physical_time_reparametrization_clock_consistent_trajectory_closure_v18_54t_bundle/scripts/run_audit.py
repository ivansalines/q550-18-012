#!/usr/bin/env python3
"""Q550 v18.54t: physical time / clock mismatch, without parameter fitting.
Scientific report and figures. Heavy IVPs are only for the user's server.
"""
import argparse,csv,json,hashlib,zipfile,math
from contextlib import ExitStack
import numpy as np
from scipy.integrate import solve_ivp
from parent_i import ROOT,CFG,load_parent
from trajectory_j import PhysicalData
from clock_curvature_i import q_from_z
OUT=ROOT/'results'

def vec(x):return np.asarray(x,dtype=float).reshape(-1)
def norm(x):return float(np.linalg.norm(x))
def savecsv(path,rows):
 if not rows:return
 with path.open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def parent_check():
 p=ROOT/'inputs'/CFG['parent_s_filename']
 if hashlib.sha256(p.read_bytes()).hexdigest()!=CFG['parent_s_sha256']:raise RuntimeError('PARENT_S_ARCHIVE_HASH_FAIL')
 with zipfile.ZipFile(p) as z:
  if z.testzip():raise RuntimeError('PARENT_S_CRC_FAIL')
  files=[n for n in z.namelist() if n.endswith('/OUTPUT_MANIFEST.json')]
  if len(files)!=1:raise RuntimeError('PARENT_S_BAD_OUTPUT_MANIFEST')
  prefix=files[0].split('/')[0]+'/'
  for rel,digest in json.loads(z.read(files[0]))['files'].items():
   if hashlib.sha256(z.read(prefix+rel)).hexdigest()!=digest:raise RuntimeError('PARENT_S_OUTPUT_HASH_FAIL '+rel)
  r=json.loads(z.read(prefix+'results/report.json'))
  if r.get('version')!='v18.54s':raise RuntimeError('PARENT_S_VERSION_FAIL')
  print('V1854T_AUTHENTIC_PARENT_S_PASS',len(json.loads(z.read(files[0]))['files']),'outputs',flush=True)

def rhs_norm(m,name,xi,z):
 c=m.cases[name]
 raw=vec(m.tangent.rhs_material_xi(vec(z),float(c['phase'](xi)),c['omega'],c['kappa'],m.params,m.torque))
 if not np.isfinite(raw).all() or abs(raw[10])<1e-11:raise RuntimeError('INVALID_CLOCK')
 return raw/raw[10]

def point_rows(m,name,grid):
 c=m.cases[name];out=[]
 for xi in grid:
  z=vec(c['cs'](xi));tr=vec(c['cs'](xi,1));f=rhs_norm(m,name,xi,z)
  aclock=float(tr[10]/f[10]);ff=f[:10];vv=tr[:10];afloat=float(ff@vv/(ff@ff));afull=float(f@tr/(f@f))
  base=tr-f;scaled=tr-aclock*f;fitted=tr-afloat*f
  j=m.tangent.config_jacobian(z,m.mx);dv=m.tangent.physical_velocity_jacobian(z,m.mx)
  out.append(dict(case=name,xi=float(xi),alpha_clock=aclock,alpha_physical=afloat,alpha_full=afull,alpha_clock_minus_physical=aclock-afloat,
     clock_rate_trace=float(tr[10]),clock_rate_rhs=float(f[10]),raw_state_defect=norm(base),clock_scaled_state_defect=norm(scaled),best_scalar_state_defect=norm(tr-afull*f),
     raw_nonclock_defect=norm(base[:10]),clock_scaled_nonclock_defect=norm(scaled[:10]),fit_nonclock_defect=norm(vv-afloat*ff),
     raw_q_defect=norm(j@base),scaled_q_defect=norm(j@scaled),raw_V_defect=norm(dv@base),scaled_V_defect=norm(dv@scaled),
     scalar_factor_mismatch=abs(aclock-afloat),cosine_nonclock=float(ff@vv/max(norm(ff)*norm(vv),1e-20)),
     phase=float(c['phase'](xi))))
 return out

def integrate(m,name,xi0,xi1,max_step,mode):
 z0=vec(m.cases[name]['cs'](xi0));grid=np.linspace(xi0,xi1,41)
 cs=m.cases[name]['cs']
 def rhs(t,z):
  base=rhs_norm(m,name,t,z)
  alpha=1. if mode=='unit_clock' else float(cs(t,1)[10])
  return alpha*base
 sol=solve_ivp(rhs,(xi0,xi1),z0,t_eval=grid,method='DOP853',rtol=2e-10,atol=2e-12,max_step=max_step)
 if not sol.success:raise RuntimeError('INTEGRATION_FAILED '+name+' '+mode+' '+sol.message)
 out=[]
 for i,xi in enumerate(grid):
  z=sol.y[:,i];auth=vec(cs(xi));j=m.tangent.config_jacobian(z,m.mx)
  v=vec(j@rhs_norm(m,name,xi,z));ja=m.tangent.config_jacobian(auth,m.mx);va=vec(ja@rhs_norm(m,name,xi,auth))
  out.append(dict(case=name,mode=mode,horizon=xi1-xi0,max_step=max_step,xi=float(xi),delta_xi=float(xi-xi0),
      q_error=norm(q_from_z(z,m.mx)-q_from_z(auth,m.mx)),V_error=norm(v-va),nonclock_state_error=norm(z[:10]-auth[:10]),clock_error=float(z[10]-auth[10]),state_error=norm(z-auth)))
 return out

def figures(points,flows):
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 names=sorted(set(r['case'] for r in points))
 for field,fn,ylabel in [('alpha_clock','clock_rate_comparison.png','Time scaling factor'),('scaled_q_defect','physical_derivative_defect.png','Absolute projected derivative defect')]:
  fig,ax=plt.subplots(figsize=(9,5))
  for name in names:
   rows=[r for r in points if r['case']==name]
   ax.plot([r['xi'] for r in rows],[r[field] for r in rows],label=name+' '+field)
   if field=='alpha_clock':ax.plot([r['xi'] for r in rows],[r['alpha_physical'] for r in rows],linestyle='--',label=name+' physical LS')
   else:ax.plot([r['xi'] for r in rows],[r['raw_q_defect'] for r in rows],linestyle='--',label=name+' unscaled')
  ax.set(xlabel='xi',ylabel=ylabel,title='Q550 v18.54t — '+fn.replace('_',' ').replace('.png',''));ax.grid(alpha=.3);ax.legend(fontsize=7);fig.tight_layout();fig.savefig(OUT/fn,dpi=170);plt.close(fig)
 fig,ax=plt.subplots(figsize=(9,5))
 for name in names:
  rr=[r for r in points if r['case']==name]
  ax.plot([r['xi'] for r in rr],[r['clock_scaled_nonclock_defect'] for r in rr],label=name+' scaled')
  ax.plot([r['xi'] for r in rr],[r['fit_nonclock_defect'] for r in rr],ls='--',label=name+' best scalar')
 ax.set(xlabel='xi',ylabel='10D derivative defect',title='Residual not removable by clock scaling');ax.grid(alpha=.3);ax.legend(fontsize=7);fig.tight_layout();fig.savefig(OUT/'scalar_reparametrization_obstruction.png',dpi=170);plt.close(fig)
 fig,ax=plt.subplots(figsize=(9,5))
 for name in names:
  for mode,ls in [('unit_clock','--'),('trace_clock','-')]:
   rr=[r for r in flows if r['case']==name and r['mode']==mode and abs(r['horizon']-.25)<1e-9 and abs(r['max_step']-.0025)<1e-9]
   if rr:ax.plot([r['delta_xi'] for r in rr],[r['q_error'] for r in rr],ls=ls,label=name+' '+mode)
 ax.set(xlabel='Delta xi',ylabel='q distance to authenticated trace',title='Forward IVP closure — trace-clock is an oracle input');ax.grid(alpha=.3);ax.legend(fontsize=7);fig.tight_layout();fig.savefig(OUT/'trajectory_closure_comparison.png',dpi=170);plt.close(fig)

def run(smoke=False):
 parent_check()
 with ExitStack() as stack:
  p=load_parent(stack,light=smoke)
  if smoke:
   # exact synthetic scalar conversion check
   f=np.array([1.,2.,1.]);d=1.7*f
   assert abs(d[-1]/f[-1]-1.7)<1e-14
   assert np.linalg.norm(d-(d[-1]/f[-1])*f)<1e-14
   print('V1854T_PREFLIGHT_PASS synthetic_scalar_and_parent',flush=True);return
  m=PhysicalData(p,float(CFG['xi_start']),float(CFG['xi_end']))
  names=[x for x in CFG['cases'] if x in m.cases]
  if len(names)!=len(CFG['cases']):raise RuntimeError('MISSING_PHYSICAL_CASE')
  OUT.mkdir(exist_ok=True)
  points=[];flows=[];x0=float(CFG['anchor_xi'])
  for name in names:
   points+=point_rows(m,name,np.linspace(x0,x0+.25,101))
   for horizon in CFG['horizons']:
    for step in CFG['steps']:
     for mode in ('unit_clock','trace_clock'):
      flows+=integrate(m,name,x0,x0+float(horizon),float(step),mode)
   print('V1854T_CASE_COMPLETE',name,flush=True)
  savecsv(OUT/'clock_time_scaling_derivative_audit.csv',points)
  savecsv(OUT/'forward_clock_consistent_trajectory_replay.csv',flows)
  figures(points,flows)
  def max_field(key,items):return max(float(r[key]) for r in items)
  report={'version':'v18.54t','classification':'TIME_REPARAMETRIZATION_DIAGNOSTIC_ONLY','cases':names,'n_derivative_rows':len(points),'n_forward_rows':len(flows),'n_ivps':len(names)*len(CFG['horizons'])*len(CFG['steps'])*2,
   'max_clock_vs_physical_scalar_disagreement':max_field('scalar_factor_mismatch',points),'max_clock_scaled_nonclock_defect':max_field('clock_scaled_nonclock_defect',points),
   'max_best_scalar_nonclock_defect':max_field('fit_nonclock_defect',points),'max_clock_scaled_q_defect':max_field('scaled_q_defect',points),'max_clock_scaled_V_defect':max_field('scaled_V_defect',points),
   'max_unit_clock_q_error':max_field('q_error',[r for r in flows if r['mode']=='unit_clock']), 'max_trace_clock_q_error':max_field('q_error',[r for r in flows if r['mode']=='trace_clock']),
   'warning':'Trace clock derivative is extracted from the authenticated spline and thus is future trace information, not an autonomous clock prediction. Scalar factors are diagnostics, not new fitted model parameters. Phase reconstruction remains inherited from the authenticated parent.',
   'not_certified':['Physical-time constitutive law','Self-resonance','Material memory','Autonomous clock generation','Unique reduced Lagrangian']}
  (OUT/'report.json').write_text(json.dumps(report,indent=2)+"\n")
  (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('# v18.54t — Time reparametrization and clock-consistent trajectory closure\n\n'+json.dumps(report,indent=2)+"\n")
  print('V1854T_AUDIT_COMPLETE',report['classification'],flush=True)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--smoke',action='store_true');r=a.parse_args();run(r.smoke)
