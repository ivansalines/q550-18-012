#!/usr/bin/env python3
"""Q550 v18.54v — past-only phase-jet vs future-phase oracle.

The phase jet uses historical samples at xi0, xi0-h, xi0-2h, xi0-3h.
These are NOT a model-derived phase evolution law; do not overclaim autonomy.
The raw 11D material RHS generates its own clock rate during every IVP.
Reference trajectories and future phase are used only for post-run scoring and
for the clearly identified oracle control. No per-step trajectory correction.
"""
import argparse,csv,json,zipfile,hashlib
from contextlib import ExitStack
import numpy as np
from scipy.integrate import solve_ivp
from parent_i import ROOT,CFG,load_parent
from trajectory_j import PhysicalData
from clock_curvature_i import q_from_z
OUT=ROOT/'results'
def vec(x):return np.asarray(x,dtype=float).ravel()
def norm(x):return float(np.linalg.norm(vec(x)))
def save_csv(name,rows):
 if not rows:return
 with (OUT/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def verify_u_parent():
 p=ROOT/'inputs'/CFG['parent_u_filename']
 assert hashlib.sha256(p.read_bytes()).hexdigest()==CFG['parent_u_sha256'], 'U_PARENT_HASH'
 with zipfile.ZipFile(p) as z:
  assert z.testzip() is None,'U_PARENT_CRC'
  names=[x for x in z.namelist() if x.endswith('/OUTPUT_MANIFEST.json')]
  assert len(names)==1
  prefix=names[0].rsplit('/',1)[0]+'/'
  mani=json.loads(z.read(names[0]))['files']
  for rel,expect in mani.items():
   assert hashlib.sha256(z.read(prefix+rel)).hexdigest()==expect,rel
  rep=json.loads(z.read(prefix+'results/report.json'))
  assert rep['version']=='v18.54u' and rep['n_ivps']==108
 print('V1854V_PARENT_U_PASS',len(mani),'outputs',flush=True)
def phase_policy(case,x0,h,kind):
 fn=case['phase'];p0=float(fn(x0));pm1=float(fn(x0-h));pm2=float(fn(x0-2*h));pm3=float(fn(x0-3*h))
 # second-order backward derivative and curvature using only xi <= xi0
 slope=(3*p0-4*pm1+pm2)/(2*h)
 curve=(2*p0-5*pm1+4*pm2-pm3)/(h*h)
 if kind=='oracle_future_phase':f=lambda x:float(fn(x))
 elif kind=='past_tangent':f=lambda x:p0+slope*(x-x0)
 elif kind=='past_quadratic':f=lambda x:p0+slope*(x-x0)+0.5*curve*(x-x0)**2
 elif kind=='fixed_initial':f=lambda x:p0
 else:raise ValueError(kind)
 return f,dict(phase0=p0,past_slope=slope,past_curvature=curve)
def model_rhs(m,name,z,phase):
 c=m.cases[name]
 raw=vec(m.tangent.rhs_material_xi(vec(z),float(phase),c['omega'],c['kappa'],m.params,m.torque))
 if not np.all(np.isfinite(raw)) or raw[10]<=1e-10:raise RuntimeError('BAD_MODEL_RATE')
 return raw
def integrate(m,name,x0,horizon,step,policy):
 c=m.cases[name];z0=vec(c['cs'](x0));fn,jet=phase_policy(c,x0,float(CFG['phase_past_step']),policy)
 ts=np.linspace(x0,x0+horizon,81)
 def rhs(x,z):return model_rhs(m,name,z,fn(x))
 sol=solve_ivp(rhs,(x0,x0+horizon),z0,t_eval=ts,method='DOP853',rtol=2e-10,atol=2e-12,max_step=step)
 if not sol.success or len(sol.t)!=len(ts):raise RuntimeError('IVP_FAILURE '+sol.message)
 rows=[]
 for j,x in enumerate(ts):
  z=vec(sol.y[:,j]);ref=vec(c['cs'](float(x)));phi=float(fn(x));authphi=float(c['phase'](float(x)))
  raw=model_rhs(m,name,z,phi);refraw=model_rhs(m,name,ref,authphi)
  J=m.tangent.config_jacobian(z,m.mx);Jr=m.tangent.config_jacobian(ref,m.mx)
  V=vec(J@raw/raw[10]);Vref=vec(Jr@refraw/refraw[10])
  rows.append(dict(case=name,policy=policy,horizon=horizon,max_step=step,xi=float(x),elapsed=float(x-x0),
    q_error=norm(q_from_z(z,m.mx)-q_from_z(ref,m.mx)),V_error=norm(V-Vref),
    nonclock_error=norm(z[:10]-ref[:10]),clock_error=float(z[10]-ref[10]),
    phase_error=float(phi-authphi),model_clock_rate=float(raw[10]),reference_clock_rate=float(c['cs'](float(x),1)[10]),
    **jet))
 return rows
def plots(rows):
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 policies=['oracle_future_phase','past_tangent','past_quadratic','fixed_initial']
 colors=None
 for name in CFG['cases']:
  fig,ax=plt.subplots(figsize=(11,6));
  for pol in policies:
   rr=[z for z in rows if z['case']==name and z['policy']==pol and z['horizon']==CFG['plot_horizon'] and z['max_step']==min(CFG['steps'])]
   if rr:ax.semilogy([z['elapsed'] for z in rr],[max(z['q_error'],1e-16) for z in rr],label=pol)
  ax.set(xlabel='Elapsed xi',ylabel='Configuration error (log scale)',title=name+' — long-horizon phase-source discrimination')
  ax.grid(alpha=.3);ax.legend(fontsize=8);fig.tight_layout();fig.savefig(OUT/(name+'_long_horizon_q_error.png'),dpi=170);plt.close(fig)
  fig,ax=plt.subplots(figsize=(11,6))
  for pol in policies:
   rr=[z for z in rows if z['case']==name and z['policy']==pol and z['horizon']==CFG['plot_horizon'] and z['max_step']==min(CFG['steps'])]
   if rr:ax.plot([z['elapsed'] for z in rr],[z['phase_error'] for z in rr],label=pol)
  ax.set(xlabel='Elapsed xi',ylabel='Phase error (radians)',title=name+' — future phase vs past-only jets')
  ax.grid(alpha=.3);ax.legend(fontsize=8);fig.tight_layout();fig.savefig(OUT/(name+'_phase_extrapolation.png'),dpi=170);plt.close(fig)
 fig,ax=plt.subplots(figsize=(11,6))
 for name in CFG['cases']:
  for pol in ['oracle_future_phase','past_tangent','past_quadratic']:
   rr=[z for z in rows if z['case']==name and z['policy']==pol and z['max_step']==min(CFG['steps']) and abs(z['elapsed']-z['horizon'])<1e-7]
   rr.sort(key=lambda x:x['horizon'])
   ax.semilogy([z['horizon'] for z in rr],[max(z['q_error'],1e-16) for z in rr],marker='o',label=name+' '+pol)
 ax.set(xlabel='Horizon Delta xi',ylabel='Endpoint q error',title='Long-horizon closure, phase-policy comparison');ax.grid(alpha=.3);ax.legend(fontsize=7);fig.tight_layout();fig.savefig(OUT/'endpoint_error_vs_horizon.png',dpi=170);plt.close(fig)
 fig,ax=plt.subplots(figsize=(11,6))
 for name in CFG['cases']:
  for pol in ['past_tangent','past_quadratic']:
   rr=[z for z in rows if z['case']==name and z['policy']==pol and z['max_step']==min(CFG['steps']) and abs(z['elapsed']-z['horizon'])<1e-7]
   rr.sort(key=lambda x:x['horizon']);ax.semilogy([z['horizon'] for z in rr],[max(z['V_error'],1e-16) for z in rr],marker='o',label=name+' '+pol)
 ax.set(xlabel='Horizon Delta xi',ylabel='Endpoint physical velocity error',title='Velocity closure using only initial phase jet');ax.grid(alpha=.3);ax.legend(fontsize=8);fig.tight_layout();fig.savefig(OUT/'velocity_error_vs_horizon.png',dpi=170);plt.close(fig)
def run(smoke):
 verify_u_parent()
 with ExitStack() as stack:
  p=load_parent(stack,light=smoke)
  if smoke:
   ph=lambda x:2.0+3*x+0.4*x*x
   p0=ph(1);h=1e-4;d=(3*p0-4*ph(1-h)+ph(1-2*h))/(2*h)
   cur=(2*p0-5*ph(1-h)+4*ph(1-2*h)-ph(1-3*h))/h**2
   assert abs(d-3.8)<1e-7 and abs(cur-0.8)<1e-5
   print('V1854V_PREFLIGHT_PASS parent_and_past_only_phase_jet',flush=True);return
  m=PhysicalData(p,float(CFG['xi_start']),float(CFG['xi_end']))
  x0=float(CFG['anchor_xi']);assert x0-3*CFG['phase_past_step']>=CFG['xi_start']
  assert x0+max(CFG['horizons'])<=CFG['xi_end']
  OUT.mkdir(exist_ok=True);rows=[];failures=[]
  for name in CFG['cases']:
   for horizon in CFG['horizons']:
    for step in CFG['steps']:
     for policy in ['oracle_future_phase','past_tangent','past_quadratic','fixed_initial']:
      try:rows.extend(integrate(m,name,x0,float(horizon),float(step),policy))
      except Exception as e:
       failures.append(dict(case=name,horizon=horizon,max_step=step,policy=policy,error=str(e)))
   print('V1854V_CASE_COMPLETE',name,flush=True)
  save_csv('long_horizon_phase_trajectories.csv',rows)
  if failures:save_csv('integration_failures.csv',failures)
  if not rows:raise RuntimeError('NO_SUCCESSFUL_INTEGRATIONS')
  plots(rows)
  endpoints=[z for z in rows if abs(z['elapsed']-z['horizon'])<1e-8]
  summary=[]
  for name in CFG['cases']:
   for policy in ['oracle_future_phase','past_tangent','past_quadratic','fixed_initial']:
    for horizon in CFG['horizons']:
     rr=[z for z in endpoints if z['case']==name and z['policy']==policy and z['horizon']==horizon]
     if rr:summary.append(dict(case=name,policy=policy,horizon=horizon,max_endpoint_q_error=max(x['q_error'] for x in rr),
      max_endpoint_V_error=max(x['V_error'] for x in rr),max_endpoint_phase_error=max(abs(x['phase_error']) for x in rr),
      max_step_variation_q=(max(x['q_error'] for x in rr)-min(x['q_error'] for x in rr))))
  save_csv('endpoint_phase_law_comparison.csv',summary)
  report=dict(version='v18.54v',classification='PAST_ONLY_PHASE_EXTRAPOLATION_LONG_HORIZON_DIAGNOSTIC_ONLY',
    planned_ivps=len(CFG['cases'])*len(CFG['horizons'])*len(CFG['steps'])*4,
    successful_ivps=len(rows)//81,failed_ivps=len(failures),trajectory_rows=len(rows),
    max_tested_horizon=max(CFG['horizons']),oracle_policy='oracle_future_phase uses future reconstructed phase solely as positive control',
    phase_law_status='Past-only Taylor jet is derived from past reconstructed phase, NOT from initial 11D state or phase ODE',
    physical_clock='Non-normalized rhs_material_xi generates clock during every integration',
    no_certificate=['autonomous phase law','future-independent source identification','global closure','material memory','self resonance'],
    endpoints=summary,failures=failures)
  (OUT/'report.json').write_text(json.dumps(report,indent=2,default=lambda x:x.item() if hasattr(x,'item') else str(x))+'\n')
  (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('# Q550 v18.54v — Long-horizon phase-source discrimination\n\n'+json.dumps(report,indent=2)+'\n')
  print('V1854V_AUDIT_COMPLETE',len(rows),'rows',len(failures),'failures',flush=True)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--smoke',action='store_true');args=a.parse_args();run(args.smoke)
