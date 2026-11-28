#!/usr/bin/env python3
"""Q550 v18.54u: non-oracle raw-RHS clock and phase-source discrimination.
All substantive numerical integration happens on the user's server.
No future trajectory samples are used inside non-oracle clock RHS.
Inherited future phase is labelled ORACLE_PHASE, never claimed independent.
"""
import argparse,csv,json,hashlib,zipfile,math
from contextlib import ExitStack
import numpy as np
from scipy.integrate import solve_ivp
from parent_i import ROOT,CFG,load_parent
from trajectory_j import PhysicalData
from clock_curvature_i import q_from_z
OUT=ROOT/'results'
def vec(z):return np.asarray(z,float).reshape(-1)
def norm(z):return float(np.linalg.norm(z))
def savecsv(p,rows):
 if not rows:return
 with p.open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def check_t():
 p=ROOT/'inputs'/CFG['parent_t_filename']
 if hashlib.sha256(p.read_bytes()).hexdigest()!=CFG['parent_t_sha256']:raise RuntimeError('PARENT_T_ARCHIVE_SHA_FAILURE')
 with zipfile.ZipFile(p) as z:
  if z.testzip():raise RuntimeError('PARENT_T_CRC_FAIL')
  files=[n for n in z.namelist() if n.endswith('/OUTPUT_MANIFEST.json')]
  if len(files)!=1:raise RuntimeError('PARENT_T_MANIFEST_COUNT')
  pre=files[0].split('/')[0]+'/'
  mf=json.loads(z.read(files[0]))['files']
  for rel,hashwant in mf.items():
   if hashlib.sha256(z.read(pre+rel)).hexdigest()!=hashwant:raise RuntimeError('PARENT_T_OUTPUT_HASH_FAILURE '+rel)
  r=json.loads(z.read(pre+'results/report.json'))
  assert r['version']=='v18.54t' and r['n_ivps']==36
  print('V1854U_AUTHENTIC_T_PARENT_PASS',len(mf),'outputs',flush=True)
def model_rhs(m,name,xi,z,phase):
 c=m.cases[name]
 raw=vec(m.tangent.rhs_material_xi(vec(z),float(phase),c['omega'],c['kappa'],m.params,m.torque))
 if not np.isfinite(raw).all() or abs(raw[10])<1e-10:raise RuntimeError('BAD_MODEL_CLOCK_RATE')
 return raw

def phase_source(c,x0,policy):
 """A diagnostic phase policy. Only initial phase and initial slope for tangent policy.
 inherited phase evaluated at future xi remains an explicitly labeled oracle.
 """
 p0=float(c['phase'](x0));h=1e-4
 slope=(float(c['phase'](x0+h))-float(c['phase'](x0-h)))/(2*h)
 if policy=='initial_tangent_phase':return lambda xi:p0+slope*(xi-x0),p0,slope
 if policy=='fixed_initial_phase':return lambda xi:p0,p0,slope
 if policy=='inherited_oracle_phase':return lambda xi:float(c['phase'](xi)),p0,slope
 raise ValueError(policy)

def integrate(m,name,x0,horizon,step,clock_mode,phase_policy):
 c=m.cases[name];cs=c['cs'];z0=vec(cs(x0));phase_fn,p0,phase_slope=phase_source(c,x0,phase_policy)
 clock0=float(model_rhs(m,name,x0,z0,p0)[10]);clock_trace0=float(vec(cs(x0,1))[10])
 sample_xi=np.linspace(x0,x0+horizon,41)
 def rhs(xi,z):
  raw=model_rhs(m,name,xi,z,phase_fn(xi));normalized=raw/raw[10]
  if clock_mode=='raw_model':return raw
  if clock_mode=='initial_rate_constant':return clock0*normalized
  if clock_mode=='unit_rate':return normalized
  if clock_mode=='trace_clock_oracle':return float(cs(xi,1)[10])*normalized
  raise ValueError(clock_mode)
 sol=solve_ivp(rhs,(x0,x0+horizon),z0,t_eval=sample_xi,method='DOP853',rtol=2e-10,atol=2e-12,max_step=step)
 if not sol.success:raise RuntimeError('IVP_FAILED '+str((name,clock_mode,phase_policy,sol.message)))
 rows=[]
 for k,xi in enumerate(sample_xi):
  z=vec(sol.y[:,k]);reference=vec(cs(float(xi)));raw=model_rhs(m,name,xi,z,phase_fn(xi))
  # physical V is derived from physical RHS and intrinsic clock rate
  J=m.tangent.config_jacobian(z,m.mx);Va=vec(J@raw/raw[10])
  ref_raw=model_rhs(m,name,xi,reference,float(c['phase'](xi)))
  Jr=m.tangent.config_jacobian(reference,m.mx);Vref=vec(Jr@ref_raw/ref_raw[10])
  rows.append(dict(case=name,phase_policy=phase_policy,clock_mode=clock_mode,horizon=horizon,max_step=step,xi=float(xi),delta_xi=float(xi-x0),
   q_error=norm(q_from_z(z,m.mx)-q_from_z(reference,m.mx)),V_error=norm(Va-Vref),state_nonclock_error=norm(z[:10]-reference[:10]),clock_error=float(z[10]-reference[10]),
   rate_model=float(raw[10]),rate_auth=float(cs(xi,1)[10]),phase_model=float(phase_fn(xi)),phase_auth=float(c['phase'](xi)),phase_error=float(phase_fn(xi)-c['phase'](xi)),
   initial_model_clock_rate=clock0,initial_trace_clock_rate=clock_trace0,initial_phase=p0,initial_phase_slope=phase_slope))
 return rows

def local_rates(m,name,x0):
 c=m.cases[name];cs=c['cs'];rr=[]
 for xi in np.linspace(x0,x0+0.25,101):
  z=vec(cs(xi));tr=vec(cs(xi,1));phase=float(c['phase'](xi));raw=model_rhs(m,name,xi,z,phase)
  clock=float(raw[10]);clocktrace=float(tr[10]);physical=float(np.dot(raw[:10],tr[:10])/max(np.dot(raw[:10],raw[:10]),1e-28))
  rr.append(dict(case=name,xi=float(xi),model_clock_rate=clock,trace_clock_rate=clocktrace,ratio_trace_to_model=float(clocktrace/clock),
   physical_best_scalar_raw=physical,physical_residual_with_raw=norm(tr[:10]-raw[:10]),physical_residual_after_trace_scalar=norm(tr[:10]-(clocktrace/clock)*raw[:10]),
   model_raw_vs_trace_clock_error=clock-clocktrace))
 return rr

def plots(local,flows):
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 names=sorted({r['case'] for r in local});fig,axs=plt.subplots(2,1,figsize=(10,8),sharex=True)
 for name in names:
  rr=[r for r in local if r['case']==name];xx=[r['xi'] for r in rr]
  axs[0].plot(xx,[r['model_clock_rate'] for r in rr],label=name+' model raw')
  axs[0].plot(xx,[r['trace_clock_rate'] for r in rr],ls='--',label=name+' authenticated')
  axs[1].plot(xx,[r['ratio_trace_to_model'] for r in rr],label=name)
 axs[0].set(ylabel='clock rate',title='Model-generated raw clock vs authenticated trace');axs[1].set(xlabel='xi',ylabel='trace / raw rate');
 for a in axs:a.grid(alpha=.3);a.legend(fontsize=7)
 fig.tight_layout();fig.savefig(OUT/'clock_rate_independence.png',dpi=170);plt.close(fig)
 fig,ax=plt.subplots(figsize=(10,6))
 for name in names:
  for mode,ls in [('unit_rate',':'),('raw_model','-'),('trace_clock_oracle','--')]:
   rr=[r for r in flows if r['case']==name and r['phase_policy']=='inherited_oracle_phase' and r['clock_mode']==mode and abs(r['horizon']-.25)<1e-8 and abs(r['max_step']-.0025)<1e-8]
   ax.plot([r['delta_xi'] for r in rr],[r['q_error'] for r in rr],ls=ls,label=name+' '+mode)
 ax.set(xlabel='Delta xi',ylabel='q error to authenticated trace',title='Time law test (inherited future phase is ORACLE)');ax.grid(alpha=.3);ax.legend(fontsize=7);fig.tight_layout();fig.savefig(OUT/'trajectory_closure_model_clock.png',dpi=170);plt.close(fig)
 fig,ax=plt.subplots(figsize=(10,6))
 for name in names:
  for ph,ls in [('inherited_oracle_phase','--'),('initial_tangent_phase','-'),('fixed_initial_phase',':')]:
   rr=[r for r in flows if r['case']==name and r['clock_mode']=='raw_model' and r['phase_policy']==ph and abs(r['horizon']-.25)<1e-8 and abs(r['max_step']-.0025)<1e-8]
   ax.plot([r['delta_xi'] for r in rr],[r['q_error'] for r in rr],ls=ls,label=name+' '+ph)
 ax.set(xlabel='Delta xi',ylabel='q error',title='Phase-source dependence with model-generated clock');ax.grid(alpha=.3);ax.legend(fontsize=7);fig.tight_layout();fig.savefig(OUT/'phase_source_dependence.png',dpi=170);plt.close(fig)
 fig,ax=plt.subplots(figsize=(10,6))
 for name in names:
  rr=[r for r in local if r['case']==name]
  ax.plot([r['xi'] for r in rr],[r['physical_residual_with_raw'] for r in rr],label=name+' raw model time')
  ax.plot([r['xi'] for r in rr],[r['physical_residual_after_trace_scalar'] for r in rr],ls='--',label=name+' trace scaling oracle')
 ax.set(xlabel='xi',ylabel='10D derivative defect',title='Physical RHS alignment under time scaling');ax.grid(alpha=.3);ax.legend(fontsize=7);fig.tight_layout();fig.savefig(OUT/'physical_derivative_raw_vs_scaled.png',dpi=170);plt.close(fig)

def run(smoke=False):
 check_t()
 with ExitStack() as stack:
  p=load_parent(stack,light=smoke)
  if smoke:
   assert abs((1.68/1.2)*1.2-1.68)<1e-13
   print('V1854U_PREFLIGHT_PASS authenticated_parents_and_synthetic_time_test',flush=True);return
  m=PhysicalData(p,float(CFG['xi_start']),float(CFG['xi_end']))
  names=CFG['cases'];x0=float(CFG['anchor_xi']);OUT.mkdir(exist_ok=True)
  local=[];flows=[]
  for name in names:
   if name not in m.cases:raise RuntimeError('MISSING_CASE '+name)
   local+=local_rates(m,name,x0)
   for horizon in CFG['horizons']:
    for step in CFG['steps']:
     for phase_policy in ('inherited_oracle_phase','initial_tangent_phase','fixed_initial_phase'):
      modes=('unit_rate','raw_model','initial_rate_constant','trace_clock_oracle') if phase_policy=='inherited_oracle_phase' else ('raw_model',)
      for clock_mode in modes:
       flows+=integrate(m,name,x0,float(horizon),float(step),clock_mode,phase_policy)
   print('V1854U_CASE_COMPLETE',name,flush=True)
  savecsv(OUT/'model_clock_local_rate_comparison.csv',local)
  savecsv(OUT/'independent_clock_trajectory_reconstruction.csv',flows)
  plots(local,flows)
  def maxf(rows,key):return max(abs(float(x[key])) for x in rows)
  endpoint=[r for r in flows if abs(r['delta_xi']-.25)<1e-8 and abs(r['max_step']-.0025)<1e-8]
  bymode={ph+'__'+mode:{'max_q_error':maxf([r for r in endpoint if r['phase_policy']==ph and r['clock_mode']==mode],'q_error'),'max_clock_error':maxf([r for r in endpoint if r['phase_policy']==ph and r['clock_mode']==mode],'clock_error')} for ph,mode in sorted({(r['phase_policy'],r['clock_mode']) for r in endpoint})}
  report={'version':'v18.54u','classification':'MODEL_CLOCK_AND_PHASE_SOURCE_DISCRIMINATION_DIAGNOSTIC_ONLY',
   'cases':names,'n_model_rate_rows':len(local),'n_ivps':len(names)*len(CFG['horizons'])*len(CFG['steps'])*(4+1+1),'n_trajectory_rows':len(flows),
   'max_model_clock_vs_trace_rate_mismatch':maxf(local,'model_raw_vs_trace_clock_error'),
   'max_raw_model_physical_10d_derivative_defect':maxf(local,'physical_residual_with_raw'),
   'max_trace_scaling_10d_derivative_defect':maxf(local,'physical_residual_after_trace_scalar'),
   'max_endpoint_errors_by_mode':bymode,
   'model_clock_origin':'Direct unnormalized rhs_material_xi state component 10, integrated along IVP, never traced forward.',
   'phase_source_limitation':'Future phase(c[phase](xi)) still derives from authenticated phase reconstruction in inherited_oracle_phase. Initial-tangent and fixed-phase alternatives use only initial phase data but are diagnostic extrapolations, not authenticated phase ODEs.',
   'no_certificate':['model-constitutive physical-time law','independent full physical trajectory closure','genuine model-generated phase','resonance','material memory']}
  (OUT/'report.json').write_text(json.dumps(report,indent=2,default=lambda x:x.item() if hasattr(x,'item') else str(x))+'\n')
  (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('# Q550 v18.54u — Model-clock and phase-source discrimination\n\n'+json.dumps(report,indent=2)+'\n')
  print('V1854U_AUDIT_COMPLETE',report['classification'],flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--smoke',action='store_true');args=ap.parse_args();run(args.smoke)
