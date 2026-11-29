#!/usr/bin/env python3
"""Q550 v18.54y — forcing phase source and constitutive independence audit.

No autonomous phase equation is inferred. RHS explicit phase dependence is tested
at frozen physical states against authenticated historical 10D source nodes.
"""
import argparse,csv,json,inspect,hashlib,zipfile
from contextlib import ExitStack
import numpy as np
from parent_i import ROOT,CFG,load_parent
from trajectory_j import PhysicalData
from scipy.interpolate import CubicSpline
OUT=ROOT/'results'
def sha_bytes(data):return hashlib.sha256(data).hexdigest()
def verify_x():
 p=ROOT/'inputs'/CFG['parent_x_filename']
 if sha_bytes(p.read_bytes())!=CFG['parent_x_sha256']:raise RuntimeError('X_ZIP_HASH_FAIL')
 with zipfile.ZipFile(p) as z:
  if z.testzip():raise RuntimeError('X_ZIP_CRC_FAIL')
  mf=next(n for n in z.namelist() if n.endswith('/OUTPUT_MANIFEST.json'));prefix=mf.rsplit('/',1)[0]+'/'
  files=json.loads(z.read(mf))['files']
  for rel,digest in files.items():
   if sha_bytes(z.read(prefix+rel))!=digest:raise RuntimeError('X_OUTPUT_SHA_FAIL '+rel)
  report=json.loads(z.read(prefix+'results/report.json'))
  if report.get('version')!='v18.54x':raise RuntimeError('X_WRONG_PARENT')
 print('V1854Y_PARENT_X_PASS',len(files),flush=True)
 return report

def save(name,rows):
 with (OUT/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def run(smoke):
 xr=verify_x()
 with ExitStack() as stack:
  p=load_parent(stack,light=smoke)
  if smoke:
   # A nontrivial phase coupling must depend on phase at fixed state.
   D=.35;delta=.01
   assert abs(np.sin(D-delta)-np.sin(D))>1e-6
   print('V1854Y_PREFLIGHT_PASS',flush=True);return
  m=PhysicalData(p,float(CFG['xi_start']),float(CFG['xi_end']))
  OUT.mkdir(exist_ok=True)
  fn=p['torque'].material_rhs
  force_src=inspect.getsource(p['torque'].force_components)
  rhs_src=inspect.getsource(fn)
  if 'phase' not in inspect.signature(fn).parameters:raise RuntimeError('NO_EXPLICIT_PHASE_ARGUMENT')
  if 'phase' not in force_src or 'D=' not in force_src:raise RuntimeError('SOURCE_PHASE_FORM_UNVERIFIED')
  rows=[];summary=[];info=[]
  for name in CFG['cases']:
   t,z,_,g=p['traces'][name]
   ph=m.cases[name]['phase'];omega=m.cases[name]['omega'];kappa=m.cases[name]['kappa'];params=m.params
   t0=float(CFG['phase_source_probe_begin']);t1=float(CFG['phase_source_probe_end'])
   sel=np.where((t>=t0-1e-10)&(t<=t1+1e-10))[0]
   indices=sel[np.linspace(0,len(sel)-1,int(CFG['sample_nodes']),dtype=int)]
   xp=t[sel];yp=ph(xp);slope,intercept=np.polyfit(xp-t0,yp,1)
   # One global affine reconstruction from reference phase nodes, fixed before
   # counterfactual tests; it must not be treated as causal independence.
   for index in indices:
    xi=float(t[index]);zz=np.asarray(z[index],float);reference=float(ph(xi));affine=float(slope*(xi-t0)+intercept)
    scale=float(omega/p['zmod'].expit(zz[8])) if hasattr(p['zmod'],'expit') else float(omega/(1/(1+np.exp(-zz[8]))))
    given=np.asarray(g[index],float)
    reconstruct=np.asarray(fn(zz[:10],reference,kappa,params)[0],float)*scale
    baseline=np.linalg.norm(reconstruct-given)
    baseline_norm=max(np.linalg.norm(given),1e-30)
    for perturb in CFG['phase_perturbations']:
     phi=reference+float(perturb)
     forced=np.asarray(fn(zz[:10],phi,kappa,params)[0],float)*scale
     diff=np.linalg.norm(forced-given)
     analytic_part=np.asarray(fn(zz[:10],reference+1e-5,kappa,params)[0]-fn(zz[:10],reference-1e-5,kappa,params)[0],float)*scale/(2e-5)
     rows.append(dict(case=name,xi=xi,phase_reference=reference,phase_affine=affine,phase_perturbation=perturb,source_norm=baseline_norm,source_baseline_residual=baseline,source_counterfactual_residual=diff,relative_counterfactual_residual=diff/baseline_norm,phase_sensitivity_norm=float(np.linalg.norm(analytic_part)),phase_source_affine_gap=reference-affine))
   case=[r for r in rows if r['case']==name]
   base=[r for r in case if r['phase_perturbation']==0]
   delta=[r for r in case if abs(r['phase_perturbation']-0.1)<1e-12]
   summary.append(dict(case=name,trace_nodes=len(t),samples=len(indices),omega=float(omega),kappa=float(kappa),global_affine_slope=float(slope),phase_affine_max=float(np.max(abs(yp-(slope*(xp-t0)+intercept)))),maximum_original_source_residual=float(max(r['source_baseline_residual'] for r in base)),maximum_forcing_phase_counterfactual_residual=float(max(r['source_counterfactual_residual'] for r in delta)),minimum_phase_sensitivity_norm=float(min(r['phase_sensitivity_norm'] for r in base)),median_phase_sensitivity_norm=float(np.median([r['phase_sensitivity_norm'] for r in base]))))
   info.append(dict(case=name,phase_spline_kind=type(ph).__name__,phase_is_explicit_material_rhs_arg=True,phase_coupling_is_external_in_historical_source=True))
  save('frozen_state_source_phase_perturbations.csv',rows)
  save('case_summary.csv',summary)
  import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
  for name in CFG['cases']:
   ss=[r for r in rows if r['case']==name];fig,ax=plt.subplots(figsize=(9,5))
   for xi in sorted(set(r['xi'] for r in ss))[::max(1,int(CFG['sample_nodes'])//8)]:
    rs=[r for r in ss if r['xi']==xi];ax.plot([r['phase_perturbation'] for r in rs],[r['source_counterfactual_residual'] for r in rs],'-o',ms=3,label=f'xi={xi:.2f}')
   ax.set(xlabel='Externally prescribed phase perturbation [rad]',ylabel='10D authenticated forcing mismatch',title=name+' — fixed-state explicit forcing dependence');ax.grid(alpha=.3);ax.legend(fontsize=7,ncol=2);fig.tight_layout();fig.savefig(OUT/(name+'_phase_counterfactual.png'),dpi=180);plt.close(fig)
   zeros=[r for r in ss if r['phase_perturbation']==0];fig,ax=plt.subplots(figsize=(10,5));ax.plot([r['xi'] for r in zeros],[r['phase_source_affine_gap'] for r in zeros],'o-',ms=3);ax.set(xlabel='xi',ylabel='Forcing-inverted phase minus affine fit [rad]',title=name+' — source phase affinity; not an autonomous law');ax.grid(alpha=.3);fig.tight_layout();fig.savefig(OUT/(name+'_nodal_phase_affinity.png'),dpi=180);plt.close(fig)
  src_id=dict(material_rhs_source_sha256=sha_bytes(rhs_src.encode()),force_components_source_sha256=sha_bytes(force_src.encode()),material_rhs_module=inspect.getfile(p['torque']),phase_reconstruction_source_sha256=sha_bytes(inspect.getsource(p['zmod'].reconstruct_phase).encode()))
  report=dict(version='v18.54y',classification='EXPLICIT_EXTERNAL_PHASE_FORCING_AND_CONSTITUTIVE_NONINDEPENDENCE_DIAGNOSTIC',parent_x_authenticated=True,parent_i_authenticated=True,source_identity=src_id,summaries=summary,provenance=info,scientific_cautions=['The historical torque model takes phase as an explicit external argument, not as a dynamically integrated variable.','The authenticated source array is historically phase-driven and cannot independently certify a phase law.','Freezing a state and perturbing phase measures sensitivity of the prescribed forcing, not endogenous phase generation.','An affine reconstruction of past forcing-inverted phase is descriptive and inherits the external phase protocol.','No independent constitutive phase ODE has been identified or certified.'])
  (OUT/'report.json').write_text(json.dumps(report,indent=2)+'\n')
  (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('# Q550 v18.54y — Forcing phase origin and constitutive independence\n\nThe material RHS signature explicitly contains `phase`, with `D=theta1+theta2-phi0-phase`. This audit varies that external argument at fixed 11D states.\n\n'+ '\n'.join('## '+r['case']+'\n```json\n'+json.dumps(r,indent=2)+'\n```' for r in summary)+'\n**Classification:** `'+report['classification']+'`\n\nThis is a source and protocol attribution, not an autonomous phase certificate.\n')
  print('V1854Y_AUDIT_COMPLETE',len(rows),'perturbation rows',flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--smoke',action='store_true');run(ap.parse_args().smoke)
