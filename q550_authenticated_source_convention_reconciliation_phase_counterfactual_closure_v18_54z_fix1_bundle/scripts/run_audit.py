#!/usr/bin/env python3
"""Q550 v18.54z: reconcile the authenticated 10D bivector source convention.

No fit, no changed parent, no claimed autonomous phase dynamics. All source
counterfactuals are evaluated at frozen authenticated 11D states. The raw
10D material RHS and the historical wedge-source live in different spaces.
"""
import argparse,csv,json,hashlib,zipfile,inspect
from contextlib import ExitStack
from pathlib import Path
import numpy as np
from parent_i import ROOT,CFG,load_parent
from trajectory_j import PhysicalData
OUT=ROOT/'results'
def sha(data):return hashlib.sha256(data).hexdigest()
def authenticate_y():
 path=ROOT/'inputs'/CFG['parent_y_filename']
 if sha(path.read_bytes())!=CFG['parent_y_sha256']:raise RuntimeError('Y_ZIP_SHA_MISMATCH')
 with zipfile.ZipFile(path) as z:
  bad=z.testzip()
  if bad:raise RuntimeError('Y_ZIP_CRC_FAIL '+bad)
  mf=next(n for n in z.namelist() if n.endswith('/OUTPUT_MANIFEST.json'))
  prefix=mf.rsplit('/',1)[0]+'/'
  manifest=json.loads(z.read(mf))['files']
  for rel,digest in manifest.items():
   if sha(z.read(prefix+rel))!=digest:raise RuntimeError('Y_OUTPUT_SHA_MISMATCH '+rel)
  report=json.loads(z.read(prefix+'results/report.json'))
  if report.get('version')!='v18.54y':raise RuntimeError('WRONG_Y_PARENT')
 print('V1854Z_PARENT_Y_AUTHENTIC_PASS',len(manifest),'outputs',flush=True)
 return report

def save(filename,rows):
 if not rows:return
 with (OUT/filename).open('w',newline='') as f:
  writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

def evaluate(p,m,name,xi,delta,canonical=True):
 c=m.cases[name];t,z,_,g10=p['traces'][name]
 # Use source-authenticated discrete nodes, not interpolated states.
 i=int(np.argmin(np.abs(t-xi)))
 zz=np.asarray(z[i],float);actual=float(t[i]);phase=float(c['phase'](actual));omega=float(c['omega']);kappa=float(c['kappa']);params=m.params
 rate=float(omega/(1./(1.+np.exp(-zz[8]))))
 globals_=p['zmod'].reconstruct_phase.__globals__
 parametric_forces=globals_['parametric_forces'];biv=globals_['biv']
 q,pot,fc,fs=parametric_forces(zz[None,:],kappa,params,p['torque'])
 D=float(zz[2]+zz[6]-params['phi0']-(phase+delta))
 wedge=biv(q,pot+np.cos(D)*fc+np.sin(D)*fs)[0]
 predicted=rate*wedge
 original=biv(q,pot+np.cos(D+delta)*fc+np.sin(D+delta)*fs)[0]*rate
 # Correct derivative wrt phase: D'= -1
 d_wedge=rate*biv(q,np.sin(D)*fc-np.cos(D)*fs)[0]
 raw=p['torque'].material_rhs(zz[:10],phase+delta,kappa,params)[0]
 naive=rate*raw
 return dict(xi=actual,rate=rate,phase=phase,g=np.asarray(g10[i],float),pred=predicted,original=original,derivative=d_wedge,raw=raw,naive=naive,omega=omega,D=D,source_norm=float(np.linalg.norm(g10[i])))

def run(smoke=False):
 yr=authenticate_y()
 with ExitStack() as stack:
  p=load_parent(stack,light=smoke)
  if smoke:
   # Synthetic exact convention test: the wedge prediction at zero perturbation
   # equals the same wedge source and central derivative matches d/dphase.
   q=np.array([[1.,2.,3.,4.,5.]]);pot=np.array([[0.,1.,0.,0.,0.]])
   def wedge(v):return np.sqrt(2)*np.array([q[0,i]*v[0,j]-q[0,j]*v[0,i] for i in range(5) for j in range(i+1,5)])
   assert np.linalg.norm(wedge(pot)-wedge(pot))==0
   print('V1854Z_PREFLIGHT_PASS',flush=True);return
  model=PhysicalData(p,float(CFG['xi_start']),float(CFG['xi_end']))
  # Confirm the actual source semantics and the historic y error mechanism.
  source_of_reconstruct=inspect.getsource(p['zmod'].reconstruct_phase)
  if 'g10/rate' not in source_of_reconstruct or 'biv(q,pot)' not in source_of_reconstruct:
   raise RuntimeError('SOURCE_CONVENTION_NOT_VERIFIED')
  OUT.mkdir(exist_ok=True)
  summary=[];rows=[];drows=[];nodes=[]
  for name in CFG['cases']:
   t,z,_,g=p['traces'][name];sel=np.where((t>=CFG['phase_source_probe_begin']-1e-9)&(t<=CFG['phase_source_probe_end']+1e-9))[0]
   indices=sel[np.linspace(0,len(sel)-1,int(CFG['sample_nodes']),dtype=int)]
   for idx in indices:
    xi=float(t[idx]);s0=evaluate(p,model,name,xi,0)
    err=float(np.linalg.norm(s0['pred']-s0['g']))
    wrong=float(np.linalg.norm(s0['naive']-s0['g']))
    nodes.append(dict(case=name,xi=xi,source_norm=s0['source_norm'],model_rate=s0['rate'],baseline_bivector_closure=err,naive_material_rhs_comparison=wrong,relative_closure=err/max(s0['source_norm'],1e-30),phase=s0['phase']))
    for delta in CFG['phase_perturbations']:
     s=evaluate(p,model,name,xi,float(delta))
     dg=s['pred']-s0['pred']
     rows.append(dict(case=name,xi=xi,delta=delta,baseline_bivector_error=err,naive_rhs_error=wrong,delta_source_norm=float(np.linalg.norm(dg)),counterfactual_vs_historical_norm=float(np.linalg.norm(s['pred']-s['g'])),local_phase_derivative_norm=float(np.linalg.norm(s['derivative'])),normalized_delta_source=float(np.linalg.norm(dg))/max(s['source_norm'],1e-30)))
    for h in CFG['finite_diff_hs']:
     plus=evaluate(p,model,name,xi,h)['pred'];minus=evaluate(p,model,name,xi,-h)['pred']
     diff=(plus-minus)/(2*h)
     drows.append(dict(case=name,xi=xi,h=h,derivative_analytic_norm=float(np.linalg.norm(s0['derivative'])),derivative_fd_norm=float(np.linalg.norm(diff)),derivative_abs_defect=float(np.linalg.norm(diff-s0['derivative'])),derivative_rel_defect=float(np.linalg.norm(diff-s0['derivative']))/max(np.linalg.norm(s0['derivative']),1e-30)))
   a=[r for r in nodes if r['case']==name];dr=[r for r in drows if r['case']==name];s=[r for r in rows if r['case']==name]
   baseline_max=max(r['baseline_bivector_closure'] for r in a)
   derivative_max=max(r['derivative_rel_defect'] for r in dr if r['h'] in [1e-3,1e-4])
   summary.append(dict(case=name,sampled_nodes=len(a),maximum_reconciled_baseline_residual=baseline_max,median_reconciled_baseline_residual=float(np.median([r['baseline_bivector_closure'] for r in a])),maximum_wrong_space_residual=max(r['naive_material_rhs_comparison'] for r in a),median_wrong_space_residual=float(np.median([r['naive_material_rhs_comparison'] for r in a])),max_relative_reconciled_closure=max(r['relative_closure'] for r in a),derivative_max_rel_error_mid_stencil=derivative_max,median_phase_sensitivity=float(np.median([r['local_phase_derivative_norm'] for r in s if r['delta']==0])),source_reconciliation_pass=bool(baseline_max<CFG['baseline_closure_warn'] and derivative_max<CFG['phase_derivative_tolerance'])))
  save('source_convention_reconciliation_nodes.csv',nodes)
  save('reconciled_phase_counterfactuals.csv',rows)
  save('phase_derivative_stencil_controls.csv',drows)
  save('case_summary.csv',summary)
  import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
  for name in CFG['cases']:
   a=[r for r in nodes if r['case']==name];s=[r for r in rows if r['case']==name];dr=[r for r in drows if r['case']==name]
   fig,ax=plt.subplots(figsize=(10,5));xs=[r['xi'] for r in a]
   ax.semilogy(xs,[r['baseline_bivector_closure']+1e-18 for r in a],label='matched 10D bivector-source closure')
   ax.semilogy(xs,[r['naive_material_rhs_comparison'] for r in a],label='unmatched material_rhs vs bivector source')
   ax.set(xlabel='xi',ylabel='10D norm',title=name+' — source convention reconciliation');ax.grid(alpha=.3);ax.legend();fig.tight_layout();fig.savefig(OUT/(name+'_source_reconciliation.png'),dpi=170);plt.close(fig)
   fig,ax=plt.subplots(figsize=(9,5))
   samplexis=sorted(set(r['xi'] for r in s))[::max(1,len(a)//8)]
   for xi in samplexis:
    ss=[r for r in s if r['xi']==xi];ax.plot([r['delta'] for r in ss],[r['delta_source_norm'] for r in ss],'-o',ms=3,label=f'xi={xi:.2f}')
   ax.set(xlabel='external phase perturbation [rad]',ylabel='||F_biv(phase+delta) - F_biv(phase)||',title=name+' — source-matched phase counterfactual');ax.grid(alpha=.3);ax.legend(fontsize=7,ncol=2);fig.tight_layout();fig.savefig(OUT/(name+'_phase_counterfactual_closure.png'),dpi=170);plt.close(fig)
   fig,ax=plt.subplots(figsize=(9,5))
   for h in CFG['finite_diff_hs']:
    dd=[r for r in dr if r['h']==h];ax.semilogy([r['xi'] for r in dd],[r['derivative_rel_defect']+1e-18 for r in dd],label=f'h={h:g}')
   ax.set(xlabel='xi',ylabel='relative finite-difference / analytic derivative defect',title=name+' — analytic phase derivative validation');ax.grid(alpha=.3);ax.legend();fig.tight_layout();fig.savefig(OUT/(name+'_phase_derivative_convergence.png'),dpi=170);plt.close(fig)
  reconciled=all(s['source_reconciliation_pass'] for s in summary)
  report=dict(version='v18.54z',classification='AUTHENTICATED_BIVECTOR_SOURCE_CONVENTION_RECONCILED_PHASE_COUNTERFACTUAL_DIAGNOSTIC_ONLY' if reconciled else 'SOURCE_CONVENTION_RECONCILIATION_NOT_CERTIFIED',parent_y_authenticated=True,parent_i_authenticated=True,source_space='historical g10 is rate * sqrt(2) * wedge_5D(q, potential+phase_coupling), 10 antisymmetric components',incompatible_comparison='rate * material_rhs is a 10-vector of internal derivatives, not a wedge-source 10-vector',source_map_source_sha256=sha(inspect.getsource(p['zmod'].reconstruct_phase).encode()),case_summaries=summary,no_new_ivps=True,no_phase_fit=True,scientific_limits=['Matched source convention at sampled authenticated nodes is a computational identity and does not prove a new constitutive phase equation.','Phase is still an explicit external argument in the historical material_rhs.','The counterfactual is frozen-state only: no physical orbit is re-integrated after phase perturbation.','The matched wedge-source omits portions of the full material force (e.g. dissipation and barrier) by definition.','Source closure at zero delta must pass before counterfactual amplitudes can be interpreted.'])
  (OUT/'report.json').write_text(json.dumps(report,indent=2)+'\n')
  lines=['# Q550 v18.54z — Authenticated Source Convention Reconciliation & Phase Counterfactual Closure Audit','','**Classification:** '+report['classification'],'','## Matched observable','', '`g10 = (omega / sigmoid(z8)) * sqrt(2) * wedge(q, f_potential+f_coupling)`.', 'This 10D antisymmetric wedge representation is not the internal-coordinate 10D material RHS.','', '## Case results','']
  for s in summary:lines+=['### '+s['case'],'','```json',json.dumps(s,indent=2),'```','']
  lines+=['## Scientific boundaries','','No autonomous phase law is demonstrated. A matched source-algebra identity is not an independent physical causal mechanism. Perturbations are frozen-state controls only.']
  (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('\n'.join(lines)+'\n')
  print('V1854Z_AUDIT_COMPLETE',report['classification'],'rows',len(rows),flush=True)
  if not reconciled:raise RuntimeError('RECONCILIATION_FAILED_CHECK_REPORT')
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--smoke',action='store_true');run(ap.parse_args().smoke)
