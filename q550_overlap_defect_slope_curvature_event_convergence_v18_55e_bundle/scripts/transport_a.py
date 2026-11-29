#!/usr/bin/env python3
"""Q550 v18.55a: oriented derivative of authenticated phase-coupled 10D wedge source.

The 10D vector has canonical bivector basis sqrt(2)(e_i wedge e_j). Comoving
comparison is induced by minimal rotations carrying unit q(xi_i) onto q(xi_j).
This is an explicit observational gauge, not a model-derived constitutive
connection or a claim about physical memory. No orbit IVPs or phase refits.
"""
import argparse,csv,json,hashlib,zipfile,inspect
from contextlib import ExitStack
from pathlib import Path
import numpy as np
from parent_i import ROOT,CFG,load_parent
from trajectory_j import PhysicalData
OUT=ROOT/'results'
PAIRS=[(i,j) for i in range(5) for j in range(i+1,5)]
def sha(b):return hashlib.sha256(b).hexdigest()
def check_z():
 path=ROOT/'inputs'/CFG['parent_z_filename']
 if sha(path.read_bytes())!=CFG['parent_z_sha256']:raise RuntimeError('Z_PARENT_ZIP_SHA_MISMATCH')
 with zipfile.ZipFile(path) as z:
  if z.testzip():raise RuntimeError('Z_PARENT_ZIP_CRC_FAIL')
  mf=next(n for n in z.namelist() if n.endswith('/OUTPUT_MANIFEST.json'))
  prefix=mf.rsplit('/',1)[0]+'/'
  m=json.loads(z.read(mf))['files']
  for rel,h in m.items():
   if sha(z.read(prefix+rel))!=h:raise RuntimeError('Z_PARENT_OUTPUT_SHA_FAIL '+rel)
  r=json.loads(z.read(prefix+'results/report.json'))
  if r.get('version')!='v18.54z' or any(not x['source_reconciliation_pass'] for x in r['case_summaries']):raise RuntimeError('Z_PARENT_NOT_RECONCILED')
 print('AUTHENTIC_V1854Z_FIX1_PARENT_PASS',len(m),'outputs',flush=True)
def csvout(name,rows):
 if not rows:return
 with (OUT/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def norm(x):return float(np.linalg.norm(x))
def wedge(q,f):return np.sqrt(2.)*np.array([q[i]*f[j]-q[j]*f[i] for i,j in PAIRS],float)
def biv_to_matrix(v):
 m=np.zeros((5,5));
 for k,(i,j) in enumerate(PAIRS):m[i,j]=v[k]/np.sqrt(2.);m[j,i]=-m[i,j]
 return m
def matrix_to_biv(m):return np.sqrt(2.)*np.array([m[i,j] for i,j in PAIRS],float)
def rotate_biv(v,R):return matrix_to_biv(R@biv_to_matrix(v)@R.T)
def minimal_q_rotation(qa,qb):
 a=qa/norm(qa);b=qb/norm(qb);c=float(a@b)
 if c < -0.95:raise RuntimeError('NEAR_ANTIPODAL_Q_NEEDS_FRAME_CHART')
 K=np.outer(b,a)-np.outer(a,b)
 R=np.eye(5)+K+K@K/(1.+c)
 if np.linalg.norm(R@a-b)>3e-10 or np.linalg.norm(R.T@R-np.eye(5))>3e-10:raise RuntimeError('Q_ROTATION_CONSTRUCTION_FAILURE')
 return R

def getrow(p,model,name,index):
 t,z,_,g=p['traces'][name]
 x=float(t[index]);zz=np.asarray(z[index],float);c=model.cases[name]
 ph=float(c['phase'](x));kap=float(c['kappa']);om=float(c['omega']);params=model.params
 globals_=p['zmod'].reconstruct_phase.__globals__; pf=globals_['parametric_forces'];biv=globals_['biv']
 q,pot,fc,fs=pf(zz[None,:],kap,params,p['torque'])
 q=q[0];pot=pot[0];fc=fc[0];fs=fs[0]
 D=float(zz[2]+zz[6]-params['phi0']-ph)
 rate=float(om/(1./(1.+np.exp(-zz[8]))))
 f=pot+np.cos(D)*fc+np.sin(D)*fs
 source=rate*wedge(q,f)
 # dD/dphase=-1; explicit fixed-state partial derivative
 dsource=rate*wedge(q,np.sin(D)*fc-np.cos(D)*fs)
 reference=np.asarray(g[index],float)
 err=norm(source-reference)
 if err>float(CFG['baseline_closure_warn']):raise RuntimeError(f'AUTHENTIC_SOURCE_BASELINE_NOT_CLOSED {name} {x} {err}')
 h=1e-4
 pp=rate*wedge(q,pot+np.cos(D-h)*fc+np.sin(D-h)*fs)
 pm=rate*wedge(q,pot+np.cos(D+h)*fc+np.sin(D+h)*fs)
 dcheck=norm((pp-pm)/(2*h)-dsource)/max(norm(dsource),1e-30)
 if dcheck>float(CFG['phase_derivative_tolerance']):raise RuntimeError('PHASE_DERIVATIVE_FAILED')
 return dict(xi=x,index=int(index),q=q,g=source,dp=dsource,dp_norm=norm(dsource),source_error=err,fd_relative_error=dcheck,phase=ph)

def compute(p,model,smoke):
 OUT.mkdir(exist_ok=True)
 all_nodes=[];all_edges=[];summary=[];plots={}
 for name in CFG['cases']:
  t,z,_,g=p['traces'][name]
  valid=np.where((t>=CFG['phase_probe_start'])&(t<=CFG['phase_probe_stop']))[0]
  if len(valid)<CFG['sample_nodes']:raise RuntimeError('INSUFFICIENT_AUTHENTIC_NODES')
  indices=np.unique(valid[np.linspace(0,len(valid)-1,int(CFG['sample_nodes']),dtype=int)])
  samples=[getrow(p,model,name,int(i)) for i in indices]
  threshold=float(CFG['min_sensitivity_relative'])*max(x['dp_norm'] for x in samples)
  for x in samples:
   all_nodes.append(dict(case=name,xi=x['xi'],phase=x['phase'],source_norm=norm(x['g']),source_closure=x['source_error'],phase_sensitivity=x['dp_norm'],phase_derivative_fd_defect=x['fd_relative_error'],direction_defined=bool(x['dp_norm']>threshold)))
  prev=None;validpairs=0;max_lab=0;max_kin=0;max_rate=0
  for a,b in zip(samples[:-1],samples[1:]):
   if min(a['dp_norm'],b['dp_norm'])<=threshold:
    all_edges.append(dict(case=name,xi_mid=.5*(a['xi']+b['xi']),xi_step=b['xi']-a['xi'],direction_defined=False,lab_angle_deg=float('nan'),q_aligned_angle_deg=float('nan'),frame_explained_rad=float('nan'),q_angle_deg=float('nan'),relative_magnitude_change=float('nan'),q_rotated_component_norm=float('nan'),transport_residual_norm=float('nan'),transport_rate_per_xi=float('nan'),source_closure_max=max(a['source_error'],b['source_error'])))
    continue
   u=a['dp']/a['dp_norm'];v=b['dp']/b['dp_norm'];R=minimal_q_rotation(a['q'],b['q']);ut=rotate_biv(u,R)
   lab=float(np.arccos(np.clip(u@v,-1,1)));aligned=float(np.arccos(np.clip(ut@v,-1,1)))
   qangle=float(np.arccos(np.clip((a['q']@b['q'])/norm(a['q'])/norm(b['q']),-1,1)))
   frame=float(np.arccos(np.clip(u@ut,-1,1)))
   residual=norm(v-ut);rate=residual/(b['xi']-a['xi'])
   max_lab=max(max_lab,np.degrees(lab));max_kin=max(max_kin,np.degrees(aligned));max_rate=max(max_rate,rate);validpairs+=1
   all_edges.append(dict(case=name,xi_mid=.5*(a['xi']+b['xi']),xi_step=b['xi']-a['xi'],direction_defined=True,lab_angle_deg=float(np.degrees(lab)),q_aligned_angle_deg=float(np.degrees(aligned)),frame_explained_rad=frame,q_angle_deg=float(np.degrees(qangle)),relative_magnitude_change=float(b['dp_norm']/a['dp_norm']-1.),q_rotated_component_norm=norm(ut-u),transport_residual_norm=residual,transport_rate_per_xi=rate,source_closure_max=max(a['source_error'],b['source_error'])))
  # cumulative product of successive minimal q-rotations, compared to endpoint only; q-frame path-dependence / holonomy diagnostic
  C=np.eye(5)
  for a,b in zip(samples[:-1],samples[1:]): C=minimal_q_rotation(a['q'],b['q'])@C
  direct=minimal_q_rotation(samples[0]['q'],samples[-1]['q'])
  holonomy=float(np.linalg.norm(C-direct,ord='fro'))
  a=samples[0];b=samples[-1]
  unit_a=a['dp']/max(a['dp_norm'],1e-30);unit_b=b['dp']/max(b['dp_norm'],1e-30)
  endpoint_lab=float(np.degrees(np.arccos(np.clip(unit_a@unit_b,-1,1))))
  endpoint_chain=float(np.degrees(np.arccos(np.clip(rotate_biv(unit_a,C)@unit_b,-1,1))))
  endpoint_direct=float(np.degrees(np.arccos(np.clip(rotate_biv(unit_a,direct)@unit_b,-1,1))))
  summ=dict(case=name,n_nodes=len(samples),n_valid_edges=validpairs,min_sensitivity=min(x['dp_norm'] for x in samples),max_sensitivity=max(x['dp_norm'] for x in samples),max_source_reconciliation=max(x['source_error'] for x in samples),max_phase_derivative_fd_error=max(x['fd_relative_error'] for x in samples),max_lab_direction_step_deg=max_lab,max_q_aligned_direction_step_deg=max_kin,max_q_aligned_transport_rate=max_rate,endpoint_lab_angle_deg=endpoint_lab,endpoint_stepwise_q_transport_angle_deg=endpoint_chain,endpoint_direct_q_transport_angle_deg=endpoint_direct,q_frame_path_holonomy_fro=holonomy,transport_is_constitutive=False)
  summary.append(summ)
  plots[name]=(samples,[r for r in all_edges if r['case']==name])
 csvout('phase_source_direction_nodes.csv',all_nodes);csvout('oriented_phase_source_transport_edges.csv',all_edges);csvout('case_summary.csv',summary)
 import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
 for name,(samples,edges) in plots.items():
  clean=[r for r in edges if r['direction_defined']];xx=[r['xi_mid'] for r in clean]
  fig,ax=plt.subplots(figsize=(10,5));ax.plot(xx,[r['lab_angle_deg'] for r in clean],label='laboratory 10D adjacent angle');ax.plot(xx,[r['q_aligned_angle_deg'] for r in clean],label='q-minimal-rotation aligned adjacent angle');ax.plot(xx,[np.degrees(r['frame_explained_rad']) for r in clean],label='q-frame action on source direction');ax.set(xlabel='xi midpoint',ylabel='degrees per sample step',title=name+' — directional transport / moving-frame split');ax.legend();ax.grid(alpha=.25);fig.tight_layout();fig.savefig(OUT/(name+'_directional_transport.png'),dpi=160);plt.close(fig)
  fig,ax=plt.subplots(figsize=(10,5));ax.plot(xx,[r['transport_rate_per_xi'] for r in clean],label='q-aligned residual ||du|| / dxi');ax.plot(xx,[abs(r['relative_magnitude_change'])/r['xi_step'] for r in clean],label='relative amplitude-change rate');ax.set(xlabel='xi midpoint',ylabel='rate per xi',title=name+' — oriented transport vs amplitude modulation');ax.legend();ax.grid(alpha=.25);fig.tight_layout();fig.savefig(OUT/(name+'_transport_rate_and_amplitude.png'),dpi=160);plt.close(fig)
  fig,ax=plt.subplots(figsize=(10,5));ax.plot([x['xi'] for x in samples],[x['dp_norm'] for x in samples],label='||d(g10)/dphase||');ax2=ax.twinx();ax2.semilogy([x['xi'] for x in samples],[x['source_error']+1e-18 for x in samples],linestyle='--',color='tab:orange',label='source closure');ax.set(xlabel='xi',ylabel='phase derivative norm',title=name+' — sensitivity and authenticated baseline');ax2.set_ylabel('source reconciliation residual');ax.grid(alpha=.25);fig.tight_layout();fig.savefig(OUT/(name+'_phase_sensitivity_and_source_closure.png'),dpi=160);plt.close(fig)
  fig,ax=plt.subplots(figsize=(9,5));mat=np.vstack([x['dp']/max(x['dp_norm'],1e-30) for x in samples]);im=ax.imshow(mat.T,aspect='auto',origin='lower',extent=[samples[0]['xi'],samples[-1]['xi'],-.5,9.5],cmap='coolwarm',vmin=-1,vmax=1);ax.set(xlabel='xi',ylabel='canonical bivector component index 0..9',title=name+' — oriented source direction components');fig.colorbar(im,ax=ax,label='unit-vector component');fig.tight_layout();fig.savefig(OUT/(name+'_oriented_source_components.png'),dpi=160);plt.close(fig)
 report=dict(version='v18.55a',classification='LAB_FIXED_AND_Q_MINIMAL_ROTATION_ORIENTED_SOURCE_TRANSPORT_DIAGNOSTIC_ONLY',source_definition='authenticated g10 = rate sqrt(2) wedge(q,f); a = partial_external_phase g10 at frozen authenticated states',geometry='fixed canonical 10D bivector basis; q-conditioned minimum 5D rotation induces a 10D bivector rotation; not a derived mass-metric connection',cases=summary,authenticated_v1854z_parent=True,authenticated_v1854i_parent=True,no_ivps=True,no_phase_refit=True,limits=['Endpoint q-minimal rotation differs from stepwise composition; the difference is gauge/path dependence, not a material holonomy certificate.','Comparing canonical bivector components uses the chosen 5D physical Cartesian embedding, not intrinsic constitutive parallel transport.','The derivative is a frozen-state response to a prescribed external phase, not a generated autonomous phase law.','Time derivatives and directional variation along an orbit do not by themselves prove memory or a causal material transport law.','Near-zero phase sensitivity makes normalized direction ill-conditioned; such edges are excluded and counted.'])
 (OUT/'report.json').write_text(json.dumps(report,indent=2)+'\n')
 lines=['# Q550 v18.55a — Oriented Phase-Source Transport & Moving-Frame Directional Audit','',f"**Classification:** `{report['classification']}`",'', '## Two frames, one fixed-state source derivative','','In the laboratory chart, the 10D oriented derivative is measured in the canonical 5D exterior-square basis. In the comoving comparison, each step uses the minimal SO(5) rotation mapping qhat_i to qhat_j, and applies its exterior-square action on the 10D vector.','','The difference between these comparisons is a **reference-frame sensitivity**, not a certified physical connection.','','## Cases']
 for x in summary:lines.extend(['',f"- **{x['case']}**: max lab step={x['max_lab_direction_step_deg']:.7g} deg; max q-aligned step={x['max_q_aligned_direction_step_deg']:.7g} deg; endpoint lab={x['endpoint_lab_angle_deg']:.7g} deg; chained frame={x['endpoint_stepwise_q_transport_angle_deg']:.7g} deg; direct frame={x['endpoint_direct_q_transport_angle_deg']:.7g} deg; path-frame defect={x['q_frame_path_holonomy_fro']:.7g}."])
 lines.extend(['','## Non-claims']+['- '+l for l in report['limits']]);(OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('\n'.join(lines)+'\n')
 print('V1855A_AUDIT_COMPLETE',len(all_nodes),'nodes',len(all_edges),'edges',flush=True)

def smoke_test():
 q=np.array([1.,2.,3.,4.,5.]);p=np.array([1.,-1.,.3,.2,.0]);R=minimal_q_rotation(q,p)
 v=np.arange(10,dtype=float);assert abs(norm(v)-norm(rotate_biv(v,R)))<1e-10
 X=biv_to_matrix(v);assert norm(matrix_to_biv(X)-v)<1e-12
 a=wedge(q,p);assert norm(a-rotate_biv(a,np.eye(5)))<1e-12
 print('V1855A_SYNTHETIC_BIVECTOR_TRANSPORT_PASS',flush=True)
def run(smoke=False):
 check_z();smoke_test()
 with ExitStack() as stack:
  p=load_parent(stack,light=smoke)
  if smoke:
   print('V1855A_PREFLIGHT_PASS',flush=True);return
  model=PhysicalData(p,float(CFG['phase_probe_start']),float(CFG['phase_probe_stop']))
  compute(p,model,smoke)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--smoke',action='store_true');run(ap.parse_args().smoke)
