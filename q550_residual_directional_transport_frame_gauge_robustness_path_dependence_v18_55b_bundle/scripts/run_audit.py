#!/usr/bin/env python3
"""v18.55b — compare gauge-conditional oriented transport and path dependence."""
import argparse,csv,hashlib,json,zipfile
from contextlib import ExitStack
from pathlib import Path
import numpy as np
from parent_i import ROOT,CFG,load_parent
from trajectory_j import PhysicalData
from transport_a import check_z,smoke_test,getrow,rotate_biv,minimal_q_rotation,norm,wedge
OUT=ROOT/'results'

def check_a():
 p=ROOT/'inputs'/CFG['parent_a_filename'];h=hashlib.sha256(p.read_bytes()).hexdigest()
 if h!=CFG['parent_a_sha256']:raise RuntimeError('PARENT_A_SHA_MISMATCH')
 with zipfile.ZipFile(p) as z:
  if z.testzip():raise RuntimeError('PARENT_A_ZIP_CRC_FAIL')
  mname=next(n for n in z.namelist() if n.endswith('/OUTPUT_MANIFEST.json'))
  prefix=mname.rsplit('/',1)[0]+'/'
  m=json.loads(z.read(mname))['files']
  for key,expected in m.items():
   if hashlib.sha256(z.read(prefix+key)).hexdigest()!=expected:raise RuntimeError('PARENT_A_OUTPUT_SHA_MISMATCH '+key)
  report=json.loads(z.read(prefix+'results/report.json'))
  if report.get('version')!='v18.55a':raise RuntimeError('PARENT_A_WRONG_VERSION')
 print('AUTHENTIC_V1855A_PARENT_PASS',len(m),'outputs',flush=True)

def angle(a,b):
 x=float(np.clip(np.dot(a,b)/max(norm(a)*norm(b),1e-30),-1,1))
 return float(np.degrees(np.arccos(x)))
def plane_stabilizer(q,theta):
 """SO(5) rotation in an explicitly chosen 2-plane perpendicular to q."""
 u=np.asarray(q,float)/norm(q)
 E=np.eye(5);proj=E-np.outer(u,u)
 candidates=[proj[:,i] for i in range(5)]
 e=max(candidates,key=norm);e=e/norm(e)
 fs=[v-(v@e)*e for v in candidates];f=max(fs,key=norm);f=f/norm(f)
 c=np.cos(theta);s=np.sin(theta)
 R=np.eye(5)+(c-1)*(np.outer(e,e)+np.outer(f,f))+s*(np.outer(f,e)-np.outer(e,f))
 if norm(R@u-u)>1e-10 or norm(R.T@R-np.eye(5))>1e-10:raise RuntimeError('GAUGE_STABILIZER_FAIL')
 return R

def vector_rows(path,rows):
 if not rows:return
 with (OUT/path).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def get_samples(p,model,case,n):
 t,*_=p['traces'][case]
 inds=np.where((t>=CFG['phase_probe_start'])&(t<=CFG['phase_probe_stop']))[0]
 if len(inds)<n:raise RuntimeError('INSUFFICIENT_NODES')
 indexes=np.unique(inds[np.linspace(0,len(inds)-1,n,dtype=int)])
 return [getrow(p,model,case,int(i)) for i in indexes]

def evaluate(case,points,n,all_edges,all_gauge):
 base=points[0]['q'];U0=points[0]['dp']/points[0]['dp_norm'];Uend=points[-1]['dp']/points[-1]['dp_norm']
 # The q-radial chart uses R(q0 -> qi) with no accumulated path rotation.
 G=[minimal_q_rotation(base,v['q']) for v in points]
 twists=CFG['gauge_twists']
 gauge_frames={str(tw):[r@plane_stabilizer(base,tw*(v['xi']-points[0]['xi'])/(points[-1]['xi']-points[0]['xi'])) for v,r in zip(points,G)] for tw in twists}
 C=np.eye(5)
 maxlab=0.;maxmin=0.;maxrad=0.;summin=0.;sumrad=0.;total=0.
 min_edges=[]
 for j,(a,b) in enumerate(zip(points[:-1],points[1:])):
  ua=a['dp']/a['dp_norm'];ub=b['dp']/b['dp_norm']
  Rmin=minimal_q_rotation(a['q'],b['q']); C=Rmin@C
  Rrad=G[j+1]@G[j].T
  Am=angle(rotate_biv(ua,Rmin),ub);Ar=angle(rotate_biv(ua,Rrad),ub);Al=angle(ua,ub)
  span=b['xi']-a['xi'];summin+=np.radians(Am);sumrad+=np.radians(Ar);total+=span
  maxlab=max(maxlab,Al);maxmin=max(maxmin,Am);maxrad=max(maxrad,Ar)
  e=dict(case=case,n_nodes=n,xi_mid=(a['xi']+b['xi'])/2,delta_xi=span,lab_step_deg=Al,q_minimal_step_deg=Am,q_radial_step_deg=Ar,q_minimal_rate_rad_per_xi=np.radians(Am)/span,q_radial_rate_rad_per_xi=np.radians(Ar)/span)
  all_edges.append(e);min_edges.append(e)
  if n==CFG['primary_nodes']:
   for tw,frames in gauge_frames.items():
    RR=frames[j+1]@frames[j].T
    all_gauge.append(dict(case=case,xi_mid=e['xi_mid'],twist_radians_at_endpoint=float(tw),gauge_step_deg=angle(rotate_biv(ua,RR),ub),q_radial_step_deg=Ar,q_minimal_step_deg=Am))
 direct=G[-1];fro=float(np.linalg.norm(C-direct,ord='fro'))
 record=dict(case=case,n_nodes=n,xi_span=total,max_lab_step_deg=maxlab,max_minimal_step_deg=maxmin,max_radial_step_deg=maxrad,integrated_minimal_directional_path_rad=summin,integrated_radial_directional_path_rad=sumrad,endpoint_lab_angle_deg=angle(U0,Uend),endpoint_q_minimal_chain_deg=angle(rotate_biv(U0,C),Uend),endpoint_q_radial_deg=angle(rotate_biv(U0,direct),Uend),operator_minimal_chain_minus_radial_fro=fro,source_reconciliation_max=max(v['source_error'] for v in points),min_phase_sensitivity=min(v['dp_norm'] for v in points))
 for tw,frames in gauge_frames.items():
  record['endpoint_twist_'+str(tw)+'_deg']=angle(rotate_biv(U0,frames[-1]@frames[0].T),Uend)
 return record

def plots(case,rows,edges,gauges):
 import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
 from matplotlib.ticker import ScalarFormatter
 key=case.replace('/','_')
 r=[e for e in edges if e['case']==case and e['n_nodes']==CFG['primary_nodes']];x=[e['xi_mid'] for e in r]
 fig,ax=plt.subplots(figsize=(10,5));ax.plot(x,[e['lab_step_deg'] for e in r],label='fixed 10D chart');ax.plot(x,[e['q_minimal_step_deg'] for e in r],label='q-minimal step');ax.plot(x,[e['q_radial_step_deg'] for e in r],label='q-radial anchored');ax.set(xlabel='xi',ylabel='degrees per step',title=case+' — three reference frames');ax.legend();ax.grid(alpha=.25);fig.tight_layout();fig.savefig(OUT/(key+'_three_frames.png'),dpi=175);plt.close(fig)
 fig,ax=plt.subplots(figsize=(10,5));g=[e for e in gauges if e['case']==case]
 for tw in CFG['gauge_twists']:
  gg=[e for e in g if e['twist_radians_at_endpoint']==tw];ax.plot([e['xi_mid'] for e in gg],[e['gauge_step_deg'] for e in gg],label='SO(4) endpoint twist '+str(tw)+' rad')
 ax.set(xlabel='xi',ylabel='gauge-dependent residual degrees per step',title=case+' — stabilizer gauge stress test');ax.legend();ax.grid(alpha=.25);fig.tight_layout();fig.savefig(OUT/(key+'_gauge_stress.png'),dpi=175);plt.close(fig)
 rr=sorted([v for v in rows if v['case']==case],key=lambda v:v['n_nodes']);nn=[v['n_nodes'] for v in rr]
 fig,ax=plt.subplots(figsize=(10,5));ax.plot(nn,[v['endpoint_q_minimal_chain_deg'] for v in rr],'o-',label='stepwise q-minimal endpoint');ax.plot(nn,[v['endpoint_q_radial_deg'] for v in rr],'o-',label='q-radial anchored endpoint');ax.plot(nn,[v['endpoint_lab_angle_deg'] for v in rr],'o--',label='fixed chart endpoint');ax.set(xlabel='sample nodes',ylabel='endpoint direction angle (degrees)',title=case+' — resolution sensitivity and path ordering');ax.legend();ax.grid(alpha=.25);fig.tight_layout();fig.savefig(OUT/(key+'_sampling_convergence.png'),dpi=175);plt.close(fig)
 fig,ax=plt.subplots(figsize=(10,5));ax.plot(nn,[v['operator_minimal_chain_minus_radial_fro'] for v in rr],'o-',label='SO(5) operator Frobenius gap');ax.set(xlabel='sample nodes',ylabel='Frobenius norm (not degrees)',title=case+' — q-reference path dependence');ax.legend();ax.grid(alpha=.25);fig.tight_layout();fig.savefig(OUT/(key+'_operator_path_dependence.png'),dpi=175);plt.close(fig)

def run(smoke=False):
 check_a();check_z();smoke_test()
 # Pure matrix smoke: a stabilizer leaves q invariant and the anchored gauge telescopes.
 a=np.array([1.,2.,3.,4.,5.]);b=np.array([1.,3.,2.,4.,5.]);d=np.array([3.,1.,2.,4.,5.])
 G0=np.eye(5);G1=minimal_q_rotation(a,b);G2=minimal_q_rotation(a,d)
 if norm((G2@G1.T)@G1-G2)>1e-11:raise RuntimeError('RADIAL_TELESCOPING_FAIL')
 plane_stabilizer(a,.25)
 print('V1855B_FRAME_GAUGE_SYNTHETIC_PASS',flush=True)
 with ExitStack() as stack:
  p=load_parent(stack,light=smoke)
  if smoke:
   print('V1855B_PREFLIGHT_PASS',flush=True);return
  model=PhysicalData(p,float(CFG['phase_probe_start']),float(CFG['phase_probe_stop']))
  OUT.mkdir(exist_ok=True)
  edges=[];gauges=[];summaries=[]
  for case in CFG['cases']:
   for n in CFG['sampling_grids']:
    ss=get_samples(p,model,case,n)
    summaries.append(evaluate(case,ss,n,edges,gauges))
   plots(case,summaries,edges,gauges)
  vector_rows('frame_gauge_edge_comparison.csv',edges)
  vector_rows('stabilizer_gauge_response.csv',gauges)
  vector_rows('sampling_and_endpoint_summary.csv',summaries)
  report=dict(version='v18.55b',classification='OBSERVER_GAUGE_AND_PATH_DEPENDENCE_DIAGNOSTIC_ONLY',authenticated_v1855a_parent=True,authenticated_v1854z_fix1_parent=True,description='phase-source oriented 10D response in fixed, incremental minimal-q, anchored radial-q and controlled SO(4) stabilizer gauges',cases=summaries,limitations=['The q-radial frame is anchored to the first observed q and is not a constitutive connection.','A nonzero q-minimal transport residual can change under an SO(4) frame gauge fixing q; it is not an invariant material memory signal.','The difference between chained and direct rotations may reflect geometric path dependence of chosen frame connection only.','Endpoint angles are gauge-dependent; full SO(5) operator Frobenius gaps are not angles.','No autonomous phase equation, off-orbit material connection, or dynamical memory law is certified.'])
  (OUT/'report.json').write_text(json.dumps(report,indent=2)+'\n')
  (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('# Q550 v18.55b — frame-gauge directional transport\n\n'+ '\n'.join(f"{r['case']} nodes={r['n_nodes']} endpoint minimal-chain={r['endpoint_q_minimal_chain_deg']:.9g} deg; anchored={r['endpoint_q_radial_deg']:.9g} deg; operator gap={r['operator_minimal_chain_minus_radial_fro']:.9g}" for r in summaries)+'\n\nClassification: observer-gauge/path dependence diagnostic only.\n')
  print('V1855B_AUDIT_COMPLETE',len(edges),'edges',len(gauges),'gauge rows',flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--smoke',action='store_true');run(ap.parse_args().smoke)
