#!/usr/bin/env python3
"""Q550 v18.55c: common-embedding bivector and plane invariants, no chosen transport."""
import argparse,csv,hashlib,json,zipfile
from contextlib import ExitStack
from pathlib import Path
import numpy as np
from parent_i import ROOT,CFG,load_parent
from trajectory_j import PhysicalData
from transport_a import check_z,smoke_test,getrow,norm,wedge,biv_to_matrix
OUT=ROOT/'results'

def parent_check():
 p=ROOT/'inputs'/CFG['parent_b_filename']
 with p.open('rb') as fp: digest=hashlib.file_digest(fp,'sha256').hexdigest()
 if digest!=CFG['parent_b_sha256']:raise RuntimeError('PARENT_B_SHA256_MISMATCH')
 with zipfile.ZipFile(p) as z:
  if z.testzip():raise RuntimeError('PARENT_B_BAD_ZIP_CRC')
  mf=next(x for x in z.namelist() if x.endswith('/OUTPUT_MANIFEST.json'))
  prefix=mf.rsplit('/',1)[0]+'/'
  files=json.loads(z.read(mf))['files']
  for k,v in files.items():
   if hashlib.sha256(z.read(prefix+k)).hexdigest()!=v:raise RuntimeError('PARENT_B_OUTPUT_SHA_MISMATCH '+k)
  rep=json.loads(z.read(prefix+'results/report.json'))
  if rep.get('version')!='v18.55b':raise RuntimeError('PARENT_B_VERSION_MISMATCH')
 print('AUTHENTIC_V1855B_PARENT_PASS',len(files),'outputs',flush=True)

def rows_csv(fname,rows):
 with (OUT/fname).open('w',newline='') as f:
  wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)

def split(q,a):
 u=q/norm(q)
 A=biv_to_matrix(a)
 b=-A@u
 apar=wedge(u,b)
 atr=a-apar
 if norm(b)>0: v=b/norm(b)
 else:v=np.zeros_like(b)
 return {'u':u,'b':b,'v':v,'apar':apar,'atr':atr,'leak':norm(atr),'anorm':norm(a),'bnorm':norm(b),'radial_dot':float(u@b),'wedge_norm_defect':abs(norm(a)**2-norm(b)**2-norm(atr)**2)}

def principal(u,v,U,V):
 cross=np.array([[u@U,u@V],[v@U,v@V]],dtype=float)
 sv=np.linalg.svd(cross,compute_uv=False)
 sv=np.clip(sv,0,1)
 return np.degrees(np.arccos(sv)),cross

def compare(p,q):
 a1=p['a']/p['anorm'];a2=q['a']/q['anorm']
 oriented=float(np.clip(a1@a2,-1,1))
 angles,gram=principal(p['u'],p['v'],q['u'],q['v'])
 # Oriented wedge dot must equal determinant of 2x2 cross Gram.
 det=float(np.linalg.det(gram))
 if abs(oriented-det)>3e-10:raise RuntimeError('CROSS_GRAM_WEDGE_DETERMINANT_FAIL')
 return oriented,angles,gram

def synthetic():
 q=np.array([1.,2.,3.,4.,5.]);f=np.array([.1,-.8,.2,.5,.7]);a=wedge(q,f)
 P=split(q,a)
 if P['leak']>1e-12 or abs(P['radial_dot'])>1e-12:raise RuntimeError('SYNTHETIC_RANK2_FAIL')
 # Coherent global SO(5) change of coordinates (same R for both nodes).
 h=np.array([1.3,2.1,3.2,3.8,4.9]);g=np.array([-.5,.7,1.,-.2,.9]);x=split(h,wedge(h,g))
 c1,theta1,_=compare({**P,'a':a}, {**x,'a':wedge(h,g)})
 from transport_a import minimal_q_rotation,rotate_biv
 R=minimal_q_rotation(q,h)
 def rotated(t):
  qa=R@t['u'];ba=R@t['b'];aa=rotate_biv(t['a'],R)
  return {**split(qa,aa),'a':aa}
 c2,theta2,_=compare(rotated({**P,'a':a}),rotated({**x,'a':wedge(h,g)}))
 if abs(c1-c2)>1e-11 or np.max(abs(theta1-theta2))>1e-7:raise RuntimeError('SYNTHETIC_GLOBAL_SO5_INVARIANCE_FAIL')
 print('V1855C_SYNTHETIC_BIVECTOR_AND_GLOBAL_SO5_PASS',flush=True)

def get_points(parent,model,case,n):
 t,*_=parent['traces'][case]
 ii=np.where((t>=CFG['phase_probe_start'])&(t<=CFG['phase_probe_stop']))[0]
 if len(ii)<n:raise RuntimeError('INSUFFICIENT_ORBIT_NODES')
 idx=np.unique(ii[np.linspace(0,len(ii)-1,n,dtype=int)])
 arr=[]
 for i in idx:
  r=getrow(parent,model,case,int(i));a=r['dp'];p=split(r['q'],a)
  if p['anorm']<CFG['min_sensitivity_relative'] or p['bnorm']<CFG['plane_degeneracy_tol']:
   raise RuntimeError('UNDEFINED_ORIENTED_SOURCE_OR_PLANE')
  if p['leak']>CFG['identity_leakage_tolerance']:raise RuntimeError('UNEXPECTED_TRANSVERSE_LEAKAGE')
  arr.append({**p,'xi':r['xi'],'a':a,'q':r['q'],'source_err':r['source_error'],'phase_derivative_fd_error':r['fd_relative_error']})
 return arr

def evaluate(case,arr,n,node_rows,edge_rows):
 if n==CFG['primary_nodes']:
  for p in arr:
   node_rows.append(dict(case=case,xi=p['xi'],phase_response_norm=p['anorm'],transverse_b_norm=p['bnorm'],transverse_bivector_leak=p['leak'],q_parallel_force_reconstructed_from_wedge=False,radial_contraction=p['radial_dot'],wedge_norm_defect=p['wedge_norm_defect'],source_baseline_closure=p['source_err']))
 edge=[]
 for p,q in zip(arr[:-1],arr[1:]):
  cos,ang,gram=compare(p,q)
  dx=q['xi']-p['xi']
  e=dict(case=case,n_nodes=n,xi_mid=(p['xi']+q['xi'])/2,delta_xi=dx,oriented_bivector_cosine=cos,oriented_bivector_angle_deg=float(np.degrees(np.arccos(cos))),plane_principal_angle_1_deg=float(ang[0]),plane_principal_angle_2_deg=float(ang[1]),q_dot_q=float(gram[0,0]),q_dot_transverse=float(gram[0,1]),transverse_dot_q=float(gram[1,0]),transverse_dot_transverse=float(gram[1,1]),signed_cross_gram_det=float(np.linalg.det(gram)),plane_second_angle_rate_rad_per_xi=float(np.radians(ang[1])/dx))
  edge.append(e)
 if n==CFG['primary_nodes']:edge_rows.extend(edge)
 C,angles,Gram=compare(arr[0],arr[-1])
 # Across-path pairwise global-rotation invariance checks without any local frame connection.
 max_identity=max(x['leak'] for x in arr)
 return dict(case=case,n_nodes=n,xi_span=arr[-1]['xi']-arr[0]['xi'],max_identity_leakage=max_identity,max_baseline_source_closure=max(x['source_err'] for x in arr),min_response_norm=min(x['anorm'] for x in arr),endpoint_oriented_bivector_angle_deg=float(np.degrees(np.arccos(C))),endpoint_plane_principal_angles_deg=[float(v) for v in angles],max_adjacent_plane_principal_angle_deg=max(e['plane_principal_angle_2_deg'] for e in edge),integrated_plane_principal_angle_rad=sum(np.radians(e['plane_principal_angle_2_deg']) for e in edge),max_adjacent_oriented_angle_deg=max(e['oriented_bivector_angle_deg'] for e in edge))

def plots(case,arr,edge,summaries):
 import matplotlib
 matplotlib.use('Agg');import matplotlib.pyplot as plt
 cc=case.replace('/','_');x=np.array([p['xi'] for p in arr]);xe=[e['xi_mid'] for e in edge]
 fig,ax=plt.subplots(figsize=(10,5));ax.semilogy(x,[max(p['leak'],1e-18) for p in arr],label='Lambda2(q-perp) leakage (identity floor)');ax.semilogy(x,[p['anorm'] for p in arr],label='total ||d_phase g10||');ax.set(xlabel='xi',ylabel='norm',title=case+' — exact wedge decomposition and numerical floor');ax.legend();ax.grid(alpha=.25);fig.tight_layout();fig.savefig(OUT/(cc+'_intrinsic_decomposition.png'),dpi=170);plt.close(fig)
 fig,ax=plt.subplots(figsize=(10,5));ax.plot(xe,[e['oriented_bivector_angle_deg'] for e in edge],label='oriented bivector angle');ax.plot(xe,[e['plane_principal_angle_1_deg'] for e in edge],label='principal plane angle 1');ax.plot(xe,[e['plane_principal_angle_2_deg'] for e in edge],label='principal plane angle 2');ax.set(xlabel='xi',ylabel='degrees / sampled step',title=case+' — common-embedding intrinsic two-plane comparisons');ax.legend();ax.grid(alpha=.25);fig.tight_layout();fig.savefig(OUT/(cc+'_plane_principal_angles.png'),dpi=170);plt.close(fig)
 fig,ax=plt.subplots(figsize=(10,5));ax.plot(xe,[e['q_dot_q'] for e in edge],label='qhat_i · qhat_j');ax.plot(xe,[e['transverse_dot_transverse'] for e in edge],label='v_i · v_j');ax.plot(xe,[e['q_dot_transverse'] for e in edge],label='qhat_i · v_j');ax.plot(xe,[e['transverse_dot_q'] for e in edge],label='v_i · qhat_j');ax.set(xlabel='xi',ylabel='cross-Gram coefficient',title=case+' — physical cross-Gram invariants');ax.legend();ax.grid(alpha=.25);fig.tight_layout();fig.savefig(OUT/(cc+'_cross_gram_components.png'),dpi=170);plt.close(fig)
 rr=sorted([r for r in summaries if r['case']==case],key=lambda r:r['n_nodes']);fig,ax=plt.subplots(figsize=(10,5));ax.plot([r['n_nodes'] for r in rr],[r['integrated_plane_principal_angle_rad'] for r in rr],'o-',label='summed principal-angle path functional');ax.plot([r['n_nodes'] for r in rr],[np.radians(r['endpoint_oriented_bivector_angle_deg']) for r in rr],'o-',label='endpoint oriented angle');ax.set(xlabel='nodes',ylabel='radians',title=case+' — sampling convergence (no chosen moving connection)');ax.legend();ax.grid(alpha=.25);fig.tight_layout();fig.savefig(OUT/(cc+'_sampling_convergence.png'),dpi=170);plt.close(fig)

def run(smoke=False):
 parent_check();check_z();smoke_test();synthetic()
 from run_b_parent_check import check_a
 check_a()
 with ExitStack() as stack:
  parent=load_parent(stack,light=smoke)
  if smoke:
   print('V1855C_PREFLIGHT_PASS',flush=True);return
  model=PhysicalData(parent,float(CFG['phase_probe_start']),float(CFG['phase_probe_stop']))
  OUT.mkdir(exist_ok=True)
  nr=[];er=[];summaries=[]
  for case in CFG['cases']:
   pri=None
   for n in CFG['sampling_grids']:
    arr=get_points(parent,model,case,n)
    summary=evaluate(case,arr,n,nr,er);summaries.append(summary)
    if n==CFG['primary_nodes']:pri=arr
   plots(case,pri,[e for e in er if e['case']==case],summaries)
  rows_csv('intrinsic_bivector_nodes.csv',nr)
  rows_csv('common_embedding_plane_edges.csv',er)
  rows_csv('sampling_summary.csv',[{**r,'endpoint_plane_principal_angles_deg':json.dumps(r['endpoint_plane_principal_angles_deg'])} for r in summaries])
  rep=dict(version='v18.55c',classification='INTRINSIC_BIVECTOR_DECOMPOSITION_SHARED_EMBEDDING_GEOMETRY_DIAGNOSTIC_ONLY',authenticated_parents=True,algebraic_identity='a=rate * wedge(q, f_phi): the Lambda2(q-perp) component vanishes algebraically',shared_embedding='The canonical 5D Cartesian physical embedding is used to compare cross-time planes; no connection or local-gauge arbitrary identification',cases=summaries,limitations=['The Lambda2(q-perp) leakage is forced to vanish by construction; not a physical discovery.','Cross-time plane angles are invariant under one common global SO(5), not independent local SO(4) rotations on the measured tensors.','Only the perpendicular forcing-response projection can be recovered from q wedge response; q-parallel component is algebraically invisible.','Unoriented principal angles lose bivector orientation; report oriented cosines separately.','No constitutive transport, material holonomy, memory, or autonomous phase law is identified.'])
  (OUT/'report.json').write_text(json.dumps(rep,indent=2)+chr(10))
  text=['# Q550 v18.55c — Intrinsic bivector geometry','',f"Classification: `{rep['classification']}`",'', '## Results']
  for s in summaries:text.append(f"- {s['case']}: n={s['n_nodes']}; max wedge leakage {s['max_identity_leakage']:.5e}; end oriented angle {s['endpoint_oriented_bivector_angle_deg']:.9g}°; end principal angles {s['endpoint_plane_principal_angles_deg']}°; integrated principal-angle path {s['integrated_plane_principal_angle_rad']:.9g} rad.")
  text.extend(['','## Caveat']+['- '+l for l in rep['limitations']])
  (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text(chr(10).join(text)+chr(10))
  print('V1855C_AUDIT_COMPLETE',len(nr),'nodes',len(er),'edges',len(summaries),'grid summaries',flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--smoke',action='store_true');run(ap.parse_args().smoke)
