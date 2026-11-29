#!/usr/bin/env python3
"""v18.55d: signed principal channel continuity and differential step sharing.

The channels are instantaneous SVD principal vectors of the inter-plane cross-Gram.
They are NOT persistent material axes; their continuation is a diagnostic.
"""
import argparse,csv,hashlib,json,zipfile
from pathlib import Path
from contextlib import ExitStack
import numpy as np
import audit_c as C
from parent_i import ROOT,CFG,load_parent
from trajectory_j import PhysicalData
OUT=ROOT/'results'

def verify_parent_c():
 p=ROOT/'inputs'/CFG['parent_c_filename'];h=hashlib.sha256(p.read_bytes()).hexdigest()
 if h!=CFG['parent_c_sha256']:raise RuntimeError('C_PARENT_SHA_MISMATCH')
 with zipfile.ZipFile(p) as z:
  if z.testzip():raise RuntimeError('C_PARENT_BAD_CRC')
  mname=next(n for n in z.namelist() if n.endswith('/OUTPUT_MANIFEST.json'))
  prefix=mname.rsplit('/',1)[0]+'/'; m=json.loads(z.read(mname))['files']
  for f,digest in m.items():
   if hashlib.sha256(z.read(prefix+f)).hexdigest()!=digest:raise RuntimeError('C_PARENT_OUTPUT_MISMATCH '+f)
  r=json.loads(z.read(prefix+'results/report.json'))
  if r.get('version')!='v18.55c':raise RuntimeError('C_PARENT_VERSION_FAIL')
 print('V1855D_AUTHENTIC_V1855C_PARENT_PASS',len(m),'outputs',flush=True)

def frame(p):return np.column_stack([p['u'],p['v']])
def channels(a,b):
 Qa,Qb=frame(a),frame(b)
 X=Qa.T@Qb; U,S,Vh=np.linalg.svd(X)
 left=Qa@U;right=Qb@Vh.T
 # Choose matched signs across each edge: right vectors same-direction as left when possible.
 for k in range(2):
  if left[:,k]@right[:,k]<0:right[:,k]*=-1
 angles=np.degrees(np.arccos(np.clip(S,0,1)))
 return left,right,angles,S

def analyze(case,arr,n):
 edges=[];former_right=None;prev_order=[0,1];max_continuity_defect=0
 for i,(a,b) in enumerate(zip(arr[:-1],arr[1:])):
  l,r,ang,svals=channels(a,b);dx=b['xi']-a['xi']
  if former_right is None:
   order=(0,1);overlap=(float('nan'),float('nan'));swap=False
  else:
   M=np.abs(former_right.T@l)
   direct=M[0,0]+M[1,1];swapped=M[0,1]+M[1,0]
   order=(0,1) if direct>=swapped else (1,0)
   swap=bool(swapped>direct)
   overlap=(float(M[0,order[0]]),float(M[1,order[1]]))
   max_continuity_defect=max(max_continuity_defect,2-min(overlap))
  left_tracked=l[:,list(order)].copy();right_tracked=r[:,list(order)].copy()
  # Sign align to prior at shared node, consistently for both endpoints.
  if former_right is not None:
   for k in range(2):
    if former_right[:,k]@left_tracked[:,k]<0:
     left_tracked[:,k]*=-1;right_tracked[:,k]*=-1
  former_right=right_tracked.copy()
  theta=np.array(ang)[list(order)]
  P=frame(a)@frame(a).T
  dq=(b['u']-a['u'])/dx;db=(b['v']-a['v'])/dx
  qnormal=np.linalg.norm((np.eye(5)-P)@dq)
  bnormal=np.linalg.norm((np.eye(5)-P)@db)
  # Important: these are fixed-q and fixed-b FRAME COMPONENTS, not unique physical causal attribution.
  near_gap=float(abs(svals[0]-svals[1]));ratio=float(max(theta)/max(min(theta),1e-14))
  edges.append(dict(case=case,n_nodes=n,xi_mid=.5*(a['xi']+b['xi']),delta_xi=dx,
    principal_small_deg=float(ang[0]),principal_large_deg=float(ang[1]),
    continuation_channel_0_deg=float(theta[0]),continuation_channel_1_deg=float(theta[1]),
    channel_0_rate_deg_xi=float(theta[0]/dx),channel_1_rate_deg_xi=float(theta[1]/dx),
    angle_ratio_large_small=ratio,singular_value_gap=near_gap,
    channel_swap_from_previous=swap,
    shared_node_overlap_0=overlap[0],shared_node_overlap_1=overlap[1],
    q_normal_rate=qnormal,b_normal_rate=bnormal,
    q_total_rate=float(np.linalg.norm(dq)),b_total_rate=float(np.linalg.norm(db)),
    transverse_rate_ratio=float(bnormal/max(qnormal,1e-14)),
    oriented_bivector_cosine=float(a['a']@b['a']/a['anorm']/b['anorm'])))
 small=np.array([e['principal_small_deg'] for e in edges]);large=np.array([e['principal_large_deg'] for e in edges]);
 gaps=[e['singular_value_gap'] for e in edges]
 o=[min(e['shared_node_overlap_0'],e['shared_node_overlap_1']) for e in edges[1:]]
 return edges,dict(case=case,n_nodes=n,min_singular_value_gap=float(min(gaps)),
  total_channel_swaps=int(sum(e['channel_swap_from_previous'] for e in edges)),
  min_shared_node_overlap=float(min(o)) if o else None,
  angle_small_median_deg=float(np.median(small)),angle_large_median_deg=float(np.median(large)),
  ratio_median=float(np.median(large/np.maximum(small,1e-14))),
  ratio_min=float(np.min(large/np.maximum(small,1e-14))),ratio_max=float(np.max(large/np.maximum(small,1e-14))),
  ratio_rate_pearson=float(np.corrcoef(small/np.array([e['delta_xi'] for e in edges]),large/np.array([e['delta_xi'] for e in edges]))[0,1]),
  accumulated_small_rad=float(np.sum(np.radians(small))),accumulated_large_rad=float(np.sum(np.radians(large))),
  max_abs_q_normal_rate=float(max(e['q_normal_rate'] for e in edges)),max_abs_b_normal_rate=float(max(e['b_normal_rate'] for e in edges)))

def savecsv(path,records):
 with (OUT/path).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)

def plots(case,edges,summaries):
 import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
 x=np.array([e['xi_mid'] for e in edges]);prefix=case
 def draw(suffix,yseries,ylabel,log=False):
  fig,ax=plt.subplots(figsize=(10,5))
  for lbl,val in yseries:ax.plot(x,val,label=lbl)
  if log:ax.set_yscale('log')
  ax.set(xlabel='xi (authenticated common embedding)',ylabel=ylabel,title=case+' — '+suffix.replace('_',' '));ax.grid(alpha=.25);ax.legend();fig.tight_layout();fig.savefig(OUT/(prefix+'_'+suffix+'.png'),dpi=170);plt.close(fig)
 draw('principal_step_sharing',[('small / xi',[e['principal_small_deg']/e['delta_xi'] for e in edges]),('large / xi',[e['principal_large_deg']/e['delta_xi'] for e in edges])],'degrees per xi')
 draw('angle_ratio_and_gap',[('large/small angle',[e['angle_ratio_large_small'] for e in edges])],'ratio')
 draw('principal_continuation_overlap',[('continuation overlap 0',[e['shared_node_overlap_0'] for e in edges]),('continuation overlap 1',[e['shared_node_overlap_1'] for e in edges])],'absolute shared-node overlap')
 draw('q_b_normal_components',[('qhat normal motion',[e['q_normal_rate'] for e in edges]),('bhat normal motion',[e['b_normal_rate'] for e in edges])],'5D normal rate per xi')
 rr=sorted([r for r in summaries if r['case']==case],key=lambda t:t['n_nodes'])
 fig,ax=plt.subplots(figsize=(9,5));ax.plot([r['n_nodes'] for r in rr],[r['accumulated_small_rad'] for r in rr],'o-',label='small angular path');ax.plot([r['n_nodes'] for r in rr],[r['accumulated_large_rad'] for r in rr],'o-',label='large angular path');ax.set(xlabel='nodes',ylabel='radians accumulated',title=case+' — refinement');ax.grid(alpha=.25);ax.legend();fig.tight_layout();fig.savefig(OUT/(prefix+'_path_refinement.png'),dpi=170);plt.close(fig)

def synthetic():
 # SO(5) test and exact principal-vector correspondence under global rotation.
 rng=np.random.default_rng(5515)
 q1=rng.normal(size=5);q2=q1+.03*rng.normal(size=5)
 p1=C.split(q1,C.wedge(q1,rng.normal(size=5)))
 p2=C.split(q2,C.wedge(q2,rng.normal(size=5)))
 L,R,theta,s=channels(p1,p2)
 M=rng.normal(size=(5,5));Q,_=np.linalg.qr(M)
 if np.linalg.det(Q)<0:Q[:,0]*=-1
 p1r=C.split(Q@q1,__import__("transport_a").rotate_biv(C.wedge(q1,p1['b']),Q))
 p2r=C.split(Q@q2,__import__("transport_a").rotate_biv(C.wedge(q2,p2['b']),Q))
 L2,R2,t2,s2=channels(p1r,p2r)
 if np.max(abs(theta-t2))>1e-8 or np.max(abs(s-s2))>1e-12:raise RuntimeError('GLOBAL_SO5_PRINCIPAL_INVARIANCE_FAIL')
 print('V1855D_SYNTHETIC_PRINCIPAL_SO5_PASS',flush=True)

def run(smoke):
 verify_parent_c();C.parent_check();C.check_z();C.smoke_test();C.synthetic();synthetic();from run_b_parent_check import check_a;check_a()
 with ExitStack() as stack:
  parent=load_parent(stack,light=smoke)
  if smoke:print('V1855D_PREFLIGHT_PASS',flush=True);return
  model=PhysicalData(parent,float(CFG['phase_probe_start']),float(CFG['phase_probe_stop']))
  OUT.mkdir(exist_ok=True);all_edges=[];sums=[]
  for case in CFG['cases']:
   primary=None
   for n in CFG['d_sampling_grids']:
    pts=C.get_points(parent,model,case,n)
    edges,summary=analyze(case,pts,n);sums.append(summary)
    if n==CFG['d_primary_nodes']:primary=edges;all_edges+=edges
   plots(case,primary,sums)
  savecsv('principal_channels_edges.csv',all_edges);savecsv('direction_continuation_refinement.csv',sums)
  report=dict(version='v18.55d',classification='PRINCIPAL_DIRECTION_CONTINUATION_SHARED_EMBEDDING_DIAGNOSTIC_ONLY',authenticated_parents=True,
    cases=sums,limitations=['Principal directions are instantaneous SVD axes of cross-time planes, not identified persistent material axes.',
    'A singular-value gap close to zero makes principal-vector continuation unstable.',
    'Overlap-based continuation is a diagnostic label tracking convention, not a model-derived connection.',
    'q and b normal-rate contributions are geometric diagnostics, not unique physical force partitions.',
    'Under a common global SO(5) all reported scalar angles are invariant; local independent rotations are not.',
    'No material memory or constitutive transport identified.'])
  (OUT/'report.json').write_text(json.dumps(report,indent=2)+'\n')
  md=['# Q550 v18.55d — Principal Direction Continuation and Differential Step Sharing','',f"Classification: `{report['classification']}`",'', '## Grid summaries']
  for s in sums:md.append(f"- {s['case']} {s['n_nodes']} nodes: ratio med={s['ratio_median']:.6g}, range=[{s['ratio_min']:.6g},{s['ratio_max']:.6g}]; swaps={s['total_channel_swaps']}; min singular gap={s['min_singular_value_gap']:.6g}; min continuation overlap={s['min_shared_node_overlap']}")
  md.extend(['','## Limitations']+['- '+v for v in report['limitations']]);(OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('\n'.join(md)+'\n')
  print('V1855D_AUDIT_COMPLETE',len(all_edges),'primary edges',len(sums),'grid reports',flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--smoke',action='store_true');run(ap.parse_args().smoke)
