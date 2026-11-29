#!/usr/bin/env python3
"""Q550 v18.54m: model-configuration kinetic pullback and frozen cancellation audit.
No new orbit integrations, fits, or causal interventions. English-only source.
"""
from pathlib import Path
from contextlib import ExitStack
import argparse,csv,json
import numpy as np
from parent_i import ROOT, CFG, load_parent
from trajectory_j import PhysicalData
from clock_j import anchor_tensor,one_clock
from geometry_i_verified import E
OUT=ROOT/'results'
def magnitude(v):return float(np.linalg.norm(v))
def cos(a,b):
 na=magnitude(a);nb=magnitude(b)
 return float(np.dot(a,b)/(na*nb)) if na*nb>1e-20 else float('nan')
def freeze(m):
 t=float(CFG['anchor_xi']);key=CFG['anchor_case']
 cent=[(s['q'].copy(),anchor_tensor(s)) for s in (m.get(key,float(ti)) for ti in np.linspace(t-.2,t+.2,9))]
 rows=list(csv.DictReader((ROOT/'inputs'/'physical_anchor_stitched_clock_samples.csv').open()))
 rows=[r for r in rows if int(r['n_centers'])==9 and abs(float(r['width'])-.12)<1e-12]
 if not rows:raise RuntimeError('FROZEN_CLOCK_MISSING')
 w=np.asarray(json.loads(rows[0]['weights_json']),float)*float(rows[0]['clock_scale'])
 for r in rows:
  wr=np.asarray(json.loads(r['weights_json']),float)*float(r['clock_scale'])
  if magnitude(wr-w)>1e-11:raise RuntimeError('FROZEN_CLOCK_WEIGHTS_NOT_CONSTANT')
 return cent,w
def evaluated(st,cent,w):
 a=np.zeros(5);H=np.zeros((5,5))
 for (qc,hc),ww in zip(cent,w):
  _,aa,hh=one_clock(st['q'],qc,hc,.12);a+=ww*aa;H+=ww*hh
 base=(E@st['A']@st['L']).ravel()
 grad=(a[None,:]@st['DQ']@st['L']).ravel()
 hess=st['u']@H
 corr=grad+hess
 return dict(base=base,grad=grad,hess=hess,corr=corr,H=H,a=a,ratio=magnitude(base+corr)/max(magnitude(base),1e-14))
def savecsv(filename,rows):
 if not rows:return
 with (OUT/filename).open('w',newline='') as fp:
  writer=csv.DictWriter(fp,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
def metric(st):
 # q is physical Cartesian configuration: two planar locations and sqrt(m_x) times occupation.
 # G_z=J.T J is a positive semidefinite kinetic-embedding pullback; it is NOT an invented SPD 11D metric.
 J=st['J']; G=J.T@J
 vals=np.linalg.eigvalsh(G)
 return G,vals

def run(smoke=False):
 with ExitStack() as stack:
  parent=load_parent(stack)
  m=PhysicalData(parent,CFG['xi_start'],CFG['xi_end']);cent,w=freeze(m)
  key=CFG['anchor_case'];xi0=float(CFG['anchor_xi']);s0=m.get(key,xi0);p0=evaluated(s0,cent,w)
  reference=21.991
  if smoke:
   sr=m.get(key,reference);pr=evaluated(sr,cent,w)
   if not (0.005<pr['ratio']<0.025):raise RuntimeError('V1854L_REMOTE_REPLAY_FAIL')
   print('V1854M_PREFLIGHT_PASS','remote_ratio',pr['ratio'],flush=True);return
  # Parent's dense profile is a historical reference only. Reevaluate directly on authenticated model traces.
  xs=np.linspace(21.7,22.6,601)
  records=[];samples=[]
  speed0=magnitude(s0['u']); pos_scale=max(magnitude(s0['q']),1e-12)
  for xi in xs:
   s=m.get(key,float(xi));p=evaluated(s,cent,w)
   dq=s['q']-s0['q'];du=s['u']-s0['u']
   # Kinetic-coordinate distance is exactly the quadratic form induced by model q(z).
   # All phase-space composites are clearly declared SCALE DEPENDENT, with sensitivity scan below.
   G,lam=metric(s)
   physical=magnitude(dq);vel=magnitude(du)
   row=dict(xi=s['xi'],ratio=p['ratio'],q_kinetic_distance=physical,
    velocity_kinetic_distance=vel,velocity_cos=cos(s['u'],s0['u']),
    phase_space_scaled_0p25=np.hypot(physical,0.25*vel),
    phase_space_scaled_1=np.hypot(physical,vel),
    phase_space_scaled_4=np.hypot(physical,4*vel),
    source_correction_cos=cos(p['base'],p['corr']),
    correction_hessian_fraction=magnitude(p['hess'])/max(magnitude(p['corr']),1e-14),
    baseline_norm=magnitude(p['base']), clock_rate=s['s']+p['a']@s['u'],
    metric_pullback_rank=int(np.sum(lam>1e-8*max(lam[-1],1))),
    metric_pullback_min_eigenvalue=float(lam[0]),
    metric_pullback_max_eigenvalue=float(lam[-1]),
    lift_pullback_defect=float(np.linalg.norm(s['L'].T@G@s['L']-np.eye(5))))
   records.append(row);samples.append((s,p))
  j_min_ratio=min(range(len(records)),key=lambda i:records[i]['ratio'])
  j_min_q=min(range(len(records)),key=lambda i:records[i]['q_kinetic_distance'])
  markers={'anchor':(s0,p0),'remote_min_ratio':samples[j_min_ratio], 'remote_nearest_q_kinetic':samples[j_min_q]}
  rowmarkers=[]
  for label,(s,p) in markers.items():
   row=dict(marker=label,xi=s['xi'],ratio=p['ratio'],q_kinetic_distance=magnitude(s['q']-s0['q']),
    velocity_kinetic_distance=magnitude(s['u']-s0['u']),
    velocity_cos=cos(s['u'],s0['u']),source_correction_cos=cos(p['base'],p['corr']),
    hessian_norm=magnitude(p['hess']),gradient_norm=magnitude(p['grad']),
    baseline_norm=magnitude(p['base']),corrected_norm=magnitude(p['base']+p['corr']))
   # Frozen clock and remote base; algebraic replacement of the kinetic velocity, not a physical counterfactual orbit.
   if label!='anchor':
    alternative=p['grad']+s0['u']@p['H']
    row['anchor_velocity_swapped_ratio']=magnitude(p['base']+alternative)/max(magnitude(p['base']),1e-14)
   else:row['anchor_velocity_swapped_ratio']=p['ratio']
   rowmarkers.append(row)
  # Compare direction in fixed physical 5D coordinates; no parallel transport claim until connection is derived.
  sensitivity=[]
  for beta in (0.25,0.5,1.,2.,4.):
   idx=min(range(len(records)),key=lambda i:np.hypot(records[i]['q_kinetic_distance'],beta*records[i]['velocity_kinetic_distance']))
   sensitivity.append(dict(velocity_scale=beta,nearest_xi=records[idx]['xi'],nearest_ratio=records[idx]['ratio'],
    position_distance=records[idx]['q_kinetic_distance'],velocity_distance=records[idx]['velocity_kinetic_distance']))
  rate_min=min(r['clock_rate'] for r in records)
  rank_set=sorted(set(r['metric_pullback_rank'] for r in records))
  decision='KINETIC_PULLBACK_POSTURE_DIAGNOSTIC_ONLY'
  report=dict(version='v18.54m',decision=decision,physical_cases=len(m.cases),no_new_ivps=True,no_new_fits=True,
    metric_definition='G_z=J_q(z)^T J_q(z), kinetic Cartesian embedding of (r1 cos phi1,r1 sin phi1,r2 cos phi2,r2 sin phi2,sqrt(m_x)*sigmoid(x)); rank deficient on 11D',
    metric_caveat='This is a model-coordinate kinetic-embedding candidate, not an independently certified full mechanical kinetic tensor. No 11D SPD metric or Levi-Civita connection is asserted.',
    transport_caveat='Five-dimensional source vectors are compared in fixed Cartesian configuration coordinates. Covariant source transport across different configurations is not certified without a model-derived connection.',
    phase_space_caveat='Adding configuration and velocity distances needs a time scale. All combined distances are a sensitivity scan, not invariant distances.',
    anchor_xi=xi0,markers=rowmarkers,phase_space_sensitivity=sensitivity,
    min_remote_clock_rate=rate_min,pullback_ranks=rank_set,
    max_lift_pullback_defect=max(r['lift_pullback_defect'] for r in records),
    remote_min_source_correction_cos=records[j_min_ratio]['source_correction_cos'],
    remote_min_hessian_fraction=records[j_min_ratio]['correction_hessian_fraction'])
  OUT.mkdir(exist_ok=True);savecsv('kinetic_metric_remote_profile.csv',records);savecsv('model_metric_markers.csv',rowmarkers);savecsv('phase_space_scale_sensitivity.csv',sensitivity)
  (OUT/'report.json').write_text(json.dumps(report,indent=2)+'\n')
  lines=['# Q550 v18.54m — Model-Kinetic Metric Remote Posture & Covariant Cancellation Audit','',
   '**Classification:** diagnostic only. No new IVPs, no refit.','',
   '## Mathematically supported metric','',
   'The physical 5D configuration embedding q(z) supplies the semidefinite pullback G_z = J_q^T J_q.',
   'This is a candidate kinetic embedding, not a certified full mechanical mass matrix.',
   'The pullback is singular on the full 11D state; never invert it as an 11D metric.','',
   '## Frozen cancellation and model-configuration comparisons','']
  for r in rowmarkers:
   lines.append(f"- {r['marker']}: xi={r['xi']:.9f}, ratio={r['ratio']:.9g}, q-dist={r['q_kinetic_distance']:.9g}, u-dist={r['velocity_kinetic_distance']:.9g}, source/correction cosine={r['source_correction_cos']:.9g}.")
  lines+=['','## Phase-space scale sensitivity','', '| beta | nearest xi | corrected / baseline |','|---:|---:|---:|']
  for r in sensitivity:lines.append(f"| {r['velocity_scale']} | {r['nearest_xi']:.9f} | {r['nearest_ratio']:.6g} |")
  lines+=['','## Non-claims','', '- The configuration pullback cannot certify full 11D posture equivalence.',
   '- Fixed Cartesian basis makes direct source direction comparisons meaningful in this chart; it does not establish physical parallel transport of the source.',
   '- An exact constitutive kinetic Hessian and its compatible connection require an explicit model Lagrangian and independent checks.',
   '- Kinetic velocity swapping is algebraic and does not simulate a physical perturbation.']
  (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('\n'.join(lines)+'\n')
  import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
  fig,ax=plt.subplots(figsize=(9,5));ax.plot(xs,[r['ratio'] for r in records],label='frozen corrected / baseline');ax.plot(xs,[r['q_kinetic_distance'] for r in records],label='physical 5D distance');ax.axvline(records[j_min_ratio]['xi'],ls=':',label='cancellation minimum');ax.axvline(records[j_min_q]['xi'],ls='--',label='nearest configuration');ax.legend();ax.set(xlabel='xi',title='Remote cancellation versus physical configuration recurrence');fig.tight_layout();fig.savefig(OUT/'remote_model_metric_profile.png',dpi=140);plt.close(fig)
  print('V1854M_AUDIT_COMPLETE',decision,'remote_ratio_xi',records[j_min_ratio]['xi'],'remote_nearest_xi',records[j_min_q]['xi'],flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--smoke',action='store_true');a=p.parse_args();run(a.smoke)
