#!/usr/bin/env python3
"""v18.55j: observer-aware projected circularity and pitching, model-derived i data.

No physical 3D surface/minimum, constitutive law, or elasticity is inferred.
"""
from __future__ import annotations
import argparse, csv, hashlib, io, json, math, sys, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results'
CFG=json.loads((ROOT/'inputs_config.json').read_text())
PARENT=ROOT/'inputs'/CFG['parent_i_filename']
C=['original__shared','autonomous__autonomous']
V=['tilt_00deg','tilt_15deg','tilt_30deg','tilt_90deg']
COLORS=['tab:blue','tab:orange','tab:green','tab:red']

def sha_bytes(data): return hashlib.sha256(data).hexdigest()

def authenticate_parent():
    digest=hashlib.sha256()
    with PARENT.open('rb') as f:
        for chunk in iter(lambda:f.read(1<<21),b''): digest.update(chunk)
    if digest.hexdigest()!=CFG['parent_i_sha256']: raise RuntimeError('V1855J_PARENT_ZIP_SHA_MISMATCH')
    with zipfile.ZipFile(PARENT) as z:
        if z.testzip():raise RuntimeError('V1855J_PARENT_BAD_CRC')
        root=z.namelist()[0].split('/')[0]
        m=json.loads(z.read(root+'/OUTPUT_MANIFEST.json'))
        for rel,d in m['files'].items():
            if sha_bytes(z.read(root+'/'+rel))!=d:raise RuntimeError('V1855J_PARENT_OUTPUT_MISMATCH '+rel)
        inherited=json.loads((ROOT/'genealogy'/'v18_55i_SOURCE_MANIFEST_original.json').read_text())
        for rel,d in inherited['files'].items():
            if rel in ['README.md','PARENT_PROVENANCE.md','SCIENTIFIC_DECISION_RULES.md','inputs_config.json']:
                target=ROOT/'genealogy'/('v18_55i_'+('inputs_config_original.json' if rel=='inputs_config.json' else rel.replace('.md','_original.md')))
            else:
                target=ROOT/rel
            if not target.is_file():raise RuntimeError('V1855J_INHERITED_MISSING '+rel)
            if hashlib.sha256(target.read_bytes()).hexdigest()!=d:raise RuntimeError('V1855J_INHERITED_SHA_FAIL '+rel)
        data=pd.read_csv(io.BytesIO(z.read(root+'/results/projected_gait_geometry_nodes.csv')))
        alias=pd.read_csv(io.BytesIO(z.read(root+'/results/projection_aliasing_pairs.csv')))
        basis=pd.read_csv(io.BytesIO(z.read(root+'/results/projection_basis_five_d.csv')))
    print('V1855J_AUTHENTIC_PARENT_I_OUTPUT_PASS',len(m['files']),'INHERITED_SOURCE_PASS',len(inherited['files']),flush=True)
    return data,alias,basis

def eig_geometry(g11,g12,g22):
    g11=np.asarray(g11,float);g12=np.asarray(g12,float);g22=np.asarray(g22,float)
    trace=g11+g22;dg=np.hypot(g11-g22,2*g12)
    lamplus=(trace+dg)*.5;lamminus=(trace-dg)*.5
    if np.any(lamminus<-4e-9) or np.any(lamplus>1+4e-9): raise RuntimeError('GRAM_NOT_PHYSICAL_PROJECTOR_RESTRICTION')
    major=np.sqrt(np.maximum(lamplus,0));minor=np.sqrt(np.maximum(lamminus,0))
    ratio=minor/np.maximum(major,1e-14)
    theta=.5*np.arctan2(2*g12,g11-g22)
    gap=dg/np.maximum(trace,1e-14)
    return major,minor,ratio,theta,gap

def synthetic_tests():
    a=np.linspace(.2,1.35,50)
    c=.35+0.45*(.5+.5*np.sin(a))
    g11=np.cos(a)**2+c**2*np.sin(a)**2
    g22=np.sin(a)**2+c**2*np.cos(a)**2
    g12=(1-c**2)*np.cos(a)*np.sin(a)
    major,minor,ratio,ang,gap=eig_geometry(g11,g12,g22)
    if np.max(np.abs(ratio-c))>3e-13:raise RuntimeError('SYNTHETIC_EIGEN_RATIO_FAIL')
    if np.max(np.abs(major-1))>3e-13:raise RuntimeError('SYNTHETIC_MAJOR_FAIL')
    for phi in (.12,.65,1.1):
        cs=np.cos(phi);sn=np.sin(phi)
        # Rotate DISPLAY basis; Gram transforms R^T G R
        rot=np.array([[cs,-sn],[sn,cs]])
        GG=np.empty((len(a),2,2));GG[:,0,0]=g11;GG[:,1,1]=g22;GG[:,0,1]=GG[:,1,0]=g12
        rr=np.einsum('ab,nbc,cd->nad',rot.T,GG,rot)
        _,_,r2,_,_=eig_geometry(rr[:,0,0],rr[:,0,1],rr[:,1,1])
        if max(abs(r2-ratio))>5e-13:raise RuntimeError('SYNTHETIC_ROTATED_DISPLAY_CIRCULARITY_FAIL')
    _,_,r0,t0,g0=eig_geometry(np.ones(12),np.zeros(12),np.ones(12))
    if not np.all(g0==0) or not np.allclose(r0,1):raise RuntimeError('SYNTHETIC_CIRCLE_DEGENERACY_FAIL')
    # Display plane itself changes: E0 projects circle fully, E90 can project to a line.
    P=np.diag([1,1,0,0,0.]);E0=np.eye(5)[:,:2];E90=np.eye(5)[:,[0,2]]
    rfull=np.linalg.eigvalsh(E0.T@P@E0);rline=np.linalg.eigvalsh(E90.T@P@E90)
    if not (np.allclose(rfull,[1,1]) and np.allclose(rline,[0,1])):raise RuntimeError('SYNTHETIC_VIEW_ALIAS_FAIL')
    print('V1855J_SYNTHETIC_PROJECTOR_VIEW_AND_DIRECTOR_GATING_PASS',flush=True)

def compute_profiles(data):
    out=[]
    for (case,n,view),part in data.groupby(['case','n_nodes','view'],sort=True):
        q=part.sort_values('xi')
        x=q.xi.to_numpy(dtype=float)
        if np.any(np.diff(x)<=0):raise RuntimeError('NON_MONOTONE_XI')
        a,b,r,theta,gap=eig_geometry(q.g11,q.g12,q.g22)
        if np.max(abs(a-q.major.to_numpy()))>3e-8 or np.max(abs(r-q.minor_over_major.to_numpy()))>3e-7:
            raise RuntimeError('INHERITED_I_GEOMETRY_MISMATCH')
        h=np.diff(x)
        # Oriented major-axis director, modulo pi. Rate only along adjacent well-conditioned nodes.
        dth=.5*np.arctan2(np.sin(2*np.diff(theta)),np.cos(2*np.diff(theta)))
        localrate=dth/h
        ok=(gap[1:]>=CFG['director_gap_ratio_threshold'])&(gap[:-1]>=CFG['director_gap_ratio_threshold'])
        rate=np.full(len(x),np.nan)
        # node values from adjacent valid edge rates; no value if neither edge valid
        for k in range(len(x)):
            vals=[]
            if k>0 and ok[k-1]:vals.append(localrate[k-1])
            if k<len(x)-1 and ok[k]:vals.append(localrate[k])
            if vals:rate[k]=float(np.mean(vals))
        gram=q[['g11','g12','g22']].to_numpy(dtype=float)
        gspeed=np.sqrt(np.gradient(gram[:,0],x)**2+2*np.gradient(gram[:,1],x)**2+np.gradient(gram[:,2],x)**2)
        for j in range(len(x)):
            out.append((case,int(n),view,float(x[j]),float(a[j]),float(b[j]),float(r[j]),float(1-r[j]),float(gap[j]),float(theta[j]),float(rate[j]),bool(np.isfinite(rate[j])),float(gspeed[j])))
    columns=['case','n_nodes','view','xi','major','minor','circularity','projected_anisotropy','eigengap_ratio','director_rad_mod_pi','pitch_rate_rad_per_xi','director_rate_conditioned','gram_frobenius_speed']
    return pd.DataFrame(out,columns=columns)

def smoothed(x,y,sigma):
    med=np.median(np.diff(x));return gaussian_filter1d(y,sigma=max(0.1,sigma/med),mode='nearest')

def events_of(p):
    rows=[]
    for (case,n,view),q in p.groupby(['case','n_nodes','view']):
        q=q.sort_values('xi');x=q.xi.to_numpy();ratio=q.circularity.to_numpy();h=np.median(np.diff(x))
        for sigma in CFG['smoothing_scales_xi']:
            yy=smoothed(x,ratio,sigma)
            prom=max(.015,.12*(np.max(yy)-np.min(yy)))
            dist=max(1,round(CFG['event_min_distance_xi']/h))
            guard=CFG['event_edge_guard_xi']
            for kind, sign in [('relative_near_circle_max',1),('relative_flattening_min',-1)]:
                peaks,props=find_peaks(sign*yy,prominence=prom,distance=dist)
                for k,prominence in zip(peaks,props['prominences']):
                    if x[k]-x[0]<guard or x[-1]-x[k]<guard:continue
                    rows.append((case,int(n),view,float(sigma),kind,float(x[k]),float(ratio[k]),float(yy[k]),float(prominence),'view_dependent_circularity_extremum_NOT_physical_minimum'))
    return pd.DataFrame(rows,columns=['case','n_nodes','view','smoothing_xi','kind','xi','raw_circularity','smoothed_circularity','prominence','interpretation'])

def tables(p,events):
    summary=[]; grid=[]
    for (case,n,view),q in p.groupby(['case','n_nodes','view']):
        valid=q.pitch_rate_rad_per_xi.to_numpy();valid=valid[np.isfinite(valid)]
        summary.append(dict(case=case,n_nodes=int(n),view=view,circularity_min=float(q.circularity.min()),circularity_max=float(q.circularity.max()),circularity_mean=float(q.circularity.mean()),near_circular_fraction=float(np.mean(q.circularity>=.9)),flat_fraction=float(np.mean(q.circularity<=.2)),conditioned_pitch_fraction=float(len(valid)/len(q)),median_abs_pitch_rate_rad_per_xi=float(np.median(abs(valid))) if len(valid) else None,max_abs_pitch_rate_rad_per_xi=float(np.max(abs(valid))) if len(valid) else None,maximum_gram_speed=float(q.gram_frobenius_speed.max())))
        if int(n)!=513:
            ref=p[(p.case==case)&(p.n_nodes==513)&(p.view==view)].sort_values('xi')
            rq=q.sort_values('xi')
            x=rq.xi.to_numpy();x2=ref.xi.to_numpy();mask=(x>=x2[0])&(x<=x2[-1]);diff=rq.circularity.to_numpy()[mask]-np.interp(x[mask],x2,ref.circularity.to_numpy())
            xf=x2[(x2>=x.min())&(x2<=x.max())]
            finer=ref.circularity.to_numpy()[(x2>=x.min())&(x2<=x.max())]
            interp=np.interp(xf,x,rq.circularity.to_numpy())
            interpolation_error=finer-interp
            grid.append(dict(case=case,view=view,n_nodes=int(n),reference_nodes=513,common_node_agreement_rms=float(np.sqrt(np.mean(diff**2))),intermediate_sampling_interpolation_rms=float(np.sqrt(np.mean(interpolation_error**2))),intermediate_sampling_interpolation_max_abs=float(np.max(abs(interpolation_error))),comparison_type='same_model_trajectory_nested_nodes_NOT_independent_physical_convergence'))
    return pd.DataFrame(summary),pd.DataFrame(grid)

def savefig(path):
    plt.tight_layout();plt.savefig(OUT/path,dpi=145);plt.close()

def plot_case(case,p,ev,alias):
    q=p[(p.case==case)&(p.n_nodes==513)]
    pref=case+'__'
    # Four independent 2D physical-coordinate plots of projected shape
    for n,field,title,ylab in [
        ('circularity_four_views.png','circularity','2D projected circularity (NOT physical sphericity)','minor / major'),
        ('pitch_rate_conditioned.png','pitch_rate_rad_per_xi','Projected director pitching (masked near circles)','radian / xi'),
        ('gram_motion_four_views.png','gram_frobenius_speed','Observed Gram-matrix change','||dG/dxi|| Frobenius'),
    ]:
        fig,ax=plt.subplots(figsize=(11,4.4))
        for i,v in enumerate(V):
            zz=q[q.view==v].sort_values('xi')
            ax.plot(zz.xi,zz[field],label=v,linewidth=1.5,color=COLORS[i])
        ax.set(title=f'{case} — {title}',xlabel='xi',ylabel=ylab)
        if field=='circularity':ax.axhline(.9,ls='--',color='gray',lw=.8,alpha=.6)
        ax.grid(alpha=.22);ax.legend(loc='best',fontsize=8);savefig(pref+n)
    # Director conditioning vs circularity figure (avoids false pitch near near-circles)
    fig,ax=plt.subplots(figsize=(10,4.4))
    zz=q[q.view=='tilt_00deg'].sort_values('xi')
    ax.plot(zz.xi,zz.circularity,label='Circularity ratio',color='tab:blue')
    ax.plot(zz.xi,zz.eigengap_ratio,label='Normalized eigengap',color='tab:orange',alpha=.85)
    ax.axhline(CFG['director_gap_ratio_threshold'],color='tab:red',ls='--',lw=1,label='Director gap cutoff')
    ax.set(xlabel='xi',ylabel='ratio',title=case+' — circularity vs director identifiability, reference view');ax.grid(alpha=.2);ax.legend(fontsize=8);savefig(pref+'director_conditioning.png')
    # Co-plot source event positions; these are observational minima/maxima only
    fig,ax=plt.subplots(figsize=(11,4.4))
    ax.plot(zz.xi,zz.circularity,color='tab:blue',label='raw 2D circularity')
    for idx,sig in enumerate(CFG['smoothing_scales_xi']):
        ax.plot(zz.xi,smoothed(zz.xi.to_numpy(),zz.circularity.to_numpy(),sig),alpha=.7,label=f'smoothing sigma={sig}')
    for kind,color,marker in [('relative_near_circle_max','tab:green','^'),('relative_flattening_min','tab:red','v')]:
        e=ev[(ev.case==case)&(ev.n_nodes==513)&(ev.view=='tilt_00deg')&(ev.kind==kind)&(np.isclose(ev.smoothing_xi,.18))]
        ax.scatter(e.xi,e.smoothed_circularity,color=color,marker=marker,zorder=5,label=kind)
    ax.set(xlabel='xi',ylabel='minor / major',title=case+' — observational shape extrema (NOT model minima)');ax.grid(alpha=.2);ax.legend(ncol=2,fontsize=7);savefig(pref+'observational_shape_events.png')
    # Silhouette gallery with equal drawn coordinate axes: selected xi, 0 and 90 views
    xi0=zz.xi.to_numpy();pick=np.unique(np.round(np.linspace(0,len(xi0)-1,7)).astype(int));target_x=xi0[pick]
    fig,ax=plt.subplots(figsize=(12,6))
    for row,v in enumerate(['tilt_00deg','tilt_90deg']):
        g=q[q.view==v].sort_values('xi')
        for col,xv in enumerate(target_x):
            j=int(np.argmin(abs(g.xi.to_numpy()-xv)));z=g.iloc[j]
            # Each ellipse centered in separate panel; axis scaling stays equal for all cells.
            x0=2.5*col;y0=-2.5*row
            e=Ellipse((x0,y0),2*z.major,2*z.minor,angle=np.degrees(z.director_rad_mod_pi),fill=False,lw=1.7,color=COLORS[0 if row==0 else 3])
            ax.add_patch(e);ax.plot(x0,y0,'.',color='gray',ms=2)
            ax.text(x0,y0-1.07,f'{z.circularity:.2f}',ha='center',va='top',fontsize=8)
            if row==0:ax.text(x0,y0+1.13,f'xi={xv:.2f}',ha='center',fontsize=8)
    ax.set_xlim(-1.3,2.5*(len(target_x)-1)+1.3);ax.set_ylim(-4.5,1.5)
    ax.set_aspect('equal',adjustable='box');ax.axis('off')
    ax.set_title(case+' — model-plane unit circles: 0° (top) vs 90° (bottom) 5D views\nNot 3D physical surfaces; identical xi across rows')
    savefig(pref+'two_view_pitching_silhouette_gallery.png')
    # circularity vs pitch: conditional only
    fig,ax=plt.subplots(figsize=(10,5))
    for i,v in enumerate(V):
        g=q[q.view==v];m=np.isfinite(g.pitch_rate_rad_per_xi)
        ax.scatter(g.circularity[m],abs(g.pitch_rate_rad_per_xi[m]),alpha=.32,s=7,color=COLORS[i],label=v)
    ax.set(xlabel='2D circularity ratio',ylabel='|conditional projected director pitching| [rad/xi]',title=case+' — shape/pitch association (view-dependent, no causality)')
    ax.grid(alpha=.2);ax.legend(fontsize=8);savefig(pref+'circularity_pitch_coupling.png')
    # source: projection aliasing result from i; no reinterpretation as direct posture measure
    a=alias[(alias.case==case)] if 'case' in alias.columns else alias
    if 'ellipse_gram_distance' in a and 'intrinsic_angle_large_deg' in a:
        fig,ax=plt.subplots(figsize=(10,4.5));
        for v,sub in a.groupby('view'):
            if pd.isna(v):continue
            ax.scatter(sub.ellipse_gram_distance,sub.intrinsic_angle_large_deg,alpha=.37,s=10,label=v)
        ax.set(xlabel='2D ellipse Gram distance',ylabel='Larger 5D principal angle [degrees]',title=case+' — source-authenticated projection aliasing');ax.grid(alpha=.2);ax.legend(fontsize=8);savefig(pref+'shadow_vs_intrinsic_posture.png')
    # convergence for reference view
    fig,ax=plt.subplots(figsize=(10,4.5))
    for n in (129,257,513):
        z=p[(p.case==case)&(p.n_nodes==n)&(p.view=='tilt_00deg')].sort_values('xi')
        ax.plot(z.xi,z.circularity,label=f'N={n}',alpha=.84,lw=1.35)
    ax.set(xlabel='xi',ylabel='minor / major',title=case+' — 2D projected circularity convergence, reference view');ax.grid(alpha=.2);ax.legend();savefig(pref+'circularity_grid_convergence.png')


def summarize(p,events,summary,grid):
    def safe_float(v):return float(v) if np.isfinite(v) else None
    records=[]
    for case in C:
        g=summary[(summary.case==case)&(summary.n_nodes==513)]
        baseline=g[g.view=='tilt_00deg'].iloc[0];orth=g[g.view=='tilt_90deg'].iloc[0]
        records.append({'case':case,'reference_max_circularity':float(baseline.circularity_max),'orthogonal_view_max_circularity':float(orth.circularity_max),'reference_near_circular_fraction':float(baseline.near_circular_fraction),'orthogonal_near_circular_fraction':float(orth.near_circular_fraction),'max_circularity_view_spread':float(g.circularity_max.max()-g.circularity_max.min()),'masked_director_fraction_reference':float(1-baseline.conditioned_pitch_fraction),'near_circle_event_count_reference_sigma018':int(len(events[(events.case==case)&(events.view=='tilt_00deg')&(events.n_nodes==513)&np.isclose(events.smoothing_xi,.18)&(events.kind=='relative_near_circle_max')]))})
    return {'version':'v18.55j','classification':'PROJECTED_CIRCULARITY_PITCHING_AND_ANISOTROPY_NUMERICAL_DIAGNOSTIC_ONLY','parent_v18_55i_outputs_authenticated':True,'source_physics':'model-generated 5D projector restricted to observer 2D display planes','physical_sphere_identified':False,'physical_oloid_identified':False,'material_pitch_identified':False,'moving_admissible_geometric_minimum_identified':False,'variational_minimum_test':'NOT_IDENTIFIABLE_FROM_PROJECTED_GRAM_DATA__REQUIRES_EXPLICIT_FUNCTIONAL_AND_CONSTRAINT_FAMILY','diagnostic_records':records,'limitations':['Near-circular projected ellipses make director angle unreliable; gated rates are display diagnostics.','Circularity 2D is not sphericity 3D; oval/round shadows cannot establish oloid transition.','Apparent geometric minima/maxima of circularity are observational extrema, not physical variational minimizers.','Input views and nested grids come from the SAME inherited model trajectory; equal values at common nodes are exact sampling agreement, not independent physical convergence.','No claim of elasticity, viscous constitutive law, dissipation, contact, material rolling, or constrained energy minimum.']}

def write_csv(df,name):df.to_csv(OUT/name,index=False)

def run(smoke=False):
    data,alias,basis=authenticate_parent()
    synthetic_tests()
    if smoke:
        p=compute_profiles(data.iloc[:min(len(data),64)]) if False else None
        print('V1855J_PREFLIGHT_PASS',flush=True);return
    OUT.mkdir(exist_ok=True)
    p=compute_profiles(data)
    ev=events_of(p)
    summary,grid=tables(p,ev)
    write_csv(p,'projected_shape_and_conditioned_pitch_profiles.csv')
    write_csv(ev,'observational_circularity_events.csv')
    write_csv(summary,'view_and_grid_shape_summary.csv')
    write_csv(grid,'circularity_grid_convergence.csv')
    # Parent data derived from prior authenticated i, not independent evidence
    write_csv(alias,'inherited_i_projective_aliasing_controls.csv')
    write_csv(basis,'inherited_i_projection_basis_five_d.csv')
    report=summarize(p,ev,summary,grid)
    for case in C:
        plot_case(case,p,ev,alias)
        print('V1855J_PLOTS_WRITTEN',case,flush=True)
    # cross case original/autonomous near-equivalence chart, NOT independent confirmation
    fig,ax=plt.subplots(figsize=(10,4))
    for case,linestyle in [('original__shared','-'),('autonomous__autonomous','--')]:
        z=p[(p.case==case)&(p.n_nodes==513)&(p.view=='tilt_00deg')].sort_values('xi')
        ax.plot(z.xi,z.circularity,label=case,linestyle=linestyle,alpha=.8)
    ax.set(xlabel='xi',ylabel='minor / major',title='Model branches — same diagnostic, not independent physical replications');ax.legend();ax.grid(alpha=.2);savefig('branch_comparison_reference_circularity.png')
    (OUT/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    lines=['# Q550 v18.55j — Projected shape and pitching',f'Classification: `{report["classification"]}`','', '## Observable facts']
    for rec in report['diagnostic_records']:
        lines += [f'- `{rec["case"]}`: maximum 2D circularity 0°={rec["reference_max_circularity"]:.6f}; 90°={rec["orthogonal_view_max_circularity"]:.6f}. Reference near-circle fraction={rec["reference_near_circular_fraction"]:.3f}; at 90°={rec["orthogonal_near_circular_fraction"]:.3f}.']
    lines += ['','## Explicit identifiability boundary','No physical 3D spherical envelope, 3D oloid, material pitching gait, or moving geometric variational minimum can be inferred from the inherited 5D-to-2D projected plane data. To test whether an admissible minimum moves with constraints, supply a model-defined geometric/energy functional, its admissible set and gauge-covariant minimizer continuation.','', '## Limitations'] + ['- '+s for s in report['limitations']]
    (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('\n'.join(lines)+'\n')
    print('V1855J_AUTHENTIC_DIAGNOSTIC_COMPLETE',len(p),'nodes',len(ev),'events',len(list(OUT.glob('*.png'))),'figures',flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--smoke',action='store_true');a=ap.parse_args();run(a.smoke)
