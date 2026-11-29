#!/usr/bin/env python3
"""Q550 v18.55i: model-plane silhouettes, view sensitivity and intrinsic return controls.

No material 3D surface, ground contact, no-slip rolling or physical oloid is inferred.
All model frames come from the authenticated v18.55h phase-source genealogy.
"""
from __future__ import annotations
import argparse,csv,hashlib,io,json,math,zipfile
from pathlib import Path
from contextlib import ExitStack
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from scipy.spatial import ConvexHull
import run_audit_v18_55h as H

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results'
CFG=H.CFG;CASES=tuple(CFG['cases']);GRIDS=tuple(CFG['i_grids']);PRIMARY=int(CFG['i_primary_nodes'])
H_PARENT_PREFIX='q550_differential_transport_relative_phase_geometric_regeneration_v18_55h_fix1_bundle/'
H_SOURCE_MAP={
  'README.md':'genealogy/v18_55h_README.md',
  'PARENT_PROVENANCE.md':'genealogy/v18_55h_PARENT_PROVENANCE.md',
  'SCIENTIFIC_DECISION_RULES.md':'genealogy/v18_55h_SCIENTIFIC_DECISION_RULES.md',
  'FIX1_CHANGELOG.md':'genealogy/v18_55h_FIX1_CHANGELOG.md',
  'inputs_config.json':'genealogy/v18_55h_inputs_config_original.json',
}

def sha_file(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda:f.read(2**20),b''):h.update(block)
    return h.hexdigest()

def check_h_parent():
    original=json.loads((ROOT/'genealogy/v18_55h_SOURCE_MANIFEST_original.json').read_text())['files']
    for rel,digest in original.items():
        if Path(rel).is_absolute() or '..' in Path(rel).parts:raise RuntimeError('UNSAFE_H_SOURCE_PATH')
        path=ROOT/H_SOURCE_MAP.get(rel,rel)
        if sha_file(path)!=digest:raise RuntimeError('H_SOURCE_DRIFT '+rel)
    print('V1855I_INHERITED_H_SOURCE_SHA_PASS',len(original),flush=True)
    p=ROOT/'inputs'/CFG['parent_h_filename']
    if sha_file(p)!=CFG['parent_h_sha256']:raise RuntimeError('H_SENDBACK_SHA_FAIL')
    with zipfile.ZipFile(p) as z:
        if z.testzip():raise RuntimeError('H_SENDBACK_BAD_CRC')
        outs=json.loads(z.read(H_PARENT_PREFIX+'OUTPUT_MANIFEST.json'))['files']
        for rel,digest in outs.items():
            if '..' in Path(rel).parts or Path(rel).is_absolute():raise RuntimeError('H_OUTPUT_PATH_UNSAFE')
            if hashlib.sha256(z.read(H_PARENT_PREFIX+rel)).hexdigest()!=digest:
                raise RuntimeError('H_OUTPUT_HASH_FAIL '+rel)
        report=json.loads(z.read(H_PARENT_PREFIX+'results/report.json'))
        if report.get('version')!='v18.55h' or not report.get('authenticated_physical_source'):
            raise RuntimeError('H_PHYSICAL_SOURCE_NOT_AUTHENTICATED')
    print('V1855I_AUTHENTIC_H_OUTPUT_PASS',len(outs),flush=True)


def basis_from_h():
    p=ROOT/'inputs'/CFG['parent_h_filename']
    with zipfile.ZipFile(p) as z:
        table=list(csv.DictReader(io.StringIO(z.read(
            H_PARENT_PREFIX+'results/projected_plane_silhouette_display_basis.csv').decode())))
    subset=sorted((r for r in table if r['case']==CASES[0]),key=lambda r:int(r['axis_number']))
    if len(subset)!=2:raise RuntimeError('H_BASIS_MISSING')
    E=np.stack([[float(r[f'five_d_coordinate_{j}']) for j in range(1,6)] for r in subset],axis=1)
    if np.max(abs(E.T@E-np.eye(2)))>5e-10:raise RuntimeError('H_BASIS_NOT_ORTHONORMAL')
    return E,float(subset[0]['retained_fraction_reference_two_axes'])


def fixed_complement(E):
    cols=[]
    for _ in range(2):
        best=None;bestnorm=0
        for i in range(5):
            r=np.eye(5)[:,i]-E@(E.T@np.eye(5)[:,i])
            for q in cols:r-=q*np.dot(q,r)
            n=np.linalg.norm(r)
            if n>bestnorm:bestnorm=n;best=r
        if bestnorm<1e-7:raise RuntimeError('COMPLEMENT_DEGENERATE')
        cols.append(best/bestnorm)
    C=np.stack(cols,axis=1)
    if np.max(abs(np.column_stack([E,C]).T@np.column_stack([E,C])-np.eye(4)))>1e-11:
        raise RuntimeError('COMPLEMENT_NOT_ORTHONORMAL')
    return C


def all_views(E):
    C=fixed_complement(E)
    views={}
    for deg in CFG['i_display_tilts_deg']:
        t=np.deg2rad(float(deg))
        V=math.cos(t)*E+math.sin(t)*C
        if np.max(abs(V.T@V-np.eye(2)))>5e-11:raise RuntimeError('VIEW_NOT_ORTHONORMAL')
        views[f'tilt_{int(deg):02d}deg']=V
    return views


def plane_projection(u,v,E):
    """Projected unit disk is an ellipse; Gram eigenvalues are SO(2)-frame invariant."""
    a=np.stack([np.asarray(u)@E,np.asarray(v)@E],axis=1) # n,2 frame dirs,2 view axes
    G=np.einsum('nki,nkj->nij',a,a)
    eig,vec=np.linalg.eigh(G)
    eig=np.clip(eig,0.0,1.0)
    major=np.sqrt(eig[:,1]); minor=np.sqrt(eig[:,0]);total=eig.sum(axis=1)
    anis=np.divide(eig[:,1]-eig[:,0],total,out=np.full(len(total),np.nan),where=total>1e-12)
    ratio=np.divide(minor,major,out=np.full(len(major),np.nan),where=major>1e-12)
    a0=np.arctan2(vec[:,1,1],vec[:,0,1]) # projective orientation (mod pi)
    defined=(eig[:,1]-eig[:,0]>0.025)&(total>0.05)
    angle=np.full(len(a0),np.nan)
    # Do not bridge undefined-angle gaps: an apparent angle flip near a circle is not a physical flip.
    ids=np.flatnonzero(defined)
    if len(ids):
        edges=np.r_[0,np.flatnonzero(np.diff(ids)>1)+1,len(ids)]
        for i,j in zip(edges[:-1],edges[1:]):
            seg=ids[i:j]; angle[seg]=np.unwrap(2*a0[seg])/2
    return dict(G=G,major=major,minor=minor,anisotropy=anis,minor_over_major=ratio,
                orientation_rad=angle,orientation_defined=defined,projected_frame=a)


def principal_angles(U,V):
    singular=np.linalg.svd(U.T@V,compute_uv=False)
    return np.sort(np.rad2deg(np.arccos(np.clip(singular,-1,1))))


def events_for(x,signal,width,kind,case,n,view):
    h=np.median(np.diff(x));sigma=max(width/h,0.5)
    y=np.asarray(signal,float)
    if not np.all(np.isfinite(y)):return [],np.full_like(y,np.nan)
    sm=gaussian_filter1d(y,sigma=sigma,mode='nearest')
    amp=float(np.ptp(sm));prom=max(0.055*amp,2e-5)
    peaks,props=find_peaks(sm if kind=='anisotropy_peak' else -sm,
         distance=max(1,int(round(CFG['i_event_min_distance_xi']/h))),prominence=prom)
    guard=float(CFG['i_event_edge_guard_xi'])
    rows=[]
    for i,idx in enumerate(peaks):
        if not x[0]+guard<=x[idx]<=x[-1]-guard:continue
        rows.append(dict(case=case,n_nodes=n,view=view,smoothing_xi=width,kind=kind,
              xi=float(x[idx]),value=float(sm[idx]),prominence=float(props['prominences'][i]),
              source='projected model-plane ellipse, not physical contact'))
    return rows,sm


def csv_write(name,rows,columns=None):
    if not rows and columns is None:raise RuntimeError('EMPTY_RESULT_TABLE_WITHOUT_HEADER '+name)
    with (OUT/name).open('w',newline='') as f:
        cols=columns or list(rows[0]);w=csv.DictWriter(f,fieldnames=cols,extrasaction='ignore');w.writeheader();w.writerows(rows)


def plot_silhouette(case, x, u, v, views, selected, typ):
    nidx=np.linspace(0,len(x)-1,23,dtype=int);theta=np.linspace(0,2*np.pi,96)
    colors=plt.cm.viridis(np.linspace(0,1,len(nidx)))
    if typ=='rings':
        fig,axes=plt.subplots(1,len(selected),figsize=(7*len(selected),6),squeeze=False)
        for ax,viewname in zip(axes[0],selected):
            E=views[viewname]
            for j,i in enumerate(nidx):
                yz=np.outer(np.cos(theta),u[i]@E)+np.outer(np.sin(theta),v[i]@E)
                ax.plot(yz[:,0],yz[:,1],color=colors[j],lw=0.85,alpha=.76)
            ax.set(xlabel='display axis 1',ylabel='display axis 2',title=viewname)
            ax.axis('equal');ax.grid(alpha=.17)
        fig.suptitle(case+' | fixed 5D→2D projective silhouette: source-plane unit circles')
    else:
        fig=plt.figure(figsize=(11.5,8));ax=fig.add_subplot(111,projection='3d')
        E=views[selected[0]]
        for j,i in enumerate(nidx):
            yz=np.outer(np.cos(theta),u[i]@E)+np.outer(np.sin(theta),v[i]@E)
            ax.plot(np.full(len(theta),x[i]),yz[:,0],yz[:,1],color=colors[j],lw=1.05,alpha=.85)
        ax.set(xlabel='xi (source phase coordinate)',ylabel='fixed projection 1',zlabel='fixed projection 2',
               title=case+' | PROJECTION tube (xi + two display axes; NOT physical 3D)')
        ax.view_init(elev=22,azim=-58)
    fig.tight_layout();fig.savefig(OUT/(f'{case}_projective_silhouette_{typ}.png'),dpi=145);plt.close(fig)


def plot_profiles(case,x,projections,ev,eprofile):
    fig,axs=plt.subplots(3,1,figsize=(11,10),sharex=True)
    for viewname,p in projections.items():
        if viewname not in ('tilt_00deg','tilt_15deg','tilt_30deg'):continue
        axs[0].plot(x,p['major'],label=viewname,lw=1.4)
        axs[1].plot(x,p['minor'],label=viewname,lw=1.4)
        axs[2].plot(x,p['anisotropy'],label=viewname,lw=1.4)
    for ax in axs:
        for v in ev:ax.axvline(v,color='gray',alpha=.25,ls=':',lw=.8)
        ax.grid(alpha=.16);ax.legend(loc='best',fontsize=8)
    for ax,lab in zip(axs,['major semiaxis','minor semiaxis','projected anisotropy']):ax.set_ylabel(lab)
    axs[-1].set_xlabel('xi');fig.suptitle(case+' | silhouette gait varies with 5D projection')
    fig.tight_layout();fig.savefig(OUT/f'{case}_view_sensitivity_shape_profiles.png',dpi=150);plt.close(fig)

    fig,ax=plt.subplots(figsize=(11,5))
    for viewname,p in projections.items():
        if viewname=='tilt_90deg':continue
        ax.plot(x,gaussian_filter1d(p['anisotropy'],.18/np.median(np.diff(x))),label=viewname,lw=1.5)
    for e in ev:ax.axvline(e,color='black',ls=':',alpha=.3)
    ax.set(xlabel='xi',ylabel='smoothed projected anisotropy',title=case+' | gait event comparison vs overlap-defect peaks')
    ax.grid(alpha=.15);ax.legend();fig.tight_layout()
    fig.savefig(OUT/f'{case}_gait_events_vs_overlap.png',dpi=150);plt.close(fig)


def plot_alias(case,rows):
    fig,ax=plt.subplots(figsize=(8,5.4))
    for view in ('tilt_00deg','tilt_30deg'):
        sub=[r for r in rows if r['case']==case and r['view']==view]
        ax.scatter([r['ellipse_gram_distance'] for r in sub],
                   [r['intrinsic_max_principal_angle_deg'] for r in sub],
                   s=20,alpha=.7,label=view)
    ax.set(xlabel='projected ellipse Gram-distance (same view)',ylabel='max intrinsic 5D principal angle (deg)',
           title=case+' | similar silhouettes need NOT have equal 5D posture')
    ax.grid(alpha=.2);ax.legend();fig.tight_layout();fig.savefig(OUT/f'{case}_projection_aliasing_check.png',dpi=150);plt.close(fig)


def toy_oloid_static():
    t=np.linspace(0,2*np.pi,180)
    # Two unit circles in perpendicular planes, each passing through the other's center.
    A=np.stack([np.cos(t),np.sin(t),np.zeros_like(t)],axis=1)
    B=np.stack([np.zeros_like(t),1+np.cos(t),np.sin(t)],axis=1)
    fig=plt.figure(figsize=(8.5,6.3));ax=fig.add_subplot(111,projection='3d')
    ax.plot(*A.T,lw=2,color='tab:blue',label='circle A, z=0')
    ax.plot(*B.T,lw=2,color='tab:orange',label='circle B, x=0')
    # Convex hull surface shown translucently, no rolling or contact calculation.
    verts=np.vstack([A[::9],B[::9]])
    hull=ConvexHull(verts)
    polygons=[verts[s] for s in hull.simplices]
    ax.add_collection3d(Poly3DCollection(polygons,alpha=.045,facecolor='gray',edgecolor='none'))
    ax.scatter([0,0],[0,1],[0,0],s=20,color='black')
    ax.set(xlabel='x',ylabel='y',zlabel='z',title='OLOID CONSTRUCTION REFERENCE ONLY — two perpendicular unit circles')
    ax.set_box_aspect((2,3,2));ax.legend();fig.tight_layout()
    fig.savefig(OUT/'STATIC_OLOID_CONSTRUCTION_REFERENCE_NOT_ROLLING.png',dpi=140);plt.close(fig)


def synthetic_tests():
    rng=np.random.default_rng(55155)
    x=np.linspace(0,4,105)
    E=np.eye(5)[:,:2]
    u=np.tile(np.eye(5)[0],(len(x),1));v=np.tile(np.eye(5)[1],(len(x),1))
    base=plane_projection(u,v,E)
    gamma=.31*x+.12*np.sin(3*x)
    ug=np.cos(gamma)[:,None]*u+np.sin(gamma)[:,None]*v
    vg=-np.sin(gamma)[:,None]*u+np.cos(gamma)[:,None]*v
    moved=plane_projection(ug,vg,E)
    if np.max(abs(base['G']-moved['G']))>5e-14:raise RuntimeError('LOCAL_SO2_ELLIPSE_CHANGE')
    if not np.allclose(base['major'],1.0):raise RuntimeError('STATIC_PLANE_WRONG')
    Q,_=np.linalg.qr(rng.normal(size=(5,5)))
    glob=plane_projection(u@Q,v@Q,Q.T@E)
    if np.max(abs(base['G']-glob['G']))>5e-14:raise RuntimeError('GLOBAL_SO5_COVARIANCE_FAIL')
    C=fixed_complement(E)
    if np.linalg.norm(C.T@E)>1e-12:raise RuntimeError('COMPLEMENT_ORTHOGONALITY_FAIL')
    views=all_views(E)
    for V in views.values():
        if np.max(abs(V.T@V-np.eye(2)))>1e-10:raise RuntimeError('VIEW_ORTHOGONALITY_FAIL')
    a=.6
    U1=np.stack([np.cos(a)*np.eye(5)[0]+np.sin(a)*np.eye(5)[2],
                 np.cos(a)*np.eye(5)[1]+np.sin(a)*np.eye(5)[3]],axis=1)
    U2=np.stack([np.cos(a)*np.eye(5)[0]+np.sin(a)*np.eye(5)[4],
                 np.cos(a)*np.eye(5)[1]+np.sin(a)*np.eye(5)[2]],axis=1)
    p1=plane_projection(U1[:,0][None,:],U1[:,1][None,:],E)['G'][0]
    p2=plane_projection(U2[:,0][None,:],U2[:,1][None,:],E)['G'][0]
    angles=principal_angles(U1,U2)
    if np.linalg.norm(p1-p2)>1e-12 or max(angles)<10:
        raise RuntimeError('PROJECTION_ALIASING_CONTROL_FAIL')
    # A view's internal coordinate rotation cannot change major/minor axes.
    t=.42;R=np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])
    axes=plane_projection(U1[:,0][None,:],U1[:,1][None,:],E)
    rot=plane_projection(U1[:,0][None,:],U1[:,1][None,:],E@R)
    if max(abs(axes['major'][0]-rot['major'][0]),abs(axes['minor'][0]-rot['minor'][0]))>1e-12:
        raise RuntimeError('DISPLAY_ROTATION_SEMIAXIS_FAIL')
    # Constant planes cannot be turned into 'gait' by the event detector.
    ev,_=events_for(x,np.ones_like(x),.18,'anisotropy_peak','synthetic',105,'ref')
    if ev:raise RuntimeError('STATIC_FALSE_GAIT_FAIL')
    print('V1855I_SYNTHETIC_PROJECTION_GAUGE_ALIAS_AND_STATIC_CONTROLS_PASS',flush=True)


def serialize(obj):
    if isinstance(obj,dict):return {k:serialize(v) for k,v in obj.items()}
    if isinstance(obj,(list,tuple)):return [serialize(v) for v in obj]
    if isinstance(obj,(np.integer,)):return int(obj)
    if isinstance(obj,(float,np.floating)):return float(obj) if np.isfinite(obj) else None
    return obj


def get_o_events():
    E,P=H.load_event_records()
    out={}
    for case in CASES:
        out[case]=sorted(float(r['xi']) for r in E if r['case']==case and int(r['n_nodes'])==513
                         and r['kind']=='overlap_defect_peak')
    return out


def run(smoke):
    check_h_parent();H.authenticate_inputs();H.synthetic_geometry_tests();synthetic_tests()
    if smoke:
        print('V1855I_PREFLIGHT_PASS',flush=True);return
    OUT.mkdir(parents=True,exist_ok=True)
    original_basis,retained=basis_from_h();views=all_views(original_basis);overlap=get_o_events()
    basis_rows=[]
    for name,V in views.items():
        for k in range(2):basis_rows.append(dict(view=name,axis=k+1,
                **{f'five_d_coordinate_{j+1}':float(V[j,k]) for j in range(5)},
                source='h authenticated PCA basis plus deterministic orthogonal tilt',
                reference_retained_fraction=retained))
    shape_rows=[];events=[];grid_rows=[];intrinsic_rows=[];alias_rows=[];view_rows=[]
    # No synthetic 'oliod' movement; only a static geometric construction reference.
    toy_oloid_static()
    with ExitStack() as stack:
        parent=H.load_parent(stack,light=False)
        model=H.PhysicalData(parent,float(CFG['phase_probe_start']),float(CFG['phase_probe_stop']))
        for case in CASES:
            gs={};pr={}
            for n in GRIDS:
                pts=H.C.get_points(parent,model,case,n)
                x=np.array([p['xi'] for p in pts]);u=np.array([p['u'] for p in pts]);v=np.array([p['v'] for p in pts])
                if u.shape[1]!=5 or v.shape[1]!=5:raise RuntimeError('NOT_5D')
                gs[n]=(x,u,v)
                P={name:plane_projection(u,v,E) for name,E in views.items()}
                pr[n]=P
                for name,p in P.items():
                    for i,t in enumerate(x):
                        shape_rows.append(dict(case=case,n_nodes=n,xi=float(t),view=name,
                            major=float(p['major'][i]),minor=float(p['minor'][i]),
                            minor_over_major=float(p['minor_over_major'][i]),
                            anisotropy=float(p['anisotropy'][i]),
                            angle_rad=float(p['orientation_rad'][i]) if p['orientation_defined'][i] else '',
                            angle_defined=bool(p['orientation_defined'][i]),
                            g11=float(p['G'][i,0,0]),g12=float(p['G'][i,0,1]),g22=float(p['G'][i,1,1])))
                    for width in CFG['i_smoothing_xi']:
                        for kind,series in [('anisotropy_peak',p['anisotropy']),('minor_trough',p['minor'])]:
                            e,_=events_for(x,series,float(width),kind,case,n,name)
                            events.extend(e)
                print('V1855I_RECONSTRUCTED_MODEL_FRAMES',case,n,flush=True)
            x,u,v=gs[PRIMARY];P=pr[PRIMARY]
            plot_silhouette(case,x,u,v,views,['tilt_00deg','tilt_30deg'],'rings')
            plot_silhouette(case,x,u,v,views,['tilt_00deg'],'tube')
            plot_profiles(case,x,P,overlap[case],None)
            # SVD Grassmann distance: no silhouette alone can certify a 5D return.
            U=np.stack([u,v],axis=2)
            ref=P['tilt_00deg']
            names=('tilt_00deg','tilt_15deg','tilt_30deg','tilt_90deg')
            for name in names[1:]:
                p=P[name]
                cc=np.corrcoef(ref['anisotropy'],p['anisotropy'])[0,1]
                view_rows.append(dict(case=case,view=name,
                    correlation_of_anisotropy_with_reference=float(cc) if np.isfinite(cc) else '',
                    rms_anisotropy_difference=float(np.sqrt(np.mean((ref['anisotropy']-p['anisotropy'])**2))),
                    interpretation='projection perturbation, not physical gauge change'))
            for lag in CFG['i_lag_xi']:
                h=np.median(np.diff(x));step=int(round(lag/h))
                for i in range(0,len(x)-step):
                    theta=principal_angles(U[i],U[i+step])
                    intrinsic_rows.append(dict(case=case,kind='lag_scan',xi_start=float(x[i]),xi_end=float(x[i+step]),
                        delta_xi=float(x[i+step]-x[i]),intrinsic_angle_small_deg=float(theta[0]),
                        intrinsic_angle_large_deg=float(theta[1]),view='',ellipse_gram_distance=''))
            # Consecutive overlap-peak 5D separations, not automatically returns.
            for a,b in zip(overlap[case][:-1],overlap[case][1:]):
                i=int(np.argmin(abs(x-a)));j=int(np.argmin(abs(x-b)))
                theta=principal_angles(U[i],U[j]);delta=float(np.linalg.norm(ref['G'][i]-ref['G'][j]))
                intrinsic_rows.append(dict(case=case,kind='overlap_consecutive_peak',xi_start=float(x[i]),xi_end=float(x[j]),
                    delta_xi=float(x[j]-x[i]),intrinsic_angle_small_deg=float(theta[0]),
                    intrinsic_angle_large_deg=float(theta[1]),view='tilt_00deg',ellipse_gram_distance=delta))
            # Projection-alias stress: scan separated node pairs; only compare SAME-view ellipses.
            ix=np.arange(0,len(x),8,dtype=int)
            for name in ('tilt_00deg','tilt_30deg'):
                arr=P[name]['G'];candidates=[]
                for ia,i in enumerate(ix):
                    for j in ix[ia+1:]:
                        if x[j]-x[i]<.85:continue
                        distance=float(np.linalg.norm(arr[i]-arr[j]));theta=principal_angles(U[i],U[j])
                        candidates.append((distance,i,j,theta))
                for dist,i,j,theta in sorted(candidates,key=lambda t:t[0])[:35]:
                    alias_rows.append(dict(case=case,view=name,xi_a=float(x[i]),xi_b=float(x[j]),
                        delta_xi=float(x[j]-x[i]),ellipse_gram_distance=dist,
                        intrinsic_min_principal_angle_deg=float(theta[0]),
                        intrinsic_max_principal_angle_deg=float(theta[1]),
                        note='view-similar but 5D plane may be distinct'))
            plot_alias(case,alias_rows)
            # Event alignment and nested-grid stability.
            for name in views:
                e513=[r for r in events if r['case']==case and r['view']==name and r['n_nodes']==513
                     and r['smoothing_xi']==.18 and r['kind']=='anisotropy_peak']
                for n in (129,257):
                    ec=[r for r in events if r['case']==case and r['view']==name and r['n_nodes']==n
                         and r['smoothing_xi']==.18 and r['kind']=='anisotropy_peak']
                    for item in e513:
                        nearest=min(ec,key=lambda t:abs(t['xi']-item['xi'])) if ec else None
                        distance=abs(nearest['xi']-item['xi']) if nearest else None
                        grid_rows.append(dict(case=case,view=name,n_nodes=n,
                           fine_event_xi=item['xi'],coarse_event_xi=nearest['xi'] if nearest else '',
                           delta_xi=distance if distance is not None else '',
                           within_two_coarse_steps=bool(distance is not None and distance<=2*8/(n-1)+1e-12),
                           candidate_overlapping_reference='not independent observations'))
    csv_write('projection_basis_five_d.csv',basis_rows)
    csv_write('projected_gait_geometry_nodes.csv',shape_rows)
    csv_write('silhouette_gait_events.csv',events,['case','n_nodes','view','smoothing_xi','kind','xi','value','prominence','source'])
    csv_write('silhouette_event_grid_stability.csv',grid_rows,['case','view','n_nodes','fine_event_xi','coarse_event_xi','delta_xi','within_two_coarse_steps','candidate_overlapping_reference'])
    csv_write('intrinsic_5d_plane_return_and_lag.csv',intrinsic_rows)
    csv_write('projection_aliasing_pairs.csv',alias_rows)
    csv_write('projection_view_sensitivity.csv',view_rows)
    summary=[]
    for case in CASES:
        for name in views:
            rows=[r for r in events if r['case']==case and r['view']==name and r['n_nodes']==513
                        and r['smoothing_xi']==.18 and r['kind']=='anisotropy_peak']
            g=[r for r in grid_rows if r['case']==case and r['view']==name]
            pairs=[r for r in intrinsic_rows if r['case']==case and r['kind']=='overlap_consecutive_peak']
            summary.append(dict(case=case,view=name,reference_retained_fraction=retained,
              primary_event_count=len(rows),primary_event_xi=[round(r['xi'],8) for r in rows],
              grids_129_257_matched_count=sum(1 for r in g if r['within_two_coarse_steps']),
              grids_total_comparisons=len(g),
              max_intrinsic_principal_angle_over_overlap_event_pairs_deg=max([r['intrinsic_angle_large_deg'] for r in pairs],default=None)))
    report=dict(version='v18.55i',classification='PROJECTED_SILHOUETTE_GAIT_OLOID_LIKE_KINEMATIC_ANALOGY_NUMERICAL_DIAGNOSTIC_ONLY',
       parent_h_output_manifest_verified=True,physics_source_recomputed_from_authenticated_model=True,
       inherited_h_source_sha_verified=True,return_type='projective versus intrinsic 5D plane comparison',
       explicit_oloid_similarity_certificate='NOT_TESTABLE_FROM_5D_PLANE_SHADOWS',
       no_ground_contact_surface_or_no_slip_data=True,reference_silhouette_5d_retained_fraction=retained,
       reference_case=CASES[0],model_frame_cases=summary,
       limitations=['Projected ellipses are shadows of unit circles in model-derived 5D planes; not material surfaces or physical 3D oloid geometry.',
                    'An oloid is the convex hull of two perpendicular congruent circles with crossing-center condition; the present data cannot establish its no-slip rolling gait.',
                    'The four display views are measurements of the SAME model trajectory; they are not independent physical replications.',
                    'Similarity and interval measurements depend on view and smoothing; their persistence must be assessed, not assumed.',
                    'Intrinisic Grassmann principal-angle separations can expose same-looking shadows with different 5D postures.',
                    'No new dynamical field, constitutive law, mechanical contact, causal regeneration, or viscosity conclusion.'],
       reference_publications=[{'authors':'Dirnboeck & Stachel','year':1997,'title':'The Development of the Oloid','url':'https://www.geometrie.tuwien.ac.at/stachel/jgg0113.pdf'},
                               {'authors':'Kuleshov et al.','year':2011,'title':'Motion of the oloid on the horizontal plane','url':'https://nd.ics.org.ru/nd1104006/'}])
    (OUT/'report.json').write_text(json.dumps(serialize(report),indent=2,allow_nan=False)+'\n')
    msg=['# Q550 v18.55i — Projected Silhouette Gait & Oloid-Like Kinematic Analogy Audit','',
         '**Classification:** `'+report['classification']+'`','',
         '## Scientific result is bounded by representation','',
         'All observed silhouettes are projections of the **one** physical-source-derived 5D moving plane. No contact plane or rolling constraint is supplied. The static 2-circle oloid reference is **not a trajectory benchmark**.','',
         '## Main summaries','']
    for a in summary:
        msg.append(f"- {a['case']} {a['view']}: {a['primary_event_count']} anisotropy peaks; locations={a['primary_event_xi']}; 129/257 matched {a['grids_129_257_matched_count']}/{a['grids_total_comparisons']} fine-event comparisons")
    msg.extend(['','## Identity and projection controls','',
                '- Local SO(2) redefinitions and matched global SO(5) rotations preserve projected Gram spectra. Synthetic controls passed.',
                '- Different 5D planes can have identical 2D projected ellipses. Synthetic alias control passed.',
                '- Oloid shape, contact progression, and no-slip gait were **not** reconstructed from Q550 model observables.','',
                '## Reference geometry','',
                '- Oloid defined using two perpendicular congruent circles; see Dirnboeck & Stachel (1997) and Kuleshov et al. (2011).',
                '- The reference figure is STATIC and only illustrates construction; it is not used as a fit target.',''])
    (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('\n'.join(msg))
    print('V1855I_AUDIT_COMPLETE',len(shape_rows),'shape rows',len(events),'events',flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--smoke',action='store_true');a=ap.parse_args();run(a.smoke)
