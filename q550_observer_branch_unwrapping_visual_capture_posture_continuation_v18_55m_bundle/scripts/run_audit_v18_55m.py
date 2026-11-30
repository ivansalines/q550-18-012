#!/usr/bin/env python3
"""Q550 v18.55m — Observer branch unwrapping and visual-capture continuation.

Read authenticated v18.55l model-derived outputs and v18.55i four-view 2x2
projected Gram matrices. Recompute the full 180-degree observer objective,
its competing maxima and local transitions. Periodic angle seams, exchange
of global optimizers, and actual smooth model-plane transport are strictly
separate observables. No elastic force or material minimum is inferred.
"""
from __future__ import annotations
import argparse
import hashlib
import io
import json
import math
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results'
CFG=json.loads((ROOT/'inputs_config.json').read_text())
DTH=180.0/CFG['optimizer_grid_steps']
ANG=np.arange(CFG['optimizer_grid_steps'],dtype=float)*DTH
RAD=np.deg2rad(ANG)
COS=np.cos(RAD);SIN=np.sin(RAD)
COL={'original__shared':'#286d9b','autonomous__autonomous':'#c06e34'}


def sha_bytes(x): return hashlib.sha256(x).hexdigest()


def sha_file(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()


def verified_zip(parent_path, expected_sha, which, which_manifest='OUTPUT_MANIFEST.json'):
    if not parent_path.is_file() or sha_file(parent_path)!=expected_sha:
        raise RuntimeError('PARENT_'+which+'_SHA256_MISMATCH')
    with zipfile.ZipFile(parent_path) as z:
        bad=z.testzip()
        if bad:raise RuntimeError('PARENT_'+which+'_CRC_FAIL '+bad)
        prefix=z.namelist()[0].split('/')[0]+'/'
        manifest=json.loads(z.read(prefix+which_manifest))['files']
        for k,v in manifest.items():
            if k.startswith('/') or '..' in Path(k).parts:
                raise RuntimeError('UNSAFE_PARENT_PATH '+k)
            if sha_bytes(z.read(prefix+k))!=v:
                raise RuntimeError('PARENT_'+which+'_MANIFEST_MISMATCH '+k)
        print('V1855M_AUTHENTIC_'+which+'_PASS',len(manifest),flush=True)
    return prefix


def parent_data():
    src_path=ROOT/'inputs'/CFG['parent_l_source_filename']
    server_path=ROOT/'inputs'/CFG['parent_l_server_filename']
    verified_zip(src_path,CFG['parent_l_source_sha256'],'L_SOURCE','SOURCE_MANIFEST.json')
    verified_zip(server_path,CFG['parent_l_server_sha256'],'L_SERVER','OUTPUT_MANIFEST.json')
    with zipfile.ZipFile(src_path) as source:
        p=source.namelist()[0].split('/')[0]+'/'
        nested=source.read(p+CFG['parent_i_nested_path_in_l_source'])
        if sha_bytes(nested)!=CFG['parent_i_sha256_from_l_source']:
            raise RuntimeError('INHERITED_I_SHA256_MISMATCH')
    with zipfile.ZipFile(io.BytesIO(nested)) as zi:
        ip=zi.namelist()[0].split('/')[0]+'/'
        om=json.loads(zi.read(ip+'OUTPUT_MANIFEST.json'))['files']
        for rel,expected in om.items():
            if sha_bytes(zi.read(ip+rel))!=expected:
                raise RuntimeError('INHERITED_I_OUTPUT_SHA_FAIL '+rel)
        geom=pd.read_csv(io.BytesIO(zi.read(ip+'results/projected_gait_geometry_nodes.csv')))
        print('V1855M_AUTHENTIC_I_OUTPUT_PASS',len(om),flush=True)
    with zipfile.ZipFile(server_path) as zs:
        rp=zs.namelist()[0].split('/')[0]+'/'
        geom_l=pd.read_csv(io.BytesIO(zs.read(rp+'results/admissible_5d_plane_four_view_completion.csv')))
        aux=pd.read_csv(io.BytesIO(zs.read(rp+'results/projected_curve_stretch_bending_model_posture_rates.csv')))
        origin_manifest=json.loads(zs.read(rp+'SOURCE_MANIFEST.json'))
    with zipfile.ZipFile(src_path) as z:
        sp=z.namelist()[0].split('/')[0]+'/'
        src_manifest=json.loads(z.read(sp+'SOURCE_MANIFEST.json'))
        if origin_manifest!=src_manifest: raise RuntimeError('SERVER_L_SOURCE_MANIFEST_DIFFERS_FROM_L_SOURCE_ARCHIVE')
    if geom.duplicated(['case','n_nodes','xi','view']).any(): raise RuntimeError('DUPLICATE_I_VIEW_NODES')
    if geom_l.duplicated(['case','n_nodes','xi']).any(): raise RuntimeError('DUPLICATE_L_NODES')
    assert all(geom_l.n_nodes.isin(CFG['sampling_grids']))
    assert len(geom_l)==2*sum(CFG['sampling_grids'])
    assert len(geom)==4*len(geom_l)
    assert len(aux)==len(geom_l)
    return geom,geom_l,aux


def obj(theta,g0,g90,m):
    """Minor/major of the projected rank-2 plane Gram at observer tilt theta [deg]."""
    t=np.deg2rad(np.asarray(theta,dtype=float))
    c=np.cos(t);s=np.sin(t)
    g11=c*c*g0[0,0]+s*s*g90[0,0]+c*s*m[0,0]
    g22=c*c*g0[1,1]+s*s*g90[1,1]+c*s*m[1,1]
    g12=c*c*g0[0,1]+s*s*g90[0,1]+c*s*m[0,1]
    tr=g11+g22
    de=np.hypot(g11-g22,2*g12)
    return np.sqrt(np.maximum(tr-de,0)/np.maximum(tr+de,1e-14))


def director_dist(a,b):
    """Unsigned separation of 180-degree-periodic observer directions."""
    return abs((a-b+90)%180-90)


def unwrap_director(y):
    """Shortest-step lifting of the periodic coordinate (NOT peak branch tracking)."""
    x=np.asarray(y,dtype=float)
    return np.rad2deg(np.unwrap(np.deg2rad(2*x)))/2


def extract_grams(d):
    gg={}
    for name in ['tilt_00deg','tilt_15deg','tilt_30deg','tilt_90deg']:
        v=d[d.view==name].sort_values('xi').reset_index(drop=True)
        if len(v)*4!=len(d): raise RuntimeError('MISSING_VIEWS_'+name)
        gg[name]=v
    xs=gg['tilt_00deg'].xi.to_numpy(float)
    for v in gg.values():
        if np.max(abs(v.xi.to_numpy(float)-xs))>1e-10:raise RuntimeError('XI_GRID_MISMATCH')
    def matrices(v):
        t=gg[v]
        g=np.empty((len(t),2,2))
        g[:,0,0]=t.g11.to_numpy(float)
        g[:,0,1]=g[:,1,0]=t.g12.to_numpy(float)
        g[:,1,1]=t.g22.to_numpy(float)
        return g
    g0=matrices('tilt_00deg');g15=matrices('tilt_15deg');g30=matrices('tilt_30deg');g90=matrices('tilt_90deg')
    t=np.pi/12
    m=(g15-(np.cos(t)**2)*g0-(np.sin(t)**2)*g90)/(np.cos(t)*np.sin(t))
    t=np.pi/6
    pred=np.cos(t)**2*g0+np.sin(t)**2*g90+np.cos(t)*np.sin(t)*m
    res=np.linalg.norm((g30-pred).reshape(len(xs),4),axis=1)
    assert np.max(res)<1e-12
    return xs,g0,g90,m,res


def optimize_observer(g0,g90,m):
    f=obj(ANG,g0,g90,m)
    # Periodic peak detection: angle 0 and 180 are the SAME coordinate point.
    inds=np.flatnonzero((f>=np.roll(f,1))&(f>=np.roll(f,-1)))
    if len(inds)==0: inds=np.array([int(np.argmax(f))])
    peaks=[]
    for j in inds:
        theta0=ANG[j]
        # Search across period seam using the 180-degree periodic objective.
        res=minimize_scalar(lambda t:-float(obj(t,g0,g90,m)),
            method='bounded',bounds=(theta0-DTH,theta0+DTH),
            options={'xatol':1e-9})
        th=float(res.x%180)
        val=float(-res.fun)
        if not any(director_dist(th,x[0])<DTH/4 for x in peaks):
            peaks.append((th,val))
    peaks.sort(key=lambda x:-x[1])
    b=peaks[0]; runner=peaks[1] if len(peaks)>1 else (np.nan,np.nan)
    h=.2
    curvature=(float(obj(b[0]+h,g0,g90,m))+float(obj(b[0]-h,g0,g90,m))-2*b[1])/(h*h)
    return b,runner,len(peaks),curvature


def complete_case(case,n_nodes,d_i,d_l):
    di=d_i[(d_i.case==case)&(d_i.n_nodes==n_nodes)]
    dl=d_l[(d_l.case==case)&(d_l.n_nodes==n_nodes)].sort_values('xi').reset_index(drop=True)
    xi,g0,g90,m,res=extract_grams(di)
    if len(xi)!=n_nodes or len(dl)!=n_nodes:raise RuntimeError('SAMPLE_COUNT_INCONSISTENT')
    if np.max(abs(xi-dl.xi.to_numpy(float)))>1e-10:raise RuntimeError('PARENT_L_XI_MISMATCH')
    rows=[];landscape=None
    if n_nodes==CFG['primary_nodes']:landscape=np.empty((len(xi),len(ANG)),dtype=np.float32)
    for k in range(len(xi)):
        best,second,pk,curv=optimize_observer(g0[k],g90[k],m[k])
        f0=float(obj(0,g0[k],g90[k],m[k]))
        if abs(f0-float(dl.iloc[k].reference_circularity))>CFG['strict_l_reference_replay_tol']:
            raise RuntimeError('L_REFERENCE_CIRCULARITY_REPLAY_MISMATCH')
        if abs(best[1]-float(dl.iloc[k].optimal_view_circularity))>CFG['strict_l_ratio_replay_tol']:
            raise RuntimeError(f'L_OPTIMIZED_CIRCULARITY_REPLAY_MISMATCH {case} {n_nodes} {xi[k]}')
        if landscape is not None:landscape[k]=obj(ANG,g0[k],g90[k],m[k])
        r=dl.iloc[k]
        rows.append(dict(case=case,n_nodes=n_nodes,xi=xi[k],
            wrapped_global_optimum_deg=best[0],parent_l_wrapped_deg=float(r.optimal_view_angle_deg),
            reference_circularity=f0,optimal_view_circularity=best[1],
            competing_local_peak_count=pk,runner_up_tilt_deg=second[0],
            runner_up_circularity=second[1],
            peak_margin=best[1]-second[1] if np.isfinite(second[1]) else np.nan,
            peak_separation_deg=director_dist(best[0],second[0]) if np.isfinite(second[0]) else np.nan,
            objective_second_derivative_per_deg2=curv,
            l_parent_optimized_ratio_residual=best[1]-r.optimal_view_circularity,
            fixed_view_replay_residual=float(res[k]),
            model_plane_speed=float(r.model_plane_speed),model_spin=float(r.model_spin),
            model_bmag=float(r.model_bmag),
            model_log_amplitude_derivative=float(r.model_log_amplitude_derivative),
            reference_gram_arclength_rate=float(r.reference_gram_arclength_rate_per_xi),
            reference_gram_normal_acceleration=float(r.reference_gram_normal_acceleration)))
    df=pd.DataFrame(rows)
    wrapped=df.wrapped_global_optimum_deg.to_numpy(float)
    unwrapped=unwrap_director(wrapped)
    delta_raw=np.diff(wrapped)
    delta_dir=(delta_raw+90)%180-90
    seam=(abs(delta_raw)>CFG['seam_raw_jump_deg']) & (abs(delta_dir)<CFG['seam_nearby_displacement_deg'])
    switch=(abs(delta_dir)>CFG['branch_switch_angle_deg'])
    # Mask the derivatives at all optimizer switches and at physical interval endpoints.
    valid=np.ones(len(xi),bool)
    valid[0]=False;valid[-1]=False
    for j in np.flatnonzero(switch):valid[j]=False;valid[j+1]=False
    theta_rate=np.gradient(unwrapped,xi,edge_order=2)
    theta_rate[~valid]=np.nan
    df['unwrapped_global_optimum_deg']=unwrapped
    df['seam_0_180_on_step_from_previous']=np.r_[False,seam]
    df['global_optimizer_branch_switch_from_previous']=np.r_[False,switch]
    df['angular_step_director_deg_from_previous']=np.r_[np.nan,delta_dir]
    df['observer_angle_rate_deg_per_xi_masked']=theta_rate
    df['observer_angle_rate_well_defined']=valid
    df['competing_peaks_near_tie']=df.peak_margin<=CFG['two_peak_competition_tol']
    if np.any(switch & seam):raise RuntimeError('SEAM_MISCLASSIFIED_AS_SWITCH')
    # A continuous model-derived plane speed cannot by itself imply optimizer continuity.
    if not np.isfinite(df.model_plane_speed).all():raise RuntimeError('NONFINITE_MODEL_PLANE_SPEED')
    return df,landscape


def synthetic_tests():
    # Raw 180-degree coordinate seam is exactly removed by shortest-step lift.
    q=np.array([177.,179.,1.,3.]);u=unwrap_director(q)
    assert np.allclose(np.diff(u),[2,2,2])
    # A 52-degree jump between two distinct admissible peaks is NOT a seam.
    q=np.array([134.,84.,82.]);u=unwrap_director(q)
    assert abs(u[1]-u[0])>40
    # Invariance of projector shadows when the 2D orthonormal frame is re-gauged.
    rng=np.random.default_rng(1855)
    Q,_=np.linalg.qr(rng.normal(size=(5,5)))
    F=Q[:,:2];P=F@F.T
    t=.47;rot=np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])
    assert np.linalg.norm(P-(F@rot)@(F@rot).T)<1e-12
    E0=Q[:,[0,2]];E90=Q[:,[1,3]]
    def g(th):
        V=np.cos(th)*E0+np.sin(th)*E90
        return V.T@P@V
    g0,g90,g15=g(0),g(np.pi/2),g(np.pi/12)
    m=(g15-np.cos(np.pi/12)**2*g0-np.sin(np.pi/12)**2*g90)/(np.cos(np.pi/12)*np.sin(np.pi/12))
    assert abs(float(obj(0,g0,g90,m))-float(obj(180,g0,g90,m)))<1e-12
    best,second,npk,curv=optimize_observer(g0,g90,m)
    assert npk>=1 and np.isfinite(best[1]) and best[1]<=1+1e-9
    assert abs(best[1]-max(obj(ANG,g0,g90,m)))<1e-6
    # A fabricated independent view is not reproducible from the same observer family.
    bad=g(np.pi/6)+.10*np.eye(2)
    pred=np.cos(np.pi/6)**2*g0+np.sin(np.pi/6)**2*g90+np.cos(np.pi/6)*np.sin(np.pi/6)*m
    assert np.linalg.norm(bad-pred)>.1
    print('V1855M_SYNTHETIC_SEAM_BRANCH_RANK2_GAUGE_NEGATIVE_CONTROL_PASS',flush=True)


def events(all_profiles):
    summary=[];step_events=[]
    for (case,n),df in all_profiles.groupby(['case','n_nodes'],sort=False):
        df=df.sort_values('xi').reset_index(drop=True)
        xi=df.xi.to_numpy(float)
        for typ,col in [('OBSERVER_OPTIMUM_BRANCH_EXCHANGE','global_optimizer_branch_switch_from_previous'),
                        ('ANGULAR_0_180_SEAM','seam_0_180_on_step_from_previous')]:
            for j in np.flatnonzero(df[col].to_numpy(bool)):
                left=df.iloc[j-1];right=df.iloc[j]
                step_events.append(dict(case=case,n_nodes=int(n),event_kind=typ,
                    xi_left=float(left.xi),xi_right=float(right.xi),xi_mid=.5*(left.xi+right.xi),
                    theta_before_deg=float(left.wrapped_global_optimum_deg),
                    theta_after_deg=float(right.wrapped_global_optimum_deg),
                    director_step_deg=float(right.angular_step_director_deg_from_previous),
                    peak_margin_left=float(left.peak_margin),peak_margin_right=float(right.peak_margin),
                    projected_circularity_before=float(left.optimal_view_circularity),
                    projected_circularity_after=float(right.optimal_view_circularity),
                    model_plane_speed_before=float(left.model_plane_speed),
                    model_plane_speed_after=float(right.model_plane_speed),
                    classification=('OPTIMIZER_BRANCH_CHANGE_NOT_PHYSICAL_POSTURE_JUMP' if typ=='OBSERVER_OPTIMUM_BRANCH_EXCHANGE'
                                    else 'PERIODIC_ANGLE_SEAM_NO_THIRD_BRANCH_JUMP')))
        for ev,(lo,hi) in CFG['event_windows'].items():
            w=df[(df.xi>=lo)&(df.xi<=hi)]
            sw=w[w.global_optimizer_branch_switch_from_previous]
            se=w[w.seam_0_180_on_step_from_previous]
            row=dict(case=case,n_nodes=int(n),event=ev,
                     branch_switch_count=int(len(sw)),seam_count=int(len(se)),
                     min_peak_margin=float(w.peak_margin.min()) if w.peak_margin.notna().any() else np.nan,
                     peak_max=float(w.optimal_view_circularity.max()),
                     min_plane_speed=float(w.model_plane_speed.min()),
                     max_plane_speed=float(w.model_plane_speed.max()),
                     event_kind=('MULTI_LOCAL_PEAK_GLOBAL_OPTIMUM_SWITCH' if len(sw) else
                                 'PERIODIC_SEAM_CONTINUOUS_DIRECTOR' if len(se) else
                                 'NO_DETECTED_EVENT_WITHIN_WINDOW'),
                     interpretation='OBSERVED_OPTIMIZER_GEOMETRY_NOT_MATERIAL_ELASTIC_FORCE')
            summary.append(row)
    return pd.DataFrame(step_events),pd.DataFrame(summary)


def common_plot_look(ax):
    ax.grid(alpha=.18)
    ax.spines[['top','right']].set_visible(False)


def plot_case(case,df,landscape):
    df=df.sort_values('xi').reset_index(drop=True)
    col=COL[case];xi=df.xi.to_numpy(float)
    un=df.unwrapped_global_optimum_deg.to_numpy(float)
    raw=df.wrapped_global_optimum_deg.to_numpy(float)
    sw=df.global_optimizer_branch_switch_from_previous.to_numpy(bool)
    seam=df.seam_0_180_on_step_from_previous.to_numpy(bool)
    def save(fig,name):
        fig.savefig(OUT/(case+'__'+name+'.png'),dpi=170,bbox_inches='tight');plt.close(fig)
    # 1. Representative figure: raw vs modulo-180-unwrapped optimum.
    fig,axs=plt.subplots(2,1,figsize=(12,7),sharex=True,layout='constrained')
    axs[0].plot(xi,raw,color=col,lw=1.9,label='Wrapped global optimum (0..180°)')
    axs[1].plot(xi,un,color=col,lw=1.9,label='Director-unwrapped optimum')
    for ax in axs:
        for x in xi[sw]:ax.axvline(x,color='#aa362c',ls='--',alpha=.8)
        for x in xi[seam]:ax.axvline(x,color='#16958b',ls=':',alpha=.6)
        ax.set_ylabel('Observer tilt (deg)');common_plot_look(ax);ax.legend(loc='upper right',fontsize=9)
    axs[-1].set_xlabel('xi')
    fig.suptitle(case+' — angular seam removal does not remove competing-peak exchanges')
    save(fig,'optimal_tilt_wrapped_vs_unwrapped')
    # 2. Tilt rate masked at the optimizer exchange steps.
    fig,axs=plt.subplots(2,1,figsize=(12,7),sharex=True,layout='constrained')
    axs[0].plot(xi,un,lw=1.6,color=col)
    axs[1].plot(xi,df.observer_angle_rate_deg_per_xi_masked,lw=1.6,color=col)
    for ax in axs:
        for x in xi[sw]:ax.axvline(x,color='#aa362c',ls='--',alpha=.7)
        for x in xi[seam]:ax.axvline(x,color='#16958b',ls=':',alpha=.5)
        common_plot_look(ax)
    axs[0].set_ylabel('Unwrapped tilt (deg)')
    axs[1].set_ylabel('Rate (deg / xi), jumps masked');axs[1].set_xlabel('xi')
    fig.suptitle(case+' — avoid differentiating across global-optimizer branch exchanges')
    save(fig,'unwrapped_tilt_rate_and_branch_switches')
    # 3. circularity and angle; named 'what the view captures'.
    fig,ax=plt.subplots(figsize=(12,5),layout='constrained')
    ax.plot(xi,df.reference_circularity,color='#79858a',label='Reference view 0° circularity')
    ax.plot(xi,df.optimal_view_circularity,color=col,label='Optimized observer circularity')
    ax2=ax.twinx();ax2.plot(xi,un,color='#6d409f',alpha=.55,label='Unwrapped optimal tilt')
    ax2.set_ylabel('Observer tilt (deg)',color='#6d409f')
    for x in xi[sw]:ax.axvline(x,color='#aa362c',ls='--',alpha=.55)
    ax.set_ylabel('minor / major');ax.set_xlabel('xi');common_plot_look(ax)
    h1,l1=ax.get_legend_handles_labels();h2,l2=ax2.get_legend_handles_labels()
    ax.legend(h1+h2,l1+l2,fontsize=9,loc='lower center')
    ax.set_title(case+' — circularity of the observer family vs its chosen angle')
    save(fig,'circularity_vs_unwrapped_tilt')
    # 4. three event windows, with competing local maxima where present.
    fig,axs=plt.subplots(3,1,figsize=(12,9),layout='constrained')
    for ax,(event,(lo,hi)) in zip(axs,CFG['event_windows'].items()):
        v=df[(df.xi>=lo)&(df.xi<=hi)]
        ax.plot(v.xi,v.unwrapped_global_optimum_deg,color=col,lw=2,label='Global optimum unwrapped')
        alt=v[v.runner_up_tilt_deg.notna()]
        if len(alt):
            # Show raw secondary peak tilt; these points are not necessarily a connected tracked branch.
            ax.scatter(alt.xi,alt.runner_up_tilt_deg,s=6,color='#e3a044',alpha=.6,label='Local competitor angle (wrapped)')
        for x in v[v.global_optimizer_branch_switch_from_previous].xi:ax.axvline(x,ls='--',color='#a93c35')
        for x in v[v.seam_0_180_on_step_from_previous].xi:ax.axvline(x,ls=':',color='#16a698')
        ax.set_title(event+' — event window');ax.set_ylabel('Tilt (deg)');common_plot_look(ax)
        ax.legend(fontsize=8,loc='best')
    axs[-1].set_xlabel('xi')
    fig.suptitle(case+' — three visually selected gestures; distinct geometric causes')
    save(fig,'event_windows_xi16_xi20_xi22')
    # 5. Peak margin, with missing second peak left NaN (never invent one).
    fig,axs=plt.subplots(2,1,figsize=(12,7),sharex=True,layout='constrained')
    axs[0].plot(xi,df.peak_margin,color=col,lw=1.4)
    axs[0].set_ylabel('Best − second local max')
    axs[1].plot(xi,df.competing_local_peak_count,color=col,lw=1.3)
    axs[1].set_ylabel('Number of distinct local peaks')
    for ax in axs:
        for x in xi[sw]:ax.axvline(x,color='#aa362c',ls='--',alpha=.55)
        for x in xi[seam]:ax.axvline(x,color='#16958b',ls=':',alpha=.4)
        common_plot_look(ax)
    axs[1].set_xlabel('xi')
    fig.suptitle(case+' — optimizer competition is not the 0°/180° seam')
    save(fig,'observer_competing_peak_margin')
    # 6. Actual observer objective landscape: xi across, angle along Y, not 3D material geometry.
    fig,ax=plt.subplots(figsize=(12,6),layout='constrained')
    im=ax.imshow(landscape.T,origin='lower',aspect='auto',extent=[xi[0],xi[-1],0,180],
                 interpolation='nearest',cmap='viridis')
    ax.scatter(xi,raw,c='white',s=1.7,alpha=.8,label='Global optimum')
    for x in xi[sw]:ax.axvline(x,color='#e99b91',ls='--',alpha=.7)
    ax.set_xlabel('xi');ax.set_ylabel('Observer tilt modulo 180°')
    ax.set_title(case+' — reconstructed circularity objective over all observer tilts')
    fig.colorbar(im,ax=ax,label='Projected minor / major')
    save(fig,'observer_objective_landscape_all_180deg')
    # 7. Precise local objective cross-sections for 16, 20 and 22.
    fig,axs=plt.subplots(1,3,figsize=(15,4.5),layout='constrained')
    cuts=[('A: competing peaks',16.1875,16.203125),('B: competing peaks',20.140625,20.15625),('C: seam',21.984375,22.015625)]
    for ax,(name,x1,x2) in zip(axs,cuts):
        for x,ls in [(x1,'-'),(x2,'--')]:
            j=int(np.argmin(abs(xi-x)));ax.plot(ANG,landscape[j],ls,lw=1.8,label=f'xi={xi[j]:.6f}')
        ax.set_title(name);ax.set_xlabel('Tilt modulo 180°');ax.set_ylabel('minor/major')
        common_plot_look(ax);ax.legend(fontsize=8)
    fig.suptitle(case+' — two global-peak exchanges, but a single optimum crossing the periodic seam')
    save(fig,'peak_landscapes_at_xi16_xi20_xi22')
    # 8. Observer change vs smooth model-derived transport proxies.
    fig,axs=plt.subplots(4,1,figsize=(12,10),sharex=True,layout='constrained')
    series=[(un,'Optimal observer tilt unwrapped (deg)'),(df.model_plane_speed,'Model 5D plane speed'),
            (df.model_spin,'Model frame internal spin'),(df.model_log_amplitude_derivative,'Model log-amplitude derivative')]
    for ax,(values,label) in zip(axs,series):
        ax.plot(xi,values,color=col,lw=1.8)
        ax.set_ylabel(label)
        for x in xi[sw]:ax.axvline(x,color='#aa362c',ls='--',alpha=.6)
        for x in xi[seam]:ax.axvline(x,color='#16958b',ls=':',alpha=.4)
        common_plot_look(ax)
    axs[-1].set_xlabel('xi')
    fig.suptitle(case+' — observer-optimizer switching does not imply a discontinuous physical plane')
    save(fig,'observer_branch_vs_model_posture_rates')
    # 9. Near-22 periodic seam, with both equivalent wraps plotted without false 180-degree jumps.
    w=df[(df.xi>=21.8)&(df.xi<=22.45)]
    fig,axs=plt.subplots(2,1,figsize=(12,7),sharex=True,layout='constrained')
    axs[0].plot(w.xi,w.wrapped_global_optimum_deg,color='#7c91a1',marker='.',ms=3,label='0–180° coordinate')
    axs[0].plot(w.xi,w.unwrapped_global_optimum_deg,color=col,lw=2,label='Unwrapped director')
    axs[1].plot(w.xi,w.objective_second_derivative_per_deg2,color=col,lw=1.8,label='Curvature of circularity objective at optimum')
    for ax in axs:
        for x in w[w.seam_0_180_on_step_from_previous].xi:ax.axvline(x,color='#16958b',ls=':',alpha=.5)
        common_plot_look(ax);ax.legend(fontsize=8)
    axs[0].set_ylabel('Observer tilt (deg)');axs[1].set_ylabel('Second derivative / deg²')
    axs[1].set_xlabel('xi')
    fig.suptitle(case+' — periodic seam at xi≈22 is not a separate global-optimizer branch switch')
    save(fig,'seam_ambiguity_near_xi22')


def comparison_plot(df):
    primary=df[df.n_nodes==CFG['primary_nodes']]
    fig,axs=plt.subplots(3,1,figsize=(12,9),sharex=True,layout='constrained')
    for case in CFG['cases']:
        q=primary[primary.case==case].sort_values('xi')
        c=COL[case]
        axs[0].plot(q.xi,q.unwrapped_global_optimum_deg,label=case,color=c)
        axs[1].plot(q.xi,q.optimal_view_circularity,label=case,color=c)
        axs[2].plot(q.xi,q.model_plane_speed,label=case,color=c)
    axs[0].set_ylabel('Unwrapped optimal tilt (deg)')
    axs[1].set_ylabel('Optimized circularity')
    axs[2].set_ylabel('5D plane speed')
    for ax in axs:common_plot_look(ax);ax.legend(fontsize=9)
    axs[2].set_xlabel('xi')
    fig.suptitle('Original/shared versus autonomous/autonomous — observer branch and model plane')
    fig.savefig(OUT/'original_autonomous_observer_branch_comparison.png',dpi=170,bbox_inches='tight');plt.close(fig)


def report(profile,changes,summary):
    classification='OBSERVER_BRANCH_UNWRAPPING_AND_VISUAL_POSTURE_CAPTURE_DIAGNOSTIC_ONLY'
    o=profile[(profile.case=='original__shared')&(profile.n_nodes==CFG['primary_nodes'])]
    a=profile[(profile.case=='autonomous__autonomous')&(profile.n_nodes==CFG['primary_nodes'])]
    info={'classification':classification,'nodes_total':int(len(profile)),
        'input_provenance':'v18.55l authenticated server results, v18.55i authenticated physical projection outputs',
        'model_integration_run':False,
        'case_summary':{},
        'scientific_limits':['Angle is observer optimum, not a physical material posture angle.',
         'Branches are global argmax choices; global-optimizer exchange is not physical state jump.',
         '0 degrees and 180 degrees denote the same unoriented observer plane.',
         'One physical model-derived 5D plane has multiple possible observer views.',
         'No material elastic forces, stresses, energy minima, or causes established.']}
    lines=['# Q550 v18.55m — Observer-Branch Unwrapping & Visual-Capture Posture Continuation Audit','',
        '**Classification:** `'+classification+'`','',
        '## Authenticated results','',
        'The source is the independently supplied v18.55l server sendback plus the authenticated v18.55i embedded in the source bundle of v18.55l.',
        'Both source and output manifests are checked before analysis.',
        'The observer objective is recomputed from 2×2 Gram matrices of the projected model plane.',
        'No new 5D physical trajectory integration is performed.','',
        '### Three visual-capture events','',
        '| Case | xi interval | Geometric classification |', '|---|---|---|']
    bullet_lines=[]
    for case in CFG['cases']:
        s=summary[(summary.case==case)&(summary.n_nodes==CFG['primary_nodes'])]
        ev=changes[(changes.case==case)&(changes.n_nodes==CFG['primary_nodes'])]
        info['case_summary'][case]={
            'max_abs_parent_l_ratio_replay_residual':float(profile[(profile.case==case)].l_parent_optimized_ratio_residual.abs().max()),
            'max_4_view_relation_residual':float(profile[(profile.case==case)].fixed_view_replay_residual.max()),
            'global_optimizer_branch_switch_intervals':ev[ev.event_kind=='OBSERVER_OPTIMUM_BRANCH_EXCHANGE'][['xi_left','xi_right']].to_dict('records'),
            'periodic_seam_intervals':ev[ev.event_kind=='ANGULAR_0_180_SEAM'][['xi_left','xi_right']].to_dict('records'),
            'max_circularity':float(profile[(profile.case==case)&(profile.n_nodes==CFG['primary_nodes'])].optimal_view_circularity.max())}
        for r in ev.itertuples():
            lines.append(f'| {case} | {r.xi_left:.6f}–{r.xi_right:.6f} | {r.event_kind} |')
        for e in s.itertuples():
            if e.branch_switch_count or e.seam_count:
                margin=f'{e.min_peak_margin:.7g}' if np.isfinite(e.min_peak_margin) else 'not applicable (one local optimum)'
                bullet_lines.append(f'- **{case} — {e.event}:** {e.event_kind}; maximum circularity {e.peak_max:.8f}; minimum best/second peak margin {margin}.')
    lines.extend(['','### Event-window measurements','']+bullet_lines+['','## Meaning of the three gestures','',
        'The two jumps near xi≈16.2 and xi≈20.14 are swaps between distinct local maxima of the circularity-optimization objective, not crossings of the 0/180 periodic seam.',
        'Near xi≈22 the observer director passes through the 0/180 coordinate seam: an unwrapped director is continuous there. A brief zero-angle plateau in the parent plot is not a separate branch switch.',
        'The physical model-plane speed and internal frame-spin columns remain independent diagnostics. An observer-optimum exchange does **not** prove a discontinuity or causal redirection of the physical plane.',
        '', '## Sampling and derivative limits','',
        'The 129/257/513 grids share physical samples; agreement at a common node is not independent integration convergence.',
        'Switch intervals bracket the crossings in sampled xi, not a certified dynamical bifurcation location.',
        'Angle derivatives are masked across global-optimizer branch exchanges. Derivative values near sample endpoints or narrow competing-maxima windows need extra caution.',
        'Only the observer family inherited from the physical model projection is studied; no all-possible-observer statement is made.',
        '', '## Interpretation boundary','',
        'Neither an elastic-field redirection, physical repulsion, moving geometrical minimum nor material surface is deduced here.',
        'The eye identified three visual gestures, of which two are changes of global optimizing observer branch and the third is primarily a periodic-coordinate seam.', ''])
    (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('\n'.join(lines))
    (OUT/'report.json').write_text(json.dumps(info,indent=2,allow_nan=False)+'\n')
    print('V1855M_VERIFIED_RESULT',json.dumps(info['case_summary'],indent=2),flush=True)


def run():
    OUT.mkdir(parents=True,exist_ok=True)
    geom,base,aux=parent_data()
    profiles=[];landscapes={}
    for case in CFG['cases']:
        for n in CFG['sampling_grids']:
            d,land=complete_case(case,n,geom,base)
            profiles.append(d)
            if n==CFG['primary_nodes']:landscapes[case]=land
    profile=pd.concat(profiles,ignore_index=True)
    changes,summary=events(profile)
    # Negative control: a periodic seam cannot be a branch switch.
    assert not (profile.seam_0_180_on_step_from_previous & profile.global_optimizer_branch_switch_from_previous).any()
    # At the primary resolution the visibly noted intervals must be classified.
    for case in CFG['cases']:
        e=summary[(summary.case==case)&(summary.n_nodes==CFG['primary_nodes'])]
        em={r.event:r for r in e.itertuples()}
        assert em['A_after_16'].branch_switch_count>=1,'MISSING_FIRST_OPTIMIZER_SWITCH'
        assert em['B_after_20'].branch_switch_count>=1,'MISSING_SECOND_OPTIMIZER_SWITCH'
        assert em['C_near_22'].branch_switch_count==0,'UNEXPECTED_22_GLOBAL_OPTIMIZER_BRANCH_SWITCH'
        assert em['C_near_22'].seam_count>=1,'MISSING_22_PERIODIC_SEAM'
    profile.to_csv(OUT/'observer_branch_unwrapped_profile.csv',index=False)
    changes.to_csv(OUT/'observer_branch_switch_and_seam_events.csv',index=False)
    summary.to_csv(OUT/'visual_capture_event_classification.csv',index=False)
    profile[['case','n_nodes','xi','competing_local_peak_count','runner_up_tilt_deg',
      'runner_up_circularity','peak_margin','objective_second_derivative_per_deg2',
      'seam_0_180_on_step_from_previous','global_optimizer_branch_switch_from_previous']].to_csv(
       OUT/'observer_seam_and_competing_maxima_ambiguity.csv',index=False)
    for case in CFG['cases']:
        d=profile[(profile.case==case)&(profile.n_nodes==CFG['primary_nodes'])]
        plot_case(case,d,landscapes[case])
    comparison_plot(profile)
    report(profile,changes,summary)
    print('V1855M_FULL_AUTHENTIC_DIAGNOSTIC_PASS',len(profile),len(changes),flush=True)


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--smoke',action='store_true');args=ap.parse_args()
    synthetic_tests()
    if not args.smoke:run()

if __name__=='__main__': main()
