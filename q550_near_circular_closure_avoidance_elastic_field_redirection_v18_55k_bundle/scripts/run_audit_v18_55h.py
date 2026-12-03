#!/usr/bin/env python3
"""Q550 v18.55h: physical-source ordered-frame transport, not a constitutive law.

All 5D vectors are reconstructed from the authenticated model/source genealogy.
No independent 'coupled field' is assumed: u=q/||q|| and v=b/||b|| with
b=-A(u)u, where A is the antisymmetric phase-source bivector matrix.
The word 'regeneration' labels a *question*, not an identified physical process.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import io
import json
import math
from contextlib import ExitStack
from pathlib import Path
import zipfile

import numpy as np
from scipy.signal import hilbert, savgol_filter

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import audit_c as C
import transport_a as TA
from parent_i import ROOT, CFG, load_parent
from trajectory_j import PhysicalData

OUT=ROOT/'results'
CASES=tuple(CFG['cases'])
GRIDS=tuple(CFG['h_sampling_grids'])
PRIMARY=int(CFG['h_primary_nodes'])
EPS=1e-14

PARENT_REFS={
  'v18.55e Fix1':('v18_55e_fix1_authenticated_server_sendback.zip',
     'q550_overlap_defect_slope_curvature_event_convergence_v18_55e_fix1_bundle/', 'v18.55e'),
  'v18.55f':('v18_55f_authenticated_server_sendback.zip',
     'q550_overlap_defect_envelope_phase_coiling_event_phase_alignment_v18_55f_bundle/', 'v18.55f'),
  'v18.55g':('v18_55g_authenticated_server_sendback.zip',
     'q550_local_phase_drift_amplitude_spacing_coupling_v18_55g_bundle/', 'v18.55g'),
}

def sha256_stream(fp):
    digest=hashlib.sha256()
    for piece in iter(lambda: fp.read(2**20), b''): digest.update(piece)
    return digest.hexdigest()

def authenticate_previous_parent(filename,prefix,expected_version):
    path=ROOT/'inputs'/filename
    with zipfile.ZipFile(path) as z:
        manifest=json.loads(z.read(prefix+'OUTPUT_MANIFEST.json'))['files']
        for rel,expected in manifest.items():
            if '..' in Path(rel).parts or Path(rel).is_absolute():raise RuntimeError('UNSAFE_PARENT_PATH')
            with z.open(prefix+rel) as stream:
                if sha256_stream(stream)!=expected:raise RuntimeError('AUTHENTICATED_PARENT_OUTPUT_MISMATCH '+filename+': '+rel)
        report=json.loads(z.read(prefix+'results/report.json'))
        if report.get('version')!=expected_version:raise RuntimeError('PARENT_VERSION_MISMATCH '+filename)
        print('V1855H_AUTHENTIC_PARENT_PASS',expected_version,len(manifest),flush=True)
        return z.read(prefix+'results/report.json')

def authenticate_g_source():
    """Verify all byte-identical inherited g source artifacts incl. its original config."""
    manifest=json.loads((ROOT/'genealogy/v18_55g_SOURCE_MANIFEST_original.json').read_text())['files']
    moved={'README.md','PARENT_PROVENANCE.md','SCIENTIFIC_DECISION_RULES.md','inputs_config.json'}
    for rel,digest in manifest.items():
        if '..' in Path(rel).parts or Path(rel).is_absolute():raise RuntimeError('G_SOURCE_BAD_PATH')
        path=ROOT/('genealogy/v18_55g_inputs_config_original.json' if rel=='inputs_config.json' else ('genealogy/v18_55g_'+rel if rel in moved else rel))
        if not path.is_file():raise RuntimeError('G_SOURCE_MISSING '+rel)
        with path.open('rb') as fp:
            if sha256_stream(fp)!=digest:raise RuntimeError('G_SOURCE_HASH_MISMATCH '+rel)
    print('V1855H_INHERITED_G_SOURCE_SHA_PASS',len(manifest),flush=True)

def authenticate_inputs():
    authenticate_g_source()
    if hashlib.sha256((ROOT/'inputs'/CFG['parent_g_filename']).read_bytes()).hexdigest()!=CFG['parent_g_sha256']:
        raise RuntimeError('G_SENDBACK_BUNDLE_SHA_MISMATCH')
    for _,(name,prefix,ver) in PARENT_REFS.items():
        authenticate_previous_parent(name,prefix,ver)
    C.parent_check()                 # v18.55b authentic
    C.check_z()                      # authenticated source v18.54z Fix1
    from run_b_parent_check import check_a
    check_a()                         # v18.55a authentic
    C.smoke_test()
    C.synthetic()
    print('V1855H_AUTHENTIC_INPUTS_PASS',flush=True)

def load_event_records():
    p=ROOT/'inputs/v18_55e_fix1_authenticated_server_sendback.zip'
    prefix=PARENT_REFS['v18.55e Fix1'][1]
    with zipfile.ZipFile(p) as z:
        events=list(csv.DictReader(io.StringIO(z.read(prefix+'results/overlap_events.csv').decode())))
        profiles=list(csv.DictReader(io.StringIO(z.read(prefix+'results/overlap_profiles.csv').decode())))
    return events,profiles

def unit(x):
    return x/np.linalg.norm(x,axis=-1,keepdims=True)

def projector_derivative_rebuilt(u,v,nu,nv):
    # Normal components alone determine the two-plane's derivative.
    return (np.einsum('ni,nj->nij',nu,u) + np.einsum('ni,nj->nij',u,nu)
          + np.einsum('ni,nj->nij',nv,v) + np.einsum('ni,nj->nij',v,nv))

def evaluate_geometry(x,u,v,bmag):
    """Differentiate a model-selected orthonormal frame in common fixed 5D basis.

      du/dxi = spin*v + n_u,
      dv/dxi = -spin*u + n_v,
      d(bmag*v)/dxi = bmag'*v - bmag*spin*u + bmag*n_v.

    Identities hold in continuous smooth limit, up to O(h^2) finite differences.
    Spin depends on u/v selection; the plane projector derivative does not.
    """
    x=np.asarray(x,float)
    u=np.asarray(u,float);v=np.asarray(v,float);bmag=np.asarray(bmag,float)
    if np.any(np.diff(x)<=0):raise RuntimeError('NONMONOTONE_XI')
    if np.max(abs(np.sum(u*v,axis=1)))>1e-8:raise RuntimeError('FRAME_NOT_ORTHOGONAL')
    du=np.gradient(u,x,axis=0,edge_order=2)
    dv=np.gradient(v,x,axis=0,edge_order=2)
    ampprime=np.gradient(bmag,x,edge_order=2)
    pu=np.sum(du*u,axis=1);pv=np.sum(dv*v,axis=1)
    spin=np.sum(v*du,axis=1)
    nu=du-pu[:,None]*u-spin[:,None]*v
    nv=dv-pv[:,None]*v-np.sum(dv*u,axis=1)[:,None]*u
    nu_rate=np.linalg.norm(nu,axis=1)
    nv_rate=np.linalg.norm(nv,axis=1)
    plane_speed=np.hypot(nu_rate,nv_rate)
    P=(np.einsum('ni,nj->nij',u,u)+np.einsum('ni,nj->nij',v,v))
    dP=np.gradient(P,x,axis=0,edge_order=2)
    P_rebuilt=projector_derivative_rebuilt(u,v,nu,nv)
    proj_rate=np.linalg.norm(dP.reshape(len(x),-1),axis=1)
    expected_proj_rate=np.sqrt(2)*plane_speed
    proj_res=np.linalg.norm((dP-P_rebuilt).reshape(len(x),-1),axis=1)
    # Unit oriented bivector in the canonical sqrt(2) bivector basis.
    wedge=np.array([TA.wedge(a,b) for a,b in zip(u,v)])/np.sqrt(2)
    dW=np.gradient(wedge,x,axis=0,edge_order=2)
    predicted_dW=np.array([(TA.wedge(a,b)+TA.wedge(c,d))/np.sqrt(2)
                           for a,b,c,d in zip(nu,v,u,nv)])
    wedge_res=np.linalg.norm(dW-predicted_dW,axis=1)
    bvec=bmag[:,None]*v
    bvecprime=np.gradient(bvec,x,axis=0,edge_order=2)
    b_rec=ampprime[:,None]*v-bmag[:,None]*spin[:,None]*u+bmag[:,None]*nv
    b_res=np.linalg.norm(bvecprime-b_rec,axis=1)
    b_normprime=np.linalg.norm(bvecprime,axis=1)
    b_orthogonal_energy=np.sqrt(ampprime**2+(bmag*spin)**2+(bmag*nv_rate)**2)
    oriented_wedge_speed=np.linalg.norm(dW,axis=1)
    return dict(xi=x,u=u,v=v,bmag=bmag,du=du,dv=dv,spin=spin,
        nu=nu,nv=nv,q_normal_rate=nu_rate,b_normal_rate=nv_rate,
        q_total_rate=np.linalg.norm(du,axis=1),b_unit_total_rate=np.linalg.norm(dv,axis=1),
        plane_speed=plane_speed,projector_speed=proj_rate,
        expected_projector_speed=expected_proj_rate,
        projector_residual=proj_res,
        bivector_speed=oriented_wedge_speed,bivector_residual=wedge_res,
        amplitude_derivative=ampprime,log_amplitude_derivative=ampprime/np.maximum(bmag,EPS),
        b_amp_component_abs=np.abs(ampprime),
        b_inplane_component_abs=np.abs(bmag*spin),
        b_outplane_component_abs=bmag*nv_rate,
        b_reconstruction_residual=b_res,b_derivative_speed=b_normprime,
        b_component_quadrature=b_orthogonal_energy,
        frame_orthogonality_error=np.abs(np.sum(u*v,axis=1)),
        frame_unit_derivative_defect=np.maximum(np.abs(pu),np.abs(pv)))

def geometry_table(g,case,n):
    fields=('xi','spin','plane_speed','projector_speed','expected_projector_speed',
        'projector_residual','q_normal_rate','b_normal_rate','q_total_rate','b_unit_total_rate',
        'bmag','amplitude_derivative','log_amplitude_derivative','b_amp_component_abs',
        'b_inplane_component_abs','b_outplane_component_abs','b_derivative_speed',
        'b_component_quadrature','b_reconstruction_residual','bivector_speed',
        'bivector_residual','frame_orthogonality_error','frame_unit_derivative_defect')
    return [dict(case=case,n_nodes=n,**{key:float(g[key][i]) for key in fields}) for i in range(len(g['xi']))]

def phase_features(x,y,width,order):
    """Hilbert phases only for *descriptive* oscillatory residuals.
    No model clock/constitutive phase is being inferred.
    """
    x=np.asarray(x,float);y=np.asarray(y,float)
    dx=float(np.median(np.diff(x)))
    n=max(5,int(round(width/dx)))
    if n%2==0:n+=1
    n=min(n,len(y) if len(y)%2 else len(y)-1)
    if n%2==0:n-=1
    sm=savgol_filter(y,n,3 if n>=5 else 2,mode='interp')
    t=x-x.mean()
    residual=sm-np.polyval(np.polyfit(t,sm,order),t)
    analytic=hilbert(residual)
    phase=np.unwrap(np.angle(analytic))
    amp=np.abs(analytic)
    return residual,phase,amp

def phase_compare(g,xgrid,width,order,signal):
    # Both signals are resampled on the same common xi grid and detrended separately.
    y1=np.interp(xgrid,g['xi'],g['plane_speed'] if signal=='plane_speed' else g['spin'])
    y2=np.interp(xgrid,g['xi'],g['log_amplitude_derivative'])
    sig1,ph1,env1=phase_features(xgrid,y1,width,order)
    sig2,ph2,env2=phase_features(xgrid,y2,width,order)
    mask=(xgrid>=xgrid.min()+CFG['h_edge_trim_xi'])&(xgrid<=xgrid.max()-CFG['h_edge_trim_xi'])
    # Only consider a phase interpretable when there is actual oscillatory structure
    # and neither signal lives at a near-constant numerical floor.
    c1=int(np.count_nonzero(sig1[:-1]*sig1[1:]<0)//2)
    c2=int(np.count_nonzero(sig2[:-1]*sig2[1:]<0)//2)
    rms1=float(np.std(sig1[mask]));rms2=float(np.std(sig2[mask]))
    e1=float(np.median(env1[mask]));e2=float(np.median(env2[mask]))
    reliable=(mask & (env1>max(0.2*e1,1e-10)) & (env2>max(0.2*e2,1e-10)))
    eligible=bool(c1>=3 and c2>=3 and rms1>1e-9 and rms2>1e-9 and np.sum(reliable)>=0.7*np.sum(mask))
    delta=ph1[reliable]-ph2[reliable]
    R=float(abs(np.mean(np.exp(1j*delta)))) if eligible else None
    mu=float(np.angle(np.mean(np.exp(1j*delta)))) if eligible else None
    # Phase output without gating is intentionally omitted to prevent misuse.
    return dict(signal_a=signal,signal_b='d_log_b_amplitude_d_xi',smoothing_xi=width,
      detrend_order=order,trim_xi=CFG['h_edge_trim_xi'],zero_crossing_cycles_a=c1,
      zero_crossing_cycles_b=c2,rms_a=rms1,rms_b=rms2,eligible_for_phase_proxy=eligible,
      usable_fraction=float(np.sum(reliable)/max(np.sum(mask),1)),
      mean_circular_relative_phase_rad=mu,circular_concentration=R), (sig1,sig2,ph1,ph2,reliable)

def relative_rms(xref,yref,x,y,trim=0.15):
    mask=(xref>=xref.min()+trim)&(xref<=xref.max()-trim)
    p=np.interp(xref[mask],x,y)
    err=float(np.sqrt(np.mean((p-yref[mask])**2)))
    scale=max(float(np.ptp(yref[mask])),1e-8)
    return err,err/scale

def events_from(records,case,n,kind):
    return sorted((float(r['xi']) for r in records
                   if r['case']==case and int(r['n_nodes'])==n and r['kind']==kind))

def amplitude_at(x,y,t):return float(np.interp(t,x,y))

def geom_event_table(g,events,case,n):
    out=[];x=g['xi']
    for kind in ('overlap_defect_peak','small_rate_minimum'):
        for xi in events_from(events,case,n,kind):
            row=dict(case=case,n_nodes=n,kind=kind,event_xi=xi,
                plane_speed_at_event=amplitude_at(x,g['plane_speed'],xi),
                spin_at_event=amplitude_at(x,g['spin'],xi),
                log_b_amp_rate_at_event=amplitude_at(x,g['log_amplitude_derivative'],xi),
                q_normal_speed_at_event=amplitude_at(x,g['q_normal_rate'],xi),
                b_normal_speed_at_event=amplitude_at(x,g['b_normal_rate'],xi))
            out.append(row)
    return out

def savecsv(name,rows):
    if not rows:raise RuntimeError('EMPTY_RESULTS '+name)
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)

def plot(x,curves,path,title,ylabel,vlines=()):
    fig,ax=plt.subplots(figsize=(10.3,4.9))
    for xx,yy,lab in curves:ax.plot(xx,yy,label=lab,lw=1.5)
    for v in vlines:ax.axvline(v,color='gray',ls=':',alpha=0.22)
    ax.set(xlabel='xi (authenticated common Cartesian 5D embedding)',ylabel=ylabel,title=title)
    ax.grid(alpha=0.18);ax.legend(fontsize=8)
    fig.tight_layout();fig.savefig(OUT/path,dpi=160);plt.close(fig)



def common_plane_projection_basis(g):
    """A fixed 5D-to-2D DISPLAY basis, inferred once from first source frame.

    Principal axes of stacked unit vectors u and v, not physical spatial axes.
    Global PCA/SVD is only a visualization choice, never a physical cone.
    """
    matrix=np.concatenate((g['u'], g['v']),axis=0)
    _,singular,vt=np.linalg.svd(matrix,full_matrices=False)
    axes=vt[:2].T.copy()
    for k in range(2):
        dominant=int(np.argmax(np.abs(axes[:,k])))
        if axes[dominant,k]<0:axes[:,k]*=-1
    if not np.allclose(axes.T@axes,np.eye(2),atol=1e-12):
        raise RuntimeError('SILHOUETTE_DISPLAY_BASIS_NOT_ORTHONORMAL')
    return axes, float(np.sum(singular[:2]**2)/np.sum(singular**2))


def projected_plane_silhouette(case,g,basis,reference_case,reference_retained_fraction):
    """Show a unit-circle sweep of model-selected 5D planes along xi.

    Uses one common fixed global 5D basis from the first case. The surface is
    a visualization of the rotating 2-plane, NOT a geometric reconstruction
    of a physical cone, spatial tube, material surface or independent field.
    """
    from mpl_toolkits.mplot3d import Axes3D  # noqa: F401
    xi=g['xi']; u=g['u'];v=g['v']
    theta=np.linspace(0,2*np.pi,65)
    circle=np.cos(theta)[None,:,None]*u[:,None,:]+np.sin(theta)[None,:,None]*v[:,None,:]
    yz=np.einsum('ntd,dk->ntk',circle,basis)
    if not (np.isfinite(yz).all() and np.max(np.linalg.norm(yz,axis=-1))<=1.00000001):
        raise RuntimeError('INVALID_PROJECTED_PLANE_SILHOUETTE')
    fig=plt.figure(figsize=(11.0,7.8))
    ax=fig.add_subplot(111,projection='3d')
    xmesh=np.broadcast_to(xi[:,None],yz.shape[:2]);
    ax.plot_surface(xmesh,yz[:,:,0],yz[:,:,1],
        rstride=7,cstride=4,alpha=0.48,linewidth=0,antialiased=True,cmap='viridis')
    uc=u@basis;vc=v@basis
    ax.plot(xi,uc[:,0],uc[:,1],lw=1.7,label='u=q-hat projection',color='#ab4d29')
    ax.plot(xi,vc[:,0],vc[:,1],lw=1.7,label='v=b-hat projection',color='#23667c')
    ax.set_xlim(float(xi.min()),float(xi.max()))
    ax.set_ylim(-1.05,1.05);ax.set_zlim(-1.05,1.05)
    ax.set_xlabel('xi (source parameter)',labelpad=8)
    ax.set_ylabel('fixed 5D projection axis 1',labelpad=8)
    ax.set_zlabel('fixed 5D projection axis 2',labelpad=8)
    ax.view_init(elev=25,azim=-66)
    ax.legend(loc='upper left',fontsize=8)
    fig.suptitle(case+' — projected unit-plane silhouette (5D to 2D + xi)',fontsize=11)
    fig.text(.5,.025,'MODEL-FRAME VISUALIZATION ONLY — not a physical cone or material surface; axes fixed from '+reference_case,
        ha='center',fontsize=9,color='#555555')
    fig.subplots_adjust(top=.92,bottom=.06)
    name=f'{case}_projected_model_plane_silhouette.png'
    fig.savefig(OUT/name,dpi=170);plt.close(fig)
    return [dict(case=case,reference_case=reference_case,axis_number=k+1,
        retained_fraction_reference_two_axes=reference_retained_fraction,
        **{f'five_d_coordinate_{j+1}':float(basis[j,k]) for j in range(5)},
        max_projected_radius=float(np.max(np.linalg.norm(yz,axis=-1))),
        visualization_only=True) for k in range(2)]


def all_plots(case,gs,events,profiles):
    p=gs[PRIMARY]
    x=p['xi']; evt=events_from(events,case,PRIMARY,'overlap_defect_peak')
    plot(x,[(x,p['q_normal_rate'],'q-hat normal speed'),(x,p['b_normal_rate'],'b-hat normal speed'),(x,np.abs(p['spin']),'abs(frame internal spin)')],
        f'{case}_ordered_frame_differential_rates.png',case+' — ordered-source frame differential rates (not independent fields)', 'rate per xi',evt)
    plot(x,[(x,p['b_amp_component_abs'],'amplitude derivative magnitude'),(x,p['b_inplane_component_abs'],'in-plane reorientation magnitude'),(x,p['b_outplane_component_abs'],'out-of-plane reorientation magnitude'),(x,p['b_derivative_speed'],'direct d||b-vector||/dxi norm')],
        f'{case}_transverse_response_components.png',case+' — transverse vector derivative split', 'absolute 5D derivative component',evt)
    plot(x,[(x,p['plane_speed'],'plane speed sqrt(||n_u||²+||n_v||²)'),(x,p['projector_speed']/np.sqrt(2),'||P prime||/sqrt(2)'),(x,p['bivector_speed'],'||oriented unit wedge prime||')],
        f'{case}_projector_bivector_identity.png',case+' — common plane-motion identity', 'norm / xi',evt)
    for col,suffix,label in [('plane_speed','plane_speed_grid_refinement','out-of-plane speed'),('spin','internal_spin_grid_refinement','ordered frame in-plane spin')]:
        plot(x,[(gs[n]['xi'],gs[n][col],f'{n} nodes') for n in GRIDS],f'{case}_{suffix}.png',case+' — '+label+' (grid refinement)',label+' / xi',evt)
    ref=[z for z in profiles if z['case']==case and int(z['n_nodes'])==PRIMARY]
    xr=np.asarray([float(z['xi']) for z in ref]);yr=np.asarray([float(z['step_normalized_defect']) for z in ref]);
    # Plot standardized shapes together (separate physical units are not equated).
    def standardized(y):
        yy=y-np.mean(y)
        return yy/max(float(np.std(yy)),1e-9)
    plot(x,[(x,standardized(p['plane_speed']),'standardized plane speed'),
        (x,standardized(p['log_amplitude_derivative']),'standardized d(log ||b||)/dxi'),
        (xr,standardized(yr),'standardized step-normalized overlap defect')],
        f'{case}_event_observables_overlay.png',case+' — distinguish normalized geometric observables', 'centered / standard deviation',evt)
    # Do not display an artificial continuous phase when the oscillation gate fails.
    common=np.linspace(14.471,22.471,801)
    fig,ax=plt.subplots(figsize=(10.3,4.9))
    eligible=0
    for width in CFG['h_phase_windows_xi']:
        info, signals=phase_compare(p,common,width,1,'plane_speed')
        if not info['eligible_for_phase_proxy']:
            continue
        _,_,ph1,ph2,mask=signals
        delta=np.angle(np.exp(1j*(ph1-ph2)))
        ax.plot(common[mask],delta[mask],label=f'window={width} xi; eligible',lw=1.1)
        eligible+=1
    if eligible==0:
        ax.text(0.5,0.53,'Relative phase not identified by the oscillatory gate',
             transform=ax.transAxes,ha='center',va='center',fontweight='bold')
        ax.text(0.5,0.43,'No phase curve is drawn; see relative_phase_window_sensitivity.csv',
             transform=ax.transAxes,ha='center',va='center',fontsize=9)
    else:
        ax.legend(fontsize=8)
    ax.set(xlabel='xi',ylabel='wrapped relative Hilbert phase (rad) IF eligible',
        title=case+' — conditional model-frame vs amplitude-rate phase proxy')
    ax.grid(alpha=0.18)
    fig.tight_layout();fig.savefig(OUT/f'{case}_conditional_relative_phase.png',dpi=160);plt.close(fig)

def synthetic_geometry_tests():
    x=np.linspace(0,8,1001)
    # A smoothly rotating plane with separate within-plane spin and strength response.
    u=np.empty((len(x),5));v=np.empty_like(u);amp=1+0.12*np.sin(2*np.pi*x/1.9)
    e0=np.array([1.,0.,0.,0.,0.]);e1=np.array([0.,1.,0.,0.,0.])
    for i,t in enumerate(x):
        a=.28*t+0.1*np.sin(.7*t);b=.36*t
        R=np.eye(5)
        for j,k,theta in [(0,2,a),(1,3,b),(2,4,.15*t)]:
            S=np.eye(5);S[j,j]=S[k,k]=math.cos(theta);S[k,j]=math.sin(theta);S[j,k]=-math.sin(theta)
            R=S@R
        g=.6*t+.06*np.sin(t)
        u[i]=R@(math.cos(g)*e0+math.sin(g)*e1)
        v[i]=R@(-math.sin(g)*e0+math.cos(g)*e1)
    base=evaluate_geometry(x,u,v,amp)
    sl=slice(10,-10)
    assert np.max(base['projector_residual'][sl])<2e-4, 'SYNTHETIC_PROJECTOR_IDENTITY_FAIL'
    assert np.max(base['bivector_residual'][sl])<2e-4, 'SYNTHETIC_WEDGE_IDENTITY_FAIL'
    assert np.max(base['b_reconstruction_residual'][sl])<2e-4, 'SYNTHETIC_B_VECTOR_SPLIT_FAIL'
    rng=np.random.default_rng(55055)
    rot,_=np.linalg.qr(rng.normal(size=(5,5)))
    other=evaluate_geometry(x,u@rot.T,v@rot.T,amp)
    for key in ['spin','plane_speed','bivector_speed','projector_speed','b_derivative_speed']:
        if np.max(abs(other[key]-base[key]))>1e-9:raise RuntimeError('GLOBAL_SO5_COVARIANCE_FAIL '+key)
    # A local SO(2) redefinition of u,v changes spin but NOT plane evolution.
    gamma=.14*x+.04*np.sin(1.3*x)
    ug=np.cos(gamma)[:,None]*u+np.sin(gamma)[:,None]*v
    vg=-np.sin(gamma)[:,None]*u+np.cos(gamma)[:,None]*v
    gauge=evaluate_geometry(x,ug,vg,amp)
    if np.max(abs(base['plane_speed'][sl]-gauge['plane_speed'][sl]))>2e-4:
        raise RuntimeError('LOCAL_FRAME_REDEFINITION_PLANE_SPEED_FAIL')
    if np.max(abs(gauge['spin'][sl]-base['spin'][sl]-np.gradient(gamma,x)[sl]))>3e-4:
        raise RuntimeError('LOCAL_FRAME_REDEFINITION_SPIN_SHIFT_FAIL')
    # Synthetic nonperiodic signals should not be automatically called phase locked.
    synthetic_g=dict(xi=x,plane_speed=np.ones_like(x),spin=np.zeros_like(x),log_amplitude_derivative=np.ones_like(x))
    info,_=phase_compare(synthetic_g,np.linspace(0,8,801),.2,1,'plane_speed')
    if info['eligible_for_phase_proxy']:raise RuntimeError('NONOSCILLATORY_PHASE_GATING_FAIL')
    print('V1855H_SYNTHETIC_DECOMPOSITION_SO5_GAUGE_AND_PHASE_GATING_PASS',flush=True)

def tojson(obj):
    if isinstance(obj,(np.integer,)):return int(obj)
    if isinstance(obj,(np.floating,float)):
        return float(obj) if np.isfinite(obj) else None
    if isinstance(obj,np.ndarray):return [tojson(v) for v in obj.tolist()]
    if isinstance(obj,list):return [tojson(v) for v in obj]
    if isinstance(obj,dict):return {k:tojson(v) for k,v in obj.items()}
    return obj

def run(smoke=False):
    authenticate_inputs()
    synthetic_geometry_tests()
    with ExitStack() as stack:
        parent=load_parent(stack,light=smoke)
        if smoke:
            print('V1855H_PREFLIGHT_PASS',flush=True);return
        OUT.mkdir(parents=True, exist_ok=True)
        model=PhysicalData(parent,float(CFG['phase_probe_start']),float(CFG['phase_probe_stop']))
        ev,prof=load_event_records()
        records=[];summary=[];convergence=[];phase_rows=[];alignment=[]
        gs={}
        shared_display_basis=None
        reference_fraction=None
        display_reference_case=CASES[0]
        silhouette_rows=[]
        for case in CASES:
            gs[case]={}
            for n in GRIDS:
                pts=C.get_points(parent,model,case,n)
                xi=np.array([p['xi'] for p in pts]);u=np.array([p['u'] for p in pts]);v=np.array([p['v'] for p in pts]);bn=np.array([p['bnorm'] for p in pts]);
                geom=evaluate_geometry(xi,u,v,bn)
                gs[case][n]=geom
                records.extend(geometry_table(geom,case,n))
                alignment.extend(geom_event_table(geom,ev,case,n))
                sl=slice(2,-2)
                summary.append(dict(case=case,n_nodes=n,
                  max_source_transverse_identity_leak=float(max(p['leak'] for p in pts)),
                  max_projector_derivative_identity_defect=float(np.max(geom['projector_residual'][sl])),
                  max_wedge_derivative_identity_defect=float(np.max(geom['bivector_residual'][sl])),
                  max_b_response_recomposition_defect=float(np.max(geom['b_reconstruction_residual'][sl])),
                  median_plane_speed=float(np.median(geom['plane_speed'][sl])),
                  median_abs_internal_spin=float(np.median(np.abs(geom['spin'][sl]))),
                  median_b_normal_rate=float(np.median(geom['b_normal_rate'][sl])),
                  median_log_b_amplitude_rate=float(np.median(geom['log_amplitude_derivative'][sl])),
                  min_b_amplitude=float(np.min(bn)),
                  max_b_amplitude=float(np.max(bn))))
                print('V1855H_RECONSTRUCTED_MODEL_FRAME',case,n,flush=True)
            fine=gs[case][PRIMARY]
            for n in GRIDS:
                for key in ['plane_speed','spin','q_normal_rate','b_normal_rate','log_amplitude_derivative']:
                    absolute,normalized=relative_rms(fine['xi'],fine[key],gs[case][n]['xi'],gs[case][n][key])
                    convergence.append(dict(case=case,n_nodes=n,quantity=key,
                        rms_to_513=absolute,relative_rms_to_513_range=normalized))
                xcommon=np.linspace(14.471,22.471,801)
                for width in CFG['h_phase_windows_xi']:
                    for order in CFG['h_detrend_orders']:
                        for sig in ['plane_speed','spin']:
                            phase,_=phase_compare(gs[case][n],xcommon,width,order,sig)
                            phase_rows.append(dict(case=case,n_nodes=n,**phase))
            all_plots(case,gs[case],ev,prof)
            if shared_display_basis is None:
                shared_display_basis,reference_fraction=common_plane_projection_basis(fine)
            silhouette_rows.extend(projected_plane_silhouette(
                case,fine,shared_display_basis,display_reference_case,reference_fraction))
        savecsv('projected_plane_silhouette_display_basis.csv',silhouette_rows)
        savecsv('model_frame_geometry_nodes.csv',records)
        savecsv('geometric_identity_and_case_summary.csv',summary)
        savecsv('differential_transport_grid_convergence.csv',convergence)
        savecsv('relative_phase_window_sensitivity.csv',phase_rows)
        savecsv('overlap_events_vs_model_frame.csv',alignment)
        limits=[
          'u=q/||q|| and v=b/||b|| are model-derived components of ONE authenticated phase-source bivector; they are not independently evolving material fields.',
          'Rotation of the u/v frame within its plane changes the internal spin; only plane geometry is invariant to local SO(2) redefinitions.',
          'The projector/bivector derivative equalities are algebraic differential identities with finite-difference truncation error, not discovered physical conservation laws.',
          'Amplitude changes in b are observable response-source geometry, not causal regeneration or field production.',
          'Hilbert relative phases are conditional descriptive measurements; flags are false when oscillation or envelope reliability fails.',
          'Co-location of an overlap event with a geometric-rate feature does not imply causation. Previous overlap profiles and the present model-frame vectors are genealogically related.',
          'These are fixed Cartesian 5D comparisons; no constitutive material connection, autonomous dynamic phase, viscosity, dissipation, or entropy-production claim is made.',
        ]
        report=dict(version='v18.55h',classification='DIFFERENTIAL_TRANSPORT_RELATIVE_PHASE_GEOMETRIC_RECONSTITUTION_NUMERICAL_DIAGNOSTIC_ONLY',
         authenticated_parent_g=True,authenticated_previous_e_f=True,authenticated_physical_source=True,
         no_new_trajectory_integration=True,
         geometrical_observables='ordered frame u=qhat, v=normalized b from a=partial_phi g10; P=uuT+vvT; internal spin=v dot du/dxi; plane speed=||Pprime||_F/sqrt(2)',
         algebraic_recomposition='d(bmag*v)/dxi = (d bmag/dxi)*v - bmag*spin*u + bmag*n_v, for orthonormal source-selected frame',
         cases=summary,grid_comparisons=convergence,phase_sensitivity=phase_rows,
         relative_phase_proxy_eligible_count=int(sum(bool(x['eligible_for_phase_proxy']) for x in phase_rows)),
         relative_phase_proxy_total=len(phase_rows),
         silhouette_display_basis_reference=display_reference_case,
         silhouette_display_basis_retained_fraction=reference_fraction,
         silhouette_visualization_only=True,limitations=limits)
        (OUT/'report.json').write_text(json.dumps(tojson(report),indent=2,allow_nan=False)+'\n')
        lines=['# Q550 v18.55h — Differential Transport, Relative Phase & Geometric Regeneration Audit','',
         f'Classification: `{report["classification"]}`','','## Primary model-selected frames','',
         'The model source reconstructs u=qhat and a transverse direction v=b/||b||. These are two components of ONE derived structure, not independent dynamical fields.','',
         'In a common 5D Cartesian embedding, d u/dxi = spin*v + n_u; d v/dxi = -spin*u + n_v. The plane speed ||Pprime||_F/sqrt(2) equals sqrt(||n_u||^2+||n_v||^2) in the smooth limit. The internal spin cancels from Pprime.','',
         '## Grid / identity diagnostics','']
        for r in summary:
            lines.append(f'- {r["case"]} N={r["n_nodes"]}: median plane speed={r["median_plane_speed"]:.7g}, median |spin|={r["median_abs_internal_spin"]:.7g}; projector identity residual={r["max_projector_derivative_identity_defect"]:.4g}, b-response residual={r["max_b_response_recomposition_defect"]:.4g}.')
        lines+=['','## Conditional phase-lag diagnostics',
          f'Eligible oscillatory phase-proxy windows: {report["relative_phase_proxy_eligible_count"]}/{report["relative_phase_proxy_total"]}. All sensitivity configurations are in the CSV; ineligible phases are null, not inferred.','',
          '## Scientific scope']+['- '+s for s in limits]
        (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('\n'.join(lines)+'\n')
        print('V1855H_AUDIT_COMPLETE',len(records),'nodes',len(phase_rows),'phase windows',len(summary),'grid summaries',flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--smoke',action='store_true');args=ap.parse_args();run(args.smoke)
