#!/usr/bin/env python3
"""Q550 v18.55l — geometric admissibility of four model-plane shadows.

Authenticated parent i carries the observer Gram matrices G_theta=E_theta^T P E_theta;
P is an actual rank-2 orthogonal projector in R^5 reconstructed in parent h/i.
The new 4D matrix completion and shape-state kinematics are diagnostics,
not a material strain, force, constitutive tensor, dynamical constraint law,
variational minimum, or independent trajectory integration.
"""
from __future__ import annotations
import argparse, hashlib, io, json, math, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.integrate import trapezoid
from scipy.ndimage import gaussian_filter1d
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results'
CFG=json.loads((ROOT/'inputs_config.json').read_text())
VIEWS=CFG['views'];CASES=CFG['cases'];GRIDS=CFG['sampling_grids']
J=np.array([[0.,1.],[-1.,0.]])
COL={'original__shared':'#2467a1','autonomous__autonomous':'#cf782f'}


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for c in iter(lambda:f.read(1<<20),b''):h.update(c)
    return h.hexdigest()


def check_parent_zip(name,label,required):
    path=ROOT/'inputs'/CFG['parent_'+label+'_filename']
    if sha(path)!=CFG['parent_'+label+'_sha256']:
        raise RuntimeError('PARENT_'+label.upper()+'_ZIP_SHA_MISMATCH')
    with zipfile.ZipFile(path) as z:
        if z.testzip():raise RuntimeError('PARENT_'+label.upper()+'_ZIP_CRC_FAIL')
        root=z.namelist()[0].split('/')[0]+'/'
        m=json.loads(z.read(root+'OUTPUT_MANIFEST.json'))['files']
        for rel,hexd in m.items():
            if '..' in Path(rel).parts or Path(rel).is_absolute():raise RuntimeError('PARENT_UNSAFE_PATH')
            if hashlib.sha256(z.read(root+rel)).hexdigest()!=hexd:
                raise RuntimeError('PARENT_'+label.upper()+'_OUTPUT_SHA_FAIL '+rel)
        dat={}
        for csvname in required:
            key=root+'results/'+csvname
            dat[csvname]=pd.read_csv(io.BytesIO(z.read(key)))
        print(f'V1855L_AUTHENTIC_{label.upper()}_OUTPUT_PASS',len(m),flush=True)
        return dat


def validate_inherited_k_sources():
    m=json.loads((ROOT/'genealogy/v18_55k_SOURCE_MANIFEST_original.json').read_text())['files']
    for rel,d in m.items():
        if rel=='inputs_config.json': path=ROOT/'genealogy/v18_55k_inputs_config_original.json'
        elif rel in ('README.md','PARENT_PROVENANCE.md','SCIENTIFIC_DECISION_RULES.md'):
            path=ROOT/'genealogy'/('v18_55k_'+rel.replace('.md','_original.md'))
        else:path=ROOT/rel
        if not path.is_file() or sha(path)!=d:raise RuntimeError('INHERITED_K_SOURCE_SHA_FAIL '+rel)
    print('V1855L_INHERITED_K_SOURCE_SHA_PASS',len(m),flush=True)


def G_of(row):
    return np.array([[row.g11,row.g12],[row.g12,row.g22]],dtype=float)


def G3(g):
    return np.array([g[0,0],math.sqrt(2)*g[0,1],g[1,1]])


def shape_params(g):
    ev=np.linalg.eigvalsh(g)
    gap=float(ev[1]-ev[0])
    c=math.sqrt(max(0.,ev[0])/max(1e-15,ev[1]))
    return c,gap,float(ev[0]),float(ev[1])


def mixed_matrix(gg):
    t=math.pi/12
    return (gg['tilt_15deg']-(math.cos(t)**2)*gg['tilt_00deg']-
            (math.sin(t)**2)*gg['tilt_90deg'])/(math.cos(t)*math.sin(t))


def predict(g0,g90,M,deg):
    a=math.radians(deg)
    return math.cos(a)**2*g0+math.sin(a)**2*g90+math.cos(a)*math.sin(a)*M


def rank_block(g0,g90,M,alpha):
    K=.5*M+alpha*J
    return np.block([[g0,K],[K.T,g90]])


def rank_violation(ev):
    # Gram compression of a rank-2 projector in R5 into an observer R4:
    # eigenvalues must be [0,0,lambda,1], 0<=lambda<=1.
    # The eigenvalue at 1 follows dimension(2-plane cap 4-plane)>=1.
    return float(np.sum(ev[:2]**2)+(ev[3]-1)**2+
        np.sum(np.maximum(0,-ev)**2)+np.sum(np.maximum(0,ev-1)**2))


def completion(g0,g90,M):
    def loss(t):return rank_violation(np.linalg.eigvalsh(rank_block(g0,g90,M,t)))
    ts=np.linspace(-1,1,33);ls=np.array([loss(float(t)) for t in ts])
    inds=np.argsort(ls)[:4]
    picks=[]
    for k in inds:
        lo=ts[max(0,k-1)];hi=ts[min(32,k+1)]
        res=minimize_scalar(loss,bounds=(lo,hi),method='bounded',options={'xatol':1e-12})
        picks.append((float(res.fun),float(res.x)))
    best_t=min([(float(ls[k]),float(ts[k])) for k in inds]+picks)[1]
    ev=np.linalg.eigvalsh(rank_block(g0,g90,M,best_t))
    return best_t,float(math.sqrt(rank_violation(ev))),ev


def view_optimum(g0,g90,M):
    theta=np.linspace(0,math.pi,721)
    c=np.cos(theta);s=np.sin(theta)
    gg=(c[:,None,None]**2*g0[None,:,:]+s[:,None,None]**2*g90[None,:,:]+(c*s)[:,None,None]*M[None,:,:])
    eig=np.linalg.eigvalsh(gg)
    ratio=np.sqrt(np.maximum(eig[:,0],0)/np.maximum(eig[:,1],1e-15))
    k=int(np.argmax(ratio))
    lo=theta[max(k-1,0)];hi=theta[min(k+1,len(theta)-1)]
    def neg_c(t):
        A=math.cos(t)**2*g0+math.sin(t)**2*g90+math.cos(t)*math.sin(t)*M
        return -shape_params(A)[0]
    if hi>lo:
        res=minimize_scalar(neg_c,bounds=(lo,hi),method='bounded',options={'xatol':1e-12})
        if -res.fun>ratio[k]:theta_best=res.x;ratio_best=-res.fun
        else:theta_best=theta[k];ratio_best=ratio[k]
    else:theta_best=theta[k];ratio_best=ratio[k]
    return float(math.degrees(theta_best)),float(ratio_best)


def synthetic_tests():
    rng=np.random.default_rng(1855)
    Q,_=np.linalg.qr(rng.normal(size=(5,5)))
    F=Q[:,:2];E=Q[:,[0,2]];C=Q[:,[1,3]]
    P=F@F.T
    def gg(t):
        V=math.cos(t)*E+math.sin(t)*C
        return V.T@P@V
    x={v:gg(math.radians(n)) for v,n in [('tilt_00deg',0),('tilt_15deg',15),('tilt_30deg',30),('tilt_90deg',90)]}
    M=mixed_matrix(x)
    assert np.linalg.norm(predict(x['tilt_00deg'],x['tilt_90deg'],M,30)-x['tilt_30deg'])<1e-12
    t,res,ev=completion(x['tilt_00deg'],x['tilt_90deg'],M)
    assert res<1e-6,(t,res,ev)
    assert np.max(np.abs(ev[:2]))<1e-6 and abs(ev[3]-1)<1e-6
    assert shape_params(np.eye(2))[0]==1
    bad=dict(x);bad['tilt_30deg']=bad['tilt_30deg']+.12*np.eye(2)
    assert np.linalg.norm(predict(bad['tilt_00deg'],bad['tilt_90deg'],mixed_matrix(bad),30)-bad['tilt_30deg'])>.1
    # Global SO(2) rotations of the physical frame do not change its projector.
    R=np.array([[math.cos(.39),-math.sin(.39)],[math.sin(.39),math.cos(.39)]])
    assert np.linalg.norm(F@F.T-(F@R)@(F@R).T)<1e-12
    # Forbidden test matrix outside projector spectrum.
    assert shape_params(np.diag([.6,1.2]))[3]>1
    print('V1855L_SYNTHETIC_PROJECTOR_RANK_VIEW_FAMILY_SO2_NEGATIVE_CONTROL_PASS',flush=True)


def reconstruct(i,h,k):
    rows=[];profiles=[];events=[];summary=[]
    hi=h['model_frame_geometry_nodes.csv']
    ii=i['projected_gait_geometry_nodes.csv']
    kk=k['near_circular_turnback_events.csv']
    assert {'case','n_nodes','xi','view','g11','g12','g22','minor_over_major'}.issubset(ii.columns)
    assert {'case','n_nodes','xi','plane_speed','spin','bmag','log_amplitude_derivative'}.issubset(hi.columns)
    assert not ii.duplicated(['case','n_nodes','xi','view']).any()
    for case in CASES:
      for n in GRIDS:
        d=ii[(ii.case==case)&(ii.n_nodes==n)]
        hh=hi[(hi.case==case)&(hi.n_nodes==n)].sort_values('xi')
        assert len(d)==n*4 and len(hh)==n,('PARENT_SAMPLE_COUNT',case,n,len(d),len(hh))
        ordered={v:d[d.view==v].sort_values('xi').reset_index(drop=True) for v in VIEWS}
        x=ordered[VIEWS[0]].xi.to_numpy(float)
        assert len(x)==n and np.all(np.diff(x)>0)
        for v in VIEWS:
            assert np.max(np.abs(ordered[v].xi.to_numpy(float)-x))<1e-9
        assert np.max(np.abs(hh.xi.to_numpy(float)-x))<1e-9
        g0=np.array([G_of(a) for a in ordered['tilt_00deg'].itertuples()])
        arrays=[]
        for j,xj in enumerate(x):
            gg={v:G_of(ordered[v].iloc[j]) for v in VIEWS}
            gm=mixed_matrix(gg)
            pred=predict(gg['tilt_00deg'],gg['tilt_90deg'],gm,30)
            residual=float(np.linalg.norm(pred-gg['tilt_30deg']))
            ang,maximum=view_optimum(gg['tilt_00deg'],gg['tilt_90deg'],gm)
            a,defect,ev=completion(gg['tilt_00deg'],gg['tilt_90deg'],gm)
            c0,gap,lam0,lam1=shape_params(gg['tilt_00deg'])
            arrays.append(dict(case=case,n_nodes=n,xi=float(xj),
                 reference_circularity=c0,ref_eigen_gap=gap,ref_eig_min=lam0,ref_eig_max=lam1,
                 optimal_view_angle_deg=ang,optimal_view_circularity=maximum,
                 optimal_view_improvement=maximum-c0,
                 isotropic_target_frobenius_distance=gap/math.sqrt(2),
                 fixed_four_view_prediction_residual=residual,
                 hidden_cross_skew_completion=a,rank2_psd_contraction_completion_residual=defect,
                 rankblock_eig0=float(ev[0]),rankblock_eig1=float(ev[1]),
                 rankblock_eig2=float(ev[2]),rankblock_eig3=float(ev[3])))
        dfr=pd.DataFrame(arrays)
        # Euclidean arclength and curvature of G_0(xi) in Sym(2), not spatial material strain.
        X=np.stack([G3(g) for g in g0]);step=float(np.median(np.diff(x)))
        smooth=gaussian_filter1d(X,CFG['curvature_smoothing_xi']/step,axis=0,mode='nearest')
        v=np.gradient(smooth,x,axis=0,edge_order=2)
        acc=np.gradient(v,x,axis=0,edge_order=2)
        speed=np.linalg.norm(v,axis=1)
        tangent=np.divide(v,speed[:,None],out=np.zeros_like(v),where=speed[:,None]>1e-8)
        longitudinal=np.sum(acc*tangent,axis=1)
        normal=np.linalg.norm(acc-longitudinal[:,None]*tangent,axis=1)
        curvature=np.divide(normal,speed*speed,out=np.full(n,np.nan),where=speed>1e-6)
        # Deviator D=(G11-G22, 2 G12) is a continuous, director-free anisotropy marker.
        dev=np.stack([g0[:,0,0]-g0[:,1,1],2*g0[:,0,1]],axis=1)
        devprime=np.gradient(dev,x,axis=0,edge_order=2)
        devnorm=np.linalg.norm(dev,axis=1)
        radial=np.divide(np.sum(dev*devprime,axis=1),devnorm,out=np.full(n,np.nan),where=devnorm>1e-5)
        oriented=np.divide(dev[:,0]*devprime[:,1]-dev[:,1]*devprime[:,0],devnorm*devnorm,
                           out=np.full(n,np.nan),where=devnorm>1e-4)
        # Necessary arc-length upper bound from observed model-plane transport speed.
        # ||Delta G||F <= ||Delta P||F <= sqrt(2)*integral plane_speed dxi.
        p_speed=hh.plane_speed.to_numpy(float)
        assert np.isfinite(p_speed).all()
        horizon=float(CFG['xi_horizon'])
        budget=np.full(n,np.nan)
        for j,xi in enumerate(x):
            far=min(x[-1],xi+horizon)
            if far < xi+horizon-1e-9:continue  # right-censored
            ix=x[(x>xi)&(x<far)]
            tpts=np.r_[xi,ix,far]
            budget[j]=math.sqrt(2)*trapezoid(np.interp(tpts,x,p_speed),tpts)
        dfr['reference_gram_arclength_rate_per_xi']=speed
        dfr['reference_gram_path_curvature_per_arclength']=curvature
        dfr['reference_gram_longitudinal_acceleration']=longitudinal
        dfr['reference_gram_normal_acceleration']=normal
        dfr['deviator_norm']=devnorm
        dfr['deviator_radial_rate']=radial
        dfr['deviator_orientation_rate_masked']=oriented
        dfr['model_plane_speed']=p_speed
        dfr['model_spin']=hh.spin.to_numpy(float)
        dfr['model_bmag']=hh.bmag.to_numpy(float)
        dfr['model_log_amplitude_derivative']=hh.log_amplitude_derivative.to_numpy(float)
        dfr['projected_to_plane_differential_speed_ratio']=speed/(math.sqrt(2)*np.maximum(p_speed,1e-14))
        dfr['observed_path_circle_budget_xi025']=budget
        dfr['circle_reachable_under_necessary_budget_only']=np.where(np.isfinite(budget),
             budget>=dfr.isotropic_target_frobenius_distance,np.nan)
        dfr['interior_well_conditioned_for_curvature']=np.r_[np.zeros(4,bool),np.ones(max(0,n-8),bool),np.zeros(4,bool)]
        rows.extend(dfr.to_dict('records'))
        if n==CFG['primary_nodes']:
            e=kk[(kk.case==case)&(kk.n_nodes==n)&(kk.view=='tilt_00deg')&
                 (np.isclose(kk.smoothing_xi,CFG['curvature_smoothing_xi']))]
            for p in e.itertuples():
                j=int(np.argmin(np.abs(x-p.xi)))
                a=dfr.iloc[j]
                events.append(dict(case=case,xi=float(p.xi),reference_circularity=float(a.reference_circularity),
                     optimal_view_circularity=float(a.optimal_view_circularity),optimal_angle_deg=float(a.optimal_view_angle_deg),
                     reference_gram_speed=float(a.reference_gram_arclength_rate_per_xi),
                     reference_gram_curvature=float(a.reference_gram_path_curvature_per_arclength),
                     reference_gram_normal_acceleration=float(a.reference_gram_normal_acceleration),
                     rank_completion_residual=float(a.rank2_psd_contraction_completion_residual),
                     model_plane_speed=float(a.model_plane_speed),
                     model_bmag_rate=float(a.model_log_amplitude_derivative),
                     interpretation='ALLOWED_PROJECTIVE_CONTINUATION_NO_ELASTIC_FORCE_CLAIM'))
            summary.append(dict(case=case,n_primary=n,
                 four_view_prediction_max_residual=float(dfr.fixed_four_view_prediction_residual.max()),
                 rank_completion_max_residual=float(dfr.rank2_psd_contraction_completion_residual.max()),
                 rank_completion_fraction_under_tolerance=float(np.mean(dfr.rank2_psd_contraction_completion_residual<CFG['numerical_rank_completion_tol'])),
                 reference_max_circularity=float(dfr.reference_circularity.max()),
                 best_view_max_circularity=float(dfr.optimal_view_circularity.max()),
                 best_view_min_circular_deficit=float(1-dfr.optimal_view_circularity.max()),
                 exact_circular_view_found=int(np.sum(dfr.optimal_view_circularity>1-1e-8)),
                 max_projected_differential_speed_to_plane_bound_ratio=float(dfr.projected_to_plane_differential_speed_ratio.iloc[4:-4].max()),
                 num_reference_near_circle=int(np.sum(dfr.reference_circularity>=CFG['near_circle_threshold'])),
                 xi_range=[float(x[0]),float(x[-1])]))
        print('V1855L_PROCESSED',case,n,flush=True)
    return pd.DataFrame(rows),pd.DataFrame(events),summary


def chart_all(df,ev):
    figures=[]
    def save(name):
        plt.tight_layout();plt.savefig(OUT/name,dpi=160);plt.close();figures.append(name)
    for case in CASES:
        a=df[(df.case==case)&(df.n_nodes==513)].sort_values('xi')
        x=a.xi.to_numpy(float)
        fig,axs=plt.subplots(2,1,figsize=(10,7),sharex=True)
        axs[0].plot(x,a.reference_circularity,label='Reference projection (0 degrees)')
        axs[0].plot(x,a.optimal_view_circularity,label='Best circle ratio among observer tilt 0 to 180 degrees',alpha=.8)
        axs[0].axhline(.95,color='gray',ls=':',lw=1)
        axs[1].plot(x,a.optimal_view_angle_deg,label='Tilt reaching highest circularity')
        axs[1].set_ylabel('optimal tilt (deg)');axs[0].set_ylabel('minor / major')
        axs[0].legend(fontsize=9);axs[1].set_xlabel('xi');axs[1].legend(fontsize=9)
        fig.suptitle(case+' — a near-circle depends on the viewing plane; no physical sphere')
        save(case+'__observer_family_circle_optimization.png')
        fig,axs=plt.subplots(2,1,figsize=(10,7),sharex=True)
        axs[0].semilogy(x,np.maximum(a.fixed_four_view_prediction_residual,1e-18),label='30-deg prediction residual')
        axs[0].semilogy(x,np.maximum(a.rank2_psd_contraction_completion_residual,1e-18),label='4D rank-2 completion residual')
        axs[0].legend();axs[0].set_ylabel('dimensionless consistency defect')
        axs[1].plot(x,a.hidden_cross_skew_completion,label='Missing antisymmetric cross term (geometric completion)')
        axs[1].set_ylabel('completed cross term');axs[1].set_xlabel('xi');axs[1].legend()
        fig.suptitle(case+' — admissibility from ONE 5D rank-2 plane, no new force')
        save(case+'__four_view_rank2_admissibility.png')
        fig,axs=plt.subplots(3,1,figsize=(10,9),sharex=True)
        axs[0].plot(x,a.reference_circularity);axs[0].set_ylabel('0-degree circularity')
        axs[1].plot(x,a.reference_gram_arclength_rate_per_xi,label='Projected Gram-state speed')
        axs[1].plot(x,a.model_plane_speed,label='Actual 5D plane speed')
        axs[1].legend(fontsize=8);axs[1].set_ylabel('rate per xi')
        axs[2].plot(x,np.where(a.reference_gram_arclength_rate_per_xi>.05,a.reference_gram_path_curvature_per_arclength,np.nan),label='Conditioned curvature (rate > 0.05)')
        axs[2].set_yscale('symlog',linthresh=1);axs[2].legend(fontsize=8)
        axs[2].set_xlabel('xi');axs[2].set_ylabel('curvature (1/Gram arclength)')
        for ax in axs:ax.grid(alpha=.15)
        fig.suptitle(case+' — projected path stretch/bending and intrinsic posture transport')
        save(case+'__curve_speed_curvature_posture.png')
        fig,axs=plt.subplots(3,1,figsize=(10,9),sharex=True)
        axs[0].plot(x,a.reference_circularity,label='circularity');axs[0].legend()
        axs[1].plot(x,a.reference_gram_longitudinal_acceleration,label='Tangential acceleration')
        axs[1].plot(x,a.reference_gram_normal_acceleration,label='Normal acceleration')
        axs[1].legend(fontsize=8);axs[1].set_ylabel('Gram-state acceleration')
        axs[2].plot(x,a.model_log_amplitude_derivative,label='Model log-amplitude rate')
        axs[2].plot(x,a.model_spin,label='Ordered-frame spin')
        axs[2].legend(fontsize=8);axs[2].set_xlabel('xi')
        fig.suptitle(case+' — geometrical curvature/stretched path vs model-frame changes')
        save(case+'__tangential_normal_vs_model_amplitude_spin.png')
        fig,ax=plt.subplots(figsize=(7.4,6.7))
        # Reconstruct deviator direction by integrating orientation rate only? No: print ordered line in 
        # derivative-free scalar phase portrait: gap vs rate, avoids ill-defined director.
        ax.plot(a.deviator_norm,a.deviator_radial_rate,alpha=.7)
        sc=ax.scatter(a.deviator_norm,a.deviator_radial_rate,c=x,s=8,cmap='viridis')
        plt.colorbar(sc,ax=ax,label='xi')
        ax.axhline(0,color='grey',lw=.8);ax.set(xlabel='spectral gap of projected Gram',ylabel='derivative of gap per xi',
            title=case+' — near-isotropic approach/departure, not elastic repulsion')
        save(case+'__anisotropy_gap_phase_portrait.png')
        fig,axs=plt.subplots(2,1,figsize=(10,7),sharex=True)
        axs[0].plot(x,a.isotropic_target_frobenius_distance,label='Minimum Gram distance to isotropic G')
        axs[0].plot(x,a.observed_path_circle_budget_xi025,label='Upper budget from actual 5D plane-speed, next 0.25 xi')
        axs[0].legend(fontsize=8);axs[0].set_ylabel('Frobenius distance bound')
        axs[1].plot(x,a.projected_to_plane_differential_speed_ratio,label='||Gprime||F / (sqrt(2) plane_speed)')
        axs[1].axhline(1,color='gray',ls='--');axs[1].set_ylabel('necessary rate ratio')
        axs[1].set_xlabel('xi');axs[1].legend(fontsize=8)
        fig.suptitle(case+' — necessary reachability bounds ONLY, not sufficient feasibility')
        save(case+'__necessary_circle_reachability_and_rate_bound.png')
    fig,axs=plt.subplots(2,1,figsize=(10,7),sharex=True)
    for case in CASES:
        a=df[(df.case==case)&(df.n_nodes==513)].sort_values('xi')
        axs[0].plot(a.xi,a.optimal_view_circularity,label=case,color=COL[case])
        axs[1].plot(a.xi,a.hidden_cross_skew_completion,label=case,color=COL[case])
    axs[0].set_ylabel('best-view circle ratio');axs[1].set_ylabel('completed cross skew')
    axs[1].set_xlabel('xi');axs[0].legend();axs[1].legend()
    fig.suptitle('Original vs autonomous model-frame case (same inherited genealogy)')
    save('original_autonomous_view_family_compatibility_comparison.png')
    return figures


def write_report(df,events,summaries,figures):
    df.to_csv(OUT/'admissible_5d_plane_four_view_completion.csv',index=False,float_format='%.14g')
    df[['case','n_nodes','xi','reference_circularity','optimal_view_angle_deg','optimal_view_circularity',
        'fixed_four_view_prediction_residual','rank2_psd_contraction_completion_residual']].to_csv(
        OUT/'observer_family_circularity_and_algebraic_residuals.csv',index=False,float_format='%.14g')
    df[['case','n_nodes','xi','reference_gram_arclength_rate_per_xi',
        'reference_gram_path_curvature_per_arclength','reference_gram_longitudinal_acceleration',
        'reference_gram_normal_acceleration','model_plane_speed','model_bmag',
        'model_log_amplitude_derivative','model_spin']].to_csv(
        OUT/'projected_curve_stretch_bending_model_posture_rates.csv',index=False,float_format='%.14g')
    events.to_csv(OUT/'near_circle_event_curvature_stretch_posture_compatibility.csv',index=False,float_format='%.14g')
    report={
        'version':'v18.55l',
        'title':'Curvature–Stretch–Posture Compatibility & Admissible Continuation Audit',
        'classification':'GEOMETRIC_RANK2_PROJECTOR_AND_PROJECTED_CURVE_COMPATIBILITY_DIAGNOSTIC_ONLY',
        'sources':{'parent_k':'authenticated local k diagnostic from genuine i/h model source',
                   'parent_i':'genuine server-generated model-plane Gram matrices',
                   'parent_h':'genuine server-generated model-plane differential rates',
                   'reintegrated_physics':False},
        'case_summaries':summaries,'figure_count':len(figures),'figure_files':figures,
        'event_count':len(events),'node_rows':len(df),
        'geometry':{
          'view_family':'G(theta)=cos(theta)^2 G0 + sin(theta)^2 G90 + sin(theta)cos(theta) M; M inferred from 15-deg and tested at 30-deg',
          'completion':'4x4 B=[[G0,M/2+aJ],[M/2-aJ,G90]] must be a positive semidefinite contraction of rank<=2, with one eigenvalue 1 in 5D',
          'view_optimized_circularity':'max over viewing tilt theta in [0,180] only; not model physical circularity',
          'projected_stretch':'ds_G/dxi=||dG/dxi||_F in 3D Sym(2) state space; NOT material strain',
          'projected_curvature':'kappa_G=||normal component of d2G/dxi2|| / ||dG/dxi||^2, after Gaussian smoothing; NOT curvature of a spatial elastic filament',
          'model_amplitude':'bmag, log amplitude rate from h are model phase-source rates, NOT elastic strain',
          'projected_vs_intrinsic_rate_bound':'||Gprime||F<=||Pprime||F=sqrt(2)*model plane_speed in the differentiable limit',
          'near_circle_reachability':'distance from G to nearest isotropic symmetric 2x2 matrix versus integrated actual path-speed budget; necessary not sufficient'
        },
        'decisions':{
          'four_view_geometric_constraints':'TESTED',
          'rank2_matrix_completion':'NUMERICALLY_TESTED',
          'apparent_circle_avoidance_or_force':'NOT IDENTIFIED',
          'physical_elastic_tension_redirection':'NOT TESTABLE FROM SUPPLIED GRAM DATA',
          'mobile_variational_minimum':'NOT IDENTIFIED',
          'material_stretch_curvature_relation':'NOT MEASURED',
          'admissible_geometric_family':'CONSTRAINED CONTINUUM; not proof of a finite number of branches'
        },
        'limitations':[
          'Four-view interpolation identity is algebraic consequence of pre-selected observer geometry, not independent physical corroboration.',
          'Rank2 PSD completion is a necessary geometric condition; it does not establish dynamical accessibility or full physical admissibility.',
          'Observer optimization varies a mathematical display plane, not the physical trajectory.',
          'Curvature is calculated in the 3D space of 2x2 Gram matrices, not the spatial curvature of a material field.',
          'The model-derived amplitude of b cannot be interpreted as a longitudinal elastic strain without constitutive and spatial constraints.',
          'Near-circle spectral degeneracy prevents a stable director-based pitch rate.',
          '129/257/513 are nested samples of one inherited path; they are not independent replications.',
          'Curvature is ill-conditioned when projected Gram-state arclength speed approaches zero; display masks rates <=0.05.',
          'No stress tensor, minimization functional, or fixed/mobile minimum established.'
        ]}
    (OUT/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    md=['# Q550 v18.55l — Geometric admissible continuations',
        '',f'**Classification:** `{report["classification"]}`','',
        'The reconstructed 5D rank-2 plane is projected into four coupled observer views. The views are *not* independent options.',
        '', '## Genuine-data numerical summaries','']
    for p in summaries:
        md.extend([f'### {p["case"]}',
          f'- Max 30-degree prediction residual: `{p["four_view_prediction_max_residual"]:.5g}`.',
          f'- Max rank-2 completion defect: `{p["rank_completion_max_residual"]:.5g}`.',
          f'- Reference-view max circularity: `{p["reference_max_circularity"]:.8f}`.',
          f'- Optimized [0°,180°] max circularity: `{p["best_view_max_circularity"]:.8f}`.',
          f'- Exact circle at sampled xi in optimized observer family: `{p["exact_circular_view_found"]}` samples.',
          f'- Maximum ||Gprime||/(sqrt(2)plane speed) interior: `{p["max_projected_differential_speed_to_plane_bound_ratio"]:.7f}`.',''])
    md.extend(['## How to interpret the geometric constraints','',
         'The 4D rank-2 PSD-completion test eliminates matrix patterns that cannot be shadows of one rank-2 model plane in R5, at the precision of the source data.',
         'The viewing-plane optimization tests apparent near-circularity only. A small projected spectral gap does not imply an elastic repulsion or a material spherical boundary.',
         'The local arclength rate and curvature are properties of a trajectory in the space of symmetric 2x2 Gram matrices; the 5D plane speed and b-amplitude are separately inherited model-derived observables.',
         'These geometric conditions cannot select a physical continuation without the dynamical vector field, material constraints, and an energy/variational principle.',
         '','## Interpretation boundary','','No material surface tension, elastic-field stress, fixed/minimum-moving geometry, or physical force is identified by this audit.'])
    (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('\n'.join(md)+'\n')


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--smoke',action='store_true');args=ap.parse_args()
    synthetic_tests();validate_inherited_k_sources()
    if args.smoke:
        for label in ['k','i','h']:
            path=ROOT/'inputs'/CFG['parent_'+label+'_filename']
            if not path.is_file() or sha(path)!=CFG['parent_'+label+'_sha256']:
                raise RuntimeError('PARENT_ZIP_PREFLIGHT_FAIL '+label)
        print('V1855L_PREFLIGHT_PASS',flush=True);return
    k=check_parent_zip('k','k',['near_circular_turnback_events.csv'])
    i=check_parent_zip('i','i',['projected_gait_geometry_nodes.csv'])
    h=check_parent_zip('h','h',['model_frame_geometry_nodes.csv'])
    OUT.mkdir(exist_ok=True,parents=True)
    df,events,summaries=reconstruct(i,h,k)
    assert len(df)==2*sum(GRIDS)
    assert np.isfinite(df.fixed_four_view_prediction_residual).all()
    assert float(df.fixed_four_view_prediction_residual.max())<1e-8
    assert float(df.rank2_psd_contraction_completion_residual.max())<CFG['numerical_rank_completion_tol']
    figs=chart_all(df,events)
    write_report(df,events,summaries,figs)
    print('V1855L_COMPLETE',len(df),'ROWS',len(events),'EVENTS',len(figs),'FIGURES',flush=True)

if __name__=='__main__':main()
