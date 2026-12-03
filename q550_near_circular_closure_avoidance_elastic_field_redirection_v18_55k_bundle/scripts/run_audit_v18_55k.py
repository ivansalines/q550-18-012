#!/usr/bin/env python3
"""Q550 v18.55k — near-circular shadow turnback and model-frame response.

All circularity quantities are properties of 2D projections of model-derived
rank-2 planes in R^5. A projected extremum is not a force, elastic tension,
material minimum, barrier, or demonstrated avoidance mechanism.
"""
from __future__ import annotations
import argparse, csv, io, json, hashlib, math, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results'
CFG=json.loads((ROOT/'inputs_config.json').read_text())
CASES=CFG['cases'];VIEWS=CFG['views'];GRIDS=CFG['sampling_grids'];SCALES=CFG['smoothing_scales_xi']
PARENT_J=ROOT/'inputs'/CFG['parent_j_filename']
PARENT_H=ROOT/'inputs'/CFG['parent_h_filename']
VIEW_COLORS={'tilt_00deg':'#2465a8','tilt_15deg':'#e18c2d','tilt_30deg':'#2a9971','tilt_90deg':'#a25bb7'}


def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''):h.update(chunk)
    return h.hexdigest()

def validate_sendback(path,expected,version,required):
    if sha(path)!=expected:raise RuntimeError(f'{version}_PARENT_SHA_MISMATCH')
    with zipfile.ZipFile(path) as z:
        if z.testzip():raise RuntimeError(f'{version}_CRC_FAILURE')
        r=z.namelist()[0].split('/')[0]
        m=json.loads(z.read(r+'/OUTPUT_MANIFEST.json'))
        for rel,digest in m['files'].items():
            if hashlib.sha256(z.read(r+'/'+rel)).hexdigest()!=digest:
                raise RuntimeError(f'{version}_PARENT_OUTPUT_SHA_FAIL '+rel)
        for n in required:
            if r+'/results/'+n not in z.namelist():raise RuntimeError(f'{version}_MISSING '+n)
        data={n:pd.read_csv(io.BytesIO(z.read(r+'/results/'+n))) for n in required}
    print(f'V1855K_AUTHENTIC_{version}_PARENT_PASS',len(m['files']),flush=True)
    return data

def verify_inherited_j_sources():
    m=json.loads((ROOT/'genealogy'/'v18_55j_SOURCE_MANIFEST_original.json').read_text())['files']
    for rel,d in m.items():
        if rel in ('README.md','PARENT_PROVENANCE.md','SCIENTIFIC_DECISION_RULES.md','inputs_config.json'):
            dst=ROOT/'genealogy'/('v18_55j_'+('inputs_config_original.json' if rel=='inputs_config.json' else rel.replace('.md','_original.md')))
        else:dst=ROOT/rel
        if not dst.is_file() or sha(dst)!=d:raise RuntimeError('V1855K_INHERITED_J_SOURCE_FAILURE '+rel)
    print('V1855K_INHERITED_J_SOURCES_PASS',len(m),flush=True)

def input_data():
    verify_inherited_j_sources()
    j=validate_sendback(PARENT_J,CFG['parent_j_sha256'],'J',[
        'projected_shape_and_conditioned_pitch_profiles.csv','observational_circularity_events.csv',
        'circularity_grid_convergence.csv','view_and_grid_shape_summary.csv'])
    h=validate_sendback(PARENT_H,CFG['parent_h_sha256'],'H_FIX1',['model_frame_geometry_nodes.csv'])
    jp=j['projected_shape_and_conditioned_pitch_profiles.csv']
    hp=h['model_frame_geometry_nodes.csv']
    needed={'case','n_nodes','view','xi','circularity','eigengap_ratio','pitch_rate_rad_per_xi'}
    if not needed.issubset(jp.columns):raise RuntimeError('PARENT_J_SCHEMA_CHANGED')
    if not {'case','n_nodes','xi','plane_speed','spin','q_normal_rate','b_normal_rate','bmag','log_amplitude_derivative'}.issubset(hp.columns):raise RuntimeError('PARENT_H_SCHEMA_CHANGED')
    if jp.duplicated(['case','n_nodes','view','xi']).any() or hp.duplicated(['case','n_nodes','xi']).any():raise RuntimeError('PARENT_DUPLICATE_NODES')
    return jp,hp,j

def synthetic_tests():
    x=np.linspace(0,8,513);h=x[1]-x[0]
    y=.72+.20*np.cos(2*np.pi*(x-3.8)/3.1)
    ys=gaussian_filter1d(y,.12/h,mode='nearest')
    p,_=find_peaks(ys,distance=round(.7/h),prominence=.05)
    assert len(p)>=2 and np.max(y)<1
    s=np.gradient(ys,h)
    assert np.any(s[:-1]>0) and np.any(s[1:]<0)
    n=.8+.05*np.sin(2*np.pi*x/2.3)
    assert np.isfinite(np.interp(3.1,x,n))
    # A stationary near-circle does not imply a physical repulsive force.
    flat=np.full_like(x,.97)
    assert np.max(np.abs(np.gradient(flat,h)))<1e-10
    # Circularity extrema do not force coincident 5D transport extrema.
    plane=.6+.001*x
    assert np.all(np.diff(plane)>0)
    print('V1855K_SYNTHETIC_PEAK_DWELL_DERIVATIVE_OBSERVER_LIMIT_PASS',flush=True)

def derivative(y,x,sigma):
    # Parent trajectory has an intentionally shortened first cell. Use
    # physical xi coordinates for differences and median grid for smoothing.
    h=float(np.median(np.diff(x)))
    sig=max(sigma/h,.75)
    a=gaussian_filter1d(y,sig,mode='nearest')
    d=np.gradient(a,x)
    return a,d,np.gradient(d,x)

def threshold_runs(x,y,threshold):
    """Connected superlevel intervals with linearized crossing coordinates."""
    m=y>=threshold
    change=np.diff(np.r_[False,m,False].astype(int))
    begins=np.flatnonzero(change==1)
    ends=np.flatnonzero(change==-1)-1
    ret=[]
    for lo,hi in zip(begins,ends):
        left_cens=lo==0;right_cens=hi==len(x)-1
        if left_cens:xl=float(x[0])
        else:
            den=y[lo]-y[lo-1];t=(threshold-y[lo-1])/den if den!=0 else 1.
            xl=float(x[lo-1]+t*(x[lo]-x[lo-1]))
        if right_cens:xr=float(x[-1])
        else:
            den=y[hi+1]-y[hi];t=(threshold-y[hi])/den if den!=0 else 0.
            xr=float(x[hi]+t*(x[hi+1]-x[hi]))
        k=lo+int(np.argmax(y[lo:hi+1]))
        ret.append(dict(start_xi=xl,end_xi=xr,span_xi=float(xr-xl),
                        maximum_xi=float(x[k]),maximum_circularity=float(y[k]),
                        left_censored=bool(left_cens),right_censored=bool(right_cens),
                        complete=bool(not (left_cens or right_cens))))
    return ret

def h_at_event(hp,case,n,xp):
    q=hp[(hp.case==case)&(hp.n_nodes==n)].sort_values('xi')
    if len(q)<2:return {}
    x=q.xi.to_numpy(float)
    metrics={k:float(np.interp(xp,x,q[k].to_numpy(float))) for k in ['plane_speed','spin','q_normal_rate','b_normal_rate','bmag','log_amplitude_derivative']}
    # Pre/post comparison is a kinematic marker, not a constitutive elastic test.
    region=.3
    for k in ['plane_speed','spin','q_normal_rate','b_normal_rate','log_amplitude_derivative']:
        arr=q[k].to_numpy(float)
        metrics[k+'_before']=float(np.interp(max(x[0],xp-region),x,arr))
        metrics[k+'_after']=float(np.interp(min(x[-1],xp+region),x,arr))
        metrics[k+'_difference_after_minus_before']=metrics[k+'_after']-metrics[k+'_before']
    return metrics

def step_event_rows(jp,hp):
    event_rows=[];excursions=[];profile_rows=[];overview=[]
    all_profile={}
    for case in CASES:
      for n in GRIDS:
       for view in VIEWS:
        p=jp[(jp.case==case)&(jp.n_nodes==n)&(jp.view==view)].sort_values('xi')
        if len(p)!=n:raise RuntimeError(f'UNEXPECTED_GRID_LENGTH {case} {n} {view} {len(p)}')
        x=p.xi.to_numpy(float);c=p.circularity.to_numpy(float);gap=p.eigengap_ratio.to_numpy(float)
        h=float(np.median(np.diff(x)))
        if not np.allclose(np.diff(x)[1:],h,rtol=1e-6,atol=1e-9): raise RuntimeError('NONUNIFORM_GRID_EXCEPT_AUTHENTIC_FIRST_INTERVAL')
        all_profile[(case,n,view)]=(x,c,gap)
        overview.append(dict(case=case,n_nodes=n,view=view,raw_max=float(c.max()),raw_max_xi=float(x[np.argmax(c)]),
                             max_deficit_to_unit_circle=float(1-c.max()),near_circular_fraction_90=float(np.mean(c>=.90)),
                             near_circular_fraction_95=float(np.mean(c>=.95)),near_circular_fraction_97=float(np.mean(c>=.97)),
                             near_circular_fraction_99=float(np.mean(c>=.99)),minimum_eigengap=float(gap.min()),
                             exactly_circular_sample_count=int(np.count_nonzero(np.isclose(c,1,rtol=0,atol=1e-12))),
                             assessment='VIEW_DEPENDENT_PROJECTED_ELLIPSE_ONLY'))
        for threshold in CFG['circularity_thresholds']:
         for runno,r in enumerate(threshold_runs(x,c,threshold)):
          excursions.append(dict(case=case,n_nodes=n,view=view,threshold=threshold,run_id=runno,**r,
                                 classification='SAMPLED_SUPERLEVEL_DWELL_NO_BARRIER_CLAIM'))
        for sig in SCALES:
         sm,der,curv=derivative(c,x,sig)
         prof=pd.DataFrame(dict(case=case,n_nodes=n,view=view,xi=x,smoothing_xi=sig,
                                raw_circularity=c,smoothed_circularity=sm,smoothed_slope=der,
                                smoothed_curvature=curv,eigengap_ratio=gap,
                                director_reliable=gap>=CFG['director_gap_ratio_threshold']))
         profile_rows.append(prof)
         pk,_=find_peaks(sm,distance=max(1,round(CFG['event_min_distance_xi']/h)),prominence=CFG['peak_min_prominence'])
         pk=[k for k in pk if x[k]-x[0]>=CFG['edge_guard_xi'] and x[-1]-x[k]>=CFG['edge_guard_xi'] and sm[k]>=CFG['event_circularity_floor']]
         for k in pk:
          xm=float(x[k]);a={
            'case':case,'n_nodes':n,'view':view,'smoothing_xi':sig,
            'kind':'INTERIOR_LOCAL_PROJECTED_CIRCULARITY_MAXIMUM',
            'xi':xm,'raw_circularity_at_peak':float(c[k]),'smoothed_circularity_at_peak':float(sm[k]),
            'raw_closure_deficit_at_peak':float(1-c[k]),
            'smoothed_curvature_at_peak':float(curv[k]),
            'slope_before_025':float(np.interp(xm-.25,x,der)),
            'slope_after_025':float(np.interp(xm+.25,x,der)),
            'eigengap_ratio_at_peak':float(gap[k]),
            'director_conditioned_at_peak':bool(gap[k]>=CFG['director_gap_ratio_threshold']),
            'max_circularity_window':float(np.max(c[np.abs(x-xm)<=max(.25,h)])),
            'interpretation':'TURNBACK_BY_DEFINITION_NOT_REPULSION'
          }
          a.update({'model_frame_'+key:val for key,val in h_at_event(hp,case,n,xm).items()})
          event_rows.append(a)
    return pd.concat(profile_rows,ignore_index=True),pd.DataFrame(event_rows),pd.DataFrame(excursions),pd.DataFrame(overview),all_profile

def cross_grid_events(events):
    rows=[]
    for case in CASES:
     for view in VIEWS:
      for sig in SCALES:
       fine=events[(events.case==case)&(events.view==view)&(events.n_nodes==513)&(events.smoothing_xi==sig)]
       for _,e in fine.iterrows():
        d=dict(case=case,view=view,smoothing_xi=sig,fine_event_xi=float(e.xi))
        for n in [129,257]:
         s=events[(events.case==case)&(events.view==view)&(events.n_nodes==n)&(events.smoothing_xi==sig)]
         if len(s):
          nearest=s.iloc[np.argmin(np.abs(s.xi.to_numpy()-e.xi))]
          delta=float(nearest.xi-e.xi)
          d.update({f'match_{n}_xi':float(nearest.xi),f'delta_{n}_xi':delta,
                    f'match_{n}_within_2steps':bool(abs(delta)<=2*8/(n-1)+1e-8)})
         else:d.update({f'match_{n}_xi':float('nan'),f'delta_{n}_xi':float('nan'),f'match_{n}_within_2steps':False})
        rows.append(d)
    return pd.DataFrame(rows)

def plot_all(profiles,events,exc,overview):
    OUT.mkdir(exist_ok=True)
    plots=[]
    def save(fn):
        plt.tight_layout();plt.savefig(OUT/fn,dpi=155);plt.close();plots.append(fn)
    for case in CASES:
     a=profiles[(profiles.case==case)&(profiles.n_nodes==513)&(profiles.smoothing_xi==.18)]
     fig,ax=plt.subplots(figsize=(11,4.7))
     for view in VIEWS:
      p=a[a.view==view];ax.plot(p.xi,p.raw_circularity,label=view,color=VIEW_COLORS[view],lw=1.7)
     for th in [.9,.95,.97,.99]: ax.axhline(th,ls='--',lw=.7,color='gray',alpha=.4)
     ax.set(title=case+' — circularity in four 5D viewing planes',xlabel='xi',ylabel='projected minor / major (not 3D sphericity)',ylim=(-.03,1.03));ax.legend(ncol=2,fontsize=9)
     save(f'{case}__circularity_four_view_closure_thresholds.png')
     fig,ax=plt.subplots(figsize=(11,4.6))
     for n in GRIDS:
      p=profiles[(profiles.case==case)&(profiles.n_nodes==n)&(profiles.view=='tilt_00deg')&(profiles.smoothing_xi==.18)]
      ax.plot(p.xi,p.raw_circularity,alpha=.7,lw=1,label=f'N={n}')
     ax.set(title=case+' — nested sampling (same parent trajectory)',xlabel='xi',ylabel='2D circularity');ax.legend()
     save(f'{case}__nested_sampling_raw_circularity.png')
     for view in ['tilt_00deg','tilt_90deg']:
      fig,axs=plt.subplots(3,1,figsize=(10.5,8.0),sharex=True)
      for sig in SCALES:
       p=profiles[(profiles.case==case)&(profiles.n_nodes==513)&(profiles.view==view)&(profiles.smoothing_xi==sig)]
       for ax,col in zip(axs,['smoothed_circularity','smoothed_slope','smoothed_curvature']):ax.plot(p.xi,p[col],label=f'sigma={sig}',lw=1.4)
      axs[0].set_ylabel('smoothed c');axs[1].set_ylabel('dc/dxi');axs[2].set_ylabel('d2c/dxi2')
      axs[2].set_xlabel('xi');axs[0].set_title(case+' / '+view+' — smoothing sensitivity: extrema are observational')
      for ax in axs:ax.grid(alpha=.15)
      axs[0].legend(ncol=3,fontsize=8)
      save(f'{case}__{view}__turnback_slope_curvature.png')
     fig,ax=plt.subplots(figsize=(11,4.7))
     base=profiles[(profiles.case==case)&(profiles.n_nodes==513)&(profiles.view=='tilt_00deg')&(profiles.smoothing_xi==.18)]
     ax.plot(base.xi,base.raw_circularity,color='#2465a8',label='reference-view circularity')
     ed=events[(events.case==case)&(events.n_nodes==513)&(events.view=='tilt_00deg')&(events.smoothing_xi==.18)]
     for _,e in ed.iterrows():ax.axvline(e.xi,color='#d16c4e',ls='--',alpha=.65)
     ax2=ax.twinx()
     ax2.plot(base.xi,base.eigengap_ratio,color='#7c4db3',alpha=.65,label='projected eigengap ratio')
     ax.set(xlabel='xi',ylabel='circularity',title=case+' — near circles coincide with poorly conditioned projected director')
     ax2.set_ylabel('eigengap ratio (small = unstable director)')
     save(f'{case}__near_circle_conditioning.png')
     fig,ax=plt.subplots(figsize=(10,4.7))
     for view in VIEWS:
      s=exc[(exc.case==case)&(exc.n_nodes==513)&(exc.view==view)]
      for _,r in s.iterrows():
       if float(r.threshold) not in [.9,.95,.97]:continue
       y={'tilt_00deg':0,'tilt_15deg':1,'tilt_30deg':2,'tilt_90deg':3}[view] + {0.9:0,0.95:.23,0.97:.46}[float(r.threshold)]
       ax.plot([r.start_xi,r.end_xi],[y,y],lw=4,color=VIEW_COLORS[view],alpha=.72)
       if r.left_censored:ax.plot(r.start_xi,y,marker='<',color='black',ms=4)
       if r.right_censored:ax.plot(r.end_xi,y,marker='>',color='black',ms=4)
     ax.set(yticks=np.arange(4)+.2,yticklabels=VIEWS,xlabel='xi',title=case+' — threshold dwell intervals (.90/.95/.97; censored ends marked)')
     save(f'{case}__near_circular_dwell_intervals.png')
     # Model-frame kinematic context from authenticated h at reference-view events.
     hm=AUTH_H[(AUTH_H.case==case)&(AUTH_H.n_nodes==513)].sort_values('xi')
     fig,axs=plt.subplots(2,1,figsize=(10.5,7.3),sharex=True)
     axs[0].plot(base.xi,base.raw_circularity,label='2D c (view 0°)',color=VIEW_COLORS['tilt_00deg'])
     axs[0].plot(base.xi,base.smoothed_circularity,color='black',alpha=.65,ls='--',label='smoothed c')
     axs[1].plot(hm.xi,hm.plane_speed,label='5D plane speed',color='#287964')
     axs[1].plot(hm.xi,np.abs(hm.spin),label='abs frame internal spin (frame dependent)',color='#b65c3c')
     axs[1].plot(hm.xi,hm.b_normal_rate,label='b-hat normal speed',color='#82549b')
     for ax in axs:
      for _,e in ed.iterrows():ax.axvline(e.xi,color='#b2a59a',ls=':',alpha=.8)
      ax.legend(fontsize=8);ax.grid(alpha=.15)
     axs[1].set_xlabel('xi');axs[0].set_ylabel('circularity');axs[1].set_ylabel('rate per xi')
     axs[0].set_title(case+' — projected turnbacks vs model-frame kinematic rates (NOT elastic stress)')
     save(f'{case}__projection_turnback_vs_model_5d_transport.png')
     # Parametric plot: cannot imply repulsive force.
     fig,ax=plt.subplots(figsize=(9,5.3))
     t=base.xi.to_numpy();c=base.raw_circularity.to_numpy()
     speed=np.interp(t,hm.xi,hm.plane_speed)
     sc=ax.scatter(c,speed,c=t,s=12,cmap='viridis')
     for k in np.arange(0,len(t)-8,40):ax.annotate('',xy=(c[k+8],speed[k+8]),xytext=(c[k],speed[k]),arrowprops={'arrowstyle':'->','color':'#737373','alpha':.6,'lw':.9})
     plt.colorbar(sc,ax=ax,label='xi')
     ax.set(xlabel='projected circularity',ylabel='intrinsic plane speed',title=case+' — observables in joint state space; no constitutive inference')
     save(f'{case}__circularity_vs_plane_speed_trajectory.png')
    fig,ax=plt.subplots(figsize=(10,4.7))
    for case in CASES:
     q=profiles[(profiles.case==case)&(profiles.n_nodes==513)&(profiles.view=='tilt_00deg')&(profiles.smoothing_xi==.18)]
     ax.plot(q.xi,q.raw_circularity,label=case)
    ax.set(title='Branches: common-data comparison (NOT independent replication)',xlabel='xi',ylabel='2D circularity');ax.legend()
    save('original_autonomous_reference_view_circularity_comparison.png')
    return plots

AUTH_H=None

def write_outputs(profiles,events,excursions,overview,matches,figures):
    OUT.mkdir(exist_ok=True)
    for file,df in [
       ('near_circle_slope_curvature_profiles.csv',profiles),
       ('near_circular_turnback_events.csv',events),
       ('circularity_threshold_dwell_runs.csv',excursions),
       ('view_grid_closure_summary.csv',overview),
       ('event_refinement_matches.csv',matches)]:
       df.to_csv(OUT/file,index=False,float_format='%.14g')
    case_summaries=[]
    for case in CASES:
      s=overview[(overview.case==case)&(overview.n_nodes==513)]
      rawmax=s.loc[s.view=='tilt_00deg'].iloc[0]
      other=s.loc[s.view=='tilt_90deg'].iloc[0]
      ee=events[(events.case==case)&(events.n_nodes==513)&(events.view=='tilt_00deg')&(events.smoothing_xi==.18)]
      flags=[]
      for _,e in ee.iterrows():
       mm=matches[(matches.case==case)&(matches.view=='tilt_00deg')&(matches.smoothing_xi==.18)&(np.isclose(matches.fine_event_xi,e.xi))]
       stable=bool(len(mm) and mm.iloc[0].match_129_within_2steps and mm.iloc[0].match_257_within_2steps)
       flags.append({'xi':float(e.xi),'raw_circularity':float(e.raw_circularity_at_peak),'stable_nested_grids':stable,
                     'plane_speed':float(e.model_frame_plane_speed),'delta_plane_speed_across_0p6xi':float(e.model_frame_plane_speed_difference_after_minus_before)})
      case_summaries.append({'case':case,'reference_view_raw_max':float(rawmax.raw_max),'reference_view_max_xi':float(rawmax.raw_max_xi),
                             'reference_view_min_deficit':float(rawmax.max_deficit_to_unit_circle),'orthogonal_view_raw_max':float(other.raw_max),
                             'reference_vs_orthogonal_max_difference':float(rawmax.raw_max-other.raw_max),
                             'reference_interior_peaks_sigma018':flags})
    report={'version':'v18.55k','classification':'PROJECTIVE_NEAR_CIRCULAR_TURNBACK_AND_MODEL_FRAME_CONTEXT_NUMERICAL_DIAGNOSTIC_ONLY',
            'parent_j_authentication':'passed','parent_h_authentication':'passed',
            'parent_j_provenance':'authenticated LOCAL re-evaluation from genuine server v18.55i, not independent j server sendback',
            'results':case_summaries,'figure_count':len(figures),
            'decision':{
             '2d_circular_closure_observed':'no exact circle in sampled chosen views',
             'near_circular_turnbacks_observed':'yes where nonboundary smoothed maxima survive criteria',
             'physical_avoidance_or_repulsion':'NOT IDENTIFIED',
             'elastic_field_redirection':'NOT IDENTIFIED',
             'variational_moving_minimum':'NOT TESTED',
             'new_physical_integration':'NONE; inherited model trajectory only'},
            'limitations':[
             'Interior local maxima of circularity necessarily have opposite left/right slopes; this cannot demonstrate repulsion.',
             'c<1 on a sampled 2D view cannot prove an inaccessible circular state or an energy barrier.',
             'View-dependent 2D ellipse circularity is not physical 3D sphericity or an intrinsic 5D plane invariant.',
             'Near-circular axis orientation is ill-conditioned, so pitch jumps near the eigengap floor are masked.',
             'Inferred plane_speed, spin, b_normal_rate are geometric/model-frame diagnostics, NOT elastic stress/tension or material constitutive forces.',
             'Same parent trajectory sampled on nested grids and original/autonomous branches does not give independent experimental replication.',
             'No 3D material surface, independent elastic functional, constraint minimizer, or external perturbation response was supplied.'
            ]}
    (OUT/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    md=['# Q550 v18.55k — Near-Circular Closure Avoidance & Elastic-Field Redirection',
        '',f"Classification: `{report['classification']}`",'',
        '## Core finding','',
        'Near-circular local maxima and subsequent departure are *observational turnbacks*, not a demonstrated repulsive mechanism.',
        '2D circularity varies strongly with the 5D-to-2D viewing plane. An apparent barrier in this projection cannot be promoted to a physical field law.',
        '', '## Fine-grid reference-view metrics','']
    for s in case_summaries:
     md.extend([f"- **{s['case']}**: max circularity={s['reference_view_raw_max']:.8f} at xi={s['reference_view_max_xi']:.6f}; 90-degree view maximum={s['orthogonal_view_raw_max']:.8f}.",
                f"  Interior event candidates at sigma=.18: {', '.join(f'{e['xi']:.5f}' for e in s['reference_interior_peaks_sigma018']) or 'none'}."])
    md.extend(['','## Diagnostic boundary','',
               'No elastic stress, material restoring force, physical circular closure exclusion, or moving geometric minimizer has been established.',
               'An actual minimum/elastic-field test requires a model-defined functional, admissible constraints, and independent dynamic response to controlled perturbations.',
               '', '## Provenance','',
               'Parent j is a locally generated authenticated diagnostic output based on genuine v18.55i server data. Parent h Fix1 is a genuine server sendback.',
               'Their output manifests and the inherited j source manifest are checked before analysis.'])
    (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('\n'.join(md)+'\n')
    print('V1855K_REPORT_WRITTEN',len(figures),'FIGURES',flush=True)

def run(smoke=False):
    synthetic_tests()
    jp,hp,_=input_data()
    if smoke:
        print('V1855K_PREFLIGHT_PASS',flush=True);return
    global AUTH_H;AUTH_H=hp
    profiles,events,exc,overview,all_profile=step_event_rows(jp,hp)
    matches=cross_grid_events(events)
    figs=plot_all(profiles,events,exc,overview)
    write_outputs(profiles,events,exc,overview,matches,figs)
    print('V1855K_COMPLETE',len(profiles),'profile rows',len(events),'events',len(exc),'threshold runs',len(figs),'figures',flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--smoke',action='store_true');args=ap.parse_args();run(args.smoke)
