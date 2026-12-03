#!/usr/bin/env python3
"""Q550 v18.55g: phase/spacing/amplitude geometry; strictly numerical diagnostic."""
from pathlib import Path
import argparse, zipfile, io, json, hashlib, itertools
import numpy as np
import pandas as pd
from scipy.signal import hilbert, savgol_filter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results'; OUT.mkdir(exist_ok=True)
EP=ROOT/'inputs/v18_55e_fix1_authenticated_server_sendback.zip'
FP=ROOT/'inputs/v18_55f_authenticated_server_sendback.zip'
EPREFIX='q550_overlap_defect_slope_curvature_event_convergence_v18_55e_fix1_bundle/'
FPREFIX='q550_overlap_defect_envelope_phase_coiling_event_phase_alignment_v18_55f_bundle/'
CASES=['original__shared','autonomous__autonomous']
GRIDS=[129,257,513]

def authentic_zip(path,prefix):
    with zipfile.ZipFile(path) as z:
        manifest=json.loads(z.read(prefix+'OUTPUT_MANIFEST.json'))['files']
        for rel, dig in manifest.items():
            if hashlib.sha256(z.read(prefix+rel)).hexdigest()!=dig:
                raise RuntimeError(f'AUTHENTICATED_OUTPUT_HASH_FAIL: {path.name}/{rel}')
        print('V1855G_AUTHENTIC_PARENT_PASS',path.name,len(manifest),flush=True)
        return {n:z.read(prefix+'results/'+n) for n in ('overlap_profiles.csv','overlap_events.csv') if prefix==EPREFIX} if prefix==EPREFIX else {'report':z.read(prefix+'results/report.json')}

def load():
    e=authentic_zip(EP,EPREFIX)
    f=authentic_zip(FP,FPREFIX)
    profiles=pd.read_csv(io.BytesIO(e['overlap_profiles.csv']))
    events=pd.read_csv(io.BytesIO(e['overlap_events.csv']))
    report=json.loads(f['report'])
    assert report['version']=='v18.55f' and report['authenticated_parent']
    assert set(profiles['case'])==set(CASES)
    assert set(profiles['n_nodes'])==set(GRIDS)
    return profiles,events,report

def pearson_exact(x,y):
    x=np.asarray(x,float);y=np.asarray(y,float);n=len(x)
    if n<3 or np.std(x)<1e-14 or np.std(y)<1e-14:
        return np.nan,np.nan
    corr=float(np.corrcoef(x,y)[0,1])
    # Exhaustive permutations are a **resolution diagnostic** for tiny n, not a physical statistical model.
    vals=[abs(np.corrcoef(x,np.array(q))[0,1]) for q in itertools.permutations(y)]
    p=float(np.mean(np.array(vals)>=abs(corr)-1e-12))
    return corr,p

def interpolate_regular(x,y,num=801):
    g=np.linspace(float(x.min()),float(x.max()),num)
    return g,np.interp(g,x,y)

def smooth_physical(y,dx,win_xi):
    n=max(5,int(round(win_xi/dx)))
    if n%2==0:n+=1
    n=min(n,len(y)-1 if len(y)%2==0 else len(y))
    if n%2==0:n-=1
    return savgol_filter(y,n,3 if n>=5 else 2,mode='interp')

def hilbert_phase(x,y,smooth_xi,trend_order):
    dx=x[1]-x[0]
    smooth=smooth_physical(y,dx,smooth_xi)
    t=x-x.mean()
    trend=np.polyval(np.polyfit(t,smooth,trend_order),t)
    fluct=smooth-trend
    analytic=hilbert(fluct)
    amplitude=np.abs(analytic)
    phase=np.unwrap(np.angle(analytic))
    rate=np.gradient(phase,x)
    return phase,rate,amplitude,fluct

def make_fig(case,tag,title,xlabel,ylabel,curves,vlines=()):
    fig,ax=plt.subplots(figsize=(10.4,4.9))
    for spec in curves:
        x,y,label=spec[:3];kw=spec[3] if len(spec)>3 else {}
        ax.plot(x,y,label=label,**kw)
    for t in vlines:ax.axvline(t,alpha=.2,ls=':',color='gray')
    ax.set_title(title);ax.set_xlabel(xlabel);ax.set_ylabel(ylabel);ax.legend(fontsize=8)
    fig.tight_layout();fig.savefig(OUT/f'{case}_{tag}.png',dpi=160);plt.close(fig)

def synthetic():
    x=np.linspace(0,8,513)
    # Exactly constant period: no spurious event interval drift.
    xp=np.array([0.4,2.0,3.6,5.2,6.8])
    assert np.max(np.abs(np.diff(xp)-1.6))<1e-12
    cr,pp=pearson_exact([1,2,3,4],[2,4,6,8]);assert abs(cr-1)<1e-12 and 0<pp<=1
    y=0.002+0.0009*np.sin(2*np.pi*x/1.6)
    ph,pr,aa,_=hilbert_phase(x,y,0.2,1)
    assert np.all(np.isfinite(ph)) and np.all(np.isfinite(pr))
    print('V1855G_SYNTHETIC_PHASE_AND_EXACT_SMALL_N_PASS',flush=True)

def analyze_case(profiles,events,case):
    subsets={n:profiles[(profiles.case==case)&(profiles.n_nodes==n)].sort_values('xi') for n in GRIDS}
    pks={};mins={}; gridrows=[]; event_rows=[]; couplings=[]; phases=[]; fignames=[]
    for n,df in subsets.items():
        pks[n]=np.sort(events[(events.case==case)&(events.n_nodes==n)&(events.kind=='overlap_defect_peak')].xi.to_numpy(float))
        mins[n]=np.sort(events[(events.case==case)&(events.n_nodes==n)&(events.kind=='small_rate_minimum')].xi.to_numpy(float))
        assert len(pks[n])>=4
        xi=df.xi.to_numpy(float); yy=df.step_normalized_defect.to_numpy(float)
        py=np.interp(pks[n],xi,yy)
        h=np.diff(pks[n]); drift=np.diff(h)
        def assoc(x,y,direction):
            r,p=pearson_exact(x,y)
            couplings.append(dict(case=case,n_nodes=n,association=direction,sample_count=len(x),r_pearson=r,permutation_p_descriptive=p,declared_insufficient_n=len(x)<6))
        # Amplitude at origin peak vs *next* interval and endpoint peak vs *previous* interval.
        assoc(py[:-1],h,'peak_amplitude_vs_next_interval')
        assoc(py[1:],h,'peak_amplitude_vs_previous_interval')
        assoc(py[:-2],drift,'peak_amplitude_vs_next_interval_drift')
        gridrows.append(dict(case=case,n_nodes=n,peak_count=len(pks[n]),mean_spacing=float(np.mean(h)),spacing_cv=float(np.std(h)/np.mean(h)),max_spacing=float(np.max(h)),min_spacing=float(np.min(h)),max_abs_adjacent_spacing_change=float(np.max(np.abs(drift))),amplitude_range=float(np.ptp(py)),max_amplitude=float(py.max())))
        for j,t in enumerate(pks[n]):
            event_rows.append(dict(case=case,n_nodes=n,event_idx=j,event_xi=float(t),peak_amplitude=float(py[j]),next_interval=float(h[j]) if j<len(h) else np.nan,previous_interval=float(h[j-1]) if j>0 else np.nan))
    # Match the 513 peaks to 129/257 using unique nearest events within 0.125 xi, as in v18.55f.
    matches=[]
    for p in pks[513]:
        row={'case':case,'xi_513':float(p)}
        for n in [129,257]:
            nearest=float(pks[n][np.argmin(abs(pks[n]-p))]); distance=abs(nearest-p)
            row[f'xi_{n}']=nearest if distance<=0.125 else np.nan
            row[f'err_{n}']=distance
        row['stable_three_grids']=bool(np.isfinite(row['xi_129']) and np.isfinite(row['xi_257']))
        matches.append(row)
    # Local-spacing drift for peak sequence, no assumption of an oscillator.
    peak=f'{case}_spacing_drift'
    make_fig(case,'spacing_drift','Measured interval length vs position (event-derived)', 'midpoint xi','next-peak distance (xi)',[
        ((pks[n][:-1]+pks[n][1:])/2,np.diff(pks[n]),f'{n} nodes',{'marker':'o','linewidth':1.1}) for n in GRIDS])
    make_fig(case,'amplitude_spacing','Peak amplitude vs subsequent spacing (tiny N)','next peak spacing (xi)','peak amplitude of normalized overlap',[
        (np.diff(pks[n]),np.interp(pks[n][:-1],subsets[n].xi,subsets[n].step_normalized_defect),f'{n} nodes',{'marker':'o','linewidth':1}) for n in GRIDS])
    # Interpolate on common physical xi grid to avoid phase differences introduced by input sampling.
    xmin=max(float(subsets[n].xi.min()) for n in GRIDS)
    xmax=min(float(subsets[n].xi.max()) for n in GRIDS)
    xx=np.linspace(xmin,xmax,801)
    phcurves=[]; ratecurves=[]
    for n in GRIDS:
        yy=np.interp(xx,subsets[n].xi,subsets[n].step_normalized_defect)
        phase,rate,env,fluc=hilbert_phase(xx,yy,0.20,1)
        phase=phase-phase[np.argmin(abs(xx-17.5))]
        phcurves.append((xx,phase,f'{n} nodes'))
        ratecurves.append((xx,rate,f'{n} nodes'))
    make_fig(case,'hilbert_phase_grid','Descriptive Hilbert phase (fixed physical smoothing, not material)','xi','unwrapped phase (rad)',phcurves)
    make_fig(case,'hilbert_rate_grid','Local phase rate (watch edge and window bias)','xi','d phase / d xi (rad / xi)',ratecurves)
    # Sensitivity to smoothing length / detrending order, and edges (Hilbert global artifact).
    df=subsets[513]; yy=np.interp(xx,df.xi,df.step_normalized_defect)
    trim=(xx>=xx.min()+0.8)&(xx<=xx.max()-0.8)
    for width in [0.12,0.20,0.32]:
        for order in [1,2]:
            ph,rate,env,_=hilbert_phase(xx,yy,width,order)
            selected=rate[trim]
            phases.append(dict(case=case,n_nodes=513,smoothing_xi=width,detrend_order=order,trim_xi=0.8,mean_phase_rate=float(np.mean(selected)),std_phase_rate=float(np.std(selected)),min_phase_rate=float(np.min(selected)),max_phase_rate=float(np.max(selected)),valid_points=int(np.sum(trim))))
    make_fig(case,'hilbert_sensitivity','Phase rate sensitivity to smoothing (trim edges in report)','xi','local phase rate (rad / xi)',[
        (xx,hilbert_phase(xx,yy,w,1)[1],f'window={w} xi') for w in [0.12,0.20,0.32]])
    # Local geometric association with small channel using on-grid quantities; correlation after removing linear trend.
    for n in GRIDS:
        df=subsets[n];x=df.xi.to_numpy(float)
        y=df.step_normalized_defect.to_numpy(float); sr=df.small_channel_rate.to_numpy(float)
        # Fixed physical window derivative in xi: not the noisy raw finite differences.
        deriv=np.gradient(smooth_physical(y,float(np.median(np.diff(x))),0.20),x)
        corr=float(np.corrcoef(deriv,sr)[0,1]);
        tr=np.column_stack((np.ones(len(x)),x-x.mean()))
        da=deriv-tr@np.linalg.lstsq(tr,deriv,rcond=None)[0]
        sa=sr-tr@np.linalg.lstsq(tr,sr,rcond=None)[0]
        corr_d=float(np.corrcoef(da,sa)[0,1])
        couplings.append(dict(case=case,n_nodes=n,association='slope_vs_small_channel_rate_full_profile',sample_count=len(x),r_pearson=corr,permutation_p_descriptive=np.nan,declared_insufficient_n=False))
        couplings.append(dict(case=case,n_nodes=n,association='linearly_detrended_slope_vs_small_channel_rate',sample_count=len(x),r_pearson=corr_d,permutation_p_descriptive=np.nan,declared_insufficient_n=False))
    return gridrows,event_rows,couplings,phases,matches

def run(smoke):
    profiles, events, parent=load();synthetic()
    if smoke:
        assert all(len(events[(events.case==c)&(events.kind=='overlap_defect_peak')&(events.n_nodes==513)])>=5 for c in CASES)
        print('V1855G_PREFLIGHT_PASS');return
    gridrows=[];event_rows=[];couplings=[];phase_rows=[];matches=[]
    for case in CASES:
        gr,ev,cc,ph,mm=analyze_case(profiles,events,case)
        gridrows+=gr;event_rows+=ev;couplings+=cc;phase_rows+=ph;matches+=mm
        print('V1855G_CASE_ANALYZED',case,flush=True)
    outputs={'grid_spacing_drift.csv':pd.DataFrame(gridrows),'peak_amplitude_interval_pairs.csv':pd.DataFrame(event_rows),'descriptive_associations.csv':pd.DataFrame(couplings),'hilbert_phase_window_sensitivity.csv':pd.DataFrame(phase_rows),'cross_grid_matched_peak_identity.csv':pd.DataFrame(matches)}
    for name,df in outputs.items():df.to_csv(OUT/name,index=False)
    rep={'version':'v18.55g','classification':'LOCAL_PHASE_DRIFT_AMPLITUDE_SPACING_NUMERICAL_DIAGNOSTIC_ONLY','parent_v18_55e_authenticated':True,'parent_v18_55f_authenticated':True,'question':'Is amplitude-spacing modulation robust across resolutions and observation prescriptions?','grid_rows':gridrows,'descriptive_associations':couplings,'phase_sensitivity':phase_rows,'stable_peak_count_by_case':{c:int(sum(z['stable_three_grids'] for z in matches if z['case']==c)) for c in CASES},'limitations':['Amplitude-spacing correlations have at most four event pairs; they are not evidence of a constitutive coupling.','The shared scalar overlap geometry is not independent material evidence of viscosity or energy dissipation.','The two cases are not independent replications.','Hilbert phase is model-dependent and may have edge artifacts.','Correlations of smooth profiles are not inferential statistics for correlated samples.']}
    def clean_json(obj):
        if isinstance(obj,dict):return {k:clean_json(v) for k,v in obj.items()}
        if isinstance(obj,list):return [clean_json(v) for v in obj]
        if isinstance(obj,(float,np.floating)) and not np.isfinite(obj):return None
        if isinstance(obj,np.integer):return int(obj)
        return obj
    (OUT/'report.json').write_text(json.dumps(clean_json(rep),indent=2,allow_nan=False)+'\n')
    lines=['# Q550 v18.55g — Local Phase Drift & Amplitude–Spacing Coupling','',f'Classification: `{rep["classification"]}`','', '## Geometry / amplitude–spacing coupling']
    for row in gridrows:lines += [f"- {row['case']}, N={row['n_nodes']}: {row['peak_count']} events, mean spacing={row['mean_spacing']:.6g}, CV={row['spacing_cv']:.4g}, max adjacent drift={row['max_abs_adjacent_spacing_change']:.5g}"]
    lines += ['','## Scientific scope','Only descriptive phase/spacing diagnostics are performed. No viscosity, entropy production, material damping, constitutive stress, or coupled-field dissipative closure has been identified.','','## Parentage','Authenticated previous output manifests passed. The source archive retains the earlier script genealogy.']
    (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('\n'.join(lines)+'\n')
    print('V1855G_AUDIT_COMPLETE',flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--smoke',action='store_true');args=ap.parse_args();run(args.smoke)
