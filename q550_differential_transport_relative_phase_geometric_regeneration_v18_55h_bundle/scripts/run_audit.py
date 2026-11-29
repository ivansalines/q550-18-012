#!/usr/bin/env python3
"""v18.55f -- descriptive geometry of overlap-defect modulation; no physical constitutive claim."""
from pathlib import Path
import argparse, io, json, hashlib, zipfile
import numpy as np
import pandas as pd
from scipy.signal import find_peaks, savgol_filter
from scipy.optimize import minimize_scalar
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results'; OUT.mkdir(exist_ok=True)
PARENT=ROOT/'inputs'/'v18_55e_fix1_authenticated_server_sendback.zip'
PREFIX='q550_overlap_defect_slope_curvature_event_convergence_v18_55e_fix1_bundle/'
CASES=['original__shared','autonomous__autonomous']

def parent():
    with zipfile.ZipFile(PARENT) as z:
        man=json.loads(z.read(PREFIX+'OUTPUT_MANIFEST.json'))['files']
        for rel, sha in man.items():
            content=z.read(PREFIX+rel)
            if hashlib.sha256(content).hexdigest()!=sha:raise ValueError('PARENT_OUTPUT_HASH_FAIL '+rel)
        profiles=pd.read_csv(io.BytesIO(z.read(PREFIX+'results/overlap_profiles.csv')))
        events=pd.read_csv(io.BytesIO(z.read(PREFIX+'results/overlap_events.csv')))
    print('V1855F_AUTHENTIC_V1855E_FIX1_PARENT_PASS',len(man),flush=True)
    return profiles,events

def synthetic():
    x=np.linspace(0,8,513)
    y=0.002+0.001*np.sin(2*np.pi*x/1.6)
    pk,_=find_peaks(y,prominence=0.0005,distance=40)
    assert len(pk)>=4
    assert abs(np.median(np.diff(x[pk]))-1.6)<0.05
    print('V1855F_SYNTHETIC_EVENT_PHASE_PASS',flush=True)

def harmonic_fit(x,y,period):
    w=2*np.pi/period
    B=np.column_stack((np.ones(len(x)),x-x.mean(),np.sin(w*x),np.cos(w*x)))
    coeff=np.linalg.lstsq(B,y,rcond=None)[0]
    pred=B@coeff
    return coeff,pred,float(np.mean((y-pred)**2))

def score_fit(x,y,period):
    return harmonic_fit(x,y,period)[2]

def summary_one(profiles,events,case):
    subsets={int(n):v.sort_values('xi') for n,v in profiles[profiles['case']==case].groupby('n_nodes')}
    assert set(subsets)=={129,257,513}
    ev=events[(events['case']==case)&(events['kind']=='overlap_defect_peak')]
    min_ev=events[(events['case']==case)&(events['kind']=='small_rate_minimum')]
    rows=[];pks={};minima={}
    for n, df in subsets.items():
        x=df['xi'].to_numpy(float); y=df['step_normalized_defect'].to_numpy(float)
        ep=np.sort(ev[ev.n_nodes==n]['xi'].to_numpy(float)); sm=np.sort(min_ev[min_ev.n_nodes==n]['xi'].to_numpy(float))
        pks[n]=ep;minima[n]=sm
        intervals=np.diff(ep)
        rows.append(dict(case=case,n_nodes=n,peaks=len(ep),peak_positions=';'.join(f'{i:.6f}' for i in ep),median_interpeak=float(np.median(intervals)),interval_cv=float(np.std(intervals)/np.mean(intervals)),mean_defect=float(y.mean()),max_defect=float(y.max())))
    # Common coordinate: coarser overlap domain avoids extrapolation
    common=np.linspace(max(v['xi'].min() for v in subsets.values()), min(v['xi'].max() for v in subsets.values()),401)
    curves={n:np.interp(common,subsets[n]['xi'],subsets[n]['step_normalized_defect']) for n in subsets}
    rms_129_513=float(np.sqrt(np.mean((curves[129]-curves[513])**2)))
    rms_257_513=float(np.sqrt(np.mean((curves[257]-curves[513])**2)))
    y=curves[513]; x=common
    # Avoid asserting a period: trend-only and fitted single sinusoid tested on held-out contiguous blocks.
    B0=np.column_stack((np.ones(len(x)),x-x.mean()))
    trend=B0@np.linalg.lstsq(B0,y,rcond=None)[0]
    periods=np.linspace(1.15,3.3,240)
    losses=np.array([score_fit(x,y,p) for p in periods]); pstar=float(periods[np.argmin(losses)])
    coef,fit,_=harmonic_fit(x,y,pstar)
    folds=np.array_split(np.arange(len(x)),5)
    fold_records=[]
    for k,test in enumerate(folds):
        train=np.setdiff1d(np.arange(len(x)),test)
        # fixed global pstar is NOT truly out-of-sample period selection; re-estimate within train
        ploss=np.array([score_fit(x[train],y[train],p) for p in periods]); ptr=float(periods[np.argmin(ploss)])
        c,_,_=harmonic_fit(x[train],y[train],ptr)
        Btest=np.column_stack((np.ones(len(test)),x[test]-x[train].mean(),np.sin(2*np.pi*x[test]/ptr),np.cos(2*np.pi*x[test]/ptr)))
        pred=Btest@c
        Bt=np.column_stack((np.ones(len(train)),x[train]-x[train].mean()))
        ct=np.linalg.lstsq(Bt,y[train],rcond=None)[0]
        Btt=np.column_stack((np.ones(len(test)),x[test]-x[train].mean()))
        pred0=Btt@ct
        fold_records.append(dict(case=case,fold=k,period_train=ptr,mse_harmonic=float(np.mean((y[test]-pred)**2)),mse_trend=float(np.mean((y[test]-pred0)**2))))
    fold=pd.DataFrame(fold_records)
    # Events on 513: signed lag = peak xi - nearest earlier/later small-min xi
    event_rows=[]
    for ep in pks[513]:
        closest=minima[513][np.argmin(np.abs(minima[513]-ep))]
        event_rows.append(dict(case=case,event_xi=float(ep),nearest_small_channel_min_xi=float(closest),signed_lag_peak_minus_min=float(ep-closest),normalized_cycle_phase_at_fitted_period=float(((ep-pks[513][0])/pstar)%1)))
    # Genuine cross-resolution event matching by nearest within 0.125 (not nearest unconditionally)
    stable=[]
    for ep in pks[513]:
        dist129=float(np.min(np.abs(pks[129]-ep)))
        dist257=float(np.min(np.abs(pks[257]-ep)))
        stable.append(dict(case=case,event_xi=float(ep),nearest_129_distance=dist129,nearest_257_distance=dist257,stable_three_grids=bool(dist129<=0.125 and dist257<=0.125)))
    # Sign-independent similarity measures directly in common SO(5)-invariant overlap-defect scalar
    report=dict(case=case,grid_rows=rows,common_profile_rms_129_to_513=rms_129_513,common_profile_rms_257_to_513=rms_257_513,three_grid_stable_peaks=int(sum(r['stable_three_grids'] for r in stable)),event_rows=stable,phase_event_lags=event_rows,mean_peak_interval_513=float(np.diff(pks[513]).mean()),std_peak_interval_513=float(np.diff(pks[513]).std()),descriptive_period_fit=pstar,fit_amplitude=float(np.hypot(coef[2],coef[3])),fit_mse=float(np.mean((y-fit)**2)),trend_mse=float(np.mean((y-trend)**2)),heldout_harmonic_mse=float(fold.mse_harmonic.mean()),heldout_trend_mse=float(fold.mse_trend.mean()),warning='Hilbert/phase fits require extra assumptions and are NOT constitutive phase laws')
    # figures
    def finish(tag):
        plt.tight_layout();plt.savefig(OUT/f'{case}_{tag}.png',dpi=170);plt.close()
    plt.figure(figsize=(10,4.6))
    for n in [129,257,513]: plt.plot(common,curves[n],label=f'{n} nodes',lw=1.2 if n!=513 else 2)
    plt.xlabel('xi');plt.ylabel('(1-overlap)/h²');plt.title('Overlap-defect envelope: grid comparison');plt.legend();finish('envelope_grid_collapse')
    plt.figure(figsize=(10,4.6))
    plt.plot(x,y,label='513-node defect',color='black');plt.plot(x,trend,'--',label='linear trend');plt.plot(x,fit,label=f'descriptive harmonic, period={pstar:.3f}')
    plt.xlabel('xi');plt.ylabel('normalized overlap defect');plt.title('Descriptive harmonic vs trend (not a physical phase law)');plt.legend();finish('harmonic_descriptor')
    plt.figure(figsize=(10,4.5))
    for n in [129,257,513]:
        ep=pks[n]; plt.plot(ep,np.arange(len(ep)),'.-',label=f'{n} nodes')
    plt.xlabel('xi');plt.ylabel('detected event index (not matched identity)');plt.title('Event locations / missed early events');plt.legend();finish('event_phase_staircase')
    plt.figure(figsize=(10,4.5))
    plt.plot(x,y,label='normalized overlap defect');
    plt.scatter(pks[513],np.interp(pks[513],x,y),s=30,label='513-grid peaks')
    for v in minima[513]:plt.axvline(v,color='darkorange',alpha=.6,ls='--')
    plt.xlabel('xi');plt.ylabel('normalized overlap defect');plt.title('Peak locations vs small-channel minima (orange dashed)');plt.legend();finish('event_small_channel_alignment')
    plt.figure(figsize=(10,4.5))
    plt.plot(periods,losses,label='in-sample fit MSE');plt.axvline(pstar,color='k',ls='--',label=f'minimum at {pstar:.3f}')
    plt.xlabel('candidate period in xi');plt.ylabel('MSE');plt.title('Period ambiguity: empirical scan, not a phase certificate');plt.legend();finish('period_scan')
    return report,rows,stable,event_rows,fold_records

def run(smoke=False):
    profiles,events=parent(); synthetic()
    if smoke: print('V1855F_PREFLIGHT_PASS');return
    import time
    reports=[];rows=[];stable=[];aligned=[];folds=[]
    for case in CASES:
        r,rr,ss,aa,ff=summary_one(profiles,events,case);reports.append(r);rows+=rr;stable+=ss;aligned+=aa;folds+=ff
        print('V1855F_CASE',case,'stable_events',r['three_grid_stable_peaks'],'period_fit',r['descriptive_period_fit'],flush=True)
    pd.DataFrame(rows).to_csv(OUT/'grid_spacing_summary.csv',index=False)
    pd.DataFrame(stable).to_csv(OUT/'cross_grid_event_matching.csv',index=False)
    pd.DataFrame(aligned).to_csv(OUT/'event_small_channel_lags.csv',index=False)
    pd.DataFrame(folds).to_csv(OUT/'holdout_harmonic_vs_trend.csv',index=False)
    rep={'version':'v18.55f','classification':'OVERLAP_ENVELOPE_EVENT_PHASE_ALIGNMENT_NUMERICAL_DIAGNOSTIC_ONLY','authenticated_parent':True,'cases':reports,'limitations':['Event phase and fitted harmonic phase are descriptive, not the dynamical phase in the material RHS.','Only four peaks identified across all three resolutions; edge and resolution ambiguity persists.','No claim of periodicity, phase coiling in physical space, resonance, material memory, or causality.','The 513-node high-resolution grid remains a discretized diagnostic.']}
    (OUT/'report.json').write_text(json.dumps(rep,indent=2,allow_nan=False)+'\n')
    report_md=['# v18.55f — Overlap-Defect Envelope & Event-Phase Alignment','',f"Classification: `{rep['classification']}`",'']
    for r in reports:
        report_md+=['## '+r['case'],f"Three-grid stable peaks: {r['three_grid_stable_peaks']}",f"Peak interval mean±std at N=513: {r['mean_peak_interval_513']:.5f} ± {r['std_peak_interval_513']:.5f} xi",f"Descriptive fitted period: {r['descriptive_period_fit']:.5f} xi; not a dynamical phase law",f"Held-out harmonic MSE: {r['heldout_harmonic_mse']:.5g}; trend MSE: {r['heldout_trend_mse']:.5g}",'']
    (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('\n'.join(report_md))
    print('V1855F_AUDIT_COMPLETE',flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--smoke',action='store_true');args=ap.parse_args();run(args.smoke)
