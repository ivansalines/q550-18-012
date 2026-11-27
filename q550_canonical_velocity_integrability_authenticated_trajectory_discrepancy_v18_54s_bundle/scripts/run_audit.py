#!/usr/bin/env python3
"""Q550 v18.54s: test J_V integrability and independent 11D vs authenticated trace.
No assertion that the phase reconstruction is a physical phase law off orbit.
English-only methodology. Numerical operations run on user's server.
"""
import argparse,csv,json,math,zipfile,hashlib
from contextlib import ExitStack
import numpy as np
from scipy.integrate import solve_ivp
from parent_i import ROOT,CFG,load_parent
from trajectory_j import PhysicalData
from clock_curvature_i import q_from_z
OUT=ROOT/'results'

def vec(x):return np.asarray(x,dtype=float).reshape(-1)
def norm(x):return float(np.linalg.norm(x))
def integral_jv(tangent,mx,a,b,n=8):
    # Composite Simpson, n even. Path integral of J_V dz.
    if n%2:raise ValueError('Simpson subdivisions must be even')
    d=b-a; out=np.zeros(tangent.physical_velocity_jacobian(a,mx).shape[0])
    for k in range(n+1):
        w=(1 if k in (0,n) else (4 if k%2 else 2))* (1/(3*n))
        out += w*(tangent.physical_velocity_jacobian(a+(k/n)*d,mx)@d)
    return out

def traced_v(m,name,xi):
    st=m.get(name,xi)
    return vec(st['u']/st['s'])

def rhs_xi(m,name,xi,z):
    c=m.cases[name]
    raw=vec(m.tangent.rhs_material_xi(vec(z),float(c['phase'](xi)),c['omega'],c['kappa'],m.params,m.torque))
    if not np.isfinite(raw).all() or abs(raw[10])<1e-11:raise RuntimeError('INVALID_CLOCK_RATE')
    return raw/raw[10]

def scan(m,name):
    x0=float(CFG['anchor_xi']);base=m.get(name,x0);z0=vec(base['z']);v0=traced_v(m,name,x0)
    T=m.tangent;mx=m.mx;rows=[];curlrows=[]
    # Distinct paths, anchored to the same canonical V computed by J_q RHS/s.
    for dx in (0.,.02,.08,.16,.25):
        xi=x0+dx;z=vec(m.get(name,xi)['z']);delta=z-z0
        direct=traced_v(m,name,xi)
        vvals={n:v0+integral_jv(T,mx,z0,z,n) for n in (2,8,32)}
        # Two-piece path: separated coordinate directions; endpoint fixed.
        split=z0.copy();split[:5]=z[:5]
        split2=z0.copy();split2[5:10]=z[5:10]
        p1=v0+integral_jv(T,mx,z0,split,16)+integral_jv(T,mx,split,z,16)
        p2=v0+integral_jv(T,mx,z0,split2,16)+integral_jv(T,mx,split2,z,16)
        # Authenticated cubic-spline derivative wrt xi and 11D RHS evaluated on it.
        dz=vec(m.cases[name]['cs'](xi,1));f=rhs_xi(m,name,xi,z)
        j= T.config_jacobian(z,mx)
        q_spline=vec(j@dz);q_rhs=vec(j@f)
        V_spline=vec(T.physical_velocity_jacobian(z,mx)@dz)
        V_rhs=vec(T.physical_velocity_jacobian(z,mx)@f)
        rows.append(dict(case=name,xi=xi,dx=dx,
            canonical_direct_norm=norm(direct),
            canonical_vs_simpson2=norm(direct-vvals[2]),
            canonical_vs_simpson8=norm(direct-vvals[8]),
            canonical_vs_simpson32=norm(direct-vvals[32]),
            simpson_8_to_32=norm(vvals[8]-vvals[32]),
            path_split_A_to_B=norm(p1-p2),
            path_direct_to_splitA=norm(vvals[32]-p1),
            path_direct_to_splitB=norm(vvals[32]-p2),
            state_derivative_defect=norm(dz-f),
            projected_q_derivative_defect=norm(q_spline-q_rhs),
            projected_V_derivative_defect=norm(V_spline-V_rhs),
            spline_clock_derivative=float(dz[10]),
            rhs_clock_derivative=float(f[10]),
            direct_V_vs_spline_q_velocity=norm(direct-q_spline),
            direct_V_vs_rhs_q_velocity=norm(direct-q_rhs),
            phase_value=float(m.cases[name]['phase'](xi))))
    # Antisymmetric cross-derivative of JV in selected state directions.
    # Necessary local test for JV to be the Jacobian of a true velocity potential.
    for xi in (x0,x0+.08,x0+.25):
        z=vec(m.get(name,xi)['z']);h=2e-5
        for a,b in ((0,5),(1,6),(2,7),(3,8),(4,9),(0,10),(5,10)):
            ea=np.zeros(11);eb=np.zeros(11);ea[a]=h;eb[b]=h
            Ja_plus=T.physical_velocity_jacobian(z+ea,mx)
            Ja_minus=T.physical_velocity_jacobian(z-ea,mx)
            Jb_plus=T.physical_velocity_jacobian(z+eb,mx)
            Jb_minus=T.physical_velocity_jacobian(z-eb,mx)
            cross=(Ja_plus[:,b]-Ja_minus[:,b]-Jb_plus[:,a]+Jb_minus[:,a])/(2*h)
            curlrows.append(dict(case=name,xi=xi,index_a=a,index_b=b,curl_norm=norm(cross)))
    return rows,curlrows

def forward(m,name):
    xi0=float(CFG['anchor_xi']);z0=vec(m.get(name,xi0)['z']);
    # No future authenticated samples are supplied to the IVP.
    grid=np.linspace(xi0,xi0+.25,51)
    results=[]
    for maxstep in (.01,.005,.0025):
        sol=solve_ivp(lambda t,z:rhs_xi(m,name,t,z),(xi0,xi0+.25),z0,
           method='DOP853',t_eval=grid,rtol=2e-10,atol=2e-12,max_step=maxstep)
        if not sol.success:raise RuntimeError('FORWARD_IVP_FAILED '+sol.message)
        for j,xi in enumerate(grid):
            z=sol.y[:,j];auth=vec(m.get(name,float(xi))['z']);
            qf=q_from_z(z,m.mx);qa=q_from_z(auth,m.mx)
            J=m.tangent.config_jacobian(z,m.mx)
            vf=vec(J@rhs_xi(m,name,float(xi),z));va=traced_v(m,name,float(xi))
            results.append(dict(case=name,max_step=maxstep,xi=float(xi),
                 forward_auth_q_error=norm(qf-qa),forward_auth_V_error=norm(vf-va),
                 forward_auth_z_error=norm(z-auth),clock_phase_difference=float(z[10]-auth[10]),
                 forward_V_norm=norm(vf),authenticated_V_norm=norm(va)))
    return results

def savecsv(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def check_r_parent():
    p=ROOT/'inputs/v18_54r_authenticated_server_sendback.zip'
    with zipfile.ZipFile(p) as z:
        if z.testzip():raise RuntimeError('PARENT_R_BAD_CRC')
        manifest=[x for x in z.namelist() if x.endswith('/OUTPUT_MANIFEST.json')]
        if len(manifest)!=1:raise RuntimeError('PARENT_R_OUTPUT_MANIFEST_MISSING')
        base=manifest[0].split('/')[0]+'/'
        files=json.loads(z.read(manifest[0]))['files']
        for rel,expected in files.items():
            got=hashlib.sha256(z.read(base+rel)).hexdigest()
            if got!=expected:raise RuntimeError('PARENT_R_RESULT_HASH_FAIL '+rel)
        report=json.loads(z.read(base+'results/report.json'))
        assert report['successful_attempts']==12
        print('AUTHENTIC_V1854R_SENDBACK_PASS',len(files),'outputs',flush=True)
        return report

def run(smoke=False):
    historical=check_r_parent()
    with ExitStack() as stack:
        parent=load_parent(stack,light=smoke)
        if smoke:
            # Synthetic exact Jacobian, two paths, checks implementation itself.
            def fake_j(z,mx):return np.array([[2*z[0],2*z[1]],[z[1],z[0]]],float)
            class Dummy: physical_velocity_jacobian=staticmethod(fake_j)
            a=np.array([.3,.7]);b=np.array([.9,.2])
            exact=np.array([b@b-a@a,b[0]*b[1]-a[0]*a[1]])
            assert norm(integral_jv(Dummy(),1,a,b,8)-exact)<1e-12
            print('V1854S_PREFLIGHT_PASS authenticated_parents_and_exact_path_regression',flush=True);return
        m=PhysicalData(parent,float(CFG['xi_start']),float(CFG['xi_end']))
        names=[n for n in ('original__shared','autonomous__autonomous') if n in m.cases]
        if not names:raise RuntimeError('EXPECTED_CASES_MISSING')
        diagnostics=[];curls=[];forwardrows=[]
        for name in names:
            a,b=scan(m,name);diagnostics.extend(a);curls.extend(b)
            forwardrows.extend(forward(m,name))
            print('V1854S_CASE_COMPLETE',name,'integrability_points',len(a),'forward_points',len(forwardrows),flush=True)
        OUT.mkdir(exist_ok=True)
        savecsv(OUT/'velocity_integrability_and_trace_derivative.csv',diagnostics)
        savecsv(OUT/'velocity_jacobian_curl_samples.csv',curls)
        savecsv(OUT/'forward_vs_authenticated_multistep.csv',forwardrows)
        report=dict(version='v18.54s',classification='CANONICAL_VELOCITY_AND_AUTHENTICATED_TRACE_DIAGNOSTIC_ONLY',
          parent_r_version=historical['version'],physical_cases=names,
          max_path_dependence=max(x['path_split_A_to_B'] for x in diagnostics),
          max_direct_velocity_vs_integrated_JV=max(x['canonical_vs_simpson32'] for x in diagnostics),
          max_trace_derivative_defect=max(x['state_derivative_defect'] for x in diagnostics),
          max_projected_trace_defect=max(x['projected_q_derivative_defect'] for x in diagnostics),
          max_JV_curl_norm=max(x['curl_norm'] for x in curls),
          max_forward_auth_q_error=max(x['forward_auth_q_error'] for x in forwardrows),
          max_forward_auth_V_error=max(x['forward_auth_V_error'] for x in forwardrows),
          warning='This test compares with cubic-spline differentiated sampled traces and a phase reconstructed from authenticated inputs; numerical interpolation and phase-reconstruction errors are not independently separated. JV may be a linearized observable rather than a globally integrable velocity Jacobian.',
          no_new_fits=True,forward_IVPs_with_no_future_trace_corrections=True,
          not_certified=['Global 10D reduction','Exact canonical velocity potential','Model-equation discrepancy free of interpolation effects','Constitutive Lagrangian','Material memory or resonance'])
        (OUT/'report.json').write_text(json.dumps(report,indent=2)+'\n')
        (OUT/'SCIENTIFIC_REPORT_SERVER.md').write_text('# v18.54s — Velocity integrability and trace discrepancy\n\nClassification: diagnostic only.\n\n'+json.dumps(report,indent=2)+'\n')
        print('V1854S_AUDIT_COMPLETE',report['classification'],flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--smoke',action='store_true');args=parser.parse_args();run(args.smoke)
