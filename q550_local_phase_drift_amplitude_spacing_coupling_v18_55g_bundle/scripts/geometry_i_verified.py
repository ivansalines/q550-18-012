#!/usr/bin/env python3
"""Dynamical local source and exact transported coordinate clock.
All derivatives are in xi, not in the material-time speed convention.
"""
import numpy as np
E=np.zeros((1,11));E[0,10]=1.

def evaluate(A,J,DQ,L0,N,u,s,grad,hess,cap=None):
    a=np.asarray(grad,float).reshape(1,5)
    H=np.asarray(hess,float).reshape(5,5)
    u=np.asarray(u,float).reshape(5)
    C=E+a@J
    # J@L0=I, E@L0=0. Adapt the lift to the NEW tau-clock.
    L=L0-E.T@(C@L0)
    if np.linalg.norm(J@L-np.eye(5))>1e-7 or np.linalg.norm(C@L)>1e-7 or np.linalg.norm(C@N)>1e-7:
        raise RuntimeError('CLOCK_ADAPTED_LIFT_CONSTRAINT_FAILED')
    der=E@A+a@DQ+u.reshape(1,5)@H@J
    source=(der@L).ravel()
    control=(der@N).reshape(1,5)
    source_norm=float(np.linalg.norm(source));g_norm=float(np.linalg.norm(control))
    rank=int(g_norm>max(1e-11,1e-10*float(np.linalg.norm(der))))
    if rank:
        k=-control.T@source.reshape(1,5)/float((control@control.T).item())
        knorm=float(np.linalg.norm(k))
        residual=float(np.linalg.norm(source+(control@k).ravel()))
    else:
        k=np.zeros((5,5));knorm=None;residual=source_norm
    # Exact state-coordinate push-forward to tau=theta+f(q); includes Hessian.
    R=np.eye(11);R[10,:]=C.ravel()
    Rinv=np.linalg.inv(R)
    dotR=np.zeros((11,11))
    dotR[10,:]=(a@(DQ-J@A)+u.reshape(1,5)@H@J).ravel()
    Aprime=R@A@Rinv+dotR@Rinv
    covdef=float(np.linalg.norm(E@Aprime@R@L-der@L)+np.linalg.norm(E@Aprime@R@N-der@N))
    b0=float(np.linalg.norm(E@A@L0))
    gn=float(np.linalg.norm(a));hn=float(np.linalg.norm(H,ord=2))
    # Sharp enough conservative bound for any cap ||K||F<=cap, given E@A@E.T=0.
    norm_DQL=float(np.linalg.norm(DQ@L0,ord=2))
    norm_DQN=float(np.linalg.norm(DQ@N,ord=2))
    conservative=lambda m:max(0., b0-gn*norm_DQL-hn*float(np.linalg.norm(u))-float(m)*gn*norm_DQN)
    observed=lambda m:max(0.,source_norm-float(m)*g_norm)
    return dict(source=source,control=control,source_norm=source_norm,control_norm=g_norm,
         rank=rank,minimum_correction_norm=knorm,cancellation_residual=residual,
         covariance_defect=covdef,clock_rate=float(s+(a@u).item()),
         grad_norm=gn,hessian_norm=hn,baseline_source_norm=b0,
         conservative_cap_bound=conservative,exact_cap_residual=observed,
         norm_DQ_L=norm_DQL,norm_DQ_N=norm_DQN,
         inequality_slack=lambda m:observed(m)-conservative(m))

def direct_clock_fd(tangent,z,phase,omega,kappa,params,torque,mx,clockfun,h):
    """Independent FD of dot(tau)=dot(theta)+grad f(q) . Dq/dxi."""
    from clock_families import q_from_z
    eye=np.eye(11)
    def rate(zz):
        zz=np.asarray(zz,float)
        rhs=tangent.rhs_material_xi(zz,phase,omega,kappa,params,torque)
        qq=q_from_z(zz,mx)
        _,a,H=clockfun(qq)
        return float(rhs[10]+(a@(tangent.config_jacobian(zz,mx)@rhs)).item())
    return np.array([(rate(z+h*eye[j])-rate(z-h*eye[j]))/(2*h) for j in range(11)])
