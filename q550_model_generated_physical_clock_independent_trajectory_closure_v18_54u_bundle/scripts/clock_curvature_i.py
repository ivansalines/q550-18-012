#!/usr/bin/env python3
"""Exact f(q), gradient, Hessian for globally C2-small and nonuniform controls.
The drive phase and physical xi parameterization are never changed.
No calculation here certifies a constitutive/material choice of clock.
"""
from __future__ import annotations
import numpy as np
from scipy.special import expit

def q_from_z(z,mx):
    z=np.asarray(z,float)
    a,b=np.exp(z[0]),np.exp(z[4])
    return np.array([a*np.cos(z[2]),a*np.sin(z[2]),b*np.cos(z[6]),b*np.sin(z[6]),np.sqrt(mx)*expit(z[8])])

def regular(family,epsilon,q,anchor):
    """Uniform derivative bounds ||grad f|| <= epsilon, ||H f||_2 <= epsilon globally.
    Returns value, 5-gradient, symmetric 5x5 Hessian.
    """
    q=np.asarray(q,float); d=q-np.asarray(anchor,float);e=float(epsilon)
    a=np.zeros(5); H=np.zeros((5,5)); f=0.
    if family=='affine_q1' or family=='affine_q5':
        k=0 if family.endswith('q1') else 4
        f=e*d[k];a[k]=e
    elif family in ('sin_q1_k2','sin_q5_k1'):
        k,nu=(0,2.) if family=='sin_q1_k2' else (4,1.)
        f=e*np.sin(nu*d[k])/nu**2
        a[k]=e*np.cos(nu*d[k])/nu;H[k,k]=-e*np.sin(nu*d[k])
    elif family=='tanh_q1':
        y=np.tanh(d[0]); t=1-y*y
        f=e*y;a[0]=e*t;H[0,0]=-2*e*y*t
    elif family=='rational_q5':
        y=d[4];w=1+y*y
        f=0.5*e*y*y/w;a[4]=e*y/w**2;H[4,4]=e*(1-3*y*y)/w**3
    elif family=='cross_sine_q1_q5':
        x,y=d[0],d[4]
        f=0.5*e*np.sin(x)*np.sin(y)
        a[0]=0.5*e*np.cos(x)*np.sin(y)
        a[4]=0.5*e*np.sin(x)*np.cos(y)
        H[0,0]=H[4,4]=-f
        H[0,4]=H[4,0]=0.5*e*np.cos(x)*np.cos(y)
    else:raise ValueError('UNKNOWN_REGULAR_FAMILY '+str(family))
    return float(f),a,H

def chirp(family,epsilon,q,anchor):
    """f_eps=eps^2*sin((q_i-anchor_i)/eps), C1 small, C2 NOT uniformly small."""
    k={'chirp_q1':0,'chirp_q5':4}[family]
    e=float(epsilon);v=(float(q[k])-float(anchor[k]))/e
    a=np.zeros(5);H=np.zeros((5,5))
    a[k]=e*np.cos(v);H[k,k]=-np.sin(v)
    return e*e*np.sin(v),a,H

def symmetric_hessian_to_cancel(u,source):
    """Construct symmetric H with H u=-source when u is nonzero."""
    u=np.asarray(u,float).ravel();v=-np.asarray(source,float).ravel()
    uu=float(u@u)
    if uu<1e-12:raise ValueError('ANCHOR_QDOT_ZERO')
    H=(np.outer(u,v)+np.outer(v,u))/uu - float(u@v)*np.outer(u,u)/uu**2
    assert np.linalg.norm(H@u-v)<1e-10
    return H

def gaussian_curvature_bump(q,anchor,H,width):
    """Localized adversary, f=0.5*d.T H d*exp(-|d|^2/width^2).
    As width -> 0: sup |grad f|=O(width), Hessian at anchor=H, hence NOT C2 small.
    """
    d=np.asarray(q,float)-np.asarray(anchor,float);w=float(width)
    if w<=0:raise ValueError('INVALID_BUMP_WIDTH')
    Hd=H@d; t=0.5*float(d@Hd); al=-2*d/w**2
    fac=np.exp(-float(d@d)/w**2)
    f=fac*t;a=fac*(Hd+t*al)
    He=fac*(H+np.outer(Hd,al)+np.outer(al,Hd)+t*(np.outer(al,al)-2*np.eye(5)/w**2))
    return float(f),a,0.5*(He+He.T)
