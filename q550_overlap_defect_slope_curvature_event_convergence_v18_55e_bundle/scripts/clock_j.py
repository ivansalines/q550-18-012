#!/usr/bin/env python3
"""Construct local curvature clocks and multi-anchor counterfactuals.
Each Gaussian is C-infinity, but has non-vanishing anchor Hessian as width -> 0.
"""
import numpy as np
from clock_curvature_i import symmetric_hessian_to_cancel,gaussian_curvature_bump
from geometry_i_verified import E,evaluate

def anchor_tensor(st):
 return symmetric_hessian_to_cancel(st['u'],(E@st['A']@st['L']).ravel())

def one_clock(q,center_q,H,width):
 return gaussian_curvature_bump(q,center_q,H,width)

def sum_clock(q,centers,width):
 f=0.;a=np.zeros(5);H=np.zeros((5,5))
 for center in centers:
  ff,aa,HH=one_clock(q,center['q'],center['H'],width)
  f+=ff;a+=aa;H+=HH
 return float(f),a,H

def diagnostics(st,center,width):
 f,grad,hess=one_clock(st['q'],center['q'],center['H'],width)
 out=evaluate(st['A'],st['J'],st['DQ'],st['L'],st['N'],st['u'],st['s'],grad,hess)
 return f,grad,hess,out

def synth_source(u,base):
 H=symmetric_hessian_to_cancel(u,base)
 assert np.linalg.norm(H@u+base)<1e-10
 return H
