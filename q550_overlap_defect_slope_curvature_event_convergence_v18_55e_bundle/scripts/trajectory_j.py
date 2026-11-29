#!/usr/bin/env python3
"""Read physical interpolated Q550 trajectories from authenticated ancestry only.
No IVPs are solved. xi is the physical integration clock used in h-r1.
"""
from scipy.interpolate import CubicSpline
import numpy as np
from clock_curvature_i import q_from_z
from geometry_i_verified import E

class PhysicalData:
 def __init__(self,p,xi_start=13.05,xi_end=25.6):
  self.p=p;self.xi_start=xi_start;self.xi_end=xi_end
  self.tangent=p['tangent'];self.zmod=p['zmod'];self.torque=p['torque'];self.d=p['d'];self.params=p['zmod'].CFG['parameters'];self.mx=float(self.params['m_x'])
  self.cases={}
  for name,(t,z,_,src) in p['traces'].items():
   phase,omega,diag=self.zmod.phase_and_source(name,t,z,src,self.torque)
   if diag['max_source_10d_fit_error']>1e-6:raise RuntimeError('PHASE_FIT_INCONSISTENT '+name)
   self.cases[name]=dict(t=t,cs=CubicSpline(t,z,axis=0,extrapolate=False),phase=phase,omega=omega,
     kappa=float(self.zmod.CFG['kappa_rules'][name.split('__')[1]]))
  self.cache={}
 def get(self,name,xi):
  t=float(xi)
  if not (self.xi_start-1e-10<=t<=self.xi_end+1e-10):raise RuntimeError('FORMAL_CLOCK_CONTINUATION_EXCLUDED')
  key=(name,round(t,11))
  if key in self.cache:return self.cache[key]
  c=self.cases[name];z=np.asarray(c['cs'](t),float);phase=float(c['phase'](t));omega=c['omega'];kappa=c['kappa']
  rhs=self.tangent.rhs_material_xi(z,phase,omega,kappa,self.params,self.torque)
  A=self.tangent.jacobian_11d(z,phase,omega,kappa,self.params,self.torque)
  J=self.tangent.config_jacobian(z,self.mx)
  DV=self.tangent.physical_velocity_jacobian(z,self.mx)
  s=float(rhs[10]);u=np.asarray(J@rhs,float).ravel();V=u/s
  DQ=s*DV+np.outer(V,(E@A).ravel())
  L=self.d.lift_at(z,phase,omega,kappa,self.params,self.torque,self.tangent,self.p['bgeom'],self.p['vgeom'],'cartesian')
  _,sing,Vt=np.linalg.svd(np.vstack([J,E]),full_matrices=True);N=Vt[6:].T
  if sing[-1]<1e-9 or N.shape!=(11,5):raise RuntimeError('CONSTRAINT_RANK_FAILURE')
  if np.linalg.norm(J@L-np.eye(5))+np.linalg.norm(E@L)+np.linalg.norm(J@N)+np.linalg.norm(E@N)>2e-8:
   raise RuntimeError('LIFT_AND_VERTICAL_CONSTRAINT_FAILURE')
  if abs(float((E@A@E.T).item()))>1e-9:raise RuntimeError('UNSUPPORTED_EXPLICIT_CLOCK_FEEDBACK')
  item=dict(case=name,xi=t,z=z,q=q_from_z(z,self.mx),rhs=rhs,A=A,J=J,DQ=DQ,L=L,N=N,u=u,s=s)
  self.cache[key]=item
  return item
