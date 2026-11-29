# Q550 v18.55c — Intrinsic Bivector Decomposition & Gauge-Invariant Directional Transport Audit

This bundle authenticates the v18.54z Fix1 reconciled bivector source, the v18.55a oriented derivative results, the v18.55b frame-gauge audit, and the v18.54i Fix1 genealogy. It does not infer dynamics from projection identities.

## Object and geometry

With the authenticated exterior-square representation `a = ∂phase g10`, define the unit physical q-vector `u = q/||q||`; the antisymmetric matrix `A` for the 10D coefficient vector `a` is defined by `A_ij=a_ij/sqrt(2)` and `A_ji=-A_ij`. Then `b=-A @ u`, `a_parallel = wedge(u,b)` and `a_transverse = a-a_parallel`. The source definition implies `a_transverse=0` identically, up to numerical error. This is an algebraic consistency test, not newly discovered physical rank structure.

The normalized direction of b is defined only if its magnitude exceeds a threshold. Its 2-plane `span(u,b)` can be compared at different observed xi nodes using the *shared authenticated Cartesian 5D embedding*: the singular values of the 2x2 cross-Gram matrix produce principal angles between un-oriented planes. The oriented bivector cosine `a_i·a_j/(||a_i||||a_j||)` retains an orientation-sensitive distinction. Also record the cross-Gram scalar identities of `u_i,v_i,u_j,v_j`, with `v=b/||b||`.

## What is and is not gauge-invariant

One-node norms / wedge rank, the cross-time principal plane angles and cross-time oriented dot product are invariant under a **simultaneous global SO(5) rotation**. They are independent of an arbitrary moving-frame bookkeeping convention *as long as every vector is expressed in the common physical Cartesian embedding*. They are NOT invariant if one applies separate, physically inequivalent SO(4) rotations to the actual tensors at each node. No constitutive connection or material memory is certified.

## Run (on server)

```
cd /root/elab1/hysteresis
B=q550_intrinsic_bivector_decomposition_gauge_invariant_directional_transport_v18_55c_bundle
unzip -q "$B.zip"
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --preflight
PYTHON_BIN=python3.13 OPENBLAS_NUM_THREADS=1 bash "$B/scripts/run_on_server.sh" --require-parent
```

Outputs include CSVs, reports, four figures per branch, provenance manifests and a reproducible server sendback ZIP in the parent directory. No physical integration required, only authenticated archive read and source evaluation.
