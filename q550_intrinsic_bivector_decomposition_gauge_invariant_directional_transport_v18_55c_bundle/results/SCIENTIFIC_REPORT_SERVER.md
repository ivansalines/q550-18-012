# Q550 v18.55c — Intrinsic bivector geometry

Classification: `INTRINSIC_BIVECTOR_DECOMPOSITION_SHARED_EMBEDDING_GEOMETRY_DIAGNOSTIC_ONLY`

## Results
- original__shared: n=65; max wedge leakage 2.68412e-16; end oriented angle 18.4650015°; end principal angles [11.702883965189873, 14.38388314889338]°; integrated principal-angle path 6.25896666 rad.
- original__shared: n=129; max wedge leakage 2.68412e-16; end oriented angle 18.4650015°; end principal angles [11.702883965189873, 14.38388314889338]°; integrated principal-angle path 6.25914306 rad.
- original__shared: n=257; max wedge leakage 2.68412e-16; end oriented angle 18.4650015°; end principal angles [11.702883965189873, 14.38388314889338]°; integrated principal-angle path 6.25918713 rad.
- original__shared: n=513; max wedge leakage 2.86504e-16; end oriented angle 18.4650015°; end principal angles [11.702883965189873, 14.38388314889338]°; integrated principal-angle path 6.25919814 rad.
- autonomous__autonomous: n=65; max wedge leakage 3.49042e-16; end oriented angle 18.4652122°; end principal angles [11.701527586912272, 14.385252937695094]°; integrated principal-angle path 6.25899501 rad.
- autonomous__autonomous: n=129; max wedge leakage 3.49042e-16; end oriented angle 18.4652122°; end principal angles [11.701527586912272, 14.385252937695094]°; integrated principal-angle path 6.25917141 rad.
- autonomous__autonomous: n=257; max wedge leakage 3.49042e-16; end oriented angle 18.4652122°; end principal angles [11.701527586912272, 14.385252937695094]°; integrated principal-angle path 6.25921548 rad.
- autonomous__autonomous: n=513; max wedge leakage 3.49042e-16; end oriented angle 18.4652122°; end principal angles [11.701527586912272, 14.385252937695094]°; integrated principal-angle path 6.25922649 rad.

## Caveat
- The Lambda2(q-perp) leakage is forced to vanish by construction; not a physical discovery.
- Cross-time plane angles are invariant under one common global SO(5), not independent local SO(4) rotations on the measured tensors.
- Only the perpendicular forcing-response projection can be recovered from q wedge response; q-parallel component is algebraically invisible.
- Unoriented principal angles lose bivector orientation; report oriented cosines separately.
- No constitutive transport, material holonomy, memory, or autonomous phase law is identified.
