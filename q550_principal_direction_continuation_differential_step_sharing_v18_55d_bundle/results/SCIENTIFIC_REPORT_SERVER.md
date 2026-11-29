# Q550 v18.55d — Principal Direction Continuation and Differential Step Sharing

Classification: `PRINCIPAL_DIRECTION_CONTINUATION_SHARED_EMBEDDING_DIAGNOSTIC_ONLY`

## Grid summaries
- original__shared 65 nodes: ratio med=26.081, range=[21.4497,40.4798]; swaps=0; min singular gap=0.00445438; min continuation overlap=0.9999342329044784
- original__shared 129 nodes: ratio med=26.0907, range=[21.4277,40.4581]; swaps=0; min singular gap=0.00105679; min continuation overlap=0.9999834020092703
- original__shared 257 nodes: ratio med=26.081, range=[21.4229,40.5102]; swaps=0; min singular gap=0.00023704; min continuation overlap=0.9999958188588585
- original__shared 513 nodes: ratio med=26.0753, range=[21.422,40.523]; swaps=0; min singular gap=4.68134e-05; min continuation overlap=0.9999989540833513
- autonomous__autonomous 65 nodes: ratio med=26.0752, range=[21.4496,40.4858]; swaps=0; min singular gap=0.0044545; min continuation overlap=0.9999341733003682
- autonomous__autonomous 129 nodes: ratio med=26.0965, range=[21.4273,40.4668]; swaps=0; min singular gap=0.00105682; min continuation overlap=0.9999833867450401
- autonomous__autonomous 257 nodes: ratio med=26.0752, range=[21.4223,40.5176]; swaps=0; min singular gap=0.000237046; min continuation overlap=0.9999958158304856
- autonomous__autonomous 513 nodes: ratio med=26.0695, range=[21.4214,40.5297]; swaps=0; min singular gap=4.68145e-05; min continuation overlap=0.999998953325095

## Limitations
- Principal directions are instantaneous SVD axes of cross-time planes, not identified persistent material axes.
- A singular-value gap close to zero makes principal-vector continuation unstable.
- Overlap-based continuation is a diagnostic label tracking convention, not a model-derived connection.
- q and b normal-rate contributions are geometric diagnostics, not unique physical force partitions.
- Under a common global SO(5) all reported scalar angles are invariant; local independent rotations are not.
- No material memory or constitutive transport identified.
