# v18.55e — Overlap Defect, Slope, Curvature & Event Convergence

Classification: `OVERLAP_DEFECT_GEOMETRIC_EVENT_NUMERICAL_DIAGNOSTIC_ONLY`

## Per-grid summaries

- original__shared N=129: max normalized defect=0.0042490856; peaks=4; small minima=2; swaps=0
- original__shared N=257: max normalized defect=0.0042814885; peaks=5; small minima=2; swaps=0
- original__shared N=513: max normalized defect=0.0042840746; peaks=5; small minima=2; swaps=0
- autonomous__autonomous N=129: max normalized defect=0.0042529933; peaks=4; small minima=2; swaps=0
- autonomous__autonomous N=257: max normalized defect=0.0042845896; peaks=5; small minima=2; swaps=0
- autonomous__autonomous N=513: max normalized defect=0.0042871804; peaks=5; small minima=2; swaps=0

## Limitations
- The SVD shared-node overlap is not a material acceleration, impulse or constitutive connection.
- Overlap defect shrinks with grid step: compare h-normalized profiles and fixed physical smoothing lengths.
- Principal-vector continuation and event detection conventions may affect apparent peaks.
- Smoothing is a controlled measurement operator; curvature extrema must survive changes in sigma and grid.
- An event near a small-channel minimum is an association, not causation.
