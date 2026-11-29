# Q550 v18.55i — Projected Silhouette Gait & Oloid-Like Kinematic Analogy Audit

**Classification:** `PROJECTED_SILHOUETTE_GAIT_OLOID_LIKE_KINEMATIC_ANALOGY_NUMERICAL_DIAGNOSTIC_ONLY`

## Scientific result is bounded by representation

All observed silhouettes are projections of the **one** physical-source-derived 5D moving plane. No contact plane or rolling constraint is supplied. The static 2-circle oloid reference is **not a trajectory benchmark**.

## Main summaries

- original__shared tilt_00deg: 2 anisotropy peaks; locations=[16.5, 20.3125]; 129/257 matched 4/4 fine-event comparisons
- original__shared tilt_15deg: 2 anisotropy peaks; locations=[16.46875, 20.328125]; 129/257 matched 4/4 fine-event comparisons
- original__shared tilt_30deg: 2 anisotropy peaks; locations=[16.421875, 20.34375]; 129/257 matched 4/4 fine-event comparisons
- original__shared tilt_90deg: 1 anisotropy peaks; locations=[18.359375]; 129/257 matched 2/2 fine-event comparisons
- autonomous__autonomous tilt_00deg: 2 anisotropy peaks; locations=[16.5, 20.3125]; 129/257 matched 4/4 fine-event comparisons
- autonomous__autonomous tilt_15deg: 2 anisotropy peaks; locations=[16.46875, 20.328125]; 129/257 matched 4/4 fine-event comparisons
- autonomous__autonomous tilt_30deg: 2 anisotropy peaks; locations=[16.421875, 20.34375]; 129/257 matched 4/4 fine-event comparisons
- autonomous__autonomous tilt_90deg: 1 anisotropy peaks; locations=[18.359375]; 129/257 matched 2/2 fine-event comparisons

## Identity and projection controls

- Local SO(2) redefinitions and matched global SO(5) rotations preserve projected Gram spectra. Synthetic controls passed.
- Different 5D planes can have identical 2D projected ellipses. Synthetic alias control passed.
- Oloid shape, contact progression, and no-slip gait were **not** reconstructed from Q550 model observables.

## Reference geometry

- Oloid defined using two perpendicular congruent circles; see Dirnboeck & Stachel (1997) and Kuleshov et al. (2011).
- The reference figure is STATIC and only illustrates construction; it is not used as a fit target.
