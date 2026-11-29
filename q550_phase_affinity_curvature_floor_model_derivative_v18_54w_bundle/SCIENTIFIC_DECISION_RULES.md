# Decision rules

- Affine *reconstructed phase* on sampled xi range: supported only if centered stencils, backward-only stencils, global secant residuals and multiple anchors agree within a quantified precision envelope.
- Nonzero curvature: must survive derivative-step scaling and interpolation method changes, while maintaining consistent sign/magnitude across anchors.
- Curvature inferred from subtraction at too-small h is numerical-floor limited. Do not fit a quadratic physical law to it.
- Numerical interpolation identity does not prove the **constitutive phase equation** is affine. Report source provenance and the recovery/fit strategy.
- No certificate of autonomous phase law, material memory, global recurrence, self-resonance or causality.
