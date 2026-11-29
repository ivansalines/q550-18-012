# Q550 v18.54y — Forcing phase origin and constitutive independence

The material RHS signature explicitly contains `phase`, with `D=theta1+theta2-phi0-phase`. This audit varies that external argument at fixed 11D states.

## original__shared
```json
{
  "case": "original__shared",
  "trace_nodes": 8961,
  "samples": 65,
  "omega": 0.8443579166352809,
  "kappa": 0.1666331385421536,
  "global_affine_slope": -0.8443579153911878,
  "phase_affine_max": 4.1091929858794174e-10,
  "maximum_original_source_residual": 1.3817812837076597,
  "maximum_forcing_phase_counterfactual_residual": 1.3878773961467572,
  "minimum_phase_sensitivity_norm": 1.9273432372872141,
  "median_phase_sensitivity_norm": 2.039116346099967
}
```
## autonomous__autonomous
```json
{
  "case": "autonomous__autonomous",
  "trace_nodes": 8961,
  "samples": 65,
  "omega": 0.8443579166503944,
  "kappa": 0.16659961041764054,
  "global_affine_slope": -0.8443579153912913,
  "phase_affine_max": 4.1594372390818535e-10,
  "maximum_original_source_residual": 1.3820648192635487,
  "maximum_forcing_phase_counterfactual_residual": 1.388019091659392,
  "minimum_phase_sensitivity_norm": 1.927008775609557,
  "median_phase_sensitivity_norm": 2.0386320288261346
}
```
**Classification:** `EXPLICIT_EXTERNAL_PHASE_FORCING_AND_CONSTITUTIVE_NONINDEPENDENCE_DIAGNOSTIC`

This is a source and protocol attribution, not an autonomous phase certificate.
