# v18.54s — Velocity integrability and trace discrepancy

Classification: diagnostic only.

{
  "version": "v18.54s",
  "classification": "CANONICAL_VELOCITY_AND_AUTHENTICATED_TRACE_DIAGNOSTIC_ONLY",
  "parent_r_version": "v18.54r",
  "physical_cases": [
    "original__shared",
    "autonomous__autonomous"
  ],
  "max_path_dependence": 7.643213683355024e-15,
  "max_direct_velocity_vs_integrated_JV": 1.557679625611797e-12,
  "max_trace_derivative_defect": 0.8111550302324699,
  "max_projected_trace_defect": 0.5679511225042502,
  "max_JV_curl_norm": 0.0,
  "max_forward_auth_q_error": 0.14167819535952153,
  "max_forward_auth_V_error": 0.06906585023573691,
  "warning": "This test compares with cubic-spline differentiated sampled traces and a phase reconstructed from authenticated inputs; numerical interpolation and phase-reconstruction errors are not independently separated. JV may be a linearized observable rather than a globally integrable velocity Jacobian.",
  "no_new_fits": true,
  "forward_IVPs_with_no_future_trace_corrections": true,
  "not_certified": [
    "Global 10D reduction",
    "Exact canonical velocity potential",
    "Model-equation discrepancy free of interpolation effects",
    "Constitutive Lagrangian",
    "Material memory or resonance"
  ]
}
