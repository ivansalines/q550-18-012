# v18.54t — Time reparametrization and clock-consistent trajectory closure

{
  "version": "v18.54t",
  "classification": "TIME_REPARAMETRIZATION_DIAGNOSTIC_ONLY",
  "cases": [
    "original__shared",
    "autonomous__autonomous"
  ],
  "n_derivative_rows": 202,
  "n_forward_rows": 1476,
  "n_ivps": 36,
  "max_clock_vs_physical_scalar_disagreement": 3.567664608183918e-09,
  "max_clock_scaled_nonclock_defect": 6.801962605999978e-09,
  "max_best_scalar_nonclock_defect": 6.529528549555209e-09,
  "max_clock_scaled_q_defect": 2.1452097742203408e-10,
  "max_clock_scaled_V_defect": 6.976275372989704e-10,
  "max_unit_clock_q_error": 0.14167819535952153,
  "max_trace_clock_q_error": 4.298060807681689e-12,
  "warning": "Trace clock derivative is extracted from the authenticated spline and thus is future trace information, not an autonomous clock prediction. Scalar factors are diagnostics, not new fitted model parameters. Phase reconstruction remains inherited from the authenticated parent.",
  "not_certified": [
    "Physical-time constitutive law",
    "Self-resonance",
    "Material memory",
    "Autonomous clock generation",
    "Unique reduced Lagrangian"
  ]
}
