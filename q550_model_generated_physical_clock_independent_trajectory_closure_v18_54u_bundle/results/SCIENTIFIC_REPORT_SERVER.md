# Q550 v18.54u — Model-clock and phase-source discrimination

{
  "version": "v18.54u",
  "classification": "MODEL_CLOCK_AND_PHASE_SOURCE_DISCRIMINATION_DIAGNOSTIC_ONLY",
  "cases": [
    "original__shared",
    "autonomous__autonomous"
  ],
  "n_model_rate_rows": 202,
  "n_ivps": 108,
  "n_trajectory_rows": 4428,
  "max_model_clock_vs_trace_rate_mismatch": 2.53057375054766e-09,
  "max_raw_model_physical_10d_derivative_defect": 7.428997782721052e-09,
  "max_trace_scaling_10d_derivative_defect": 6.8019625955547884e-09,
  "max_endpoint_errors_by_mode": {
    "fixed_initial_phase__raw_model": {
      "max_q_error": 0.0008882434552829602,
      "max_clock_error": 1.1919288127160144e-05
    },
    "inherited_oracle_phase__initial_rate_constant": {
      "max_q_error": 0.0001634976852443681,
      "max_clock_error": 0.00019604836384345958
    },
    "inherited_oracle_phase__raw_model": {
      "max_q_error": 5.257351586495004e-10,
      "max_clock_error": 6.302478539055301e-10
    },
    "inherited_oracle_phase__trace_clock_oracle": {
      "max_q_error": 4.298060807681689e-12,
      "max_clock_error": 5.3290705182007514e-14
    },
    "inherited_oracle_phase__unit_rate": {
      "max_q_error": 0.14167819535950305,
      "max_clock_error": 0.16997566679235732
    },
    "initial_tangent_phase__raw_model": {
      "max_q_error": 5.257391180453128e-10,
      "max_clock_error": 6.302478539055301e-10
    }
  },
  "model_clock_origin": "Direct unnormalized rhs_material_xi state component 10, integrated along IVP, never traced forward.",
  "phase_source_limitation": "Future phase(c[phase](xi)) still derives from authenticated phase reconstruction in inherited_oracle_phase. Initial-tangent and fixed-phase alternatives use only initial phase data but are diagnostic extrapolations, not authenticated phase ODEs.",
  "no_certificate": [
    "model-constitutive physical-time law",
    "independent full physical trajectory closure",
    "genuine model-generated phase",
    "resonance",
    "material memory"
  ]
}
