# Decision rules (v18.54t)

1. The trace's clock derivative is a time-conversion candidate. A physical single-parameter explanation demands that the **same** alpha reduce clock, physical q, physical V and non-clock state residuals at many points, not only at the anchor.
2. A small clock-corrected defect only in one component is insufficient.
3. `alpha_physical` and `alpha_clock` disagreement is evidence against scalar reparametrization as an adequate explanation at that location.
4. Step-size refinement of the IVPs tests numerical convergence; it does not certify trace interpolation, phase matching, or genuine equation identity.
5. Prescribing `alpha_clock` from the future authenticated trajectory uses extra information: it is a diagnostic oracle clock, NOT an independently closed reduced equation.
6. Output classification remains TIME_REPARAMETRIZATION_DIAGNOSTIC_ONLY until a constitutive phase/clock law is derived and independently replayed.
