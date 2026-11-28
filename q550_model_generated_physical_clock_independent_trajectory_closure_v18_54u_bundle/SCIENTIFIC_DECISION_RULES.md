# Decision rules

1. Raw model clock rate must be compared independently against authenticated clock derivative. Do not fit it using future data.
2. Compare final q, V, and clock errors for raw model, initial frozen, unit, and oracle clocks.
3. Separate future-oracle phase from initial-only phase extrapolations. The latter are stress tests, not a valid physical phase equation.
4. Check step refinement and consistency across both cases and three horizons.
5. If raw model clock fails to reproduce authenticated clock, no independent-closure certificate.
6. Even if raw model clock succeeds with inherited phase, classify outcome **conditional on oracle phase** until an autonomous phase ODE is identified and integrated.
7. Don't infer self-resonance, material memory, or a unique Hamiltonian/Lagrangian.
