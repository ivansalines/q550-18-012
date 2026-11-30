# Q550 v18.55m — Scientific decision rules

1. **The eye's three gestures are a priori selected**, not post-hoc evidence of a material mechanism. Numerical tests must include both model-derived trajectories and the full 180-degree inherited observer family.
2. **Periodic director seam**: 0° ≡ 180°. A raw jump exceeding 150° with a shortest director step smaller than 5° is labeled `ANGULAR_0_180_SEAM`; it is **not** a separate observer branch switch.
3. **Global observer optimum exchange**: a shortest-step angular change above 25° is flagged; check the best/second **distinct local maxima** of the objective. The angle derivative is undefined across this chosen-optimizer exchange and MUST be masked, not plotted as a physical angular velocity.
4. The mathematical shape observable is `sqrt(lambda_min(G_theta)/lambda_max(G_theta))`. It is projection dependent and not a physical sphere radius or elastic deformation.
5. **Reconstruction checks**: G30 derived independently from G0, G15, G90 must match the authenticated data (Frobenius residual <1e-12). Parent v18.55l maximum and reference circularity must be reproduced within explicitly stated finite optimization tolerances.
6. A rapid change in the optimal angle can occur while the model-derived 5D-plane transport and internal frame rates vary smoothly. **Do not assign** this observer-optimum change to a physical posture discontinuity or a force.
7. **Sampling caveat**: 129, 257 and 513 use shared source nodes; agreement at those nodes is a consistency check, not independent numerical convergence. Event positions are sampled brackets, not physical bifurcation certificates.
8. A single periodic peak across 0/180 is not a pair of competing maxima. Do not use a duplicated periodic boundary to fake optimizer non-uniqueness.
9. No material stress, elasticity coefficient, minimum geometric energy, constitutive dynamics, repulsion, or causal transport of a minimum is identified by this audit.
10. Final classification: `OBSERVER_BRANCH_UNWRAPPING_AND_VISUAL_POSTURE_CAPTURE_DIAGNOSTIC_ONLY`.
