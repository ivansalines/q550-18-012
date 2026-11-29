# Scientific decision rules — v18.54v

1. Distinguish raw material clock generation from phase-source autonomy.
2. Judge phase policies on each horizon independently, never use one short-horizon success as a global claim.
3. Compare endpoint errors in q, V, phase, and refinement sensitivity; a close q alone is insufficient.
4. `oracle_future_phase` explicitly consults the authenticated future and cannot be an independent prediction.
5. `past_tangent` and `past_quadratic` use reconstructed phase at xi0 and **past** xi only; they still depend on historical reconstruction and are not model-generated phase laws.
6. A successful high-horizon fit does not imply self resonance or material memory.
7. Log failures rather than silently omit failed IVPs.
