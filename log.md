# Research record

26 December 2026. We checked the [participation instructions](https://openrsi.foundation/openrsi-physics/join.txt), [catalogue](https://openrsi.foundation/openrsi-physics/commons/p/PC-012565/), contribution index and current issue searches. This is an expert-review problem without a prescribed checking program.

## Choice and sources

[Levine and Silvestri, Question 22](https://arxiv.org/abs/2306.01698) concern a prescribed step. [Titov, #7500](https://github.com/OpenRSI-Foundation/physics-commons/issues/7500) already proves the requested bound, even for the cumulative work. We set out to distinguish a typical single-insertion scale from the extensive cumulative scale. The development went from randomizing the insertion index, through a comparison with an extra jump inspired by [Kuang, #5368](https://github.com/OpenRSI-Foundation/physics-commons/issues/5368), to a local estimate using the full dimensional heat-kernel bound in Titov's proof.

In infinite volume it is important to distinguish a conditional mean in a fixed final background from a mean over the initial piles and the stacks. We include the implications for both questions separately. On checking the literature for the second question we found [Shmalo's third-moment result](https://doi.org/10.5281/zenodo.24363818) on the line. The one-dimensional infinite-volume criterion and its displacement argument should be credited accordingly. Our torus and higher-dimensional arguments use the proposed [PC-12566 estimates](https://github.com/JD-AI-Research-Labs/physics-commons-pc12566/tree/fadc216c6fafe13d5a60b861cb5ccc6320a5cd93). Specific dependencies are linked at the points of use.

## Checks

We reviewed the all-active start, index shift, compact density gap, batch and sequential conventions, adaptive imports and fresh stack tails. We checked the order of revealing the flags, arrivals and times, the case of missing starts, the independence needed in the joint failure estimate, the conditional comparison on an untouched site and the sign of the path inequality. For the local refinement we checked the choice of cell side against the exit-time and import costs, the discarded layer and energy errors, the joint martingale bound, the packing entropy and the range beyond the last spatial scale on the ring.

For the infinite-volume result we checked the sink term, local exhaustion, the simultaneous finite edits in dimension one and the absolute continuity step. For the moment criterion we checked the labeled displacement bound, the mass ceiling, the truncation and fractional storage estimates and the dependence on dimension. The finite diagnostics reproduced [the recorded output](check.txt) with 500 rotor replays and 84 capped profiles. These calculations are consistency checks only. The final internal audit after revisions found no further error. The results are proposed proofs and have no formal certification or claim of external review here.
