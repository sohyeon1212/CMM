# Architecture decision records

Each record explains a design choice, its consequences, and when to revisit it.
Follow the amendment links for later changes. Records 0001–0004 document earlier
decisions retrospectively, so their dates indicate when the records were written.

| ADR | Decision | Reopen if |
|---|---|---|
| [0001](0001-solver-capability-gate.md) | A missing solver capability fails the run; it never silently downgrades the method | a substitution becomes scientifically equivalent |
| [0002](0002-reference-state-and-epsilon.md) | *Superseded by 0005.* `v_ref` came from E-Flux2/LAD; ε had no default | — |
| [0003](0003-full-coupling-not-partial.md) | Coupled sets come from the null space of S (full coupling), not the paper's partial coupling | O(*n*²) LPs become affordable |
| [0004](0004-no-synthesized-recommendations.md) | The publication report presents each method separately and proposes no strain | a validated ranking across methods exists |
| [0005](0005-imat-reference-and-per-reaction-epsilon.md) | `v_ref` is the mean of samples from one iMAT solution (rMTA discretisation), and ε is derived per reaction from the same samples; *sampled space amended by 0006* | a published reference implementation shows a different GPR pairing or sampling protocol |
| [0006](0006-imat-context-model-reference.md) | `v_ref` is sampled from the iMAT solution's context model (zero-flux reactions removed), and changed reactions outside it are dropped, as the authors' COBRA implementation does; *iMAT optimum amended by 0007* | a reference implementation or the papers specify a different space or a rule for choosing among iMAT optima |
| [0007](0007-max-active-imat-optimum.md) | the iMAT context model is built from the optimum with the most reactions carrying flux among those with the same iMAT score (`imat_optimum="max_active"`, default) | a reference implementation or the papers specify which iMAT optimum to use |

## Writing a new one

Copy the shape of an existing record: **Status · Context · Decision · Consequences · Source**.
Keep it under a page. A record explains a choice that a reasonable person would otherwise undo;
it is not a place for API documentation — that belongs in
[`docs/agent-reference.md`](../agent-reference.md).
