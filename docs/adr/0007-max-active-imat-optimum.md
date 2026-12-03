# ADR-0007 — the iMAT context model is built from the max-active optimum

**Status:** Accepted · 2026-12-03 · amends [ADR-0006](0006-imat-context-model-reference.md)
(its last decision: the iMAT solution used; the context model, sampler, ε rule and the drop of
changed reactions outside the context model stand).

## Context

Under ADR-0006 the context model is the nonzero set of the one iMAT optimum the solver returns.
iMAT's optimum is rarely unique, and optima with the same score differ widely in how many
moderate reactions carry flux, so the context model, v_ref, ε and the changed set depended on
the solver's search path rather than on the problem.

Measured on the two Recon1 reproductions of Valcárcel et al. (2019), with CMM's own gene
classes and the iMAT score fixed at its optimum:

- Alzheimer's disease (score 586): the returned optimum's context model had 1,118 reactions;
  the optimum with the most reactions carrying flux has 2,075. The paper's AD Vref has 2,077
  nonzero reactions, 2,048 of them in the max-active context model. Of the 367 labelled
  changed reactions, 234 stay inside it (224 of them in the paper's 250), against 151 with the
  returned optimum. With the returned optimum no gene passed the rTS sign gate (wTS < 0); on
  the paper's own inputs CMM's scoring passes 11 of the paper's 13 gated genes.
- Prostate cancer: 750 (returned) against a range of about 650–1,490; the paper's Vref has
  1,432.

## Decision

- `cmm.omics.imat(optimum="max_active")` is the default. After the iMAT MILP it solves a second
  MILP: the iMAT score is held at its optimum, each reaction gets one binary per direction that
  can only be 1 when |v| ≥ `MAX_ACTIVE_FLUX` (0.01) that way, and their sum is maximised. The
  activity pattern and fluxes are read from that solution; provenance records `optimum`,
  `max_active_flux` and `n_reactions_carrying_flux_max_active`.
- `optimum="returned"` keeps ADR-0006's behaviour.
- `imat_reference_state(optimum=...)` and `TransformationWorkflowConfig.imat_optimum` (default
  `"max_active"`) pass the choice through; SC-02 records `imat_optimum` and the report states it.
  The GUI's Revert tab uses the default.

## Consequences

- The choice among iMAT optima is a property of the problem, not of the solver: two solvers
  that both prove optimality return context models of the same size (the set itself can still
  differ when several max-active optima exist).
- The context model is the largest one consistent with an optimal iMAT pattern; on both
  reproductions it matches the published reference in size.
- One more MILP per reference state (25–80 s on Recon1 with Gurobi).
- This step is not in the COBRA Toolbox, which uses the returned optimum; it is CMM's rule for
  a choice the papers leave open, and is stated as such.

## Source

Reproduction notes in the project's preprocessing notes (Recon1 AD, Steps 5–6; Recon1 PC,
Step 16). No code was taken from any other implementation.
