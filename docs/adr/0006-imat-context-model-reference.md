# ADR-0006 — `v_ref` is sampled from the iMAT context model, as the authors' implementation does

**Status:** Accepted · 2026-12-01 · amends [ADR-0005](0005-imat-reference-and-per-reaction-epsilon.md)
(its sampled space; the discretisation, iMAT MILP, sampler and ε rule stand).
Amended by [ADR-0007](0007-max-active-imat-optimum.md): the iMAT solution is now the max-active
optimum by default.

## Context

ADR-0005 sampled the full model with only the reactions iMAT matched held to their solved
pattern: a matched high reaction kept |v| ≥ ε, a matched low one was fixed at 0, and every
moderate or unmatched reaction stayed free. Yizhak et al.'s wording ("the space consistent with
the activity/inactivity pattern of one of the optimal iMAT solutions") allows that reading.

The authors' own implementation reads it differently. In the COBRA Toolbox (read for
behaviour only), `iMAT.m` returns the context model of its single MILP solution — every
reaction whose flux in that solution is below `tol` (1e-8) is removed, whatever its expression
class, and the others keep the model's bounds — and the rMTA tutorial samples that model and
sets the direction of every changed reaction absent from it to 0 (`rxnFBS(rxnInactive) = 0`).
Neither supplementary direction map of Valcárcel et al. (2019) holds a changed reaction with
zero reference flux.

On the Recon1 prostate-cancer reproduction the context-model construction, from CMM's own iMAT
solution, brought the uptakes in v_ref to about half their caps (the regime of the paper's
Vref, where the full-model space piles samples at the caps), and raised the agreement of ε
with the paper's on shared reactions from about 0.6 to 0.84–0.89 (Spearman).

## Decision

- `cmm.features.imat_reference_state` fixes every reaction with |v| < 1e-8 in the iMAT
  solution to 0 (`CONTEXT_FLUX_TOLERANCE`), leaves all other reactions at the model's bounds,
  and samples and averages as before (2,000 seeded single-chain OptGP samples, thinning 500).
  `IMATReferenceState.outside_context` names the removed reactions; provenance records
  `sampled_space = "imat_context_model"`.
- `cmm.omics.drop_outside_context` sets every changed reaction outside the context model to
  unchanged. SC-02 and the GUI's Revert tab apply it right after `reaction_directions`, before
  the top-N cut, and SC-02 records `n_dropped_outside_context`.
- The iMAT solution used is the one the solver returns, as in COBRA.

## Consequences

- The context model is the nonzero set of one iMAT optimum. Optima with the same iMAT score can
  differ widely in how many moderate reactions they use (about 650 to 1,490 on Recon1 for the
  prostate-cancer classes), so v_ref, ε and the changed set depend on the optimum returned more
  than under ADR-0005. This is the papers' procedure; it is stated, not corrected.
- Changed sets shrink: requested changes on reactions the source does not use are dropped
  rather than kept as unreachable targets. Blocked reactions are always among them.
- The three differences listed in ADR-0005 (`reference_state_deviations`) are unchanged.

## Source

COBRA Toolbox `src/dataIntegration/transcriptomics/iMAT/iMAT.m`, `COBRA.tutorials`
`analysis/rMTA/tutorial_rMTA.m` (behaviour only, per `docs/dev/clean-room-policy.md`); Valcárcel et
al. 2019, Supplementary Data 2 and 4; reproduction notes in the project's preprocessing notes
(Recon1 PC, Steps 14–16).
