---
id: SC-02
title: Transformation target discovery
goal: Find knockouts that move a source metabolic state toward a target state
when_to_use:
  - "what should I knock out to make the diseased state look like the healthy one"
  - "which perturbation explains the difference between these two expression profiles"
  - "rank drug targets that revert a metabolic phenotype"
  - "find the gene whose deletion turns state A into state B"
role: complete study
requires:
  model: "path to the exact COBRA model"
  source_expression: "expression for the state to move AWAY from"
  target_expression: "expression for the state to move TOWARD"
  condition: "explicit medium, substrate uptake, oxygen/aeration bounds, and other changed bounds"
optional_inputs_from:
  - "a resolved biological condition from an omics comparison"
solver:
  canonical_workflow: "MIQP for MTA and rMTA; there is no LP or QP substitute"
renderer: "nature-r, the same R/ggplot2 path SC-01 uses; PNG/SVG/PDF figures plus linked and self-contained HTML"
steps: [preflight, reference, direction, candidates, transformation, validation]
completion_gate: "validate_transformation_run; a rendered page is not a finished run"
runtime: "minutes on a core model; hours on a genome-scale model, and about 3x that for rMTA"
---

# SC-02 — Transformation target discovery

## Objective

Given expression for two metabolic states, rank the single knockouts most likely to move the
first state toward the second. This is the inverse of SC-01: instead of pushing flux toward a
product, it asks which intervention reproduces an observed difference.

The methods are published:

- **MTA** — Yizhak K, Gabay O, Cohen H, Ruppin E (2013) *Nat Commun* **4**:2632. One MIQP per
  candidate, ranked by their Equation 10 transformation score.
- **rMTA** — Valcárcel LV *et al.* (2019) *Bioinformatics* **35**(21):4350–4355. Three solves
  per candidate — best case, MOMA, and the direction reversed for the worst case — combined by
  their Equation 9 so a candidate that scores well *whichever way it is pushed* is demoted.

Neither originates in CMM. Cite them for any reported ranking.

## Source and target are not interchangeable

**The single most consequential input is which file is which.** Nothing in the model can
detect a swap, and the same pair answers two different questions:

| source | target | the question being asked |
|---|---|---|
| wild type | knockout | which perturbation turns wild type into the knockout? |
| disease | healthy | which perturbation reverts the disease? |

A run with the two exchanged is not a worse answer to the intended question — it is a correct
answer to a different one. Confirm the direction with the user; do not infer it from file
names.

## Canonical execution boundary

```bash
cmm transformation-targets --config CONFIG
```

```python
from cmm.workflows.transformation import (
    TransformationWorkflowConfig,
    TransformationWorkflowResult,
    run_transformation_target_discovery,
)
```

The workflow composes existing CMM services and adds no new numerical method. Use the
individual functions directly only when the user narrows the request to one of them.

## Steps

### 1 — Preflight

The model must be an SBML file (`.xml`, `.sbml`, optionally gzipped); it is archived byte for
byte and replayed with the SBML reader. A COBRApy JSON or MATLAB model is refused before
anything runs; convert it first with `cobra.io.write_sbml_model`.

Checks the expression files parse, how many replicates each state has, what fraction of the
model's genes the data covers, that the model grows under the requested condition, and that
the solver can run MIQP.

Every numeric column after the gene id is one sample; preflight lists them per file and warns
about ignored text columns and identifier-like integer columns. Both expression files are on one
declared scale, `expression_scale="linear"` (default;
finite, non-negative) or `"log2"`. Inspect the files and set it. Negative values or a range of
about 0–20 mean log2. A linear-declared file with negative values is rejected. Preflight also
warns (`source_expression_scale` / `target_expression_scale`) when a linear-declared file never
exceeds 20, which looks like log2 and would be logged twice, or when a log2-declared file
exceeds 32. The report lists every preflight warning in its Setup section.

**The MIQP gate is a stop.** `rmta_continuous` is a QP heuristic and explicitly not published
rMTA; it must never stand in for a method the solver cannot run. Report the method as
unavailable instead.

### 2 — Reference state (v_ref)

As in the papers ([ADR-0005](../adr/0005-imat-reference-and-per-reaction-epsilon.md)):

1. **Discretise.** Source expression on the log2 scale (`log2(x + 1)` for a linear file) is
   restricted to the model's measured genes. In each sample a gene is high above
   mean + `imat_delta`·SD and low below mean − `imat_delta`·SD; it keeps a class only when
   `imat_beta` (default 100%) of the samples agree. This is Valcárcel et al.'s rule. They chose
   δ per data set (0.3 Alzheimer's, 0.7 prostate cancer), so `imat_delta` has no default.
   Classes are in `02_reference/gene_expression_states.csv`.
2. **iMAT.** The genes map to reaction classes through the GPR (AND = min, OR = max). The iMAT
   MILP (Shlomi et al. 2008, ε = 1, no growth objective, solved through `imatpy`) finds one
   activity pattern that matches as many high and low reactions as possible.
3. **Sample.** The context model of that solution is sampled, as the authors' COBRA
   implementation does (ADR-0006): every reaction with |v| < 1e-8 in the iMAT solution is
   fixed at 0, whatever its class, and every other reaction keeps the model's bounds. Changed
   reactions outside the context model are later set to unchanged (`n_dropped_outside_context`).
   The context model is the one optimum the solver returned; equally scored optima can use very
   different numbers of moderate reactions. v_ref is the mean of
   `reference_samples` (2,000) seeded OptGP samples, `reference_thinning` (500) steps apart.
   The pattern, the bounds it imposed, and v_ref are in
   `02_reference/imat_reference_pattern.csv`.

Everything downstream is measured against v_ref: the sign flip that puts expression labels
into flux-value space, the MIQP's success thresholds `v_ref ± ε`, and the denominator of the
transformation score.

> **Three differences from the published runs remain**, and the report states them
> (`reference_state_deviations`):
> - The GPR pairing is the reverse of the iMAT paper's Methods wording.
> - COBRApy builds its own warm-up points where optGpSampler used 5,000.
> - Sampling runs on one seeded chain.
>
> Using one of iMAT's optima, whichever the solver returns, is the papers' own procedure; the
> pattern used is written out so it can be inspected.
>
> Preflight warns (`imat_pattern`) when iMAT matches no reaction, which means δ classed every
> gene moderate.

### 3 — Direction map

Compares the two states gene by gene, resolves the result through each reaction's GPR (AND
requires all subunits, OR at least one, mixed evidence yields unchanged), and converts it to a
desired direction of flux change using the sign of v_ref.

A linear file is transformed with `log2(value + 1)` per replicate before the comparison; a
log2 file is compared as given. Fold-change thresholds therefore apply in log2 space either
way. The transforms and pseudocount are recorded in provenance.

**With replicates, use the t-test.** That is what Yizhak et al. specify, and CMM implements it
as `gene_directions_from_replicates`. Valcárcel et al. (rMTA) used limma's moderated t-test in
every data set; `significance="limma"` runs it through the Bioconductor package
(`gene_directions_limma`, which needs `Rscript` with `limma`). With few replicates the two
tests can pass very different gene sets: on GSE75193 (3 vs 3) a BH-adjusted P < 0.05 passes
83 of 11,497 array genes under limma and none under the ordinary t-test. limma's variance prior
comes from every row it is given, so supply the whole measured gene set to reproduce a
whole-array analysis. Fall back to a fold-change cut only when the data has one measurement
per gene, and say so.

With `transcript_separator` set, identical transcript rows of one gene are tested once, so a
gene-level value repeated per transcript is not counted as several tests.

The changed set is then cut to the most differentially expressed reactions. Yizhak et al. keep
the top 100–200 after a raw P < 0.05 t-test. Valcárcel et al. instead tune the P, FDR or B
filter per data set "to obtain around 100–200 altered reactions". The target is the count, not
a particular filter. `p_adjust="fdr_bh"` gives their FDR filter; with limma,
`min_b_statistic` gives their B-statistic filter (Alzheimer's: B > 4.25 with
`min_abs_log2fc=0.263`). For matched samples (the same donor on both sides), limma's
`paired=True` fits `~pair + group`, pairing columns by position. Neither paper uses a paired
design, so a paired run is a disclosed deviation. Because FDR adjustment is monotone in P,
it changes a top-N set only when fewer genes pass than N. With many replicates, also set
`min_abs_log2fc` (Valcárcel et al.'s 20% is 0.263), or the P-ranked set fills with changes too
small to matter.

**RNA-seq: two files per state.** CMM does not detect the platform; the run states it. A
microarray (or already normalised log2) study gives one expression file per state and uses
`significance="limma"` (or `"ttest"`). An RNA-seq study gives a length-normalised table (TPM or
FPKM) per state as the expression file, because iMAT classes genes against others in the same
sample, *and* the raw integer read counts of the same samples as `source_counts_path` /
`target_counts_path` with `significance="limma_voom"`: limma's linear model assumes
normalised, roughly homoscedastic log values, which voom supplies from counts (TMM
normalisation, log2 CPM, precision weights). Running plain limma on log2 TPM discards the
count-dependent variance, and TPM cannot be converted back to counts. Neither paper used
RNA-seq, so a voom run is a disclosed adaptation of the published test.

The cut is not cosmetic: every changed reaction adds one binary variable to the MIQP, so on a
genome-scale model it decides whether the run finishes. The run checks the **actual** changed
count (`changed_set_size` in preflight, `changed_set_in_published_range` in the summary), and
the report warns when it is outside 100–200.

### ε — per reaction, sampled

With `epsilon="per_reaction"` (default), each changed reaction's threshold is the change that a
one-sided t-test over the 2,000 samples behind v_ref calls significant, with a minimum of
0.001. This is Yizhak et al.'s per-reaction rule, applied to the same iMAT-pattern samples the
papers use. The thresholds are in `05_transformation/reaction_epsilons.csv`. A numeric
`epsilon` is still accepted.

### 4 — Candidate universe

Dead-end reactions out, essential reactions out (the paper: growth reduced by more than 80%),
then one member per coupled set.

**The candidate count is the denominator of any "ranked in the top *N*%" statement,** so how
it was built belongs in the report. A linear pathway's three reactions are one intervention;
counting them separately inflates the denominator.

Coupled sets are defined on reactions and therefore apply to a reaction-level run. A
gene-level run deduplicates genes that block the same reaction signature, as SC-01's
single-knockout screen already does. Signatures include every reaction blocked by the gene,
including reactions excluded as individual candidates. Essentiality is tested for the full
gene deletion, including joint loss of otherwise nonessential pathways. The construction
metadata preserves all equivalent gene ids under `represented_genes`.

> CMM computes **full** coupling from the null space of S, not the paper's **partial**
> coupling, which needs O(*n*²) linear programmes. Full coupling is stronger, so the grouping
> is conservative — it can split one of the paper's sets but never merge two, which means the
> candidate count it yields is an upper bound on theirs.

The null space always uses the full model. Filtering knockout candidates does not remove
those reactions from the network used to determine coupling.

**Transcript-level models.** Recon1 and Recon3D list each transcript as its own gene
(`<entrez>.<n>`) and join isoforms with OR, so knocking out one transcript usually blocks
nothing and the gene is never tested. On Recon3D 3.01, per-transcript enumeration leaves 983
effective knockouts and drops 76 Entrez genes that block reactions only when all their
transcripts go, while another 117 block more as a whole than through any transcript.
`transcript_separator="."` knocks out every transcript of a gene together — the published
rMTA's gene count (COBRA `SeparateTranscript`) — in candidate construction, the ranking, the
MOMA baseline and the mechanism stage alike; candidate ids are then gene ids. Set it whenever
the model's gene ids carry a transcript suffix.

### 5 — Transformation search

One optimisation per candidate, ranked by the published transformation score. rMTA also
reports its three components (`bTS`, `mTS`, `wTS`) per candidate, because Equation 9's branch
depends on their signs and a reader cannot reconstruct it from `rTS` alone.

**Check the tie structure before quoting a top-*k*.** Ties are broken on target id, so a slice
taken inside a tie block is alphabetical rather than meaningful. The ranking's metadata carries
`n_distinct_scores` and `largest_tie_block`.

### 6 — Validation

**Score decomposition (rMTA, every run).** Equation 9 returns `rTS = mTS` unless the
amplification branch fires (`bTS > 0`, `mTS > 0`, `wTS < 0`), where it returns
`mTS·k·(bTS − wTS)`. `score_decomposition.csv` records each candidate's branch and its rank
under `rTS` and under `mTS` alone, computed from the ranking with no extra solve, so it shows
how much of the ordering is the MOMA component. `00_summary.json` carries `n_amplified`,
`spearman_rTS_vs_mTS`, `n_distinct_scores` and `largest_tie_block` under `ranking_structure`.
Because `k` makes `rTS` discontinuous at the branch, scores are not comparable across runs;
compare ranks and branch membership.

**The external MOMA baseline (optional, off by default).** Yizhak et al. compare MTA against
MOMA and report it as *markedly inferior*. `validation.run_moma_baseline=True` reproduces that
comparison at one QP per candidate: the target expression is put through the same
discretisation, iMAT and sampling as v_ref (one more iMAT solve and sampling run), and each knockout is ranked by how close MOMA brings it to that flux state. It is a
cross-check and negative control, not a superiority claim; run it when the comparison itself is
being reported, and for MTA, which has no internal decomposition.

Unsuccessful MOMA solves remain in the baseline CSV with their solver `status` and a `-inf`
sentinel score, after all successful solves. They are listed in the report and excluded from
the rank-comparison figure; an infeasible deletion is a recorded outcome, not a valid score.

**Epsilon sensitivity, when configured.** Both source papers report how the ranking moves
across ε. The sweep re-ranks at each listed scalar ε, which is how to show that neither the
derived per-reaction values nor a chosen number decided the answer.

### 7 — Mechanism of the leading knockouts

A ranking says which knockout moves the source furthest toward the target, not how. For the top
`explain_top_n` candidates (default 20; `0` turns it off), `knockout_mechanism` re-solves the
MOMA QP behind each `mTS` — its optimum is unique, so this is the state that was scored — and
writes `07_mechanism/knockout_mechanism.csv` (per knockout: desired / opposite / unchanged moves
over the changed set, the recomputed `mTS`, blocked reactions and their subsystems) and
`07_mechanism/knockout_reaction_changes.csv` (per knockout and changed reaction: v_ref, the
knockout flux, the move, whether it clears ε). Use it to judge whether a prediction is
biologically plausible and what to measure; it is an explanation of the model's answer, not
independent evidence for it.

**Gene symbols.** Reconstructions such as Recon3D carry no gene names, so every label would be
a bare id. `gene_annotation_path` names an optional CSV — id column first, then a `symbol`
column (or the second column) — whose symbols label the ranking, the mechanism table and the
figures. A `<entrez>.<transcript>` model id falls back to its Entrez prefix, and a table keyed
by transcript ids also labels a gene knocked out as a group (`transcript_separator`). The file is
archived under `inputs/`; it changes labels only, never a score.

## Report

`cmm transformation-targets` renders the report unless `--analysis-only` is given; the same
page is available as `cmm.reporting.render_transformation_report(run_dir, highlight=…)`.

Figures come from `render_transformation_figures.R`, the same checked-in R/ggplot2 path SC-01
uses; the two workflows draw different panels, so each has its own script. Five panels are
drawn — best- against worst-case score (rMTA), score against rank (split by Equation 9 branch
when any candidate is amplified, with the largest tie block shaded), rank under `rTS` against
rank under `mTS` (rMTA) or against the optional MOMA baseline (MTA), rank against epsilon
when a sweep was configured, and the leading 20 candidates on the best/worst plane, labelled
(rMTA) — each as PNG, SVG and PDF. The page also states how well the iMAT pattern behind v_ref
honours the source expression classes, the knocked-out gene's own source class and
differential expression beside each top candidate, and the mechanism table of step 7. A panel that cannot be drawn is recorded
in the figure manifest with its reason and the page says so; a panel the renderer never records
fails validation. Two copies of the page sit beside them:

| file | figures | use |
|---|---|---|
| `report.html` | linked as `figures/*.png` | reading the run in place |
| `report_standalone.html` | embedded as data URIs | sending to someone |

**Send the standalone copy.** The linked one renders every figure as blank space once it leaves
the run directory, and nothing on the page says so.

### The completion gate

```bash
cmm report validate RUN_DIR --json
```

`validate_transformation_run` is what says the run finished. A page that opens is not evidence:
it can point at figures that are gone, quote a CSV that was edited after the run, or be stale
with respect to the figures beside it. Each of those looks like success in a browser. The gate
checks every declared artifact against its recorded hash and size, that the ranking is ordered
1..N by descending score, that a skipped stage records why, that every rendered figure has a
non-empty PNG, SVG and PDF, and that the standalone page carries every image it references.

The bundle includes byte-for-byte copies of both expression inputs under `inputs/` and the
source model under `model/`. Both `00_config.json` and `scripts/transformation_config.json`
refer to these files with relative paths. The gate checks input hashes and these references;
`scripts/reproduce.py` can therefore replay a moved bundle without the original external
files. Older bundles missing these inputs must be regenerated before they pass this gate.

`cmm report render` and `cmm report validate` read the run's own `00_manifest.json` to decide
which workflow it belongs to, so neither needs to be told.

**R is required to render, not to analyse.** `Rscript` and the renderer packages are needed for
the report; `--analysis-only` produces the full run bundle without them.

## What the report must state

The renderer writes all of these into the page body rather than leaving them in a provenance
file. Beyond the standard contract in [`_reporting.md`](_reporting.md):

1. **Which file was source and which was target**, in words, not just as paths.
2. **How v_ref was computed** — δ, β, the sample count and thinning — and the three remaining
   differences from the published iMAT-plus-sampling state.
3. **ε and how it was set.** Per reaction: it was derived by the published rule from the
   samples behind v_ref, with the median and the number at the minimum. Scalar: it was chosen rather
   than derived; `TransformationWorkflowConfig.suggest_epsilon` gives the choice a basis.
   Also state whether the changed set reached the published 100–200.
4. **The candidate construction and its count** — the denominator of any percentile claim.
5. **The tie structure** of the ranking.
6. That predictions are *in silico* hypotheses requiring experimental validation. rMTA is a
   prioritisation robustified by its worst-case term, not a proof.

## Interpretation limits

- A high-ranking knockout is a hypothesis about which intervention *could* produce the observed
  difference, not evidence that it *did*.
- The ranking is conditioned on one medium and one reference state. Treat a different condition
  as a separate run.
- Reactions ranked near the true answer are often the ones sharing its consequences. That is
  the method working, not a failure, but it means the top of the list is a neighbourhood rather
  than a single call.
