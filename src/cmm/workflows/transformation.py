"""Transformation-target discovery: rank knockouts that move one metabolic state to another.

Where :mod:`cmm.workflows.production` pushes flux toward a product, this workflow asks the
inverse question — given expression for a *source* state and a *target* state, which single
knockout best moves the source toward the target? The methods are Yizhak et al.'s MTA (2013)
and Valcárcel et al.'s rMTA (2019).

Six stages, mirroring the production workflow's numbering so a reader of one recognises the
other:

``01_preflight``    inputs, gene coverage, solver capability
``02_reference``    the source flux state v_ref
``03_direction``    which reactions must change, and which way
``04_candidates``   the knockout universe
``05_transformation`` one optimisation per candidate, ranked
``06_validation``   score decomposition, epsilon sweep, and the optional MOMA baseline

**The reference state follows the papers.** The source expression is discretised by
Valcárcel et al.'s rule (per-sample mean ± ``imat_delta`` SD, ``imat_beta`` consensus), iMAT
finds one solution consistent with it, and v_ref is the mean of ``reference_samples`` OptGP
samples from that solution's context model — reactions at zero flux in it removed, as the
authors' COBRA implementation does (:func:`cmm.features.revert_reference.imat_reference_state`);
changed reactions outside the context model are dropped from the direction map. ``epsilon="per_reaction"``
(the default) derives each changed reaction's threshold from the same samples
(:mod:`cmm.features.revert_epsilon`). The remaining differences — the GPR pairing, COBRApy's
fixed warm-up and a single sampling chain — are recorded in the run's provenance and stated in
the report. A scalar ``epsilon`` is still accepted; it is then chosen rather than derived, and
:meth:`TransformationWorkflowConfig.suggest_epsilon` gives it a basis.
A reaction-level run additionally collapses coupled reactions to one representative each, using
full flux coupling; see :mod:`cmm.features.coupling`. A gene-level run, the default, instead
deduplicates genes sharing a blocked-reaction signature.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import json
import logging
import math
from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal, Mapping, Sequence, cast

from cmm.core.condition import Condition
from cmm.core.media import (
    Medium,
    permits_uptake,
    uncontrolled_uptake,
    uncontrolled_uptake_message,
)

if TYPE_CHECKING:  # heavy imports stay out of module import time
    import pandas as pd

    from cmm.omics.expression import ExpressionScale

SignificanceTest = Literal["ttest", "limma", "limma_voom", "fold_change"]
#: Tests that produce a P value per gene, so p_adjust, min_abs_log2fc and P ranking apply.
P_VALUE_TESTS = ("ttest", "limma", "limma_voom")
#: limma models, which share the B statistic and the paired design.
LIMMA_TESTS = ("limma", "limma_voom")
TransformationMethod = Literal["mta", "rmta"]
PerturbationLevel = Literal["gene", "reaction"]
ChangedRanking = Literal["p_value", "fold_change"]

logger = logging.getLogger(__name__)
PAdjust = Literal["none", "fdr_bh"]
EpsilonMode = Literal["per_reaction"]

#: Yizhak et al. keep "the top 100-200 most differentially expressed reactions" as the changed
#: set. Each one adds a binary variable to the MIQP, so the cut is also what decides whether a
#: genome-scale run finishes.
PUBLISHED_CHANGED_SET_RANGE = (100, 200)

# Same per-replicate transform used by the desktop expression comparison.
_EXPRESSION_PSEUDOCOUNT = 1.0

#: A linear-declared table whose every value is at most this looks like log2 expression, and
#: would be logged a second time. Real linear counts, TPM or intensities exceed it.
LOG2_LOOKING_MAX = 20.0
#: A log2 value above this would be more than 2**32 linear units, which no expression measure
#: reaches; a log2-declared table that does is almost certainly linear.
LOG2_IMPLAUSIBLE_MAX = 32.0

#: What still differs from Yizhak et al. (2013) and Valcárcel et al. (2019) in building v_ref.
REFERENCE_STATE_DEVIATIONS = (
    "reaction classes use AND=min, OR=max over the GPR, the reverse of the pairing the iMAT "
    "paper's Methods text states",
    "COBRApy's OptGP sampler builds its own warm-up points (two per reaction) where "
    "optGpSampler was run with 5,000",
    "sampling is one seeded chain so the run is reproducible; optGpSampler runs several",
)

#: Config keys of the removed E-Flux2/LAD reference path, rejected with an explanation.
_REMOVED_KEYS = {
    "reference_method": "v_ref is now always built from iMAT",
    "reference_objective_fraction": "iMAT places no objective on growth",
    "epsilon_samples": "renamed to reference_samples",
    "epsilon_thinning": "renamed to reference_thinning",
    "epsilon_seed": "renamed to reference_seed",
}


@dataclass(frozen=True)
class CandidateConfig:
    """How the knockout universe is built.

    The candidate count is the denominator of any "ranked in the top *N*%" statement, so the
    construction is configuration rather than an implementation detail, and it is reported.

    Coupled-set reduction is defined on reactions: Yizhak et al. take "a member from each
    partially coupled set". It therefore applies only when ``perturbation="reaction"``. A
    gene-level run instead deduplicates genes that block the same reaction signature, which is
    the convention the production workflow already uses for its single-knockout screen.
    """

    exclude_blocked: bool = True
    exclude_essential: bool = True
    essential_growth_fraction: float = 0.20  # paper: growth reduced by more than 80%
    #: ``None`` follows the perturbation level, which is what makes the two defaults coherent:
    #: on for a reaction-level run, off for a gene-level one. Set it explicitly to override.
    collapse_coupled_sets: bool | None = None
    explicit: tuple[str, ...] | None = None  # skip construction; use these ids verbatim

    def collapse_for(self, perturbation: PerturbationLevel) -> bool:
        if self.collapse_coupled_sets is None:
            return perturbation == "reaction"
        return self.collapse_coupled_sets

    def validate(self, perturbation: PerturbationLevel) -> None:
        if not 0.0 <= self.essential_growth_fraction < 1.0:
            raise ValueError("essential_growth_fraction must be in [0, 1)")
        if self.collapse_coupled_sets is True and perturbation == "gene":
            raise ValueError(
                "collapse_coupled_sets applies to reaction-level knockouts; a gene-level run "
                "deduplicates on blocked-reaction signature instead. Set perturbation="
                "'reaction' to reproduce the published candidate set, or leave "
                "collapse_coupled_sets unset to follow the perturbation level."
            )
        if self.explicit is not None and not self.explicit:
            raise ValueError("candidates.explicit must be None or a non-empty list")


@dataclass(frozen=True)
class DirectionConfig:
    """How the two expression states become a per-reaction desired direction of change."""

    #: ``"ttest"`` is Yizhak et al.'s Student's t-test; ``"limma"`` is the moderated t-test
    #: Valcárcel et al. (2019) used for every rMTA data set, run by the Bioconductor package
    #: through Rscript; ``"limma_voom"`` is limma's pipeline for RNA-seq read counts (edgeR
    #: TMM normalisation, voom weights), and reads the workflow's ``source_counts_path`` and
    #: ``target_counts_path``; ``"fold_change"`` is the cut for single-measurement data.
    significance: SignificanceTest = "ttest"
    p_value_cutoff: float = 0.05  # paper: P < 0.05
    up_threshold: float = 1.0  # used only when significance="fold_change"
    down_threshold: float = 1.0
    #: ``"fdr_bh"`` cuts on Benjamini-Hochberg adjusted P (Valcárcel et al.'s prostate cancer
    #: filter); ``"none"`` cuts on the raw P, as Yizhak et al. do.
    p_adjust: PAdjust = "none"
    #: Also require |log2 fold change| >= this for a t-test gene to count as changed. 0 is
    #: Yizhak et al.'s test alone; Valcárcel et al. pair theirs with a 20% change (0.263).
    #: Worth setting with many replicates, where tiny changes reach significance.
    min_abs_log2fc: float = 0.0
    #: limma only: choose genes by limma's B statistic (log-odds of differential expression)
    #: instead of P. ``None`` keeps the P criterion. Set, a gene counts as changed when
    #: ``B > min_b_statistic`` (with ``min_abs_log2fc`` still applied); ``p_value_cutoff`` is
    #: then unused and ``p_adjust`` must be ``"none"``. Valcárcel et al.'s Alzheimer's filter is
    #: ``min_b_statistic=4.25`` with ``min_abs_log2fc=0.263`` (a 20% change).
    min_b_statistic: float | None = None
    #: limma only: source column k and target column k come from the same subject (donor,
    #: patient, batch). limma then fits ``~pair + group`` and tests the treatment within pairs.
    #: Pairing is by column position, so both files need the same number of replicate columns
    #: in matching order. Valcárcel et al. fit the unpaired two-group design.
    paired: bool = False
    top_n_changed: int | None = 200
    ranking: ChangedRanking = "p_value"

    def validate(self) -> None:
        if self.significance not in ("ttest", "limma", "limma_voom", "fold_change"):
            raise ValueError(
                "significance must be 'ttest', 'limma', 'limma_voom' or 'fold_change'"
            )
        if not 0.0 < self.p_value_cutoff <= 1.0:
            raise ValueError("p_value_cutoff must be in (0, 1]")
        if self.p_adjust not in ("none", "fdr_bh"):
            raise ValueError("p_adjust must be 'none' or 'fdr_bh'")
        if self.p_adjust != "none" and self.significance not in P_VALUE_TESTS:
            raise ValueError(
                "p_adjust applies to significance='ttest', 'limma' or 'limma_voom' only"
            )
        if self.min_abs_log2fc < 0:
            raise ValueError("min_abs_log2fc must be non-negative")
        if self.min_abs_log2fc > 0 and self.significance not in P_VALUE_TESTS:
            raise ValueError(
                "min_abs_log2fc applies to a P-value test (ttest, limma, limma_voom); a "
                "fold-change run "
                "already cuts on up_threshold/down_threshold"
            )
        if self.min_b_statistic is not None:
            if self.significance not in LIMMA_TESTS:
                raise ValueError(
                    "min_b_statistic applies to significance='limma' or 'limma_voom' only; "
                    "the B statistic is limma's"
                )
            if isinstance(self.min_b_statistic, bool) or not math.isfinite(
                float(self.min_b_statistic)
            ):
                raise ValueError("min_b_statistic must be a finite number")
            if self.p_adjust != "none":
                raise ValueError(
                    "min_b_statistic replaces the P criterion; set p_adjust='none' "
                    "(p_value_cutoff is not used)"
                )
        if not isinstance(self.paired, bool):
            raise ValueError("paired must be true or false")
        if self.paired and self.significance not in LIMMA_TESTS:
            raise ValueError(
                "paired applies to significance='limma' or 'limma_voom' only; the paired "
                "design is a limma model (~pair + group)"
            )
        if self.up_threshold < 0 or self.down_threshold < 0:
            raise ValueError("fold-change thresholds must be non-negative")
        if self.top_n_changed is not None and self.top_n_changed < 1:
            raise ValueError("top_n_changed must be None or at least 1")
        if self.ranking == "p_value" and self.significance not in P_VALUE_TESTS:
            raise ValueError(
                "ranking='p_value' needs a P-value test (ttest, limma, limma_voom); a "
                "fold-change run "
                "has no P values to rank on"
            )


@dataclass(frozen=True)
class TransformationValidationConfig:
    """Cross-checks run after the ranking, not further predictions."""

    enabled: bool = True
    #: Yizhak et al. compare MTA against a MOMA baseline and report it as markedly inferior.
    #: Off by default: it costs one QP per candidate, and for rMTA the score decomposition
    #: (rTS against its own MOMA component, no extra solves) answers how much of the ranking
    #: is MOMA alone. Turn it on to reproduce the published comparison; it is a cross-check
    #: and negative control, not a superiority claim.
    run_moma_baseline: bool = False
    #: Empty means no sweep. The papers report epsilon sensitivity (Yizhak Supp. Fig. S6); a
    #: sweep shows whether the threshold, derived or chosen, decided the ranking.
    epsilon_sweep: tuple[float, ...] = ()

    def validate(self) -> None:
        if any(value < 0 for value in self.epsilon_sweep):
            raise ValueError("epsilon_sweep values must be non-negative")


def _available_cpus() -> int:
    """CPUs this process may run on: its affinity mask where the OS has one.

    ``os.cpu_count()`` counts the whole machine and ignores ``taskset``/cgroup pinning.
    """

    import os

    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:  # pragma: no cover - platforms without affinity masks
        return os.cpu_count() or 1


@dataclass(frozen=True)
class TransformationWorkflowConfig:
    """Complete, serializable invocation of transformation-target discovery.

    ``source`` is the state to move *away* from and ``target`` the state to move *toward*.
    Swapping them is a different scientific question with a different answer, and nothing in
    the model can detect the mistake — the agent skill is required to confirm the direction
    rather than infer it from file names.

    ``expression_scale`` says how both expression files are scaled. Both the iMAT
    discretisation and the direction tests work on log2 values (``log2(x + 1)`` for a linear
    file, the values as given for a log2 file).

    ``imat_delta`` has no default: Valcárcel et al. chose it per data set (0.3 for their
    Alzheimer's data, 0.7 for prostate cancer and 0.7-1 for the knockout experiments), so a run
    has to state it. ``epsilon="per_reaction"`` derives each changed reaction's threshold from
    the ``reference_samples`` samples behind v_ref. A number uses that one threshold for every
    reaction.
    """

    model_path: str | Path
    source_expression_path: str | Path
    target_expression_path: str | Path
    output_dir: str | Path | None = None
    #: RNA-seq only: raw read counts for the same samples as the expression files (same
    #: column names, same order), used by ``direction.significance="limma_voom"`` and by
    #: nothing else. The expression files then hold a length-normalised measure (TPM or
    #: FPKM) for the iMAT discretisation, which compares genes within a sample.
    source_counts_path: str | Path | None = None
    target_counts_path: str | Path | None = None
    solver: str | None = None
    medium: Medium | str | None = None
    condition: Condition | None = None

    expression_scale: ExpressionScale = "linear"
    #: rMTA discretisation (Valcárcel et al. 2019, section 2.3). Required; see the docstring.
    imat_delta: float | None = None
    imat_beta: float = 1.0  # every sample must agree
    imat_epsilon: float = 1.0  # Shlomi et al. (2008)
    #: Which of iMAT's alternative optima the context model is built from (ADR-0007).
    imat_optimum: str = "max_active"
    #: Sampling behind v_ref and ``epsilon="per_reaction"``. Both papers draw 2,000 samples;
    #: epsilon scales with 1/sqrt(n), so the count is part of the method. Valcárcel et al.
    #: used 500 steps between samples.
    reference_samples: int = 2000
    reference_thinning: int = 500
    reference_seed: int = 0

    direction: DirectionConfig = field(default_factory=DirectionConfig)
    candidates: CandidateConfig = field(default_factory=CandidateConfig)

    method: TransformationMethod = "mta"
    perturbation: PerturbationLevel = "gene"
    #: Gene level only. Recon-style models list each transcript as its own gene
    #: (``<entrez>.<n>``) with isoforms joined by OR, so knocking out one transcript usually
    #: blocks nothing. ``"."`` knocks out every transcript of a gene together, as the published
    #: rMTA does (COBRA ``SeparateTranscript``); candidate ids are then the gene ids.
    transcript_separator: str | None = None
    alpha: float = 0.66  # paper's main-text value, robust over 0.1-0.9
    epsilon: float | EpsilonMode = "per_reaction"
    parameter_k: float = 100.0  # rMTA Equation 9

    validation: TransformationValidationConfig = field(
        default_factory=TransformationValidationConfig
    )
    #: Optional CSV mapping gene ids to display symbols: first column the id, and a column
    #: named ``symbol`` (or else the second column). Reconstructions such as Recon3D carry no
    #: gene names, so without it every table and figure label is a bare id. A model gene id
    #: with a transcript suffix (``<entrez>.<n>``) falls back to the part before the first dot.
    #: Display only: it never changes a score.
    gene_annotation_path: str | Path | None = None
    #: How many top-ranked knockouts get a mechanism record (the MOMA flux state behind their
    #: mTS: which changed reactions move the desired way, what each blocks). 0 turns it off.
    explain_top_n: int = 20
    overwrite: bool = False
    #: Worker processes that score the MTA/rMTA candidates; 0 picks one per
    #: ``threads_per_worker`` CPUs this process may run on. Candidates are independent
    #: problems, so the worker count changes wall-clock time, not any score.
    processes: int = 0
    #: Solver threads for every candidate solve. Recorded because a MIP solver's path, and
    #: so which of several equal optima it returns, can depend on it.
    threads_per_worker: int = 2
    #: Deterministic budget, in Gurobi work units, for each MTA MIQP (``None`` = no limit). A
    #: work unit counts operations, not seconds, so a solve stops at the same point however
    #: loaded the machine is. A MIQP stopped here is scored on its best solution, flagged
    #: ``miqp_proven_optimal = 0`` with its gap, and counted in the report. The default is about
    #: twice the most any Recon3D MIQP needed to be proven optimal; see
    #: ``cmm.features.revert.MIQP_WORK_LIMIT``.
    miqp_work_limit: float | None = 10_000.0

    def __post_init__(self) -> None:
        for name in ("model_path", "source_expression_path", "target_expression_path"):
            object.__setattr__(self, name, Path(getattr(self, name)))
        if self.processes == 0 and self.threads_per_worker >= 1:
            object.__setattr__(
                self, "processes", _available_cpus() // self.threads_per_worker or 1
            )
        if self.output_dir is not None:
            object.__setattr__(self, "output_dir", Path(self.output_dir))
        if self.gene_annotation_path is not None:
            object.__setattr__(
                self, "gene_annotation_path", Path(self.gene_annotation_path)
            )
        for name in ("source_counts_path", "target_counts_path"):
            if getattr(self, name) is not None:
                object.__setattr__(self, name, Path(getattr(self, name)))
        self.validate()

    def validate(self) -> None:
        for name in ("model_path", "source_expression_path", "target_expression_path"):
            if not str(getattr(self, name)):
                raise ValueError(f"{name} must not be empty")
        if self.source_expression_path == self.target_expression_path:
            raise ValueError(
                "source and target expression must be different files; the transformation "
                "from a state to itself is not defined"
            )
        counts = (self.source_counts_path, self.target_counts_path)
        if self.direction.significance == "limma_voom":
            if any(path is None or not str(path) for path in counts):
                raise ValueError(
                    "significance='limma_voom' needs source_counts_path and "
                    "target_counts_path: raw RNA-seq read counts for the same samples as the "
                    "expression files"
                )
            if self.source_counts_path == self.target_counts_path:
                raise ValueError("source and target counts must be different files")
            if set(counts) & {self.source_expression_path, self.target_expression_path}:
                raise ValueError(
                    "the counts files must not be the expression files: voom reads raw "
                    "counts, iMAT reads a length-normalised measure (TPM or FPKM)"
                )
        elif any(path is not None for path in counts):
            raise ValueError(
                "source_counts_path and target_counts_path are read only by "
                "significance='limma_voom'; remove them or select limma_voom"
            )
        if self.imat_delta is None:
            raise ValueError(
                "imat_delta is required: Valcárcel et al. set it per data set (0.3 for "
                "Alzheimer's, 0.7 for prostate cancer), so the run must state it"
            )
        if self.imat_delta < 0:
            raise ValueError("imat_delta must be non-negative")
        if not 0.0 < self.imat_beta <= 1.0:
            raise ValueError("imat_beta must be in (0, 1]")
        if self.imat_epsilon <= 0:
            raise ValueError("imat_epsilon must be positive")
        from cmm.omics.imat import IMAT_OPTIMA

        if self.imat_optimum not in IMAT_OPTIMA:
            raise ValueError(f"imat_optimum must be one of {IMAT_OPTIMA}")
        if self.method not in ("mta", "rmta"):
            raise ValueError("method must be 'mta' or 'rmta'")
        if self.perturbation not in ("gene", "reaction"):
            raise ValueError("perturbation must be 'gene' or 'reaction'")
        if self.transcript_separator is not None:
            if not self.transcript_separator:
                raise ValueError(
                    "transcript_separator must be a non-empty string or null"
                )
            if self.perturbation != "gene":
                raise ValueError("transcript_separator applies to gene knockouts only")
        if not 0.0 <= self.alpha <= 1.0:
            raise ValueError("alpha must be between 0 and 1")
        if self.expression_scale not in ("linear", "log2"):
            raise ValueError("expression_scale must be 'linear' or 'log2'")
        if isinstance(self.epsilon, str):
            if self.epsilon != "per_reaction":
                raise ValueError("epsilon must be a number or 'per_reaction'")
        elif self.epsilon < 0:
            raise ValueError("epsilon must be non-negative")
        if self.reference_samples < 2:
            raise ValueError("reference_samples must be at least 2")
        if self.reference_thinning < 1:
            raise ValueError("reference_thinning must be at least 1")
        if self.parameter_k <= 0:
            raise ValueError("parameter_k must be positive")
        if self.explain_top_n < 0:
            raise ValueError("explain_top_n must be non-negative")
        if self.threads_per_worker < 1:
            raise ValueError("threads_per_worker must be at least 1")
        if self.processes < 1:
            raise ValueError("processes must be at least 1, or 0 to detect")
        if self.miqp_work_limit is not None and not (
            math.isfinite(self.miqp_work_limit) and self.miqp_work_limit >= 0
        ):
            raise ValueError("miqp_work_limit must be a non-negative number or null")
        self.direction.validate()
        self.candidates.validate(self.perturbation)
        self.validation.validate()

    @property
    def follows_published_changed_set_size(self) -> bool:
        """Whether the changed-set cut sits in the range Yizhak et al. report using."""

        low, high = PUBLISHED_CHANGED_SET_RANGE
        return self.top_n_changed is not None and low <= self.top_n_changed <= high

    @property
    def top_n_changed(self) -> int | None:
        return self.direction.top_n_changed

    @staticmethod
    def suggest_epsilon(reference_fluxes: Mapping[str, float]) -> dict[str, float]:
        """Epsilon candidates derived from the reference state's own flux magnitudes.

        For a run with a single numeric epsilon (``epsilon="per_reaction"`` derives one per
        reaction instead). A single epsilon is a *flux magnitude*, so it must be read off the
        model at hand rather than carried over from another one.

        Returns percentiles of the non-zero |v_ref| so a caller — or an agent interview — can
        offer a number with a basis instead of a default nobody chose.
        """

        import numpy as np

        magnitudes = np.array(
            [abs(v) for v in reference_fluxes.values() if abs(v) > 1e-12]
        )
        if not magnitudes.size:
            return {}
        return {
            "p10": float(np.percentile(magnitudes, 10)),
            "p25": float(np.percentile(magnitudes, 25)),
            "median": float(np.median(magnitudes)),
            "p75": float(np.percentile(magnitudes, 75)),
        }

    def to_provenance(self) -> dict[str, object]:
        """Everything a reader needs to tell this run apart from a differently-configured one."""

        from cmm.omics.imat import IMAT_GPR_RULE

        return {
            "model_path": str(self.model_path),
            "source_expression": str(self.source_expression_path),
            "target_expression": str(self.target_expression_path),
            "source_counts": str(self.source_counts_path)
            if self.source_counts_path is not None
            else None,
            "target_counts": str(self.target_counts_path)
            if self.target_counts_path is not None
            else None,
            "reference_method": "imat",
            "expression_scale": self.expression_scale,
            "imat_delta": self.imat_delta,
            "imat_beta": self.imat_beta,
            "imat_epsilon": self.imat_epsilon,
            "imat_optimum": self.imat_optimum,
            "imat_gpr_rule": IMAT_GPR_RULE,
            "imat_discretisation_transform": "value"
            if self.expression_scale == "log2"
            else "log2(value + pseudocount)",
            "reference_samples": self.reference_samples,
            "reference_thinning": self.reference_thinning,
            "reference_seed": self.reference_seed,
            "reference_sampler": "optgp (COBRApy), one seeded chain",
            "direction_transform": "voom (TMM-normalised log2 CPM with precision weights)"
            if self.direction.significance == "limma_voom"
            else "value"
            if self.expression_scale == "log2"
            else "log2(value + pseudocount)",
            "direction_pseudocount": _EXPRESSION_PSEUDOCOUNT,
            "significance": self.direction.significance,
            "p_value_cutoff": self.direction.p_value_cutoff,
            "p_adjust": self.direction.p_adjust,
            "min_abs_log2fc": self.direction.min_abs_log2fc,
            "min_b_statistic": self.direction.min_b_statistic,
            "paired": self.direction.paired,
            "up_threshold": self.direction.up_threshold,
            "down_threshold": self.direction.down_threshold,
            "top_n_changed": self.direction.top_n_changed,
            "changed_ranking": self.direction.ranking,
            "method": self.method,
            "perturbation": self.perturbation,
            "transcript_separator": self.transcript_separator,
            "alpha": self.alpha,
            "epsilon": self.epsilon,
            "parameter_k": self.parameter_k,
            "candidate_exclude_blocked": self.candidates.exclude_blocked,
            "candidate_exclude_essential": self.candidates.exclude_essential,
            "candidate_essential_growth_fraction": self.candidates.essential_growth_fraction,
            "candidate_collapse_coupled_sets": self.candidates.collapse_for(
                self.perturbation
            ),
            "candidate_explicit": list(self.candidates.explicit)
            if self.candidates.explicit
            else None,
            "epsilon_sweep": list(self.validation.epsilon_sweep),
            "run_moma_baseline": self.validation.run_moma_baseline,
            # A Medium object is recorded by name here; the exchanges it actually set are
            # recorded beside it as ``medium_applied`` once the model has been conditioned.
            "medium": self.medium.name
            if isinstance(self.medium, Medium)
            else self.medium,
            "condition": self.condition.name if self.condition else None,
            "gene_annotation": str(self.gene_annotation_path)
            if self.gene_annotation_path is not None
            else None,
            "explain_top_n": self.explain_top_n,
            "processes": self.processes,
            "threads_per_worker": self.threads_per_worker,
            "miqp_work_limit": self.miqp_work_limit,
            # Stated on every run so a reader never has to infer them.
            "reference_state_deviations": list(REFERENCE_STATE_DEVIATIONS),
        }

    @classmethod
    def from_json(cls, path: str | Path) -> TransformationWorkflowConfig:
        """Load from a UTF-8 JSON object, resolving relative paths against the config file."""

        config_path = Path(path).expanduser().resolve()
        payload = json.loads(config_path.read_text(encoding="utf-8"))
        if not isinstance(payload, Mapping):
            raise ValueError("transformation workflow JSON must contain an object")
        values = dict(payload)
        for name in (
            "model_path",
            "source_expression_path",
            "target_expression_path",
            "source_counts_path",
            "target_counts_path",
            "output_dir",
            "gene_annotation_path",
        ):
            raw = values.get(name)
            if raw is None:
                continue
            candidate = Path(str(raw)).expanduser()
            if not candidate.is_absolute():
                candidate = config_path.parent / candidate
            values[name] = candidate.resolve()
        return cls.from_mapping(values)

    @classmethod
    def from_mapping(
        cls, payload: Mapping[str, object]
    ) -> TransformationWorkflowConfig:
        """Build a config from CLI-friendly mappings, including the nested sections."""

        from cmm.workflows.production import (
            _condition_from_payload,
            _medium_from_payload,
        )

        values = dict(payload)
        removed = sorted(key for key in _REMOVED_KEYS if key in values)
        if removed:
            raise ValueError(
                "unsupported transformation config keys: "
                + "; ".join(f"{key} ({_REMOVED_KEYS[key]})" for key in removed)
            )
        values["medium"] = _medium_from_payload(values.get("medium"))
        values["condition"] = _condition_from_payload(values.get("condition"))
        for key, factory in (
            ("direction", DirectionConfig),
            ("candidates", CandidateConfig),
            ("validation", TransformationValidationConfig),
        ):
            section = values.get(key)
            if isinstance(section, Mapping):
                section_values = dict(section)
                for tuple_field in ("explicit", "epsilon_sweep"):
                    raw = section_values.get(tuple_field)
                    if isinstance(raw, Sequence) and not isinstance(raw, (str, bytes)):
                        section_values[tuple_field] = tuple(raw)
                values[key] = factory(**section_values)  # type: ignore[arg-type]
        return cls(**values)  # type: ignore[arg-type]


# --- execution ---------------------------------------------------------------------------

_STAGE_DIRECTORIES = (
    "01_preflight",
    "02_reference",
    "03_direction",
    "04_candidates",
    "05_transformation",
    "06_validation",
    "07_mechanism",
    "model",
    "inputs",
    "scripts",
)


class TransformationWorkflowError(RuntimeError):
    """The transformation workflow could not run as configured."""


@dataclass(frozen=True)
class PreflightRecord:
    check: str
    status: Literal["pass", "warning"]
    value: object
    message: str


@dataclass(frozen=True)
class TransformationWorkflowResult:
    """Everything one transformation run produced, plus where it was written."""

    config: TransformationWorkflowConfig
    provenance: Mapping[str, object]
    preflight: tuple[PreflightRecord, ...]
    reference_fluxes: Mapping[str, float]
    direction: Mapping[str, int]
    candidates: tuple[str, ...]
    ranking: tuple[Mapping[str, object], ...]
    moma_baseline: tuple[Mapping[str, object], ...] = ()
    epsilon_sweep: tuple[Mapping[str, object], ...] = ()
    candidate_filtering: Mapping[str, object] = field(default_factory=dict)
    direction_summary: Mapping[str, object] = field(default_factory=dict)
    #: One row per changed reaction when ``epsilon="per_reaction"``; empty for a scalar.
    reaction_epsilons: tuple[Mapping[str, object], ...] = ()
    #: The source genes' iMAT classes (high 1, moderate 0, low -1) and sample agreement.
    gene_states: tuple[Mapping[str, object], ...] = ()
    #: One row per reaction: iMAT class and activity, pattern bounds imposed, and v_ref.
    reference_pattern: tuple[Mapping[str, object], ...] = ()
    #: rMTA only: each candidate's four scores, its Eq. 9 branch, and its rank under rTS
    #: and under the MOMA component alone. Computed from the ranking, with no extra solve.
    score_decomposition: tuple[Mapping[str, object], ...] = ()
    #: Tie structure, amplified count and rank correlations of the ranking.
    ranking_structure: Mapping[str, object] = field(default_factory=dict)
    #: How much of the model the expression covers, and how open the uptake side is.
    data_coverage: Mapping[str, object] = field(default_factory=dict)
    #: One row per explained top knockout: move counts, recomputed mTS, what it blocks.
    mechanism_summary: tuple[Mapping[str, object], ...] = ()
    #: One row per explained knockout and changed reaction: the flux move behind each count.
    mechanism_changes: tuple[Mapping[str, object], ...] = ()
    run_directory: Path | None = None

    def summary(self) -> dict[str, object]:
        changed = sum(1 for value in self.direction.values() if value != 0)
        best = self.ranking[0] if self.ranking else None
        return {
            "method": self.config.method,
            "perturbation": self.config.perturbation,
            "n_candidates": len(self.candidates),
            "n_scored": len(self.ranking),
            "n_changed_reactions": changed,
            "reference_method": "imat",
            "top_target": best["target_id"] if best else None,
            "top_score": best["score"] if best else None,
            # The count is the denominator of any "ranked in the top N%" reading, so it
            # travels with the result rather than being recomputed by a reader.
            "candidate_construction": dict(self.candidate_filtering),
            "direction_construction": dict(self.direction_summary),
            "ranking_structure": dict(self.ranking_structure),
            "data_coverage": dict(self.data_coverage),
            "n_explained": len(self.mechanism_summary),
        }


def _read_gene_annotation(path: Path) -> dict[str, str]:
    """Read a gene id → display symbol table.

    The id column stays text (``6487.10`` must not become ``6487.1``). The symbol column is the
    one named ``symbol`` or, failing that, the second column. Blank symbols are dropped. The
    values are display strings only and are escaped wherever they are rendered. Transcript ids
    also register their gene id, so either kind of table labels either kind of target.
    """

    from cmm.omics.expression import read_gene_table

    frame = read_gene_table(path)
    if frame.shape[1] < 2:
        raise TransformationWorkflowError(
            f"{path.name} needs a gene id column and a symbol column"
        )
    lowered = {str(column).strip().lower(): column for column in frame.columns}
    symbol_column = lowered.get("symbol", frame.columns[1])
    id_column = frame.columns[0]
    if symbol_column == id_column:
        raise TransformationWorkflowError(
            f"{path.name}: the symbol column must not be the id column"
        )
    names: dict[str, str] = {}
    for gene_id, symbol in zip(frame[id_column], frame[symbol_column], strict=True):
        key = str(gene_id).strip()
        value = "" if symbol != symbol else str(symbol).strip()  # NaN-safe
        if key and value and key not in names:
            names[key] = value
    # A table keyed by Recon-style transcript ids (``<entrez>.<n>``) must also label a gene
    # knocked out as one group (``transcript_separator``), whose id is the part before the dot.
    by_gene: dict[str, set[str]] = {}
    for key, value in names.items():
        if "." in key:
            by_gene.setdefault(key.split(".", 1)[0], set()).add(value)
    for gene, values in by_gene.items():
        if gene not in names:
            names[gene] = "/".join(sorted(values))
    return names


def _annotated_name(target_id: str, names: Mapping[str, str]) -> str:
    """The symbol for a (possibly ``;``-joined) gene target, or ``""`` when none is known.

    An exact id wins; otherwise the part before the first ``.`` is tried, which is how
    Recon-style ``<entrez>.<transcript>`` ids meet an Entrez-keyed table.
    """

    parts = []
    for piece in target_id.split(";"):
        piece = piece.strip()
        name = names.get(piece) or names.get(piece.split(".", 1)[0], "")
        if name:
            parts.append(name)
    return ";".join(parts)


def _read_expression(path: Path, scale: str = "linear") -> "pd.DataFrame":
    """Read a gene-expression table: first column gene ids, the rest measurements.

    Two columns is one measurement per gene, which supports a fold-change cut only. Three or
    more are replicates, which is what the published Student's t-test needs. The shape is a
    fact about the file, so it is inspected and reported rather than asked about.
    """

    import numpy as np

    from cmm.omics.expression import describe_expression_columns, read_gene_table

    frame = read_gene_table(path, index=True)
    numeric = frame.select_dtypes("number").copy()
    if numeric.empty:
        raise TransformationWorkflowError(
            f"{path.name} has no numeric expression columns after the gene id column"
        )
    # Kept on the frame so preflight can report which columns became samples.
    numeric.attrs["columns"] = describe_expression_columns(frame)
    if numeric.isna().any().any():
        raise TransformationWorkflowError(f"{path.name} carries missing values")
    if not np.isfinite(numeric.to_numpy()).all():
        raise TransformationWorkflowError(
            f"{path.name} must contain finite expression values"
        )
    # A log2 table legitimately goes below zero; a linear one cannot.
    if scale == "linear" and (numeric < 0).any().any():
        raise TransformationWorkflowError(
            f"{path.name} has negative values, so it is not linear expression; if the file "
            "is log2-scaled, set expression_scale='log2'"
        )
    numeric.index = [str(value) for value in numeric.index]
    if numeric.index.has_duplicates:
        raise TransformationWorkflowError(f"{path.name} repeats a gene id")
    return numeric


def _check_expression_scale(check, role, table, scale):
    """Warn when a file's values contradict its declared scale.

    A linear-declared file with negative values is already refused. What still passes silently
    is a log2 file declared linear (all values small and positive), which would be logged twice,
    and a linear file declared log2. Neither is refused: the values only suggest the mistake.
    """

    low = float(table.to_numpy().min())
    high = float(table.to_numpy().max())
    value = {"declared": scale, "min": low, "max": high}
    if scale == "linear":
        ok = high > LOG2_LOOKING_MAX
        message = (
            f"values exceed {LOG2_LOOKING_MAX:g}, consistent with linear expression"
            if ok
            else f"every value lies between {low:g} and {high:g}, which looks like log2 "
            "expression; a log2 file declared linear is logged a second time. If the file "
            "is log2, set expression_scale='log2'"
        )
    else:
        ok = high <= LOG2_IMPLAUSIBLE_MAX
        message = (
            f"values stay at or below {LOG2_IMPLAUSIBLE_MAX:g}, consistent with log2 expression"
            if ok
            else f"values reach {high:g}, more than any log2 expression measure; if the file "
            "is linear, set expression_scale='linear'"
        )
    check(f"{role}_expression_scale", ok, value, message)


def _read_counts(
    config: TransformationWorkflowConfig,
    source_expression: "pd.DataFrame",
    target_expression: "pd.DataFrame",
) -> tuple["pd.DataFrame | None", "pd.DataFrame | None"]:
    """Read the RNA-seq count files limma-voom tests, checked against the expression files.

    The counts and the expression files describe the same samples, so their sample columns
    must match by name and order: a mismatch would test one set of samples and discretise
    another. Values must be raw read counts.
    """

    from cmm.omics.differential import looks_like_counts

    if config.direction.significance != "limma_voom":
        return None, None
    assert config.source_counts_path is not None  # validate() requires both
    assert config.target_counts_path is not None
    tables = []
    for role, path, expression in (
        ("source", Path(config.source_counts_path), source_expression),
        ("target", Path(config.target_counts_path), target_expression),
    ):
        counts = _read_expression(path, "linear")
        if list(counts.columns) != list(expression.columns):
            raise TransformationWorkflowError(
                f"{role} counts ({path.name}) and {role} expression must hold the same "
                f"samples in the same order; counts columns {list(counts.columns)}, "
                f"expression columns {list(expression.columns)}"
            )
        if not looks_like_counts(counts):
            raise TransformationWorkflowError(
                f"{path.name} is not raw read counts (non-negative whole numbers); "
                "limma_voom models counts, so TPM, FPKM, CPM or log2 values cannot be used"
            )
        tables.append(counts)
    return tables[0], tables[1]


def _check_platform(check, config, source_expression, target_expression):
    """Warn when the files look like the wrong kind of data for the chosen test.

    CMM does not detect the platform; the run states it through ``significance``. Raw counts
    are recognisable (every value a non-negative whole number), so the two likely mistakes are
    flagged: raw counts given to a test for normalised expression, and raw counts given as the
    expression the iMAT discretisation reads.
    """

    from cmm.omics.differential import looks_like_counts

    integer_like = {
        role: looks_like_counts(table)
        for role, table in (
            ("source", source_expression),
            ("target", target_expression),
        )
    }
    voom = config.direction.significance == "limma_voom"
    if voom:
        ok = not any(integer_like.values())
        message = (
            "the expression files are not raw counts, consistent with TPM/FPKM for iMAT"
            if ok
            else "the expression files hold only whole numbers, which looks like raw read "
            "counts; iMAT compares genes within a sample, so give it a length-normalised "
            "measure (TPM or FPKM) and keep the raw counts in source/target_counts_path"
        )
    else:
        ok = not all(integer_like.values())
        message = (
            "the expression files are not raw counts"
            if ok
            else "both expression files hold only whole numbers, which looks like raw RNA-seq "
            "read counts; for counts use significance='limma_voom' with "
            "source/target_counts_path, and give iMAT TPM or FPKM"
        )
    check("expression_platform", ok, {"integer_valued": integer_like}, message)


def _imat_state(model, expression, model_genes, config, role):
    """Discretise one state's expression and build its iMAT reference state.

    The table is put on the log2 scale the rMTA rule is stated on, restricted to the model's
    measured genes (the thresholds are set on metabolic genes), then discretised and sampled.
    """

    from cmm.features.revert_reference import IMATReferenceError, imat_reference_state
    from cmm.omics.expression import log2_expression
    from cmm.omics.imat import discretize_expression

    assert config.imat_delta is not None  # validate() requires it
    log2 = log2_expression(expression, config.expression_scale, _EXPRESSION_PSEUDOCOUNT)
    states = discretize_expression(
        log2,
        delta=config.imat_delta,
        beta=config.imat_beta,
        genes=sorted(model_genes & set(log2.index)),
    )
    try:
        state = imat_reference_state(
            model,
            states.states,
            epsilon=config.imat_epsilon,
            optimum=config.imat_optimum,
            n_samples=config.reference_samples,
            thinning=config.reference_thinning,
            seed=config.reference_seed,
        )
    except IMATReferenceError as exc:
        raise TransformationWorkflowError(
            f"the {role} expression produced no iMAT reference state: {exc}"
        ) from exc
    return states, state


def _collapse_duplicate_transcripts(
    source: "pd.DataFrame",
    target: "pd.DataFrame",
    separator: str | None,
) -> tuple["pd.DataFrame", "pd.DataFrame", dict[str, str]]:
    """Test each gene once when its transcript rows carry the same values.

    A gene-level array value written once per model transcript (``<entrez>.<n>``) is one
    measurement repeated, not several. Left in, the copies count as separate tests in a
    multiple-testing correction and as separate genes in limma's variance prior. Rows of one
    knockout unit (:func:`cmm.features._perturbation.knockout_unit_id`) whose values are
    identical in every sample are tested once under the unit id; transcripts with distinct
    values stay separate rows, and a group whose unit id is itself a row is left unmerged.
    Returns the frames to test and each original row's tested id.
    """

    from cmm.features._perturbation import knockout_unit_id

    shared = source.index.intersection(target.index)
    tested_as = {str(gene): str(gene) for gene in shared}
    if not separator:
        return source.loc[shared], target.loc[shared], tested_as
    combined = source.loc[shared].join(target.loc[shared], lsuffix="_s", rsuffix="_t")
    groups: dict[str, list[str]] = {}
    for gene in shared:
        groups.setdefault(knockout_unit_id(str(gene), separator), []).append(str(gene))
    rename: dict[str, str] = {}
    drop: list[str] = []
    for unit, members in groups.items():
        # A unit id that is itself a row (an unsuffixed id beside suffixed ones) leaves the
        # group ambiguous, so it is left as separate tests.
        if len(members) < 2 or unit in tested_as:
            continue
        rows = combined.loc[members].to_numpy()
        if (rows == rows[0]).all():
            keep, *rest = sorted(members)
            rename[keep] = unit
            drop.extend(rest)
            for member in members:
                tested_as[member] = unit
    keep_index = [gene for gene in shared if str(gene) not in set(drop)]
    src = source.loc[keep_index].rename(index=rename)
    tgt = target.loc[keep_index].rename(index=rename)
    return src, tgt, tested_as


def _gene_directions(
    source: "pd.DataFrame",
    target: "pd.DataFrame",
    config: DirectionConfig,
    scale: "ExpressionScale" = "linear",
    transcript_separator: str | None = None,
    *,
    source_counts: "pd.DataFrame | None" = None,
    target_counts: "pd.DataFrame | None" = None,
) -> "pd.DataFrame":
    """Compare expression in log2 space, whichever scale the files are stored on.

    ``significance="limma_voom"`` tests ``source_counts``/``target_counts`` (raw RNA-seq
    counts) instead; voom does its own normalisation and log transform.

    Duplicate transcript rows are tested once (:func:`_collapse_duplicate_transcripts`) and the
    result is copied back to every original row, so the returned frame is still keyed by the
    expression file's ids; ``tested_as`` names the row each one was tested under.
    """

    from cmm.omics.differential import (
        LimmaUnavailableError,
        gene_directions_by_fold_change,
        gene_directions_from_replicates,
        gene_directions_limma,
        gene_directions_limma_voom,
    )
    from cmm.omics.expression import log2_expression

    if config.significance == "limma_voom":
        if source_counts is None or target_counts is None:
            raise TransformationWorkflowError(
                "significance='limma_voom' needs the source and target counts"
            )
        # Counts are tested as given: voom normalises and log-transforms them itself.
        source_log2, target_log2 = source_counts, target_counts
    else:
        source_log2 = log2_expression(source, scale, _EXPRESSION_PSEUDOCOUNT)
        target_log2 = log2_expression(target, scale, _EXPRESSION_PSEUDOCOUNT)
    source_log2, target_log2, tested_as = _collapse_duplicate_transcripts(
        source_log2, target_log2, transcript_separator
    )
    try:
        if config.significance == "ttest":
            tested = gene_directions_from_replicates(
                source_log2,
                target_log2,
                p_value_cutoff=config.p_value_cutoff,
                p_adjust=config.p_adjust,
                min_abs_log2fc=config.min_abs_log2fc,
            )
        elif config.significance == "limma":
            tested = gene_directions_limma(
                source_log2,
                target_log2,
                p_value_cutoff=config.p_value_cutoff,
                p_adjust=config.p_adjust,
                min_abs_log2fc=config.min_abs_log2fc,
                min_b_statistic=config.min_b_statistic,
                paired=config.paired,
            )
        elif config.significance == "limma_voom":
            tested = gene_directions_limma_voom(
                source_log2,
                target_log2,
                p_value_cutoff=config.p_value_cutoff,
                p_adjust=config.p_adjust,
                min_abs_log2fc=config.min_abs_log2fc,
                min_b_statistic=config.min_b_statistic,
                paired=config.paired,
            )
        else:
            tested = gene_directions_by_fold_change(
                source_log2,
                target_log2,
                up_threshold=config.up_threshold,
                down_threshold=config.down_threshold,
            )
    except (ValueError, LimmaUnavailableError) as error:
        raise TransformationWorkflowError(str(error)) from error
    attrs = dict(tested.attrs)
    tested.index = [str(gene) for gene in tested.index]
    frame = tested.loc[list(tested_as.values())].copy()
    frame.index = list(tested_as)
    frame.insert(0, "tested_as", list(tested_as.values()))
    frame.attrs = {
        **attrs,
        "n_rows": len(tested_as),
        "n_tested": len(tested),
        "n_rows_merged": len(tested_as) - len(tested),
        "transcript_separator": transcript_separator,
    }
    return frame


def _build_candidates(
    model,
    config: TransformationWorkflowConfig,
) -> tuple[tuple[str, ...], dict[str, object]]:
    """The knockout universe for this config; see :func:`cmm.features.revert_candidates`."""

    from cmm.features.revert import revert_candidates

    return revert_candidates(
        model,
        perturbation=config.perturbation,
        exclude_blocked=config.candidates.exclude_blocked,
        exclude_essential=config.candidates.exclude_essential,
        essential_growth_fraction=config.candidates.essential_growth_fraction,
        collapse_coupled_sets=config.candidates.collapse_for(config.perturbation),
        explicit=config.candidates.explicit,
        transcript_separator=config.transcript_separator,
    )


#: What the run reads with ``cobra.io.read_sbml_model`` and archives byte-for-byte.
_SBML_SUFFIXES = (".xml", ".sbml", ".xml.gz", ".sbml.gz")


def _sbml_model_path(path: str | Path) -> Path:
    """The model file, refused up front unless it is SBML.

    The bundle archives the model as given and replays it with the SBML reader, so a COBRApy
    JSON or MATLAB model would otherwise fail deep inside the parser with no hint of the fix.
    """

    model_path = Path(path).expanduser()
    if not model_path.is_file():
        raise FileNotFoundError(f"model_path is not a file: {model_path}")
    if not model_path.name.lower().endswith(_SBML_SUFFIXES):
        raise ValueError(
            f"transformation workflow reads SBML models (.xml/.sbml); got {model_path.name}. "
            "Convert a COBRApy JSON model first: cobra.io.write_sbml_model("
            "cobra.io.load_json_model(path), 'model.xml')"
        )
    return model_path


def run_transformation_target_discovery(
    config: TransformationWorkflowConfig,
) -> TransformationWorkflowResult:
    """Run the six stages and, when ``output_dir`` is set, write a schema-v2 run bundle."""

    from cobra.io import read_sbml_model

    from cmm.core import solvers
    from cmm.core.provenance import run_provenance
    from cmm.features.revert import revert_targets
    from cmm.features.revert_epsilon import epsilons_from_samples
    from cmm.omics.differential import (
        drop_outside_context,
        reaction_directions,
        restrict_to_top_changed,
    )

    model = read_sbml_model(str(_sbml_model_path(config.model_path)))
    if config.solver:
        model.solver = config.solver

    preflight: list[PreflightRecord] = []

    def check(name: str, ok: bool, value: object, message: str) -> None:
        preflight.append(
            PreflightRecord(name, "pass" if ok else "warning", value, message)
        )

    # --- 01_preflight -------------------------------------------------------------------
    # The MIQP gate is a stop, not a warning: rmta_continuous is a different method and must
    # never stand in for a published one that the solver cannot run.
    solvers.require(
        "MIQP", model.solver.interface, feature=f"published {config.method.upper()}"
    )
    if config.direction.significance in LIMMA_TESTS:
        # A stop, like the MIQP gate: the test runs after the expensive reference stage, and
        # substituting the ordinary t-test would change the changed set.
        from cmm.omics.differential import (
            LimmaUnavailableError,
            limma_status,
            limma_voom_status,
        )

        voom = config.direction.significance == "limma_voom"
        try:
            limma_versions = limma_voom_status() if voom else limma_status()
        except LimmaUnavailableError as error:
            raise TransformationWorkflowError(str(error)) from error
        check(
            "limma_available",
            True,
            limma_versions,
            "significance='limma_voom' calls the Bioconductor limma and edgeR packages "
            "through Rscript"
            if voom
            else "significance='limma' calls the Bioconductor limma package through Rscript",
        )

    source_expression = _read_expression(
        Path(config.source_expression_path), config.expression_scale
    )
    target_expression = _read_expression(
        Path(config.target_expression_path), config.expression_scale
    )
    source_counts, target_counts = _read_counts(
        config, source_expression, target_expression
    )
    _check_platform(check, config, source_expression, target_expression)
    check(
        "replicates",
        min(source_expression.shape[1], target_expression.shape[1]) >= 2,
        [source_expression.shape[1], target_expression.shape[1]],
        "at least two replicates per state are needed for the published t-test",
    )
    for role, table in (("source", source_expression), ("target", target_expression)):
        _check_expression_scale(check, role, table, config.expression_scale)
        columns = table.attrs["columns"]
        notes = columns.warnings()
        check(
            f"{role}_sample_columns",
            not notes,
            {
                "samples": list(columns.samples),
                "ignored": list(columns.dropped),
                "identifier_like": list(columns.identifier_like),
            },
            "; ".join(notes)
            if notes
            else "every column after the gene id was read as one sample",
        )

    annotation: dict[str, str] = {}
    if config.gene_annotation_path is not None:
        annotation = _read_gene_annotation(Path(config.gene_annotation_path))
    model_genes = {gene.id for gene in model.genes}
    if config.gene_annotation_path is not None:
        named_genes = sum(
            1 for gene in model_genes if _annotated_name(gene, annotation)
        )
        check(
            "gene_annotation_coverage",
            named_genes > 0,
            {"model_genes": len(model_genes), "named": named_genes},
            f"{named_genes} of {len(model_genes)} model genes have a display symbol; the "
            "rest are labelled by id"
            if named_genes
            else "the gene annotation names no model gene; check its identifier system",
        )
    measured = set(source_expression.index) & set(target_expression.index)
    covered = model_genes & measured
    check(
        "gene_coverage",
        bool(model_genes) and len(covered) / len(model_genes) >= 0.5,
        {"model_genes": len(model_genes), "measured_in_model": len(covered)},
        "expression must cover the model's genes; a small overlap usually means the two use "
        "different identifier systems",
    )
    if not covered:
        raise TransformationWorkflowError(
            "no model gene appears in both expression files; check the identifier system"
        )

    medium_applied: dict[str, object] | None = None
    with model:
        if config.medium is not None:
            from cmm.core.media import apply_medium

            medium_applied = apply_medium(model, config.medium).to_provenance()
        if config.condition is not None:
            config.condition.apply_to(model)
        # A bound read, not a solve: on a genome-scale model "model as loaded" can leave most
        # exchanges open for uptake, which is a scientific statement rather than a default.
        exchanges = list(model.exchanges)
        # A medium reaches model.exchanges only; sinks open for uptake still feed the network
        # (Recon3D ships 95 at -1000), so they are counted beside the exchanges, not hidden.
        sinks_open = uncontrolled_uptake(model)
        data_coverage: dict[str, object] = {
            "model_genes": len(model_genes),
            "genes_measured_in_model": len(covered),
            "gene_coverage": len(covered) / len(model_genes) if model_genes else 0.0,
            "n_exchanges": len(exchanges),
            "n_exchanges_open_for_uptake": sum(
                1 for reaction in exchanges if permits_uptake(reaction)
            ),
            "n_sinks_open_for_uptake": len(sinks_open),
        }
        check(
            "uptake_outside_exchanges",
            not sinks_open,
            {"n": len(sinks_open), "reactions": list(sinks_open)},
            uncontrolled_uptake_message(sinks_open),
        )

        growth = model.slim_optimize()
        check(
            "growth",
            growth == growth and growth > 1e-9,
            float(growth) if growth == growth else None,
            "the model must grow under the requested condition",
        )

        # --- 02_reference ---------------------------------------------------------------
        # Stage results are logged as they are reached: the run bundle is written only after
        # the (long) scoring stage, and these are the numbers worth checking before it.
        logger.info(
            "reference: iMAT and %d samples (thinning %d) from its context model",
            config.reference_samples,
            config.reference_thinning,
        )
        gene_states, imat_state = _imat_state(
            model, source_expression, model_genes, config, "source"
        )
        reference = imat_state.to_flux_state("source_state_imat")
        imat_summary = imat_state.imat.summary()
        logger.info(
            "reference: genes high/moderate/low %s; iMAT %s, objective %s, reactions "
            "high %s / low %s; context model %d of %d reactions; v_ref nonzero %d",
            "/".join(
                str(gene_states.summary()[key])
                for key in ("n_high", "n_moderate", "n_low")
            ),
            imat_summary["status"],
            imat_summary["objective_value"],
            imat_summary["n_high_reactions"],
            imat_summary["n_low_reactions"],
            len(model.reactions) - len(imat_state.outside_context),
            len(model.reactions),
            sum(1 for value in imat_state.fluxes.values() if abs(value) > 1e-9),
        )
        check(
            "imat_pattern",
            imat_state.imat.n_matched > 0,
            imat_state.imat.summary(),
            "iMAT must match at least one highly or lowly expressed reaction; none means "
            "the discretisation left every gene moderate",
        )

        # --- 03_direction ---------------------------------------------------------------
        genes = _gene_directions(
            source_expression,
            target_expression,
            config.direction,
            config.expression_scale,
            config.transcript_separator,
            source_counts=source_counts,
            target_counts=target_counts,
        )
        gene_dirs = {gene: int(value) for gene, value in genes["direction"].items()}
        direction = reaction_directions(model, gene_dirs, reference=reference)
        n_labelled = len(direction.nonsteady())
        # A change on a reaction outside the source context model can never be met (the
        # authors' rxnFBS(rxnInactive) = 0); dropped before the top-N cut so it takes no slot.
        direction = drop_outside_context(direction, imat_state.outside_context)
        n_dropped_outside_context = len(
            direction.metadata.get("dropped_outside_context", ())  # type: ignore[arg-type]
        )
        if config.direction.top_n_changed is not None:
            direction = restrict_to_top_changed(
                model,
                direction,
                genes["log2_fold_change"].to_dict(),
                config.direction.top_n_changed,
                gene_p_values=genes["p_value"].to_dict()
                if config.direction.ranking == "p_value"
                else None,
            )
        if not direction.nonsteady():
            raise TransformationWorkflowError(
                "no reaction was labelled as changed; loosen the significance threshold or "
                "check that the two expression states differ"
            )
        n_changed = len(direction.nonsteady())
        logger.info(
            "direction: %d genes changed; %d reactions labelled, %d outside the context "
            "model dropped, %d changed (up %d / down %d)",
            int(genes.drop_duplicates("tested_as")["significant"].sum()),
            n_labelled,
            n_dropped_outside_context,
            n_changed,
            len(direction.forward()),
            len(direction.backward()),
        )
        low, high = PUBLISHED_CHANGED_SET_RANGE
        # The papers tune their filters until 100-200 reactions are changed; whether a run
        # lands there is a fact about the data, so it is checked on the actual count.
        check(
            "changed_set_size",
            low <= n_changed <= high,
            n_changed,
            f"Yizhak et al. and Valcárcel et al. use {low}-{high} changed reactions; outside "
            "that range, adjust p_value_cutoff, p_adjust, min_b_statistic or top_n_changed "
            "and say so",
        )
        direction_summary = {
            "significance": config.direction.significance,
            "p_adjust": config.direction.p_adjust,
            "min_abs_log2fc": config.direction.min_abs_log2fc,
            "min_b_statistic": config.direction.min_b_statistic,
            "paired": config.direction.paired,
            "n_genes_compared": int(len(genes)),
            "n_genes_significant": int(genes["significant"].sum()),
            # Duplicate transcript rows are tested once; these say how many tests ran.
            "n_rows_tested": int(genes.attrs.get("n_tested", len(genes))),
            "n_rows_merged_as_duplicate_transcripts": int(
                genes.attrs.get("n_rows_merged", 0)
            ),
            "n_tested_significant": int(
                genes.drop_duplicates("tested_as")["significant"].sum()
            ),
            **({"limma": dict(genes.attrs["limma"])} if "limma" in genes.attrs else {}),
            "n_reactions_labelled": n_labelled,
            "n_dropped_outside_context": n_dropped_outside_context,
            "n_reactions_changed": n_changed,
            "changed_set_in_published_range": low <= n_changed <= high,
            "ranking": config.direction.ranking,
            "top_n_changed": config.direction.top_n_changed,
            "gene_states": gene_states.summary(),
            "imat": imat_state.imat.summary(),
            **dict(direction.metadata),
        }

        # --- 04_candidates --------------------------------------------------------------
        candidates, filtering = _build_candidates(model, config)
        if not candidates:
            raise TransformationWorkflowError(
                "the candidate filters removed every knockout; relax exclude_blocked or "
                "exclude_essential"
            )

        # --- 05_transformation ----------------------------------------------------------
        epsilon: float | Mapping[str, float]
        epsilon_rows: tuple[Mapping[str, object], ...] = ()
        if config.epsilon == "per_reaction":
            assert imat_state.samples is not None
            thresholds = epsilons_from_samples(
                imat_state.samples,
                sorted(direction.nonsteady()),
                metadata=imat_state.metadata,
            )
            epsilon = thresholds.epsilons
            epsilon_rows = tuple(thresholds.to_frame().to_dict("records"))
            epsilon_summary = thresholds.summary()
            direction_summary["epsilon_summary"] = epsilon_summary
            logger.info(
                "epsilon: %s reactions, minimum %s, median %s, maximum %s, %s at the floor",
                epsilon_summary.get("n_reactions"),
                epsilon_summary.get("minimum"),
                epsilon_summary.get("median"),
                epsilon_summary.get("maximum"),
                epsilon_summary.get("n_floored"),
            )
        else:
            epsilon = config.epsilon
        ranking = revert_targets(
            model,
            None,
            reference,
            direction,
            targets=candidates,
            method=config.method,
            alpha=config.alpha,
            epsilon=epsilon,
            parameter_k=config.parameter_k,
            perturbation=config.perturbation,
            transcript_separator=config.transcript_separator,
            processes=config.processes,
            threads_per_worker=config.threads_per_worker,
            miqp_work_limit=config.miqp_work_limit,
        )
        # Only rMTA computes bTS, mTS and wTS as separate quantities. For MTA the same score
        # is returned in all four slots, so emitting them as columns would present one number
        # as three independent measurements that happen to agree.
        components: tuple[str, ...] = (
            ("bTS", "mTS", "wTS") if config.method == "rmta" else ()
        )
        # Whether each candidate's MIQP solves were proven optimal or stopped at the
        # deterministic work limit with the incumbent scored (``revert.MIQP_WORK_LIMIT``).
        components += (
            ("miqp_proven_optimal", "miqp_gap")
            if config.method in {"rmta", "mta", "mta_miqp"}
            else ()
        )

        # The name column appears only when something named a target, so a reconstruction
        # that names nothing and a run without an annotation write the table they always did.
        def display_name(target) -> str:
            if annotation:
                annotated = _annotated_name(target.target_id, annotation)
                if annotated:
                    return annotated
            return target.target_name or ""

        named = any(display_name(target) for target in ranking.targets)
        rows = tuple(
            {
                "target_id": target.target_id,
                **({"target_name": display_name(target)} if named else {}),
                "score": float(target.score),
                "rank": index + 1,
                **{
                    key: float((target.detail or {})[key])
                    for key in components
                    if isinstance((target.detail or {}).get(key), (int, float))
                },
            }
            for index, target in enumerate(ranking.sorted().targets)
        )

        # --- 07_mechanism (solved here, while the model still carries the condition) ------
        mechanism_summary: tuple[Mapping[str, object], ...] = ()
        mechanism_changes: tuple[Mapping[str, object], ...] = ()
        explained = [
            row
            for row in rows
            if math.isfinite(float(row["score"]))  # type: ignore[arg-type]
        ][: config.explain_top_n]
        if explained:
            from cmm.features.revert_mechanism import knockout_mechanism

            mechanism = knockout_mechanism(
                model,
                reference,
                direction,
                [str(row["target_id"]) for row in explained],
                perturbation=config.perturbation,
                epsilon=epsilon,
                transcript_separator=config.transcript_separator,
                threads_per_worker=config.threads_per_worker,
            )
            labels = {
                str(row["target_id"]): (row["rank"], row.get("target_name", ""))
                for row in explained
            }
            mechanism_summary = tuple(
                {
                    "rank": labels[str(item["target_id"])][0],
                    **(
                        {"target_name": labels[str(item["target_id"])][1]}
                        if named
                        else {}
                    ),
                    **item,
                }
                for item in mechanism.summary_frame().to_dict("records")
            )
            mechanism_changes = tuple(mechanism.to_frame().to_dict("records"))

        # --- 06_validation --------------------------------------------------------------
        baseline: tuple[Mapping[str, object], ...] = ()
        sweep: tuple[Mapping[str, object], ...] = ()
        if config.validation.enabled:
            if config.validation.run_moma_baseline:
                baseline = _moma_baseline(
                    model,
                    reference,
                    target_expression,
                    candidates,
                    config,
                )
            sweep = _epsilon_sweep(
                model, reference, direction, candidates, config, rows
            )

    decomposition = _score_decomposition(rows) if config.method == "rmta" else ()
    structure = _ranking_structure(ranking.metadata, rows, decomposition, baseline)

    provenance = {
        **run_provenance(model, method=f"transformation_{config.method}"),
        **config.to_provenance(),
        "reference_provenance": reference.provenance,
        "reference_state": dict(imat_state.metadata),
        "direction_provenance": dict(direction.metadata),
        "ranking_provenance": dict(ranking.metadata),
        **({"medium_applied": medium_applied} if medium_applied is not None else {}),
    }
    result = TransformationWorkflowResult(
        config=config,
        provenance=provenance,
        preflight=tuple(preflight),
        reference_fluxes=dict(reference.fluxes),
        direction=dict(direction.directions),
        candidates=candidates,
        ranking=rows,
        moma_baseline=baseline,
        epsilon_sweep=sweep,
        candidate_filtering=filtering,
        direction_summary=direction_summary,
        reaction_epsilons=epsilon_rows,
        gene_states=tuple(gene_states.to_frame().to_dict("records")),
        reference_pattern=tuple(imat_state.to_frame().to_dict("records")),
        score_decomposition=decomposition,
        ranking_structure=structure,
        data_coverage=data_coverage,
        mechanism_summary=mechanism_summary,
        mechanism_changes=mechanism_changes,
        run_directory=None,
    )
    if config.output_dir is None:
        return result
    return _export(result, genes, model)


def _write_reproduction_scripts(
    writer: Any,
    result: TransformationWorkflowResult,
    *,
    root: Path,
    model_relative: str,
    expression_relatives: Mapping[str, str],
) -> None:
    """Write the three entry points that make the directory replayable on its own.

    Months later the run directory is all that survives; a bundle that cannot say how to
    re-run, re-render or re-check itself leaves that to whoever finds it.
    """

    from dataclasses import asdict

    from cmm.workflows._bundle import _jsonable

    config_payload = cast(dict[str, object], _jsonable(asdict(result.config)))
    config_payload["model_path"] = f"../{model_relative}"
    config_payload.update(
        {field: f"../{relative}" for field, relative in expression_relatives.items()}
    )
    config_payload["output_dir"] = f"../../{root.name}__reproduced"
    config_payload["overwrite"] = False
    writer.json(
        "scripts/transformation_config.json",
        config_payload,
        stage="scripts",
        role="reproduction_config",
    )
    writer.text(
        "scripts/reproduce.py",
        """#!/usr/bin/env python3
from __future__ import annotations

import argparse
from dataclasses import replace
from pathlib import Path

from cmm.workflows.transformation import (
    TransformationWorkflowConfig,
    run_transformation_target_discovery,
)

HERE = Path(__file__).resolve().parent


def main() -> int:
    parser = argparse.ArgumentParser(description="Reproduce this CMM transformation run")
    parser.add_argument("--output-dir", type=Path, help="Override the sibling output directory")
    args = parser.parse_args()
    config = TransformationWorkflowConfig.from_json(HERE / "transformation_config.json")
    if args.output_dir is not None:
        config = replace(config, output_dir=args.output_dir.resolve(), overwrite=False)
    result = run_transformation_target_discovery(config)
    print(result.run_directory)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
""",
        stage="scripts",
        role="reproduce_script",
        executable=True,
    )
    writer.text(
        "scripts/render.py",
        """#!/usr/bin/env python3
from pathlib import Path

from cmm.reporting import render_transformation_report

RUN_DIR = Path(__file__).resolve().parents[1]
report = render_transformation_report(RUN_DIR)
print(report.report_standalone_html)
""",
        stage="scripts",
        role="render_script",
        executable=True,
    )
    writer.text(
        "scripts/validate.py",
        """#!/usr/bin/env python3
import json
from pathlib import Path

from cmm.reporting import validate_transformation_run

RUN_DIR = Path(__file__).resolve().parents[1]
report = validate_transformation_run(RUN_DIR)
print(json.dumps({"valid": report.valid, "issues": report.issues, "warnings": report.warnings}, indent=2))
raise SystemExit(0 if report.valid else 1)
""",
        stage="scripts",
        role="validate_script",
        executable=True,
    )


def _moma_baseline(model, reference, target_expression, candidates, config):
    """The MOMA comparison Yizhak et al. report as markedly inferior to MTA.

    It needs a target *flux* vector rather than a direction map, so the target expression is
    put through the same discretisation, iMAT and sampling that produced v_ref. Reproducing
    the contrast is what shows a ranking's signal comes from the method rather than from the
    inputs.
    """

    from cmm.features.revert_reference import IMATReferenceError
    from cmm.features.transformation import transformation_targets

    # Same construction as v_ref, so the two states differ only in their expression.
    try:
        _, imat_state = _imat_state(
            model,
            target_expression,
            {gene.id for gene in model.genes},
            config,
            "target",
        )
    except (IMATReferenceError, TransformationWorkflowError):
        return ()
    target_state = imat_state.to_flux_state("target_state_imat")
    ranking = transformation_targets(
        model,
        reference,
        target_state,
        method="moma",
        perturbation=config.perturbation,
        targets=list(candidates),
        order=2,
        transcript_separator=config.transcript_separator,
    )
    named = any(t.target_name for t in ranking.targets)
    return tuple(
        {
            "target_id": t.target_id,
            **({"target_name": t.target_name} if named else {}),
            "moma_score": float(t.score),
            "status": t.status,
            "rank": i + 1,
        }
        for i, t in enumerate(ranking.sorted().targets)
    )


def _score_decomposition(
    rows: Sequence[Mapping[str, object]],
) -> tuple[Mapping[str, object], ...]:
    """Split each rMTA score into its Equation 9 branch, with no extra solve.

    When the amplification branch (``bTS > 0``, ``mTS > 0``, ``wTS < 0``) does not fire,
    ``rTS = mTS``; ranking the same candidates by ``mTS`` alone therefore shows how much of
    the ordering is the MOMA component. ``rank_mTS`` breaks ties on target id, the same rule
    the ranking itself uses, so the two ranks are comparable.
    """

    scored = []
    for row in rows:
        values = [row.get(key) for key in ("bTS", "mTS", "wTS", "score")]
        if all(isinstance(v, (int, float)) and math.isfinite(v) for v in values):
            scored.append(row)
    by_moma = sorted(scored, key=lambda r: (-float(r["mTS"]), str(r["target_id"])))  # type: ignore[arg-type]
    moma_rank = {str(r["target_id"]): i + 1 for i, r in enumerate(by_moma)}
    decomposition = []
    for row in scored:
        b, m, w = (float(row[key]) for key in ("bTS", "mTS", "wTS"))  # type: ignore[arg-type]
        target = str(row["target_id"])
        rank_rts = int(row["rank"])  # type: ignore[call-overload]
        decomposition.append(
            {
                "target_id": target,
                **({"target_name": row["target_name"]} if "target_name" in row else {}),
                "bTS": b,
                "mTS": m,
                "wTS": w,
                "rTS": float(row["score"]),  # type: ignore[arg-type]
                "amplified": b > 0 and m > 0 and w < 0,
                "rank_rTS": rank_rts,
                "rank_mTS": moma_rank[target],
                "rank_delta": moma_rank[target] - rank_rts,
            }
        )
    return tuple(decomposition)


def _spearman(left: Sequence[float], right: Sequence[float]) -> float | None:
    """Spearman's rho, or ``None`` where it is undefined (fewer than 3 or a constant)."""

    from scipy import stats

    if len(left) < 3 or len(set(left)) < 2 or len(set(right)) < 2:
        return None
    rho = float(stats.spearmanr(left, right).statistic)
    return rho if math.isfinite(rho) else None


def _ranking_structure(
    metadata: Mapping[str, object],
    rows: Sequence[Mapping[str, object]],
    decomposition: Sequence[Mapping[str, object]],
    baseline: Sequence[Mapping[str, object]],
) -> dict[str, object]:
    """The facts a reader needs before quoting a top-*k* from this ranking."""

    structure: dict[str, object] = {
        "n_scored": len(rows),
        "n_distinct_scores": metadata.get("n_distinct_scores"),
        "largest_tie_block": metadata.get("largest_tie_block"),
        "n_impossible_masked": metadata.get("n_impossible_masked"),
    }
    if "n_impossible_masked_reversed" in metadata:
        structure["n_impossible_masked_reversed"] = metadata[
            "n_impossible_masked_reversed"
        ]
    if decomposition:
        structure["n_amplified"] = sum(1 for row in decomposition if row["amplified"])
        structure["spearman_rTS_vs_mTS"] = _spearman(
            [float(row["rTS"]) for row in decomposition],  # type: ignore[arg-type]
            [float(row["mTS"]) for row in decomposition],  # type: ignore[arg-type]
        )
    solved = {
        str(row["target_id"]): int(row["rank"])  # type: ignore[call-overload]
        for row in baseline
        if row.get("status") in (None, "", "optimal")
        and math.isfinite(float(row["moma_score"]))  # type: ignore[arg-type]
    }
    if solved:
        paired = [
            (int(row["rank"]), solved[str(row["target_id"])])  # type: ignore[call-overload]
            for row in rows
            if str(row["target_id"]) in solved
        ]
        structure["spearman_rank_vs_moma_baseline"] = _spearman(
            [float(a) for a, _ in paired], [float(b) for _, b in paired]
        )
    return structure


def _epsilon_sweep(model, reference, direction, candidates, config, base_rows):
    """Re-rank at each swept epsilon and report how far each top candidate moves.

    Both source papers report this sensitivity. Each swept value is applied to every changed
    reaction, so the sweep tests the ranking's dependence on the threshold's scale.
    """

    from cmm.features.revert import revert_targets

    if not config.validation.epsilon_sweep:
        return ()
    base_rank = {row["target_id"]: row["rank"] for row in base_rows}
    out: list[Mapping[str, object]] = []
    for epsilon in config.validation.epsilon_sweep:
        ranking = revert_targets(
            model,
            None,
            reference,
            direction,
            targets=list(candidates),
            method=config.method,
            alpha=config.alpha,
            epsilon=epsilon,
            parameter_k=config.parameter_k,
            perturbation=config.perturbation,
            transcript_separator=config.transcript_separator,
            processes=config.processes,
            threads_per_worker=config.threads_per_worker,
            miqp_work_limit=config.miqp_work_limit,
        )
        for index, target in enumerate(ranking.sorted().targets):
            out.append(
                {
                    "epsilon": epsilon,
                    "target_id": target.target_id,
                    "score": float(target.score),
                    "rank": index + 1,
                    "rank_at_configured_epsilon": base_rank.get(target.target_id),
                }
            )
    return tuple(out)


def _export(
    result: TransformationWorkflowResult,
    genes: "pd.DataFrame",
    model,
) -> TransformationWorkflowResult:
    """Write the schema-v2 run bundle: one manifest, one role per artifact."""

    import json as _json
    import shutil
    from dataclasses import asdict, replace

    import pandas as pd
    from cobra.io import write_sbml_model

    from cmm.workflows._bundle import ArtifactRecord, _ArtifactWriter, _jsonable

    config = result.config
    if config.output_dir is None:  # guarded by the caller; kept as an invariant check
        raise TransformationWorkflowError("cannot export a run with no output_dir")
    root = Path(config.output_dir).resolve()
    if root.exists() and not root.is_dir():
        raise FileExistsError(f"output path exists and is not a directory: {root}")
    if root.exists() and any(root.iterdir()) and not config.overwrite:
        raise FileExistsError(
            f"output directory is not empty: {root}; choose a new directory or set "
            "overwrite=True"
        )
    # Capture input bytes before cleanup, including when an in-place rerun reads its own
    # archived model and expression tables.
    model_path = Path(config.model_path)
    model_bytes = model_path.read_bytes() if model_path.is_file() else None
    expression_inputs = {
        field: (Path(path).suffix or ".csv", Path(path).read_bytes())
        for field, path in (
            ("source_expression_path", config.source_expression_path),
            ("target_expression_path", config.target_expression_path),
            ("source_counts_path", config.source_counts_path),
            ("target_counts_path", config.target_counts_path),
        )
        if path is not None
    }
    annotation_bytes = (
        Path(config.gene_annotation_path).read_bytes()
        if config.gene_annotation_path is not None
        else None
    )
    if config.overwrite:
        # Remove only workflow-owned paths, so permission to rerun is never permission to
        # delete a user's unrelated files that happen to share the directory.
        for relative in (
            *_STAGE_DIRECTORIES,
            "00_config.json",
            "00_provenance.json",
            "00_summary.json",
            "00_manifest.json",
        ):
            owned = root / relative
            if owned.is_symlink() or owned.is_file():
                owned.unlink()
            elif owned.is_dir():
                shutil.rmtree(owned)
    root.mkdir(parents=True, exist_ok=True)
    for directory in _STAGE_DIRECTORIES:
        (root / directory).mkdir(parents=True, exist_ok=True)

    writer = _ArtifactWriter(root, error_type=TransformationWorkflowError)

    model_relative = f"model/{model_path.name}"
    if model_bytes is not None:
        (root / model_relative).write_bytes(model_bytes)
    else:
        write_sbml_model(model, str(root / model_relative))
    writer.existing(
        model_relative,
        stage="model",
        role="model",
        media_type="application/sbml+xml",
    )

    expression_relatives: dict[str, str] = {}
    for input_field, (suffix, payload) in expression_inputs.items():
        role = input_field.removesuffix("_path")
        relative = f"inputs/{role}{suffix}"
        (root / relative).write_bytes(payload)
        expression_relatives[input_field] = relative
        writer.existing(
            relative,
            stage="inputs",
            role=role,
            media_type="text/tab-separated-values" if suffix == ".tsv" else "text/csv",
        )
    # Archived beside the expression so a relocated bundle still labels its own figures.
    if annotation_bytes is not None:
        suffix = Path(str(config.gene_annotation_path)).suffix or ".csv"
        relative = f"inputs/gene_annotation{suffix}"
        (root / relative).write_bytes(annotation_bytes)
        expression_relatives["gene_annotation_path"] = relative
        writer.existing(
            relative,
            stage="inputs",
            role="gene_annotation",
            media_type="text/tab-separated-values" if suffix == ".tsv" else "text/csv",
        )

    writer.csv(
        "01_preflight/preflight.csv",
        pd.DataFrame([asdict(record) for record in result.preflight]),
        stage="01_preflight",
        role="preflight",
    )
    writer.csv(
        "02_reference/source_reference_fluxes.csv",
        pd.DataFrame(
            {
                "reaction_id": list(result.reference_fluxes),
                "flux": list(result.reference_fluxes.values()),
            }
        ),
        stage="02_reference",
        role="source_reference_fluxes",
        method="imat_sampling_mean",
    )
    writer.csv(
        "02_reference/gene_expression_states.csv",
        pd.DataFrame(
            list(result.gene_states),
            columns=["gene_id", "state", "high_fraction", "low_fraction"],
        ),
        stage="02_reference",
        role="gene_expression_states",
        method="rmta_discretisation",
    )
    writer.csv(
        "02_reference/imat_reference_pattern.csv",
        pd.DataFrame(
            list(result.reference_pattern),
            columns=[
                "reaction_id",
                "expression_state",
                "activity",
                "imat_flux",
                "pattern_lower_bound",
                "pattern_upper_bound",
                "v_ref",
            ],
        ),
        stage="02_reference",
        role="imat_reference_pattern",
        method="imat",
    )
    writer.csv(
        "03_direction/gene_differential_expression.csv",
        genes.reset_index().rename(columns={"index": "gene_id"}),
        stage="03_direction",
        role="gene_differential_expression",
        method=config.direction.significance,
    )
    writer.csv(
        "03_direction/reaction_direction_map.csv",
        pd.DataFrame(
            {
                "reaction_id": list(result.direction),
                "direction": list(result.direction.values()),
            }
        ),
        stage="03_direction",
        role="reaction_direction_map",
    )
    writer.csv(
        "04_candidates/candidates.csv",
        pd.DataFrame({"target_id": list(result.candidates)}),
        stage="04_candidates",
        role="transformation_candidates",
    )
    writer.csv(
        "05_transformation/reaction_epsilons.csv",
        pd.DataFrame(
            list(result.reaction_epsilons),
            columns=[
                "reaction_id",
                "sample_std",
                "t_test_epsilon",
                "epsilon",
                "floored",
            ],
        ),
        stage="05_transformation",
        role="reaction_epsilons",
        method="sampled_t_test",
        status="complete" if result.reaction_epsilons else "skipped",
        reason=None
        if result.reaction_epsilons
        else f"a single epsilon of {config.epsilon} was used for every reaction",
    )
    writer.csv(
        "05_transformation/transformation_ranking.csv",
        pd.DataFrame(list(result.ranking)),
        stage="05_transformation",
        role="transformation_ranking",
        method=config.method,
    )
    writer.csv(
        "06_validation/moma_baseline.csv",
        pd.DataFrame(list(result.moma_baseline)),
        stage="06_validation",
        role="moma_baseline",
        method="moma",
        status="complete" if result.moma_baseline else "skipped",
        reason=None if result.moma_baseline else "run_moma_baseline was disabled",
    )
    writer.csv(
        "06_validation/score_decomposition.csv",
        pd.DataFrame(
            list(result.score_decomposition),
            columns=None
            if result.score_decomposition
            else [
                "target_id",
                "bTS",
                "mTS",
                "wTS",
                "rTS",
                "amplified",
                "rank_rTS",
                "rank_mTS",
                "rank_delta",
            ],
        ),
        stage="06_validation",
        role="score_decomposition",
        method="rmta_equation_9",
        status="complete" if result.score_decomposition else "skipped",
        reason=None
        if result.score_decomposition
        else (
            "MTA computes one score per candidate; the bTS/mTS/wTS decomposition exists "
            "only for rMTA"
            if config.method != "rmta"
            else "no candidate has finite bTS, mTS and wTS"
        ),
    )
    writer.csv(
        "06_validation/epsilon_sensitivity.csv",
        pd.DataFrame(list(result.epsilon_sweep)),
        stage="06_validation",
        role="epsilon_sensitivity",
        status="complete" if result.epsilon_sweep else "skipped",
        reason=None
        if result.epsilon_sweep
        else "no epsilon_sweep values were configured",
    )

    mechanism_reason = (
        "explain_top_n is 0"
        if config.explain_top_n == 0
        else "no candidate has a finite score to explain"
    )
    writer.csv(
        "07_mechanism/knockout_mechanism.csv",
        pd.DataFrame(list(result.mechanism_summary)),
        stage="07_mechanism",
        role="knockout_mechanism",
        method="moma_qp",
        status="complete" if result.mechanism_summary else "skipped",
        reason=None if result.mechanism_summary else mechanism_reason,
    )
    writer.csv(
        "07_mechanism/knockout_reaction_changes.csv",
        pd.DataFrame(list(result.mechanism_changes)),
        stage="07_mechanism",
        role="knockout_reaction_changes",
        method="moma_qp",
        status="complete" if result.mechanism_changes else "skipped",
        reason=None
        if result.mechanism_changes
        else (
            mechanism_reason
            if not result.mechanism_summary
            else "no explained knockout had an optimal MOMA solve"
        ),
    )

    exported_config = cast(dict[str, object], _jsonable(asdict(config)))
    exported_config["model_path"] = model_relative
    exported_config.update(expression_relatives)
    exported_config["output_dir"] = "."
    writer.json(
        "00_config.json", exported_config, stage="root", role="workflow_configuration"
    )
    writer.json(
        "00_provenance.json",
        {
            **result.provenance,
            "model_path": model_relative,
            **{
                field.removesuffix("_path"): relative
                for field, relative in expression_relatives.items()
            },
        },
        stage="root",
        role="provenance",
    )
    writer.json("00_summary.json", result.summary(), stage="root", role="summary")

    _write_reproduction_scripts(
        writer,
        result,
        root=root,
        model_relative=model_relative,
        expression_relatives=expression_relatives,
    )

    manifest_record = ArtifactRecord(
        path="00_manifest.json",
        stage="root",
        role="authoritative_artifact_manifest",
        media_type="application/json",
    )
    records = (*writer.records, manifest_record)
    manifest = {
        "schema_version": 2,
        "workflow": "transformation_target_discovery",
        "status": "complete"
        if all(record.status == "complete" for record in writer.records)
        else "partial",
        "artifacts": {
            record.role: {
                key: value for key, value in asdict(record).items() if value is not None
            }
            for record in records
        },
    }
    (root / "00_manifest.json").write_text(
        _json.dumps(_jsonable(manifest), indent=2, sort_keys=True, ensure_ascii=False)
        + "\n",
        encoding="utf-8",
    )
    return replace(result, run_directory=root)
