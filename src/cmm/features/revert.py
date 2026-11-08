"""Revert-metabolism: normalization-target prediction via published MTA/rMTA.

Predicts gene/reaction knockouts that move a perturbed (e.g. disease) metabolic state back
toward a reference (e.g. healthy) state. This is the inverse of the production-design
services: instead of pushing flux toward a product, it ranks interventions by how well they
transform the source flux distribution in the direction implied by two-state expression.

``rmta`` follows Valcárcel et al. (2019) and the COBRA Toolbox ``rMTA.m`` workflow: an MTA
MIQP for the best direction, a MOMA QP, an MTA MIQP with the direction reversed for the worst
case, the published L1 transformation score, and Equation 9 with ``parameterK=100``. ``mta``
is the single published MTA MIQP (Yizhak et al. 2013). The previous all-continuous
approximation remains available only under the explicit name ``rmta_continuous`` so its
results cannot be mistaken for rMTA.

**Deviations from the published pipelines, disclosed rather than changed.**

1. ``epsilon`` is either one scalar for every changed reaction or a per-reaction mapping.
   Yizhak et al. and Valcárcel et al. derive the per-reaction value from a *sampled* source
   distribution with 1e-3 as a floor; :func:`cmm.features.revert_epsilon.epsilons_from_samples`
   applies that rule to the samples behind an iMAT reference state
   (:func:`cmm.features.revert_reference.imat_reference_state`). A scalar keeps CMM's
   earlier behaviour, and the provenance records which form was used.
2. For ``rmta``, the impossible-change mask is applied to the *already reversed* direction map
   when building the worst-case problem, whereas the COBRA Toolbox masks in preprocessing
   (``diffexprs2rxnFBS.m``) and reverses the masked map. The two orders disagree for an
   inactive irreversible reaction: a raw ``+1`` becomes ``0`` here and ``-1`` there, and a raw
   ``-1`` becomes ``+1`` here and ``0`` there. Masking after the swap is the physically
   consistent reading — a backward move on an inactive irreversible reaction is impossible in
   either frame — but it is not the reference implementation's order, and it changes ``wTS``
   and therefore Equation 9's branch. Unverified against ``rMTA.m`` itself.
3. ``reference_state`` is a plain :class:`~cmm.core.flux_state.FluxState` argument; this
   module does not build it. SC-02 and the GUI pass the papers' iMAT-plus-sampling mean from
   :func:`cmm.features.revert_reference.imat_reference_state`, whose remaining differences
   from the published runs are listed there.
4. The published transformation score divides by the steady-set L1 deviation, which is zero
   for a large fraction of candidates on small models (38 of 69 on ``e_coli_core``) and makes
   the score ``±inf``. The denominator is floored at ``epsilon`` — the method's own threshold
   for a change that counts — so the score stays finite and orderable. See
   :func:`_transformation_score`.
"""

from __future__ import annotations

from collections import Counter
import logging
import math
import multiprocessing
import time
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from typing import Literal

from cobra import Model

from cmm.core import solvers
from cmm.core.condition import Condition
from cmm.core.flux_state import FluxState
from cmm.core.results import TargetRanking, TargetScore
from cmm.core.provenance import run_provenance
from cmm.features._perturbation import (
    Perturbation,
    apply_perturbation,
    gene_perturbations,
    grouped_gene_perturbations,
    knockout_perturbations,
    perturbation_provenance,
    reaction_perturbations,
    target_display_name,
)
from cmm.omics.differential import DirectionMap

RevertMethod = Literal["rmta", "mta", "mta_miqp", "rmta_continuous"]

logger = logging.getLogger(__name__)

#: Flux change a changed reaction must clear, measured from the source reference, before the
#: move counts as a success, when no per-reaction map is given. It is also the value a map
#: falls back to for a reaction it omits, and Valcárcel et al.'s minimum. Yizhak et al. derive
#: the threshold per reaction from a sampled reference distribution; see
#: :func:`cmm.features.revert_epsilon.epsilons_from_samples`.
DEFAULT_EPSILON = 1e-3

#: One threshold for every changed reaction, or one per reaction id.
Epsilon = float | Mapping[str, float]


def _epsilon_for(epsilon: Epsilon, rid: str) -> float:
    """The threshold for one reaction; a mapping falls back to :data:`DEFAULT_EPSILON`."""

    if isinstance(epsilon, Mapping):
        return float(epsilon.get(rid, DEFAULT_EPSILON))
    return float(epsilon)


def _steady_floor(epsilon: Epsilon) -> float:
    """The transformation-score denominator floor: the smallest threshold in use."""

    if isinstance(epsilon, Mapping):
        return min((float(v) for v in epsilon.values()), default=DEFAULT_EPSILON)
    return float(epsilon)


def tie_structure(scored: Sequence[TargetScore]) -> dict[str, object]:
    """How much of a ranking is actually ordered, as opposed to alphabetical.

    :meth:`TargetRanking.sorted` breaks equal scores on ``target_id``, so a top-k taken
    inside a tie block is a slice of the alphabet. Reporting the block sizes is what lets a
    reader tell the two apart; it is cheap and belongs in every ranking's provenance.
    """

    if not scored:
        return {
            "n_distinct_scores": 0,
            "largest_tie_block": 0,
            "score_resolution": 0.0,
        }
    counts = Counter(round(target.score, 9) for target in scored)
    return {
        "n_distinct_scores": len(counts),
        "largest_tie_block": max(counts.values()),
        "score_resolution": len(counts) / len(scored),
    }


@dataclass(frozen=True)
class _Scores:
    moma: float
    best: float
    worst: float
    robust: float
    status: str
    #: Largest relative MIP gap over the candidate's MIQP solves (0 < gap <= MIPGap when
    #: proven optimal); ``nan`` for a method without a MIQP or a failed solve.
    miqp_gap: float = float("nan")


def _miqp_detail(scores: _Scores) -> dict[str, float]:
    """Per-candidate MIQP outcome as numeric detail columns.

    ``miqp_proven_optimal`` is 1 when every MIQP solve was proven optimal and 0 when one stopped
    at the work limit (its incumbent scored) or failed; ``miqp_gap`` is the largest
    relative MIP gap, omitted when no gap is known.
    """

    detail = {"miqp_proven_optimal": 1.0 if scores.status == "optimal" else 0.0}
    if not math.isnan(scores.miqp_gap):
        detail["miqp_gap"] = scores.miqp_gap
    return detail


def _sign(x: float, tol: float = 1e-9) -> int:
    if x > tol:
        return 1
    if x < -tol:
        return -1
    return 0


def _target_reactions(model: Model, reference: FluxState) -> list[str]:
    present = {r.id for r in model.reactions}
    return [rid for rid in reference.reactions() if rid in present]


#: Solver settings for the MTA/rMTA solves, per problem class. optlang's defaults are primal
#: simplex with presolve off. On Recon3D (matrix coefficients 1e-4 to 8e4) presolve off makes
#: Gurobi report the MOMA QP and the MTA MIQP *unbounded* — a sum of squares cannot be — and
#: every candidate scores -inf. Presolve is therefore on for both classes. The algorithm differs
#: by class, chosen by solving the 27 QP/MIQP problems of nine Recon3D candidates under each
#: setting (``TODO_after_reproducibility_runs.md`` §4):
#:
#: - MOMA QP: dual simplex solved all nine to optimality, with an exact 0 for knockouts the
#:   reference already satisfies. Primal simplex reported 3 of 9 *infeasible or unbounded*; a
#:   barrier solve (the backends' automatic choice for a QP) ends without crossover, and its
#:   ~1e-5 residual, divided by a steady-set deviation floored at epsilon, turns an exact zero
#:   mTS into 0.23 on ``branched_model``.
#: - MTA MIQP: the backend's automatic choice solved all 18 to proven optimality; forcing primal
#:   or dual simplex left some unproven after 15 minutes. The algorithm only affects the node
#:   relaxations here, and every setting that finished reached the same optimum.
SOLVER_SETTINGS: dict[str, dict[str, str]] = {
    "qp": {"presolve": "auto", "qp_method": "dual"},
    "miqp": {"presolve": "auto", "qp_method": "auto"},
}

#: Deterministic budget for one MTA MIQP, in Gurobi work units (~1 s of single-thread work,
#: but a count of operations rather than a clock). Proving an MTA optimum can take far longer
#: than finding it, and nothing else bounds a genome-scale run: one unproven candidate holds a
#: worker indefinitely. A *work* limit, unlike a time limit, stops at the same point however
#: loaded the machine is, so a run that hits it still reproduces exactly. The value is
#: about twice the most any of the 18 MIQPs of nine Recon3D candidates needed to be proven optimal
#: (4,936 units, 25 min on 2 threads; median ~600 units).
#: A solve that reaches the budget keeps its incumbent, is reported as ``work_limit`` with its
#: relative MIP gap, and is counted in ``n_work_limited``; it is not presented as optimal.
#: Backends without a work limit (CPLEX, GLPK) solve without one.
MIQP_WORK_LIMIT: float = 10_000.0

#: Solve statuses whose solution is scored: optimal, or the best solution found within the
#: MIQP work limit.
_SCORED_STATUSES = frozenset({"optimal", "work_limit"})


def _configure_solve(
    model: Model, problem_class: str, threads: int | None
) -> dict[str, object]:
    """Apply ``SOLVER_SETTINGS[problem_class]`` and the thread cap; return what to restore.

    Settings the backend does not expose (GLPK has no QP method) are left at its default. The
    thread cap has to be applied to every problem that is solved, not once to the caller's
    model: ``_mta_miqp`` solves on ``model.copy()``, and optlang's copy does not carry a
    backend thread parameter across.
    """

    configuration = model.solver.configuration
    previous: dict[str, object] = {}
    for name, value in SOLVER_SETTINGS[problem_class].items():
        try:
            previous[name] = getattr(configuration, name)
            setattr(configuration, name, value)
        except (AttributeError, ValueError, KeyError):
            previous.pop(name, None)
    if threads is not None:
        try:
            previous["threads"] = model.solver.problem.Params.Threads
            model.solver.problem.Params.Threads = threads
        except Exception:  # noqa: BLE001 - a backend without the parameter keeps its default
            pass
    return previous


def _restore_solve(model: Model, previous: Mapping[str, object]) -> None:
    configuration = model.solver.configuration
    for name, value in previous.items():
        if name == "threads":
            model.solver.problem.Params.Threads = value
        else:
            setattr(configuration, name, value)


def _solve_status(model: Model) -> str:
    """The solve status, with ``infeasible_or_unbounded`` read as ``infeasible``.

    With presolve on, a backend may stop at "infeasible or unbounded" without deciding which.
    Every objective here is a convex quadratic in the deviations plus a bounded term, so it is
    bounded below and cannot be unbounded: the status means the knockout is infeasible, which
    is how a lethal knockout is reported (``status="infeasible"``).
    """

    status = str(model.solver.status)
    return "infeasible" if status == "infeasible_or_unbounded" else status


def _deviation_variables(
    model: Model, reference: FluxState, reaction_ids: Iterable[str], prefix: str
) -> list:
    """Add ``delta_i = v_i - vref_i`` for each reaction and return the ``delta`` variables.

    The squared distance is then written on ``delta``, a diagonal quadratic, the same
    construction as COBRApy's MOMA. Writing ``(f_i - r_i - vref_i)^2`` directly on the forward
    and reverse variables instead gives a singular Q with ``-2*f*r`` cross terms, and on Recon3D
    that problem came back *unbounded* (presolve off) or *infeasible* for knockouts whose FBA is
    feasible (presolve on). The COBRA Toolbox, which holds one net-flux variable per reaction,
    has a diagonal Q too. Callers add these inside a model context or on a throwaway copy, so
    the variables never outlive the solve.
    """

    prob = model.problem
    pairs = []
    for rid in reaction_ids:
        delta = prob.Variable(f"{prefix}{rid}", lb=None, ub=None)
        pairs.append((rid, delta))
    model.add_cons_vars([delta for _, delta in pairs])
    model.solver.update()
    constraints = [
        prob.Constraint(
            model.reactions.get_by_id(rid).flux_expression - delta,
            lb=reference.get(rid),
            ub=reference.get(rid),
            name=f"{prefix}c_{rid}",
        )
        for rid, delta in pairs
    ]
    model.add_cons_vars(constraints)
    model.solver.update()
    return [delta for _, delta in pairs]


def _mta_qp(
    model: Model,
    reference: FluxState,
    direction: DirectionMap,
    target_rxns: list[str],
    alpha: float,
    threads: int | None = None,
) -> tuple[dict[str, float], str]:
    """Solve the MOMA-based transformation QP and return (fluxes, status).

    Objective (minimize): sum_i (v_i - v_ref_i)^2  -  alpha * sum_{nonsteady} d_i (v_i - v_ref_i)
    The quadratic term is full MOMA (keeps the solve bounded/unique); the linear term rewards
    moving target reactions in their desired direction (alpha<0 rewards the wrong way).
    """

    from optlang.symbolics import add

    previous_settings: dict[str, object] = {}
    # The deviation variables and the objective are added inside a model context, so both
    # are removed and the caller's objective is restored when the solve returns.
    with model:
        try:
            # Full MOMA quadratic over EVERY model reaction (reactions absent from the
            # reference contribute (v_i - 0)^2), matching comparison.py's reference solution
            # and keeping the QP bounded and unique. The linear transformation reward applies
            # only to directional reactions that are part of the reference target set.
            reaction_ids = [rxn.id for rxn in model.reactions]
            deltas = _deviation_variables(model, reference, reaction_ids, "mta_dev_")
            terms: list = [delta**2 for delta in deltas]
            if alpha != 0:
                position = {rid: i for i, rid in enumerate(reaction_ids)}
                for rid in target_rxns:
                    d = direction.get(rid, 0)
                    if d != 0 and rid in position:
                        terms.append(-alpha * d * deltas[position[rid]])
            model.objective = model.problem.Objective(add(terms), direction="min")
            previous_settings = _configure_solve(model, "qp", threads)
            # Probe feasibility first: reading primals from an infeasible solve raises a
            # backend GurobiError, so bail out on a non-optimal (e.g. lethal-knockout) solve.
            model.slim_optimize(error_value=float("nan"))
            if model.solver.status != "optimal":
                return {}, _solve_status(model)
            solution = model.optimize()
            fluxes = {rid: float(v) for rid, v in solution.fluxes.items()}
            return fluxes, solution.status
        finally:
            _restore_solve(model, previous_settings)


def _mta_miqp(
    model: Model,
    reference: FluxState,
    direction: DirectionMap,
    target_rxns: list[str],
    alpha: float,
    eps: Epsilon,
    threads: int | None = None,
    work_limit: float | None = None,
) -> tuple[dict[str, float], str, float]:
    """Published MTA MIQP objective from COBRA Toolbox ``buildMTAproblemFromModel``.

    The objective is ``(1-alpha) * steady_L2 + alpha/2 * failed_changes``.  Constants are
    removed, so the implemented linear binary term is ``-alpha/2 * successful_changes``.
    Returns the fluxes, the solve status and the relative MIP gap (``nan`` when unknown).
    """

    from optlang.symbolics import Zero, add

    # Work on a copy: isolates the binary vars from the caller's model/history and avoids
    # cross-knockout name collisions. The copy captures the current (KO-applied) bounds.
    work = model.copy()
    prob = work.problem

    # Phase 1: add the binary variables and FLUSH, so the constraints that reference them in
    # phase 2 do not make optlang re-queue the same variable (the duplicate-add trap).
    switches: list = []
    specs: list[tuple[str, int, float, float, float]] = []
    for rid in target_rxns:
        d = direction.get(rid, 0)
        if d == 0:
            continue
        rxn = work.reactions.get_by_id(rid)
        vref = reference.get(rid)
        eps_i = _epsilon_for(eps, rid)
        required = vref + eps_i if d > 0 else vref - eps_i
        big_m = (
            max(1.0, required - rxn.lower_bound)
            if d > 0
            else max(1.0, rxn.upper_bound - required)
        )
        z = prob.Variable(f"mta_z_{rid}", type="binary")
        switches.append(z)
        specs.append((rid, d, vref, eps_i, big_m))
    if switches:
        work.add_cons_vars(switches)
        work.solver.update()

    # Phase 2: constraints referencing the now-existing binaries.
    constraints = []
    for (rid, d, vref, eps_i, big_m), z in zip(specs, switches, strict=True):
        flux = work.reactions.get_by_id(rid).flux_expression
        if d > 0:
            c = prob.Constraint(
                flux - big_m * z, lb=vref + eps_i - big_m, name=f"mta_up_{rid}"
            )
        else:
            c = prob.Constraint(
                flux + big_m * z, ub=vref - eps_i + big_m, name=f"mta_dn_{rid}"
            )
        constraints.append(c)
    if constraints:
        work.add_cons_vars(constraints)
        work.solver.update()

    # Objective: minimize weighted steady distance minus the count of transformed reactions.
    steady = [rid for rid in target_rxns if direction.get(rid, 0) == 0]
    deltas = _deviation_variables(work, reference, steady, "mta_dev_")
    terms: list = [(1.0 - alpha) * delta**2 for delta in deltas]
    terms.extend(-(alpha / 2.0) * z for z in switches)
    work.objective = prob.Objective(add(terms) if terms else Zero, direction="min")
    _configure_solve(work, "miqp", threads)  # a throwaway copy: nothing to restore
    if work_limit is not None and _is_gurobi(work):
        return _solve_gurobi_miqp(work, work_limit)

    # Probe feasibility without reading primals: for an infeasible MIQP (e.g. a lethal
    # knockout) Gurobi raises when reading ``.X``, which would abort the whole revert run.
    work.slim_optimize(error_value=float("nan"))
    if work.solver.status != "optimal":
        return {}, _solve_status(work), float("nan")
    solution = work.optimize()
    fluxes = {rid: float(v) for rid, v in solution.fluxes.items()}
    return fluxes, solution.status, _mip_gap(work)


#: Gurobi's status code for a solve stopped by ``WorkLimit``. optlang's status table predates
#: it, so optlang raises ``KeyError`` on any status query after such a solve.
_GUROBI_WORK_LIMIT = 16


def _is_gurobi(model: Model) -> bool:
    return model.solver.interface.__name__.endswith("gurobi_interface")


def _mip_gap(work: Model) -> float:
    try:
        return float(work.solver.problem.MIPGap)
    except Exception:  # noqa: BLE001 - not every backend exposes a gap
        return float("nan")


def _solve_gurobi_miqp(
    work: Model, work_limit: float
) -> tuple[dict[str, float], str, float]:
    """Solve the MIQP on Gurobi directly under ``work_limit``; return fluxes, status, gap.

    This bypasses optlang only for the solve and the read-back, because optlang cannot
    represent the work-limit status. The fluxes are read the way COBRApy builds
    ``solution.fluxes`` (forward minus reverse primal), so an optimal solve returns the same
    floats as the optlang path.
    """

    from optlang.gurobi_interface import _GUROBI_STATUS_TO_STATUS

    grb = work.solver.problem
    work.solver.update()
    grb.Params.WorkLimit = work_limit
    grb.optimize()
    code = int(grb.Status)
    if code == _GUROBI_WORK_LIMIT:
        if grb.SolCount == 0:
            return {}, "work_limit", float("nan")
        status = "work_limit"
    else:
        status = _GUROBI_STATUS_TO_STATUS.get(code, f"gurobi_status_{code}")
        if status != "optimal":
            return (
                {},
                "infeasible" if status == "infeasible_or_unbounded" else status,
                float("nan"),
            )
    variables = grb.getVars()
    primal = dict(
        zip(grb.getAttr("VarName", variables), grb.getAttr("X", variables), strict=True)
    )
    fluxes = {
        rxn.id: float(
            primal[rxn.forward_variable.name] - primal[rxn.reverse_variable.name]
        )
        for rxn in work.reactions
    }
    return fluxes, status, float(grb.MIPGap)


def _transformation_score(
    fluxes: dict[str, float],
    reference: FluxState,
    direction: DirectionMap,
    target_rxns: list[str],
    *,
    steady_floor: float = 1e-3,
) -> float:
    """Published MTA transformation score (COBRA Toolbox ``MTA_TS.m``), made finite.

    ``TS = (successful_L1 - unsuccessful_L1) / steady_L1``. The denominator is floored at
    ``steady_floor``, which callers set to the run's own ``epsilon``: a steady-set deviation
    smaller than the change the method itself calls significant cannot be resolved from zero,
    and dividing by it produced ``±inf``.

    That mattered. On ``e_coli_core`` with the SC-02 condition pair the steady deviation is
    *exactly* zero for 38 of 69 solvable gene knockouts, so 38 candidates shared the single
    score ``+inf`` and :meth:`TargetRanking.sorted` broke the tie on ``target_id`` — the
    reported "top 38" was an alphabetical slice. The floor keeps the published ratio wherever
    the denominator is meaningful (the smallest non-zero steady deviation measured on that
    run is 3.93, four thousand times the floor) and orders the degenerate block by the amount
    of correct movement instead of by gene name. Ties that remain are real ties in the
    optimum, and the ranking's provenance reports how many there are.

    No movement at all is still exactly zero rather than the undefined ``0/0``.
    """

    correct = 0.0
    wrong = 0.0
    steady_dev = 0.0
    for rid in target_rxns:
        vref = reference.get(rid)
        delta = fluxes.get(rid, 0.0) - vref
        d = direction.get(rid, 0)
        if d == 0:
            steady_dev += abs(delta)
        else:
            moved = _sign(delta)
            if moved == d:
                correct += abs(delta)
            elif moved == -d:
                wrong += abs(delta)
    numerator = correct - wrong
    if abs(numerator) <= 1e-12 and steady_dev <= 1e-12:
        return 0.0
    return numerator / max(steady_dev, steady_floor, 1e-12)


def _continuous_transformation_score(
    fluxes: dict[str, float],
    reference: FluxState,
    direction: DirectionMap,
    target_rxns: list[str],
) -> float:
    """Legacy continuous score retained only for ``rmta_continuous`` compatibility."""

    correct = 0.0
    wrong = 0.0
    steady_dev = 0.0
    for rid in target_rxns:
        delta = fluxes.get(rid, 0.0) - reference.get(rid)
        d = direction.get(rid, 0)
        if d == 0:
            steady_dev += delta * delta
        elif _sign(delta) == d:
            correct += abs(delta)
        elif _sign(delta) == -d:
            wrong += abs(delta)
    return (correct - wrong) / (1.0 + steady_dev)


def _prepared_direction(
    model: Model,
    reference: FluxState,
    direction: DirectionMap,
    target_rxns: list[str],
    *,
    reverse: bool = False,
) -> DirectionMap:
    """Apply the published impossible-change preprocessing and optional F/B swap.

    The incoming ``direction`` carries its own provenance — notably ``gpr_rule``, which says
    how the two-state expression was resolved through the GPR and therefore what the
    direction sets mean. It is carried onto the derived map rather than dropped, so a
    reversed (worst-case) run is still traceable to the rule that produced it.
    """

    values: dict[str, int] = {}
    sign = -1 if reverse else 1
    masked: list[str] = []
    for rid in target_rxns:
        d = sign * direction.get(rid, 0)
        rxn = model.reactions.get_by_id(rid)
        # COBRA rMTA removes a requested backward move for an inactive irreversible reaction.
        if d < 0 and abs(reference.get(rid)) < 1e-6 and rxn.lower_bound >= 0:
            d = 0
            masked.append(rid)
        values[rid] = d
    return DirectionMap(
        values,
        metadata={
            **dict(direction.metadata),
            "reversed": reverse,
            "n_impossible_masked": len(masked),
        },
    )


def _score_knockout(
    model: Model,
    reference: FluxState,
    best_direction: DirectionMap,
    worst_direction: DirectionMap,
    target_rxns: list[str],
    method: RevertMethod,
    alpha: float,
    epsilon: Epsilon = DEFAULT_EPSILON,
    parameter_k: float = 100.0,
    threads: int | None = None,
    work_limit: float | None = None,
) -> _Scores:
    """Score one candidate. Both direction maps are prepared once by the caller.

    They are deliberately *not* rebuilt here. The impossible-change mask depends on reaction
    bounds, and this function runs inside the candidate's knockout context, so rebuilding
    would evaluate the mask against knockout-modified bounds and give each candidate its own
    steady set — and with it its own transformation-score denominator. Yizhak et al. mask once
    against the unperturbed model, which is what the caller now does.
    """

    floor = _steady_floor(epsilon)
    if method in {"mta", "mta_miqp"}:
        flux, status, gap = _mta_miqp(
            model,
            reference,
            best_direction,
            target_rxns,
            alpha=alpha,
            eps=epsilon,
            threads=threads,
            work_limit=work_limit,
        )
        if status not in _SCORED_STATUSES:
            return _Scores(
                moma=float("-inf"),
                best=float("-inf"),
                worst=float("-inf"),
                robust=float("-inf"),
                status=status,
            )
        ts = _transformation_score(
            flux, reference, best_direction, target_rxns, steady_floor=floor
        )
        return _Scores(
            moma=ts, best=ts, worst=ts, robust=ts, status=status, miqp_gap=gap
        )

    if method == "rmta":
        best_flux, best_status, best_gap = _mta_miqp(
            model,
            reference,
            best_direction,
            target_rxns,
            alpha=alpha,
            eps=epsilon,
            threads=threads,
            work_limit=work_limit,
        )
        moma_flux, moma_status = _mta_qp(
            model, reference, best_direction, target_rxns, 0.0, threads=threads
        )
        worst_flux, worst_status, worst_gap = _mta_miqp(
            model,
            reference,
            worst_direction,
            target_rxns,
            alpha=alpha,
            eps=epsilon,
            threads=threads,
            work_limit=work_limit,
        )
        statuses = (best_status, moma_status, worst_status)
        failed = [status for status in statuses if status not in _SCORED_STATUSES]
        if failed:
            status = failed[0]
            return _Scores(
                moma=float("-inf"),
                best=float("-inf"),
                worst=float("-inf"),
                robust=float("-inf"),
                status=status,
            )
        best_ts = _transformation_score(
            best_flux, reference, best_direction, target_rxns, steady_floor=floor
        )
        moma_ts = _transformation_score(
            moma_flux, reference, best_direction, target_rxns, steady_floor=floor
        )
        # Published wTS is scored against the swapped F/B direction.
        worst_ts = _transformation_score(
            worst_flux, reference, worst_direction, target_rxns, steady_floor=floor
        )
        robust = _robust_score(moma_ts, best_ts, worst_ts, parameter_k=parameter_k)
        return _Scores(
            moma=moma_ts,
            best=best_ts,
            worst=worst_ts,
            robust=robust,
            status="work_limit" if "work_limit" in statuses else "optimal",
            miqp_gap=max(
                (gap for gap in (best_gap, worst_gap) if not math.isnan(gap)),
                default=float("nan"),
            ),
        )

    # Explicit legacy continuous approximation. It is intentionally not called rMTA.
    moma_flux, status = _mta_qp(
        model, reference, best_direction, target_rxns, 0.0, threads=threads
    )
    if status != "optimal":
        return _Scores(
            moma=float("-inf"),
            best=float("-inf"),
            worst=float("-inf"),
            robust=float("-inf"),
            status=status,
        )
    moma_ts = _continuous_transformation_score(
        moma_flux, reference, best_direction, target_rxns
    )
    best_flux, b_status = _mta_qp(
        model, reference, best_direction, target_rxns, alpha, threads=threads
    )
    worst_flux, w_status = _mta_qp(
        model, reference, best_direction, target_rxns, -alpha, threads=threads
    )
    best_ts = (
        _continuous_transformation_score(
            best_flux, reference, best_direction, target_rxns
        )
        if b_status == "optimal"
        else moma_ts
    )
    worst_ts = (
        _continuous_transformation_score(
            worst_flux, reference, best_direction, target_rxns
        )
        if w_status == "optimal"
        else moma_ts
    )
    robust = _continuous_robust_score(moma_ts, best_ts, worst_ts)
    return _Scores(
        moma=moma_ts, best=best_ts, worst=worst_ts, robust=robust, status="optimal"
    )


@dataclass(frozen=True)
class _ScoringContext:
    """Everything a candidate's score depends on besides the knockout itself.

    Built once by :func:`revert_targets` against the unperturbed, conditioned model and
    handed unchanged to every worker, so a candidate scored in a worker sees exactly the
    direction maps, steady set and thresholds it would see in the serial loop.
    """

    reference: FluxState
    best_direction: DirectionMap
    worst_direction: DirectionMap
    target_rxns: list[str]
    method: RevertMethod
    alpha: float
    epsilon: Epsilon
    parameter_k: float
    threads: int | None
    work_limit: float | None = None


def _score_in(model: Model, context: _ScoringContext, pert: Perturbation) -> _Scores:
    """Score one candidate inside its knockout context; the model is restored on exit."""

    with apply_perturbation(model, pert):
        return _score_knockout(
            model,
            context.reference,
            context.best_direction,
            context.worst_direction,
            context.target_rxns,
            context.method,
            context.alpha,
            context.epsilon,
            context.parameter_k,
            context.threads,
            context.work_limit,
        )


_worker_model: Model | None = None
_worker_context: _ScoringContext | None = None


def _init_worker(
    model_payload: dict[str, object], solver: str, context: _ScoringContext
) -> None:
    """Pool initializer: rebuild the conditioned model once per worker process.

    The model travels as COBRApy's dictionary form and the solver problem is rebuilt from it,
    from the same Python floats the caller's model holds. Pickling the model instead would
    carry the problem through an LP-format text round trip, which perturbs coefficients in
    the last digits and is enough to move a barrier solve's answer in the 16th digit. Each
    worker opens its own solver environment.
    """

    from cobra.io import model_from_dict

    global _worker_model, _worker_context  # noqa: PLW0603
    model = model_from_dict(model_payload)
    model.solver = solver
    _worker_model = model
    _worker_context = context


def _score_in_worker(pert: Perturbation) -> _Scores:
    assert _worker_model is not None and _worker_context is not None
    return _score_in(_worker_model, _worker_context, pert)


def _score_all(
    model: Model,
    perts: Sequence[Perturbation],
    context: _ScoringContext,
    processes: int,
) -> list[_Scores]:
    """Score every candidate, in candidate order, serially or across worker processes.

    Candidates are independent: each is solved from the unperturbed model inside its own
    knockout context (and each MIQP on a fresh copy), so splitting them across processes
    changes the wall-clock time, not any candidate's problem. Results come back in input
    order either way.
    """

    n = len(perts)
    workers = max(1, min(processes, n))
    started = time.monotonic()
    logger.info(
        "revert_targets: %s start (%d candidates, %d workers x %s threads)",
        context.method,
        n,
        workers,
        context.threads if context.threads is not None else "default",
    )
    step = max(1, n // 20)

    def progress(done: int) -> None:
        if done % step == 0 or done == n:
            elapsed = time.monotonic() - started
            logger.info(
                "revert_targets: %d/%d candidates scored (%.1f min)",
                done,
                n,
                elapsed / 60,
            )

    scores: list[_Scores] = []
    if workers <= 1:
        for pert in perts:
            scores.append(_score_in(model, context, pert))
            progress(len(scores))
    else:
        # ``spawn`` rather than ``fork``: a forked child would inherit the parent's open
        # solver environment, which commercial backends do not support sharing.
        from cobra.io import model_to_dict

        ctx = multiprocessing.get_context("spawn")
        payload = model_to_dict(model)
        solver = model.solver.interface.__name__.split(".")[-1].replace(
            "_interface", ""
        )
        with ctx.Pool(
            processes=workers,
            initializer=_init_worker,
            initargs=(payload, solver, context),
        ) as pool:
            for result in pool.imap(_score_in_worker, perts, chunksize=1):
                scores.append(result)
                progress(len(scores))
    return scores


def _robust_score(
    moma_ts: float,
    best_ts: float,
    worst_ts: float,
    *,
    parameter_k: float = 100.0,
) -> float:
    """Published rMTA Equation 9, matching COBRA Toolbox ``rMTA.m``."""

    if best_ts != best_ts or moma_ts != moma_ts or worst_ts != worst_ts:
        return float("-inf")
    if best_ts > 0 and moma_ts > 0 and worst_ts < 0:
        return moma_ts * parameter_k * (best_ts - worst_ts)
    return moma_ts


def _continuous_robust_score(moma_ts: float, best_ts: float, worst_ts: float) -> float:
    """Legacy additive score used only by the explicitly named continuous approximation."""

    if best_ts > 0 and worst_ts >= 0:
        return moma_ts + worst_ts
    if best_ts > 0:
        return max(0.0, moma_ts + worst_ts)
    return 0.0


def revert_candidates(
    model: Model,
    *,
    perturbation: Literal["gene", "reaction"] = "gene",
    exclude_blocked: bool = True,
    exclude_essential: bool = True,
    essential_growth_fraction: float = 0.20,
    collapse_coupled_sets: bool | None = None,
    explicit: Sequence[str] | None = None,
    transcript_separator: str | None = None,
) -> tuple[tuple[str, ...], dict[str, object]]:
    """The MTA/rMTA knockout universe, and a record of how many each filter removed.

    Pass the result as ``revert_targets(..., targets=...)``. The model should already carry
    the run's medium, since blocked and essential reactions depend on it.

    Yizhak et al. drop dead-end reactions, drop essential ones, and then keep one member per
    coupled set. That reduction is what makes each candidate a distinct intervention; without
    it a linear pathway contributes one intervention several times and inflates the
    denominator of any "top *N*%" reading. Every step's count is returned because the report
    is required to state how the candidate set was built.

    ``essential_growth_fraction=0.20`` is the paper's "growth reduced by more than 80%".
    ``collapse_coupled_sets`` (reaction level only) keeps one representative per fully coupled
    set; ``None`` turns it on for reaction knockouts and off for gene knockouts, which are
    deduplicated on their blocked-reaction signature instead. ``explicit`` skips construction.
    ``transcript_separator`` (gene level) knocks out every transcript of a gene together; pass
    the same value to :func:`revert_targets` so the candidates are ids it can score.
    """

    if not 0.0 <= essential_growth_fraction < 1.0:
        raise ValueError("essential_growth_fraction must be in [0, 1)")
    if perturbation not in ("gene", "reaction"):
        raise ValueError("perturbation must be 'gene' or 'reaction'")
    if transcript_separator and perturbation != "gene":
        raise ValueError("transcript_separator applies to gene knockouts only")
    collapse = (
        perturbation == "reaction"
        if collapse_coupled_sets is None
        else collapse_coupled_sets
    )

    from cobra.flux_analysis import find_blocked_reactions, single_reaction_deletion

    from cmm.features.coupling import coupled_reaction_sets

    if explicit is not None:
        chosen = tuple(explicit)
        return chosen, {
            "source": "explicit",
            "n_candidates": len(chosen),
            "perturbation": perturbation,
            "transcript_separator": transcript_separator,
        }

    record: dict[str, object] = {
        "source": "constructed",
        "perturbation": perturbation,
        "transcript_separator": transcript_separator,
        "n_reactions": len(model.reactions),
    }
    wild_type = model.slim_optimize()
    record["wild_type_growth"] = float(wild_type) if wild_type == wild_type else None

    open_reactions = [reaction.id for reaction in model.reactions]
    if exclude_blocked:
        # Both this and the deletion screen below are pinned to one process. COBRApy's
        # defaults fork a pool, and under spawn-based multiprocessing that re-imports the
        # caller — any script without an ``if __name__ == '__main__'`` guard then recurses
        # instead of running. A workflow has to be callable from anywhere.
        blocked = set(find_blocked_reactions(model, processes=1))
        open_reactions = [rid for rid in open_reactions if rid not in blocked]
        record["n_blocked_removed"] = len(blocked)

    active_reactions = set(open_reactions)
    threshold = None
    if exclude_essential and wild_type == wild_type and wild_type > 0:
        deletion = single_reaction_deletion(
            model, reaction_list=open_reactions, processes=1
        )
        growth = {
            next(iter(ids)): (0.0 if value != value else float(value))
            for ids, value in zip(deletion["ids"], deletion["growth"])
        }
        threshold = essential_growth_fraction * wild_type
        essential = {rid for rid, value in growth.items() if value < threshold}
        open_reactions = [rid for rid in open_reactions if rid not in essential]
        record["n_essential_removed"] = len(essential)
        record["essential_growth_threshold"] = float(threshold)
    record["n_reactions_allowed"] = len(open_reactions)

    if perturbation == "reaction":
        if collapse:
            sets = coupled_reaction_sets(model, open_reactions)
            record["coupling"] = sets.to_provenance()
            # Mirrors represented_genes: which reactions each scored representative stands for.
            record["represented_reactions"] = {
                rid: list(sets.members(rid)) for rid in sets.representatives
            }
            return tuple(sets.representatives), record
        return tuple(sorted(open_reactions)), record

    # A candidate filter does not change the phenotype of a gene deletion. Keep its full
    # signature, then test each distinct deletion for growth: jointly blocking individually
    # nonessential reactions can also be lethal.
    signatures: dict[tuple[str, ...], list[str]] = {}
    inert = 0
    for gene_knockout in knockout_perturbations(
        model, "gene", transcript_separator=transcript_separator
    ):
        signature = tuple(sorted(gene_knockout.reaction_ids))
        if not active_reactions.intersection(signature):
            inert += 1
            continue
        signatures.setdefault(signature, []).append(gene_knockout.target_id)
    gene_groups: dict[str, list[str]] = {}
    essential_genes = 0
    for signature, genes in signatures.items():
        if threshold is not None:
            with model:
                for rid in signature:
                    model.reactions.get_by_id(rid).bounds = (0.0, 0.0)
                growth = model.slim_optimize()
                viable = (
                    model.solver.status == "optimal"
                    and math.isfinite(growth)
                    and growth > 0.0
                    and growth >= threshold
                )
            if not viable:
                essential_genes += len(genes)
                continue
        represented = sorted(genes)
        gene_groups[represented[0]] = represented
    record["n_genes_inert"] = inert
    record["n_genes_essential_removed"] = essential_genes
    record["n_distinct_blocked_signatures"] = len(gene_groups)
    record["represented_genes"] = gene_groups
    return tuple(sorted(gene_groups)), record


def _epsilon_record(epsilon: Epsilon) -> dict[str, object]:
    """Provenance for the threshold: the scalar itself, or a summary of a per-reaction map."""

    if not isinstance(epsilon, Mapping):
        return {"epsilon": float(epsilon), "epsilon_mode": "uniform"}
    values = sorted(float(v) for v in epsilon.values())
    return {
        "epsilon": "per_reaction",
        "epsilon_mode": "per_reaction",
        "epsilon_summary": {
            "n_reactions": len(values),
            "minimum": values[0] if values else None,
            "median": values[len(values) // 2] if values else None,
            "maximum": values[-1] if values else None,
            "missing_reactions_use": DEFAULT_EPSILON,
        },
    }


def revert_targets(
    model: Model,
    source_condition: Condition | None,
    reference_state: FluxState,
    direction: DirectionMap,
    *,
    targets: Iterable[str] | None = None,
    method: RevertMethod = "rmta",
    alpha: float = 0.66,
    epsilon: Epsilon = DEFAULT_EPSILON,
    parameter_k: float = 100.0,
    perturbation: Literal["gene", "reaction"] = "gene",
    transcript_separator: str | None = None,
    processes: int = 1,
    threads_per_worker: int | None = None,
    miqp_work_limit: float | None = MIQP_WORK_LIMIT,
) -> TargetRanking:
    """Rank knockouts by how well they revert the source state toward the target.

    Parameters mirror the design doc: ``reference_state`` is the source/disease reference
    flux distribution, ``direction`` is the per-reaction desired flux direction from
    two-state differential expression, and ``alpha`` is the transformation weight.

    ``reference_state`` accepts any :class:`~cmm.core.flux_state.FluxState`;
    :func:`cmm.features.revert_reference.imat_reference_state` builds the papers' one. The
    module docstring lists the disclosed deviations.

    The returned ranking's metadata carries the direction map's own provenance (including
    ``gpr_rule``), the enumeration counts — an inert gene that blocks no reaction is not
    scored, and how many were skipped is recorded rather than left invisible — and the tie
    structure of the scores, because ties are broken on ``target_id`` and a top-k slice taken
    inside a tie block is alphabetical rather than meaningful.

    ``processes`` > 1 scores the candidates across that many worker processes, and
    ``threads_per_worker`` caps the solver threads of every solve (in the serial loop too).
    Candidates are independent problems, so neither changes what is solved; the thread cap is
    recorded because a MIP solver's path, and so which of several equal optima it returns,
    can depend on it. Total CPU use is at most ``processes * threads_per_worker``.

    ``miqp_work_limit`` (Gurobi work units; ``None`` = no limit) caps each MTA MIQP; see
    :data:`MIQP_WORK_LIMIT`. A candidate whose MIQP stops there is scored on its incumbent,
    with ``miqp_proven_optimal = 0`` and its ``miqp_gap`` in the detail, and counted in the
    metadata's ``n_work_limited``.
    """

    if processes < 1:
        raise ValueError("processes must be at least 1")
    if threads_per_worker is not None and threads_per_worker < 1:
        raise ValueError("threads_per_worker must be at least 1 or None")
    if miqp_work_limit is not None and not (
        math.isfinite(miqp_work_limit) and miqp_work_limit >= 0
    ):
        raise ValueError("miqp_work_limit must be a non-negative number or None")
    if method not in {"rmta", "mta", "mta_miqp", "rmta_continuous"}:
        raise ValueError(
            f"unknown method {method!r}; use 'rmta', 'mta', or 'rmta_continuous'"
        )
    if perturbation not in {"gene", "reaction"}:
        raise ValueError("perturbation must be 'gene' or 'reaction'")
    if not 0.0 <= alpha <= 1.0:
        raise ValueError("alpha must be between 0 and 1")
    if isinstance(epsilon, Mapping):
        if any(float(value) < 0 for value in epsilon.values()):
            raise ValueError("every per-reaction epsilon must be non-negative")
    elif epsilon < 0:
        raise ValueError("epsilon must be non-negative")
    epsilon_record = _epsilon_record(epsilon)
    if parameter_k <= 0:
        raise ValueError("parameter_k must be positive")
    reference_state.validate()
    missing = [r.id for r in model.reactions if r.id not in reference_state.fluxes]
    if missing:
        shown = ", ".join(missing[:5])
        raise ValueError(
            f"reference_state is missing {len(missing)} model reactions ({shown}); "
            "provide a complete source-state flux vector"
        )

    if method == "rmta_continuous":
        solvers.require(
            "QP", model.solver.interface, feature="continuous rMTA approximation"
        )
    else:
        solvers.require("MIQP", model.solver.interface, feature="published MTA/rMTA")
    provenance = run_provenance(
        model,
        method=method,
        source_condition=source_condition.name if source_condition else None,
        alpha=alpha,
        epsilon=epsilon_record["epsilon"],
        parameter_k=parameter_k,
        perturbation=perturbation,
        transcript_separator=transcript_separator,
    )

    with model:
        if source_condition is not None:
            source_condition.apply_to(model)

        target_rxns = _target_reactions(model, reference_state)

        if perturbation == "gene":
            perts: Sequence[Perturbation] = (
                grouped_gene_perturbations(model, transcript_separator, targets)
                if transcript_separator
                else gene_perturbations(model, targets)
            )
        else:
            perts = reaction_perturbations(model, targets)

        # A ``rmta_continuous`` run is not rMTA. The method string and the ``formulation``
        # tag say so, but a bare ``to_frame().to_csv()`` carries neither — so the marker also
        # rides on every row as its own column.
        marker: dict[str, float] = (
            {"continuous_heuristic_not_rmta": 1.0}
            if method == "rmta_continuous"
            else {}
        )

        # Prepare both direction maps once, against the unperturbed model. Yizhak et al. apply
        # the impossible-change mask in preprocessing, before any knockout is simulated; doing
        # it per candidate would let the steady set — the transformation score's denominator —
        # differ between candidates whose scores are then ranked against each other.
        best_direction = _prepared_direction(
            model, reference_state, direction, target_rxns
        )
        worst_direction = _prepared_direction(
            model, reference_state, direction, target_rxns, reverse=True
        )

        context = _ScoringContext(
            reference=reference_state,
            best_direction=best_direction,
            worst_direction=worst_direction,
            target_rxns=target_rxns,
            method=method,
            alpha=alpha,
            epsilon=epsilon,
            parameter_k=parameter_k,
            threads=threads_per_worker,
            work_limit=miqp_work_limit,
        )
        all_scores = _score_all(model, perts, context, processes)

        scored: list[TargetScore] = []
        nonoptimal = 0
        work_limited = 0
        solves_miqp = method in {"rmta", "mta", "mta_miqp"}
        for pert, scores in zip(perts, all_scores, strict=True):
            if scores.status not in _SCORED_STATUSES:
                nonoptimal += 1
            elif scores.status == "work_limit":
                work_limited += 1
            scored.append(
                TargetScore(
                    pert.target_id,
                    scores.robust,
                    detail={
                        "bTS": scores.best,
                        "mTS": scores.moma,
                        "wTS": scores.worst,
                        **(_miqp_detail(scores) if solves_miqp else {}),
                        **marker,
                    },
                    target_name=target_display_name(model, pert.target_id, pert.kind),
                )
            )

    return TargetRanking(
        method=f"revert_{method}",
        targets=tuple(scored),
        metadata={
            **provenance,
            "alpha": alpha,
            **epsilon_record,
            "parameter_k": parameter_k,
            "perturbation": perturbation,
            "transcript_separator": transcript_separator,
            "reference": reference_state.name,
            "reference_provenance": reference_state.provenance,
            "n_targets": len(scored),
            "n_nonoptimal": nonoptimal,
            "n_work_limited": work_limited,
            "miqp_work_limit": miqp_work_limit if solves_miqp else None,
            "processes": processes,
            "threads_per_worker": threads_per_worker,
            "solver_settings": {k: dict(v) for k, v in SOLVER_SETTINGS.items()},
            "formulation": (
                "published_valcarcel_2019"
                if method == "rmta"
                else "published_yizhak_2013"
                if method in {"mta", "mta_miqp"}
                else "continuous_heuristic"
            ),
            "direction_provenance": dict(direction.metadata),
            "n_directional_reactions": len(direction.nonsteady()),
            # Now a single number for the whole run rather than a per-candidate quantity,
            # because the mask is applied once against the unperturbed model. The reversed
            # count is reported only for rmta, the one method that solves the worst-case MIQP.
            "n_impossible_masked": best_direction.metadata.get("n_impossible_masked"),
            **(
                {
                    "n_impossible_masked_reversed": worst_direction.metadata.get(
                        "n_impossible_masked"
                    )
                }
                if method == "rmta"
                else {}
            ),
            **perturbation_provenance(perts),
            **tie_structure(scored),
        },
    ).sorted()
