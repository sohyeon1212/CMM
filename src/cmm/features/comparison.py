"""Reference-distance perturbation responses: MOMA and ROOM.

Given a reference flux distribution (a :class:`~cmm.core.flux_state.FluxState`, typically
the wild-type/source state) and a model that has been perturbed (e.g. a knockout applied),
these services predict the perturbed flux state as the one closest to the reference under a
chosen metric:

- **MOMA, L2** — minimization of metabolic adjustment, Segrè D, Vitkup D & Church GM (2002),
  *PNAS* 99(23):15112-15117. The QP minimizes ``Sum_i d_i^2``; the paper's Eq. (4) defines
  the distance itself as ``D = sqrt(Sum_i d_i^2)``, which is what
  :attr:`ComparisonResult.distance` reports.
- **MOMA, L1** — the linear (LP) variant as implemented in COBRApy's ``moma(linear=True)``.
  Segrè et al. define no L1 variant; this is the ecosystem's linear relaxation of the same
  idea and is attributed to COBRApy, not to the 2002 paper.
- **ROOM** — regulatory on/off minimization, Shlomi T, Berkman O & Ruppin E (2005), *PNAS*
  102(21):7695-7700. The MILP minimizes the *number* of significantly changed reactions,
  which is a count and not a distance at all.

Because the three objectives are three different quantities, the result keeps the raw solver
objective under :attr:`ComparisonResult.objective_value` and exposes a
:attr:`ComparisonResult.distance` that means one thing, labelled by
:attr:`ComparisonResult.distance_kind`. ROOM's switch count has its own field.

The numerics delegate to cobra's maintained implementations; this layer adapts a
solver-neutral `FluxState` reference (any provenance) into the cobra `Solution` they expect
and returns a plain, serializable result.

**Two properties inherited from COBRApy, disclosed rather than changed.**

1. ROOM as implemented by COBRApy adds a constraint capping the perturbed objective at the
   reference objective (``room_old_objective``). It is not in Shlomi et al.'s Eqs 1-3 and is
   confirmed binding on ``e_coli_core`` (perturbed growth 0.3822 against a reference 0.43696).
2. MOMA and ROOM can return a different flux vector from a different COBRApy version or
   solver run — 12 of 95 and 54 of 95 reactions respectively on ``e_coli_core``. These are
   alternate optima, not disagreements: recomputing each objective from the returned vector
   reproduces the reported optimum (to 4e-14 for MOMA's QP, and exactly 30.0 = 30.0 for
   ROOM's switch count).
"""

from __future__ import annotations

import logging
import math
import multiprocessing
import os
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field, fields
from functools import partial
from typing import Any, Literal

import pandas as pd
from cobra import Model
from cobra.core import Solution
from cobra.exceptions import OptimizationError
from cobra.flux_analysis import moma as _cobra_moma
from cobra.flux_analysis import room as _cobra_room
from cobra.flux_analysis.room import add_room as _cobra_add_room

from cmm.core import solvers
from cmm.core.flux_state import FluxState, Provenance
from cmm.core.provenance import run_provenance
from cmm.core.simulation import fba as _fba
from cmm.core.simulation import pfba as _pfba
from cmm.features._perturbation import Perturbation, perturbation_provenance

logger = logging.getLogger(__name__)

ComparisonMethod = Literal["moma_l1", "moma_l2", "room"]
ReferenceMethod = Literal["fba", "pfba", "lad", "eflux2"]
DistanceKind = Literal["euclidean_l2", "l1", "none"]
RoomUseCase = Literal["flux_prediction", "lethality"]

#: Shlomi et al. (2005) report two tolerance pairs and use them for two different questions:
#: ``delta=0.03 / epsilon=1e-3`` for **flux prediction** and ``delta=0.1 / epsilon=1e-2`` for
#: **lethality prediction**. The choice is not cosmetic — on ``e_coli_core`` the two pairs
#: give 531 against 401 total switches over the same 35 gene knockouts, a 24% shift in the
#: ranking score — so the use case selects the pair rather than one pair serving both.
ROOM_TOLERANCES: dict[str, tuple[float, float]] = {
    "flux_prediction": (0.03, 1e-3),
    "lethality": (0.1, 1e-2),
}


def _room_tolerances(
    use_case: RoomUseCase, delta: float | None, epsilon: float | None
) -> tuple[float, float]:
    """Resolve ROOM's (delta, epsilon), with explicit values overriding the preset."""

    if use_case not in ROOM_TOLERANCES:
        raise ValueError(
            f"unknown ROOM use case {use_case!r}; use "
            f"{' or '.join(repr(k) for k in ROOM_TOLERANCES)}"
        )
    preset_delta, preset_epsilon = ROOM_TOLERANCES[use_case]
    resolved_delta = preset_delta if delta is None else float(delta)
    resolved_epsilon = preset_epsilon if epsilon is None else float(epsilon)
    if resolved_delta < 0 or resolved_epsilon < 0:
        raise ValueError("ROOM delta and epsilon must be non-negative")
    return resolved_delta, resolved_epsilon


def reference_flux(
    model: Model,
    method: ReferenceMethod = "pfba",
    *,
    gene_expression: dict[str, float] | None = None,
    name: str | None = None,
) -> FluxState:
    """Build a reference/template flux state for MOMA/ROOM from a chosen method.

    ``fba``/``pfba`` need only the model; ``lad``/``eflux2`` additionally require single-state
    ``gene_expression`` (the omics-predicted distribution becomes the template).

    **The default is ``pfba``, which is a deliberate, measured deviation from Segrè et al.
    (2002), who specify an FBA reference.** FBA's optimum is a face, not a point, so the
    reference is not unique in practice: eight identical ``reference_flux(..., "fba")`` calls
    on *i*JO1366 returned three distinct flux vectors. pFBA's minimal-total-flux tie-break
    makes the reference reproducible. The cost of the deviation was measured and is small —
    on *i*JO1366 the FBA-vs-pFBA reference changes MOMA growth by at most 0.00096 h^-1
    (0.098% of wild type) and reclassifies 0 of 24 knockouts; on ``e_coli_core`` it changes
    nothing at all. Pass ``method="fba"`` for Segrè's own protocol.
    """

    if method == "fba":
        simulation_result = _fba(model)
        if simulation_result.status != "optimal":
            raise ValueError(f"FBA reference solve is {simulation_result.status}")
        fluxes = simulation_result.fluxes
        provenance: Provenance = "fba"
        metadata = simulation_result.metadata
    elif method == "pfba":
        simulation_result = _pfba(model)
        if simulation_result.status != "optimal":
            raise ValueError(f"pFBA reference solve is {simulation_result.status}")
        fluxes = simulation_result.fluxes
        provenance = "pfba"
        metadata = simulation_result.metadata
    elif method in ("lad", "eflux2"):
        if gene_expression is None:
            raise ValueError(f"method {method!r} requires gene_expression")
        from cmm.omics.expression import integrate_expression

        omics_result = integrate_expression(model, gene_expression, method=method)
        if omics_result.status != "optimal" or not omics_result.fluxes:
            raise ValueError(f"{method} reference solve is {omics_result.status}")
        fluxes = omics_result.fluxes
        provenance = "imported"
        metadata = omics_result.metadata
    else:
        raise ValueError(f"unknown reference method {method!r}")
    return FluxState(
        fluxes,
        name=name or f"{method}_reference",
        provenance=provenance,
        metadata={"source_method": method, **metadata},
    )


@dataclass(frozen=True)
class ComparisonResult:
    """Outcome of a reference-distance solve.

    ``objective_value`` is the raw solver objective and therefore means something different
    for each method: ``Sum d^2`` for L2 MOMA, ``Sum |d|`` for L1 MOMA, a reaction count for
    ROOM. ``distance`` is the one quantity that is comparable across runs of the *same*
    method and is always the distance ``distance_kind`` names — the Euclidean distance of
    Segrè et al. Eq. (4) for ``moma_l2`` (i.e. the square root of the QP objective), the L1
    distance for ``moma_l1``, and ``None`` for ROOM, whose objective is a count reported by
    ``n_changed_reactions``. A ``NaN`` distance means the perturbed model had no solution.
    """

    method: ComparisonMethod
    status: str
    objective_value: float
    distance: float | None
    distance_kind: DistanceKind
    n_changed_reactions: float | None = None
    fluxes: dict[str, float] = field(default_factory=dict)
    metadata: dict[str, object] = field(default_factory=dict)
    mip_gap: float | None = None

    def to_flux_state(self, name: str = "perturbed") -> FluxState:
        return FluxState(self.fluxes, name=name, provenance="imported")

    def summary_frame(self) -> pd.DataFrame:
        """One-row export of the solve quantities quoted in reports.

        Fluxes intentionally live in :meth:`fluxes_frame`: repeating status, objective and
        distance once per reaction makes a CSV look as though those values were measured
        independently for every reaction.  Saving the two frames preserves both the solve
        summary and the complete predicted state without hand-transcribing either.
        """

        return pd.DataFrame(
            [
                {
                    "method": self.method,
                    "status": self.status,
                    "objective_value": self.objective_value,
                    "distance": self.distance,
                    "distance_kind": self.distance_kind,
                    "n_changed_reactions": self.n_changed_reactions,
                    "n_fluxes": len(self.fluxes),
                }
            ]
        )

    def fluxes_frame(self) -> pd.DataFrame:
        """Deterministic long-form export of the predicted reaction fluxes."""

        return pd.DataFrame(
            [
                {"reaction_id": reaction_id, "flux": flux}
                for reaction_id, flux in sorted(self.fluxes.items())
            ],
            columns=["reaction_id", "flux"],
        )


def _reference_solution(model: Model, reference: FluxState) -> Solution:
    """Build a cobra Solution covering every model reaction from the reference state.

    The objective value must be the model objective evaluated at the reference fluxes, not a
    placeholder: ROOM pins the original objective to ``solution.objective_value`` via its
    ``room_old_objective`` constraint, so a zero here would force the whole network to zero
    flux.
    """

    missing = [
        reaction.id
        for reaction in model.reactions
        if reaction.id not in reference.fluxes
    ]
    if missing:
        raise ValueError(
            f"reference flux is missing {len(missing)} model reactions: {', '.join(missing[:5])}"
        )
    fluxes = pd.Series(
        {r.id: reference.get(r.id) for r in model.reactions}, dtype=float
    )
    objective_value = float(
        sum(r.objective_coefficient * reference.get(r.id) for r in model.reactions)
    )
    return Solution(objective_value=objective_value, status="optimal", fluxes=fluxes)


def _reference_metadata(reference: FluxState) -> dict[str, object]:
    """Which reference state a distance was measured against — it changes the answer."""

    return {
        "reference": reference.name,
        "reference_provenance": reference.provenance,
        "reference_method": reference.metadata.get("source_method"),
    }


def _solve_metadata(
    model: Model,
    reference: FluxState,
    *,
    method: ComparisonMethod,
    knockouts: Sequence[str] = (),
    **parameters: Any,
) -> dict[str, object]:
    """Full :func:`~cmm.core.provenance.run_provenance` block for one reference-distance solve.

    The fingerprint is taken from ``model`` as it stands at call time, so a solve reached
    through :func:`knockout_comparison` records the *perturbed* model — the model actually
    handed to the solver — rather than the wild type it was derived from. ``knockouts`` names
    the reactions that were forced to zero, so the perturbation is readable without
    re-deriving it from the fingerprint.

    MOMA and ROOM are deterministic given the model, the reference and the tolerances, so
    ``seed`` is recorded as ``None`` (JSON ``null``) rather than invented; the reference's own
    identity keys are preserved alongside the block.
    """

    return {
        **run_provenance(
            model, method=method, knockouts=tuple(knockouts), **parameters
        ),
        **_reference_metadata(reference),
    }


def _room_metadata(
    model: Model,
    reference: FluxState,
    *,
    linear: bool,
    use_case: RoomUseCase,
    delta: float,
    epsilon: float,
    knockouts: Sequence[str] = (),
) -> dict[str, object]:
    """ROOM's provenance: the shared block plus the tolerance pair that produced the count."""

    return {
        **_solve_metadata(
            model,
            reference,
            method="room",
            knockouts=knockouts,
            linear=linear,
            room_use_case=use_case,
            delta=delta,
            epsilon=epsilon,
        ),
        "room_use_case": use_case,
        "delta": delta,
        "epsilon": epsilon,
    }


def moma(
    model: Model, reference: FluxState, *, linear: bool = False
) -> ComparisonResult:
    """Minimal-adjustment flux state nearest the reference (Segrè et al. 2002).

    ``linear=False`` solves the published L2 variant (QP, requires a QP-capable solver) and
    reports the Euclidean distance of Eq. (4). ``linear=True`` solves the linear variant as
    implemented in COBRApy (LP, runs on any solver) and reports the L1 distance; the 2002
    paper defines no such variant.

    ``result.metadata`` carries the full run provenance of the model as handed to the solver,
    plus the identity of the reference state.
    """

    method: ComparisonMethod = "moma_l1" if linear else "moma_l2"
    metadata = _solve_metadata(model, reference, method=method, linear=linear)
    return _moma(model, reference, linear=linear, metadata=metadata)


def _moma(
    model: Model,
    reference: FluxState,
    *,
    linear: bool,
    metadata: dict[str, object],
) -> ComparisonResult:
    """MOMA's solve, on a metadata block the caller has already built."""

    method: ComparisonMethod = "moma_l1" if linear else "moma_l2"
    if not linear:
        solvers.require("QP", model.solver.interface, feature="L2 MOMA")
    # COBRApy/Gurobi may leak a backend ``GurobiError`` while reading primal values from an
    # infeasible solve.  Probe feasibility without retrieving a full solution first.  Pass a
    # NaN error_value so a lethal knockout returns non-optimal here instead of raising
    # ``Infeasible`` (which would abort a whole batch run over many knockouts).
    model.slim_optimize(error_value=float("nan"))
    if model.solver.status != "optimal":
        return _infeasible(method, metadata)

    reference_solution = _reference_solution(model, reference)
    try:
        solution = _cobra_moma(model, solution=reference_solution, linear=linear)
    except (
        OptimizationError
    ):  # cobra raises for an infeasible perturbed model (e.g. lethal KO)
        return _infeasible(method, metadata)
    return _result(method, solution, metadata)


def room(
    model: Model,
    reference: FluxState,
    *,
    linear: bool = False,
    use_case: RoomUseCase = "flux_prediction",
    delta: float | None = None,
    epsilon: float | None = None,
) -> ComparisonResult:
    """Minimize the number of reactions that significantly deviate from the reference.

    The default exact formulation is a MILP (binary on/off switches). ``linear=True`` uses
    the LP relaxation, whose objective is a continuous lower bound on the switch count rather
    than an integer.

    ``use_case`` selects Shlomi et al.'s published tolerance pair: ``"flux_prediction"``
    (delta 0.03, epsilon 1e-3) or ``"lethality"`` (delta 0.1, epsilon 1e-2). Passing ``delta``
    or ``epsilon`` explicitly overrides the preset. See :data:`ROOM_TOLERANCES`. The resolved
    pair and the preset it came from are recorded in ``result.metadata`` alongside the full
    run provenance, because the pair changes the count.

    The solve is delegated to COBRApy, which additionally caps the perturbed objective at the
    reference objective — a constraint that is not in Shlomi et al. and is confirmed binding
    on ``e_coli_core``. See the module docstring.
    """

    resolved_delta, resolved_epsilon = _room_tolerances(use_case, delta, epsilon)
    metadata = _room_metadata(
        model,
        reference,
        linear=linear,
        use_case=use_case,
        delta=resolved_delta,
        epsilon=resolved_epsilon,
    )
    return _room(
        model,
        reference,
        linear=linear,
        delta=resolved_delta,
        epsilon=resolved_epsilon,
        metadata=metadata,
    )


def _room(
    model: Model,
    reference: FluxState,
    *,
    linear: bool,
    delta: float,
    epsilon: float,
    metadata: dict[str, object],
    work_limit: float | None = None,
) -> ComparisonResult:
    """ROOM's solve, on resolved tolerances and a metadata block the caller has built.

    When ``work_limit`` is set (Gurobi deterministic work units), the MILP is stopped
    after that much work.  If a feasible solution exists at that point, the result is
    returned with ``status="work_limit"`` and the MIP gap recorded on
    :attr:`ComparisonResult.mip_gap`; otherwise the row is infeasible.  The limit is
    applied only to the exact (non-linear) MILP formulation via direct Gurobi
    ``optimize()``, bypassing cobra's ``room()`` wrapper whose ``model.optimize()``
    path does not propagate Gurobi ``Params``.
    """

    if not linear:
        solvers.require("MILP", model.solver.interface, feature="ROOM")
    model.slim_optimize(error_value=float("nan"))
    if model.solver.status != "optimal":
        return _infeasible("room", metadata)

    reference_solution = _reference_solution(model, reference)

    if work_limit is not None and not linear:
        return _room_with_work_limit(
            model,
            reference_solution,
            delta=delta,
            epsilon=epsilon,
            work_limit=work_limit,
            metadata=metadata,
        )

    try:
        solution = _cobra_room(
            model,
            solution=reference_solution,
            linear=linear,
            delta=delta,
            epsilon=epsilon,
        )
    except OptimizationError:
        return _infeasible("room", metadata)
    return _result("room", solution, metadata)


# Gurobi status code for WorkLimit termination.
_GRB_WORK_LIMIT = 16


def _gurobi_net_fluxes(model: Model) -> dict[str, float]:
    """Net reaction fluxes read straight from the Gurobi problem's current solution.

    optlang has no status for a work-limit stop, so ``reaction.flux`` raises there. The fluxes
    are read the way COBRApy builds ``solution.fluxes`` - forward minus reverse primal - so a
    reversible reaction running backwards keeps its sign instead of reading as zero.
    """

    grb = model.solver.problem
    variables = grb.getVars()
    primal = dict(
        zip(grb.getAttr("VarName", variables), grb.getAttr("X", variables), strict=True)
    )
    return {
        rxn.id: float(
            primal[rxn.forward_variable.name] - primal[rxn.reverse_variable.name]
        )
        for rxn in model.reactions
    }


def _room_with_work_limit(
    model: Model,
    reference_solution: Solution,
    *,
    delta: float,
    epsilon: float,
    work_limit: float,
    metadata: dict[str, object],
) -> ComparisonResult:
    """ROOM via ``add_room`` + direct Gurobi ``optimize`` so WorkLimit is honoured."""

    _cobra_add_room(
        model,
        solution=reference_solution,
        linear=False,
        delta=delta,
        epsilon=epsilon,
    )
    grb = model.solver.problem
    grb.Params.WorkLimit = work_limit
    grb.Params.OutputFlag = 0
    grb.optimize()

    grb_status = grb.Status
    if grb_status == 2:  # OPTIMAL
        solution = model.optimize()
        return _result("room", solution, metadata)

    if grb_status == _GRB_WORK_LIMIT and grb.SolCount > 0:
        objective_value = float(grb.ObjVal)
        mip_gap = float(grb.MIPGap)
        distance, kind, changed = _quantities("room", objective_value)
        fluxes = _gurobi_net_fluxes(model)
        return ComparisonResult(
            method="room",
            status="work_limit",
            objective_value=objective_value,
            distance=distance,
            distance_kind=kind,
            n_changed_reactions=changed,
            fluxes=fluxes,
            metadata={
                **metadata,
                "room_work_limit": work_limit,
                "room_mip_gap": mip_gap,
            },
            mip_gap=mip_gap,
        )

    return _infeasible("room", metadata)


def _quantities(
    method: ComparisonMethod, objective_value: float
) -> tuple[float | None, DistanceKind, float | None]:
    """Split a raw solver objective into (distance, distance_kind, switch count)."""

    if method == "moma_l2":
        # Segrè et al. Eq. (4): D = sqrt(Sum d^2). The QP objective is the sum itself, so a
        # value reported without this square root is off by the square.
        distance = (
            float("nan")
            if math.isnan(objective_value)
            else math.sqrt(max(objective_value, 0.0))
        )
        return distance, "euclidean_l2", None
    if method == "moma_l1":
        return objective_value, "l1", None
    # ROOM's objective is a count of significantly changed reactions, not a distance.
    return None, "none", objective_value


def _infeasible(
    method: ComparisonMethod, metadata: dict[str, object]
) -> ComparisonResult:
    distance, kind, changed = _quantities(method, float("nan"))
    return ComparisonResult(
        method=method,
        status="infeasible",
        objective_value=float("nan"),
        distance=distance,
        distance_kind=kind,
        n_changed_reactions=changed,
        metadata=metadata,
    )


def _result(
    method: ComparisonMethod, solution: Solution, metadata: dict[str, object]
) -> ComparisonResult:
    objective_value = (
        float(solution.objective_value)
        if solution.objective_value is not None
        else float("nan")
    )
    distance, kind, changed = _quantities(method, objective_value)
    fluxes = {rid: float(v) for rid, v in solution.fluxes.items()}
    return ComparisonResult(
        method=method,
        status=solution.status,
        objective_value=objective_value,
        distance=distance,
        distance_kind=kind,
        n_changed_reactions=changed,
        fluxes=fluxes,
        metadata=metadata,
    )


def _objective_reaction_id(model: Model) -> str | None:
    for rxn in model.reactions:
        if rxn.objective_coefficient != 0:
            return rxn.id
    return None


def knockout_comparison(
    model: Model,
    reference: FluxState,
    reaction_ids: Iterable[str],
    *,
    method: ComparisonMethod = "moma_l2",
    room_use_case: RoomUseCase = "flux_prediction",
    delta: float | None = None,
    epsilon: float | None = None,
    room_linear: bool = False,
) -> ComparisonResult:
    """Run MOMA/ROOM against ``reference`` with ``reaction_ids`` forced to zero.

    Accepts one or many reactions, so it covers a single-reaction knockout, a multi-reaction
    knockout, and a gene knockout (pass the reactions the gene disables via its GPR). The model
    is restored on return. Method keys: ``moma_l2`` (QP), ``moma_l1`` (LP), ``room`` (MILP,
    or LP relaxation when ``room_linear=True``).

    ``room_use_case`` defaults to ``"flux_prediction"`` because this entry point predicts the
    flux state of one named perturbation; the batch screen in :func:`batch_comparison`
    defaults to ``"lethality"`` instead.

    ``result.metadata`` carries the full run provenance of the *knocked-out* model — the model
    the solver actually saw — with the knocked-out reaction ids under ``knockouts``.
    """

    if method not in {"moma_l1", "moma_l2", "room"}:
        raise ValueError("method must be 'moma_l1', 'moma_l2', or 'room'")
    resolved_delta, resolved_epsilon = (
        _room_tolerances(room_use_case, delta, epsilon)
        if method == "room"
        else (float("nan"), float("nan"))
    )
    return _knockout_solve(
        model,
        reference,
        reaction_ids,
        method=method,
        room_use_case=room_use_case,
        delta=resolved_delta,
        epsilon=resolved_epsilon,
        with_provenance=True,
        room_linear=room_linear,
    )


def _knockout_solve(
    model: Model,
    reference: FluxState,
    reaction_ids: Iterable[str],
    *,
    method: ComparisonMethod,
    room_use_case: RoomUseCase,
    delta: float,
    epsilon: float,
    with_provenance: bool,
    work_limit: float | None = None,
    room_linear: bool = False,
) -> ComparisonResult:
    """Solve one knockout against ``reference``, restoring the model on return.

    ``with_provenance=False`` is the batch path: :func:`batch_comparison` carries one
    provenance block for the whole screen on its result container, so building (and then
    discarding) a per-row block would only pay for a model fingerprint per knockout —
    measured at 1.5-2.1 ms on ``e_coli_core`` and 40 ms on *i*JO1366, i.e. about a minute of
    pure waste on a 1,367-gene genome-scale screen. The reference identity and ROOM's tolerances
    stay on every result either way.
    """

    knockouts = tuple(str(rid) for rid in reaction_ids)
    with model:
        for rid in knockouts:
            model.reactions.get_by_id(rid).bounds = (0.0, 0.0)
        if method == "room":
            metadata = (
                _room_metadata(
                    model,
                    reference,
                    linear=room_linear,
                    use_case=room_use_case,
                    delta=delta,
                    epsilon=epsilon,
                    knockouts=knockouts,
                )
                if with_provenance
                else {
                    **_reference_metadata(reference),
                    "room_use_case": room_use_case,
                    "delta": delta,
                    "epsilon": epsilon,
                    "room_linear": room_linear,
                }
            )
            return _room(
                model,
                reference,
                linear=room_linear,
                delta=delta,
                epsilon=epsilon,
                metadata=metadata,
                work_limit=work_limit if not room_linear else None,
            )
        linear = method == "moma_l1"
        metadata = (
            _solve_metadata(
                model, reference, method=method, knockouts=knockouts, linear=linear
            )
            if with_provenance
            else _reference_metadata(reference)
        )
        return _moma(model, reference, linear=linear, metadata=metadata)


@dataclass(frozen=True)
class BatchComparisonRow:
    """One knockout's MOMA/ROOM outcome in a batch run.

    The three quantities the old single ``distance`` column conflated are kept apart, with
    the same meanings as on :class:`ComparisonResult`.
    """

    target_id: str
    kind: str  # "gene" | "reaction"
    status: str
    objective_value: float  # raw solver objective, method-dependent
    distance: float | None  # Euclidean for moma_l2, L1 for moma_l1, None for room
    distance_kind: DistanceKind
    n_changed_reactions: float | None  # ROOM switch count; None for MOMA
    objective: float  # objective-reaction flux at the perturbed state (e.g. growth)
    n_reactions: int  # how many reactions the knockout blocked
    product_flux: float = float(
        "nan"
    )  # target-product flux at the perturbed state (if any)
    mip_gap: float | None = None  # MIP optimality gap when status is "work_limit"


class BatchComparisonResult(list[BatchComparisonRow]):
    """A batch screen's rows, plus the one provenance block that covers all of them.

    Behaves exactly like ``list[BatchComparisonRow]`` — iteration, ``len()``, indexing,
    slicing and ``sorted()`` are unchanged — and adds :attr:`metadata` and :meth:`to_frame`.
    (The same shape as :class:`~cmm.features._perturbation.PerturbationList`, which likewise
    carries what a plain list cannot.)

    **The provenance lives on the container, not on the row.** Every row of one screen shares
    the same model, reference, method, tolerances, solver, machine and package versions; a
    16-key block copied onto each row would be 1,367 identical copies of one fact on a
    genome-scale gene screen, and 1,367 model fingerprints to compute. The row stays the
    numbers; the container states the run that produced them. Save the two together::

        screen = batch_comparison(model, reference, perturbations)
        screen.to_frame().to_csv(run_dir / "batch.csv", index=False)
        (run_dir / "batch_provenance.json").write_text(
            json.dumps(screen.metadata, indent=2, default=str)
        )

    ``metadata["model_sha256"]`` fingerprints the screened model *before* any knockout, which
    is the one model common to every row; each row's own solve is that model with the target's
    reactions forced to zero. Re-run a single row through :func:`knockout_comparison` to get
    the fingerprint of that perturbed model itself.
    """

    def __init__(
        self,
        rows: Iterable[BatchComparisonRow] = (),
        *,
        metadata: dict[str, object] | None = None,
    ) -> None:
        super().__init__(rows)
        self.metadata: dict[str, object] = dict(metadata or {})

    #: Columns only one method family can fill. MOMA has no switch count and ROOM has no
    #: distance, so carrying both for every method leaves a column of NaN that reads like a
    #: failed run. They are dropped when the screen's method cannot produce them.
    _METHOD_ONLY_COLUMNS = {
        "moma_l1": ("n_changed_reactions", "mip_gap"),
        "moma_l2": ("n_changed_reactions", "mip_gap"),
        "room": ("distance", "distance_kind"),
    }

    def to_frame(self, *, drop_empty_method_columns: bool = True) -> pd.DataFrame:
        """One row per scored knockout, in screen order, one column per row field.

        By default a column the screen's method cannot fill is omitted rather than written as
        NaN: a ROOM screen has no ``distance`` (its objective is a count of switched
        reactions, not a norm) and a MOMA screen has no ``n_changed_reactions``. Pass
        ``drop_empty_method_columns=False`` to keep the full schema, which is what a caller
        concatenating screens run under different methods wants.
        """

        columns = [f.name for f in fields(BatchComparisonRow)]
        frame = pd.DataFrame([vars(row) for row in self], columns=columns)
        if not drop_empty_method_columns:
            return frame
        method = str(self.metadata.get("comparison_method", ""))
        drop = [
            name
            for name in self._METHOD_ONLY_COLUMNS.get(method, ())
            if name in frame.columns and frame[name].isna().all()
        ]
        return frame.drop(columns=drop) if drop else frame


_worker_model: Model | None = None

#: Presolve setting for the batch MOMA/ROOM solves.  optlang turns presolve off by default
#: (Gurobi's own default is on).  On iML1515 that left the MOMA-L2 QP of 8 of 1,065 gene
#: knockouts at a non-optimal point (squared distance 2.53 and zero growth where the optimum
#: is ~0 at wild-type growth: a knockout with no effect reported as lethal), and left ROOM
#: MILPs stopped by the work limit with 15-28 % MIP gaps where presolve reaches 4-8 % in the
#: same work.  ``"auto"`` hands the choice back to the backend, as the MTA solves do.
BATCH_PRESOLVE: bool | str = "auto"


def _configure_batch_solver(
    model: Model, threads_per_worker: int | None, presolve: bool | str | None
) -> None:
    """Apply the batch's thread cap and presolve setting to ``model``'s solver."""

    if threads_per_worker is not None:
        try:
            model.solver.problem.Params.Threads = threads_per_worker
        except Exception:
            pass
    if presolve is not None:
        try:
            model.solver.configuration.presolve = presolve
        except (AttributeError, ValueError, KeyError):
            pass  # a backend without the setting keeps its default


def _init_worker(
    sbml_path: str,
    solver_name: str,
    threads_per_worker: int | None,
    presolve: bool | str | None = None,
) -> None:
    """Pool initializer: load the model once per worker process."""
    global _worker_model  # noqa: PLW0603
    import cobra

    _worker_model = cobra.io.read_sbml_model(sbml_path)
    _worker_model.solver = solver_name
    _configure_batch_solver(_worker_model, threads_per_worker, presolve)


def _solve_one_perturbation(
    pert: Perturbation,
    *,
    reference: FluxState,
    method: ComparisonMethod,
    room_use_case: RoomUseCase,
    delta: float,
    epsilon: float,
    objective: str | None,
    product_reaction: str | None,
    work_limit: float | None = None,
    room_linear: bool = False,
) -> BatchComparisonRow:
    """Solve one perturbation in a worker process.

    The model is loaded once by :func:`_init_worker` and reused across all
    perturbations in this worker.  ``with model:`` in :func:`_knockout_solve`
    restores bounds after each solve.
    """
    assert _worker_model is not None

    result = _knockout_solve(
        _worker_model,
        reference,
        pert.reaction_ids,
        method=method,
        room_use_case=room_use_case,
        delta=delta,
        epsilon=epsilon,
        with_provenance=False,
        work_limit=work_limit,
        room_linear=room_linear,
    )
    growth = (
        float(result.fluxes.get(objective, float("nan")))
        if (result.fluxes and objective is not None)
        else float("nan")
    )
    product_flux = (
        float(result.fluxes.get(product_reaction, float("nan")))
        if (result.fluxes and product_reaction is not None)
        else float("nan")
    )
    return BatchComparisonRow(
        target_id=pert.target_id,
        kind=pert.kind,
        status=result.status,
        objective_value=result.objective_value,
        distance=result.distance,
        distance_kind=result.distance_kind,
        n_changed_reactions=result.n_changed_reactions,
        objective=growth,
        n_reactions=len(pert.reaction_ids),
        product_flux=product_flux,
        mip_gap=result.mip_gap,
    )


def batch_comparison(
    model: Model,
    reference: FluxState,
    perturbations: Sequence[Perturbation],
    *,
    method: ComparisonMethod = "moma_l2",
    room_use_case: RoomUseCase = "lethality",
    delta: float | None = None,
    epsilon: float | None = None,
    objective_reaction: str | None = None,
    product_reaction: str | None = None,
    processes: int = 1,
    threads_per_worker: int | None = None,
    room_work_limit: float | None = None,
    room_linear: bool = False,
    presolve: bool | str | None = BATCH_PRESOLVE,
) -> BatchComparisonResult:
    """Run MOMA/ROOM for each perturbation against one reference, returning a batch table.

    This is the batch perturbation-response job runner: enumerate gene or reaction knockouts
    (via :mod:`cmm.features._perturbation`), score each against the same wild-type reference,
    and collect the distance, the objective (growth) at the perturbed state, and the status.
    When ``product_reaction`` is given, each row also carries that reaction's perturbed flux.

    When ``processes`` > 1, perturbations are distributed across worker processes using
    ``multiprocessing.Pool``.  Each worker reconstructs the model from SBML bytes so that no
    mutable state is shared.  ``threads_per_worker`` limits the number of solver threads in
    each worker process (e.g. Gurobi ``Threads`` parameter); if ``None``, the solver's own
    default applies.  Total CPU footprint is at most ``processes * threads_per_worker``.

    A knockout screen asks which deletions are lethal, so ``room_use_case`` defaults to
    Shlomi et al.'s **lethality** tolerance pair (delta 0.1, epsilon 1e-2) rather than their
    flux-prediction pair. Pass ``room_use_case="flux_prediction"`` to score the screen as a
    set of flux predictions instead; the two disagree by roughly a quarter of the switch
    count. The parameter has no effect on the MOMA methods.

    When ``room_linear=True``, ROOM uses the LP relaxation instead of the full MILP.
    The LP objective is a continuous lower bound on the switch count.  This is much faster
    on genome-scale models and suitable as a first-pass screen; ``room_work_limit`` is
    ignored when ``room_linear`` is set.

    ``presolve`` (default :data:`BATCH_PRESOLVE`, ``"auto"``) is applied to every solve of
    the screen; ``None`` leaves the model's current setting.  optlang's own default, off,
    returned non-optimal MOMA-L2 solutions on iML1515 (see :data:`BATCH_PRESOLVE`).

    Lethal knockouts stay in the table as ``status="infeasible"`` rows with NaN fluxes — the
    essentiality result is the point of the screen, not an error to filter out.

    The returned :class:`BatchComparisonResult` is a list of rows that also carries the run's
    provenance and a ``to_frame()`` export. The provenance records what the enumeration
    covered as well as what it ran: a :class:`~cmm.features._perturbation.PerturbationList`
    built by ``gene_perturbations`` drops genes whose deletion blocks no reaction (66 of 137
    on ``e_coli_core``), and ``n_inert_dropped`` / ``n_candidates_considered`` state how many,
    so the screen's coverage is reported rather than silently understated. A plain sequence of
    perturbations cannot know, and records ``None`` instead of a made-up zero.
    """

    import time as _time

    _t0 = _time.monotonic()
    n_perts = len(perturbations)
    label = method.upper().replace("_", "-")
    if method == "room" and room_linear:
        label += "-LP"
    logger.info(
        "batch_comparison: %s start (%d perturbations, %d workers)",
        label,
        n_perts,
        min(processes, n_perts),
    )

    if method not in {"moma_l1", "moma_l2", "room"}:
        raise ValueError("method must be 'moma_l1', 'moma_l2', or 'room'")
    is_room = method == "room"
    resolved_delta, resolved_epsilon = (
        _room_tolerances(room_use_case, delta, epsilon)
        if is_room
        else (float("nan"), float("nan"))
    )
    objective = objective_reaction or _objective_reaction_id(model)
    metadata: dict[str, object] = {
        **run_provenance(
            model,
            method="batch_comparison",
            comparison_method=method,
            room_use_case=room_use_case if is_room else None,
            delta=resolved_delta if is_room else None,
            epsilon=resolved_epsilon if is_room else None,
            objective_reaction=objective,
            product_reaction=product_reaction,
        ),
        **_reference_metadata(reference),
        **perturbation_provenance(perturbations),
        "comparison_method": method,
        "room_use_case": room_use_case if is_room else None,
        "delta": resolved_delta if is_room else None,
        "epsilon": resolved_epsilon if is_room else None,
        "objective_reaction": objective,
        "product_reaction": product_reaction,
        "processes": processes,
        "threads_per_worker": threads_per_worker,
        "room_work_limit": room_work_limit if is_room and not room_linear else None,
        "room_linear": room_linear if is_room else None,
        "presolve": presolve,
    }

    effective_work_limit = room_work_limit if is_room and not room_linear else None
    effective_processes = min(processes, len(perturbations))
    if effective_processes <= 1:
        # ── Sequential path (original behaviour) ──
        rows: list[BatchComparisonRow] = []
        previous_presolve = getattr(model.solver.configuration, "presolve", None)
        _configure_batch_solver(model, threads_per_worker, presolve)
        try:
            for pert in perturbations:
                result = _knockout_solve(
                    model,
                    reference,
                    pert.reaction_ids,
                    method=method,
                    room_use_case=room_use_case,
                    delta=resolved_delta,
                    epsilon=resolved_epsilon,
                    with_provenance=False,
                    work_limit=effective_work_limit,
                    room_linear=room_linear,
                )
                growth = (
                    float(result.fluxes.get(objective, float("nan")))
                    if (result.fluxes and objective is not None)
                    else float("nan")
                )
                product_flux = (
                    float(result.fluxes.get(product_reaction, float("nan")))
                    if (result.fluxes and product_reaction is not None)
                    else float("nan")
                )
                rows.append(
                    BatchComparisonRow(
                        target_id=pert.target_id,
                        kind=pert.kind,
                        status=result.status,
                        objective_value=result.objective_value,
                        distance=result.distance,
                        distance_kind=result.distance_kind,
                        n_changed_reactions=result.n_changed_reactions,
                        objective=growth,
                        n_reactions=len(pert.reaction_ids),
                        product_flux=product_flux,
                        mip_gap=result.mip_gap,
                    )
                )
        finally:
            if presolve is not None and previous_presolve is not None:
                _configure_batch_solver(model, None, previous_presolve)
    else:
        # ── Parallel path ──
        import tempfile
        import cobra

        solver_name = (
            str(model.solver.interface.__name__)
            .split(".")[-1]
            .replace("_interface", "")
        )
        tmp = tempfile.NamedTemporaryFile(suffix=".xml", delete=False)
        try:
            cobra.io.write_sbml_model(model, tmp.name)
            tmp.close()

            worker_fn = partial(
                _solve_one_perturbation,
                reference=reference,
                method=method,
                room_use_case=room_use_case,
                delta=resolved_delta,
                epsilon=resolved_epsilon,
                objective=objective,
                product_reaction=product_reaction,
                work_limit=effective_work_limit,
                room_linear=room_linear,
            )
            with multiprocessing.Pool(
                processes=effective_processes,
                initializer=_init_worker,
                initargs=(tmp.name, solver_name, threads_per_worker, presolve),
            ) as pool:
                rows = pool.map(worker_fn, perturbations)
        finally:
            os.unlink(tmp.name)

    metadata["n_rows"] = len(rows)
    _elapsed = _time.monotonic() - _t0
    logger.info(
        "batch_comparison: %s done (%d rows, %.1fs / %.1fmin)",
        label,
        len(rows),
        _elapsed,
        _elapsed / 60,
    )
    return BatchComparisonResult(rows, metadata=metadata)
