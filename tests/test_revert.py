from __future__ import annotations

import math

import pytest
from cmm.core.flux_state import FluxState, reference_state_pfba
from cmm.core.solvers import SolverCapabilityError
from cmm.features import revert as revert_module
from cmm.features._perturbation import apply_perturbation, gene_perturbations
from cmm.features.revert import revert_targets
from cmm.omics.differential import DirectionMap, differential_expression

SOURCE = {"g1": 50.0, "g2": 100.0, "g3": 1.0, "g5": 1.0, "gb": 50.0}
TARGET = {"g1": 50.0, "g2": 1.0, "g3": 100.0, "g5": 100.0, "gb": 50.0}


def _setup(model):
    reference = reference_state_pfba(model, name="disease")
    direction = differential_expression(model, SOURCE, TARGET, reference=reference)
    return reference, direction


@pytest.mark.requires_miqp
def test_rmta_ranks_disease_branch_gene_first(branched_model):
    reference, direction = _setup(branched_model)
    ranking = revert_targets(
        branched_model, None, reference, direction, method="rmta", perturbation="gene"
    )
    best = ranking.best()
    assert best.target_id == "g2"  # knocking out the disease branch reverts to healthy
    assert best.score > 0
    # Healthy-branch knockouts must not be predicted as normalization targets.
    scores = {t.target_id: t.score for t in ranking}
    assert scores["g3"] == pytest.approx(0, abs=1e-9)
    assert scores["g5"] == pytest.approx(0, abs=1e-9)
    assert scores["g2"] > scores["g1"]
    assert ranking.metadata["formulation"] == "published_valcarcel_2019"
    assert {"bTS", "mTS", "wTS"} <= set(best.detail)


@pytest.mark.requires_miqp
def test_rmta_reaction_perturbation_ranks_r2_first(branched_model):
    reference, direction = _setup(branched_model)
    ranking = revert_targets(
        branched_model,
        None,
        reference,
        direction,
        method="rmta",
        perturbation="reaction",
    )
    assert ranking.best().target_id == "R2"


@pytest.mark.requires_miqp
def test_ranking_is_deterministic(branched_model):
    reference, direction = _setup(branched_model)
    first = revert_targets(branched_model, None, reference, direction)
    second = revert_targets(branched_model, None, reference, direction)
    assert [(t.target_id, round(t.score, 6)) for t in first] == [
        (t.target_id, round(t.score, 6)) for t in second
    ]


def test_published_robustness_score_equation_9():
    assert revert_module._robust_score(2.0, 3.0, -1.0) == pytest.approx(800.0)
    # Outside bTS>0, mTS>0, wTS<0, published rMTA falls back to mTS.
    assert revert_module._robust_score(2.0, 3.0, 1.0) == pytest.approx(2.0)


@pytest.mark.requires_miqp
def test_non_robust_knockout_is_not_ranked_above_disease_target(branched_model):
    reference, direction = _setup(branched_model)
    target_rxns = revert_module._target_reactions(branched_model, reference)
    perts = {p.target_id: p for p in gene_perturbations(branched_model)}
    # Both direction maps are prepared once against the unperturbed model, exactly as
    # revert_targets does, so the two candidates are scored against the same steady set.
    best_direction = revert_module._prepared_direction(
        branched_model, reference, direction, target_rxns
    )
    worst_direction = revert_module._prepared_direction(
        branched_model, reference, direction, target_rxns, reverse=True
    )
    with apply_perturbation(branched_model, perts["g3"]):
        scores = revert_module._score_knockout(
            branched_model,
            reference,
            best_direction,
            worst_direction,
            target_rxns,
            "rmta",
            0.66,
        )
    with apply_perturbation(branched_model, perts["g2"]):
        disease_target_scores = revert_module._score_knockout(
            branched_model,
            reference,
            best_direction,
            worst_direction,
            target_rxns,
            "rmta",
            0.66,
        )
    assert scores.robust < disease_target_scores.robust


@pytest.mark.requires_miqp
def test_mta_single_method_also_ranks_g2_first(branched_model):
    reference, direction = _setup(branched_model)
    ranking = revert_targets(branched_model, None, reference, direction, method="mta")
    assert ranking.best().target_id == "g2"
    assert ranking.metadata["alpha"] == 0.66


@pytest.mark.requires_miqp
def test_mta_miqp_requires_miqp_and_ranks_g2(branched_model):
    reference, direction = _setup(branched_model)
    ranking = revert_targets(
        branched_model,
        None,
        reference,
        direction,
        method="mta_miqp",
        perturbation="gene",
    )
    assert ranking.method == "revert_mta_miqp"
    assert ranking.best().target_id == "g2"


def test_published_revert_gates_on_miqp_solver(branched_model):
    branched_model.solver = "glpk"  # LP+MILP only, no QP
    reference, direction = _setup(branched_model)
    with pytest.raises(SolverCapabilityError) as exc:
        revert_targets(branched_model, None, reference, direction, method="rmta")
    assert exc.value.capability == "MIQP"


def test_continuous_approximation_gates_on_qp_solver(branched_model):
    branched_model.solver = "glpk"
    reference, direction = _setup(branched_model)
    with pytest.raises(SolverCapabilityError) as exc:
        revert_targets(
            branched_model, None, reference, direction, method="rmta_continuous"
        )
    assert exc.value.capability == "QP"


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"method": "bogus"}, "unknown method"),
        ({"perturbation": "bogus"}, "perturbation"),
        ({"alpha": -0.1}, "alpha"),
        ({"epsilon": -1.0}, "epsilon"),
        ({"parameter_k": 0.0}, "parameter_k"),
        ({"processes": 0}, "processes"),
        ({"threads_per_worker": 0}, "threads_per_worker"),
        ({"miqp_work_limit": float("nan")}, "miqp_work_limit"),
    ],
)
def test_revert_validates_public_parameters(branched_model, kwargs, message):
    reference, direction = _setup(branched_model)
    with pytest.raises(ValueError, match=message):
        revert_targets(branched_model, None, reference, direction, **kwargs)


def _published_reference_and_direction():
    reference = FluxState(
        {"r1": 10, "r2": 1, "r3": 8, "r4": 8, "r5": 1, "r6": 9, "r7": 10},
        name="official_cobra_reference",
    )
    direction = DirectionMap(
        {"r1": 0, "r2": 1, "r3": 0, "r4": -1, "r5": 0, "r6": 0, "r7": 0}
    )
    return reference, direction


@pytest.mark.requires_miqp
def test_mta_matches_official_cobra_toolbox_expected_signs(published_mta_model):
    reference, direction = _published_reference_and_direction()
    ranking = revert_targets(
        published_mta_model,
        None,
        reference,
        direction,
        method="mta",
        alpha=0.66,
        epsilon=0.01,
        transcript_separator=".",
    )
    scores = {target.target_id: target.score for target in ranking}
    assert scores["g2"] < 0
    assert scores["g4"] > 0


@pytest.mark.requires_miqp
def test_rmta_matches_official_cobra_toolbox_positive_targets(published_mta_model):
    reference, direction = _published_reference_and_direction()
    gene_ranking = revert_targets(
        published_mta_model,
        None,
        reference,
        direction,
        method="rmta",
        alpha=0.4,
        epsilon=0.01,
        transcript_separator=".",
        targets=["g2", "g4"],
    )
    gene_scores = {target.target_id: target.score for target in gene_ranking}
    assert gene_scores["g4"] > 0

    reaction_ranking = revert_targets(
        published_mta_model,
        None,
        reference,
        direction,
        method="rmta",
        alpha=0.4,
        epsilon=0.01,
        perturbation="reaction",
        targets=["r2", "r3", "r6"],
    )
    reaction_scores = {target.target_id: target.score for target in reaction_ranking}
    assert reaction_scores["r3"] > 0


# --- score, provenance and labelling (round 2) ------------------------------


def test_transformation_score_is_finite_when_nothing_steady_moves(branched_model):
    """The published ratio divides by the steady-set deviation, which is often exactly 0."""

    reference, direction = _setup(branched_model)
    target_rxns = [r.id for r in branched_model.reactions]
    # A flux vector that moves only reactions with a direction, and moves them the right way.
    fluxes = {rid: reference.get(rid) for rid in target_rxns}
    moved = next(rid for rid in target_rxns if direction.get(rid, 0) != 0)
    fluxes[moved] = reference.get(moved) + direction.get(moved) * 2.0

    score = revert_module._transformation_score(
        fluxes, reference, direction, target_rxns, steady_floor=1e-3
    )
    assert score == pytest.approx(2.0 / 1e-3)  # finite, and ordered by how far it moved
    # Twice the movement scores twice as high, which +inf could not express.
    fluxes[moved] = reference.get(moved) + direction.get(moved) * 4.0
    assert revert_module._transformation_score(
        fluxes, reference, direction, target_rxns, steady_floor=1e-3
    ) == pytest.approx(4.0 / 1e-3)
    # No movement at all is still exactly zero, not 0/0.
    assert (
        revert_module._transformation_score(
            {rid: reference.get(rid) for rid in target_rxns},
            reference,
            direction,
            target_rxns,
        )
        == 0.0
    )


def test_prepared_direction_carries_the_direction_provenance(branched_model):
    reference, direction = _setup(branched_model)
    target_rxns = [r.id for r in branched_model.reactions]
    prepared = revert_module._prepared_direction(
        branched_model, reference, direction, target_rxns, reverse=True
    )
    # The GPR rule that produced the direction set must survive the worst-case F/B swap.
    assert prepared.metadata["gpr_rule"] == direction.metadata["gpr_rule"]
    assert prepared.metadata["reversed"] is True
    assert "n_impossible_masked" in prepared.metadata


@pytest.mark.requires_miqp
def test_revert_provenance_reports_what_was_skipped_and_how_tied(branched_model):
    reference, direction = _setup(branched_model)
    ranking = revert_targets(
        branched_model, None, reference, direction, method="rmta", perturbation="gene"
    )
    metadata = ranking.metadata
    assert metadata["direction_provenance"]["gpr_rule"] == "yizhak2013_two_pass_binary"
    assert metadata["n_perturbations"] == len(ranking)
    assert (
        metadata["n_inert_dropped"] == 0
    )  # every gene in this fixture blocks a reaction
    assert metadata["n_candidates_considered"] == len(branched_model.genes)
    assert 1 <= metadata["n_distinct_scores"] <= len(ranking)
    assert metadata["largest_tie_block"] >= 1
    assert metadata["score_resolution"] == pytest.approx(
        metadata["n_distinct_scores"] / len(ranking)
    )


@pytest.mark.requires_qp
@pytest.mark.requires_miqp
def test_continuous_heuristic_marks_its_own_csv(branched_model):
    reference, direction = _setup(branched_model)
    continuous = revert_targets(
        branched_model,
        None,
        reference,
        direction,
        method="rmta_continuous",
        perturbation="gene",
    )
    published = revert_targets(
        branched_model, None, reference, direction, method="rmta", perturbation="gene"
    )
    # A bare to_frame().to_csv() of the heuristic must not read as an rMTA result.
    assert "continuous_heuristic_not_rmta" in continuous.to_frame().columns
    assert (continuous.to_frame()["continuous_heuristic_not_rmta"] == 1.0).all()
    assert "continuous_heuristic_not_rmta" not in published.to_frame().columns


@pytest.mark.requires_miqp
def test_per_reaction_epsilon_matches_a_uniform_one_when_every_value_agrees(
    branched_model,
):
    reference, direction = _setup(branched_model)
    uniform = revert_targets(
        branched_model, None, reference, direction, method="mta", epsilon=0.01
    )
    mapped = revert_targets(
        branched_model,
        None,
        reference,
        direction,
        method="mta",
        epsilon={r.id: 0.01 for r in branched_model.reactions},
    )
    assert [(t.target_id, t.score) for t in uniform.sorted()] == [
        (t.target_id, t.score) for t in mapped.sorted()
    ]
    assert uniform.metadata["epsilon_mode"] == "uniform"
    assert uniform.metadata["epsilon"] == 0.01
    assert mapped.metadata["epsilon"] == "per_reaction"
    summary = mapped.metadata["epsilon_summary"]
    assert summary["n_reactions"] == len(branched_model.reactions)
    assert summary["minimum"] == summary["maximum"] == 0.01


@pytest.mark.requires_miqp
def test_per_reaction_epsilon_reaches_the_miqp_threshold(branched_model):
    # An unreachable threshold on every changed reaction leaves nothing transformed, so the
    # ranking collapses; a reachable one does not. The map, not a scalar, decides it.
    reference, direction = _setup(branched_model)
    changed = sorted(direction.nonsteady())
    reachable = revert_targets(
        branched_model,
        None,
        reference,
        direction,
        method="mta",
        epsilon={rid: 0.01 for rid in changed},
    )
    unreachable = revert_targets(
        branched_model,
        None,
        reference,
        direction,
        method="mta",
        epsilon={rid: 1e6 for rid in changed},
    )
    assert reachable.best().target_id == "g2"
    assert {t.target_id: t.score for t in reachable} != {
        t.target_id: t.score for t in unreachable
    }


def test_per_reaction_epsilon_must_be_non_negative(branched_model):
    reference, direction = _setup(branched_model)
    with pytest.raises(ValueError, match="per-reaction epsilon"):
        revert_targets(branched_model, None, reference, direction, epsilon={"R1": -1.0})


def test_revert_candidates_is_the_public_knockout_universe(branched_model):
    from cmm.features import revert_candidates

    genes, record = revert_candidates(branched_model)
    assert record["source"] == "constructed" and record["perturbation"] == "gene"
    assert set(genes) <= {g.id for g in branched_model.genes}
    reactions, record = revert_candidates(branched_model, perturbation="reaction")
    assert "coupling" in record  # reaction level collapses coupled sets by default
    # Each representative names the coupled reactions it stands for, itself included.
    assert set(record["represented_reactions"]) == set(reactions)
    for rid, members in record["represented_reactions"].items():
        assert rid in members
    chosen, record = revert_candidates(branched_model, explicit=["g2"])
    assert chosen == ("g2",) and record["source"] == "explicit"
    with pytest.raises(ValueError, match="essential_growth_fraction"):
        revert_candidates(branched_model, essential_growth_fraction=1.0)
    with pytest.raises(ValueError, match="perturbation"):
        revert_candidates(branched_model, perturbation="enzyme")  # type: ignore[arg-type]


# --- candidate parallelism --------------------------------------------------------------


def _ranked(ranking):
    return [
        (
            t.target_id,
            round(t.score, 9),
            round(t.detail["bTS"], 9),
            round(t.detail["mTS"], 9),
            round(t.detail["wTS"], 9),
        )
        for t in ranking
    ]


@pytest.mark.requires_miqp
@pytest.mark.parametrize("method", ["rmta", "mta"])
def test_worker_processes_score_exactly_as_the_serial_loop(branched_model, method):
    reference, direction = _setup(branched_model)
    serial = revert_targets(
        branched_model,
        None,
        reference,
        direction,
        method=method,
        threads_per_worker=1,
    )
    parallel = revert_targets(
        branched_model,
        None,
        reference,
        direction,
        method=method,
        processes=3,
        threads_per_worker=1,
    )
    assert _ranked(parallel) == _ranked(serial)
    assert parallel.metadata["n_nonoptimal"] == serial.metadata["n_nonoptimal"]
    assert parallel.metadata["processes"] == 3
    assert parallel.metadata["threads_per_worker"] == 1
    assert serial.metadata["processes"] == 1


@pytest.mark.requires_miqp
def test_worker_processes_keep_the_published_reference_answers(published_mta_model):
    reference, direction = _published_reference_and_direction()
    kwargs = dict(
        method="rmta",
        alpha=0.4,
        epsilon=0.01,
        perturbation="reaction",
        targets=["r2", "r3", "r6"],
        threads_per_worker=1,
    )
    serial = revert_targets(published_mta_model, None, reference, direction, **kwargs)
    parallel = revert_targets(
        published_mta_model, None, reference, direction, processes=2, **kwargs
    )
    assert _ranked(parallel) == _ranked(serial)
    # The caller's model leaves the pool exactly as it entered.
    assert all(r.bounds != (0.0, 0.0) for r in published_mta_model.reactions)


@pytest.mark.requires_miqp
def test_solves_use_the_solver_defaults_and_leave_the_callers_settings(branched_model):
    # optlang's default leaves presolve off, which reports genome-scale MTA problems
    # unbounded; the solves must presolve, and must not leak that into the caller's model.
    reference, direction = _setup(branched_model)
    configuration = branched_model.solver.configuration
    before = (configuration.qp_method, configuration.presolve)
    ranking = revert_targets(branched_model, None, reference, direction, method="rmta")
    assert (configuration.qp_method, configuration.presolve) == before
    assert ranking.metadata["solver_settings"] == revert_module.SOLVER_SETTINGS
    assert revert_module.SOLVER_SETTINGS == {
        "qp": {"presolve": "auto", "qp_method": "dual"},
        "miqp": {"presolve": "auto", "qp_method": "auto"},
    }


@pytest.mark.requires_miqp
def test_the_work_limited_solve_path_scores_exactly_as_optlang(branched_model):
    # With a work limit the MIQP is solved and read back on Gurobi directly (optlang cannot
    # represent the work-limit status); a solve that finishes must give the same floats.
    reference, direction = _setup(branched_model)
    limited = revert_targets(branched_model, None, reference, direction, method="rmta")
    unlimited = revert_targets(
        branched_model, None, reference, direction, method="rmta", miqp_work_limit=None
    )
    assert [(t.target_id, t.score, dict(t.detail)) for t in limited] == [
        (t.target_id, t.score, dict(t.detail)) for t in unlimited
    ]
    assert limited.metadata["n_work_limited"] == 0
    assert limited.metadata["miqp_work_limit"] == 10_000.0
    assert unlimited.metadata["miqp_work_limit"] is None
    assert all(t.detail["miqp_proven_optimal"] == 1.0 for t in limited.targets)


@pytest.mark.requires_miqp
def test_a_miqp_stopped_at_the_work_limit_is_scored_but_not_called_optimal(
    branched_model,
):
    reference, direction = _setup(branched_model)
    ranking = revert_targets(
        branched_model, None, reference, direction, method="rmta", miqp_work_limit=0.0
    )
    assert ranking.metadata["n_work_limited"] == len(ranking.targets)
    assert ranking.metadata["n_nonoptimal"] == 0
    assert all(t.detail["miqp_proven_optimal"] == 0.0 for t in ranking.targets)
    assert all(math.isfinite(t.score) for t in ranking.targets)
