from __future__ import annotations

import pytest

from cmm.core.flux_state import reference_state_pfba
from cmm.omics.differential import (
    differential_expression,
    gene_directions,
    reaction_directions,
    restrict_to_top_changed,
)
from cobra import Metabolite, Model, Reaction

# Disease (source) vs healthy (target) gene expression for the branched model.
SOURCE = {"g1": 50.0, "g2": 100.0, "g3": 1.0, "g5": 1.0, "gb": 50.0}
TARGET = {"g1": 50.0, "g2": 1.0, "g3": 100.0, "g5": 100.0, "gb": 50.0}


def test_gene_directions_discretize_fold_change():
    dirs = gene_directions(SOURCE, TARGET)
    assert dirs["g3"] == 1  # strongly up in healthy
    assert dirs["g5"] == 1
    assert dirs["g2"] == -1  # strongly down in healthy
    assert dirs["g1"] == 0  # unchanged
    assert dirs["gb"] == 0


def test_reaction_directions_with_reference(branched_model):
    reference = reference_state_pfba(branched_model, name="disease")
    g_dirs = gene_directions(SOURCE, TARGET)
    dmap = reaction_directions(branched_model, g_dirs, reference=reference)

    # R2 active in source (v>0), enzyme down -> flux should decrease.
    assert dmap["R2"] == -1
    # R3/R5 inactive in source, enzyme up -> turn on (increase).
    assert dmap["R3"] == 1
    assert dmap["R5"] == 1
    # Unchanged enzymes and the gene-less supply stay steady.
    assert dmap["R1"] == 0
    assert dmap["BIOMASS"] == 0
    assert dmap["SUP_A"] == 0

    assert dmap.forward() == frozenset({"R3", "R5"})
    assert dmap.backward() == frozenset({"R2"})
    assert "R1" in dmap.steady()


def test_differential_expression_convenience(branched_model):
    reference = reference_state_pfba(branched_model, name="disease")
    dmap = differential_expression(branched_model, SOURCE, TARGET, reference=reference)
    assert dmap.nonsteady() == frozenset({"R2", "R3", "R5"})


def _two_gene_gpr_model():
    model = Model("gpr")
    x = Metabolite("x_c", compartment="c")
    r_and = Reaction("R_AND")
    r_and.add_metabolites({x: -1})
    r_and.gene_reaction_rule = "gA and gB"
    r_or = Reaction("R_OR")
    r_or.add_metabolites({x: -1})
    r_or.gene_reaction_rule = "gA or gB"
    model.add_reactions([r_and, r_or])
    return model


def _paper_rule(op: str, labels: tuple[int, ...]) -> int:
    """Yizhak et al. 2013 prose, transcribed directly: 'all' / 'at least one' / mixed -> 0."""

    has_up = any(label > 0 for label in labels)
    has_down = any(label < 0 for label in labels)
    if has_up and has_down:
        return 0  # "a subset ... elevated and another subset ... reduced" -> unchanged
    if op == "and":
        if all(label > 0 for label in labels):
            return 1
        if all(label < 0 for label in labels):
            return -1
        return 0
    if has_up:
        return 1
    if has_down:
        return -1
    return 0


@pytest.mark.parametrize("n_genes", [2, 3])
def test_gpr_direction_matches_yizhak_rule_on_every_label_combination(n_genes):
    from itertools import product

    from cmm.omics.differential import _eval_gpr_direction

    genes = [f"g{i}" for i in range(n_genes)]
    model = Model("gpr")
    x = Metabolite("x_c", compartment="c")
    for op in ("and", "or"):
        rxn = Reaction(f"R_{op.upper()}")
        rxn.add_metabolites({x: -1})
        rxn.gene_reaction_rule = f" {op} ".join(genes)
        model.add_reactions([rxn])

    for labels in product((-1, 0, 1), repeat=n_genes):
        g_dirs = dict(zip(genes, labels, strict=True))
        for op in ("and", "or"):
            rxn = model.reactions.get_by_id(f"R_{op.upper()}")
            assert _eval_gpr_direction(rxn.gpr, g_dirs) == _paper_rule(op, labels), (
                f"{op} {labels}"
            )


def test_gpr_and_or_combination():
    # gA up (+1), gB down (-1): conflicting evidence is 'unchanged' on both node types
    # (Yizhak et al. 2013). CMM's pre-0.4.0 signed min/max gave -1 and +1 here.
    model = _two_gene_gpr_model()
    dmap = reaction_directions(model, {"gA": 1, "gB": -1})
    assert dmap["R_AND"] == 0
    assert dmap["R_OR"] == 0


def test_gpr_or_propagates_a_single_reduced_isozyme():
    # OR(-1, 0) is 'at least one reduced' -> -1; signed max would have returned 0.
    model = _two_gene_gpr_model()
    dmap = reaction_directions(model, {"gA": 0, "gB": -1})
    assert dmap["R_OR"] == -1
    assert dmap["R_AND"] == 0  # not all subunits reduced
    assert dmap.metadata["gpr_rule"] == "yizhak2013_two_pass_binary"


def test_differential_expression_rejects_invalid_values():
    with pytest.raises(ValueError, match="non-negative"):
        gene_directions({"g": -1.0}, {"g": 1.0})
    with pytest.raises(ValueError, match="pseudocount"):
        gene_directions({"g": 1.0}, {"g": 2.0}, pseudocount=-1.0)


# --- Yizhak et al.'s top-N cut on the changed set -----------------------------


def _four_reaction_model():
    """Four single-gene reactions, so each gene's label lands on exactly one reaction."""

    model = Model("top_n")
    mets = {name: Metabolite(f"{name}_c", compartment="c") for name in "abcde"}
    for index, (gene, left, right) in enumerate(
        [("g1", "a", "b"), ("g2", "b", "c"), ("g3", "c", "d"), ("g4", "d", "e")]
    ):
        rxn = Reaction(f"R{index + 1}")
        rxn.bounds = (0.0, 100.0)
        rxn.add_metabolites({mets[left]: -1, mets[right]: 1})
        rxn.gene_reaction_rule = gene
        model.add_reactions([rxn])
    return model


def test_top_changed_cut_keeps_the_strongest_and_zeroes_the_rest():
    model = _four_reaction_model()
    # Strength order: R4 (8) > R3 (4) > R2 (2) > R1 (1); all four are labelled -1.
    lfc = {"g1": -1.0, "g2": -2.0, "g3": -4.0, "g4": -8.0}
    direction = reaction_directions(model, {g: -1 for g in lfc})
    assert len(direction.nonsteady()) == 4

    cut = restrict_to_top_changed(model, direction, lfc, 2)
    assert cut.nonsteady() == {"R3", "R4"}
    assert cut["R1"] == 0 and cut["R2"] == 0
    # The retained labels keep their sign; the cut only moves reactions into the steady set.
    assert cut["R3"] == -1 and cut["R4"] == -1
    assert cut.metadata["n_changed_before_cut"] == 4
    assert cut.metadata["n_changed_kept"] == 2
    assert cut.metadata["gpr_rule"] == "yizhak2013_two_pass_binary"


def test_top_changed_cut_is_a_no_op_when_the_set_is_already_small():
    model = _four_reaction_model()
    lfc = {"g1": -1.0, "g2": -2.0, "g3": -4.0, "g4": -8.0}
    direction = reaction_directions(model, {g: -1 for g in lfc})
    cut = restrict_to_top_changed(model, direction, lfc, 10)
    assert cut.nonsteady() == direction.nonsteady()
    assert cut.metadata["n_changed_kept"] == 4


def test_top_changed_keeps_a_tie_block_straddling_the_cut_whole():
    model = _four_reaction_model()
    # R1 strongest; R2, R3, R4 tie for second. A positional cut at 2 would keep R2 on its id.
    lfc = {"g1": -9.0, "g2": -3.0, "g3": -3.0, "g4": -3.0}
    direction = reaction_directions(model, {g: -1 for g in lfc})
    cut = restrict_to_top_changed(model, direction, lfc, 2)
    assert cut.nonsteady() == {"R1", "R2", "R3", "R4"}
    assert cut.metadata["n_changed_kept"] == 4
    assert cut.metadata["n_tied_added_at_cut"] == 2


def test_top_changed_tie_inside_the_cut_adds_nothing():
    model = _four_reaction_model()
    # R3 and R4 tie but both sit inside the top 2, so the cut stays at exactly 2.
    lfc = {"g1": -1.0, "g2": -2.0, "g3": -8.0, "g4": -8.0}
    direction = reaction_directions(model, {g: -1 for g in lfc})
    cut = restrict_to_top_changed(model, direction, lfc, 2)
    assert cut.nonsteady() == {"R3", "R4"}
    assert cut.metadata["n_tied_added_at_cut"] == 0


def test_top_changed_p_value_ties_straddling_the_cut_are_kept():
    model = _four_reaction_model()
    lfc = {"g1": -2.0, "g2": -2.0, "g3": -2.0, "g4": -2.0}
    p_values = {"g1": 1e-6, "g2": 1e-3, "g3": 1e-3, "g4": 0.04}
    direction = reaction_directions(model, {g: -1 for g in lfc})
    cut = restrict_to_top_changed(model, direction, lfc, 2, gene_p_values=p_values)
    assert cut.nonsteady() == {"R1", "R2", "R3"}
    assert cut.metadata["n_tied_added_at_cut"] == 1


def test_differential_expression_applies_the_cut():
    model = _four_reaction_model()
    source = {"g1": 8.0, "g2": 8.0, "g3": 8.0, "g4": 8.0}
    # g3 and g4 differ so no tie straddles the cut at 1.
    target = {"g1": 3.0, "g2": 1.0, "g3": 0.5, "g4": 0.0}
    uncut = differential_expression(model, source, target)
    cut = differential_expression(model, source, target, top_n_changed=1)
    assert len(cut.nonsteady()) == 1
    assert cut.nonsteady() < uncut.nonsteady()
    assert cut.metadata["top_n_changed"] == 1


def test_top_changed_cut_rejects_a_negative_count():
    model = _four_reaction_model()
    direction = reaction_directions(model, {"g1": -1})
    with pytest.raises(ValueError, match="non-negative"):
        restrict_to_top_changed(model, direction, {"g1": -1.0}, -1)


# --- Student's t-test over replicates ----------------------------------------


def _replicates(values, columns=("r1", "r2", "r3")):
    import pandas as pd

    return pd.DataFrame(values, columns=list(columns))


def test_t_test_labels_genes_by_direction_of_the_shift():
    import numpy as np

    from cmm.omics.differential import gene_directions_from_replicates

    source = _replicates(np.array([[8.0, 8.1, 7.9], [8.0, 8.1, 7.9], [8.0, 8.1, 7.9]]))
    target = _replicates(
        np.array([[11.0, 11.1, 10.9], [5.0, 5.1, 4.9], [8.0, 8.1, 7.9]])
    )
    frame = gene_directions_from_replicates(source, target)
    assert list(frame["direction"]) == [1, -1, 0]
    # The evidence travels with the label so a report can say why a gene was called.
    assert {"log2_fold_change", "t_statistic", "p_value", "significant"} <= set(frame)
    assert frame["log2_fold_change"].iloc[0] == pytest.approx(3.0, abs=0.01)


def test_fold_change_frame_matches_the_t_test_frame_shape():
    import numpy as np

    from cmm.omics.differential import (
        gene_directions_by_fold_change,
        gene_directions_from_replicates,
    )

    source = _replicates(np.array([[8.0, 8.1, 7.9], [8.0, 8.1, 7.9], [8.0, 8.1, 7.9]]))
    target = _replicates(
        np.array([[11.0, 11.1, 10.9], [5.0, 5.1, 4.9], [8.2, 8.3, 8.1]])
    )
    frame = gene_directions_by_fold_change(source, target, up_threshold=1.0)
    # Same columns as the t-test route, so a caller can swap tests without also changing
    # what it reads back; p_value is present but unset because no test was run.
    assert set(frame) == set(gene_directions_from_replicates(source, target))
    assert frame["p_value"].isna().all()
    assert list(frame["direction"]) == [1, -1, 0]
    assert frame["log2_fold_change"].iloc[0] == pytest.approx(3.0, abs=0.01)


def test_fold_change_works_on_a_single_measurement_per_state():
    import numpy as np

    from cmm.omics.differential import gene_directions_by_fold_change

    source = _replicates(np.array([[1.0], [4.0]]), columns=("only",))
    target = _replicates(np.array([[3.0], [1.0]]), columns=("only",))
    frame = gene_directions_by_fold_change(source, target, up_threshold=1.5)
    assert list(frame["log2_fold_change"]) == [2.0, -3.0]
    assert list(frame["direction"]) == [1, -1]


def test_fold_change_rejects_disjoint_identifiers_and_negative_thresholds():
    import numpy as np
    import pandas as pd

    from cmm.omics.differential import gene_directions_by_fold_change

    a = pd.DataFrame(np.ones((2, 3)), index=["a", "b"])
    b = pd.DataFrame(np.ones((2, 3)), index=["x", "y"])
    with pytest.raises(ValueError, match="share no gene ids"):
        gene_directions_by_fold_change(a, b)
    with pytest.raises(ValueError, match="non-negative"):
        gene_directions_by_fold_change(a, a, up_threshold=-1.0)


def test_t_test_needs_replicates_and_names_the_alternative():
    import numpy as np

    from cmm.omics.differential import gene_directions_from_replicates

    single = _replicates(np.array([[8.0], [8.0]]), columns=("only",))
    with pytest.raises(ValueError, match="gene_directions\\(\\)"):
        gene_directions_from_replicates(single, single)


def test_t_test_rejects_disjoint_identifiers():
    import numpy as np
    import pandas as pd

    from cmm.omics.differential import gene_directions_from_replicates

    a = pd.DataFrame(np.ones((2, 3)), index=["a", "b"])
    b = pd.DataFrame(np.ones((2, 3)), index=["x", "y"])
    with pytest.raises(ValueError, match="share no gene ids"):
        gene_directions_from_replicates(a, b)


def test_t_test_cutoff_is_validated():
    import numpy as np

    from cmm.omics.differential import gene_directions_from_replicates

    frame = _replicates(np.ones((2, 3)))
    with pytest.raises(ValueError, match="p_value_cutoff"):
        gene_directions_from_replicates(frame, frame, p_value_cutoff=0.0)


def test_top_changed_cut_can_rank_on_p_value_when_replicates_exist():
    # Fold change alone would keep R1: it has the largest |log2FC|. The p-value ordering
    # keeps R2, whose shift is smaller but far better supported — which is the paper's
    # gene-level test carried to the reaction level.
    model = _four_reaction_model()
    lfc = {"g1": -5.0, "g2": -2.0, "g3": -0.5, "g4": -0.4}
    p_values = {"g1": 0.40, "g2": 0.001, "g3": 0.9, "g4": 0.95}
    direction = reaction_directions(model, {g: -1 for g in lfc})

    by_fold = restrict_to_top_changed(model, direction, lfc, 1)
    by_p = restrict_to_top_changed(model, direction, lfc, 1, gene_p_values=p_values)
    assert by_fold.nonsteady() == {"R1"}
    assert by_p.nonsteady() == {"R2"}
    assert "log2FC" in by_fold.metadata["changed_ranking"]
    assert "p-value" in by_p.metadata["changed_ranking"]


def test_fdr_adjustment_cuts_on_benjamini_hochberg_and_keeps_the_order():
    import numpy as np
    import pandas as pd
    from scipy import stats

    from cmm.omics.differential import gene_directions_from_replicates

    rng = np.random.default_rng(0)
    genes = [f"g{i}" for i in range(40)]
    source = pd.DataFrame(rng.normal(8.0, 0.2, (40, 3)), index=genes)
    target = source + rng.normal(0.0, 0.2, (40, 3))
    target.iloc[:5] += 3.0  # five clear changes among noise
    raw = gene_directions_from_replicates(source, target)
    fdr = gene_directions_from_replicates(source, target, p_adjust="fdr_bh")

    assert "p_adjusted" not in raw.columns
    expected = stats.false_discovery_control(raw["p_value"].to_numpy(), method="bh")
    assert np.allclose(fdr["p_adjusted"].to_numpy(), expected)
    assert (fdr["significant"] == (fdr["p_adjusted"] < 0.05)).all()
    # The adjusted value is monotone (non-decreasing) in the raw one, so ordering genes by
    # either never reverses a pair; a P-ranked top-N set is the same.
    ordered = fdr.sort_values("p_value")["p_adjusted"].to_numpy()
    assert np.all(np.diff(ordered) >= -1e-15)
    assert fdr["significant"].sum() <= raw["significant"].sum()
    assert fdr.loc[genes[:5], "significant"].all()
    with pytest.raises(ValueError, match="p_adjust"):
        gene_directions_from_replicates(source, target, p_adjust="bonferroni")


def test_minimum_fold_change_keeps_only_large_significant_changes():
    import numpy as np
    import pandas as pd

    from cmm.omics.differential import gene_directions_from_replicates

    rng = np.random.default_rng(2)
    genes = ["small", "large", "flat"]
    source = pd.DataFrame(8.0 + rng.normal(0, 0.01, (3, 20)), index=genes)
    target = source.copy()
    target.loc["small"] += 0.1  # 7% change: significant with 20 replicates
    target.loc["large"] -= 1.0
    plain = gene_directions_from_replicates(source, target)
    sized = gene_directions_from_replicates(source, target, min_abs_log2fc=0.263)

    assert plain.loc["small", "significant"] and plain.loc["large", "significant"]
    assert not sized.loc["small", "significant"]
    assert sized.loc["small", "direction"] == 0
    assert sized.loc["large", "direction"] == -1
    assert not sized.loc["flat", "significant"]
    with pytest.raises(ValueError, match="min_abs_log2fc"):
        gene_directions_from_replicates(source, target, min_abs_log2fc=-1.0)


# --- limma moderated t-test (Bioconductor, via Rscript) ----------------------


def _limma_available() -> bool:
    from cmm.omics.differential import LimmaUnavailableError, limma_status

    try:
        limma_status()
    except LimmaUnavailableError:
        return False
    return True


def requires_limma(test):
    """Marked for ``-m`` selection, and skipped where R or limma is absent."""

    skip = pytest.mark.skipif(
        not _limma_available(),
        reason="Rscript with Bioconductor limma is not installed",
    )
    return pytest.mark.requires_limma(skip(test))


def _golden_matrix():
    """40 genes x 6 samples; g1 up 1.5 and g2 down 1.0 in the last three columns."""

    import numpy as np
    import pandas as pd

    i = np.arange(1, 41)[:, None]
    j = np.arange(1, 7)[None, :]
    values = 6 + ((i * 7 + j * 13) % 11) / 10
    values[0, 3:] += 1.5
    values[1, 3:] -= 1.0
    index = [f"g{k}" for k in range(1, 41)]
    source = pd.DataFrame(values[:, :3], index=index, columns=["a", "b", "c"])
    target = pd.DataFrame(values[:, 3:], index=index, columns=["d", "e", "f"])
    return source, target


@requires_limma
def test_limma_returns_the_packages_own_moderated_statistics():
    from cmm.omics.differential import gene_directions_limma

    source, target = _golden_matrix()
    frame = gene_directions_limma(source, target, p_adjust="fdr_bh")
    # Reference values from limma 3.58.1 itself (lmFit + eBayes + topTable, BH), computed
    # directly in R on the same matrix; the wrapper must pass them through unchanged.
    assert frame.loc["g1", "log2_fold_change"] == pytest.approx(1.733333333333333)
    assert frame.loc["g1", "t_statistic"] == pytest.approx(6.506356969734484, rel=1e-9)
    assert frame.loc["g1", "p_value"] == pytest.approx(9.41034952346166e-10, rel=1e-6)
    assert frame.loc["g1", "p_adjusted"] == pytest.approx(
        3.76413980938466e-08, rel=1e-6
    )
    assert frame.loc["g2", "t_statistic"] == pytest.approx(-5.630501223808692, rel=1e-9)
    assert frame.loc["g1", "B"] == pytest.approx(14.07841185085539, rel=1e-6)
    assert frame.loc["g3", "p_value"] == pytest.approx(0.382421460445779, rel=1e-6)
    assert list(frame.index) == list(source.index)
    assert frame.loc["g1", "direction"] == 1 and frame.loc["g2", "direction"] == -1
    assert frame["direction"].abs().sum() == 2
    assert frame.attrs["limma"]["n_genes_tested"] == 40
    assert (
        frame.attrs["limma"]["df_prior"] == "Inf"
    )  # one shared variance, as limma reports


@requires_limma
def test_limma_frame_matches_the_t_test_frame_columns():
    from cmm.omics.differential import (
        gene_directions_from_replicates,
        gene_directions_limma,
    )

    source, target = _golden_matrix()
    limma = gene_directions_limma(source, target)
    ttest = gene_directions_from_replicates(source, target)
    assert set(ttest.columns) <= set(limma.columns)
    assert "p_adjusted" not in limma  # only with p_adjust="fdr_bh"


@requires_limma
def test_limma_minimum_fold_change_and_raw_cutoff():
    from cmm.omics.differential import gene_directions_limma

    source, target = _golden_matrix()
    frame = gene_directions_limma(source, target, min_abs_log2fc=1.6)
    assert frame["direction"].to_dict()["g1"] == 1
    assert frame["direction"].to_dict()["g2"] == 0  # |log2FC| 1.5 < 1.6


@requires_limma
def test_limma_b_statistic_criterion_replaces_the_p_cut():
    from cmm.omics.differential import gene_directions_limma

    source, target = _golden_matrix()
    # g1 has B 14.08 and g2 8.82 (limma 3.58.1). A P cutoff no gene meets shows that the B
    # criterion, not P, decides: g1 passes B > 14, g2 does not; B > 8 keeps both.
    strict = gene_directions_limma(
        source, target, min_b_statistic=14.0, p_value_cutoff=1e-30
    )
    assert strict["direction"].to_dict()["g1"] == 1
    assert strict["direction"].to_dict()["g2"] == 0
    assert strict["direction"].abs().sum() == 1
    assert strict.attrs["limma"]["criterion"] == "B"
    assert strict.attrs["limma"]["min_b_statistic"] == 14.0
    loose = gene_directions_limma(source, target, min_b_statistic=8.0)
    assert loose.loc["g2", "direction"] == -1
    # the fold-change floor still applies under the B criterion
    sized = gene_directions_limma(
        source, target, min_b_statistic=8.0, min_abs_log2fc=1.6
    )
    assert sized.loc["g2", "direction"] == 0 and sized.loc["g1", "direction"] == 1
    assert gene_directions_limma(source, target).attrs["limma"]["criterion"] == "P"


@requires_limma
def test_paired_limma_tests_the_treatment_within_pairs():
    import numpy as np
    import pandas as pd

    from cmm.omics.differential import gene_directions_limma

    # Three donors whose baselines differ far more than the treatment shifts them. Gene
    # "treated" moves by +1 log2 within every donor; the 200 background genes do not move.
    rng = np.random.default_rng(7)
    donor = np.array([0.0, 3.0, -3.0])
    base = rng.normal(8.0, 1.0, size=(201, 1))
    noise_s = rng.normal(0.0, 0.1, size=(201, 3))
    noise_t = rng.normal(0.0, 0.1, size=(201, 3))
    source = pd.DataFrame(
        base + donor + noise_s, index=["treated", *map(str, range(200))]
    )
    target = pd.DataFrame(base + donor + noise_t, index=source.index)
    target.loc["treated"] += 1.0
    source.columns = ["s1", "s2", "s3"]
    target.columns = ["t1", "t2", "t3"]

    unpaired = gene_directions_limma(source, target, p_adjust="fdr_bh")
    paired = gene_directions_limma(source, target, p_adjust="fdr_bh", paired=True)
    assert unpaired.loc["treated", "direction"] == 0
    assert paired.loc["treated", "direction"] == 1
    assert paired.loc["treated", "p_value"] < 1e-4 < unpaired.loc["treated", "p_value"]
    # balanced pairs: the paired log2 fold change is the mean within-pair difference
    assert paired.loc["treated", "log2_fold_change"] == pytest.approx(
        (target.loc["treated"].to_numpy() - source.loc["treated"].to_numpy()).mean()
    )
    info = paired.attrs["limma"]
    assert info["paired"] is True and info["design"] == "~pair + group"
    assert info["pairs"] == [["s1", "t1"], ["s2", "t2"], ["s3", "t3"]]
    assert unpaired.attrs["limma"]["design"] == "~group"
    assert "pairs" not in unpaired.attrs["limma"]


def test_limma_validates_inputs_before_calling_r():
    import numpy as np
    import pandas as pd

    from cmm.omics.differential import gene_directions_limma

    one = pd.DataFrame(np.ones((2, 1)), index=["a", "b"])
    three = pd.DataFrame(np.ones((2, 3)), index=["a", "b"])
    with pytest.raises(ValueError, match="two replicates"):
        gene_directions_limma(one, three)
    with pytest.raises(ValueError, match="share no gene ids"):
        gene_directions_limma(three, three.set_axis(["x", "y"]))
    with pytest.raises(ValueError, match="p_adjust"):
        gene_directions_limma(three, three, p_adjust="holm")
    with pytest.raises(ValueError, match="cannot be combined"):
        gene_directions_limma(three, three, min_b_statistic=4.25, p_adjust="fdr_bh")
    with pytest.raises(ValueError, match="finite"):
        gene_directions_limma(three, three, min_b_statistic=float("nan"))
    two = pd.DataFrame(np.ones((2, 2)), index=["a", "b"])
    with pytest.raises(ValueError, match="same number of columns"):
        gene_directions_limma(two, three, paired=True)
    gap = three.copy()
    gap.iloc[0, 0] = np.nan
    with pytest.raises(ValueError, match="missing values"):
        gene_directions_limma(gap, three)


def test_limma_status_names_a_missing_rscript():
    from cmm.omics.differential import LimmaUnavailableError, limma_status

    with pytest.raises(LimmaUnavailableError, match="was not found"):
        limma_status("no-such-rscript-cmm")


def test_top_changed_cut_ignores_untested_genes_in_the_p_value_ranking():
    model = _four_reaction_model()
    lfc = {"g1": -8.0, "g2": -1.0, "g3": -1.0, "g4": -1.0}
    direction = reaction_directions(model, {g: -1 for g in lfc})
    # g1 was never tested (NaN P, e.g. removed by voom's filterByExpr): it carries no evidence
    # and must rank last, not be carried to the front by a NaN comparison.
    p_values = {"g1": float("nan"), "g2": 0.01, "g3": 0.02, "g4": 0.03}
    cut = restrict_to_top_changed(model, direction, lfc, 2, gene_p_values=p_values)
    assert cut.nonsteady() == {"R2", "R3"}


# --- limma-voom (raw RNA-seq counts; edgeR + limma via Rscript) ---------------


def _voom_available() -> bool:
    from cmm.omics.differential import LimmaUnavailableError, limma_voom_status

    try:
        limma_voom_status()
    except LimmaUnavailableError:
        return False
    return True


def requires_limma_voom(test):
    """Skipped where R, limma or edgeR is absent."""

    skip = pytest.mark.skipif(
        not _voom_available(),
        reason="Rscript with Bioconductor limma and edgeR is not installed",
    )
    return pytest.mark.requires_limma(skip(test))


def _voom_counts():
    """300 genes x 6 negative-binomial libraries; "up" 4x and "down" 1/4x in the target."""

    import numpy as np
    import pandas as pd

    rng = np.random.default_rng(11)
    mu = rng.gamma(2.0, 100.0, size=(300, 1)) * np.ones((1, 6))
    mu[0, 3:] *= 4.0
    mu[1, 3:] /= 4.0
    mu[2:12, :] = 0.2  # barely expressed: filterByExpr removes these ten
    lib = np.array([1.0, 1.3, 0.8, 1.1, 0.9, 1.2])
    values = rng.negative_binomial(10, 10 / (10 + mu * lib))
    index = ["up", "down", *[f"g{k}" for k in range(298)]]
    source = pd.DataFrame(values[:, :3], index=index, columns=["s1", "s2", "s3"])
    target = pd.DataFrame(values[:, 3:], index=index, columns=["t1", "t2", "t3"])
    return source, target


def test_looks_like_counts_accepts_only_non_negative_whole_numbers():
    import pandas as pd

    from cmm.omics.differential import looks_like_counts

    assert looks_like_counts(pd.DataFrame({"a": [0, 3, 12], "b": [1.0, 0.0, 7.0]}))
    assert not looks_like_counts(pd.DataFrame({"a": [0.5, 3.0]}))  # TPM-like
    assert not looks_like_counts(pd.DataFrame({"a": [-1, 3]}))  # log2-like
    assert not looks_like_counts(pd.DataFrame({"a": [0, 0]}))  # nothing measured
    assert not looks_like_counts(pd.DataFrame({"a": [1.0, float("nan")]}))


def test_limma_voom_refuses_values_that_are_not_counts():
    from cmm.omics.differential import gene_directions_limma_voom

    source, target = _voom_counts()
    with pytest.raises(ValueError, match="raw read counts"):
        gene_directions_limma_voom(source + 0.5, target)


@requires_limma_voom
def test_limma_voom_returns_the_packages_own_statistics():
    from cmm.omics.differential import gene_directions_limma_voom

    source, target = _voom_counts()
    frame = gene_directions_limma_voom(source, target, p_adjust="fdr_bh")
    # Reference values from a direct limma 3.58.1 / edgeR 4.0.16 session (DGEList,
    # filterByExpr, calcNormFactors, voom, lmFit, eBayes, topTable BH) on the same counts.
    assert frame.loc["up", "log2_fold_change"] == pytest.approx(1.457523, abs=1e-5)
    assert frame.loc["up", "t_statistic"] == pytest.approx(3.904863, abs=1e-5)
    assert frame.loc["up", "p_value"] == pytest.approx(2.777141e-04, rel=1e-5)
    assert frame.loc["up", "p_adjusted"] == pytest.approx(0.040268547, rel=1e-5)
    assert frame.loc["down", "t_statistic"] == pytest.approx(-5.168758, abs=1e-5)
    assert frame.loc["down", "B"] == pytest.approx(4.2052402, abs=1e-5)
    assert frame.loc["up", "direction"] == 1 and frame.loc["down", "direction"] == -1
    # Filtered genes stay in the frame, untested and never significant.
    assert not frame.loc["g0", "tested"] and frame.loc["g0", "direction"] == 0
    assert not frame.loc["g0", "significant"]
    info = frame.attrs["limma"]
    assert info["n_genes_given"] == 300
    assert info["n_genes_tested"] == 290 and info["n_genes_filtered"] == 10
    assert info["df_prior"] == pytest.approx(47.05344, abs=1e-4)
    assert info["tmm_factor_range"] == pytest.approx([0.9885145, 1.0162566], abs=1e-6)
    assert "voom" in info["pipeline"] and info["edgeR"]
    assert info["design"] == "~group" and info["paired"] is False


@requires_limma_voom
def test_limma_voom_b_criterion_and_paired_design_are_recorded():
    from cmm.omics.differential import gene_directions_limma_voom

    source, target = _voom_counts()
    strict = gene_directions_limma_voom(source, target, min_b_statistic=1.0)
    assert strict.loc["down", "direction"] == -1  # B 4.21
    assert strict.loc["up", "direction"] == 0  # B 0.31
    assert strict.attrs["limma"]["criterion"] == "B"
    paired = gene_directions_limma_voom(source, target, paired=True)
    assert paired.attrs["limma"]["design"] == "~pair + group"
    assert paired.attrs["limma"]["pairs"] == [["s1", "t1"], ["s2", "t2"], ["s3", "t3"]]
