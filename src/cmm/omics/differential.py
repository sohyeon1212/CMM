"""Two-state differential expression -> per-reaction desired flux direction.

Revert-metabolism (and the MTA family generally) needs more than single-state expression
constraints: it needs to know, for each reaction, whether flux should *increase*,
*decrease*, or *stay* when moving from a source state (e.g. disease) to a target state
(e.g. healthy). This module derives that per-reaction direction label from gene expression
in the two states, mapped through the GPR and combined with the source reference flux sign.

Direction codes: +1 increase (forward), -1 decrease (backward), 0 steady/ambiguous.
"""

from __future__ import annotations

import ast
import math
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Literal

from cobra import Model

from cmm.core.flux_state import FluxState

if TYPE_CHECKING:  # pandas stays out of import time
    import pandas as pd


@dataclass(frozen=True)
class DirectionMap:
    """Per-reaction desired flux-change direction (+1 / -1 / 0)."""

    directions: Mapping[str, int]
    metadata: Mapping[str, object] = field(default_factory=dict)

    def __post_init__(self) -> None:
        normalized = {str(k): int(v) for k, v in self.directions.items()}
        invalid = {
            key: value for key, value in normalized.items() if value not in {-1, 0, 1}
        }
        if invalid:
            raise ValueError(f"direction values must be -1, 0, or 1; got {invalid}")
        object.__setattr__(self, "directions", normalized)
        object.__setattr__(self, "metadata", dict(self.metadata))

    def __getitem__(self, reaction_id: str) -> int:
        return self.directions[reaction_id]

    def __len__(self) -> int:
        return len(self.directions)

    def get(self, reaction_id: str, default: int = 0) -> int:
        return self.directions.get(reaction_id, default)

    def items(self):
        return self.directions.items()

    def forward(self) -> frozenset[str]:
        return frozenset(r for r, d in self.directions.items() if d > 0)

    def backward(self) -> frozenset[str]:
        return frozenset(r for r, d in self.directions.items() if d < 0)

    def steady(self) -> frozenset[str]:
        return frozenset(r for r, d in self.directions.items() if d == 0)

    def nonsteady(self) -> frozenset[str]:
        return self.forward() | self.backward()


def gene_log2_fold_change(
    source: Mapping[str, float],
    target: Mapping[str, float],
    pseudocount: float = 1.0,
) -> dict[str, float]:
    """log2((target + pseudo) / (source + pseudo)) over genes present in both states."""

    if pseudocount < 0 or not math.isfinite(pseudocount):
        raise ValueError("pseudocount must be finite and non-negative")
    genes = set(source) & set(target)
    out: dict[str, float] = {}
    for g in genes:
        source_value = float(source[g])
        target_value = float(target[g])
        if (
            not math.isfinite(source_value)
            or not math.isfinite(target_value)
            or source_value < 0
            or target_value < 0
        ):
            raise ValueError(
                f"expression for gene {g!r} must be finite and non-negative"
            )
        numerator = target_value + pseudocount
        denominator = source_value + pseudocount
        if denominator == 0:
            out[g] = 0.0 if numerator == 0 else math.inf
        elif numerator == 0:
            out[g] = -math.inf
        else:
            out[g] = math.log2(numerator / denominator)
    return out


def gene_directions(
    source: Mapping[str, float],
    target: Mapping[str, float],
    *,
    up_threshold: float = 1.0,
    down_threshold: float = 1.0,
    pseudocount: float = 1.0,
) -> dict[str, int]:
    """Discretize gene log2 fold change into +1 (up in target) / -1 (down) / 0."""

    if up_threshold < 0 or down_threshold < 0:
        raise ValueError("fold-change thresholds must be non-negative")
    lfc = gene_log2_fold_change(source, target, pseudocount=pseudocount)
    out: dict[str, int] = {}
    for g, value in lfc.items():
        if value >= up_threshold:
            out[g] = 1
        elif value <= -down_threshold:
            out[g] = -1
        else:
            out[g] = 0
    return out


def gene_directions_from_replicates(
    source: "pd.DataFrame",
    target: "pd.DataFrame",
    *,
    p_value_cutoff: float = 0.05,
    p_adjust: Literal["none", "fdr_bh"] = "none",
    min_abs_log2fc: float = 0.0,
) -> "pd.DataFrame":
    """Discretize replicate expression by Student's t-test, as Yizhak et al. (2013) specify.

    Their step 2 applies "the Student's t-test to the source and target gene expression
    measurements" at P < 0.05 and splits genes three ways. :func:`gene_directions` cuts on
    fold change instead, which is all a single measurement per gene supports; this is the
    published route and needs replicates.

    Both frames are indexed by gene with one column per replicate. Values are treated as
    already log-scaled — as microarray and RNA-seq summaries usually are — so the difference
    of means is the log2 fold change.

    ``p_adjust="fdr_bh"`` applies the Benjamini-Hochberg correction across the compared genes
    and cuts on the adjusted value, the filter Valcárcel et al. (2019) used for the prostate
    cancer data. Yizhak et al. cut on the raw P value, which stays the default. The adjusted
    value is monotone in the raw one, so the gene *order* — and therefore any top-N changed
    set taken from it — is the same either way; only how many genes pass can differ.

    ``min_abs_log2fc`` additionally requires ``|log2 fold change|`` to reach a size. With many
    replicates the t-test calls even very small changes significant, and a P-ranked top-N set
    then fills with them. Valcárcel et al. pair their significance filter with a fold change of
    at least 20% (``log2(1.2) ≈ 0.263``). The default ``0.0`` is
    Yizhak et al.'s test alone.

    Returns the evidence alongside the label, because a direction map on its own cannot be
    audited: the report has to be able to say which genes drove it and how strongly.
    """

    import numpy as np
    import pandas as pd
    from scipy import stats

    if min_abs_log2fc < 0.0:
        raise ValueError("min_abs_log2fc must be non-negative")

    if not 0.0 < p_value_cutoff <= 1.0:
        raise ValueError("p_value_cutoff must be in (0, 1]")
    if p_adjust not in ("none", "fdr_bh"):
        raise ValueError("p_adjust must be 'none' or 'fdr_bh'")
    shared = source.index.intersection(target.index)
    if not len(shared):
        raise ValueError(
            "source and target expression share no gene ids; check that both use the same "
            "identifier system"
        )
    if source.shape[1] < 2 or target.shape[1] < 2:
        raise ValueError(
            "the t-test needs at least two replicates on each side; this pair has "
            f"{source.shape[1]} and {target.shape[1]}. Use gene_directions() for a "
            "fold-change cut, and state that the published test was not applied."
        )
    src, tgt = source.loc[shared], target.loc[shared]
    statistic, p_value = stats.ttest_ind(
        tgt.to_numpy(), src.to_numpy(), axis=1, equal_var=True
    )
    frame = pd.DataFrame(
        {
            "log2_fold_change": tgt.mean(axis=1) - src.mean(axis=1),
            "t_statistic": statistic,
            "p_value": p_value,
        },
        index=shared,
    )
    if p_adjust == "fdr_bh":
        tested = frame["p_value"].notna()
        adjusted = pd.Series(np.nan, index=frame.index)
        if tested.any():
            adjusted[tested] = stats.false_discovery_control(
                frame.loc[tested, "p_value"].to_numpy(), method="bh"
            )
        frame["p_adjusted"] = adjusted
        frame["significant"] = frame["p_adjusted"] < p_value_cutoff
    else:
        frame["significant"] = frame["p_value"] < p_value_cutoff
    if min_abs_log2fc > 0.0:
        frame["significant"] &= frame["log2_fold_change"].abs() >= min_abs_log2fc
    # +1 means elevated in the target, so the source reaction's activity must rise.
    frame["direction"] = np.where(
        ~frame["significant"], 0, np.where(frame["log2_fold_change"] > 0, 1, -1)
    ).astype(int)
    return frame


LIMMA_SCRIPT = "limma_moderated_t.R"
LIMMA_VOOM_SCRIPT = "limma_voom.R"


class LimmaUnavailableError(RuntimeError):
    """Rscript or a needed Bioconductor package (``limma``, ``edgeR``) cannot be used."""


def _rscript_environment() -> dict[str, str]:
    import os

    environment = dict(os.environ)
    environment.update({"TZ": "UTC", "LANG": "C.UTF-8", "LC_ALL": "C.UTF-8"})
    return environment


def _finite_or_text(value: float) -> float | str:
    return value if math.isfinite(value) else ("Inf" if value > 0 else "-Inf")


def limma_status(rscript: str = "Rscript") -> dict[str, str]:
    """Versions of R and limma that :func:`gene_directions_limma` would use.

    Raises :class:`LimmaUnavailableError` naming what is missing, so a workflow can stop before
    its expensive stages rather than after them.
    """

    import shutil
    import subprocess

    executable = shutil.which(rscript)
    if executable is None:
        raise LimmaUnavailableError(
            f"Rscript executable {rscript!r} was not found; significance='limma' calls the "
            "Bioconductor limma package through R"
        )
    completed = subprocess.run(
        [
            executable,
            "--vanilla",
            "-e",
            'cat(as.character(packageVersion("limma")), "\\n", '
            'R.version$major, ".", R.version$minor, "\\n", sep = "")',
        ],
        env=_rscript_environment(),
        capture_output=True,
        check=False,
    )
    if completed.returncode != 0:
        detail = completed.stderr.decode("utf-8", errors="replace").strip()
        raise LimmaUnavailableError(
            "the Bioconductor package 'limma' is not installed for "
            f"{executable}: {detail or 'no output'}. Install it with "
            "BiocManager::install('limma')"
        )
    lines = completed.stdout.decode("utf-8", errors="replace").split()
    return {"limma": lines[0], "R": lines[1], "rscript": executable}


def limma_voom_status(rscript: str = "Rscript") -> dict[str, str]:
    """Versions of R, limma and edgeR that :func:`gene_directions_limma_voom` would use.

    voom's library normalisation (TMM) and low-count filter (``filterByExpr``) come from edgeR,
    so both packages must load. Raises :class:`LimmaUnavailableError` naming what is missing.
    """

    import subprocess

    status = limma_status(rscript)
    completed = subprocess.run(
        [
            status["rscript"],
            "--vanilla",
            "-e",
            'cat(as.character(packageVersion("edgeR")), "\\n", sep = "")',
        ],
        env=_rscript_environment(),
        capture_output=True,
        check=False,
    )
    if completed.returncode != 0:
        detail = completed.stderr.decode("utf-8", errors="replace").strip()
        raise LimmaUnavailableError(
            "the Bioconductor package 'edgeR' is not installed for "
            f"{status['rscript']}: {detail or 'no output'}. limma-voom needs it for TMM "
            "normalisation; install it with BiocManager::install('edgeR')"
        )
    status["edgeR"] = completed.stdout.decode("utf-8", errors="replace").split()[0]
    return status


def looks_like_counts(table: "pd.DataFrame") -> bool:
    """Whether every value is a non-negative whole number, as raw read counts are.

    A heuristic for preflight warnings, not a platform detector: normalised microarray values
    and TPM are almost never all integers, while raw RNA-seq counts always are.
    """

    import numpy as np

    values = table.to_numpy(dtype=float)
    return bool(
        values.size
        and np.isfinite(values).all()
        and (values >= 0).all()
        and (values == np.round(values)).all()
        and values.max() > 0
    )


def gene_directions_limma_voom(
    source_counts: "pd.DataFrame",
    target_counts: "pd.DataFrame",
    *,
    p_value_cutoff: float = 0.05,
    p_adjust: Literal["none", "fdr_bh"] = "none",
    min_abs_log2fc: float = 0.0,
    min_b_statistic: float | None = None,
    paired: bool = False,
    rscript: str = "Rscript",
) -> "pd.DataFrame":
    """Discretize RNA-seq read counts by limma-voom (Law et al. 2014).

    The RNA-seq counterpart of :func:`gene_directions_limma`. Valcárcel et al. (2019) select
    changed genes with limma; for count data the limma authors' pipeline is voom, which
    estimates the mean-variance trend of log-counts and gives every observation a precision
    weight before the same linear model and empirical-Bayes moderation. This calls the
    Bioconductor packages through ``Rscript`` and returns their statistics unchanged:
    ``DGEList`` -> ``filterByExpr`` -> ``calcNormFactors`` (TMM) -> ``voom`` -> ``lmFit`` ->
    ``eBayes`` -> ``topTable``.

    Both frames hold **raw read counts** (non-negative whole numbers) indexed by gene, one
    column per replicate, for every measured gene: the variance prior and TMM factors are
    estimated from all rows. Genes that ``filterByExpr`` removes as too lowly expressed to test
    are returned with ``tested=False``, missing statistics and direction 0.

    ``p_adjust``, ``min_abs_log2fc``, ``min_b_statistic`` and ``paired`` behave as in
    :func:`gene_directions_limma`. ``frame.attrs["limma"]`` records the R, limma and edgeR
    versions, the design, the number of genes tested and filtered, and the TMM factor range.
    """

    import subprocess
    import tempfile
    from importlib import resources
    from pathlib import Path

    import numpy as np
    import pandas as pd

    if min_abs_log2fc < 0.0:
        raise ValueError("min_abs_log2fc must be non-negative")
    if not 0.0 < p_value_cutoff <= 1.0:
        raise ValueError("p_value_cutoff must be in (0, 1]")
    if p_adjust not in ("none", "fdr_bh"):
        raise ValueError("p_adjust must be 'none' or 'fdr_bh'")
    if min_b_statistic is not None:
        if not np.isfinite(min_b_statistic):
            raise ValueError("min_b_statistic must be a finite number")
        if p_adjust != "none":
            raise ValueError(
                "min_b_statistic replaces the P criterion; it cannot be combined with "
                "p_adjust='fdr_bh'"
            )
    shared = source_counts.index.intersection(target_counts.index)
    if not len(shared):
        raise ValueError(
            "source and target counts share no gene ids; check that both use the same "
            "identifier system"
        )
    if source_counts.shape[1] < 2 or target_counts.shape[1] < 2:
        raise ValueError(
            "limma-voom needs at least two replicates on each side; this pair has "
            f"{source_counts.shape[1]} and {target_counts.shape[1]}"
        )
    if paired and source_counts.shape[1] != target_counts.shape[1]:
        raise ValueError(
            "a paired limma design pairs source column k with target column k, so both "
            f"sides need the same number of columns; this pair has "
            f"{source_counts.shape[1]} and {target_counts.shape[1]}"
        )
    src, tgt = source_counts.loc[shared], target_counts.loc[shared]
    for role, table in (("source", src), ("target", tgt)):
        if not looks_like_counts(table):
            raise ValueError(
                f"{role} counts must be raw read counts (non-negative whole numbers); "
                "voom models count data, so normalised values (TPM, FPKM, CPM, log2) "
                "cannot be used. For normalised expression use significance='limma'"
            )

    status = limma_voom_status(rscript)
    script = resources.files("cmm.omics").joinpath(LIMMA_VOOM_SCRIPT)
    with (
        tempfile.TemporaryDirectory(prefix="cmm-voom-") as tmp,
        resources.as_file(script) as script_path,
    ):
        work = Path(tmp)
        values = pd.concat([src, tgt], axis=1)
        values.columns = [f"source_{i}" for i in range(1, src.shape[1] + 1)] + [
            f"target_{i}" for i in range(1, tgt.shape[1] + 1)
        ]
        values.index = [str(gene) for gene in values.index]
        values.astype("int64").to_csv(work / "input.csv", index_label="gene_id")
        completed = subprocess.run(
            [
                status["rscript"],
                "--vanilla",
                str(script_path),
                str(work / "input.csv"),
                str(src.shape[1]),
                str(work / "output.csv"),
                str(work / "versions.txt"),
                *(["paired"] if paired else []),
            ],
            env=_rscript_environment(),
            capture_output=True,
            check=False,
        )
        if completed.returncode != 0:
            detail = "\n".join(
                stream.decode("utf-8", errors="replace").strip()
                for stream in (completed.stdout, completed.stderr)
            ).strip()
            raise LimmaUnavailableError(
                f"limma-voom failed ({completed.returncode}): {detail}"
            )
        result = pd.read_csv(work / "output.csv", dtype={"gene_id": str})
        versions = dict(
            line.split("=", 1)
            for line in (work / "versions.txt").read_text().splitlines()
            if "=" in line
        )

    if list(result["gene_id"]) != [str(gene) for gene in shared]:
        raise LimmaUnavailableError(
            "limma-voom returned genes in a different order than given"
        )
    tested = result["tested"].astype(str).str.upper().eq("TRUE").to_numpy()
    frame = pd.DataFrame(
        {
            "log2_fold_change": result["log2_fold_change"].to_numpy(),
            "t_statistic": result["t_statistic"].to_numpy(),
            "p_value": result["p_value"].to_numpy(),
        },
        index=shared,
    )
    b_statistic = result["B"].to_numpy()
    if min_b_statistic is not None:
        significant = b_statistic > min_b_statistic
    elif p_adjust == "fdr_bh":
        frame["p_adjusted"] = result["p_adjusted_bh"].to_numpy()
        significant = frame["p_adjusted"].to_numpy() < p_value_cutoff
    else:
        significant = frame["p_value"].to_numpy() < p_value_cutoff
    if min_abs_log2fc > 0.0:
        significant &= np.abs(frame["log2_fold_change"].to_numpy()) >= min_abs_log2fc
    # NaN comparisons are False, so a filtered gene is never significant.
    frame["significant"] = significant & tested
    frame["direction"] = np.where(
        ~frame["significant"], 0, np.where(frame["log2_fold_change"] > 0, 1, -1)
    ).astype(int)
    frame["B"] = b_statistic
    frame["df_total"] = result["df_total"].to_numpy()
    frame["tested"] = tested
    frame.attrs["limma"] = {
        "limma": versions.get("limma", status["limma"]),
        "edgeR": versions.get("edgeR", status["edgeR"]),
        "R": versions.get("R", status["R"]),
        "pipeline": "DGEList, filterByExpr, calcNormFactors(TMM), voom, lmFit, eBayes",
        "df_prior": _finite_or_text(float(result["df_prior"].iloc[0])),
        "s2_prior": float(result["s2_prior"].iloc[0]),
        "n_genes_given": int(len(frame)),
        "n_genes_tested": int(tested.sum()),
        "n_genes_filtered": int((~tested).sum()),
        "tmm_factor_range": [
            float(result["norm_factor_min"].iloc[0]),
            float(result["norm_factor_max"].iloc[0]),
        ],
        "criterion": "B" if min_b_statistic is not None else "P",
        "min_b_statistic": min_b_statistic,
        "paired": bool(paired),
        "design": "~pair + group" if paired else "~group",
        **(
            {"pairs": [[str(s), str(g)] for s, g in zip(src.columns, tgt.columns)]}
            if paired
            else {}
        ),
    }
    return frame


def gene_directions_limma(
    source: "pd.DataFrame",
    target: "pd.DataFrame",
    *,
    p_value_cutoff: float = 0.05,
    p_adjust: Literal["none", "fdr_bh"] = "none",
    min_abs_log2fc: float = 0.0,
    min_b_statistic: float | None = None,
    paired: bool = False,
    rscript: str = "Rscript",
) -> "pd.DataFrame":
    """Discretize replicate expression by limma's moderated t-test (Valcárcel et al. 2019).

    Valcárcel et al. select changed genes with limma (Ritchie et al. 2015) in every data set
    they analyse; for the prostate cancer data the cut is a BH-adjusted P < 0.05. limma fits a
    linear model per gene and shrinks each gene's residual variance toward a prior estimated
    from all genes (empirical Bayes, Smyth 2004). With few replicates per state that borrowing
    is what separates it from :func:`gene_directions_from_replicates`'s ordinary t-test, so the
    two tests can pass very different gene sets on the same data.

    CMM does not reimplement limma: this calls the Bioconductor package through ``Rscript``
    (``lmFit`` on a two-group design, ``eBayes``, ``topTable`` with BH adjustment) and returns
    its statistics unchanged. Because the variance prior is estimated from every row, the rows
    passed in are the tested population: pass the whole measured gene set, not only the model's
    genes, to match a whole-array analysis, and pass each gene once.

    Both frames are indexed by gene with one column per replicate, already on the log2 scale.
    ``p_adjust`` and ``min_abs_log2fc`` behave as in :func:`gene_directions_from_replicates`.

    ``min_b_statistic`` switches the criterion from P to limma's B statistic (the log-odds that
    the gene is differentially expressed): a gene counts as changed when ``B > min_b_statistic``,
    and ``p_value_cutoff`` is then not used. Valcárcel et al. select their Alzheimer's genes this
    way (B > 4.25 with a 20% fold change). It cannot be combined with ``p_adjust="fdr_bh"``,
    so one run has one criterion. ``min_abs_log2fc`` applies to either criterion.

    ``paired=True`` is for designs where source column *k* and target column *k* come from
    the same subject (donor, patient, culture batch). The limma design gains a pair factor
    (``~pair + group``), so the group effect is tested within pairs and between-subject
    variation is not counted as noise. Pairing is by column position, so both frames must have
    the same number of columns in matching order. With subject effects larger than the
    treatment effect, an unpaired fit can find nothing that a paired fit finds. Valcárcel et
    al. fit the two-group design; a paired fit is a CMM option for paired data.
    The returned frame has the same columns as that function plus limma's ``B`` statistic and
    moderated degrees of freedom; ``frame.attrs["limma"]`` records the R and limma versions.
    """

    import subprocess
    import tempfile
    from importlib import resources
    from pathlib import Path

    import numpy as np
    import pandas as pd

    if min_abs_log2fc < 0.0:
        raise ValueError("min_abs_log2fc must be non-negative")
    if not 0.0 < p_value_cutoff <= 1.0:
        raise ValueError("p_value_cutoff must be in (0, 1]")
    if p_adjust not in ("none", "fdr_bh"):
        raise ValueError("p_adjust must be 'none' or 'fdr_bh'")
    if min_b_statistic is not None:
        if not np.isfinite(min_b_statistic):
            raise ValueError("min_b_statistic must be a finite number")
        if p_adjust != "none":
            raise ValueError(
                "min_b_statistic replaces the P criterion; it cannot be combined with "
                "p_adjust='fdr_bh'"
            )
    shared = source.index.intersection(target.index)
    if not len(shared):
        raise ValueError(
            "source and target expression share no gene ids; check that both use the same "
            "identifier system"
        )
    if source.shape[1] < 2 or target.shape[1] < 2:
        raise ValueError(
            "limma needs at least two replicates on each side; this pair has "
            f"{source.shape[1]} and {target.shape[1]}. Use gene_directions() for a "
            "fold-change cut, and state that the published test was not applied."
        )
    if paired and source.shape[1] != target.shape[1]:
        raise ValueError(
            "a paired limma design pairs source column k with target column k, so both "
            f"sides need the same number of columns; this pair has {source.shape[1]} and "
            f"{target.shape[1]}"
        )
    src, tgt = source.loc[shared], target.loc[shared]
    if src.isna().to_numpy().any() or tgt.isna().to_numpy().any():
        raise ValueError("expression for limma must not contain missing values")

    status = limma_status(rscript)
    script = resources.files("cmm.omics").joinpath(LIMMA_SCRIPT)
    with (
        tempfile.TemporaryDirectory(prefix="cmm-limma-") as tmp,
        resources.as_file(script) as script_path,
    ):
        work = Path(tmp)
        values = pd.concat([src, tgt], axis=1)
        values.columns = [f"source_{i}" for i in range(1, src.shape[1] + 1)] + [
            f"target_{i}" for i in range(1, tgt.shape[1] + 1)
        ]
        values.index = [str(gene) for gene in values.index]
        values.to_csv(work / "input.csv", index_label="gene_id", float_format="%.17g")
        completed = subprocess.run(
            [
                status["rscript"],
                "--vanilla",
                str(script_path),
                str(work / "input.csv"),
                str(src.shape[1]),
                str(work / "output.csv"),
                str(work / "versions.txt"),
                *(["paired"] if paired else []),
            ],
            env=_rscript_environment(),
            capture_output=True,
            check=False,
        )
        if completed.returncode != 0:
            detail = "\n".join(
                stream.decode("utf-8", errors="replace").strip()
                for stream in (completed.stdout, completed.stderr)
            ).strip()
            raise LimmaUnavailableError(
                f"limma failed ({completed.returncode}): {detail}"
            )
        result = pd.read_csv(work / "output.csv", dtype={"gene_id": str})
        versions = dict(
            line.split("=", 1)
            for line in (work / "versions.txt").read_text().splitlines()
            if "=" in line
        )

    result.index = list(shared)
    if list(result["gene_id"]) != [str(gene) for gene in shared]:
        raise LimmaUnavailableError(
            "limma returned genes in a different order than given"
        )
    frame = pd.DataFrame(
        {
            "log2_fold_change": result["log2_fold_change"].to_numpy(),
            "t_statistic": result["t_statistic"].to_numpy(),
            "p_value": result["p_value"].to_numpy(),
        },
        index=shared,
    )
    b_statistic = result["B"].to_numpy()
    if min_b_statistic is not None:
        frame["significant"] = b_statistic > min_b_statistic
    elif p_adjust == "fdr_bh":
        frame["p_adjusted"] = result["p_adjusted_bh"].to_numpy()
        frame["significant"] = frame["p_adjusted"] < p_value_cutoff
    else:
        frame["significant"] = frame["p_value"] < p_value_cutoff
    if min_abs_log2fc > 0.0:
        frame["significant"] &= frame["log2_fold_change"].abs() >= min_abs_log2fc
    frame["direction"] = np.where(
        ~frame["significant"], 0, np.where(frame["log2_fold_change"] > 0, 1, -1)
    ).astype(int)
    frame["B"] = b_statistic
    frame["df_total"] = result["df_total"].to_numpy()
    frame.attrs["limma"] = {
        "limma": versions.get("limma", status["limma"]),
        "R": versions.get("R", status["R"]),
        # limma reports an infinite prior df when every gene shares one variance; JSON has
        # no infinity, so that case is written as the string limma prints.
        "df_prior": _finite_or_text(float(result["df_prior"].iloc[0])),
        "s2_prior": float(result["s2_prior"].iloc[0]),
        "n_genes_tested": int(len(frame)),
        "criterion": "B" if min_b_statistic is not None else "P",
        "min_b_statistic": min_b_statistic,
        "paired": bool(paired),
        "design": "~pair + group" if paired else "~group",
        **(
            {"pairs": [[str(s), str(g)] for s, g in zip(src.columns, tgt.columns)]}
            if paired
            else {}
        ),
    }
    return frame


def gene_directions_by_fold_change(
    source: "pd.DataFrame",
    target: "pd.DataFrame",
    *,
    up_threshold: float = 1.0,
    down_threshold: float = 1.0,
) -> "pd.DataFrame":
    """Discretize log-scale expression on fold change, in the replicate-frame evidence shape.

    The fold-change counterpart of :func:`gene_directions_from_replicates`, for data that
    cannot support the published t-test — one measurement per state, or replicates a caller
    has chosen not to test. Both frames are indexed by gene with one column per replicate and
    are treated as **already log-scaled**, so the difference of column means is the log2 fold
    change; that is the same convention the t-test route uses, which is what lets a caller
    swap between the two without also changing what the numbers mean.

    ``p_value`` is present but NaN so the returned frame has the same columns either way, and
    a report can state plainly that no test was run rather than omitting the column.
    """

    import numpy as np
    import pandas as pd

    if up_threshold < 0 or down_threshold < 0:
        raise ValueError("fold-change thresholds must be non-negative")
    shared = source.index.intersection(target.index)
    if not len(shared):
        raise ValueError(
            "source and target expression share no gene ids; check that both use the same "
            "identifier system"
        )
    src, tgt = source.loc[shared], target.loc[shared]
    frame = pd.DataFrame(
        {"log2_fold_change": tgt.mean(axis=1) - src.mean(axis=1)}, index=shared
    )
    frame["t_statistic"] = np.nan
    frame["p_value"] = np.nan
    frame["significant"] = (frame["log2_fold_change"] >= up_threshold) | (
        frame["log2_fold_change"] <= -down_threshold
    )
    frame["direction"] = np.where(
        ~frame["significant"], 0, np.where(frame["log2_fold_change"] > 0, 1, -1)
    ).astype(int)
    return frame


def _eval_gpr_indicator(node: ast.AST | None, indicator: Mapping[str, int]) -> int:
    """Evaluate one **binary** 0/1 gene indicator over a GPR AST: AND -> min, OR -> max.

    On a 0/1 vector, ``min`` at AND is "all of the genes fire" and ``max`` at OR is "at
    least one of them fires" — the two set-membership tests Yizhak et al. (2013) state.
    Genes absent from ``indicator`` contribute 0.
    """

    if node is None:
        return 0
    if isinstance(node, ast.Module):
        # cobra's GPR subclasses ast.Module but stores the expression node directly in
        # `.body` rather than a statement list.
        body = getattr(node, "body", None)
        if isinstance(body, list):
            body = body[0] if body else None
        return _eval_gpr_indicator(body, indicator)
    if isinstance(node, ast.Expression):
        return _eval_gpr_indicator(node.body, indicator)
    if isinstance(node, ast.Name):
        return 1 if indicator.get(node.id, 0) else 0
    if isinstance(node, ast.BoolOp):
        values = [_eval_gpr_indicator(v, indicator) for v in node.values]
        if not values:
            return 0
        return min(values) if isinstance(node.op, ast.And) else max(values)
    return 0


def _eval_gpr_direction(node: ast.AST | None, gene_dirs: Mapping[str, int]) -> int:
    """Evaluate a reaction's expression direction over its GPR AST (Yizhak et al. 2013).

    The paper's rule, verbatim: a reaction is elevated/reduced *"(a) if it is catalysed by a
    complex of enzymes (an 'and' logical relation) and **all** of the genes encoding them
    were categorized as elevated or reduced, respectively … and (b) if it is catalysed by
    isoenzymes (an 'or' logical relation) and **at least one** of them was categorized as
    elevated or reduced, respectively. If a subset is categorized as elevated and another
    subset as reduced, the reaction is considered unchanged. In addition, in any other cases
    not specifically described here, the reaction is considered unchanged."*

    That is implemented, as in the rMTA reference code (COBRA Toolbox
    ``diffexprs2rxnFBS.m``), by evaluating min-at-AND / max-at-OR **twice over binary
    indicators** and subtracting: ``plus`` fires iff the elevated set satisfies the rule,
    ``minus`` iff the reduced set does, and ``plus - minus`` sends the mixed case to 0.

    A signed ``min``/``max`` over ``{-1, 0, +1}`` is *not* equivalent: it diverges in 4 of
    the 7 two-gene label cases with a directional bias (``AND(+1, -1)`` returns ``-1`` where
    the paper says 0; ``OR(-1, 0)`` returns 0 where the paper says ``-1``). CMM used the
    signed form before 0.4.0.
    """

    plus = _eval_gpr_indicator(node, {g: 1 for g, d in gene_dirs.items() if int(d) > 0})
    minus = _eval_gpr_indicator(
        node, {g: 1 for g, d in gene_dirs.items() if int(d) < 0}
    )
    return plus - minus


def reaction_directions(
    model: Model,
    gene_dirs: Mapping[str, int],
    *,
    reference: FluxState | None = None,
    reactions: Iterable[str] | None = None,
    flux_tol: float = 1e-9,
) -> DirectionMap:
    """Map gene directions to per-reaction desired flux-value directions.

    The GPR is resolved by Yizhak et al.'s (2013) rule — AND requires *all* associated genes
    to share a direction, OR requires *at least one*, and conflicting evidence yields
    *unchanged* — via the two-pass binary decomposition in ``_eval_gpr_direction``. Reactions
    with no GPR are 0, matching the reference code's ``rxnFBS(grRules == '') = 0``.

    When a ``reference`` (source) flux state is given, the expression direction is combined
    with the sign of the reference flux so the label is in flux-*value* space: a reaction
    operating in reverse with an up-regulated enzyme should carry *more negative* flux, i.e.
    decrease. That step is Yizhak's, and the reference code's ``rxnFBS(Vref < 0) = -rxnFBS``.
    Reactions inactive in the source (|v_ref| <= tol) are assumed to operate forward, so an
    up-regulated enzyme means "turn on" (increase) — **that convention is CMM's own**; neither
    Yizhak et al. (2013) nor Valcárcel et al. (2019) specify it.
    """

    rxn_ids = (
        list(reactions) if reactions is not None else [r.id for r in model.reactions]
    )
    directions: dict[str, int] = {}
    for rid in rxn_ids:
        rxn = model.reactions.get_by_id(rid)
        if not rxn.genes:
            directions[rid] = 0
            continue
        expr_dir = _eval_gpr_direction(rxn.gpr, gene_dirs)
        if reference is not None:
            v = reference.get(rid)
            if abs(v) > flux_tol:
                expr_dir = expr_dir * (1 if v > 0 else -1)
        directions[rid] = int(expr_dir)
    return DirectionMap(
        directions=directions,
        metadata={
            "has_reference": reference is not None,
            "gpr_rule": "yizhak2013_two_pass_binary",
        },
    )


def _reaction_change_strength(
    model: Model, reaction_ids: Iterable[str], gene_log2fc: Mapping[str, float]
) -> dict[str, float]:
    """Strongest absolute gene-level log2 fold change among a reaction's GPR genes.

    Used only to order the changed reactions before the top-N cut, never to decide a
    reaction's direction — that stays with the GPR rule in :func:`_eval_gpr_direction`.
    """

    strength: dict[str, float] = {}
    for rid in reaction_ids:
        values = [
            abs(gene_log2fc[g.id])
            for g in model.reactions.get_by_id(rid).genes
            if g.id in gene_log2fc and math.isfinite(gene_log2fc[g.id])
        ]
        strength[rid] = max(values) if values else 0.0
    return strength


def drop_outside_context(
    direction: DirectionMap, outside: Iterable[str]
) -> DirectionMap:
    """Mark every changed reaction outside the source context model as unchanged.

    A reaction removed from the context model carries no flux in the source state and cannot
    be moved by a knockout, so a change requested on it can never be met. The authors' COBRA
    rMTA tutorial drops these before scoring (``rxnFBS(rxnInactive) = 0``); none of the
    changed reactions in Valcárcel et al.'s supplementary maps has a zero reference flux.
    ``outside`` is :attr:`cmm.features.IMATReferenceState.outside_context`.
    """

    removed = {str(rid) for rid in outside}
    values: dict[str, int] = {}
    dropped: list[str] = []
    for rid, d in direction.items():
        if d != 0 and rid in removed:
            dropped.append(rid)
            values[rid] = 0
        else:
            values[rid] = d
    return DirectionMap(
        values,
        metadata={
            **dict(direction.metadata),
            "n_dropped_outside_context": len(dropped),
            "dropped_outside_context": sorted(dropped),
        },
    )


def restrict_to_top_changed(
    model: Model,
    direction: DirectionMap,
    gene_log2fc: Mapping[str, float],
    top_n: int,
    *,
    gene_p_values: Mapping[str, float] | None = None,
) -> DirectionMap:
    """Keep only the ``top_n`` most differentially expressed changed reactions.

    Yizhak et al. (2013), Methods: within the reactions that pass the significance cut,
    *"the top 100-200 most differentially expressed reactions are defined as the set of
    'changed' reactions"*. Everything dropped becomes steady (0), which moves it from the
    MIQP's binary success count into its quadratic stay-put term.

    Two reasons the paper gives for the cut: that many changed reactions already suffice to
    recover the correct perturbation, and each one adds a binary variable, so the cut is what
    keeps the MIQP tractable.

    The paper does not say which statistic orders the reactions. Without replicates the only
    evidence available is fold change, which is the default. Pass ``gene_p_values`` when a
    t-test was run: the smallest P value among a reaction's GPR genes is the closer analogue
    of the paper's gene-level test, with |log2FC| breaking ties. Whichever was used is
    recorded in the returned map's metadata.

    The cut is made on the score, not on the position: a reaction is kept when it scores at
    least as well as the reaction at position ``top_n``. A tie block that straddles the
    boundary is therefore kept whole, so the result can exceed ``top_n``; reaction id never
    decides whether a reaction is in or out. ``n_tied_added_at_cut`` in the metadata counts
    the reactions kept beyond ``top_n`` for this reason.
    """

    if top_n < 0:
        raise ValueError("top_n must be non-negative")
    changed = sorted(direction.nonsteady())
    if len(changed) <= top_n:
        return DirectionMap(
            directions=dict(direction.directions),
            metadata={
                **dict(direction.metadata),
                "top_n_changed": top_n,
                "n_changed_before_cut": len(changed),
                "n_changed_kept": len(changed),
                "n_tied_added_at_cut": 0,
            },
        )
    strength = _reaction_change_strength(model, changed, gene_log2fc)
    if gene_p_values is None:
        ranking = "largest |log2FC| among the reaction's genes"

        def score(reaction_id: str) -> tuple[float, ...]:
            return (-strength[reaction_id],)
    else:
        ranking = "smallest gene p-value, then largest |log2FC|"

        def score(reaction_id: str) -> tuple[float, ...]:
            gene_ids = [g.id for g in model.reactions.get_by_id(reaction_id).genes]
            # An untested gene (NaN P: filtered by voom, or constant under the t-test)
            # carries no evidence; left in, min() would keep a leading NaN.
            best = min(
                (
                    gene_p_values[g]
                    for g in gene_ids
                    if g in gene_p_values and math.isfinite(gene_p_values[g])
                ),
                default=1.0,
            )
            return (best, -strength[reaction_id])

    scores = {rid: score(rid) for rid in changed}
    ordered = sorted(changed, key=lambda rid: (scores[rid], rid))
    if top_n == 0:
        kept: set[str] = set()
    else:
        boundary = scores[ordered[top_n - 1]]
        kept = {rid for rid in changed if scores[rid] <= boundary}
    directions = {
        rid: (value if rid in kept else 0)
        for rid, value in direction.directions.items()
    }
    return DirectionMap(
        directions=directions,
        metadata={
            **dict(direction.metadata),
            "top_n_changed": top_n,
            "n_changed_before_cut": len(changed),
            "n_changed_kept": len(kept),
            "n_tied_added_at_cut": len(kept) - min(top_n, len(changed)),
            "changed_ranking": ranking,
        },
    )


def differential_expression(
    model: Model,
    source: Mapping[str, float],
    target: Mapping[str, float],
    *,
    reference: FluxState | None = None,
    up_threshold: float = 1.0,
    down_threshold: float = 1.0,
    pseudocount: float = 1.0,
    reactions: Iterable[str] | None = None,
    top_n_changed: int | None = None,
) -> DirectionMap:
    """Convenience: two-state gene expression -> reaction `DirectionMap` in one call.

    ``top_n_changed`` applies Yizhak et al.'s cut to the changed set; see
    :func:`restrict_to_top_changed`. Left at ``None`` every reaction that passes the
    fold-change thresholds stays changed, which is CMM's historical behaviour.
    """

    g_dirs = gene_directions(
        source,
        target,
        up_threshold=up_threshold,
        down_threshold=down_threshold,
        pseudocount=pseudocount,
    )
    direction = reaction_directions(
        model, g_dirs, reference=reference, reactions=reactions
    )
    if top_n_changed is None:
        return direction
    lfc = gene_log2_fold_change(source, target, pseudocount=pseudocount)
    return restrict_to_top_changed(model, direction, lfc, top_n_changed)
