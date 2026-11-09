"""Knockout perturbation enumeration and application.

Shared by batch MOMA/ROOM, gene-essentiality, and revert-metabolism: each of those needs
to enumerate gene/reaction knockouts, apply one to a model transiently, and run a solve.
A gene knockout is represented purely by the set of reactions it blocks, so application is
always "force these reactions to zero" regardless of GPR complexity.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from typing import Literal

from cobra import Model

try:  # cobra >= 0.29 renamed the helper and made it context-revertible
    from cobra.manipulation.delete import knock_out_model_genes as _knock_out_genes

    def _blocked_reaction_ids_for(
        model: Model, gene_ids: Sequence[str]
    ) -> tuple[str, ...]:
        with model:  # bounds are reverted on exit; we only read the result
            blocked = _knock_out_genes(model, list(gene_ids))
            return tuple(sorted(r.id for r in blocked))
except ImportError:  # pragma: no cover - older cobra layout
    from cobra.manipulation.delete import find_gene_knockout_reactions as _find_ko

    def _blocked_reaction_ids_for(
        model: Model, gene_ids: Sequence[str]
    ) -> tuple[str, ...]:
        genes = [model.genes.get_by_id(g) for g in gene_ids]
        blocked = _find_ko(model, genes)
        return tuple(sorted(r.id for r in blocked))


def _blocked_reaction_ids(model: Model, gene_id: str) -> tuple[str, ...]:
    return _blocked_reaction_ids_for(model, [gene_id])


def blocked_reactions_for_genes(
    model: Model, gene_ids: Iterable[str]
) -> tuple[str, ...]:
    """Reactions disabled when *all* the given genes are knocked out together (GPR-aware).

    Resolving the genes jointly (not one at a time) is what makes a multi-gene knockout
    correct: a reaction whose GPR needs two of the knocked-out genes via an ``and`` is only
    blocked when both are gone, which per-gene resolution would miss.
    """

    gene_list = [str(g) for g in gene_ids]
    if not gene_list:
        return ()
    return _blocked_reaction_ids_for(model, gene_list)


PerturbationKind = Literal["gene", "reaction"]


def target_display_name(model: Model, target_id: str, kind: PerturbationKind) -> str:
    """The model's own label for a target id, or ``""`` when it names nothing useful.

    Report tables and figure labels read an id such as ``b1602`` otherwise, which no reader
    can interpret. The name is taken from the SBML the run already stores — never from an
    imported expression table, which is untrusted data — and a grouped gene target whose id is
    a join of several ids resolves each part it can.
    """

    lookup = model.genes if kind == "gene" else model.reactions
    parts = []
    for piece in target_id.split(";"):
        piece = piece.strip()
        try:
            entity = lookup.get_by_id(piece)
        except KeyError:
            continue
        name = (getattr(entity, "name", "") or "").strip()
        if name and name != piece:
            parts.append(name)
    return ";".join(parts)


@dataclass(frozen=True)
class Perturbation:
    """A single knockout, expressed as the reactions it forces to zero."""

    target_id: str
    kind: PerturbationKind
    reaction_ids: tuple[str, ...]

    @property
    def is_inert(self) -> bool:
        return len(self.reaction_ids) == 0


class PerturbationList(list[Perturbation]):
    """A knockout enumeration that remembers what it left out.

    Behaves exactly like ``list[Perturbation]``. Genes whose deletion blocks no reaction
    under the GPR are dropped by default, because scoring them is a guaranteed no-op — but
    dropping them silently understates the screen: 66 of 137 genes on ``e_coli_core`` never
    reach the table. ``inert_dropped`` names them so a caller can put the count in its own
    provenance instead, via :meth:`provenance`.
    """

    def __init__(
        self,
        perturbations: Iterable[Perturbation] = (),
        *,
        inert_dropped: Iterable[str] = (),
    ) -> None:
        super().__init__(perturbations)
        self.inert_dropped: tuple[str, ...] = tuple(inert_dropped)

    @property
    def n_inert_dropped(self) -> int:
        return len(self.inert_dropped)

    def provenance(self) -> dict[str, object]:
        """The counts a report needs to state what the enumeration covered."""

        return {
            "n_perturbations": len(self),
            "n_inert_dropped": self.n_inert_dropped,
            "n_candidates_considered": len(self) + self.n_inert_dropped,
        }


def perturbation_provenance(perturbations: Sequence[Perturbation]) -> dict[str, object]:
    """Enumeration counts for any perturbation sequence, dropped-gene count when known."""

    if isinstance(perturbations, PerturbationList):
        return perturbations.provenance()
    return {
        "n_perturbations": len(perturbations),
        "n_inert_dropped": None,
        "n_candidates_considered": None,
    }


def gene_perturbations(
    model: Model,
    genes: Iterable[str] | None = None,
    *,
    include_inert: bool = False,
) -> PerturbationList:
    """Enumerate gene knockouts, resolving each gene to the reactions it disables via GPR.

    Genes that block no reaction are omitted unless ``include_inert=True``; the result
    records how many were dropped (see :class:`PerturbationList`) so the omission can be
    reported rather than being invisible.
    """

    gene_objs = (
        [model.genes.get_by_id(g) for g in genes]
        if genes is not None
        else list(model.genes)
    )
    perts: list[Perturbation] = []
    dropped: list[str] = []
    for gene in gene_objs:
        reaction_ids = _blocked_reaction_ids(model, gene.id)
        pert = Perturbation(target_id=gene.id, kind="gene", reaction_ids=reaction_ids)
        if pert.is_inert and not include_inert:
            dropped.append(gene.id)
            continue
        perts.append(pert)
    return PerturbationList(perts, inert_dropped=dropped)


def knockout_unit_id(gene_id: str, separator: str | None) -> str:
    """The knockout unit a gene id belongs to: the id itself, or its part before ``separator``.

    This is the single grouping rule for transcript-like ids (``'6487.1'`` -> ``'6487'``). Every
    screen and workflow that groups transcripts calls it, so they always agree on the units.
    """

    return gene_id.split(separator, 1)[0] if separator else gene_id


def grouped_gene_perturbations(
    model: Model,
    separator: str,
    genes: Iterable[str] | None = None,
    *,
    include_inert: bool = False,
) -> PerturbationList:
    """Group transcript-like gene IDs before knockout (COBRA rMTA ``SeparateTranscript``).

    For example, separator ``'.'`` groups ``g2.1`` and ``g2.2`` into a joint knockout named
    ``g2``. This is required to reproduce published MTA/rMTA gene-level screens. As with
    :func:`gene_perturbations`, inert groups are dropped but counted.
    """

    if not separator:
        raise ValueError("separator must not be empty")
    grouped: dict[str, list[str]] = {}
    for gene in model.genes:
        base = knockout_unit_id(gene.id, separator)
        grouped.setdefault(base, []).append(gene.id)
    selected = set(str(gene) for gene in genes) if genes is not None else None
    if selected is not None:
        unknown = selected - set(grouped)
        if unknown:
            raise KeyError(f"unknown grouped genes: {sorted(unknown)}")

    perturbations: list[Perturbation] = []
    dropped: list[str] = []
    for base in sorted(grouped):
        if selected is not None and base not in selected:
            continue
        reaction_ids = blocked_reactions_for_genes(model, grouped[base])
        perturbation = Perturbation(base, "gene", reaction_ids)
        if perturbation.is_inert and not include_inert:
            dropped.append(base)
            continue
        perturbations.append(perturbation)
    return PerturbationList(perturbations, inert_dropped=dropped)


def knockout_perturbations(
    model: Model,
    perturbation: PerturbationKind,
    targets: Iterable[str] | None = None,
    *,
    transcript_separator: str | None = None,
) -> PerturbationList:
    """The knockout unit a screen enumerates: reactions, genes, or genes grouped by transcript.

    Reconstructions such as Recon1 and Recon3D model each transcript as its own gene
    (``<entrez>.<n>``) and join isoforms with OR, so knocking out one transcript usually blocks
    nothing. ``transcript_separator`` groups them into one joint knockout per gene, which is how
    the published gene-level MTA/rMTA screens count genes. Target ids are then the group ids.
    """

    if perturbation == "reaction":
        if transcript_separator:
            raise ValueError("transcript_separator applies to gene knockouts only")
        return reaction_perturbations(model, targets)
    if transcript_separator:
        return grouped_gene_perturbations(model, transcript_separator, targets)
    return gene_perturbations(model, targets)


def knockout_ids(
    model: Model,
    perturbation: PerturbationKind,
    *,
    transcript_separator: str | None = None,
) -> set[str]:
    """Every id :func:`knockout_perturbations` accepts as a target under these settings."""

    if perturbation == "reaction":
        return {reaction.id for reaction in model.reactions}
    return {knockout_unit_id(gene.id, transcript_separator) for gene in model.genes}


def reaction_perturbations(
    model: Model,
    reactions: Iterable[str] | None = None,
) -> PerturbationList:
    """Enumerate single-reaction knockouts. Nothing is inert, so nothing is dropped."""

    reaction_ids = (
        list(reactions) if reactions is not None else [r.id for r in model.reactions]
    )
    return PerturbationList(
        Perturbation(target_id=rid, kind="reaction", reaction_ids=(rid,))
        for rid in reaction_ids
    )


@contextmanager
def apply_perturbation(model: Model, pert: Perturbation):
    """Force the perturbation's reactions to zero within a reverting model context."""

    with model:
        for rid in pert.reaction_ids:
            model.reactions.get_by_id(rid).bounds = (0.0, 0.0)
        yield model


def run_perturbations(
    model: Model,
    perturbations: Sequence[Perturbation],
    fn: Callable[[Model, Perturbation], object],
) -> list[tuple[Perturbation, object]]:
    """Apply each perturbation transiently and collect ``fn(model, perturbation)`` results.

    The model is restored to its original bounds after every iteration, so the caller's
    model is unchanged on return.
    """

    results: list[tuple[Perturbation, object]] = []
    for pert in perturbations:
        with apply_perturbation(model, pert):
            results.append((pert, fn(model, pert)))
    return results
