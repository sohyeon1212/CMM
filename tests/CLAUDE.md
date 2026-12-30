# `tests` — how to verify a change

## Purpose

Tests are grouped by service. The workflow suites check run directories and
report schemas. The agent contract suite checks repository instructions, skill
metadata, and relative links. It does not run a coding assistant.

## Quick commands

See [repository conventions](../AGENTS.md#6-repository-conventions) for the
quality checks. The lint and formatting commands below also cover the examples.

```bash
QT_QPA_PLATFORM=offscreen uv run --frozen --all-extras pytest -q --cov=cmm --cov-branch --cov-fail-under=80
uv run --frozen --all-extras ruff check src tests examples
uv run --frozen --all-extras ruff format --check src tests examples
uv run --frozen --all-extras mypy src/cmm/core src/cmm/features src/cmm/omics src/cmm/workflows src/cmm/reporting
```

For a narrower check, run a single module or exclude QP, MIQP, and genome-scale tests.

```bash
QT_QPA_PLATFORM=offscreen uv run --frozen --all-extras pytest tests/test_sampling.py -q
uv run --frozen --all-extras pytest -q -m "not requires_qp and not requires_miqp and not genome_scale"
```

## Key files

- [`conftest.py`](conftest.py) — shared model fixtures: `toy_model`, `branched_model`,
  `parallel_pathway_model`, `published_mta_model`, `ecoli_core`. Build a new fixture here rather
  than constructing a model inside a test.
- [`test_agent_contract.py`](test_agent_contract.py) checks the repository skill contracts.
- [`test_app_smoke.py`](test_app_smoke.py) and [`test_scenarios.py`](test_scenarios.py)
  use Qt. Set `QT_QPA_PLATFORM=offscreen` on machines without a display.

## Test selection and coverage

Use the markers declared in [pyproject.toml](../pyproject.toml). The solver markers
are `requires_qp` and `requires_miqp`. Use `requires_limma` for the R dependency
and `genome_scale` for genome-scale tests. Keep the original parameters when a
long test needs more time.

The [CI workflow](../.github/workflows/ci.yml) checks combined statement and branch
coverage against an 80% minimum. The [validation guide](../docs/VALIDATION.md)
explains which jobs contribute coverage data.

## Cross-module dependencies

Prefer tests of the [public API](../docs/agent-reference.md). Workflow tests also
check the schemas in `cmm.reporting`. Review those tests when a schema changes.

## See also

- [`src/CLAUDE.md`](../src/CLAUDE.md) — what each package owns
- [`docs/VALIDATION.md`](../docs/VALIDATION.md) — per-method contracts these tests enforce
