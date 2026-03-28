# ConicGH

ConicGH is a research workspace for Gauss-Helmert based reconstruction of
concentric circular targets. The repository currently collects theory notes in
`reference/` and provides a minimal Python project baseline for reproducible
experiments, implementations, and verification.

## Repository Layout

- `reference/`: source notes and theory summaries
- `src/conicgh/`: reusable Python package code
- `scripts/`: reproducible experiment entrypoints
- `configs/`: experiment and pipeline configuration files
- `tests/`: unit and smoke checks
- `docs/`: project documentation beyond the main README
- `notebooks/`: exploratory analysis only
- `outputs/`: generated artifacts and experiment results

## Quick Start

Use a project-local Python environment and keep dependencies isolated.

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -e .[dev]
python3 -m conicgh
python3 -m unittest discover -s tests
```

If you prefer `uv`, the same workflow can be managed with a local `.venv`.

## Current Scope

The repository starts with a minimal package scaffold plus the theory material
already placed in `reference/`. Future implementation work should promote
stable geometry, fitting, and reconstruction logic into `src/` and keep
generated artifacts out of version control.
