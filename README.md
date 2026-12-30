# CMM — Constraint-based Metabolic Modeling

[![Python 3.10–3.12](https://img.shields.io/badge/Python-3.10--3.12-blue)](pyproject.toml)
[![MIT license](https://img.shields.io/badge/License-MIT-green)](LICENSE)

CMM is an open-source platform for exploring metabolic models with
[COBRApy](https://opencobra.github.io/cobrapy/). Use the desktop app to inspect a model,
compare flux distributions, and view results on a pathway map. Use the command line
for predefined workflows and reports, or call individual analyses from Python.

[Features](#features) · [Installation](#installation) · [Getting started](#getting-started) ·
[Documentation](#documentation) · [Citation](#citation)

![Overview of the CMM platform](docs/images/overview.png)

## Features

| Task | What CMM provides |
| --- | --- |
| Inspect a model | Open SBML or COBRApy JSON files and review model information. |
| Explore fluxes | Run flux balance analysis (FBA), parsimonious FBA (pFBA), and flux variability analysis (FVA). Sample flux distributions and inspect summary statistics. |
| Compare model states | Explore perturbation responses, production and strain design, and transitions between metabolic states. |
| Integrate expression data | Import gene expression tables, integrate measurements with E-Flux2, LAD, or iMAT, and compare conditions. |
| Visualize results | View fluxes on Escher maps, export tables as CSV, and save figures from the desktop app. |
| Share workflow results | Render HTML reports and check the run manifest and supporting files. |

CMM is beta research software. Model predictions are computational hypotheses and require
experimental validation.

## Installation

Download or clone this repository and open a terminal in the directory containing
`pyproject.toml`. Choose the commands for your operating system. The installer sets up
`uv` if needed and installs CMM with the desktop app in `.venv`. New environments default
to Python 3.12. CMM supports Python 3.10–3.12.

**macOS or Linux (Bash)**

```bash
./install.sh
source .venv/bin/activate
```

**Windows (PowerShell)**

```powershell
.\install.ps1
.\.venv\Scripts\Activate.ps1
```

Check the installation with `cmm --version`. In a new terminal, repeat only the activation
command for your system. See the [installation guide](docs/TUTORIAL.md#2-install--launch)
for interpreter selection and solver requirements.

Some analyses need a solver with additional capabilities and a suitable license.
Check **Config → Solver status…** in the desktop app. Rendering report figures also
requires `Rscript` and the R packages listed in [renv.lock](renv.lock).

## Getting started

### Desktop GUI

Launch the desktop app with the bundled COBRApy textbook model.

```bash
python -m cmm.app
```

To switch models, choose **File → Open Model…** and select an SBML or COBRApy JSON file.
You can also pass an SBML file at startup with `python -m cmm.app path/to/model.xml`.

The **Simulation** tab contains the flux analysis controls. Use **Flux Map** to explore
the results visually. The **File** menu includes **Export Table to CSV…** and **Save Figure…**.

[Explore the desktop interface](docs/TUTORIAL.md#3-the-window-at-a-glance)

### Command-line interface

The `cmm` command provides two predefined workflows configured with JSON files, plus
commands for rendering and validating reports. List the available commands and options
from the activated environment.

```bash
cmm --help
cmm report --help
```

### AI-assisted workflows

The source checkout includes two agent skills in [`.agents/skills/`](.agents/skills/).
Discovery depends on the coding assistant and its working directory. Installing the
Python wheel alone does not install these repository skills.

See [AI-assisted use and disclosure](docs/AI-USAGE.md) for guidance on documenting
an assistant’s role in a study.

### Python API

For scripts and notebooks, use `cmm.core` for model conditions and simulation,
`cmm.features` for additional analyses, and `cmm.omics` for expression data.
Select the project’s `.venv` as your Python environment.

[Python API tutorial](docs/TUTORIAL.md#10-python-api)

## Documentation

Browse the [documentation index](docs/README.md) for user guides, reference material, and contributor resources.

| Guide | What you’ll find |
| --- | --- |
| [User tutorial](docs/TUTORIAL.md) | Installation, desktop controls, Python examples, and troubleshooting |
| [Methods and validation](docs/VALIDATION.md) | Method references, numerical checks, provenance, and known limitations |
| [Architecture](docs/dev/architecture.md) | Software components and solver interfaces |
| [Changelog](CHANGELOG.md) | Changes by release |

Use the repository’s **Issues** tab to report a bug or request a feature.

## Citation

If you use CMM in a publication, cite the software version and the original papers for
the [methods](docs/VALIDATION.md) you used. Include the commit hash for a source checkout.

> CMM Contributors. *CMM — Constraint-based Metabolic Modeling*. Version 0.5.0.

[Machine-readable citation metadata](CITATION.cff)

## License

CMM is available under the [MIT License](LICENSE). See [third-party notices](THIRD_PARTY_NOTICES.md)
for credits and terms covering bundled resources.
