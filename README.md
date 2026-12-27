# FEP Workflows

A standalone Python API and CLI for planning, running, and gathering **relative
protein-ligand binding free energy (RBFE)** calculations with OpenFE's
OpenMM-based protocol. It follows the plan/run/gather model of the
[OpenFE RBFE tutorial](https://docs.openfree.energy/en/stable/tutorials/rbfe_cli_tutorial.html).
It is independent of MolecularDockingKit and its app; ASE is not the backend.

**Research use only. This wrapper has not been scientifically validated.** It
does not establish potency, efficacy, safety, or clinical suitability. Results
must be checked against experiments and reviewed by qualified practitioners.
Docking poses are hypotheses, not validated FEP-ready structures.

## Installation

OpenFE is a separate conda-based dependency and supplies the `openfe` executable
and OpenMM. Install and activate it following the
[official OpenFE installation instructions](https://docs.openfree.energy/en/stable/installation.html),
then, in that environment, install this package:

```bash
python -m pip install -e '.[test]'
openfe --version
fep-workflows --help
python -m pytest
```

The wrapper requires Python 3.10 or later; OpenFE's own supported Python,
operating systems, hardware and versions are determined by its distribution.
Planning and gathering have been smoke-tested with OpenFE 1.6.1 and its public
TYK2 tutorial data; no full simulation was run. The automated tests use a
fake CLI and do not validate OpenFE or simulation results.

## Inputs and scientific scope

Provide a prepared protein PDB and a multi-record SDF containing at least two
named, related ligands in compatible bound 3D poses, aligned to the protein.
Check atom identity, stereochemistry, protonation, tautomers, charges, missing
protein atoms, cofactors, waters and force-field applicability yourself.
This tool does not prepare structures, select poses, validate chemistry, or
repair inputs. OpenFE may reject unsupported systems. Review its mapping and
network before running. Charge-changing transformations, major conformational
changes, complex cofactors and other difficult cases need special attention.

## Workflow

```bash
fep-workflows plan --ligands ligands.sdf --protein protein.pdb --output network

# Inspect network/ligand_network.graphml and network/transformations first.
# Run every complex and solvent transformation to a distinct new directory.
mkdir runs
fep-workflows run --transformation network/transformations/LEG.json --output runs/leg

# Once all required legs have finished:
fep-workflows gather runs --output ddg.tsv
```

Replace `LEG.json` and `runs/leg` with each transformation and its unique
output directory. Running one leg is
not enough: each ligand pair requires both complex and solvent legs. OpenFE
may include failed protocol units in result JSON even when a command exits
successfully. A run is rejected if its JSON has no estimate, but this is not
a complete check for failures. Inspect all individual results, failures,
sampling and convergence diagnostics, and confirm the network is complete before using
the gathered table. `gather` does not independently check completeness or
scientific validity. ΔΔG signs and units follow OpenFE's output.

The planner defaults to three protocol repeats per transformation. `--repeats`
changes that number; a single repeat cannot provide a reliable repeat-based
uncertainty estimate. Independent sampling, uncertainties and convergence
need review. The calculation can be expensive; schedule individual `run`
commands on suitable compute resources rather than running a network on a web
server. Use `--settings` to pass an OpenFE planner YAML; other simulation
settings and complex systems may require the OpenFE Python API directly.

Output paths must not exist and their parent directories must already exist.
Failures can leave partial outputs; do not treat them as completed runs.
Successful plan/run commands write `fep-workflows.json` with the OpenFE
version, command, and input hashes. This manifest only records that the CLI
completed and emitted expected files; it is **not** evidence that simulation
units succeeded or converged. The gathered TSV is OpenFE's output, not a
validated potency ranking. Protect potentially sensitive structure files and
logs as appropriate.

## Python API

```python
from fep_workflows import gather_results, plan_rbfe, run_leg

network = plan_rbfe("ligands.sdf", "protein.pdb", "network")
result = run_leg(network / "transformations" / "LEG.json", "runs/leg")
# Run every required transformation before gathering:
table = gather_results(["runs"], "ddg.tsv")
```

Errors propagate to callers. This package does not submit jobs, guarantee
reproducibility across versions or platforms, or integrate with the docking app.
