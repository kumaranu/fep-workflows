import json
import os
import subprocess
import sys

import pytest

from fep_workflows import gather_results, plan_rbfe, run_leg
from fep_workflows.cli import main


@pytest.fixture
def backend(tmp_path, monkeypatch):
    executable = tmp_path / "openfe"
    executable.write_text(
        f"#!{sys.executable}\n"
        + """
import json
import os
import sys
from pathlib import Path

args = sys.argv[1:]
if args == ["--version"]:
    print("openfe, version test")
    sys.exit(0)
with open(os.environ["OPENFE_TEST_CALLS"], "a") as log:
    log.write(json.dumps(args) + "\\n")
if os.environ.get("OPENFE_TEST_FAIL") == args[0]:
    print("backend failed", file=sys.stderr)
    sys.exit(7)
output = Path(args[args.index("-o") + 1])
if args[0] == "plan-rbfe-network":
    (output / "transformations").mkdir(parents=True)
    (output / "transformations" / "complex.json").write_text("{}")
    (output / "transformations" / "solvent.json").write_text("{}")
elif args[0] == "quickrun":
    output.write_text(os.environ.get("OPENFE_TEST_RESULT", '{"estimate": 1.0}'))
elif args[0] == "gather":
    output.write_text("ligand_i\\tligand_j\\tDDG\\nA\\tB\\t1.0\\n")
else:
    sys.exit(9)
""",
        encoding="utf-8",
    )
    executable.chmod(0o755)
    calls = tmp_path / "calls.jsonl"
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ.get("PATH", ""))
    monkeypatch.setenv("OPENFE_TEST_CALLS", str(calls))
    return calls


@pytest.fixture
def inputs(tmp_path):
    ligands = tmp_path / "ligands with spaces.sdf"
    protein = tmp_path / "protein.pdb"
    ligands.write_text("prepared SDF", encoding="utf-8")
    protein.write_text("prepared protein", encoding="utf-8")
    return ligands, protein


def test_plan_run_and_gather_commands(backend, inputs, tmp_path):
    ligands, protein = inputs
    settings = tmp_path / "settings.yaml"
    settings.write_text("mapper: {}", encoding="utf-8")
    network = plan_rbfe(ligands, protein, tmp_path / "network", settings=settings)
    manifest = json.loads((network / "fep-workflows.json").read_text())
    assert manifest["protocol_repeats"] == 3
    assert manifest["openfe_version"] == "openfe, version test"
    assert set(manifest["input_sha256"]) == {"ligands", "protein", "settings"}
    runs = tmp_path / "runs"
    runs.mkdir()
    for leg in ("complex", "solvent"):
        result = run_leg(network / "transformations" / f"{leg}.json", runs / leg)
        assert result.is_file()
        assert (runs / leg / "fep-workflows.json").is_file()
    table = gather_results([runs], tmp_path / "ddg.tsv")
    assert table.read_text().startswith("ligand_i\tligand_j")
    calls = [json.loads(line) for line in backend.read_text().splitlines()]
    assert calls[0] == [
        "plan-rbfe-network", "-M", str(ligands), "-p", str(protein),
        "-o", str(network), "--n-protocol-repeats", "3", "-s", str(settings),
    ]
    assert calls[1] == [
        "quickrun", str(network / "transformations" / "complex.json"),
        "-o", str(runs / "complex" / "result.json"), "-d", str(runs / "complex" / "work"),
    ]
    assert calls[-1] == ["gather", str(runs), "--report", "ddg", "-o", str(table)]


def test_existing_output_is_not_overwritten(backend, inputs, tmp_path):
    ligands, protein = inputs
    output = tmp_path / "network"
    output.mkdir()
    sentinel = output / "sentinel"
    sentinel.write_text("keep", encoding="utf-8")
    with pytest.raises(FileExistsError):
        plan_rbfe(ligands, protein, output)
    assert sentinel.read_text() == "keep"
    assert not backend.exists()


def test_backend_failure_is_reported_without_success_manifest(
    backend, inputs, tmp_path, monkeypatch, capsys
):
    ligands, protein = inputs
    network = plan_rbfe(ligands, protein, tmp_path / "network")
    monkeypatch.setenv("OPENFE_TEST_FAIL", "quickrun")
    output = tmp_path / "run"
    exit_code = main([
        "run", "--transformation", str(network / "transformations" / "complex.json"),
        "--output", str(output),
    ])
    assert exit_code == 1
    assert "returned non-zero exit status 7" in capsys.readouterr().err
    assert not (output / "fep-workflows.json").exists()


def test_missing_backend_and_bad_repeats_are_explicit(inputs, tmp_path, monkeypatch):
    ligands, protein = inputs
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(FileNotFoundError, match="OpenFE executable"):
        plan_rbfe(ligands, protein, tmp_path / "network")
    with pytest.raises(ValueError, match="positive integer"):
        plan_rbfe(ligands, protein, tmp_path / "network", repeats=0)


@pytest.mark.parametrize("contents", ["not json", '{"estimate": null}', "{}"])
def test_invalid_backend_result_is_not_marked_successful(
    backend, inputs, tmp_path, monkeypatch, contents
):
    ligands, protein = inputs
    network = plan_rbfe(ligands, protein, tmp_path / "network")
    monkeypatch.setenv("OPENFE_TEST_RESULT", contents)
    output = tmp_path / "run"
    with pytest.raises(RuntimeError, match="invalid result JSON|no estimate"):
        run_leg(network / "transformations" / "complex.json", output)
    assert not (output / "fep-workflows.json").exists()


def test_gather_refuses_existing_file_and_invalid_input(backend, tmp_path):
    output = tmp_path / "ddg.tsv"
    output.write_text("keep", encoding="utf-8")
    with pytest.raises(FileExistsError):
        gather_results([tmp_path], output)
    assert output.read_text() == "keep"
    with pytest.raises(ValueError, match="At least one"):
        gather_results([], tmp_path / "new.tsv")
    assert not backend.exists()


def test_cli_exposes_help():
    command = [sys.executable, "-m", "fep_workflows.cli", "--help"]
    result = subprocess.run(command, capture_output=True, text=True, check=True)
    assert "{plan,run,gather}" in result.stdout
