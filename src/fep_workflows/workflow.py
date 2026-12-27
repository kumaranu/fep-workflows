"""Thin, explicit orchestration of OpenFE's RBFE CLI."""

from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
from pathlib import Path
from typing import Sequence


def _input_file(path: str | Path) -> Path:
    result = Path(path).resolve(strict=True)
    if not result.is_file():
        raise ValueError(f"Not a file: {result}")
    return result


def _new_path(path: str | Path) -> Path:
    result = Path(path).absolute()
    if result.exists() or result.is_symlink():
        raise FileExistsError(f"Output already exists: {result}")
    if not result.parent.is_dir():
        raise FileNotFoundError(f"Output parent directory does not exist: {result.parent}")
    return result


def _backend() -> tuple[str, str]:
    executable = shutil.which("openfe")
    if executable is None:
        raise FileNotFoundError("OpenFE executable not found on PATH; activate an OpenFE environment")
    probe = subprocess.run([executable, "--version"], text=True, capture_output=True)
    if probe.returncode:
        raise RuntimeError(
            f"OpenFE --version failed ({probe.returncode}): {probe.stderr.strip()}"
        )
    version = probe.stdout.strip()
    if not version:
        raise RuntimeError("OpenFE did not report a version")
    return executable, version


def _hash_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _manifest(directory: Path, data: dict[str, object]) -> None:
    (directory / "fep-workflows.json").write_text(
        json.dumps(data, indent=2) + "\n", encoding="utf-8"
    )


def plan_rbfe(
    ligands: str | Path,
    protein: str | Path,
    output_dir: str | Path,
    *,
    repeats: int = 3,
    settings: str | Path | None = None,
) -> Path:
    """Plan a protein-ligand RBFE network in a new directory using OpenFE.

    Inputs must already be scientifically prepared. Errors propagate and can
    leave a partial output directory; the manifest is written only on success.
    """
    if isinstance(repeats, bool) or not isinstance(repeats, int) or repeats < 1:
        raise ValueError("repeats must be a positive integer")
    ligands_path = _input_file(ligands)
    protein_path = _input_file(protein)
    settings_path = _input_file(settings) if settings is not None else None
    output = _new_path(output_dir)
    executable, version = _backend()
    inputs = {"ligands": ligands_path, "protein": protein_path}
    if settings_path is not None:
        inputs["settings"] = settings_path
    checksums = {name: _hash_file(path) for name, path in inputs.items()}
    command = [
        executable, "plan-rbfe-network", "-M", str(ligands_path),
        "-p", str(protein_path), "-o", str(output),
        "--n-protocol-repeats", str(repeats),
    ]
    if settings_path is not None:
        command.extend(["-s", str(settings_path)])
    subprocess.run(command, check=True)
    transformations = output / "transformations"
    if not transformations.is_dir() or not any(transformations.glob("*.json")):
        raise RuntimeError("OpenFE did not produce transformation JSON files")
    _manifest(output, {
        "operation": "plan-rbfe-network",
        "openfe_version": version,
        "command": command,
        "input_sha256": checksums,
        "protocol_repeats": repeats,
    })
    return output


def run_leg(transformation: str | Path, output_dir: str | Path) -> Path:
    """Run one OpenFE transformation in a new directory.

    Inspect OpenFE's result and diagnostics even when the process exits zero.
    """
    transformation_path = _input_file(transformation)
    output = _new_path(output_dir)
    executable, version = _backend()
    checksum = _hash_file(transformation_path)
    output.mkdir()
    result = output / "result.json"
    command = [
        executable, "quickrun", str(transformation_path),
        "-o", str(result), "-d", str(output / "work"),
    ]
    subprocess.run(command, check=True)
    if not result.is_file() or result.stat().st_size == 0:
        raise RuntimeError("OpenFE did not produce a nonempty result JSON")
    try:
        result_data = json.loads(result.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise RuntimeError("OpenFE produced invalid result JSON") from exc
    if not isinstance(result_data, dict) or result_data.get("estimate") is None:
        raise RuntimeError("OpenFE result has no estimate; inspect its errors and diagnostics")
    _manifest(output, {
        "operation": "quickrun",
        "openfe_version": version,
        "command": command,
        "transformation_sha256": checksum,
    })
    return result


def gather_results(result_dirs: Sequence[str | Path], output_file: str | Path) -> Path:
    """Ask OpenFE to gather result directories as a relative ΔΔG table."""
    if not result_dirs:
        raise ValueError("At least one result directory is required")
    directories = [Path(path).resolve(strict=True) for path in result_dirs]
    for directory in directories:
        if not directory.is_dir():
            raise ValueError(f"Not a result directory: {directory}")
    output = _new_path(output_file)
    executable, _ = _backend()
    with output.open("x", encoding="utf-8"):
        pass
    command = [
        executable, "gather", *(str(path) for path in directories),
        "--report", "ddg", "-o", str(output),
    ]
    subprocess.run(command, check=True)
    if output.stat().st_size == 0:
        raise RuntimeError("OpenFE produced an empty results table")
    return output
