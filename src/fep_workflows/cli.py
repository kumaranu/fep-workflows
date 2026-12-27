"""Command-line entry point for OpenFE RBFE workflows."""

from __future__ import annotations

import argparse
import subprocess
import sys

from .workflow import gather_results, plan_rbfe, run_leg


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Plan, run, and gather research RBFE calculations with OpenFE."
    )
    commands = parser.add_subparsers(dest="command", required=True)
    plan = commands.add_parser("plan", help="Plan an RBFE network")
    plan.add_argument("--ligands", required=True, help="Prepared multi-molecule SDF")
    plan.add_argument("--protein", required=True, help="Prepared protein PDB")
    plan.add_argument("--output", required=True, help="New network directory")
    plan.add_argument("--repeats", type=int, default=3, help="Protocol repeats per transformation")
    plan.add_argument("--settings", help="OpenFE planner YAML settings")
    run = commands.add_parser("run", help="Run one complex or solvent transformation")
    run.add_argument("--transformation", required=True, help="OpenFE transformation JSON")
    run.add_argument("--output", required=True, help="New run directory")
    gather = commands.add_parser("gather", help="Gather relative free-energy estimates")
    gather.add_argument("result_dirs", nargs="+", help="OpenFE result directories")
    gather.add_argument("--output", required=True, help="New output TSV file")
    args = parser.parse_args(argv)
    try:
        if args.command == "plan":
            result = plan_rbfe(
                args.ligands, args.protein, args.output, repeats=args.repeats,
                settings=args.settings,
            )
        elif args.command == "run":
            result = run_leg(args.transformation, args.output)
        else:
            result = gather_results(args.result_dirs, args.output)
    except (ValueError, OSError, RuntimeError, subprocess.CalledProcessError) as exc:
        print(f"fep-workflows: {exc}", file=sys.stderr)
        return 1
    print(f"OpenFE command finished: {result}")
    print("Inspect OpenFE results and diagnostics before interpreting estimates.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
