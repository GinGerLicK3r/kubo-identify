"""Run a bundled demonstration or a trusted local Python problem definition."""
from __future__ import annotations
import argparse
from hashlib import sha256
import importlib.util
from pathlib import Path
import shutil
import sys
from .core import InputError
from .pipeline import Problem, recover


def main(argv=None):
    parser = argparse.ArgumentParser(prog="kubo-identify")
    sub = parser.add_subparsers(dest="command", required=True)
    demo = sub.add_parser("demo", help="Run the independent resolvent/geometry demonstration")
    demo.add_argument("--mode", choices=("pointwise", "integrated"), default="pointwise")
    demo.add_argument("--output", type=Path, required=True)
    run = sub.add_parser("run", help="Execute a trusted Python file exporting build_problem()")
    run.add_argument("problem", type=Path)
    run.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        if any((args.output/name).exists() for name in ("report.json", "REPORT.md", "data.npz",
                                                        "MANIFEST.sha256", "problem_source.py")):
            raise FileExistsError("Output already contains result files; choose a fresh directory")
        if args.command == "demo":
            from .demo import build_problem
            problem = build_problem(mode=args.mode)
        else:
            path = args.problem.resolve()
            spec = importlib.util.spec_from_file_location("kubo_user_problem", path)
            if spec is None or spec.loader is None:
                raise InputError("Problem must be an importable Python file")
            module = importlib.util.module_from_spec(spec)
            sys.modules[spec.name] = module
            # Enable ordinary imports of helpers next to the user's problem file.
            sys.path.insert(0, str(path.parent))
            try:
                spec.loader.exec_module(module)
                problem = module.build_problem()
            finally:
                sys.path.pop(0)
            if not isinstance(problem, Problem):
                raise InputError("build_problem() must return a kubo_identify.Problem")
        result = recover(problem)
        report = result.save(args.output)
        if args.command == "run":
            destination = args.output/"problem_source.py"
            if destination.resolve() != path:
                shutil.copy2(path, destination)
            with (args.output/"MANIFEST.sha256").open("a", encoding="ascii") as stream:
                stream.write(f"{sha256(destination.read_bytes()).hexdigest()}  problem_source.py\n")
        print(result.status)
        print(f"I(k) = {result.fit.expression}")
        print(f"Validation maximum residual: {result.diagnostics['validation']['max_abs_error']:.6g}")
        print(f"Report: {report.resolve()}")
        return 0 if result.status.startswith("VALIDATED") else 1
    except (InputError, FileExistsError, OSError) as exc:
        print(f"kubo-identify: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
