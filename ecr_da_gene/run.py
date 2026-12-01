import argparse
from pathlib import Path

from m1_observations.manager import prepare, save_bundle
from shared.contracts import validate
from shared.io import read_json
from m2_inference.manager import infer
from m3_runtime.manager import simulate, invert


def main():
    base = Path(__file__).resolve().parent / "examples/minimal"
    parser = argparse.ArgumentParser()
    parser.add_argument("command", choices=["validate", "prepare", "simulate", "invert", "infer", "joint", "record", "replay", "challenge"])
    parser.add_argument("--dataset", type=Path, default=None)
    parser.add_argument("--task", type=Path, default=None)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--runtime", type=Path)
    parser.add_argument("--observations", type=Path)
    parser.add_argument("--inference", type=Path, default=base / "infer_e1.json")
    parser.add_argument("--reports", type=Path, nargs="+")
    parser.add_argument("--history", type=Path, default=base.parents[1] / "m2_inference/history/rules")
    parser.add_argument("--versions", type=Path)
    args = parser.parse_args()
    default_inputs = base.parent / "holdout" if args.command == "challenge" else base
    args.dataset = args.dataset or default_inputs / "dataset.json"
    args.task = args.task or default_inputs / "task.json"
    try:
        if args.command == "challenge":
            import json
            from m3_runtime.challenge import challenge
            if not args.versions:
                parser.error("challenge requires --versions")
            bundle = read_json(args.observations) if args.observations else prepare(args.dataset, args.task)
            config = read_json(args.runtime or default_inputs / "challenge.json")
            report = challenge(args.history, read_json(args.versions), config, bundle)
            if args.output:
                save_bundle(report, args.output)
            print(json.dumps({k: report[k] for k in ("window_total_predicted", "window_total_observed",
                                                    "signed_error", "relative_error", "unit")}, indent=2))
            return
        if args.command in ("joint", "record", "replay"):
            import json
            from m2_inference.equations import solve
            from m2_inference.history import record
            from m3_runtime.window_replay import replay
            if args.command == "joint":
                report = solve(read_json(args.runtime or base / "joint.json"))
            elif args.command == "record":
                if not args.reports:
                    parser.error("record requires --reports")
                report = {}
                for path in args.reports:
                    entry = read_json(path)
                    stage = entry.get("relation", {}).get("stage", "direct_tf")
                    if stage in report:
                        parser.error("duplicate stage in version selection")
                    report[stage] = record(entry, args.history)
            else:
                if not args.versions:
                    parser.error("replay requires --versions")
                report = replay(args.history, read_json(args.versions),
                                read_json(args.runtime or base / "replay.json"))
            if args.output:
                save_bundle(report, args.output)
            print(json.dumps(report, indent=2))
            return
        if args.command == "infer":
            import json
            bundle = read_json(args.observations) if args.observations else prepare(args.dataset, args.task)
            report = infer(bundle, read_json(args.inference))
            if args.output:
                save_bundle(report, args.output)
            print(json.dumps({k: report[k] for k in ("status", "result", "reason") if k in report}, indent=2))
            return
        if args.command in ("simulate", "invert"):
            inverse = args.command == "invert"
            config = read_json(args.runtime or base / ("inverse.json" if inverse else "runtime.json"))
            if inverse:
                report = invert(config)
            else:
                bundle = read_json(args.observations) if args.observations else prepare(args.dataset, args.task)
                report = simulate(config, bundle)
            if args.output:
                save_bundle(report, args.output)
            import json
            print(json.dumps(report.get("solution", report.get("trace")), indent=2, allow_nan=False))
            return
        if args.command == "prepare":
            from uuid import uuid4
            bundle = prepare(args.dataset, args.task)
            path = args.output or Path("runs") / uuid4().hex / "observations.json"
            save_bundle(bundle, path)
            print(f"{len(bundle['observations'])} observations -> {path}")
            return
        counts = validate(args.dataset, args.task)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.exit(2, f"Input error: {exc}\n")
    for name, count in counts.items():
        print(f"{name}: {count} rows")
    print("Validation passed")


if __name__ == "__main__":
    main()
