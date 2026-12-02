"""Command line: ``capsim simulate``, ``capsim describe``, ``capsim defaults``.

    capsim defaults > my.json                       # every setting with its default
    capsim describe --set off=-1.5 p_on=0.8         # properties of a configuration, no cells
    capsim simulate out/my_screen --config my.json --set seed=1

Settings come from the defaults, then ``--config`` (a JSON file, e.g. a config.json written by
an earlier run), then ``--set key=value`` (values as JSON: 0.5, true, [80,200], "text").
"""

from __future__ import annotations

import argparse
import json
import sys

from .simulator import SimConfig, Simulator


def _config(args) -> SimConfig:
    d = SimConfig().to_dict()
    if args.config:
        with open(args.config) as f:
            d.update(json.load(f))
    for kv in args.set or []:
        if "=" not in kv:
            raise SystemExit(f"--set: expected key=value, got {kv!r}")
        key, value = kv.split("=", 1)
        if key not in d:
            raise SystemExit(f"--set: unknown setting {key!r} (see `capsim defaults`)")
        try:
            d[key] = json.loads(value)
        except json.JSONDecodeError:
            d[key] = value                     # a bare string, e.g. activity_noise=laplace
    try:
        return SimConfig.from_dict(d)
    except (TypeError, ValueError) as e:
        raise SystemExit(f"invalid settings: {e}")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="capsim", description="CAPSIM: a Context-Aware Perturbation Simulator")
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, help_ in (("simulate", "simulate a screen and write it to a directory"),
                        ("describe", "print the properties of a configuration (no cells simulated)")):
        p = sub.add_parser(name, help=help_)
        if name == "simulate":
            p.add_argument("out_dir")
            p.add_argument("--contexts", nargs="*", help="simulate only these contexts (names)")
        p.add_argument("--config", help="JSON file of settings")
        p.add_argument("--set", nargs="*", metavar="KEY=VALUE", help="override settings (values as JSON)")
        if name == "describe":
            p.add_argument("--json", action="store_true", help="print the full result as JSON")
            p.add_argument("--no-effects", action="store_true", help="skip the (slower) effect properties")
    sub.add_parser("defaults", help="print every setting with its default, as JSON")
    args = ap.parse_args(argv)

    if args.cmd == "defaults":
        print(json.dumps(SimConfig().to_dict(), indent=2))
        return
    sim = Simulator(_config(args))
    if args.cmd == "describe":
        from .diagnostics import describe, summary
        d = describe(sim, with_effects=not args.no_effects)
        print(json.dumps(d, indent=2) if args.json else summary(d))
    else:
        from .io import write_dataset
        write_dataset(sim, args.out_dir, contexts=args.contexts)


if __name__ == "__main__":
    sys.exit(main())
