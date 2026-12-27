#!/usr/bin/env python3
"""Write a STEER case folder from a YAML case description.

    tools/make_steer_case.py case.yaml                    write the case
    tools/make_steer_case.py case.yaml --dry-run          check it and print the deck, write nothing
    tools/make_steer_case.py case.yaml --run              write the case and run it, without bash (Windows)
    tools/make_steer_case.py case.yaml --direction 240 --speed 8 --name from_240
    tools/make_steer_case.py case.yaml --fast --mesh-preset coarse      no solve, about 4000 columns
    tools/make_steer_case.py case.yaml --set mesh.layers=48 --set solver.cfl_max=8
    tools/make_steer_case.py --list-keys                  every key, its default and its range
    tools/make_steer_case.py --example                    a starter case file
    tools/make_steer_case.py --write-yaml-reference Tests/inputs_yaml_reference   every key as commented YAML
    tools/make_steer_case.py --collect CASE_DIR           after run.sh: G per direction in library.json
    tools/make_steer_case.py --fill-wind CASE_DIR         inside run.sh: the wind grids into the parent's checkpoint

The case file holds sections (domain, terrain, mesh, wind, atmosphere,
surface, model, solver, output, run, nests, steer_inputs); docs/case_setup.rst
describes them. The options below change single keys without editing the
file; ``--set section.key=value`` reaches every key. A file named on the
command line is relative to the current folder, one named in the case file to
the case file.

The tool writes the deck(s), terrain.xyz and roughness.xyz when asked for, a
run script and a summary, then runs the deck checker (check_steer_inputs.py)
on every deck it wrote.

With a geostrophic drive, run.sh ends with ``--collect``: the geostrophic
wind each direction's column run found goes to library.json and to a section
of case_summary.txt (steer_case/library.py).

--run runs the steps of run.sh one after the other, with run.executable,
run.ranks, run.mpi_launcher and run.resume; each step's output is in its
log.txt. It does not start when the deck checker found an error. In the
Windows package, the steer.exe beside this program runs when the case does
not give run.executable.

Exit status: 0 written; 1 written, but the deck checker found an error (or a
warning with --strict); 2 the case description was refused, nothing written;
3 written, but with --run a step (its last retry) did not end with status 0, or steer was not found.
With --collect: 0 library.json written; 2 refused (not a geostrophic case
folder, a column run missing or unfinished), nothing written.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from steer_case import library, presets, quantity, wind_grid  # noqa: E402
from steer_case import CaseError, apply_override, build, key_reference_yaml, key_table_rst, key_table_text, load_yaml, validate  # noqa: E402

EXAMPLE = """\
# A starter case for tools/make_steer_case.py: wind from the west over flat ground.
# tools/make_steer_case.py --list-keys lists every key.
case:
  name: flat_west
domain:
  half_width: 2000.      # m from the centre to each face
  top: 1000.             # m
mesh:
  cell_size: 50.         # m
  layers: 32
  first_layer: 4.        # m; STEER stretches the layers to reach the top
wind:
  speed: 8.              # m/s at the height below
  height: 10.            # m above the ground
  direction: 270.        # degrees the wind comes from, clockwise from north
surface:
  roughness: 0.03        # m
# terrain:
#   file: dem.tif        # GeoTIFF, ESRI ASCII grid or x y z points
# domain:
#   center_lat_lon: [57.19, -7.37]
"""

# option -> (case key, help, type); the value is given to the reader as text
SHORTCUTS = [
    ("--name", "case.name", "name of the case folder", str),
    ("--speed", "wind.speed", "wind speed at wind.height (m/s, or 15mph, 12kts)", quantity.speed),
    ("--height", "wind.height", "reference height of the wind speed (m, or 20ft)", quantity.length),
    ("--direction", "wind.direction", "direction the wind comes from (degrees clockwise from north)", float),
    ("--drive", "wind.drive", "inflow_only, couette, geostrophic_column or geostrophic_inflow", str),
    ("--cell-size", "mesh.cell_size", "horizontal cell size (m); removes mesh.preset and its layers", quantity.length),
    ("--layers", "mesh.layers", "number of layers", int),
    ("--top", "domain.top", "height of the domain (m, or 6000ft)", quantity.length),
    ("--roughness", "surface.roughness", "uniform roughness length (m)", quantity.length),
    ("--max-iterations", "solver.max_iterations", "steady.max_iterations", int),
    ("--ranks", "run.ranks", "MPI ranks of the run script", int),
    ("--executable", "run.executable", "the STEER executable of the run script", str),
]


def parse_args(argv):
    parser = argparse.ArgumentParser(prog="make_steer_case.py", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("case_file", nargs="?", help="the YAML case description")
    keys = parser.add_argument_group("single keys (each replaces the case file's value)")
    for option, key, text, kind in SHORTCUTS:
        keys.add_argument(option, type=kind, metavar="VALUE", help="%s: %s" % (key, text))
    keys.add_argument("--directions", type=float, nargs="+", metavar="DEG",
                      help="wind.directions: a sweep, one run folder per direction (replaces wind.direction)")
    keys.add_argument("--fast", action="store_true",
                      help="solver.mode = mass_consistent: no solve, the profile adjusted to the terrain")
    keys.add_argument("--mesh-preset", choices=tuple(presets.MESH),
                      help="mesh.preset: about 4000, 10000 or 20000 horizontal cells for a square domain (replaces mesh.cell_size, layers, "
                           "first_layer and stretch_ratio)")
    keys.add_argument("--terrain", metavar="FILE", help="terrain.file, relative to the current folder")
    keys.add_argument("--output-dir", metavar="DIR", help="case.output_dir, relative to the current folder")
    keys.add_argument("--set", action="append", default=[], metavar="section.key=value", dest="assignments",
                      help="any key of the case description, the value read as YAML; repeatable. "
                           "steer_inputs.<namespace.key>=value sets one STEER input")
    actions = parser.add_argument_group("what to do")
    actions.add_argument("--dry-run", action="store_true", help="check the case and print the summary and the decks; write nothing")
    actions.add_argument("--overwrite", action="store_true", help="write into a case folder that exists")
    actions.add_argument("--run", action="store_true", help="write the case, then run it (the steps of run.sh, without bash)")
    actions.add_argument("--no-check", action="store_true", help="do not run the deck checker on the decks written")
    actions.add_argument("--strict", action="store_true", help="exit 1 on a warning of the deck checker, not only on an error")
    actions.add_argument("--quiet", action="store_true", help="print only problems")
    actions.add_argument("--list-keys", action="store_true", help="print every key of the case description and exit")
    actions.add_argument("--example", action="store_true", help="print a starter case file and exit")
    actions.add_argument("--write-key-table", metavar="FILE", help="write the key table as reStructuredText "
                         "(docs/case_setup_keys.inc) and exit")
    actions.add_argument("--write-yaml-reference", metavar="FILE", help="write every key as a commented YAML file "
                         "(Tests/inputs_yaml_reference) and exit")
    actions.add_argument("--collect", metavar="CASE_DIR", help="after run.sh: write library.json and the case "
                         "summary's Library section from the column runs of a geostrophic drive, and exit")
    actions.add_argument("--fill-wind", metavar="CASE_DIR", help="called by run.sh after the parent run of "
                         "wind.speed_grid: scale its checkpoint to the wind grids, and exit")
    return parser, parser.parse_args(argv)


def overrides_from_args(args):
    """The section.key=value assignments of the options, in a fixed order; --set comes last."""
    out = []
    if args.fast:
        out.append(("solver.mode", "mass_consistent"))
    if args.mesh_preset is not None:
        out += list(presets.mesh_choice(args.mesh_preset).items())
    elif args.cell_size is not None:
        out.append(("mesh.preset", None))
    for option, key, _, _ in SHORTCUTS:
        value = getattr(args, option[2:].replace("-", "_"))
        if value is not None:
            out.append((key, value))
    if args.directions is not None:
        out.append(("wind.directions", list(args.directions)))
        out.append(("wind.direction", None))
    if args.terrain is not None:
        out.append(("terrain.file", os.path.abspath(args.terrain)))
    if args.output_dir is not None:
        out.append(("case.output_dir", os.path.abspath(args.output_dir)))
    return out


def main(argv=None):
    parser, args = parse_args(sys.argv[1:] if argv is None else argv)
    if args.direction is not None and args.directions is not None:
        parser.error("--direction and --directions: give one (--direction is one run, --directions a sweep)")
    if args.mesh_preset is not None and args.cell_size is not None:
        parser.error("--mesh-preset and --cell-size: give one")
    if args.run and args.dry_run:
        parser.error("--run and --dry-run: give one")
    if args.list_keys:
        sys.stdout.write(key_table_text())
        return 0
    if args.example:
        sys.stdout.write(EXAMPLE)
        return 0
    if args.write_key_table:
        with open(args.write_key_table, "w", encoding="utf-8") as out:
            out.write(key_table_rst())
        return 0
    if args.write_yaml_reference:
        with open(args.write_yaml_reference, "w", encoding="utf-8") as out:
            out.write(key_reference_yaml())
        return 0
    if args.collect or args.fill_wind:
        action = "--collect" if args.collect else "--fill-wind"
        others = [name for name, given in (("a case file", args.case_file is not None),
                                           ("single keys", bool(overrides_from_args(args) or args.assignments)),
                                           ("--dry-run", args.dry_run), ("--overwrite", args.overwrite),
                                           ("--no-check", args.no_check), ("--strict", args.strict), ("--run", args.run),
                                           ("--fill-wind", bool(args.collect and args.fill_wind))) if given]
        if others:
            parser.error("%s works on a written case folder; not with %s" % (action, ", ".join(others)))
    if args.fill_wind:
        try:
            wind_grid.fill(args.fill_wind)
        except CaseError as err:
            for problem in err.problems:
                sys.stderr.write("make_steer_case.py --fill-wind: %s\n" % problem)
            return 2
        return 0
    if args.collect:
        try:
            lib = library.collect(args.collect)
            path = library.write(args.collect, lib)
        except (CaseError, OSError, ValueError, KeyError) as err:
            problems = err.problems if isinstance(err, CaseError) else [str(err)]
            for problem in problems:
                sys.stderr.write("make_steer_case.py --collect: %s\n" % problem)
            return 2
        if not args.quiet:
            sys.stdout.write(library.summary_text(lib))
            sys.stdout.write("wrote %s\n" % path)
        return 0
    if args.case_file is None:
        parser.print_usage(sys.stderr)
        sys.stderr.write("make_steer_case.py: a case file is required (--example prints a starter)\n")
        return 2
    try:
        raw = load_yaml(args.case_file)
        for key, value in overrides_from_args(args):
            node = raw
            parts = key.split(".")
            for part in parts[:-1]:
                if not isinstance(node.get(part), dict):
                    node[part] = {}
                node = node[part]
            node[parts[-1]] = value
        if args.direction is not None and args.directions is None and isinstance(raw.get("wind"), dict):
            raw["wind"].pop("directions", None)     # --direction replaces a sweep of the file
        for assignment in args.assignments:
            apply_override(raw, assignment)
        case, given = validate(raw)
        result = build(case, given, os.path.dirname(os.path.abspath(args.case_file)), dry_run=args.dry_run,
                       overwrite=args.overwrite, check=not args.no_check)
    except CaseError as err:
        for problem in err.problems:
            sys.stderr.write("make_steer_case.py: %s\n" % problem)
        sys.stderr.write("make_steer_case.py: the case was refused (%d problem%s); nothing was written\n"
                         % (len(err.problems), "" if len(err.problems) == 1 else "s"))
        return 2
    if args.dry_run:
        sys.stdout.write(result.summary)
        for rel, deck, _, _ in result.decks:
            sys.stdout.write("\n==== %s (not written)\n%s" % (rel, deck.text()))
        return 0
    if not args.quiet:
        sys.stdout.write(result.summary)
    elif result.findings:
        for rel, text in result.findings:
            sys.stderr.write("%s\n%s\n" % (rel, text.rstrip()))
    if result.errors or (args.strict and result.warnings):
        sys.stderr.write("make_steer_case.py: the deck checker found %d error%s and %d warning%s; see %s\n"
                         % (result.errors, "" if result.errors == 1 else "s", result.warnings,
                            "" if result.warnings == 1 else "s", os.path.join(result.case_dir, "case_summary.txt")))
        return 1
    if args.run:
        return 0 if run_written(result, raw) else 3
    return 0


def run_written(result, raw):
    """--run: the steps of the case just written; True when all ended with status 0."""
    from steer_window import console, runplan
    options = result.plan.case["run"]
    frozen_dir = os.path.dirname(sys.executable) if getattr(sys, "frozen", False) else None
    steer = runplan.find_steer(options["executable"], result.case_dir, frozen_dir,
                               given=(raw.get("run") or {}).get("executable") is not None)
    if steer is None:
        sys.stderr.write("make_steer_case.py --run: run.executable = %s is not a file (a relative path starts at %s) or "
                         "on PATH%s; the case is written, not run\n"
                         % (options["executable"], result.case_dir, " (nor beside this program)" if frozen_dir else ""))
        return False
    refused = runplan.refuse_ranks(steer, frozen_dir, options["ranks"])
    if refused:
        sys.stderr.write("make_steer_case.py --run: %s; the case is written, not run\n" % refused)
        return False
    return console.run(result.case_dir, result.runs, os.path.abspath(steer), options["ranks"], options["mpi_launcher"],
                       options["resume"], lambda text: print(text, flush=True))


if __name__ == "__main__":
    sys.exit(main())
