"""Command-line interface for the JunctionAtlas package."""

import argparse
import json
import logging
import os
from pathlib import Path
import sys
from tomllib import TOMLDecodeError

from . import JunctionAtlas
from .query import (
    Ambiguous,
    COHORTS,
    DETECTED,
    MODES,
    MOTIFS,
    RANKS,
    SNAPTRON_FLAGS,
    Query,
    QueryError,
    Unavailable,
    configuration,
)


def _add_query_options(parser, metavar):
    parser.add_argument("q", metavar=metavar)
    parser.add_argument("--cohort", choices=COHORTS)
    comparison = parser.add_mutually_exclusive_group()
    comparison.add_argument("--compare", choices=COHORTS)
    comparison.add_argument(
        "--no-compare", dest="compare", action="store_const", const=""
    )
    parser.add_argument("--study", help="Study accession(s), separated by |")
    parser.add_argument("--tissue", help="GTEx tissue name(s), separated by |")
    parser.add_argument("--cell-line", help="Cell line name(s), separated by |")
    parser.add_argument("--cancer-type", help="CCLE cancer type(s), separated by |")
    parser.add_argument("--rail-ids", help="Selected run IDs, separated by commas")
    parser.add_argument("--study2", help="Study accession(s) for the comparison cohort")
    parser.add_argument("--tissue2", help="Tissue(s) for the comparison cohort")
    parser.add_argument("--cell-line2", help="Cell line(s) for the comparison cohort")
    parser.add_argument(
        "--cancer-type2", help="Cancer type(s) for the comparison cohort"
    )
    parser.add_argument(
        "--rail-ids2", help="Selected run IDs for the comparison cohort"
    )
    parser.add_argument(
        "--min-reads", type=int, help="Minimum reads per supporting run"
    )
    parser.add_argument("--min-runs", type=int, help="Minimum supporting runs")
    parser.add_argument("--rank", choices=RANKS)
    parser.add_argument(
        "--assembly", choices=("GRCh38", "GRCm39", "GRCm38", "hg38", "mm10", "mm39")
    )
    parser.add_argument(
        "--site-class", choices=("any", "pairing", "donor", "acceptor", "both")
    )
    parser.add_argument("--novel-order", choices=("support", "recurrence", "position"))
    parser.add_argument("--page", type=int)
    parser.add_argument("--size", type=int, help="Page size, up to 200")
    parser.add_argument("--strand", choices=("+", "-", "."))
    parser.add_argument("--transcript", help="Stable transcript ID for the gene view")
    parser.add_argument("--pin", help="Prioritize an exact junction in the results")
    parser.add_argument(
        "--sort",
        help="Order the table by position, length, reference, site_class, runs, runs2, "
        "delta, reads, median, samples, studies, group_count, donors or repeated. Prefix - for descending",
    )
    parser.add_argument(
        "--motif",
        choices=MOTIFS,
        help="Novel candidates: canonical GT-AG or not",
    )
    parser.add_argument(
        "--snaptron",
        choices=SNAPTRON_FLAGS,
        help="Novel candidates: Snaptron's historical annotation flag",
    )
    parser.add_argument(
        "--compare-detected",
        choices=DETECTED,
        help="Novel candidates: detected in the comparison cohort",
    )
    parser.add_argument("--min-studies", type=int, help="Novel candidates: studies")
    parser.add_argument("--min-length", type=int, help="Novel candidates: intron bases")
    parser.add_argument("--max-length", type=int, help="Novel candidates: intron bases")


def _parser():
    config_option = argparse.ArgumentParser(add_help=False)
    config_option.add_argument(
        "--config",
        metavar="TOML",
        default=argparse.SUPPRESS,
        help="Configuration path (defaults to JUNCTIONATLAS_CONFIG)",
    )
    parser = argparse.ArgumentParser(
        prog="junctionatlas",
        description="Query locally indexed splice-junction data.",
        parents=[config_option],
    )
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser(
        "doctor", parents=[config_option], help="Check catalog and release availability"
    )
    commands.add_parser(
        "build", parents=[config_option], help="Build the configured release catalog"
    )
    commands.add_parser(
        "index-cds", parents=[config_option], help="Index GENCODE coding intervals"
    )
    commands.add_parser(
        "index-studies",
        parents=[config_option],
        help="Index study abstracts, tissues and cell lines",
    )
    commands.add_parser(
        "index-samples",
        parents=[config_option],
        help="Index run titles, attributes, sex, age and cell-line facts",
    )

    query_commands = (
        ("gene", "GENE", "Search by gene symbol or stable gene or transcript ID"),
        ("region", "REGION", "Search a genomic region"),
        ("junction", "JUNCTION", "Show details for one exact splice junction"),
        ("studies", "JUNCTION", "Show study support for one exact splice junction"),
        ("export", "QUERY", "Write delimited junction or run rows to standard output"),
    )
    for name, metavar, description in query_commands:
        query_parser = commands.add_parser(
            name,
            parents=[config_option],
            help=description,
            description=description,
            argument_default=argparse.SUPPRESS,
        )
        _add_query_options(query_parser, metavar)
        if name == "region":
            query_parser.add_argument(
                "--mode", choices=("contained", "overlap"), default="contained"
            )
        if name in ("junction", "studies"):
            query_parser.set_defaults(mode="exact")
        if name == "export":
            query_parser.add_argument("--mode", choices=MODES, default="auto")
            query_parser.add_argument(
                "--kind", choices=("junctions", "runs"), default="junctions"
            )
            query_parser.add_argument("--format", choices=("tsv", "csv"), default="tsv")

    serve_parser = commands.add_parser(
        "serve", parents=[config_option], help="Start the local Django browser"
    )
    serve_parser.add_argument(
        "--port", type=int, default=8000, help="Loopback port (default: 8000)"
    )
    return parser


def _serve(config, port):
    if not 1 <= port <= 65535:
        raise QueryError("Port must be between 1 and 65535.")
    try:
        from django.core.management import execute_from_command_line
    except ModuleNotFoundError as exc:
        if exc.name != "django":
            raise
        raise Unavailable("Install JunctionAtlas[web] to run the browser.") from None

    os.environ["JUNCTIONATLAS_CONFIG"] = str(Path(config).expanduser().resolve())
    execute_from_command_line(
        [
            "junctionatlas",
            "runserver",
            f"127.0.0.1:{port}",
            "--settings=junctionatlas.standalone",
            "--insecure",
        ]
    )


def _run(args, config):
    if args.command == "index-cds":
        from .cds import build_cds

        try:
            return build_cds(configuration(config))
        except ValueError as exc:
            raise Unavailable(str(exc)) from exc
    if args.command == "index-studies":
        from .discovery import build_index

        try:
            return build_index(configuration(config))
        except ValueError as exc:
            raise Unavailable(str(exc)) from exc
    if args.command == "index-samples":
        from .samples import build_samples

        try:
            return build_samples(configuration(config))
        except ValueError as exc:
            raise Unavailable(str(exc)) from exc
    if args.command == "build":
        import duckdb

        from .build import build

        build_config = configuration(config)
        if "gtf" not in build_config or (
            build_config.get("species") != "mouse" and "hgnc" not in build_config
        ):
            raise Unavailable(
                "Set gtf for both species and hgnc for human catalog builds."
            )
        logging.basicConfig(level=logging.INFO)
        try:
            if build_config.get("assembly") == "GRCm39":
                from .assembly import build_reference

                return build_reference(build_config)
            return build(build_config)
        except (ValueError, duckdb.Error) as exc:
            raise Unavailable(str(exc)) from exc
    if args.command == "serve":
        return _serve(config, args.port)

    selected = getattr(args, "assembly", None)
    atlas = (
        JunctionAtlas.from_config(config, assembly=selected)
        if selected
        else JunctionAtlas.from_config(config)
    )
    if args.command == "doctor":
        return atlas.doctor()

    query = Query.from_params(vars(args))
    if args.command == "export":
        sys.stdout.writelines(atlas.export(query, kind=args.kind, fmt=args.format))
        return None
    if args.command == "junction":
        return atlas.detail(query)
    if args.command == "studies":
        return atlas.detail(query)["studies"]
    return atlas.search(query)


def main(argv=None):
    parser = _parser()
    args = parser.parse_args(argv)
    config = getattr(args, "config", None) or os.environ.get("JUNCTIONATLAS_CONFIG")
    if not config:
        parser.error("set JUNCTIONATLAS_CONFIG or pass --config TOML")

    try:
        result = _run(args, config)
    except Ambiguous as exc:
        print(exc, file=sys.stderr)
        print(json.dumps(exc.choices, ensure_ascii=False, default=str), file=sys.stderr)
        return 2
    except QueryError as exc:
        print(exc, file=sys.stderr)
        return 2
    except (Unavailable, OSError, TOMLDecodeError) as exc:
        print(exc, file=sys.stderr)
        return 1

    if result is not None:
        print(json.dumps(result, ensure_ascii=False, indent=2, default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main())
