from contextlib import redirect_stderr, redirect_stdout
from importlib.util import find_spec
from io import StringIO
import json
import os
from pathlib import Path
import tempfile
from unittest import TestCase, skipUnless
from unittest.mock import patch

from junctionatlas import cli
from junctionatlas.query import Query, Unavailable


class CliTests(TestCase):
    def run_cli(self, *args):
        output = StringIO()
        errors = StringIO()
        with redirect_stdout(output), redirect_stderr(errors):
            status = cli.main(list(args))
        return status, output.getvalue(), errors.getvalue()

    @patch("junctionatlas.cli.JunctionAtlas.from_config")
    def test_doctor_uses_the_environment_and_explicit_config_takes_precedence(
        self, load_atlas
    ):
        load_atlas.return_value.doctor.return_value = {"release": "20261215"}
        with patch.dict(os.environ, {"JUNCTIONATLAS_CONFIG": "env.toml"}):
            status, output, errors = self.run_cli("doctor")
            self.assertEqual(
                (status, json.loads(output), errors), (0, {"release": "20261215"}, "")
            )
            load_atlas.assert_called_once_with("env.toml")
            self.assertEqual(self.run_cli("doctor", "--config", "explicit.toml")[0], 0)
            load_atlas.assert_called_with("explicit.toml")
            self.assertEqual(self.run_cli("--config", "first.toml", "doctor")[0], 0)
            load_atlas.assert_called_with("first.toml")

    @patch("junctionatlas.cli.JunctionAtlas.from_config")
    def test_gene_and_region_send_query_options(self, load_atlas):
        atlas = load_atlas.return_value
        atlas.search.return_value = {"rows": []}
        status, output, _ = self.run_cli(
            "gene", "STMN2", "--config", "sample.toml", "--no-compare"
        )
        self.assertEqual((status, json.loads(output)), (0, {"rows": []}))
        atlas.search.assert_called_once_with(Query("STMN2", compare=""))

        region = "chr8:79613938-79615701"
        self.assertEqual(
            self.run_cli(
                "--config", "sample.toml", "region", region, "--mode", "overlap"
            )[0],
            0,
        )
        atlas.search.assert_called_with(Query(region, mode="overlap"))

    @patch("junctionatlas.cli.JunctionAtlas.from_config")
    def test_junction_and_studies_use_exact_detail(self, load_atlas):
        atlas = load_atlas.return_value
        studies = [{"study": "SRP123456"}]
        atlas.detail.return_value = {"studies": studies}
        junction = "chr8:79613938-79615701:+"
        for command, expected in (
            ("junction", {"studies": studies}),
            ("studies", studies),
        ):
            with self.subTest(command=command):
                status, output, errors = self.run_cli(
                    "--config", "sample.toml", command, junction
                )
                self.assertEqual(
                    (status, json.loads(output), errors), (0, expected, "")
                )
                atlas.detail.assert_called_with(Query(junction, mode="exact"))

    @patch("junctionatlas.cli.JunctionAtlas.from_config")
    def test_export_writes_chunks_without_json_wrapping(self, load_atlas):
        export = load_atlas.return_value.export
        export.side_effect = [
            iter(("junction\treads\n", "chr8:1-2:+\t7\n")),
            iter(("run,reads\n", "SRR123456,7\n")),
        ]
        status, output, errors = self.run_cli(
            "--config", "sample.toml", "export", "STMN2"
        )
        self.assertEqual(
            (status, output, errors), (0, "junction\treads\nchr8:1-2:+\t7\n", "")
        )
        export.assert_called_with(Query("STMN2"), kind="junctions", fmt="tsv")

        junction = "chr8:1-2:+"
        status, output, errors = self.run_cli(
            "--config",
            "sample.toml",
            "export",
            junction,
            "--kind",
            "runs",
            "--format",
            "csv",
            "--mode",
            "exact",
        )
        self.assertEqual((status, output, errors), (0, "run,reads\nSRR123456,7\n", ""))
        export.assert_called_with(Query(junction, mode="exact"), kind="runs", fmt="csv")

    @patch("junctionatlas.build.build")
    def test_build_loads_the_configuration(self, build):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            config = base / "sample.toml"
            catalog = base / "release.duckdb"
            build.return_value = catalog
            config.write_text(
                'release = "test"\nraw = "raw"\ncatalog = "release.duckdb"\n'
                'gtf = "reference.gtf"\nhgnc = "aliases.tsv"\n'
            )
            status, output, errors = self.run_cli("build", "--config", str(config))
            self.assertEqual(
                (status, json.loads(output), errors), (0, str(catalog), "")
            )
            build.assert_called_once_with(
                {
                    "release": "test",
                    "raw": str(base / "raw"),
                    "catalog": str(catalog),
                    "gtf": str(base / "reference.gtf"),
                    "hgnc": str(base / "aliases.tsv"),
                }
            )

    @patch(
        "junctionatlas.cli.JunctionAtlas.from_config",
        side_effect=Unavailable("Catalog unavailable."),
    )
    def test_unavailable_catalog_has_a_nonzero_exit_and_stderr_diagnostic(
        self, _load_atlas
    ):
        self.assertEqual(
            self.run_cli("--config", "sample.toml", "gene", "STMN2"),
            (1, "", "Catalog unavailable.\n"),
        )

    @skipUnless(find_spec("django"), "requires JunctionAtlas[web]")
    def test_serve_binds_only_loopback_and_sets_the_standalone_settings(self):
        with (
            patch.dict(os.environ),
            patch("django.core.management.execute_from_command_line") as execute,
        ):
            self.assertEqual(
                self.run_cli("serve", "--config", "sample.toml", "--port", "8090"),
                (0, "", ""),
            )
            self.assertEqual(
                os.environ["JUNCTIONATLAS_CONFIG"], str(Path("sample.toml").resolve())
            )
            execute.assert_called_once_with(
                [
                    "junctionatlas",
                    "runserver",
                    "127.0.0.1:8090",
                    "--settings=junctionatlas.standalone",
                    "--insecure",
                ]
            )
