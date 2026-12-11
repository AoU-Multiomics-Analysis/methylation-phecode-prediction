#!/usr/bin/env python3
"""Verify the workflow, localized shell command, and statistical entry point."""

import csv
import gzip
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
WDL_FILE = ROOT / "workflows/PhecodeXMethylationCV.wdl"
SCRIPT = ROOT / "scripts/run_phecode_cv.R"
FILES = {
    "methylation_bed": "--bed",
    "covariates": "--covariates",
    "phenotypes": "--phenotypes",
}
DEFAULT_OUTPUTS = {
    "cohort_counts.tsv",
    "predictions.tsv",
    "fold_metrics.tsv",
    "summary_metrics.tsv",
    "run_parameters.tsv",
    "region_coefficients.tsv",
}
AGE_BAND_OUTPUT = "age_band_metrics.tsv"
OUTPUTS = DEFAULT_OUTPUTS | {AGE_BAND_OUTPUT}
AGE_BANDS = {"<40", "40-49", "50-59", "60-69", "70+"}


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class WorkflowTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)

    def load_wdl(self):
        self.assertTrue(WDL_FILE.is_file(), f"Missing WDL: {WDL_FILE}")
        import WDL

        document = WDL.load(str(WDL_FILE))
        self.assertIsNotNone(document.workflow)
        task = next(task for task in document.tasks if task.name == "RunPhecodeCV")
        return WDL, document, task

    def test_workflow_keeps_files_typed_and_does_not_write_at_workflow_scope(self):
        WDL, document, task = self.load_wdl()
        self.assertEqual(document.wdl_version, "1.0")
        for input_name in FILES:
            self.assertIsInstance(document.workflow.available_inputs[input_name].type, WDL.Type.File)
            self.assertIsInstance(task.available_inputs[input_name].type, WDL.Type.File)
        for scope in (document.workflow, task):
            report_age_bands = scope.available_inputs["report_age_bands"]
            self.assertIsInstance(report_age_bands.type, WDL.Type.Boolean)
            self.assertFalse(report_age_bands.expr.literal.value)
        expected_outputs = {Path(name).stem for name in OUTPUTS}
        self.assertEqual({output.name for output in document.workflow.outputs}, expected_outputs)
        self.assertEqual({output.name for output in task.outputs}, expected_outputs)
        for output in (*document.workflow.outputs, *task.outputs):
            self.assertIsInstance(output.type, WDL.Type.File)
            self.assertEqual(output.type.optional, output.name == "age_band_metrics")
        pending = [document.workflow]
        while pending:
            node = pending.pop()
            if isinstance(node, WDL.Expr.Apply):
                self.assertFalse(node.function_name.startswith("write_"), node.pos)
            pending.extend(node.children)

    def run_localized_task(self, inputs, localized):
        WDL, _, task = self.load_wdl()

        class LocalFiles(WDL.StdLib.Base):
            def _virtualize_filename(self, filename):
                return filename

        fake_bin = self.directory / "bin"
        fake_bin.mkdir(exist_ok=True)
        stub = fake_bin / "Rscript"
        stub.write_text(
            "#!/usr/bin/env python3\n"
            "import json, pathlib, sys\n"
            "pathlib.Path('cli-arguments.json').write_text(json.dumps(sys.argv[1:]))\n"
            f"for name in {sorted(DEFAULT_OUTPUTS)!r}:\n"
            "    pathlib.Path(name).touch()\n"
            "if '--report-age-bands' in sys.argv:\n"
            f"    pathlib.Path({AGE_BAND_OUTPUT!r}).touch()\n",
            encoding="utf-8",
        )
        stub.chmod(0o755)
        values = WDL.values_from_json(inputs, task.available_inputs)
        values = WDL.Value.rewrite_env_paths(values, lambda file: localized.get(file.value, file.value))
        stdlib = LocalFiles("1.0", str(self.directory))
        for declaration in task.inputs:
            if declaration.name not in values:
                value = declaration.expr.eval(values, stdlib) if declaration.expr else WDL.Value.Null()
                values = values.bind(declaration.name, value)
        for declaration in task.postinputs:
            values = values.bind(declaration.name, declaration.expr.eval(values, stdlib))
        command = task.command.eval(values, stdlib).value
        env = dict(os.environ, PATH=f"{fake_bin}:{os.environ['PATH']}")
        return subprocess.run(
            ["bash", "-c", command],
            cwd=self.directory,
            env=env,
            capture_output=True,
            text=True,
        )

    def localized_inputs(self):
        uris = {name: f"gs://fake-cohort/{name}.tsv" for name in FILES}
        paths = {}
        for name, uri in uris.items():
            path = self.directory / f"{name} with 'quotes' and $(touch SHELL_RAN).tsv"
            path.write_text("synthetic\n", encoding="utf-8")
            paths[uri] = str(path)
        inputs = dict(uris, phecode="EM_202.2", docker_image="fake.example/phecode:test")
        return inputs, paths

    def test_localized_files_reach_R_as_literal_named_arguments(self):
        inputs, localized = self.localized_inputs()
        inputs["group_column"] = "donor's \"ID\" with $(touch SHELL_RAN)"
        inputs["control_exclusion_phecodes"] = ["EM_202.1", "EM_202.3"]
        result = self.run_localized_task(inputs, localized)
        self.assertEqual(result.returncode, 0, result.stderr)
        args = json.loads((self.directory / "cli-arguments.json").read_text(encoding="utf-8"))
        expected = {
            **{flag: localized[inputs[name]] for name, flag in FILES.items()},
            "--phecode": inputs["phecode"],
            "--group-column": inputs["group_column"],
            "--phenotype-encoding": "binary",
            "--threads": "1",
        }
        for flag, value in expected.items():
            self.assertIn(flag, args)
            self.assertEqual(args[args.index(flag) + 1], value)
        exclusions = self.directory / args[args.index("--control-exclusions-file") + 1]
        self.assertEqual(
            exclusions.read_text(encoding="utf-8").splitlines(), inputs["control_exclusion_phecodes"]
        )
        self.assertFalse((self.directory / "SHELL_RAN").exists())
        self.assertNotIn("--report-age-bands", args)
        self.assertFalse((self.directory / AGE_BAND_OUTPUT).exists())

        inputs["report_age_bands"] = True
        result = self.run_localized_task(inputs, localized)
        self.assertEqual(result.returncode, 0, result.stderr)
        args = json.loads((self.directory / "cli-arguments.json").read_text(encoding="utf-8"))
        self.assertIn("--report-age-bands", args)
        self.assertTrue((self.directory / AGE_BAND_OUTPUT).is_file())

    def test_unresolved_cloud_inputs_fail_before_r_starts(self):
        inputs, localized = self.localized_inputs()
        for name in FILES:
            with self.subTest(input_name=name):
                partial_localization = dict(localized)
                del partial_localization[inputs[name]]
                result = self.run_localized_task(inputs, partial_localization)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("localization error", result.stderr.lower())
                self.assertFalse((self.directory / "cli-arguments.json").exists())

    def write_smoke_inputs(self, encoding):
        sample_ids = [f"{number:04}" for number in range(1, 125)]
        has_region_id = encoding == "binary"
        bed = self.directory / "methylation.bed.gz"
        with gzip.open(bed, "wt", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            metadata = ["#chr", "start", "end"] + (["phenotype_id"] if has_region_id else [])
            writer.writerow([*metadata, *sample_ids])
            for segment in range(1, 17):
                values = [
                    "NA" if (sample + 2 * segment) % 37 == 0
                    else f"{0.13 + 0.67 * (sample % 2) + (sample * segment % 13) / 100:.2f}"
                    for sample in range(1, len(sample_ids) + 1)
                ]
                coordinates = ["chr1", 100 * segment, 100 * segment + 50]
                region_id = [f"{segment:04}"] if has_region_id else []
                writer.writerow([*coordinates, *region_id, *values])
        covariates = self.directory / "covariates.tsv"
        with covariates.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["sample_id", "age_at_cdr", "sex_at_birth"])
            for sample in reversed(range(1, len(sample_ids) + 1)):
                age = "" if sample == 123 else 20 + sample * 11 % 65
                writer.writerow([sample_ids[sample - 1], age, "F" if sample % 4 < 2 else "M"])
        phenotypes = self.directory / "phenotypes.csv"
        with phenotypes.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["person_id", "EM_202.2", "EM_202.1"])
            for sample in reversed(range(1, 124)):
                flag = sample % 2
                if sample in (121, 122) or (encoding == "sparse" and flag == 0):
                    flag = "NA" if encoding == "binary" else ""
                writer.writerow([sample_ids[sample - 1], flag, int(sample in (119, 122))])
        eligible_count = 120 if encoding == "binary" else 121
        return bed, covariates, phenotypes, sample_ids[:eligible_count]

    def run_cli(self, bed, covariates, phenotypes, result_dir, encoding, *extra_args):
        return subprocess.run(
            [
                "Rscript", str(SCRIPT), "--bed", str(bed), "--covariates", str(covariates),
                "--phenotypes", str(phenotypes), "--phecode", "EM_202.2",
                "--phenotype-encoding", encoding, "--folds", "5", "--max-segments", "12",
                "--out-dir", str(result_dir), *extra_args,
            ],
            cwd=self.directory,
            capture_output=True,
            text=True,
        )

    def test_cli_smoke(self):
        self.assertTrue(SCRIPT.is_file(), f"Missing R entry point: {SCRIPT}")
        for encoding in ("binary", "sparse"):
            with self.subTest(encoding=encoding):
                bed, covariates, phenotypes, expected_ids = self.write_smoke_inputs(encoding)
                result_dir = self.directory / f"{encoding}-results"
                extra_args = []
                if encoding == "sparse":
                    exclusions = self.directory / "control_exclusions.txt"
                    exclusions.write_text("EM_202.1\n", encoding="utf-8")
                    extra_args = ["--control-exclusions-file", str(exclusions), "--bed-metadata-columns", "3"]
                result = self.run_cli(bed, covariates, phenotypes, result_dir, encoding, *extra_args)
                self.assertEqual(result.returncode, 0, f"{result.stdout}\n{result.stderr}")
                self.assertEqual({path.name for path in result_dir.iterdir()}, DEFAULT_OUTPUTS)
                tables = {}
                for filename in DEFAULT_OUTPUTS:
                    tables[filename] = read_tsv(result_dir / filename)
                    self.assertTrue(tables[filename], f"No results in {filename}")
                predictions = tables["predictions.tsv"]
                self.assertIn("age", predictions[0])
                self.assertNotIn("age_band", predictions[0])
                overall_rows = tables["summary_metrics.tsv"]
                self.assertEqual([row["age_band"] for row in overall_rows], ["Overall"])
                coefficients = tables["region_coefficients.tsv"]
                self.assertEqual(
                    list(coefficients[0]),
                    ["fold", "lambda", "region_id", "chromosome", "start", "end", "coefficient"],
                )
                fold_metrics = {row["fold"]: row for row in tables["fold_metrics.tsv"]}
                region_keys = set()
                for row in coefficients:
                    start, end = int(row["start"]), int(row["end"])
                    self.assertEqual(row["chromosome"], "chr1")
                    self.assertIn(start, range(100, 1700, 100))
                    self.assertEqual(end, start + 50)
                    expected_id = f"{start // 100:04}" if encoding == "binary" else f"chr1:{start}-{end}"
                    self.assertEqual(row["region_id"], expected_id)
                    self.assertEqual(float(row["lambda"]), float(fold_metrics[row["fold"]]["lambda"]))
                    coefficient = float(row["coefficient"])
                    self.assertTrue(math.isfinite(coefficient))
                    self.assertNotEqual(coefficient, 0)
                    key = row["fold"], row["chromosome"], start, end
                    self.assertNotIn(key, region_keys)
                    region_keys.add(key)
                for fold, metrics in fold_metrics.items():
                    self.assertEqual(
                        sum(row["fold"] == fold for row in coefficients), int(metrics["n_nonzero_segments"])
                    )
                self.assertEqual(sorted(row["sample_id"] for row in predictions), expected_ids)
                self.assertEqual({row["fold"] for row in predictions}, {"1", "2", "3", "4", "5"})
                for row in predictions:
                    sample_number = int(row["sample_id"])
                    self.assertEqual(int(row["case"]), sample_number % 2 if sample_number <= 120 else 0)
                    for column in ("p_age_sex", "p_combined"):
                        self.assertTrue(0 <= float(row[column]) <= 1, column)

                if encoding == "binary":
                    overall = overall_rows[0]
                    self.assertAlmostEqual(float(overall["auc_combined"]), 1.0)
                    self.assertGreater(float(overall["auc_gain"]), 0.1)
                    for fold in {row["fold"] for row in predictions}:
                        cases = [float(row["p_combined"]) for row in predictions
                                 if row["fold"] == fold and row["case"] == "1"]
                        controls = [float(row["p_combined"]) for row in predictions
                                    if row["fold"] == fold and row["case"] == "0"]
                        self.assertGreater(min(cases), max(controls), f"fold {fold}")

                    banded_dir = self.directory / "age-band-results"
                    banded = self.run_cli(
                        bed, covariates, phenotypes, banded_dir, encoding, "--report-age-bands"
                    )
                    self.assertEqual(banded.returncode, 0, f"{banded.stdout}\n{banded.stderr}")
                    self.assertEqual({path.name for path in banded_dir.iterdir()}, OUTPUTS)
                    for filename in ("fold_metrics.tsv", "region_coefficients.tsv"):
                        self.assertEqual(
                            (result_dir / filename).read_bytes(), (banded_dir / filename).read_bytes()
                        )
                    summary = read_tsv(banded_dir / "summary_metrics.tsv")
                    self.assertEqual({row["age_band"] for row in summary}, AGE_BANDS | {"Overall"})
                    self.assertEqual(next(row for row in summary if row["age_band"] == "Overall"), overall)
                    age_metrics = read_tsv(banded_dir / AGE_BAND_OUTPUT)
                    self.assertEqual(
                        {(row["fold"], row["age_band"]) for row in age_metrics},
                        {(fold, age_band) for fold in fold_metrics for age_band in AGE_BANDS},
                    )
                    banded_predictions = read_tsv(banded_dir / "predictions.tsv")
                    self.assertEqual({row.pop("age_band") for row in banded_predictions}, AGE_BANDS)
                    self.assertEqual(banded_predictions, predictions)

    def test_ragged_bed_fails_before_writing_outputs(self):
        bed, covariates, phenotypes, _ = self.write_smoke_inputs("binary")
        with gzip.open(bed, "rt", encoding="utf-8") as handle:
            rows = handle.read().splitlines()
        # Remove a sample cell from an internal row. The parser can return a valid prefix.
        rows[8] = rows[8].rsplit("\t", maxsplit=1)[0]
        with gzip.open(bed, "wt", encoding="utf-8") as handle:
            handle.write("\n".join(rows) + "\n")
        result_dir = self.directory / "invalid-bed-results"
        result = self.run_cli(bed, covariates, phenotypes, result_dir, "binary")
        self.assertNotEqual(result.returncode, 0, result.stderr)
        self.assertIn("could not read a complete input table", result.stderr.lower())
        self.assertNotIn(rows[8], result.stderr)
        self.assertFalse(result_dir.exists())


if __name__ == "__main__":
    unittest.main()
