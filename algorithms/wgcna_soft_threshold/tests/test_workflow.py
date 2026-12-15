"""Check the WDL and run task commands with simulated Terra localization."""

import csv
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile
import unittest

import WDL

from terra.make_smoke_inputs import BED_NAME, COVARIATES_NAME, INPUTS_NAME, write_fixture, write_inputs


ROOT = Path(__file__).resolve().parents[1]
WORKFLOW = ROOT / "WgcnaSoftThreshold.wdl"
DOCUMENT = WDL.load(str(WORKFLOW))
TASKS = {task.name: task for task in DOCUMENT.tasks}
CONTAINER = os.environ.get("WGCNA_TEST_IMAGE")
RUN_R = bool(CONTAINER or os.environ.get("WGCNA_TEST_LOCAL_R"))


class LocalFiles(WDL.StdLib.Base):
    def _virtualize_filename(self, filename):
        return filename


def render(task_name, directory, inputs, localized):
    task = TASKS[task_name]
    values = WDL.values_from_json(inputs, task.available_inputs)
    values = WDL.Value.rewrite_env_paths(values, lambda file: str(localized.get(file.value, file.value)))
    return task.command.eval(values, LocalFiles("1.0", str(directory))).value


def adjustment_inputs(methylation, covariates):
    return {
        "methylation": methylation, "covariates": covariates, "donor_id_column": "sample_id",
        "covariate_columns": ["age", "batch"], "categorical_covariates": ["batch"],
        "cluster_settings_valid": True,
        "docker_image": "test", "memory_gb": 4, "disk_gb": 10,
    }


def scan_inputs(residuals, network):
    return {
        "residuals": residuals, "network": network, "block_size": 17,
        "correlation": "pearson", "max_p_outliers": 0.05, "fit_cutoff": 0.8,
        "docker_image": "test", "cpu": 1, "memory_gb": 4, "disk_gb": 10,
    }


def report_inputs(signed, unsigned):
    return {
        "signed_table": signed, "unsigned_table": unsigned, "fit_cutoff": 0.8,
        "docker_image": "test", "memory_gb": 4, "disk_gb": 10,
    }


def cluster_inputs(residuals, summary):
    return {
        "residuals": residuals, "scan_table": summary, "network": "signed", "power": 14,
        "correlation": "pearson", "max_p_outliers": 0.05, "max_block_size": 40,
        "min_module_size": 5, "merge_cut_height": 0.25, "docker_image": "test", "cpu": 1,
        "memory_gb": 4, "disk_gb": 10,
    }


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def retain_covariates(path, donors):
    rows = read_tsv(path)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(row for row in rows if row["sample_id"] in donors)


class WorkflowTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix="wgcna-test-")
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)

    def test_file_types_and_no_workflow_scope_file_writes(self):
        workflow = DOCUMENT.workflow
        self.assertEqual(DOCUMENT.wdl_version, "1.0")
        for node, names in (
            (workflow, ("methylation", "covariates")),
            (TASKS["PrepareResiduals"], ("methylation", "covariates")),
            (TASKS["ScanNetwork"], ("residuals",)),
            (TASKS["SummarizeScans"], ("signed_table", "unsigned_table")),
            (TASKS["ClusterModules"], ("residuals", "scan_table")),
        ):
            for name in names:
                self.assertIsInstance(node.available_inputs[name].type, WDL.Type.File)
        calls = {node.name: node for node in workflow.body if isinstance(node, WDL.Tree.Call)}
        self.assertEqual(list(calls), ["PrepareResiduals", "SignedScan", "UnsignedScan", "SummarizeScans"])
        for name, network in (("SignedScan", "signed"), ("UnsignedScan", "unsigned")):
            self.assertEqual(calls[name].callee.name, "ScanNetwork")
            self.assertEqual(str(calls[name].inputs["network"]), json.dumps(network))
            self.assertEqual(str(calls[name].inputs["residuals"]), "PrepareResiduals.residuals")
            self.assertEqual(str(calls[name].inputs["memory_gb"]),
                             f"select_first([{network}_scan_memory_gb, scan_memory_gb])")
            sibling = "UnsignedScan" if name == "SignedScan" else "SignedScan"
            self.assertNotIn(calls[sibling].workflow_node_id, calls[name].workflow_node_dependencies)
        report = calls["SummarizeScans"]
        self.assertEqual(str(report.inputs["signed_table"]), "SignedScan.scan_table")
        self.assertEqual(str(report.inputs["unsigned_table"]), "UnsignedScan.scan_table")
        conditional_calls = [
            call for node in workflow.body if isinstance(node, WDL.Tree.Conditional)
            for call in node.body if isinstance(call, WDL.Tree.Call)
        ]
        self.assertEqual([call.name for call in conditional_calls], ["ClusterModules"])
        self.assertEqual(str(conditional_calls[0].inputs["residuals"]), "PrepareResiduals.residuals")
        self.assertEqual(str(conditional_calls[0].inputs["scan_table"]), "SummarizeScans.combined_table")
        outputs = {output.name: str(output.expr) for output in workflow.outputs}
        self.assertEqual(outputs["residuals"], "PrepareResiduals.residuals")
        self.assertEqual(outputs["signed_table"], "SignedScan.scan_table")
        self.assertEqual(outputs["unsigned_table"], "UnsignedScan.scan_table")
        self.assertEqual(outputs["combined_table"], "SummarizeScans.combined_table")
        self.assertEqual({output.name for output in workflow.outputs}, {
            "residuals", "residualization_qc", "signed_table", "unsigned_table", "combined_table",
            "power_recommendations", "soft_threshold_fit_plot", "connectivity_plot",
            "module_object", "module_assignments", "module_eigengenes",
        })
        for output in workflow.outputs:
            self.assertIsInstance(output.type, WDL.Type.File)
            self.assertEqual(output.type.optional, output.name.startswith("module_"))
        modules = WDL.load(str(ROOT / "WgcnaModules.wdl"))
        self.assertEqual(modules.wdl_version, "1.0")
        self.assertEqual([node.name for node in modules.workflow.body if isinstance(node, WDL.Tree.Call)], ["ClusterModules"])
        for name in ("residuals", "scan_table"):
            self.assertIsInstance(modules.workflow.available_inputs[name].type, WDL.Type.File)

        pending = [workflow, modules.workflow]
        while pending:
            node = pending.pop()
            self.assertNotIsInstance(node, WDL.Tree.Scatter)
            if isinstance(node, WDL.Expr.Apply):
                self.assertFalse(node.function_name.startswith("write_"), node.pos)
            pending.extend(node.children)

    def stub(self):
        fake_bin = self.directory / "bin"
        fake_bin.mkdir(exist_ok=True)
        rscript = fake_bin / "Rscript"
        rscript.write_text(
            "#!/usr/bin/env python3\n"
            "import json, pathlib, sys\n"
            "with pathlib.Path('r_args.jsonl').open('a', encoding='utf-8') as log:\n"
            "    log.write(json.dumps(sys.argv[1:]) + '\\n')\n",
            encoding="utf-8",
        )
        rscript.chmod(0o755)
        return fake_bin

    def test_localized_files_reach_all_tasks_and_unresolved_uris_stop_each_task(self):
        fake_bin = self.stub()
        cases = {
            "PrepareResiduals": (
                adjustment_inputs("gs://input/beta", "gs://input/covs"),
                {"--methylation": "gs://input/beta", "--covariates": "gs://input/covs"},
                "prepare_residuals.R",
            ),
            "ScanNetwork": (
                scan_inputs("gs://adjusted/residuals", "signed"),
                {"--residuals": "gs://adjusted/residuals"},
                "scan_connectivity.R",
            ),
            "SummarizeScans": (
                report_inputs("gs://scans/signed", "gs://scans/unsigned"),
                {"--signed": "gs://scans/signed", "--unsigned": "gs://scans/unsigned"},
                "report_scan.R",
            ),
            "ClusterModules": (
                cluster_inputs("gs://adjusted/residuals", "gs://summary/tsv"),
                {"--residuals": "gs://adjusted/residuals"},
                "cluster_modules.R",
            ),
        }
        env = dict(os.environ, PATH=f"{fake_bin}:{os.environ['PATH']}")
        for task_name, (inputs, file_flags, script) in cases.items():
            with self.subTest(task=task_name):
                run_dir = self.directory / task_name
                run_dir.mkdir()
                inputs = inputs.copy()
                if task_name == "PrepareResiduals":
                    inputs["donor_id_column"] = "donor's $(touch SHELL_RAN)"
                uris = list(file_flags.values())
                if task_name == "ClusterModules":
                    uris.append(inputs["scan_table"])
                localized = {}
                for index, uri in enumerate(uris):
                    parent = run_dir / f"part {index}"
                    parent.mkdir()
                    path = parent / "file with 'quotes' and $(touch SHELL_RAN)"
                    path.touch()
                    localized[uri] = path

                args_path = run_dir / "r_args.jsonl"
                for uri in uris:
                    with self.subTest(uri=uri):
                        incomplete = {key: value for key, value in localized.items() if key != uri}
                        result = self.run_shell(render(task_name, run_dir, inputs, incomplete), run_dir, env)
                        self.assertNotEqual(result.returncode, 0, result.stdout)
                        self.assertIn("localization error", result.stderr.lower())
                        self.assertFalse(args_path.exists())

                result = self.run_shell(render(task_name, run_dir, inputs, localized), run_dir, env)
                self.assertEqual(result.returncode, 0, result.stderr)
                calls = [json.loads(line) for line in args_path.read_text(encoding="utf-8").splitlines()]
                self.assertEqual(len(calls), 1)
                args = calls[0]
                self.assertIn(f"/opt/wgcna/{script}", args)
                for flag, uri in file_flags.items():
                    self.assertEqual(args[args.index(flag) + 1], str(localized[uri]))
                if task_name == "PrepareResiduals":
                    self.assertEqual(args[args.index("--donor-id-column") + 1], inputs["donor_id_column"])
                    column_file = Path(args[args.index("--covariate-columns") + 1])
                    self.assertEqual(column_file.read_text().splitlines(), ["age", "batch"])
                    categorical_file = Path(args[args.index("--categorical-columns") + 1])
                    self.assertEqual(categorical_file.read_text().splitlines(), ["batch"])
                if task_name == "ScanNetwork":
                    self.assertNotIn("--threads", args)
                    for flag, expected in (
                        ("--block-size", "17"), ("--correlation", "pearson"), ("--network", "signed"),
                    ):
                        self.assertEqual(args[args.index(flag) + 1], expected)
                    self.assertEqual(float(args[args.index("--max-p-outliers") + 1]), 0.05)
                if task_name in ("ScanNetwork", "SummarizeScans"):
                    self.assertEqual(float(args[args.index("--fit-cutoff") + 1]), 0.8)
                self.assertFalse((run_dir / "SHELL_RAN").exists())

    def test_partial_clustering_setting_fails_before_adjustment(self):
        data = self.directory / "data.tsv"
        data.touch()
        inputs = adjustment_inputs("gs://input/beta", "gs://input/covs")
        inputs["cluster_settings_valid"] = False
        localized = {inputs["methylation"]: data, inputs["covariates"]: data}
        fake_bin = self.stub()
        env = dict(os.environ, PATH=f"{fake_bin}:{os.environ['PATH']}")
        result = self.run_shell(render("PrepareResiduals", self.directory, inputs, localized), self.directory, env)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Set both cluster_network", result.stderr)
        self.assertFalse((self.directory / "r_args.jsonl").exists())

    def test_generated_terra_inputs_match_workflow(self):
        prefix = "gs://workspace-bucket/wgcna-smoke"
        image = "ghcr.io/example/wgcna@sha256:" + "a" * 64
        write_inputs(self.directory, prefix, image)
        values = WDL.values_from_json(
            json.loads((self.directory / INPUTS_NAME).read_text(encoding="utf-8")),
            DOCUMENT.workflow.available_inputs,
            DOCUMENT.workflow.required_inputs,
            namespace=DOCUMENT.workflow.name,
        )
        self.assertEqual(values["methylation"].value, f"{prefix}/{BED_NAME}")
        self.assertEqual(values["covariates"].value, f"{prefix}/{COVARIATES_NAME}")
        self.assertEqual(values["docker_image"].value, image)

    @staticmethod
    def run_shell(command, directory, env=None):
        return subprocess.run(["bash", "-c", command], cwd=directory, env=env,
                              text=True, capture_output=True, timeout=180)

    def run_real_task(self, task_name, directory, inputs, localized, expected_status=0):
        directory.mkdir()
        command = render(task_name, directory, inputs, localized)
        if CONTAINER:
            result = subprocess.run(
                ["docker", "run", "--rm", "--user", f"{os.getuid()}:{os.getgid()}",
                 "-v", f"{self.directory}:{self.directory}", "-w", str(directory),
                 "--entrypoint", "bash", CONTAINER, "-c", command],
                text=True, capture_output=True, timeout=180,
            )
        else:
            command = re.sub(r"/opt/wgcna/([a-z_]+\.R)", lambda match: shlex.quote(str(ROOT / "scripts" / match[1])), command)
            result = self.run_shell(command, directory)
        self.assertEqual(result.returncode, expected_status, f"{task_name}\n{result.stdout}\n{result.stderr}")
        return result

    @unittest.skipUnless(RUN_R, "Set WGCNA_TEST_LOCAL_R=1 or WGCNA_TEST_IMAGE to run the R smoke test.")
    def test_synthetic_pipeline_through_single_module_job(self):
        donors, segments = write_fixture(self.directory)
        methylation = self.directory / BED_NAME
        covariates = self.directory / COVARIATES_NAME
        retained_donors = donors[:12] + donors[13:]
        retain_covariates(covariates, retained_donors)

        adjustment = self.directory / "adjustment"
        result = self.run_real_task(
            "PrepareResiduals", adjustment, adjustment_inputs("gs://input/beta", "gs://input/covs"),
            {"gs://input/beta": methylation, "gs://input/covs": covariates},
        )
        residuals = adjustment / "residuals.rds"
        self.assertGreater(residuals.stat().st_size, 0)
        self.assertIn("Retained 35 of 36 methylation donors and dropped 1 without a covariate row.", result.stderr)
        retention_qc = read_tsv(adjustment / "residualization_qc.tsv")
        self.assertEqual([row["phenotype_id"] for row in retention_qc], segments)
        for row in retention_qc:
            segment = row["phenotype_id"]
            missing = int(segment == segments[4])
            self.assertEqual(int(row["n_missing"]), missing, segment)
            self.assertEqual(int(row["n_observed"]), len(retained_donors) - missing, segment)

        adjusted_uri = "gs://adjusted/residuals"
        scan_tables = {}
        expected_rows = []
        for network in ("signed", "unsigned"):
            with self.subTest(network=network):
                scan = self.directory / network
                result = self.run_real_task("ScanNetwork", scan, scan_inputs(adjusted_uri, network),
                                            {adjusted_uri: residuals})
                self.assertRegex(result.stdout.lower(), rf"\b{network}\b")
                scan_tables[f"gs://scans/{network}"] = scan / f"{network}.tsv"
                rows = read_tsv(scan / f"{network}.tsv")
                self.assertEqual({row["network"] for row in rows}, {network})
                self.assertEqual([int(row["power"]) for row in rows], list(range(1, 31)))
                self.assertGreater(float(rows[0]["mean_k"]), float(rows[-1]["mean_k"]))
                self.assertTrue(math.isfinite(float(rows[0]["median_k_per_neighbor"])))
                expected_rows.extend(rows)

        report = self.directory / "report"
        self.run_real_task("SummarizeScans", report, report_inputs("gs://scans/signed", "gs://scans/unsigned"),
                           scan_tables)
        combined = read_tsv(report / "soft_threshold_scan.tsv")
        self.assertEqual(len(combined), len(expected_rows))
        for observed, expected in zip(combined, expected_rows):
            self.assertEqual(observed.keys(), expected.keys())
            for column, value in expected.items():
                if column in ("network", "power") or value == "NA":
                    self.assertEqual(observed[column], value)
                else:
                    self.assertTrue(math.isclose(float(observed[column]), float(value), rel_tol=1e-12,
                                                 abs_tol=1e-15), column)
        recommendations = read_tsv(report / "power_recommendations.tsv")
        self.assertCountEqual([row["network"] for row in recommendations], ["signed", "unsigned"])
        self.assertTrue(all(float(row["fit_cutoff"]) == 0.8 for row in recommendations))
        for name in ("soft_threshold_fit.png", "connectivity.png"):
            self.assertGreater((report / name).stat().st_size, 1000)

        cluster = self.directory / "cluster"
        self.run_real_task(
            "ClusterModules", cluster, cluster_inputs(adjusted_uri, "gs://summary/tsv"),
            {adjusted_uri: residuals, "gs://summary/tsv": report / "soft_threshold_scan.tsv"},
        )
        self.assertGreater((cluster / "wgcna_modules.rds").stat().st_size, 0)
        self.assertEqual([row["segment_id"] for row in read_tsv(cluster / "module_assignments.tsv")], segments)
        self.assertEqual([row["donor_id"] for row in read_tsv(cluster / "module_eigengenes.tsv")], retained_donors)

    @unittest.skipUnless(RUN_R, "Set WGCNA_TEST_LOCAL_R=1 or WGCNA_TEST_IMAGE to run the R smoke test.")
    def test_adjustment_fails_when_fewer_than_three_donors_match(self):
        donors, _ = write_fixture(self.directory)
        covariates = self.directory / COVARIATES_NAME
        retain_covariates(covariates, donors[:2])
        adjustment = self.directory / "adjustment"
        result = self.run_real_task(
            "PrepareResiduals", adjustment, adjustment_inputs("gs://input/beta", "gs://input/covs"),
            {"gs://input/beta": self.directory / BED_NAME, "gs://input/covs": covariates},
            expected_status=1,
        )
        self.assertIn("At least three methylation donors must match the covariate table.", result.stderr)
        self.assertFalse((adjustment / "residuals.rds").exists())


if __name__ == "__main__":
    unittest.main()
