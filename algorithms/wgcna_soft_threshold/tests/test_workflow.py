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
        "block_size": 17, "correlation": "pearson", "max_p_outliers": 0.05, "fit_cutoff": 0.8,
        "run_clustering": True, "cluster_network": "signed", "cluster_power": 14,
        "docker_image": "test", "memory_gb": 4, "disk_gb": 10,
    }


def scan_inputs(residuals, block_index):
    return {
        "residuals": residuals, "block_index": block_index, "block_size": 17, "correlation": "pearson",
        "max_p_outliers": 0.05, "docker_image": "test", "cpu": 1, "memory_gb": 4, "disk_gb": 10,
    }


def summary_inputs(shards):
    return {"connectivity_shards": shards, "fit_cutoff": 0.8, "docker_image": "test", "memory_gb": 4, "disk_gb": 10}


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
            (TASKS["AdjustMethylation"], ("methylation", "covariates")),
            (TASKS["ScanConnectivity"], ("residuals",)),
            (TASKS["ClusterModules"], ("residuals", "scan_table")),
        ):
            for name in names:
                self.assertIsInstance(node.available_inputs[name].type, WDL.Type.File)
        summary_type = TASKS["SummarizeScan"].available_inputs["connectivity_shards"].type
        self.assertIsInstance(summary_type, WDL.Type.Array)
        self.assertIsInstance(summary_type.item_type, WDL.Type.File)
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
            "pathlib.Path('r_args.json').write_text(json.dumps(sys.argv[1:]))\n",
            encoding="utf-8",
        )
        rscript.chmod(0o755)
        return fake_bin

    def test_localized_files_reach_all_tasks_and_unresolved_uris_stop_each_task(self):
        fake_bin = self.stub()
        cases = {
            "AdjustMethylation": (adjustment_inputs("gs://input/beta", "gs://input/covs"),
                                  {"--methylation": "gs://input/beta", "--covariates": "gs://input/covs"}),
            "ScanConnectivity": (scan_inputs("gs://adjusted/residuals", 3), {"--residuals": "gs://adjusted/residuals"}),
            "SummarizeScan": (summary_inputs(["gs://scan/0/rds", "gs://scan/1/rds"]), {}),
            "ClusterModules": (cluster_inputs("gs://adjusted/residuals", "gs://summary/tsv"),
                               {"--residuals": "gs://adjusted/residuals"}),
        }
        env = dict(os.environ, PATH=f"{fake_bin}:{os.environ['PATH']}")
        for task_name, (inputs, file_flags) in cases.items():
            with self.subTest(task=task_name):
                run_dir = self.directory / task_name
                run_dir.mkdir()
                inputs = inputs.copy()
                if task_name == "AdjustMethylation":
                    inputs["donor_id_column"] = "donor's $(touch SHELL_RAN)"
                uris = list(file_flags.values())
                if task_name == "SummarizeScan":
                    uris = inputs["connectivity_shards"]
                if task_name == "ClusterModules":
                    uris.append(inputs["scan_table"])
                localized = {}
                for index, uri in enumerate(uris):
                    parent = run_dir / f"part {index}"
                    parent.mkdir()
                    path = parent / "file with 'quotes' and $(touch SHELL_RAN)"
                    path.touch()
                    localized[uri] = path

                args_path = run_dir / "r_args.json"
                for uri in uris:
                    with self.subTest(uri=uri):
                        incomplete = {key: value for key, value in localized.items() if key != uri}
                        result = self.run_shell(render(task_name, run_dir, inputs, incomplete), run_dir, env)
                        self.assertNotEqual(result.returncode, 0, result.stdout)
                        self.assertIn("localization error", result.stderr.lower())
                        self.assertFalse(args_path.exists())

                result = self.run_shell(render(task_name, run_dir, inputs, localized), run_dir, env)
                self.assertEqual(result.returncode, 0, result.stderr)
                args = json.loads(args_path.read_text(encoding="utf-8"))
                for flag, uri in file_flags.items():
                    self.assertEqual(args[args.index(flag) + 1], str(localized[uri]))
                if task_name == "AdjustMethylation":
                    self.assertEqual(args[args.index("--donor-id-column") + 1], inputs["donor_id_column"])
                    column_file = Path(args[args.index("--covariate-columns") + 1])
                    self.assertEqual(column_file.read_text().splitlines(), ["age", "batch"])
                if task_name == "SummarizeScan":
                    paths = (run_dir / "shard_paths.txt").read_text().splitlines()
                    self.assertEqual(paths, [str(localized[uri]) for uri in uris])
                self.assertFalse((run_dir / "SHELL_RAN").exists())

    def test_partial_clustering_setting_fails_before_adjustment(self):
        data = self.directory / "data.tsv"
        data.touch()
        inputs = adjustment_inputs("gs://input/beta", "gs://input/covs")
        inputs["cluster_power"] = 0
        localized = {inputs["methylation"]: data, inputs["covariates"]: data}
        fake_bin = self.stub()
        env = dict(os.environ, PATH=f"{fake_bin}:{os.environ['PATH']}")
        result = self.run_shell(render("AdjustMethylation", self.directory, inputs, localized), self.directory, env)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Set both cluster_network", result.stderr)
        self.assertFalse((self.directory / "r_args.json").exists())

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

    def run_real_task(self, task_name, directory, inputs, localized):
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
        self.assertEqual(result.returncode, 0, f"{task_name}\n{result.stdout}\n{result.stderr}")
        return result

    @unittest.skipUnless(RUN_R, "Set WGCNA_TEST_LOCAL_R=1 or WGCNA_TEST_IMAGE to run the R smoke test.")
    def test_synthetic_pipeline_through_single_module_job(self):
        donors, segments = write_fixture(self.directory)
        methylation = self.directory / BED_NAME
        covariates = self.directory / COVARIATES_NAME

        adjusted = self.directory / "adjust"
        self.run_real_task("AdjustMethylation", adjusted, adjustment_inputs("gs://input/beta", "gs://input/covs"),
                           {"gs://input/beta": methylation, "gs://input/covs": covariates})
        self.assertEqual(len(read_tsv(adjusted / "residualization_qc.tsv")), len(segments))
        self.assertEqual(int((adjusted / "block_count.txt").read_text()), 3)
        shards = {}
        for index in range(3):
            scan = self.directory / f"scan_{index}"
            self.run_real_task("ScanConnectivity", scan, scan_inputs("gs://adjusted/residuals", index),
                               {"gs://adjusted/residuals": adjusted / "residuals.rds"})
            shards[f"gs://scan/{index}/connectivity.rds"] = scan / "connectivity.rds"
        summary = self.directory / "summary"
        result = self.run_real_task("SummarizeScan", summary, summary_inputs(list(shards)), shards)
        self.assertIn("signed", result.stdout.lower())
        self.assertIn("unsigned", result.stdout.lower())
        for network in ("signed", "unsigned"):
            rows = read_tsv(summary / f"{network}.tsv")
            self.assertEqual([int(row["power"]) for row in rows], list(range(1, 31)))
            self.assertGreater(float(rows[0]["mean_k"]), float(rows[-1]["mean_k"]))
            self.assertTrue(math.isfinite(float(rows[0]["median_k_per_neighbor"])))
        self.assertEqual(len(read_tsv(summary / "soft_threshold_scan.tsv")), 60)
        for name in ("soft_threshold_fit.png", "connectivity.png"):
            self.assertGreater((summary / name).stat().st_size, 1000)

        cluster = self.directory / "cluster"
        self.run_real_task("ClusterModules", cluster, cluster_inputs("gs://adjusted/residuals", "gs://summary/tsv"),
                           {"gs://adjusted/residuals": adjusted / "residuals.rds", "gs://summary/tsv": summary / "soft_threshold_scan.tsv"})
        self.assertGreater((cluster / "wgcna_modules.rds").stat().st_size, 0)
        self.assertEqual([row["segment_id"] for row in read_tsv(cluster / "module_assignments.tsv")], segments)
        self.assertEqual([row["donor_id"] for row in read_tsv(cluster / "module_eigengenes.tsv")], donors)


if __name__ == "__main__":
    unittest.main()
