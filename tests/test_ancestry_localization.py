#!/usr/bin/env python3
"""Check the WDL graph and run each rendered task command with simulated localization."""

import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import WDL


WDL_PATH = Path(__file__).resolve().parents[1] / "workflows/AncestryMethylationClock.wdl"
PREPARE = "PrepareClockSplits"
TRAIN = "TrainAncestryClock"
VALIDATE = "ValidateAncestryClocks"
FILE_FLAGS = {
    PREPARE: {
        "methylation_bed": "--bed",
        "covariates": "--covariates",
        "cell_fractions": "--cell-fractions",
    },
    TRAIN: {"training_data": "--training-data"},
    VALIDATE: {"heldout_data": "--heldout-data", "models": "--models-file"},
}


class LocalFiles(WDL.StdLib.Base):
    def _virtualize_filename(self, filename):
        return filename


class AncestryLocalizationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.document = WDL.load(str(WDL_PATH))
        cls.tasks = {task.name: task for task in cls.document.tasks}

    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)
        self.capture = self.directory / "args.json"
        stub = self.directory / "Rscript"
        stub.write_text(
            "#!/usr/bin/env python3\n"
            "import json, pathlib, sys\n"
            "pathlib.Path('args.json').write_text(json.dumps(sys.argv[1:]))\n",
            encoding="utf-8",
        )
        stub.chmod(0o755)

    def test_files_stay_typed_and_workflow_scope_never_writes_files(self):
        workflow = self.document.workflow
        self.assertEqual(self.document.wdl_version, "1.0")
        self.assertEqual(set(self.tasks), set(FILE_FLAGS))
        balance = workflow.available_inputs["balance_training"]
        self.assertIsInstance(balance.type, WDL.Type.Boolean)
        self.assertIs(balance.expr.literal.value, False)
        # Traverse declarations, call inputs, scatters, conditionals and outputs.
        pending = [workflow]
        calls = []
        while pending:
            node = pending.pop()
            if isinstance(node, WDL.Expr.Apply):
                self.assertFalse(node.function_name.startswith("write_"), node.pos)
            if isinstance(node, WDL.Tree.Call):
                calls.append((node.callee.name, node.scatter_depth))
            pending.extend(node.children)
        self.assertCountEqual(calls, [(PREPARE, 0), (TRAIN, 1), (VALIDATE, 0)])
        # Keep both scatter boundaries File-typed, including the array elements.
        for task, output in [(PREPARE, "training_sets"), (PREPARE, "heldout_data"), (TRAIN, "model")]:
            kind = next(o.type for o in self.tasks[task].outputs if o.name == output)
            if output == "training_sets":
                self.assertIsInstance(kind, WDL.Type.Array)
                kind = kind.item_type
            self.assertIsInstance(kind, WDL.Type.File)
            self.assertFalse(kind.optional)
        for task, flags in FILE_FLAGS.items():
            for scope in ([workflow, self.tasks[task]] if task == PREPARE else [self.tasks[task]]):
                for name in flags:
                    kind = scope.available_inputs[name].type
                    self.assertEqual(kind.optional, name == "cell_fractions")
                    if name == "models":
                        self.assertIsInstance(kind, WDL.Type.Array)
                        kind = kind.item_type
                        self.assertFalse(kind.optional)
                    self.assertIsInstance(kind, WDL.Type.File)

    def inputs(self, task, optional=True):
        inputs = {"docker_image": "example.invalid/clock:test"}
        localized = {}
        for name in FILE_FLAGS[task]:
            if name == "cell_fractions" and not optional:
                continue
            # Each scatter shard may produce a file with the same basename.
            names = ["one/model.rds", "two/model.rds"] if name == "models" else [name]
            uris = []
            for relative in names:
                uri = f"gs://fake-inputs/{relative}"
                local = self.directory / "files with 'quotes' and $(touch SHELL_RAN)" / relative
                local.parent.mkdir(parents=True, exist_ok=True)
                local.write_text("synthetic\n", encoding="utf-8")
                localized[uri] = str(local)
                uris.append(uri)
            inputs[name] = uris if name == "models" else uris[0]
        if task == PREPARE and optional:
            inputs.update(
                donor_column="donor's \"ID\" $(touch SHELL_RAN)",
                ancestries=["group A", "group B"],
                categorical_covariates=["sex at birth", "Caller's \"label\" $(touch SHELL_RAN)"],
                numeric_covariates=["RL median", "Coverage", "lab O'Brien"],
                balance_training=True,
            )
        if task == TRAIN and optional:
            inputs.update(max_segments=230)
        return inputs, localized

    def run_command(self, task, inputs, localized):
        self.capture.unlink(missing_ok=True)
        values = WDL.values_from_json(inputs, task.available_inputs)
        values = WDL.Value.rewrite_env_paths(values, lambda f: localized.get(f.value, f.value))
        stdlib = LocalFiles("1.0", str(self.directory))
        for declaration in [*task.inputs, *task.postinputs]:
            if declaration.name not in values:
                value = declaration.expr.eval(values, stdlib) if declaration.expr else WDL.Value.Null()
                values = values.bind(declaration.name, value)
        command = task.command.eval(values, stdlib).value
        result = subprocess.run(
            ["bash", "-c", command],
            cwd=self.directory,
            env=dict(os.environ, PATH=f"{self.directory}:{os.environ['PATH']}"),
            capture_output=True,
            text=True,
        )
        self.assertFalse((self.directory / "SHELL_RAN").exists())
        return result

    def arguments(self, name, inputs, localized):
        result = self.run_command(self.tasks[name], inputs, localized)
        self.assertEqual(result.returncode, 0, result.stderr)
        args = json.loads(self.capture.read_text(encoding="utf-8"))
        self.assertNotIn("gs://", " ".join(args))
        return args

    def check_list(self, args, flag, expected):
        self.assertEqual(args.count(flag), 1)
        path = self.directory / args[args.index(flag) + 1]
        self.assertEqual(path.read_text(encoding="utf-8").splitlines(), expected)

    def test_all_task_commands_use_literal_local_paths(self):
        for name in self.tasks:
            with self.subTest(task=name):
                inputs, localized = self.inputs(name)
                args = self.arguments(name, inputs, localized)
                for key, flag in FILE_FLAGS[name].items():
                    if key == "models":
                        self.check_list(args, flag, [localized[uri] for uri in inputs[key]])
                    else:
                        self.assertEqual(args.count(flag), 1)
                        self.assertEqual(args[args.index(flag) + 1], localized[inputs[key]])
                if name == PREPARE:
                    self.assertIn("--balance-training", args)
                    self.assertEqual(args[args.index("--donor-column") + 1], inputs["donor_column"])
                    self.check_list(args, "--ancestries-file", inputs["ancestries"])
                    self.check_list(args, "--categorical-file", inputs["categorical_covariates"])
                    self.check_list(args, "--numeric-file", inputs["numeric_covariates"])
                if name == TRAIN:
                    self.assertEqual(args[args.index("--max-segments") + 1], "230")

    def test_optional_arguments_are_absent_by_default(self):
        inputs, localized = self.inputs(PREPARE, optional=False)
        args = self.arguments(PREPARE, inputs, localized)
        for flag in ("--cell-fractions", "--cell-id-column", "--donor-column",
                     "--ancestries-file", "--numeric-file", "--balance-training"):
            self.assertNotIn(flag, args)
        inputs, localized = self.inputs(TRAIN, optional=False)
        self.assertNotIn("--max-segments", self.arguments(TRAIN, inputs, localized))

    def test_explicit_empty_covariate_arrays_reach_r_as_empty_files(self):
        inputs, localized = self.inputs(PREPARE, optional=False)
        inputs.update(numeric_covariates=[], categorical_covariates=[])
        args = self.arguments(PREPARE, inputs, localized)
        self.check_list(args, "--numeric-file", [])
        self.check_list(args, "--categorical-file", [])

    def test_each_unresolved_or_missing_input_fails_before_r(self):
        for name, task in self.tasks.items():
            inputs, localized = self.inputs(name)
            for uri in localized:
                for bad_path in (uri, str(self.directory / "missing")):
                    with self.subTest(task=name, uri=uri, bad_path=bad_path):
                        result = self.run_command(task, inputs, {**localized, uri: bad_path})
                        self.assertNotEqual(result.returncode, 0)
                        self.assertIn("localization error", result.stderr.lower())
                        self.assertFalse(self.capture.exists())


if __name__ == "__main__":
    unittest.main()
