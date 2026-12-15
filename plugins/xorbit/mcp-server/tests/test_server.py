import asyncio
import json
import os
import stat
import sys
import tempfile
import time
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parents[1]))

from mcp import Client  # noqa: E402

from xorbit_mcp import server as xorbit  # noqa: E402

FAKE_DISPATCHER = f"""#!{sys.executable}
import json, pathlib, sys, time
args = sys.argv[1:]
if args == ["commands"]:
    print("dock\\tdocking-simulation-run/scripts/docking_run.py")
    print("environment\\tmolecular-modeling-environment/scripts/molecular_modeling_environment.py")
    print("pdb2gmx\\ttool:gmx pdb2gmx")
    raise SystemExit(0)
if args[:2] == ["environment", "verify"]:
    out = pathlib.Path(args[args.index("--output-dir") + 1]); out.mkdir(parents=True, exist_ok=True)
    profile = args[args.index("--profile") + 1]
    (out / "environment_receipt.json").write_text(json.dumps({{"ready": True, "warnings": [], "profile": profile, "created_at": "now",
        "report": {{"tools": {{"vina": {{"available": True, "path": "/opt/conda/bin/vina", "version": "1.2.6"}}}}, "gpu": {{"returncode": 1}}, "runtime_image": {{"detected": True}}}}}}))
    raise SystemExit(0)
if "--sleep" in args:
    time.sleep(float(args[args.index("--sleep") + 1]))
if "--echo-stdin" in args:
    print("stdin=" + sys.stdin.read())
if "--fail" in args:
    print("planned failure", file=sys.stderr)
    raise SystemExit(7)
pathlib.Path("argv.json").write_text(json.dumps(args))
print("ran " + " ".join(args))
"""


class ServerTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        root = Path(self.tmp.name)
        self.work = root / "work"
        self.work.mkdir()
        dispatcher = root / "xorbit"
        dispatcher.write_text(FAKE_DISPATCHER)
        dispatcher.chmod(dispatcher.stat().st_mode | stat.S_IXUSR)
        skills = root / "skills"
        (skills / "docking-simulation-run").mkdir(parents=True)
        (skills / "docking-simulation-run" / "SKILL.md").write_text("---\nname: docking-simulation-run\ndescription: >-\n  Prepare and execute docking,\n  writing poses.\n---\n\n# Docking\n")
        image = root / "image.json"
        image.write_text(json.dumps({"artifact_type": "xorbit_runtime_image", "name": "xorbit-cpu", "version": "0.3.0"}))
        self.environment = {"XORBIT_WORKSPACE": str(self.work), "XORBIT_DISPATCHER": str(dispatcher), "XORBIT_SKILLS_DIR": str(skills), "XORBIT_IMAGE_METADATA": str(image)}
        self.saved = {key: os.environ.get(key) for key in (*self.environment, "XORBIT_VARIANT")}
        os.environ.update(self.environment)
        os.environ.pop("XORBIT_VARIANT", None)

    def tearDown(self):
        for key, value in self.saved.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value
        self.tmp.cleanup()

    def call(self, name, arguments=None):
        async def run():
            async with Client(xorbit.server) as client:
                return await client.call_tool(name, arguments or {})

        return asyncio.run(run())

    def value(self, name, arguments=None):
        result = self.call(name, arguments)
        self.assertFalse(result.is_error, result.content)
        structured = result.structured_content
        return structured["result"] if isinstance(structured, dict) and set(structured) == {"result"} else structured

    def error(self, name, arguments=None):
        result = self.call(name, arguments)
        self.assertTrue(result.is_error, result.structured_content)
        return result.content[0].text

    def test_tools_are_listed_with_read_only_hints(self):
        async def run():
            async with Client(xorbit.server) as client:
                return await client.list_tools()

        tools = {tool.name: tool for tool in asyncio.run(run()).tools}
        self.assertEqual(set(tools), {"image_info", "environment_verify", "list_skills", "read_skill", "command_help", "run_command", "job_status", "list_jobs", "cancel_job", "list_files", "read_text_file", "write_text_file", "list_commands"})
        self.assertTrue(tools["read_skill"].annotations.read_only_hint)
        self.assertFalse(tools["run_command"].annotations.read_only_hint)

    def test_image_info_reports_metadata_and_profile(self):
        info = self.value("image_info")
        self.assertEqual(info["image"]["name"], "xorbit-cpu")
        self.assertEqual(info["profile"], "cpu-fallback")
        os.environ["XORBIT_VARIANT"] = "gpu"
        self.assertEqual(self.value("image_info")["profile"], "container-gpu")

    def test_environment_verify_summarizes_the_receipt(self):
        summary = self.value("environment_verify", {"profile": "cpu-fallback"})
        self.assertTrue(summary["ready"])
        self.assertEqual(summary["receipt_path"], "environment/environment_receipt.json")
        self.assertEqual(summary["tools"]["vina"]["version"], "1.2.6")
        self.assertFalse(summary["gpu_visible"])
        self.assertIn("outside the project folder", self.error("environment_verify", {"profile": "cpu-fallback", "output_dir": "../elsewhere"}))

    def test_skills_are_listed_and_readable(self):
        skills = self.value("list_skills")
        self.assertEqual(skills, [{"skill": "docking-simulation-run", "commands": "dock", "description": "Prepare and execute docking, writing poses."}])
        self.assertIn("# Docking", self.value("read_skill", {"skill": "docking-simulation-run"}))
        self.assertIn("Unknown skill", self.error("read_skill", {"skill": "nope"}))
        self.assertIn("lowercase", self.error("read_skill", {"skill": "../../etc"}))

    def test_run_command_passes_arguments_as_a_list_and_reports_failures(self):
        result = self.value("run_command", {"command": "dock", "args": ["run", "--center", "1,2,3; rm -rf /"]})
        self.assertTrue(result["succeeded"])
        self.assertEqual(json.loads((self.work / "argv.json").read_text()), ["dock", "run", "--center", "1,2,3; rm -rf /"])
        failed = self.value("run_command", {"command": "dock", "args": ["--fail"]})
        self.assertEqual((failed["exit_code"], failed["succeeded"]), (7, False))
        self.assertIn("planned failure", failed["stderr"])
        self.assertIn("Unknown command 'shell'", self.error("run_command", {"command": "shell", "args": []}))
        answered = self.value("run_command", {"command": "pdb2gmx", "args": ["--echo-stdin"], "stdin": "1\n0\n"})
        self.assertIn("stdin=1\n0\n", answered["stdout"])
        self.assertIn("stdin=\n", self.value("run_command", {"command": "dock", "args": ["--echo-stdin"]})["stdout"])
        self.assertIn("foreground", self.error("run_command", {"command": "dock", "args": [], "background": True, "stdin": "x"}))

    def test_every_run_leaves_a_line_in_the_command_log(self):
        """A pass-through tool writes no receipt of its own, so the log is the record."""
        self.value("run_command", {"command": "pdb2gmx", "args": ["--echo-stdin"], "stdin": "1\n0\n"})
        self.value("run_command", {"command": "dock", "args": ["--fail"]})
        job = self.value("run_command", {"command": "dock", "args": ["--sleep", "0.1"], "background": True})
        log = self.work / ".xorbit" / "command-log.jsonl"
        entries = [json.loads(line) for line in log.read_text().splitlines()]
        self.assertEqual([entry["command"] for entry in entries], ["pdb2gmx", "dock", "dock"])
        self.assertEqual(entries[0]["argv"][-1], "--echo-stdin")
        self.assertIn("pdb2gmx", entries[0]["argv"])
        self.assertEqual(entries[0]["stdin"], "1\n0\n")
        self.assertEqual(entries[1]["exit_code"], 7)
        self.assertEqual(entries[2]["job_id"], job["job_id"])
        self.assertTrue(all(entry["at"] for entry in entries))

    def test_commands_are_listed_with_their_kind(self):
        listed = {item["command"]: item for item in self.value("list_commands")}
        self.assertEqual(listed["pdb2gmx"], {"command": "pdb2gmx", "kind": "preparation tool", "runs": "gmx pdb2gmx"})
        self.assertEqual(listed["dock"]["kind"], "skill script")
        self.assertIn("background=true", self.error("run_command", {"command": "dock", "args": ["--sleep", "5"], "timeout_seconds": 1}))

    def wait_for(self, job_id, states):
        for _ in range(100):
            status = self.value("job_status", {"job_id": job_id})
            if status["state"] in states:
                return status
            time.sleep(0.1)
        self.fail(f"job stayed {status['state']}")

    def test_background_jobs_record_their_result_on_disk(self):
        job = self.value("run_command", {"command": "dock", "args": ["run", "--sleep", "0.3"], "background": True})
        self.assertEqual(job["state"], "running")
        done = self.wait_for(job["job_id"], {"succeeded"})
        self.assertEqual(done["exit_code"], 0)
        self.assertIn("ran dock run", done["stdout"])
        failed = self.value("run_command", {"command": "dock", "args": ["--fail"], "background": True})
        self.assertEqual(self.wait_for(failed["job_id"], {"failed"})["exit_code"], 7)
        self.assertEqual({item["job_id"] for item in self.value("list_jobs")}, {job["job_id"], failed["job_id"]})
        self.assertIn("Not a job id", self.error("job_status", {"job_id": "../x"}))

    def test_cancel_stops_a_running_job(self):
        job = self.value("run_command", {"command": "dock", "args": ["--sleep", "30"], "background": True})
        cancelled = self.value("cancel_job", {"job_id": job["job_id"]})
        self.assertEqual(cancelled["state"], "cancelled")
        self.assertEqual(self.wait_for(job["job_id"], {"cancelled"})["state"], "cancelled")
        self.assertFalse((self.work / "argv.json").exists())

    def test_file_tools_stay_inside_the_project_folder(self):
        written = self.value("write_text_file", {"path": "md/em.mdp", "content": "integrator = steep\n"})
        self.assertEqual(written, {"path": "md/em.mdp", "bytes": 19})
        self.assertEqual(self.value("read_text_file", {"path": "md/em.mdp"}), "integrator = steep\n")
        self.assertIn("already exists", self.error("write_text_file", {"path": "md/em.mdp", "content": "x"}))
        self.value("write_text_file", {"path": "md/em.mdp", "content": "x", "overwrite": True})
        self.assertEqual(self.value("list_files", {"path": "md"}), [{"name": "em.mdp", "type": "file", "bytes": 1}])
        for tool, arguments in (("read_text_file", {"path": "../../etc/passwd"}), ("write_text_file", {"path": "/tmp/outside.txt", "content": "x"}), ("list_files", {"path": ".."})):
            self.assertIn("outside the project folder", self.error(tool, arguments))


if __name__ == "__main__":
    unittest.main()
