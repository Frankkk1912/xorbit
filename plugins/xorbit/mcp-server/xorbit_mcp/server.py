"""MCP server for the XORBIT runtime image.

The server runs inside the image and exposes the same audited commands that
the `xorbit` dispatcher offers on the command line. It never builds shell
strings and never calls a skill script directly: every run goes through the
dispatcher with an argument list, in the mounted project folder.
"""
from __future__ import annotations

import datetime as dt
import json
import os
import re
import signal
import subprocess
import uuid
from pathlib import Path
from typing import Any, Literal

from mcp.server import MCPServer
from mcp.server.mcpserver.exceptions import ToolError
from mcp.types import ToolAnnotations

Profile = Literal["cpu-fallback", "container-gpu"]

OUTPUT_TAIL_CHARS = 6000
MAX_READ_BYTES = 200_000
JOB_ID = re.compile(r"[0-9]{8}T[0-9]{6}Z-[0-9a-f]{8}")

INSTRUCTIONS = """\
XORBIT runs auditable molecular docking and molecular dynamics inside this container.
All paths are relative to the mounted project folder.

Work in this order:
1. `image_info` shows which image and tool locks you are running on.
2. `environment_verify` writes the environment receipt. Docking and MD refuse to run without a ready receipt.
3. `list_skills` and `read_skill` give the workflow rules for each step. Read the skill before running its command.
4. `list_commands` names every command. `command_help` shows the exact options. `run_command` runs one command; use `background=true` for long runs and poll `job_status`.

Rules that the commands enforce and that you must not work around:
- Plans (`plan-*`) are written first and reviewed by the user before the matching execution step.
- A missing tool or a failed check is a stop, never a reason to change the backend or the scientific parameters.
- Docking scores are ranking outputs, not binding affinities.
- The receptor is prepared through `receptor-prep` before docking, and its receipt is passed to `dock run`.
  Which chains, waters and cofactors were kept, and at what pH it was protonated, are decisions for the user,
  not defaults for you to assume.
- One docking seed and one MD trajectory say nothing about reproducibility. Use `dock run --replicates` and
  report `md-analyze convergence`; never describe a run as converged when the report says no drift was detected.
- Background jobs stop when this container stops. Tell the user before starting a long MD run.
"""

server = MCPServer(
    "xorbit",
    title="XORBIT",
    description="Auditable molecular docking and molecular dynamics in the XORBIT runtime image.",
    instructions=INSTRUCTIONS,
)

READ_ONLY = ToolAnnotations(read_only_hint=True, open_world_hint=False)
WRITES_FILES = ToolAnnotations(read_only_hint=False, destructive_hint=False, open_world_hint=False)


def workspace() -> Path:
    return Path(os.environ.get("XORBIT_WORKSPACE", "/work")).resolve()


def dispatcher() -> str:
    return os.environ.get("XORBIT_DISPATCHER", "/opt/xorbit/bin/xorbit")


def skills_dir() -> Path:
    return Path(os.environ.get("XORBIT_SKILLS_DIR", "/opt/xorbit/plugin/skills"))


def jobs_dir() -> Path:
    return workspace() / ".xorbit" / "jobs"


def now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat()


def tail(text: str) -> str:
    return text if len(text) <= OUTPUT_TAIL_CHARS else "[... earlier output cut ...]\n" + text[-OUTPUT_TAIL_CHARS:]


def inside_workspace(path: str) -> Path:
    """Resolve a project-relative path and refuse anything outside the project folder."""
    root = workspace()
    candidate = (root / path).resolve()
    if candidate != root and root not in candidate.parents:
        raise ToolError(f"Path is outside the project folder: {path}")
    return candidate


def commands() -> dict[str, str]:
    """Ask the dispatcher which commands exist, so there is one list, not two."""
    try:
        result = subprocess.run([dispatcher(), "commands"], text=True, capture_output=True, timeout=30, check=True)
    except (OSError, subprocess.SubprocessError) as exc:
        raise ToolError(f"Cannot list XORBIT commands: {exc}") from exc
    table = {}
    for line in result.stdout.splitlines():
        name, _, script = line.partition("\t")
        if name and script:
            table[name] = script
    return table


def checked_command(command: str, args: list[str]) -> list[str]:
    table = commands()
    if command not in table:
        raise ToolError(f"Unknown command '{command}'. Available: {', '.join(sorted(table))}")
    if any(not isinstance(arg, str) or "\x00" in arg for arg in args):
        raise ToolError("Arguments must be plain strings.")
    return [dispatcher(), command, *args]


@server.tool(annotations=READ_ONLY)
def image_info() -> dict[str, Any]:
    """Identify the runtime image: name, version, Git revision and lock file hashes.

    Also returns the profile to use for every command in this image.
    """
    location = os.environ.get("XORBIT_IMAGE_METADATA", "/opt/xorbit/image.json")
    try:
        metadata = json.loads(Path(location).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ToolError(f"Runtime image metadata is unavailable: {exc}") from exc
    profile = "container-gpu" if os.environ.get("XORBIT_VARIANT") == "gpu" else "cpu-fallback"
    return {"image": metadata, "profile": profile, "project_folder": str(workspace())}


@server.tool(annotations=WRITES_FILES)
def environment_verify(profile: Profile, output_dir: str = "environment") -> dict[str, Any]:
    """Audit the tools and write `environment_receipt.json`; docking and MD need it to be ready.

    Use the profile that `image_info` reports. The receipt is valid for seven days.
    """
    target = inside_workspace(output_dir)
    result = subprocess.run(
        [dispatcher(), "environment", "verify", "--profile", profile, "--output-dir", str(target)],
        cwd=workspace(), text=True, capture_output=True, check=False,
    )
    receipt_path = target / "environment_receipt.json"
    if result.returncode != 0 or not receipt_path.is_file():
        raise ToolError(f"Environment verification failed (exit {result.returncode}): {tail(result.stderr or result.stdout)}")
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    report = receipt.get("report", {})
    return {
        "ready": receipt.get("ready"),
        "warnings": receipt.get("warnings", []),
        "profile": receipt.get("profile"),
        "receipt_path": str(receipt_path.relative_to(workspace())),
        "created_at": receipt.get("created_at"),
        "tools": {name: {"available": tool.get("available"), "path": tool.get("path"), "version": tool.get("version")} for name, tool in report.get("tools", {}).items()},
        "gpu_visible": report.get("gpu", {}).get("returncode") == 0,
        "runtime_image": report.get("runtime_image"),
    }


def skill_description(text: str) -> str:
    """Read the `description:` of a SKILL.md front matter, plain or folded over several lines."""
    lines = text.splitlines()
    for index, line in enumerate(lines):
        if not line.startswith("description:"):
            continue
        value = line.split(":", 1)[1].strip()
        if value not in ("", ">", ">-", "|", "|-"):
            return value.strip("\"'")
        folded = []
        for following in lines[index + 1:]:
            if not following.startswith((" ", "\t")):
                break
            folded.append(following.strip())
        return " ".join(folded)
    return ""


@server.tool(annotations=READ_ONLY)
def list_skills() -> list[dict[str, str]]:
    """List the workflow skills (one per step) and the command that belongs to each."""
    by_skill: dict[str, list[str]] = {}
    for name, script in commands().items():
        if not script.startswith("tool:"):
            by_skill.setdefault(script.split("/", 1)[0], []).append(name)
    skills = []
    for path in sorted(skills_dir().glob("*/SKILL.md")):
        skills.append({"skill": path.parent.name, "commands": ", ".join(sorted(by_skill.get(path.parent.name, []))), "description": skill_description(path.read_text(encoding="utf-8"))})
    return skills


@server.tool(annotations=READ_ONLY)
def list_commands() -> list[dict[str, str]]:
    """List every command `run_command` accepts and what it runs.

    Most commands are audited skill scripts. `obabel` and `pdb2gmx` are preparation tools passed
    through unchanged, for the steps the skills ask the user to review and run by hand.
    """
    return [
        {"command": name, "kind": "preparation tool" if target.startswith("tool:") else "skill script", "runs": target.removeprefix("tool:")}
        for name, target in sorted(commands().items())
    ]


@server.tool(annotations=READ_ONLY)
def read_skill(skill: str) -> str:
    """Return one skill's full instructions. Read them before running that step.

    Inside this image, replace `uv run scripts/<file>.py` in the examples with `run_command`.
    """
    if not re.fullmatch(r"[a-z0-9-]+", skill):
        raise ToolError("Skill names contain only lowercase letters, digits and hyphens.")
    path = skills_dir() / skill / "SKILL.md"
    if not path.is_file():
        raise ToolError(f"Unknown skill '{skill}'. Call list_skills.")
    return path.read_text(encoding="utf-8")


@server.tool(annotations=READ_ONLY)
def command_help(command: str, subcommand: str | None = None) -> str:
    """Show the options of a command, or of one of its subcommands (for example `dock`, `run`)."""
    argv = checked_command(command, [subcommand, "--help"] if subcommand else ["--help"])
    result = subprocess.run(argv, cwd=workspace(), text=True, capture_output=True, timeout=120, check=False)
    return tail(result.stdout or result.stderr)


@server.tool(annotations=WRITES_FILES)
def run_command(command: str, args: list[str], background: bool = False, timeout_seconds: int = 900, stdin: str | None = None) -> dict[str, Any]:
    """Run one XORBIT command in the project folder.

    `command` is a name from `list_commands` (for example `dock`, `handoff`, `md-run`) and `args` are its
    options exactly as `command_help` shows them, one list item per word. Nothing is passed through a shell.
    Set `background=true` for runs that can take more than a few minutes (docking large boxes, MD stages);
    the result then carries a `job_id` for `job_status`. Background jobs stop when this container stops.
    `stdin` is text for a tool that asks questions, such as the terminus choices of `pdb2gmx -ter`.
    """
    argv = checked_command(command, args)
    if background:
        if stdin is not None:
            raise ToolError("stdin is only supported for foreground runs.")
        return start_job(command, argv)
    if not 1 <= timeout_seconds <= 3600:
        raise ToolError("timeout_seconds must be between 1 and 3600; use background=true for longer runs.")
    try:
        result = subprocess.run(argv, cwd=workspace(), text=True, capture_output=True, timeout=timeout_seconds, check=False, **({"input": stdin} if stdin is not None else {"stdin": subprocess.DEVNULL}))
    except subprocess.TimeoutExpired as exc:
        record_command(command, argv, stdin=stdin, outcome={"state": "timed_out", "timeout_seconds": timeout_seconds})
        raise ToolError(f"'{command}' did not finish in {timeout_seconds} s and was stopped. Run it again with background=true.") from exc
    record_command(command, argv, stdin=stdin, outcome={"state": "completed", "exit_code": result.returncode})
    return {"exit_code": result.returncode, "succeeded": result.returncode == 0, "stdout": tail(result.stdout), "stderr": tail(result.stderr)}


def record_command(command: str, argv: list[str], *, stdin: str | None, outcome: dict[str, Any]) -> None:
    """Append one line to `.xorbit/command-log.jsonl`.

    Skill scripts write their own receipts, but a pass-through tool such as
    `obabel` or `pdb2gmx` leaves nothing behind. This log is what was run in
    this project folder, in order, whoever ran it.
    """
    entry = {"at": now(), "command": command, "argv": argv, "stdin": stdin, **outcome}
    try:
        log = jobs_dir().parent / "command-log.jsonl"
        log.parent.mkdir(parents=True, exist_ok=True)
        with log.open("a", encoding="utf-8") as handle:
            handle.write(json.dumps(entry) + "\n")
    except OSError:
        pass  # A command that ran must not fail because its log could not be written.


def start_job(command: str, argv: list[str]) -> dict[str, Any]:
    job_id = f"{dt.datetime.now(dt.timezone.utc):%Y%m%dT%H%M%SZ}-{uuid.uuid4().hex[:8]}"
    folder = jobs_dir() / job_id
    folder.mkdir(parents=True)
    # The wrapper records the exit code on disk, so the result survives this server.
    wrapper = ["/bin/sh", "-c", '"$@"; echo $? > "$0"', str(folder / "exit_code"), *argv]
    with (folder / "stdout.log").open("w") as out, (folder / "stderr.log").open("w") as err:
        process = subprocess.Popen(wrapper, cwd=workspace(), stdout=out, stderr=err, stdin=subprocess.DEVNULL, start_new_session=True)
    record = {"job_id": job_id, "command": command, "argv": argv[1:], "pid": process.pid, "started_at": now()}
    (folder / "job.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    record_command(command, argv, stdin=None, outcome={"state": "started", "job_id": job_id})
    return {**record, "state": "running", "logs": str(folder.relative_to(workspace()))}


def job_folder(job_id: str) -> Path:
    if not JOB_ID.fullmatch(job_id):
        raise ToolError("Not a job id.")
    folder = jobs_dir() / job_id
    if not (folder / "job.json").is_file():
        raise ToolError(f"Unknown job '{job_id}'. Call list_jobs.")
    return folder


def process_alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except (OSError, TypeError):
        return False
    try:
        # A finished child that nobody waited for still answers signal 0.
        return Path(f"/proc/{pid}/stat").read_text().split(") ", 1)[1][0] != "Z"
    except (OSError, IndexError):
        return True


def describe_job(folder: Path) -> dict[str, Any]:
    record = json.loads((folder / "job.json").read_text(encoding="utf-8"))
    exit_file = folder / "exit_code"
    if exit_file.is_file() and exit_file.read_text().strip():
        code = int(exit_file.read_text().strip())
        record.update({"state": "succeeded" if code == 0 else "failed", "exit_code": code})
    elif record.get("cancelled_at"):
        record["state"] = "cancelled"
    elif process_alive(record.get("pid")):
        record["state"] = "running"
    else:
        record["state"] = "lost"
        record["note"] = "The process is gone and left no exit code, usually because the container was restarted."
    record["logs"] = str(folder.relative_to(workspace()))
    return record


@server.tool(annotations=READ_ONLY)
def job_status(job_id: str) -> dict[str, Any]:
    """Report a background job: running, succeeded, failed, cancelled or lost, with the end of its output."""
    folder = job_folder(job_id)
    record = describe_job(folder)
    record["stdout"] = tail((folder / "stdout.log").read_text(errors="replace"))
    record["stderr"] = tail((folder / "stderr.log").read_text(errors="replace"))
    return record


@server.tool(annotations=READ_ONLY)
def list_jobs() -> list[dict[str, Any]]:
    """List the background jobs started in this project folder, newest first."""
    if not jobs_dir().is_dir():
        return []
    return [describe_job(folder) for folder in sorted(jobs_dir().iterdir(), reverse=True) if (folder / "job.json").is_file()]


@server.tool(annotations=ToolAnnotations(read_only_hint=False, destructive_hint=True, open_world_hint=False))
def cancel_job(job_id: str) -> dict[str, Any]:
    """Stop a running background job. Files it already wrote are kept."""
    folder = job_folder(job_id)
    record = describe_job(folder)
    if record["state"] != "running":
        return record
    try:
        os.killpg(record["pid"], signal.SIGTERM)
    except OSError as exc:
        raise ToolError(f"Could not stop job {job_id}: {exc}") from exc
    stored = json.loads((folder / "job.json").read_text(encoding="utf-8"))
    stored["cancelled_at"] = now()
    (folder / "job.json").write_text(json.dumps(stored, indent=2) + "\n", encoding="utf-8")
    return describe_job(folder)


@server.tool(annotations=READ_ONLY)
def list_files(path: str = ".") -> list[dict[str, Any]]:
    """List one folder of the project (not recursive)."""
    folder = inside_workspace(path)
    if not folder.is_dir():
        raise ToolError(f"Not a folder: {path}")
    entries = []
    for item in sorted(folder.iterdir()):
        entries.append({"name": item.name, "type": "folder" if item.is_dir() else "file", "bytes": item.stat().st_size if item.is_file() else None})
    return entries


@server.tool(annotations=READ_ONLY)
def read_text_file(path: str) -> str:
    """Read a text file from the project folder, such as a receipt, manifest, report or log."""
    target = inside_workspace(path)
    if not target.is_file():
        raise ToolError(f"Not a file: {path}")
    if target.stat().st_size > MAX_READ_BYTES:
        with target.open("rb") as handle:
            handle.seek(-MAX_READ_BYTES, os.SEEK_END)
            return "[... file is large; showing its end ...]\n" + handle.read().decode("utf-8", errors="replace")
    return target.read_text(encoding="utf-8", errors="replace")


@server.tool(annotations=ToolAnnotations(read_only_hint=False, destructive_hint=True, open_world_hint=False))
def write_text_file(path: str, content: str, overwrite: bool = False) -> dict[str, Any]:
    """Write a small text input into the project folder, such as an MDP file or a decision note.

    Refuses to replace an existing file unless `overwrite=true`. Never use this to edit a receipt,
    manifest or plan that a command wrote: those are hash-bound and the next step will reject them.
    """
    target = inside_workspace(path)
    if target.exists() and not overwrite:
        raise ToolError(f"{path} already exists. Pass overwrite=true only if the user agreed to replace it.")
    if target.is_dir():
        raise ToolError(f"{path} is a folder.")
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(content, encoding="utf-8")
    return {"path": str(target.relative_to(workspace())), "bytes": target.stat().st_size}


def main() -> None:
    server.run("stdio")


if __name__ == "__main__":
    main()
