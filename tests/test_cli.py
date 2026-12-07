import csv
import os.path
import pathlib
import subprocess
import tempfile

from ccbr_tools.shell import shell_run
from sinclair.src.__main__ import repo_base as installed_repo_base


def extract_command_line(output):
    """Extract the nextflow command line from sinclair run output."""
    cmd_line = None

    # Nextflow 26+ format: ccbr_tools echoes the command as 'nextflow run ...'
    for line in output.split("\n"):
        stripped = line.strip()
        if stripped.startswith("nextflow run") and cmd_line is None:
            cmd_line = stripped

    # Fallback for older Nextflow format: 'cmd line: nextflow run ...'
    if cmd_line is None:
        for line in output.split("\n"):
            if ":" in line and line.split(":")[0].strip() == "cmd line":
                cmd_line = line.split(":", 1)[1].strip()
                break

    if cmd_line is None:
        raise ValueError(f"Could not extract command line from output:\n{output}")

    return cmd_line


def test_help():
    output = subprocess.run(
        "./bin/sinclair --help",
        capture_output=True,
        shell=True,
        text=True,
        check=False,
    ).stdout
    assert "Usage: sinclair [OPTIONS]" in output


def test_version():
    output = subprocess.run(
        "./bin/sinclair --version",
        capture_output=True,
        shell=True,
        text=True,
        check=False,
    ).stdout
    assert "sinclair, version" in output


def test_citation():
    output = subprocess.run(
        "./bin/sinclair --citation",
        capture_output=True,
        shell=True,
        text=True,
        check=False,
    ).stdout
    assert "title = {SINCLAIR" in output


def write_abs_samplesheet(tmp_dir):
    """Copy the test samplesheet with input_dir paths made absolute,
    since nextflow resolves relative paths from the launch (output) directory."""
    repo = pathlib.Path(__file__).resolve().parents[1]
    src = repo / "tests" / "test_dir" / "gex_samplesheet.csv"
    with open(src, newline="") as infile:
        rows = list(csv.DictReader(infile))
    for row in rows:
        row["input_dir"] = str(repo / row["input_dir"])
    dest = pathlib.Path(tmp_dir) / "gex_samplesheet.csv"
    with open(dest, "w", newline="") as outfile:
        writer = csv.DictWriter(outfile, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    return dest


def test_packaged_pipeline_scripts_are_executable():
    source_root = pathlib.Path(__file__).resolve().parents[1]
    source_scripts = [source_root / "main.py", *(source_root / "bin").iterdir()]
    executable_scripts = [
        path.relative_to(source_root)
        for path in source_scripts
        if path.is_file() and path.stat().st_mode & 0o111
    ]
    assert pathlib.Path("bin/check_samplesheet.py") in executable_scripts

    installed_root = installed_repo_base()
    not_executable = [
        str(path)
        for path in executable_scripts
        if not os.access(installed_root / path, os.X_OK)
    ]
    assert not not_executable, (
        "Installed pipeline scripts are not executable: " + ", ".join(not_executable)
    )


def test_preview():
    with tempfile.TemporaryDirectory() as tmp_dir:
        samplesheet = write_abs_samplesheet(tmp_dir)
        output = shell_run(
            f"./bin/sinclair init --output {tmp_dir} && ./bin/sinclair run --output {tmp_dir} --mode local -preview -profile ci_stub --input {samplesheet}"
        )
    cmd_line = extract_command_line(output)
    assert all(["-preview" in cmd_line, "-resume" in cmd_line])


def test_forceall():
    result = subprocess.run(
        "./bin/sinclair run --forceall -preview -profile ci_stub --mode local",
        capture_output=True,
        shell=True,
        text=True,
        check=True,
    )
    output = f"{result.stdout}\n{result.stderr}"
    cmd_line = extract_command_line(output)
    assert "-preview" in cmd_line and "-resume" not in cmd_line


def test_init():
    with tempfile.TemporaryDirectory() as tmp_dir:
        shell_run(f"./bin/sinclair init --output {tmp_dir}")
        outdir = pathlib.Path(tmp_dir)
        assertions = [(outdir / "nextflow.config").exists(), (outdir / "log").exists()]
    assert all(assertions)


def test_init_default():
    cwd = os.getcwd()
    with tempfile.TemporaryDirectory() as tmp_dir:
        os.chdir(tmp_dir)
        shell_run(f"{cwd}/bin/sinclair init")
        outdir = pathlib.Path(tmp_dir)
        assertions = [(outdir / "nextflow.config").exists(), (outdir / "log").exists()]

    os.chdir(cwd)
    assert all(assertions)


def test_run_no_init():
    with tempfile.TemporaryDirectory() as tmp_dir:
        result = subprocess.run(
            ["./bin/sinclair", "run", "--output", tmp_dir, "--mode", "local"],
            check=False,
            capture_output=True,
            text=True,
        )
    assert result.returncode != 0
    assert "Hint: you must initialize the output directory" in result.stderr
