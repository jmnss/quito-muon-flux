import hashlib
import json
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from provenance import make_run_id, save_fig, write_manifest  # noqa: E402

REQUIRED = {"run_id", "git_commit", "git_dirty", "branch", "command", "config", "packages", "physics",
            "seed", "inputs_sha256", "outputs", "wall_time_s", "peak_rss_MB", "status", "notes"}


def test_manifest_has_all_fields(tmp_path):
    p = write_manifest(tmp_path, command="x", config={}, physics={"field_model": "dipole"}, outputs=[])
    m = json.loads(p.read_text())
    assert REQUIRED <= m.keys()
    assert m["packages"]["ppigrf"] == "2.1.0" and m["peak_rss_MB"] > 0


def test_manifest_hashes_inputs(tmp_path):
    f = tmp_path / "a.txt"
    f.write_text("abc")
    m = json.loads(write_manifest(tmp_path, command="x", config={}, physics={}, outputs=[], inputs=[f]).read_text())
    assert m["inputs_sha256"][str(f)] == hashlib.sha256(b"abc").hexdigest()


def test_manifest_null_when_not_applicable(tmp_path):
    m = json.loads(write_manifest(tmp_path, command="x", config={}, physics={}, outputs=[]).read_text())
    assert m["wall_time_s"] is None and m["seed"] is None and m["status"] == "ok"


def test_run_id_format():
    assert re.fullmatch(r"\d{8}-\d{4}_[a-z0-9-]+_[0-9a-f]{7}", make_run_id("cutoff-dipole"))


def test_save_fig_writes_pdf_and_json(tmp_path, monkeypatch):
    monkeypatch.setenv("FIGURES_DIR", str(tmp_path))
    fig, ax = plt.subplots()
    ax.plot([0, 1], [0, 1])
    pdf, meta = save_fig(fig, "demo", run_id="20261129-0000_demo_abcdef0", data_files=["runs/x/a.csv"])
    plt.close(fig)
    assert pdf == tmp_path / "demo.pdf" and pdf.stat().st_size > 0
    m = json.loads(meta.read_text())
    assert m["run_id"] == "20261129-0000_demo_abcdef0"
    assert m["data_files"] == ["runs/x/a.csv"]
    assert {"git_commit", "script"} <= m.keys()


def _git_repo(path, monkeypatch):
    import subprocess
    for k in ("GIT_AUTHOR_NAME", "GIT_COMMITTER_NAME"):
        monkeypatch.setenv(k, "test")
    for k in ("GIT_AUTHOR_EMAIL", "GIT_COMMITTER_EMAIL"):
        monkeypatch.setenv(k, "test@example.invalid")
    subprocess.run(["git", "init", "-q", str(path)], check=True)
    (path / "code.py").write_text("x = 1\n")
    subprocess.run(["git", "-C", str(path), "add", "code.py"], check=True)
    subprocess.run(["git", "-C", str(path), "commit", "-q", "-m", "init"], check=True)
    monkeypatch.chdir(path)


def test_own_run_dir_does_not_make_repo_dirty(tmp_path, monkeypatch):
    _git_repo(tmp_path, monkeypatch)
    run_dir = tmp_path / "runs" / "20261129-0000_x_abcdef0"
    run_dir.mkdir(parents=True)
    (run_dir / "out.csv").write_text("a\n")
    m = json.loads(write_manifest(run_dir, command="x", config={}, physics={}, outputs=["out.csv"]).read_text())
    assert m["git_dirty"] is False


def test_other_changes_still_make_repo_dirty(tmp_path, monkeypatch):
    _git_repo(tmp_path, monkeypatch)
    (tmp_path / "code.py").write_text("x = 2\n")
    run_dir = tmp_path / "runs" / "r"
    m = json.loads(write_manifest(run_dir, command="x", config={}, physics={}, outputs=[]).read_text())
    assert m["git_dirty"] is True


def test_save_fig_own_output_does_not_make_repo_dirty(tmp_path, monkeypatch):
    _git_repo(tmp_path, monkeypatch)
    monkeypatch.setenv("FIGURES_DIR", str(tmp_path / "figures"))
    fig, ax = plt.subplots()
    _, meta = save_fig(fig, "demo", run_id="r")
    plt.close(fig)
    assert json.loads(meta.read_text())["git_dirty"] is False


def test_manifest_records_git_state_at_start(tmp_path, monkeypatch):
    """Independent review 2026-12-01: commits made while a run is in progress must not be recorded as the run's
    commit. The state captured before computing is the run's; the end state is kept separately."""
    import subprocess
    from provenance.manifest import git_state
    _git_repo(tmp_path, monkeypatch)
    run_dir = tmp_path / "runs" / "r"
    start = git_state(exclude=run_dir)
    (tmp_path / "code.py").write_text("x = 3\n")
    subprocess.run(["git", "-C", str(tmp_path), "commit", "-q", "-am", "during the run"], check=True)
    end_commit = subprocess.run(["git", "-C", str(tmp_path), "rev-parse", "HEAD"], capture_output=True,
                                text=True, check=True).stdout.strip()
    m = json.loads(write_manifest(run_dir, command="x", config={}, physics={}, outputs=[],
                                  start_state=start).read_text())
    assert m["git_commit"] == start["commit"] != end_commit
    assert m["git_dirty"] is False
    assert m["git_at_end"] == {"commit": end_commit, "dirty": False}


def test_manifest_records_children_peak_rss(tmp_path):
    m = json.loads(write_manifest(tmp_path, command="x", config={}, physics={}, outputs=[]).read_text())
    assert m["peak_rss_children_MB"] >= 0.0


def test_manifest_lists_dirty_files(tmp_path, monkeypatch):
    """Independent review 2026-12-03 (item 3): git_dirty = true must say which files; the run's own dir is excluded."""
    _git_repo(tmp_path, monkeypatch)
    (tmp_path / "code.py").write_text("x = 2\n")
    (tmp_path / "new.txt").write_text("n\n")
    run_dir = tmp_path / "runs" / "r"
    run_dir.mkdir(parents=True)
    (run_dir / "out.csv").write_text("a\n")
    m = json.loads(write_manifest(run_dir, command="x", config={}, physics={}, outputs=[]).read_text())
    assert m["git_dirty"] is True
    assert sorted(m["git_dirty_files"]) == ["code.py", "new.txt"]
    assert sorted(m["git_at_end"]["dirty_files"]) == ["code.py", "new.txt"]


def test_save_fig_batch_does_not_make_repo_dirty(tmp_path, monkeypatch):
    """External audit 2026-12-07 (IM-6): the figures a batch has already written, or regenerated over tracked ones, are
    outputs; they must not mark the next figure of the batch as made by dirty code. A change of code still does."""
    import subprocess
    _git_repo(tmp_path, monkeypatch)
    monkeypatch.setenv("FIGURES_DIR", str(tmp_path / "figures"))
    (tmp_path / "figures").mkdir()
    (tmp_path / "figures" / "old.json").write_text("{}")
    subprocess.run(["git", "-C", str(tmp_path), "add", "figures"], check=True)
    subprocess.run(["git", "-C", str(tmp_path), "commit", "-q", "-m", "old figure"], check=True)
    fig, ax = plt.subplots()
    dirty = [json.loads(save_fig(fig, name, run_id="r")[1].read_text())["git_dirty"] for name in ("old", "new", "new2")]
    assert dirty == [False, False, False]
    (tmp_path / "code.py").write_text("x = 2\n")
    assert json.loads(save_fig(fig, "new3", run_id="r")[1].read_text())["git_dirty"] is True
    plt.close(fig)
