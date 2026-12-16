"""The launcher must refuse job settings that could carry shell commands into the pipeline."""

import sys

import pytest

from conftest import REPO

sys.path.insert(0, str(REPO / "launcher"))

from app import runner, seqera_runner                    # noqa: E402
from app.config import settings                          # noqa: E402
from app.job_settings import _schema_props, checked_settings   # noqa: E402

COMMANDS = ["1; echo x", "1 $(echo x)", "1`echo x`", "1\necho x", "1 && echo x", "1 | cat"]


@pytest.mark.parametrize("name", sorted(runner._FORWARD_OPTS))
@pytest.mark.parametrize("value", COMMANDS)
def test_commands_are_refused_in_every_setting(name, value):
    with pytest.raises(ValueError, match=name):
        checked_settings({name: value}, runner._FORWARD_OPTS)


@pytest.mark.parametrize("name,value", [
    ("ploidy", 0), ("ploidy", True), ("ploidy", 1.5), ("ploidy", "2"), ("ploidy", [1]), ("ploidy", {"a": 1}),
    ("breseq_polymorphism_frequency_cutoff", 1.1), ("gatk_call_conf", float("nan")),
    ("gatk_call_conf", float("inf")), ("polymorphism_mode", "true"), ("polymorphism_mode", 1),
    ("variant_caller", "gatk; sleep 20"), ("variant_caller", "gatk$(sleep 20)"), ("variant_caller", ["gatk"]),
])
def test_wrong_type_or_limit_is_refused(name, value):
    with pytest.raises(ValueError, match=name):
        checked_settings({name: value}, runner._FORWARD_OPTS)


def test_pipeline_defaults_pass_and_other_keys_are_dropped():
    defaults = {n: _schema_props()[n]["default"] for n in runner._FORWARD_OPTS}
    extra = {"strainqc_container": "evil/image", "hpc_pre_command": "echo x", "ploidy": None}
    assert checked_settings(defaults, runner._FORWARD_OPTS) == defaults
    assert checked_settings(extra, runner._FORWARD_OPTS) == {}


@pytest.fixture
def client(tmp_path, monkeypatch):
    testclient = pytest.importorskip("fastapi.testclient")
    pytest.importorskip("httpx")
    for name, sub in [("DATA_DIR", ""), ("UPLOAD_DIR", "uploads"), ("RESULTS_DIR", "results"),
                      ("WORK_DIR", "work"), ("REFERENCE_DIR", "references")]:
        monkeypatch.setattr(settings, name, tmp_path / sub if sub else tmp_path)
    settings.ensure_dirs()
    (settings.UPLOAD_DIR / "r1.fastq").write_text("@r\nA\n+\nI\n")
    (settings.REFERENCE_DIR / "ref.gbk").write_text("LOCUS\n")
    from app.main import app
    return testclient.TestClient(app)


@pytest.mark.parametrize("mode", ["local", "seqera"])
def test_start_answers_400_and_starts_nothing(client, monkeypatch, mode):
    def must_not_run(*a, **k):
        raise AssertionError("a job was started")
    monkeypatch.setattr(settings, "LAUNCH_MODE", mode)
    monkeypatch.setattr(runner.subprocess, "Popen", must_not_run)
    monkeypatch.setattr(seqera_runner, "_api", must_not_run)
    r = client.post("/api/v1/analysis/start", json={
        "file_ids": ["r1"], "reference_genome_id": "ref.gbk", "options": {"ploidy": "1; echo x"}})
    assert r.status_code == 400 and "ploidy" in r.json()["detail"]
    assert not list(settings.RESULTS_DIR.iterdir())


def test_valid_settings_reach_the_command_line(client, monkeypatch):
    seen = []

    class Proc:
        pid = 1
        def poll(self): return 0

    monkeypatch.setattr(settings, "LAUNCH_MODE", "local")
    monkeypatch.setattr(runner.subprocess, "Popen", lambda cmd, **k: seen.append(cmd) or Proc())
    r = client.post("/api/v1/analysis/start", json={
        "file_ids": ["r1"], "reference_genome_id": "ref.gbk",
        "options": {"variant_caller": "gatk", "ploidy": 2, "polymorphism_mode": False, "gatk_call_conf": 30}})
    assert r.status_code == 200
    line = " ".join(seen[0])
    for part in ("--variant_caller gatk", "--ploidy 2", "--polymorphism_mode false", "--gatk_call_conf 30"):
        assert part in line
