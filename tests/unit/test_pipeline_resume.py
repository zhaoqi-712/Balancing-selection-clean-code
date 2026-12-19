"""Resume logic of pipeline.run_pipeline, with fake steps."""

import os

import pytest

from balsel import pipeline
from balsel.config import load_config


@pytest.fixture
def cfg(tmp_path):
    acc = tmp_path / "acc.txt"
    acc.write_text("GCA_1.1\nGCA_2.1\n")
    cfg_file = tmp_path / "cfg.yml"
    cfg_file.write_text(
        f"species: sp\nreference_genome: GCF_1.1\naugustus_species: sp\nbase_path: {tmp_path}\n"
        f"assembly_list: {acc}\n"
    )
    return load_config(str(cfg_file))


@pytest.fixture
def fake_steps(monkeypatch, tmp_path):
    calls = []

    def make(name, keys):
        out = tmp_path / "sp" / f"{name}.out"

        def func(ctx):
            calls.append(name)
            out.write_text(name)

        return pipeline.Step(
            name, name, func, lambda p, out=out: [str(out)], keys, clean=lambda p, out=out: [str(out)]
        )

    steps = [make("a", ["depth"]), make("b", ["seed"]), make("c", ["clinker"])]
    monkeypatch.setattr(pipeline, "STEPS", steps)
    monkeypatch.setattr(pipeline, "STEP_NAMES", [s.name for s in steps])
    os.makedirs(tmp_path / "sp", exist_ok=True)
    return calls


def test_first_run_runs_all_then_skips(cfg, fake_steps):
    assert [s for _, s in pipeline.run_pipeline(cfg)] == ["ran", "ran", "ran"]
    assert [s for _, s in pipeline.run_pipeline(cfg)] == ["skipped", "skipped", "skipped"]
    assert fake_steps == ["a", "b", "c"]


def test_changed_setting_reruns_that_step_and_later(cfg, fake_steps):
    pipeline.run_pipeline(cfg)
    cfg["seed"] = 7
    assert [s for _, s in pipeline.run_pipeline(cfg)] == ["skipped", "ran", "ran"]


def test_missing_output_reruns(cfg, fake_steps, tmp_path):
    pipeline.run_pipeline(cfg)
    os.remove(tmp_path / "sp" / "c.out")
    assert [s for _, s in pipeline.run_pipeline(cfg)] == ["skipped", "skipped", "ran"]


def test_from_step_and_to_step(cfg, fake_steps):
    assert [s for _, s in pipeline.run_pipeline(cfg, to_step="a")] == ["ran"]
    with pytest.raises(RuntimeError, match="not done"):
        pipeline.run_pipeline(cfg, from_step="c")
    pipeline.run_pipeline(cfg)
    assert [s for _, s in pipeline.run_pipeline(cfg, from_step="b")] == ["skipped", "ran", "ran"]


def test_force_and_dry_run(cfg, fake_steps):
    pipeline.run_pipeline(cfg)
    before = list(fake_steps)
    report = pipeline.run_pipeline(cfg, force=True, dry_run=True)
    assert all(s.startswith("would run") for _, s in report)
    assert fake_steps == before
    assert [s for _, s in pipeline.run_pipeline(cfg, force=True)] == ["ran", "ran", "ran"]


def test_failed_step_is_not_marked_done(cfg, monkeypatch, fake_steps):
    def boom(ctx):
        raise RuntimeError("boom")

    pipeline.STEPS[1].func = boom
    with pytest.raises(RuntimeError):
        pipeline.run_pipeline(cfg)
    assert not os.path.exists(os.path.join(pipeline.Paths.from_config(cfg).state_dir, "b.json"))


def test_safe_remove_refuses_outside(tmp_path):
    with pytest.raises(RuntimeError):
        pipeline._safe_remove("/etc", str(tmp_path))


def test_align_removes_leftovers_of_interrupted_runs(tmp_path, monkeypatch):
    """Sort chunks, temporary folders and partial BAMs of an interrupted run are removed before aligning."""
    from balsel import download, tools

    out = tmp_path / "alignment"
    out.mkdir()
    bam = out / "alignment_x.sorted.bam"
    for name in ("alignment_x.sorted.bam.tmp.0000.bam", "alignment_x.sorted.bam.part"):
        (out / name).write_text("old")
    (out / ".samtools_sort_abc").mkdir()
    (out / ".samtools_sort_abc" / "chunk.0000.bam").write_text("old")
    calls = []

    def fake_run(cmd, **kw):
        calls.append(cmd)
        if cmd[0] == "bash":
            names = [p.name for p in out.iterdir()]  # only the fresh temporary folder is left
            assert (
                len(names) == 1
                and names[0].startswith(".samtools_sort_")
                and names[0] != ".samtools_sort_abc"
            )
            (out / "alignment_x.sorted.bam.part").write_text("new")

    monkeypatch.setattr(tools, "require", lambda *a: None)
    monkeypatch.setattr(tools, "run", fake_run)
    monkeypatch.setattr(download, "assembly_files", lambda *a: ["a.fna"])
    download.align_assemblies("list.txt", "ref.fna", str(tmp_path), str(bam))
    assert sorted(p.name for p in out.iterdir()) == ["alignment_x.sorted.bam"]
    assert bam.read_text() == "new"
    assert [c[1] for c in calls[1:]] == ["quickcheck", "index"]
