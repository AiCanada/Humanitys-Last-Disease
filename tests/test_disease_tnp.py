"""TNP compatibility must abstain without loading a provider or reading inputs."""

from pathlib import Path

import pytest

from rfproteina.disease import tnp, tnp_worker


def test_tnp_returns_untested_without_inspecting_inputs(tmp_path, monkeypatch):
    def unexpected_open(*args, **kwargs):
        raise AssertionError("retired TNP must not open a nomination or structure")

    monkeypatch.setattr(Path, "open", unexpected_open)
    assert tnp.profile(object(), object()) == {
        "method": "therapeutic_nanobody_profiler_0.1.0",
        "status": "untested",
        "blocker": "retired_no_signal",
    }
    run = tnp.RunProfiles.configured(tmp_path)
    run.observe("archived-candidate", object())
    record = run.as_record()
    assert record["blocker"] == "retired_no_signal"
    assert record["profiled"] == record["partial"] == 0
    assert record["attempted"] == record["untested"] == 1
    assert record["samples"] == [{"example_id": "archived-candidate", **tnp.profile(None, None)}]


def test_tnp_runtime_entrypoints_decline(tmp_path):
    with pytest.raises(tnp.ProfileError, match="^retired_no_signal$"):
        tnp.Domain.parse(None)
    with pytest.raises(tnp.ProfileError, match="^retired_no_signal$"):
        tnp._interpreter()
    with pytest.raises(tnp.ProfileError, match="^retired_no_signal$"):
        tnp_worker.profile("", tmp_path)
    with pytest.raises(SystemExit, match="^retired_no_signal$"):
        tnp_worker.main()
