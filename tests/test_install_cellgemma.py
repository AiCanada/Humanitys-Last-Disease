"""Exercise CellGemma installer discovery and dependency resolution without downloads."""

import subprocess
import sys
from pathlib import Path

import pytest

from rfproteina.disease import cellgemma
from scripts import install_cellgemma as installer


def _executable(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.touch()
    path.chmod(0o755)
    return path


@pytest.mark.parametrize(("platform", "native"), [("win32", "Scripts/python.exe"), ("linux", "bin/python")])
def test_status_and_install_reuse_the_interpreter_used_by_the_screen(tmp_path, monkeypatch, capsys, platform, native):
    monkeypatch.setenv("DATA_PATH", str(tmp_path))
    monkeypatch.delenv("CELLGEMMA_MODEL", raising=False)
    monkeypatch.setattr(sys, "platform", platform)
    root = tmp_path / "cellgemma"
    python = _executable(root / "venv" / native)
    monkeypatch.setattr(installer, "weights_present", lambda _snapshot: True)
    monkeypatch.setattr(installer.shutil, "which", lambda tool: tool)
    commands = []
    monkeypatch.setattr(installer.subprocess, "run", lambda args, **_: commands.append(args))
    assert installer.main(["--have"]) == 0 and "python     present" in capsys.readouterr().out
    assert cellgemma.inference_python() == python
    assert installer._venv(root) == python
    assert len(commands) == 1 and commands[0][1:5] == ["pip", "install", "--python", str(python)]


def test_cpu_install_scopes_the_torch_index_and_keeps_normal_dependencies(tmp_path, monkeypatch):
    root = tmp_path / "cellgemma"
    monkeypatch.setattr(sys, "platform", "linux")
    monkeypatch.setattr(installer.shutil, "which", lambda tool: "uv" if tool == "uv" else None)
    commands = []

    def process(args, *, check):
        assert check is True
        commands.append(args)
        if args[1] == "venv":
            _executable(root / "venv" / "bin" / "python")
        return subprocess.CompletedProcess(args, 0)

    monkeypatch.setattr(installer.subprocess, "run", process)
    assert installer._venv(root) == root / "venv" / "bin" / "python"
    create, install = commands
    assert create[1:4] == ["venv", "--python", "3.12"]
    assert install[install.index("--torch-backend") + 1] == "cpu"
    assert "--index-url" not in install and "--default-index" not in install
    assert {"torch", "transformers>=5.18,<6", "accelerate", "safetensors"} <= set(install)


def test_foreign_virtual_environment_is_preserved(tmp_path, monkeypatch):
    monkeypatch.setenv("DATA_PATH", str(tmp_path))
    monkeypatch.delenv("CELLGEMMA_MODEL", raising=False)
    monkeypatch.setattr(sys, "platform", "linux")
    root = tmp_path / "cellgemma"
    foreign = _executable(root / "venv" / "Scripts" / "python.exe")
    monkeypatch.setattr(installer, "weights_present", lambda _snapshot: True)
    monkeypatch.setattr(installer.shutil, "which", lambda tool: tool)
    monkeypatch.setattr(installer.subprocess, "run", lambda *_a, **_k: pytest.fail("recreated existing venv"))
    assert cellgemma.inference_python() is None and installer.main(["--have"]) == 1
    with pytest.raises(SystemExit, match="existing"):
        installer._venv(root)
    assert foreign.is_file()


@pytest.mark.parametrize("complete", [True, False])
def test_custom_snapshot_is_checked_without_another_download(tmp_path, monkeypatch, complete):
    custom = tmp_path / "custom-read-only-snapshot"
    monkeypatch.setenv("DATA_PATH", str(tmp_path))
    monkeypatch.setenv("CELLGEMMA_MODEL", str(custom))
    executable = "Scripts/python.exe" if sys.platform == "win32" else "bin/python"
    python = _executable(tmp_path / "cellgemma" / "venv" / executable)
    custom.mkdir()
    monkeypatch.setattr(installer, "weights_present", lambda path: complete and path == custom)
    monkeypatch.setattr(installer, "_download", lambda _: pytest.fail("download attempted with custom snapshot selected"))
    calls = []
    monkeypatch.setattr(installer, "_venv", lambda _root: python)
    monkeypatch.setattr(installer, "_check", lambda runtime, snapshot: calls.append((runtime, snapshot)))
    assert installer.main(["--have"]) == (0 if complete else 1)
    if complete:
        assert installer.main([]) == 0 and calls == [(python, custom)]
    else:
        with pytest.raises(SystemExit, match="CELLGEMMA_MODEL"):
            installer.main([])
        assert calls == []


def test_install_uses_default_snapshot_and_env_file_precedence(tmp_path, monkeypatch):
    monkeypatch.setenv("DATA_PATH", "")
    monkeypatch.delenv("CELLGEMMA_MODEL", raising=False)
    monkeypatch.setattr(installer, "__file__", str(tmp_path / "scripts" / "install_cellgemma.py"))
    default_data = tmp_path / "shared data"
    local_data = tmp_path / "local data"
    (tmp_path / ".env").write_text(f'DATA_PATH="{default_data}"\n', encoding="utf-8")
    calls = []
    python = Path(sys.executable)
    monkeypatch.setattr(installer, "_download", lambda path: calls.append(path))
    monkeypatch.setattr(installer, "_venv", lambda root: calls.append(root) or python)
    monkeypatch.setattr(installer, "_check", lambda runtime, snapshot: calls.append((runtime, snapshot)))
    for expected in (default_data, local_data):
        if expected == local_data:
            monkeypatch.setenv("DATA_PATH", "")
            (tmp_path / ".env.local").write_text(f'DATA_PATH="{local_data}"\n', encoding="utf-8")
        assert installer.main([]) == 0
        root = expected / "cellgemma"
        snapshot = root / "cellgemma-e4b"
        assert calls == [snapshot, root, (python, snapshot)]
        calls.clear()
