"""Exercise the Windows/WSL and Linux package switch with tiny disposable environments."""

import os
import shutil
import subprocess
import sys
import tempfile
import unittest
import venv
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
ENTRY = ROOT / "Install of Humanity's Last Disease.sh"


@unittest.skipUnless(sys.platform.startswith("linux") and sys.version_info[:2] == (3, 12), "Linux Python 3.12")
class DesktopInstallerTest(unittest.TestCase):
    def setUp(self):
        self.base = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        self.root = self.base / "Humanity's folder & tests!"
        self.live = self.root / ".venv"
        self.state = self.root / ".human-linux"
        self.env = dict(os.environ, HOME=str(self.base), PATH="/usr/bin:/bin")
        (self.root / "scripts").mkdir(parents=True)
        (self.root / ".project-root").touch()
        (self.root / "pyproject.toml").touch()
        (self.root / "game-ui").mkdir()
        (self.root / "game-ui/serve.py").write_text(
            "from pathlib import Path\n"
            "def check_installation():\n"
            "    if Path('fail_ui').exists(): raise SystemExit(33)\n"
        )
        # No package manager, external network or real project setup is used.
        (self.root / "scripts/setup_venv.sh").write_text(
            'set -eu\n[[ "$1" == --staged-upgrade && "$2" != "$PWD/.venv" ]]\n'
            'cp build "$2/version"\nif [[ -e fail_build ]]; then exit 31; fi\n'
        )
        (self.root / "build").write_text("1")
        venv.EnvBuilder(with_pip=False, symlinks=True).create(self.live)
        (self.live / "version").write_text("0")
        (self.live / "extra").write_text("optional local component")
        for name, code in [
            ("human", "exit 1"),
            ("uv", 'if [[ "$2" == pip && -e fail_check ]]; then exit 32; fi\nexit 0'),
        ]:
            exe = self.live / "bin" / name
            exe.write_text("#!/bin/bash\n" + code + "\n")
            exe.chmod(0o700)

    def invoke(self, *args, code=0):
        proc = subprocess.run(
            ["bash", ENTRY, "--target", self.root, *args], cwd=self.base, env=self.env,
            capture_output=True, text=True, timeout=30,
        )
        self.assertEqual(proc.returncode, code, proc.stdout + proc.stderr)
        return proc.stdout + proc.stderr

    def test_preview_and_check_are_read_only(self):
        self.assertIn("Would run", self.invoke("--upgrade", "--dry-run"))
        self.assertIn("checks passed", self.invoke("--check"))
        self.invoke("--rollback", code=1)
        self.invoke("--check", "--upgrade", code=2)
        self.invoke("--upgrade", "--repository", "unused", code=2)
        self.invoke("--check", "--", "--invalid", code=2)
        self.assertFalse(self.state.exists())
        self.assertFalse(self.live.is_symlink())

    def test_failures_preserve_live_and_rollback_environments(self):
        for name, status in (("fail_build", 31), ("fail_check", 32), ("fail_ui", 33)):
            with self.subTest(name=name):
                flag = self.root / name
                flag.touch()
                self.invoke("--upgrade", code=status)
                flag.unlink()
                self.assertFalse(self.live.is_symlink())
                self.assertEqual((self.live / "version").read_text(), "0")
        self.invoke("--upgrade")
        (self.root / "build").write_text("2")
        (self.root / "fail_ui").touch()
        self.invoke("--upgrade", code=33)
        self.invoke("--rollback", code=33)
        self.assertEqual((self.live / "version").read_text(), "1")
        (self.root / "fail_ui").unlink()
        self.invoke("--rollback")
        self.assertEqual((self.live / "version").read_text(), "0")
        self.invoke("--check")

    def test_repeated_upgrades_preserve_extras_and_original(self):
        for version in range(1, 6):
            (self.root / "build").write_text(str(version))
            self.invoke("--upgrade")
            self.assertEqual((self.live / "version").read_text(), str(version))
            self.assertEqual((self.live / "extra").read_text(), "optional local component")
        self.assertEqual(len(list(self.state.glob("slot-*"))), 3)
        self.assertEqual((self.state / "original/venv/version").read_text(), "0")
        self.invoke("--rollback")
        self.assertEqual((self.live / "version").read_text(), "4")
        self.invoke("--rollback")
        self.assertEqual((self.live / "version").read_text(), "5")

    def test_staging_discards_cached_bytecode_only_in_copy(self):
        cache = Path("lib/python3.12/site-packages/__pycache__/demo.cpython-312.pyc")
        (self.live / cache).parent.mkdir(exist_ok=True)
        (self.live / cache).write_bytes(b"stale")
        (self.live / "legacy.pyc").write_bytes(b"sourceless module")
        self.assertIn("skipped 1 cached bytecode files", self.invoke("--upgrade"))
        self.assertFalse((self.live / cache).exists())
        self.assertEqual((self.state / "original/venv" / cache).read_bytes(), b"stale")
        self.assertEqual((self.live / "legacy.pyc").read_bytes(), b"sourceless module")

    def test_verified_inactive_slot_reuses_only_unchanged_independent_files(self):
        for version in range(1, 4):
            (self.root / "build").write_text(str(version))
            self.invoke("--upgrade")
        scratch = self.state / "slot-1/venv"
        stable = scratch / "extra"
        stable_inode = stable.stat().st_ino
        self.assertTrue((scratch.parent / "verified").is_file())

        # An identical size/mtime is not evidence of identical contents.
        (scratch / "different").write_text("old!")
        info = (scratch / "different").stat()
        (self.live / "different").write_text("new!")
        os.utime(self.live / "different", ns=(info.st_atime_ns, info.st_mtime_ns))
        (scratch / "removed").touch()
        cache = Path("lib/python3.12/site-packages/__pycache__/old.pyc")
        (scratch / cache).parent.mkdir(exist_ok=True)
        (scratch / cache).write_bytes(b"stale")
        # A shared regular file must be replaced even if its bytes match.
        active = self.live.resolve()
        (scratch / "version").unlink()
        (scratch / "version").hardlink_to(active / "version")
        (self.root / "build").write_text("4")
        message = self.invoke("--upgrade")
        self.assertEqual(self.live.resolve(), scratch)
        self.assertIn("verified and reused", message)
        self.assertEqual(stable.stat().st_ino, stable_inode)
        self.assertEqual((self.live / "different").read_text(), "new!")
        self.assertFalse((self.live / "removed").exists())
        self.assertFalse((self.live / cache).exists())
        self.assertEqual((active / "version").read_text(), "3")
        self.assertEqual((self.live / "version").read_text(), "4")
        self.assertNotEqual((active / "version").stat().st_ino, (self.live / "version").stat().st_ino)
        self.invoke("--rollback")
        self.assertEqual((self.live / "version").read_text(), "3")

    def test_failed_incremental_upgrade_invalidates_scratch_copy(self):
        for _ in range(3):
            self.invoke("--upgrade")
        scratch = self.state / "slot-1"
        self.assertTrue((scratch / "verified").is_file())
        (self.root / "fail_build").touch()
        self.invoke("--upgrade", code=31)
        self.assertFalse((scratch / "verified").exists())
        (self.root / "fail_build").unlink()
        self.assertIn("verified and reused 0 files", self.invoke("--upgrade"))
        self.assertTrue((scratch / "verified").is_file())

    def test_internal_absolute_symlinks_relocated_in_staging(self):
        link = self.live / "linked-extra"
        link.symlink_to(self.live / "extra")
        self.invoke("--upgrade")
        self.assertTrue((self.live / "linked-extra").is_symlink())
        self.assertEqual((self.live / "linked-extra").resolve(), self.live.resolve() / "extra")
        self.assertEqual((self.state / "original/venv/extra").read_text(), "optional local component")

    def test_external_writable_package_link_cannot_enter_private_stage(self):
        outside = self.base / "outside"
        outside.write_text("keep")
        (self.live / "linked-package").symlink_to(outside)
        self.assertIn("external writable environment link", self.invoke("--upgrade", code=1))
        self.assertFalse(self.live.is_symlink())
        self.assertEqual(outside.read_text(), "keep")

    def test_incremental_copy_falls_back_after_an_io_failure(self):
        from scripts.installer_environment import EnvironmentCopy, stage_environment

        source = self.base / "source"
        destination = self.base / "destination"
        source.mkdir()
        destination.mkdir()
        (source / "package").write_text("keep")
        (destination / "obsolete").touch()
        copy_directory = EnvironmentCopy.copy_directory

        def fail_reuse(copier, incoming, target, reuse):
            if reuse:
                raise OSError("temporary copy error")
            copy_directory(copier, incoming, target, reuse)

        with patch.object(EnvironmentCopy, "copy_directory", fail_reuse):
            result = stage_environment(source, destination, reuse=True)
        self.assertEqual(result.copied, 1)
        self.assertEqual((destination / "package").read_text(), "keep")
        self.assertFalse((destination / "obsolete").exists())
        self.assertEqual((source / "package").read_text(), "keep")

    def test_changed_extended_attribute_is_not_reused(self):
        from scripts.installer_environment import stage_environment

        source = self.base / "source"
        destination = self.base / "destination"
        source.mkdir()
        (source / "package").write_text("same bytes")
        try:
            os.setxattr(source / "package", "user.installer_test", b"old")
        except OSError:
            self.skipTest("No user extended attributes on this filesystem")
        stage_environment(source, destination, reuse=False)
        os.setxattr(source / "package", "user.installer_test", b"new")
        result = stage_environment(source, destination, reuse=True)
        self.assertEqual(result.copied, 1)
        self.assertEqual(os.getxattr(destination / "package", "user.installer_test"), b"new")

    def test_package_installer_is_bound_to_staged_interpreter(self):
        shutil.copyfile(ROOT / "scripts/setup_venv.sh", self.root / "scripts/setup_venv.sh")
        (self.root / "pyproject.toml").write_text('[project]\ndependencies = ["torch"]\n')
        (self.live / "bin/uv").write_text(
            '#!/bin/bash\nif [[ $1 == pip && $2 == install ]]; then printf "%s\\n" "$@" > args; fi\n'
        )
        self.invoke("--upgrade")
        args = (self.root / "args").read_text().splitlines()
        self.assertIn("--upgrade", args)
        self.assertEqual(args[args.index("--link-mode") + 1], "copy")
        self.assertEqual(args[args.index("--python") + 1], str(self.live.resolve() / "bin/python"))
        self.assertFalse((self.root / "configs").exists())

    def test_rollback_works_if_active_interpreter_disappears(self):
        self.invoke("--upgrade")
        (self.live / "bin/python").unlink()
        self.invoke("--rollback")
        self.assertEqual((self.live / "version").read_text(), "0")

    def test_missing_record_prevents_recycling_a_potential_backup(self):
        self.invoke("--upgrade")
        self.invoke("--upgrade")
        (self.live.resolve().parent / "prior").unlink()
        self.assertIn("Missing rollback record", self.invoke("--upgrade", code=1))
        self.assertTrue((self.state / "slot-1/venv/version").is_file())

    def test_unrecognized_linked_package_folder_is_never_written(self):
        folder = self.live / "lib/python3.12/site-packages"
        folder.rename(self.base / "outside")
        folder.symlink_to(self.base / "outside")
        self.assertIn("linked installation path", self.invoke("--upgrade", code=1))
        self.assertFalse(self.state.exists())

    def test_linked_state_and_unmanaged_folders_not_replaced(self):
        other = self.base / "outside"
        other.mkdir()
        self.state.symlink_to(other)
        self.invoke("--upgrade", code=1)
        self.assertEqual(list(other.iterdir()), [])
        self.state.unlink()
        slot = self.state / "slot-1"
        slot.mkdir(parents=True)
        (slot / "notes").write_text("keep")
        self.invoke("--upgrade", code=1)
        self.assertEqual((slot / "notes").read_text(), "keep")

    def test_external_live_environment_is_check_only(self):
        external = self.base / "shared"
        self.live.rename(external)
        self.live.symlink_to(external)
        self.invoke("--check")
        self.invoke("--upgrade", code=1)
        self.assertEqual((external / "version").read_text(), "0")

    def test_interrupted_adoption_recovers_the_original(self):
        original = self.state / "original/venv"
        original.parent.mkdir(parents=True)
        (self.state / "pending").symlink_to(".human-linux/slot-1/venv")
        self.live.rename(original)
        (self.root / "fail_build").touch()
        self.invoke("--upgrade", code=31)
        self.assertEqual((self.live / "version").read_text(), "0")
        self.assertFalse((self.state / "pending").is_symlink())

    def test_busy_checkout_rejects_another_installer(self):
        import fcntl

        fd = os.open(self.root, os.O_RDONLY)
        self.addCleanup(os.close, fd)
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        self.assertIn("another installer", self.invoke("--upgrade", code=1))
        self.assertFalse(self.state.exists())
