"""Test the Mac installer in a disposable project with no network or system changes."""

import errno
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path
from threading import Event
from unittest.mock import MagicMock, call, patch

import serve

INSTALLER = Path(__file__).resolve().parents[1] / "Install of Humanity's Last Disease.command"


@unittest.skipUnless(os.name == "posix" and shutil.which("shasum"), "requires Bash and shasum")
class MacInstallTest(unittest.TestCase):
    def setUp(self):
        self.home = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        self.root = self.home / "Humanity's Last Disease & Test"
        self.script = self.root / INSTALLER.name
        self.state = self.root / ".human-macos/aarch64"
        self.icon = self.home / "Desktop/Human.command"
        self.icon.parent.mkdir()
        for name in (
            ".project-root", "scripts/requirements-macos.txt", "src/rfproteina/__init__.py",
            "game-ui/serve.py", "game-ui/index.html", "configs/inference.yaml",
        ):
            path = self.root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.touch()
        shutil.copyfile(
            INSTALLER.parent / "scripts/installer_environment.py", self.root / "scripts/installer_environment.py"
        )
        # The fixture's interpreter is a Bash stub. Exercise the real hashing and
        # reuse code with the test interpreter while simulating its venv prefix.
        (self.root / "scripts/manifest_fixture.py").write_text(
            "import sys\n"
            "from pathlib import Path\n"
            "sys.path.insert(0, 'scripts')\n"
            "import installer_environment as installer\n"
            "installer.verify_runtime = lambda _: None\n"
            "if sys.argv[1] == 'reuse':\n"
            "    sys.exit(0 if installer.reuse_macos_slot(Path(sys.argv[2])) else 1)\n"
            "installer.record_macos_slot(Path(sys.argv[2]), require_private=sys.argv[3] == 'upgrade')\n"
        )
        self.env = {"HOME": str(self.home), "PATH": f"{self.home}:/usr/bin:/bin", "MACHINE": "arm64",
                    "TEST_PYTHON": sys.executable}
        self.stub("uname", 'if [[ $1 == -s ]]; then echo "${SYSTEM:-Darwin}"; else echo "$MACHINE"; fi')
        self.stub("sysctl", 'echo "${TRANSLATED:-0}"')
        self.stub("curl", '[[ -z ${OFFLINE:-} ]] || exit 41; while [[ $1 != -o ]]; do shift; done; cp "$HOME/archive" "$2"')
        self.stub("uv", """if [[ $2 == venv ]]; then
    [[ -z ${OFFLINE:-} ]] || exit 42
    mkdir -p "${!#}/bin"
    touch "${!#}/pyvenv.cfg"
    cp "$HOME/python" "${!#}/bin/python"
    echo "${!#}" >> "$HOME/created"
elif [[ $2 == pip ]]; then
    [[ $4 == --python ]] || exit 11
    case "$5" in
        "$PWD"/.human-macos/*/venv/bin/python|"$PWD"/.human-macos/*/venv-[23]/bin/python) ;;
        *) exit 11 ;;
    esac
    if [[ $3 == install ]]; then
        [[ -z ${OFFLINE:-} ]] || exit 43
        echo "$*" > "$HOME/installed"
        [[ -e "${5%/bin/python}/package-file" ]] || printf 'original' > "${5%/bin/python}/package-file"
    elif [[ $3 != check || ${!#} != --offline ]]; then
        exit 44
    fi
    if [[ $3 == "${FAIL_STEP:-}" ]]; then exit 23; fi
else
    exit 12
fi""")
        self.stub("python", """if [[ $1 == -I && $2 == -B && $3 == scripts/installer_environment.py ]]; then
    if [[ $4 == reuse-macos ]]; then
        exec "$TEST_PYTHON" -I -B scripts/manifest_fixture.py reuse "$5"
    elif [[ $4 == check ]]; then
        "$6" --no-config pip check --python "$5/bin/python" --offline
        if [[ ${FAIL_STEP:-} == smoke ]]; then exit 23; fi
        if [[ $# == 8 ]]; then
            "$TEST_PYTHON" -I -B scripts/manifest_fixture.py record "$5" "$8"
        fi
    elif [[ $4 != verify ]]; then
        exit 24
    fi
fi
echo "$PYTHONPATH $*"
""")
        with tarfile.open(self.home / "archive", "w:gz") as archive:
            for arch in ("aarch64", "x86_64"):
                archive.add(self.home / "uv", f"uv-{arch}-apple-darwin/uv")
        digest = hashlib.sha256((self.home / "archive").read_bytes()).hexdigest()
        executable = hashlib.sha256((self.home / "uv").read_bytes()).hexdigest()
        source = re.sub(r"checksum=[0-9a-f]{64}", f"checksum={digest}", INSTALLER.read_text())
        self.script.write_text(re.sub(r"binary_sha=[0-9a-f]{64}", f"binary_sha={executable}", source))

    def stub(self, name, body):
        path = self.home / name
        path.write_text(f"#!/bin/bash\nset -eu\n{body}\n")
        path.chmod(0o700)

    def run_script(self, *args, script=None, status=0):
        result = subprocess.run(
            ["/bin/bash", script or self.script, *args], cwd=self.home, env=self.env,
            capture_output=True, text=True, timeout=10,
        )
        self.assertEqual(result.returncode, status, result.stdout + result.stderr)
        return result.stdout + result.stderr

    def test_preview_and_invalid_archive(self):
        self.run_script("--dry-run")
        self.run_script("--upgrade", "--dry-run")
        self.run_script("--rollback", "--upgrade", status=2)
        self.run_script("--check", "--skip-shortcut", status=2)
        self.run_script("--launch", "--dry-run", status=2)
        self.assertFalse((self.root / ".human-macos").exists())
        (self.home / "archive").write_bytes(b"corrupt")
        self.assertIn("checksum mismatch", self.run_script(status=1))
        self.assertFalse(self.icon.exists())

    def test_upgrade_failure_keeps_last_two_working_installations(self):
        self.run_script()
        self.run_script("--rollback", status=1)
        selected = self.state / "active"
        self.env["FAIL_STEP"] = "install"
        self.run_script("--upgrade", status=23)
        self.assertFalse(selected.exists())
        self.run_script("--launch")
        del self.env["FAIL_STEP"]
        self.run_script("--upgrade")
        self.assertIn("--upgrade", (self.home / "installed").read_text())
        self.assertEqual(selected.read_text(), "venv-2 venv\n")
        for step in ("install", "check", "smoke"):
            with self.subTest(step=step):
                self.env["FAIL_STEP"] = step
                self.run_script("--upgrade", status=23)
                self.assertEqual(selected.read_text(), "venv-2 venv\n")
                self.assertFalse((self.state / ".setup-lock").exists())
                self.assertFalse((self.state / "venv-3/.human-ready").exists())
                self.run_script("--launch")
        del self.env["FAIL_STEP"]
        self.env["OFFLINE"] = "1"
        self.assertIn("checks passed", self.run_script("--check"))
        self.run_script("--rollback")
        self.assertEqual(selected.read_text(), "venv venv-2\n")
        self.run_script(script=self.icon)

    def test_rotation_is_bounded_and_rollback_is_validated(self):
        self.run_script()
        for _ in range(4):
            self.run_script("--upgrade")
        self.assertEqual(len(list(self.state.glob("venv*"))), 3)
        selected = self.state / "active"
        self.assertEqual(selected.read_text(), "venv-2 venv\n")
        self.env["FAIL_STEP"] = "smoke"
        self.run_script("--rollback", status=23)
        self.assertEqual(selected.read_text(), "venv-2 venv\n")
        self.run_script("--launch")

    def test_verified_slot_reuse_and_same_size_content_change(self) -> None:
        self.run_script()
        self.run_script("--upgrade")
        self.run_script("--upgrade")
        created = self.home / "created"
        self.assertEqual(len(created.read_text().splitlines()), 3)
        self.assertTrue((self.state / "venv/.human-manifest").is_file())
        self.run_script("--upgrade")
        self.assertEqual(len(created.read_text().splitlines()), 3)

        damaged = self.state / "venv-2/package-file"
        previous_stat = damaged.stat()
        damaged.write_bytes(b"modified")
        os.utime(damaged, ns=(previous_stat.st_atime_ns, previous_stat.st_mtime_ns))
        self.run_script("--upgrade")
        self.assertEqual(len(created.read_text().splitlines()), 4)
        self.assertEqual(damaged.read_bytes(), b"original")
        self.assertEqual((self.state / "active").read_text(), "venv-2 venv\n")

        # The inactive slot might have been linked to the package cache or a
        # live slot by an older installer. Equal bytes don't permit that reuse.
        linked = self.state / "venv-3/package-file"
        linked.unlink()
        linked.hardlink_to(damaged)
        self.run_script("--upgrade")
        self.assertEqual(len(created.read_text().splitlines()), 5)
        self.assertNotEqual(linked.stat().st_ino, damaged.stat().st_ino)
        self.assertEqual(damaged.read_bytes(), b"original")

    def test_check_is_read_only_and_cannot_fetch_a_damaged_tool(self):
        self.run_script()
        self.env["OFFLINE"] = "1"
        cached, = self.state.glob("uv-*")
        cached.write_text("corrupted")
        self.assertIn("damaged", self.run_script("--check", status=1))
        self.assertEqual(cached.read_text(), "corrupted")
        self.assertFalse((self.state / ".setup-lock").exists())
        self.run_script("--launch")

    def test_setup_lock_allows_launch_but_refuses_other_writers(self):
        self.run_script()
        lock = self.state / ".setup-lock"
        lock.mkdir()
        for args in ((), ("--upgrade",), ("--rollback",)):
            self.assertIn("another installer", self.run_script(*args, status=1))
            self.assertTrue(lock.is_dir())
        self.run_script("--launch")

    def test_untrusted_selection_is_never_used_as_a_path(self):
        self.run_script()
        selected = self.state / "active"
        for value in ("", "venv", "../other venv", "venv venv", "venv-2 ../other", "venv venv-2 extra"):
            selected.write_text(value)
            self.assertIn("Invalid installation selection", self.run_script("--upgrade", status=1))
        selected.unlink()
        selected.symlink_to(self.icon)
        self.assertIn("symbolic link", self.run_script("--launch", status=1))

    def test_new_install_and_repair_during_upgrade(self):
        self.run_script("--upgrade", "--skip-shortcut")
        self.run_script("--launch")
        self.run_script("--rollback", status=1)
        self.assertFalse(self.icon.exists())
        (self.state / "venv-2/pyvenv.cfg").unlink()
        self.run_script("--launch", status=1)
        self.run_script("--upgrade")
        self.run_script("--launch")
        self.run_script("--upgrade")
        self.run_script("--upgrade")
        self.assertTrue((self.state / "venv-2/pyvenv.cfg").is_file())

    def test_unsupported_platform_and_incomplete_folder_do_not_install(self):
        self.run_script("--unknown", status=2)
        self.env["SYSTEM"] = "Linux"
        self.run_script(status=1)
        self.env["SYSTEM"] = "Darwin"
        self.env["MACHINE"] = "powerpc"
        self.run_script(status=1)
        self.env["MACHINE"] = "arm64"
        (self.root / "configs/inference.yaml").unlink()
        self.assertIn("Missing configs/inference.yaml", self.run_script(status=1))
        self.assertFalse((self.root / ".human-macos").exists())

    def test_linked_install_directory_is_rejected(self):
        external = self.home / "other"
        external.mkdir()
        (self.root / ".human-macos").symlink_to(external)
        self.assertIn("symbolic link", self.run_script(status=1))
        self.assertEqual(list(external.iterdir()), [])

    def test_redirected_packages_block_reinstall_and_launch(self):
        self.run_script()
        target = self.root / ".human-macos/aarch64/venv/lib/python3.12/site-packages"
        target.parent.mkdir(parents=True)
        target.symlink_to(self.home)
        for args in ((), ("--launch",)):
            self.assertIn("symbolic link", self.run_script(*args, status=1))

    def test_partial_install_or_failed_update_requires_successful_retry(self):
        for step in ("install", "check", "smoke"):
            with self.subTest(step=step):
                self.env["FAIL_STEP"] = step
                self.run_script(status=23)
                self.assertIn("incomplete", self.run_script("--launch", status=1))
                del self.env["FAIL_STEP"]
                self.run_script()
                self.assertIn("--open-browser", self.run_script("--launch"))

    def test_damaged_cached_executable_replaced_before_use(self):
        self.run_script()
        cached, = (self.root / ".human-macos/aarch64").glob("uv-*")
        cached.write_text("#!/bin/bash\nexit 31\n")
        self.run_script()
        self.assertEqual(cached.read_bytes(), (self.home / "uv").read_bytes())

    def test_translated_shell_and_native_shortcut_agree(self):
        self.env.update(MACHINE="x86_64", TRANSLATED="1")
        link = self.home / "Installer.command"
        link.symlink_to(self.script.relative_to(self.home))
        self.run_script(script=link)
        link.unlink()
        self.env.update(MACHINE="arm64", TRANSLATED="0")
        self.assertIn("--open-browser", self.run_script(script=self.icon))

    def test_desktop_launch_and_repeat_install_from_outside_project(self):
        self.run_script()
        self.assertTrue(os.access(self.icon, os.X_OK))
        self.assertIn(f"{self.root}/src -B game-ui/serve.py --open-browser", self.run_script(script=self.icon))
        self.assertIn("up to date", self.run_script())
        self.icon.write_text("existing shortcut")
        self.run_script()
        self.assertEqual(self.icon.read_text(), "existing shortcut")

    def test_intel_without_shortcut(self):
        self.env["MACHINE"] = "x86_64"
        self.run_script("--skip-shortcut")
        self.assertIn("--open-browser", self.run_script("--launch"))
        self.assertFalse(self.icon.exists())

    def test_unavailable_desktop_preserves_terminal_launch(self):
        self.icon.parent.rmdir()
        self.assertIn("Use the launch command", self.run_script())
        self.assertIn("--open-browser", self.run_script("--launch"))


class DesktopBrowserTest(unittest.TestCase):
    def test_incomplete_resources_fail_before_launch(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            with patch.dict(serve.STATIC, {"/asset": (folder / "missing", "text/plain")}):
                with self.assertRaises(FileNotFoundError):
                    serve.check_installation()
            with patch.object(serve, "UI", folder):
                with self.assertRaises(FileNotFoundError):
                    serve.check_installation()

    def test_browser_error_displays_manual_link(self):
        url = "http://127.0.0.1:45678/"
        with patch("webbrowser.open", side_effect=OSError("unavailable")), patch("builtins.print") as output:
            serve._open_browser(url)
        self.assertIn(url, output.call_args.args[0])

    def test_busy_port_uses_only_the_new_servers_address(self):
        busy = OSError(errno.EADDRINUSE, "busy")
        server = MagicMock(origin="http://127.0.0.1:45678")
        opened = Event()
        with (
            patch.object(sys, "argv", ["serve.py", "--open-browser"]),
            patch.object(serve, "GameServer", side_effect=[busy, server]) as bind,
            patch("webbrowser.open", side_effect=lambda url: opened.set() or True) as browser,
        ):
            serve.main()
            self.assertTrue(opened.wait(timeout=2))
        server.serve_forever.assert_called_once()
        self.assertEqual(bind.call_args_list, [call(4176, None), call(0, None)])
        browser.assert_called_once_with(server.origin + "/")

    def test_an_explicit_port_is_respected(self):
        with (
            patch.object(sys, "argv", ["serve.py", "--open-browser", "--port", "4176"]),
            patch.object(serve, "GameServer", side_effect=OSError(errno.EADDRINUSE, "busy")),
            patch("webbrowser.open") as browser,
            self.assertRaises(OSError),
        ):
            serve.main()
        browser.assert_not_called()

    def test_reserved_ports_are_refused(self):
        for port in ("4174", "4175"):
            with (
                patch.object(sys, "argv", ["serve.py", "--port", port]),
                patch.object(serve, "GameServer") as bind,
                self.assertRaises(SystemExit) as raised,
            ):
                serve.main()
            self.assertEqual(raised.exception.code, 2)
            bind.assert_not_called()
