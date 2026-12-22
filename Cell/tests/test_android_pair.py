"""Run the installer against a temporary ADB stand-in. No USB device is accessed."""

import hashlib
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

SHELL = shutil.which("pwsh") or shutil.which("powershell.exe")
INSTALLER = Path(__file__).resolve().parents[1] / "android" / "Install-Standalone.ps1"


def shell_path(path: Path) -> str:
    """A Windows PowerShell called from WSL needs Windows spellings for both paths."""
    if os.name != "nt" and SHELL and SHELL.endswith(".exe"):
        return subprocess.check_output(["wslpath", "-w", str(path)], text=True).strip()
    return str(path)


ADB = r"""
$ErrorActionPreference = 'Stop'
$global:LASTEXITCODE = 0
$case = Get-Content -LiteralPath (Join-Path $PSScriptRoot 'scenario.txt')
$command = $args -join ' '
if ($command -eq 'devices') { 'test-phone device'; return }
if ($case -eq 'update-mirror' -and $command -like '-s test-phone install --no-incremental --user 10 -r *HUMAN-Cell.apk') {
    if ($global:updated) { throw 'Repeated Mirror install' }
    $global:updated = $true
    return
}
if ($case -eq 'update-local' -and $command -like '-s test-phone install-multiple --no-incremental --user 10 -r *HUMAN.apk *HUMAN-model.apk') {
    if ($global:updated) { throw 'Repeated local install' }
    $global:updated = $true
    return
}
if (-not $command.StartsWith('-s test-phone shell ')) { throw "Unexpected non-read command" }
$command = $command.Substring('-s test-phone shell '.Length)
switch -Wildcard ($command) {
    'am get-current-user' { '10' }
    'getprop ro.product.cpu.abilist' { 'arm64-v8a' }
    'pm list packages --user 10 -U org.aicanada.human' {
        'package:org.aicanada.human uid:1010101'
        if ($case -eq 'shared') { 'package:org.aicanada.human.cell uid:1010101' }
        else { 'package:org.aicanada.human.cell uid:1010102' }
    }
    'ps -A -o UID,PID,PPID,NAME *' {
        '1010101 201 1 org.aicanada.human'
        if ($case -ne 'absent') { '1010102 202 1 org.aicanada.human.cell' }
        '1010101 203 201 libProot.so'
        if ($case -eq 'restarted' -and $global:seenEngine) { '1010101 210 203 python' }
        else { '1010101 204 203 python' }
        $global:seenEngine = $true
        '1010101 205 204 python'
        if ($case -eq 'duplicate') { '1010101 206 201 libProot.so' }
        if ($case -eq 'mirror-engine') { '1010102 207 202 python' }
    }
    'dumpsys activity services org.aicanada.human/.cell.PhoneEngineService' {
        '* ServiceRecord{1234 u10 org.aicanada.human/.cell.PhoneEngineService c:org.aicanada.human}'
        if ($case -ne 'stopped') { 'isForeground=true foregroundId=4184 types=0x40000000' }
    }
    'pm path --user 10 org.aicanada.human' {
        'package:/local/base.apk'
        'package:/local/split_humanmodel.apk'
    }
    'pm path --user 10 org.aicanada.human.cell' { 'package:/mirror/base.apk' }
    'sha256sum *' {
        $apk = switch ($command) {
            'sha256sum /local/base.apk' { 'HUMAN.apk' }
            'sha256sum /local/split_humanmodel.apk' { 'HUMAN-model.apk' }
            'sha256sum /mirror/base.apk' { 'HUMAN-Cell.apk' }
            default { throw 'Unknown APK' }
        }
        if ($case -eq 'bad-digest' -and $apk -eq 'HUMAN-Cell.apk') { 'incorrect'; return }
        if ($case -eq 'wrong-file' -and $apk -eq 'HUMAN-Cell.apk') { '0' * 64; return }
        if (-not $global:updated -and (
            ($case -eq 'update-mirror' -and $apk -eq 'HUMAN-Cell.apk') -or
            ($case -eq 'update-local' -and $apk -eq 'HUMAN-model.apk')
        )) { '0' * 64; return }
        Get-Content -LiteralPath (Join-Path $PSScriptRoot "$apk.sha256")
    }
    default { throw 'Unexpected device operation' }
}
"""


@unittest.skipUnless(SHELL, "PowerShell required for the Android installer")
class RunningPairTest(unittest.TestCase):
    def test_check_running_only_reads_and_detects_conflicts(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            adb = root / "test-device.ps1"
            adb.write_text(ADB, encoding="ascii")
            installer_path, package_path, adb_path = map(shell_path, (INSTALLER, root, adb))
            for name in ("HUMAN.apk", "HUMAN-model.apk", "HUMAN-Cell.apk"):
                payload = name.encode("ascii")
                (root / name).write_bytes(payload)
                (root / (name + ".sha256")).write_text(
                    f"{hashlib.sha256(payload).hexdigest()}  {name}\n", encoding="ascii"
                )
            for case, message in {
                "ok": "Both apps stayed running",
                "absent": "Open both icons",
                "shared": "two distinct Android app IDs",
                "duplicate": "one runtime",
                "mirror-engine": "no compute process owned by Mirror",
                "stopped": "standalone foreground service",
                "restarted": "restarted while checking",
                "wrong-file": "checksum mismatch for Mirror",
                "bad-digest": "Invalid installed checksum",
                "repeat": "Verified H.U.M.A.N Mirror",
                "update-mirror": "Installing the separate",
                "update-local": "Installing H.U.M.A.N and the local model",
            }.items():
                with self.subTest(case=case):
                    (root / "scenario.txt").write_text(case, encoding="ascii")
                    install = case in {"repeat", "update-mirror", "update-local"}
                    result = subprocess.run(
                        [SHELL, "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", installer_path,
                         "-PackageDirectory", package_path, "-AdbPath", adb_path,
                         "-IncludeMirror" if install else "-CheckRunning"],
                        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30, text=True, errors="replace",
                    )
                    self.assertEqual(result.returncode == 0, case == "ok" or install, result.stdout)
                    self.assertIn(message, " ".join(result.stdout.split()))
                    if case == "repeat":
                        self.assertNotIn("Installing", result.stdout)
