<#
.SYNOPSIS
  Open the Game UI, reusing the server if it is handling work.

.DESCRIPTION
  Ports 4174 and 4175 are reserved for another program. This launcher does
  not bind, restart, or stop them. An explicit -Port of either port is
  refused. The default port is 4176. A compatible busy server on the
  requested port is opened in place. Otherwise, idle servers for this
  checkout are restarted on the requested port. Busy servers on other
  ports are left alone. A different program on the requested port blocks
  the launch.

  Closing this window does not stop the server.

.PARAMETER Distro
  The WSL distribution holding the checkout's environment. Default: the default one.

.PARAMETER Port
  Loopback port. Default 4176. Ports 4174 and 4175 are reserved for another program.

.PARAMETER UseDefaultBrowser
  Open the normal browser profile instead of a dedicated high-performance window.

.EXAMPLE
  .\Start-GameUI.ps1
  .\Start-GameUI.ps1 -Distro Ubuntu
#>
[CmdletBinding()]
param(
    [string]$Distro = "",
    [int]$Port = 4176,
    [switch]$UseDefaultBrowser
)

$ErrorActionPreference = "Stop"
$ProgressPreference = "SilentlyContinue"
$here = $PSScriptRoot
$repoRoot = Split-Path -Parent $here

. (Join-Path $here "HumanDesktop.ps1")

function Wait-Quiet {
    if ($Host.Name -eq "ConsoleHost" -and -not $env:HUMAN_NO_PAUSE) {
        Write-Host ""
        Write-Host "Press Enter to close this window." -ForegroundColor DarkGray
        [void](Read-Host)
    }
}

function Get-GameUIPageState([string]$Address) {
    try {
        $response = Invoke-WebRequest -Uri $Address -UseBasicParsing -TimeoutSec 3 -MaximumRedirection 0 -DisableKeepAlive -ErrorAction Stop
        if ($response.StatusCode -eq 200 -and
            $response.Content.Contains('id="workspace"') -and
            $response.Content.Contains('id="molecule"') -and
            ($response.Content.Contains('src="game.js"') -or $response.Content.Contains('src="bundles/workspace.js"'))) {
            if ($response.Headers['X-Game-UI-Protocol'] -eq '7' -and
                $response.Headers['X-Game-UI-Editor'] -eq '1' -and
                $response.Content.Contains('src="bundles/workspace.js"')) { return 'Ready' }
            return 'Incompatible'
        }
    } catch {
        return 'Unavailable'
    }
    return 'Unavailable'
}

if ($Port -lt 1 -or $Port -gt 65535) {
    Write-Host "The game UI port must be a number from 1 to 65535." -ForegroundColor Yellow
    Wait-Quiet
    exit 2
}
if ($Port -eq 4174 -or $Port -eq 4175) {
    Write-Host "Ports 4174 and 4175 are reserved for another program. Choose another port." -ForegroundColor Yellow
    Wait-Quiet
    exit 2
}

$wsl = Join-Path $env:SystemRoot "System32\wsl.exe"
if (-not (Test-Path $wsl)) {
    Write-Host "WSL is not installed on this computer. Run scripts\Install-Human.ps1 first." -ForegroundColor Yellow
    Wait-Quiet
    exit 1
}

$mutex = New-Object System.Threading.Mutex($false, "Local\HumanGameUILaunch")
$owned = $false
try {
    try {
        $owned = $mutex.WaitOne(0)
    } catch [System.Threading.AbandonedMutexException] {
        $owned = $true
    } catch {
        $owned = $false
    }
    if (-not $owned) {
        Write-Host "The game UI is already restarting." -ForegroundColor Yellow
        Wait-Quiet
        exit 0
    }

    $distroArgs = @()
    if ($Distro) { $distroArgs = @("-d", $Distro) }
    $repoPath = Get-HumanWslPath $repoRoot
    $repoInWsl = $repoPath -replace "'", "'\''"
    $script = "$repoInWsl/scripts/restart_game_ui.sh"

    $probe = & $wsl @distroArgs -- bash -lc "test -x '$repoInWsl/.venv/bin/python' && test -f '$repoInWsl/game-ui/serve.py' && echo present" 2>$null
    if ($LASTEXITCODE -ne 0 -or "$probe".Trim() -ne "present") {
        Write-Host "The game UI environment is not installed in this checkout." -ForegroundColor Yellow
        Write-Host "Install it with scripts\Install-Human.ps1"
        Wait-Quiet
        exit 1
    }

    Write-Host "Checking for running Game UI instances." -ForegroundColor Cyan
    $page = "http://127.0.0.1:$Port/"
    & $wsl @distroArgs -- bash -lc "bash '$script' stop $Port"
    $check = $LASTEXITCODE
    if ($check -eq 10) {
        # REUSE_EXISTING from game_ui_lifecycle.py. Check the Windows side
        # too, since the browser can reach a different listener than WSL.
        $state = Get-GameUIPageState $page
        # Several older versions may already be serving workflows. Only
        # inspect alternate ports. Never stop their listeners.
        while ($check -eq 10 -and $state -eq 'Incompatible' -and
               -not $PSBoundParameters.ContainsKey('Port') -and $Port -lt 65535) {
            # The first alternative is also supported by Desktop Mirror.
            # Leave the phone relay and independent service ports alone.
            if ($Port -eq 4176) { $Port = 4183 } else { $Port++ }
            Write-Host "Keep the existing workflow open on $page. Checking a separate Game UI on port $Port." -ForegroundColor Yellow
            $page = "http://127.0.0.1:$Port/"
            & $wsl @distroArgs --exec "$repoPath/.venv/bin/python" -B "$repoPath/scripts/game_ui_lifecycle.py" --inspect $Port
            $check = $LASTEXITCODE
            if ($check -eq 10) { $state = Get-GameUIPageState $page }
        }
        if ($check -eq 10 -and $state -ne 'Ready') {
            Write-Host "The busy Game UI could not be verified as compatible. Keep its tab open. Choose a free port with -Port." -ForegroundColor Yellow
            Wait-Quiet
            exit 1
        }
    }
    if ($check -eq 10) {
        Write-Host "Opening $page without interrupting work." -ForegroundColor Green
        Open-HumanGameWindow -Page $page -UseDefaultBrowser:$UseDefaultBrowser
        exit 0
    }
    if ($check -ne 0) {
        Write-Host "The game UI server was not restarted." -ForegroundColor Yellow
        Wait-Quiet
        exit $check
    }

    # One argument to bash -lc so the checkout path keeps its spaces.
    # The server is its own process, not a child of this window: closing the
    # window must leave it running.
    $launch = "-- bash -lc `"exec bash '$script' serve $Port`""
    if ($Distro) {
        # Match the foreground probe. WSL can treat redundant quotes as part
        # of the distribution name in the raw CreateProcess command line.
        $distroArgument = if ($Distro -match '\s') { "`"$Distro`"" } else { $Distro }
        $launch = "-d $distroArgument $launch"
    }
    if (-not ("GameUiLaunch" -as [type])) {
        Add-Type -TypeDefinition @"
using System;
using System.Runtime.InteropServices;
public class GameUiLaunch {
  [StructLayout(LayoutKind.Sequential, CharSet=CharSet.Unicode)]
  public struct STARTUPINFO {
    public int cb; public string lpReserved; public string lpDesktop; public string lpTitle;
    public int dwX, dwY, dwXSize, dwYSize, dwXCountChars, dwYCountChars, dwFillAttribute, dwFlags;
    public short wShowWindow, cbReserved2; public IntPtr lpReserved2, hStdInput, hStdOutput, hStdError;
  }
  [StructLayout(LayoutKind.Sequential)]
  public struct PROCESS_INFORMATION {
    public IntPtr hProcess, hThread; public int dwProcessId, dwThreadId;
  }
  [DllImport("kernel32.dll", SetLastError=true, CharSet=CharSet.Unicode)]
  public static extern bool CreateProcess(string app, string cmd, IntPtr pa, IntPtr ta, bool inherit, uint flags, IntPtr env, string dir, ref STARTUPINFO si, out PROCESS_INFORMATION pi);
  [DllImport("kernel32.dll", SetLastError=true)]
  public static extern bool CloseHandle(IntPtr handle);
}
"@
    }
    $commandLine = "`"$wsl`" $launch"
    $startup = New-Object GameUiLaunch+STARTUPINFO
    $startup.cb = [Runtime.InteropServices.Marshal]::SizeOf($startup)
    $created = New-Object GameUiLaunch+PROCESS_INFORMATION
    # CREATE_NO_WINDOW | CREATE_NEW_PROCESS_GROUP | CREATE_BREAKAWAY_FROM_JOB
    $flags = 0x08000000 -bor 0x00000200 -bor 0x01000000
    $ok = [GameUiLaunch]::CreateProcess($wsl, $commandLine, [IntPtr]::Zero, [IntPtr]::Zero, $false, $flags, [IntPtr]::Zero, $repoRoot, [ref]$startup, [ref]$created)
    if (-not $ok) {
        $flags = 0x08000000 -bor 0x00000200
        $ok = [GameUiLaunch]::CreateProcess($wsl, $commandLine, [IntPtr]::Zero, [IntPtr]::Zero, $false, $flags, [IntPtr]::Zero, $repoRoot, [ref]$startup, [ref]$created)
    }
    if (-not $ok) {
        Write-Host "The game UI server could not be started." -ForegroundColor Yellow
        Wait-Quiet
        exit 1
    }
    if ($created.hThread -ne [IntPtr]::Zero) { [void][GameUiLaunch]::CloseHandle($created.hThread) }
    if ($created.hProcess -ne [IntPtr]::Zero) { [void][GameUiLaunch]::CloseHandle($created.hProcess) }
    $server = [System.Diagnostics.Process]::GetProcessById($created.dwProcessId)

    $ready = $false
    $deadline = (Get-Date).AddSeconds(60)
    while ((Get-Date) -lt $deadline) {
        if ($server.HasExited) { break }
        if ((Get-GameUIPageState $page) -eq 'Ready') {
            $ready = $true
            break
        }
        Start-Sleep -Milliseconds 400
    }

    if (-not $ready) {
        Write-Host "The game UI did not start." -ForegroundColor Yellow
        & $wsl @distroArgs -- bash -lc "tail -n 40 ~/.local/state/human-game-ui.log" 2>$null
        Wait-Quiet
        exit 1
    }

    Open-HumanGameWindow -Page $page -UseDefaultBrowser:$UseDefaultBrowser
    Write-Host "Game UI is running at $page" -ForegroundColor Green
    Write-Host "Closing this window leaves the server running." -ForegroundColor DarkGray
    exit 0
} finally {
    if ($owned) {
        try { [void]$mutex.ReleaseMutex() } catch { }
    }
}
