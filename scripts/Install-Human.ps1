<#
.SYNOPSIS
  Install or maintain Human on Windows using WSL.

.DESCRIPTION
  One command for a new computer. It does four things and stops at the first
  one it cannot do, saying what to do about it:

    1. Makes sure WSL and an Ubuntu distribution are there. Installing WSL needs
       administrator rights and a restart; this detects that case and tells you
       rather than half-doing it.
    2. Runs scripts/install_human.sh inside that distribution, which adds the
       few system packages the build needs and then hands over to setup.sh.
       Everything that builds the environment lives in setup.sh; none of it is
       repeated here.
    3. Puts a "Human" icon on your desktop.
    4. Prints how to start it.

  Safe to run again. Each step checks before acting, so a second run after a
  restart picks up where the first stopped.

  The download is large -- uv, Python 3.12 and the CUDA build of torch, plus the
  model weights unless you skip them -- so expect several GB and a long wait.

  For an existing installation, choose one of -Upgrade, -Check or -Rollback.
  These actions use an installed WSL distribution and leave shortcuts alone.
  Use -WhatIf to preview an action.

.PARAMETER Upgrade
  Update the package environment and activate it after verification.

.PARAMETER Check
  Check the active environment offline.

.PARAMETER Rollback
  Verify and switch back to the previous package environment.

.PARAMETER Distro
  The WSL distribution to use or install. Default Ubuntu.

.PARAMETER Repository
  Clone the program from here instead of installing the checkout this script
  sits in. Use this on a computer that has no checkout yet.

.PARAMETER Target
  Where to clone, as Linux names it. For maintenance, pass an existing Linux
  project folder. If omitted, maintenance uses the checkout containing this script.

.PARAMETER SkipWeights
  Install the environment without downloading the model weights. The panel runs;
  generation needs the weights later.

.PARAMETER SkipSearchEnvs
  Do not ask about the optional AlphaFold 2 / AlphaFold 3 search environments.

.PARAMETER SkipShortcut
  Do not create the desktop icon.

.PARAMETER WhatIf
  Print what each step would do and change nothing.

.EXAMPLE
  powershell -ExecutionPolicy Bypass -File .\scripts\Install-Human.ps1
  .\scripts\Install-Human.ps1 -SkipWeights -SkipSearchEnvs
  .\scripts\Install-Human.ps1 -Repository https://github.com/AiCanada/Humanitys-Last-Disease.git
  .\scripts\Install-Human.ps1 -Upgrade -WhatIf
  .\scripts\Install-Human.ps1 -Check
  .\scripts\Install-Human.ps1 -Rollback
#>
[CmdletBinding(SupportsShouldProcess = $true)]
param(
    [string]$Distro = "Ubuntu",
    [string]$Repository = "",
    [string]$Target = "",
    [switch]$SkipWeights,
    [switch]$SkipSearchEnvs,
    [switch]$SkipShortcut,
    [switch]$Upgrade,
    [switch]$Check,
    [switch]$Rollback
)

$ErrorActionPreference = "Stop"
$actions = @()
if ($Upgrade) { $actions += "upgrade" }
if ($Check) { $actions += "check" }
if ($Rollback) { $actions += "rollback" }
if ($actions.Count -gt 1) {
    throw "Choose only one of -Upgrade, -Check or -Rollback."
}
$maintenance = $actions.Count -eq 1
if ($maintenance -and ($Repository -or $SkipWeights -or $SkipSearchEnvs)) {
    throw "-Repository, -SkipWeights and -SkipSearchEnvs are for installation only. Use -Target to select an existing Linux project folder."
}
$here = $PSScriptRoot
$repoRoot = Split-Path -Parent $here
$step = 0

function Say([string]$Text, [string]$Colour = "Cyan") {
    Write-Host ""
    Write-Host $Text -ForegroundColor $Colour
}
function Step([string]$Text) {
    $script:step++
    Write-Host ""
    Write-Host ("[{0}] {1}" -f $script:step, $Text) -ForegroundColor Cyan
}
function Get-WslPath([string]$WindowsPath) {
    # Matches Cell\cell_relay.py default_repo, so every part of this project
    # names the checkout the same way inside WSL.
    $full = [System.IO.Path]::GetFullPath($WindowsPath)
    if ([System.IO.Path]::GetPathRoot($full) -match '^([A-Za-z]):\\$') {
        return "/mnt/" + $Matches[1].ToLower() + "/" + ($full.Substring(3) -replace '\\', '/')
    }
    return $full -replace '\\', '/'
}
function Test-Admin {
    $identity = [Security.Principal.WindowsIdentity]::GetCurrent()
    return (New-Object Security.Principal.WindowsPrincipal $identity).IsInRole(
        [Security.Principal.WindowsBuiltInRole]::Administrator)
}

Write-Host "Humanity's Last Disease - Windows setup" -ForegroundColor Green
Write-Host "Checkout: $repoRoot"
Write-Host "WSL distribution: $Distro"

# ------------------------------------------------------------------ 1. WSL
Step "Checking WSL and $Distro"
$wsl = Join-Path $env:SystemRoot "System32\wsl.exe"
$hasWsl = Test-Path -LiteralPath $wsl -PathType Leaf
if (-not $hasWsl -and -not $WhatIfPreference) {
    if ($maintenance) { throw "Maintenance requires an existing WSL installation." }
    throw @"
WSL is not on this computer.

Open PowerShell as Administrator and run:
  wsl --install -d $Distro

Restart when it asks, finish the Ubuntu user setup it opens, then run this
script again. It will carry on from here.
"@
}

function Get-InstalledDistros {
    # `wsl -l -q` prints UTF-16 with a BOM. Clean names before comparing them.
    if ($hasWsl) {
        $raw = & $wsl -l -q 2>$null
        if ($raw -and $LASTEXITCODE -eq 0) {
            $raw | ForEach-Object { $_ -replace "`0", "" } | ForEach-Object { $_.Trim([char]0xFEFF, ' ', "`r") } |
                Where-Object { $_ }
        }
    }
}

$installed = @()
if (-not $maintenance) { $installed = @(Get-InstalledDistros) }
if ($maintenance) {
    # The action itself is the availability check. Diagnose a missing distro
    # on failure to avoid a separate WSL invocation on every maintenance run.
    Write-Host "  The maintenance action will check $Distro."
} elseif ($installed -contains $Distro) {
    Write-Host "  $Distro is installed." -ForegroundColor Green
} else {
    if ($installed.Count -gt 0) {
        Write-Host ("  Installed distributions: {0}" -f ($installed -join ", "))
    }
    if (-not $WhatIfPreference -and -not (Test-Admin)) {
        throw @"
$Distro is not installed, and installing a distribution needs administrator rights.

Open PowerShell as Administrator and run:
  wsl --install -d $Distro

Finish the Ubuntu user setup it opens (it asks for a username and password of
your choosing -- those are Ubuntu's, not your Windows ones), then run this
script again.

If you already have a different distribution, use it instead:
  .\scripts\Install-Human.ps1 -Distro <name>
"@
    }
    if ($PSCmdlet.ShouldProcess($Distro, "wsl --install -d")) {
        Say "Installing $Distro. Windows may ask to restart; if it does, restart and run this again."
        & $wsl --install -d $Distro
        if ($LASTEXITCODE -ne 0) { throw "wsl --install -d $Distro failed with code $LASTEXITCODE." }
        throw @"
$Distro was installed. Finish its first-run user setup in the window that opened,
then run this script again to build the environment.
"@
    }
}

# ------------------------------------------------- 2. environment, in Linux
$installer = "$(Get-WslPath $repoRoot)/scripts/install_human.sh"
$inner = @()
$operation = "run install_human.sh"
if ($maintenance) {
    $inner += "--$($actions[0])"
    $operation += " $($inner[0])"
    Step "Running the $($actions[0]) action inside $Distro"
    if ($Target) { Write-Host "  Existing project folder: $Target" }
} else {
    Step "Building the environment inside $Distro"
    Write-Host "  This downloads several GB and takes a while. It is safe to run again if interrupted."
}
if ($Repository) { $inner += @("--repository", $Repository) }
if ($Target) { $inner += @("--target", $Target) }
$setupFlags = @()
if ($SkipWeights) { $setupFlags += "--skip-weights" }
if ($SkipSearchEnvs) { $setupFlags += "--skip-search-envs" }
if ($setupFlags.Count -gt 0) { $inner += @("--") + $setupFlags }

Write-Host "  Using $installer" -ForegroundColor DarkGray
if ($PSCmdlet.ShouldProcess($Distro, $operation)) {
    # Pass paths as arguments so spaces and apostrophes remain literal.
    & $wsl -d $Distro --exec bash $installer @inner
    if ($LASTEXITCODE -ne 0) {
        $installerExitCode = $LASTEXITCODE
        if ($maintenance) {
            if ((@(Get-InstalledDistros)) -notcontains $Distro) {
                throw "Cannot find $Distro in WSL. Use -Distro to select the distribution containing your existing installation."
            }
        } else {
            # Preserve the first-run user-setup diagnostic without probing an
            # already working distribution before its successful installer run.
            $probe = & $wsl -d $Distro -- bash -lc "echo ready" 2>$null
            if ($LASTEXITCODE -ne 0 -or "$probe".Trim() -ne "ready") {
                throw @"
$Distro is installed but does not run a command yet. Open it once from the Start
menu and finish the user setup it asks for, then run this script again.
"@
            }
        }
        throw "The Linux installer exited with code $installerExitCode. Scroll up for the reason; nothing after this ran."
    }
}
if ($maintenance) {
    if ($WhatIfPreference) { Say "Preview complete. No installation changes were made." }
    return
}

# ------------------------------------------------------------- 3. the icon
if ($SkipShortcut) {
    Step "Skipping the desktop icon (-SkipShortcut)"
} else {
    Step "Putting a Human icon on your desktop"
    if ($PSCmdlet.ShouldProcess("Desktop", "create the Human shortcut")) {
        & (Join-Path $here "Install-HumanShortcut.ps1") -Distro $Distro -StartMenu
    }
}

# ------------------------------------------------------------------ 4. done
if ($WhatIfPreference) {
    Say "Preview complete. No installation changes were made."
    return
}
Say "Installed." "Green"
if (-not $SkipShortcut) { Write-Host "Double-click Human on your desktop to open the Game UI." }
Write-Host "To start from PowerShell, run the following command."
Write-Host "  powershell -ExecutionPolicy Bypass -File `"$here\Start-Human.ps1`" -Distro `"$Distro`""
if ($SkipWeights) {
    Write-Host ""
    Write-Host "The model weights were skipped, so the panel runs but generation cannot." -ForegroundColor Yellow
    Write-Host "To add them later, run the installer again without -SkipWeights."
}
