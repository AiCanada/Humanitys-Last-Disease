<#
.SYNOPSIS
  Put a "Game UI" icon on your desktop that restarts the game UI and opens it.

.DESCRIPTION
  One shortcut, pointing at Start-GameUI.ps1 in this folder. Nothing else is
  changed, nothing is installed, and no administrator rights are needed.
  -Remove takes it out again. The Human shortcut is left as it is.

.PARAMETER StartMenu
  Also add it to the Start menu, so it is reachable by typing "Game UI".

.PARAMETER Distro
  Pin the shortcut to one WSL distribution. Default: the default one.

.PARAMETER Name
  The shortcut's name. Default "Game UI".

.PARAMETER Remove
  Delete the shortcuts this put there.

.EXAMPLE
  .\Install-GameUIShortcut.ps1
  .\Install-GameUIShortcut.ps1 -StartMenu -Distro Ubuntu
  .\Install-GameUIShortcut.ps1 -Remove
#>
[CmdletBinding()]
param(
    [switch]$StartMenu,
    [string]$Distro = "",
    [string]$Name = "Game UI",
    [switch]$Remove
)

$ErrorActionPreference = "Stop"
$here = $PSScriptRoot
$repoRoot = Split-Path -Parent $here

$targets = @([IO.Path]::Combine([Environment]::GetFolderPath("Desktop"), "$Name.lnk"))
$startMenuPath = [IO.Path]::Combine(
    [Environment]::GetFolderPath("ApplicationData"), "Microsoft\Windows\Start Menu\Programs", "$Name.lnk")
if ($StartMenu -or $Remove) { $targets += $startMenuPath }

if ($Remove) {
    $gone = 0
    foreach ($path in $targets) {
        if (Test-Path $path) { Remove-Item $path -Force -Confirm:$false; $gone++; Write-Host "Removed $path" }
    }
    if ($gone -eq 0) { Write-Host "No $Name shortcut was installed." }
    return
}

$start = Join-Path $here "Start-GameUI.ps1"
if (-not (Test-Path $start)) { throw "Start-GameUI.ps1 is not beside this script." }
$icon = Join-Path $repoRoot "assets\game-ui.ico"
if (-not (Test-Path $icon)) { throw "The Game UI icon is missing: assets\game-ui.ico" }

$powershell = Join-Path $env:SystemRoot "System32\WindowsPowerShell\v1.0\powershell.exe"
$arguments = "-NoProfile -ExecutionPolicy Bypass -File `"$start`""
if ($Distro) { $arguments += " -Distro `"$Distro`"" }

$shell = New-Object -ComObject WScript.Shell
foreach ($path in $targets) {
    $parent = Split-Path -Parent $path
    if (-not (Test-Path $parent)) { New-Item -ItemType Directory -Path $parent -Force | Out-Null }
    $shortcut = $shell.CreateShortcut($path)
    $shortcut.TargetPath = $powershell
    $shortcut.Arguments = $arguments
    $shortcut.WorkingDirectory = $repoRoot
    $shortcut.Description = "Restart the game UI server and open it"
    $shortcut.WindowStyle = 1
    $shortcut.IconLocation = "$icon,0"
    $shortcut.Save()
    Write-Host "Installed: $path"
}

Write-Host ""
Write-Host "Double-click $Name to restart the game UI server and open it."
Write-Host "The Human icon is unchanged. Remove this one with: .\Install-GameUIShortcut.ps1 -Remove"
