<#
.SYNOPSIS
  Put a "Humanity's Last Disease" icon on your desktop that opens the game UI.

.DESCRIPTION
  One shortcut, pointing at Start-GameUI.ps1 in this folder. Nothing else is
  changed, nothing is installed, and no administrator rights are needed.
  -Remove takes it out again. The Human shortcut is left as it is.

.PARAMETER StartMenu
  Also add it to the Start menu, so it is reachable by typing "Humanity's Last Disease".

.PARAMETER Distro
  Pin the shortcut to one WSL distribution. Default: the default one.

.PARAMETER Name
  The shortcut's name. Default "Humanity's Last Disease".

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
    [string]$Name = "Humanity's Last Disease",
    [switch]$Remove
)

$ErrorActionPreference = "Stop"
. (Join-Path $PSScriptRoot "HumanDesktop.ps1")
Set-HumanDesktopShortcut -Launcher GameUI -Name $Name -Distro $Distro -StartMenu:$StartMenu -Remove:$Remove
if ($Remove) { return }

Write-Host ""
Write-Host "Double-click $Name to open Game UI. Active work stays running."
Write-Host "The Human icon is unchanged. Remove this one with: .\Install-GameUIShortcut.ps1 -Remove"
