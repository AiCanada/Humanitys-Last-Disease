<#
.SYNOPSIS
  Put a "Human" icon on your desktop that opens the Game UI.

.DESCRIPTION
  One shortcut, pointing at Start-Human.ps1 in this folder. Nothing else is
  changed, nothing is installed, and no administrator rights are needed.
  -Remove takes it out again.

  Same shape as Cell\Install-CellAutostart.ps1, which does this for the phone
  mirror's logon entry: a WScript.Shell shortcut written with the COM object
  Windows itself uses. Kept to Windows PowerShell 5.1 for the same reason.

.PARAMETER StartMenu
  Also add it to the Start menu, so it is reachable by typing "Human".

.PARAMETER Distro
  Pin the shortcut to one WSL distribution. Default: the default one.

.PARAMETER Name
  The shortcut's name. Default "Human".

.PARAMETER Remove
  Delete the shortcuts this put there.

.EXAMPLE
  .\Install-HumanShortcut.ps1
  .\Install-HumanShortcut.ps1 -StartMenu -Distro Ubuntu
  .\Install-HumanShortcut.ps1 -Remove
#>
[CmdletBinding()]
param(
    [switch]$StartMenu,
    [string]$Distro = "",
    [string]$Name = "Human",
    [switch]$Remove
)

$ErrorActionPreference = "Stop"
. (Join-Path $PSScriptRoot "HumanDesktop.ps1")
Set-HumanDesktopShortcut -Launcher Human -Name $Name -Distro $Distro -StartMenu:$StartMenu -Remove:$Remove
if ($Remove) { return }

Write-Host ""
Write-Host "Double-click $Name to start the program. The panel opens in your browser."
Write-Host "Remove it with: .\Install-HumanShortcut.ps1 -Remove"
