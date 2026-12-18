# Shared Windows PowerShell 5.1 helpers. Loading this file performs no installation.
function Get-HumanWslPath([string]$WindowsPath) {
    # Keep the same checkout mapping as Cell\cell_relay.py and the standalone installer.
    $full = [System.IO.Path]::GetFullPath($WindowsPath)
    $drive = [System.IO.Path]::GetPathRoot($full)
    if ($drive -match '^([A-Za-z]):\\$') {
        $rest = $full.Substring(3) -replace '\\', '/'
        return "/mnt/" + $Matches[1].ToLower() + "/" + $rest
    }
    return $full -replace '\\', '/'
}

function Set-HumanDesktopShortcut {
    param(
        [ValidateSet("Human", "GameUI")][string]$Launcher,
        [string]$Name, [string]$Distro, [switch]$StartMenu, [switch]$Remove
    )
    # Keep explicit paths and relative names intact. Always test and remove them literally.
    $targets = @([IO.Path]::Combine([Environment]::GetFolderPath("Desktop"), "$Name.lnk"))
    if ($StartMenu -or $Remove) {
        $targets += [IO.Path]::Combine(
            [Environment]::GetFolderPath("ApplicationData"), "Microsoft\Windows\Start Menu\Programs", "$Name.lnk")
    }
    if ($Remove) {
        $gone = 0
        foreach ($path in $targets) {
            if (Test-Path -LiteralPath $path -PathType Leaf) {
                Remove-Item -LiteralPath $path -Force -Confirm:$false
                $gone++
                Write-Host "Removed $path"
            }
        }
        if (-not $gone) { Write-Host "No $Name shortcut was installed." }
        return
    }

    $game = $Launcher -eq "GameUI"
    $repoRoot = Split-Path -Parent $PSScriptRoot
    $start = Join-Path $PSScriptRoot "Start-$Launcher.ps1"
    if (-not (Test-Path -LiteralPath $start -PathType Leaf)) {
        if (-not $game) { throw "Start-Human.ps1 is not beside this script: $start" }
        throw "Start-$Launcher.ps1 is not beside this script."
    }
    $iconFile = if ($game) { "assets\game-ui.ico" } else { "assets\human.ico" }
    $icon = Join-Path $repoRoot $iconFile
    $hasIcon = Test-Path -LiteralPath $icon -PathType Leaf
    if ($game -and -not $hasIcon) { throw "The Game UI icon is missing: $iconFile" }

    $powershell = Join-Path $env:SystemRoot "System32\WindowsPowerShell\v1.0\powershell.exe"
    $arguments = "-NoProfile -ExecutionPolicy Bypass -File `"$start`""
    if ($Distro) { $arguments += " -Distro `"$Distro`"" }
    $description = if ($game) { "Open Game UI and keep active work running" } else { "Open the Human Game UI" }
    $shell = New-Object -ComObject WScript.Shell
    foreach ($path in $targets) {
        $folder = [IO.Path]::GetDirectoryName($path)
        if (-not (Test-Path -LiteralPath $folder)) { New-Item -ItemType Directory -Path $folder -Force | Out-Null }
        $shortcut = $shell.CreateShortcut($path)
        $shortcut.TargetPath = $powershell
        $shortcut.Arguments = $arguments
        $shortcut.WorkingDirectory = $repoRoot
        $shortcut.Description = $description
        $shortcut.WindowStyle = 1  # Keep startup errors visible.
        if ($hasIcon) { $shortcut.IconLocation = "$icon,0" }
        $shortcut.Save()
        Write-Host "Installed: $path"
    }
}
