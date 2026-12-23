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

function Get-HumanGameBrowser {
    param(
        [Parameter(Mandatory)]
        [ValidatePattern('^http://127\.0\.0\.1:[0-9]{1,5}/(?:#(?:viewer|edits))?$')]
        [string]$Page,
        [switch]$UseDefaultBrowser
    )
    # A tab in an existing browser inherits the GPU selected at startup.
    # Give H.U.M.A.N its own browser process and keep its local preferences
    # between launches. Never restart the user's regular browser.
    if (-not $UseDefaultBrowser -and $env:LOCALAPPDATA) {
        $association = Get-ItemPropertyValue -ErrorAction SilentlyContinue -Name ProgId -LiteralPath (
            'HKCU:\Software\Microsoft\Windows\Shell\Associations\UrlAssociations\http\UserChoice')
        $edge = 'Microsoft\Edge\Application\msedge.exe'
        $chrome = 'Google\Chrome\Application\chrome.exe'
        $choices = if ($association -like 'ChromeHTML*') { $chrome, $edge } else { $edge, $chrome }
        foreach ($relative in $choices) {
            foreach ($root in @($env:ProgramFiles, ${env:ProgramFiles(x86)}, $env:LOCALAPPDATA)) {
                if (-not $root) { continue }
                $browser = Join-Path $root $relative
                if (-not (Test-Path -LiteralPath $browser -PathType Leaf)) { continue }
                $name = [IO.Path]::GetFileNameWithoutExtension($browser)
                $data = Join-Path $env:LOCALAPPDATA "Humanitys-Last-Disease\GameUI\$name"
                $arguments = @(
                    "--app=$Page", ('"--user-data-dir=' + $data + '"'),
                    '--force-high-performance-gpu', '--no-first-run', '--no-default-browser-check', '--disable-sync'
                )
                return @{ FilePath = $browser; ArgumentList = $arguments }
            }
        }
    }
    return @{ FilePath = $Page }
}

function Open-HumanGameWindow {
    param([string]$Page, [switch]$UseDefaultBrowser)
    $launch = Get-HumanGameBrowser -Page $Page -UseDefaultBrowser:$UseDefaultBrowser
    try {
        Start-Process @launch -ErrorAction Stop
    } catch {
        if (-not $launch.ArgumentList) { throw }
        Write-Warning "Could not open the dedicated graphics window. Opening the default browser."
        Start-Process -FilePath $Page
    }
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
