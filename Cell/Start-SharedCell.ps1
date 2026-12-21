# Launch a dedicated desktop window and share it with one same-owner Android peer.
[CmdletBinding()]
param([string]$Phone, [string]$Browser)
$ErrorActionPreference = 'Stop'
. (Join-Path $PSScriptRoot 'Cell.Common.ps1')
$tailscale = Get-CellTailscale
if (-not $tailscale) { throw 'Tailscale is required.' }
if (-not $Phone) {
    $status = Get-CellTailscaleState $tailscale
    $peers = @($status.Peer.PSObject.Properties.Value | Where-Object {
        $_.OS -eq 'android' -and $_.Online -and $_.UserID -eq $status.Self.UserID
    })
    if ($peers.Count -ne 1) {
        throw 'Use -Phone with the Tailscale IPv4 address of the Android device to allow.'
    }
    $Phone = $peers[0].TailscaleIPs | Where-Object { $_ -match '^100\.' } | Select-Object -First 1
}
if (-not $Browser) {
    $Browser = @(
        (Join-Path $env:ProgramFiles 'Google\Chrome\Application\chrome.exe')
        (Join-Path ${env:ProgramFiles(x86)} 'Microsoft\Edge\Application\msedge.exe')
    ) | Where-Object { Test-Path -LiteralPath $_ } | Select-Object -First 1
}
if (-not $Browser -or -not $Phone) { throw 'Supply -Browser and -Phone.' }
$version = [version](& node.exe -p 'process.versions.node')
if ($version -lt [version]'24.2.0') { throw 'Shared Cell needs Node.js 24.2 or later.' }
& node.exe (Join-Path $PSScriptRoot 'shared.mjs') $Browser $Phone $tailscale
if ($LASTEXITCODE -ne 0) { throw 'Shared Cell stopped unexpectedly.' }
