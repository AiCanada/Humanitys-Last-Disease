# Serve one locally built Android APK to the selected same-owner Android peer.
[CmdletBinding()]
param([string]$Phone, [string]$Apk)
$ErrorActionPreference = 'Stop'
. (Join-Path $PSScriptRoot 'Cell.Common.ps1')
$tailscale = Get-CellTailscale
if (-not $tailscale) { throw 'Tailscale is required.' }
if (-not $Phone) {
    $state = Get-CellTailscaleState $tailscale
    $peers = @($state.Peer.PSObject.Properties.Value | Where-Object {
        $_.OS -eq 'android' -and $_.Online -and $_.UserID -eq $state.Self.UserID
    })
    if ($peers.Count -ne 1) { throw 'Use -Phone with the Tailscale IPv4 address of the Android device to allow.' }
    $Phone = $peers[0].TailscaleIPs | Where-Object { $_ -match '^100\.' } | Select-Object -First 1
}
if (-not $Apk) {
    $builds = Join-Path (Split-Path -Parent $PSScriptRoot) 'outputs\cell-android'
    if (Test-Path -LiteralPath $builds) {
        $Apk = Get-ChildItem -LiteralPath $builds -Directory | ForEach-Object {
            $candidate = Join-Path $_.FullName 'HUMAN-Cell.apk'
            if (Test-Path -LiteralPath $candidate -PathType Leaf) { Get-Item -LiteralPath $candidate }
        } | Sort-Object LastWriteTime -Descending | Select-Object -First 1 -ExpandProperty FullName
    }
    if (-not $Apk) { $Apk = Join-Path $PSScriptRoot 'android\HUMAN-Cell.apk' }
}
if (-not $Apk -or -not (Test-Path -LiteralPath $Apk -PathType Leaf)) {
    throw 'Build the signed APK first with Install-Android.ps1, or supply its path with -Apk.'
}
$Apk = (Resolve-Path -LiteralPath $Apk).Path
& node.exe (Join-Path $PSScriptRoot 'android\serve-installer.mjs') $Apk $Phone $tailscale
if ($LASTEXITCODE -ne 0) { throw 'The Android download server stopped unexpectedly.' }
