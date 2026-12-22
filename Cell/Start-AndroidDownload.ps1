# Serve one locally built Android APK to the selected same-owner Android peer.
[CmdletBinding()]
param([string]$Phone, [string]$Apk, [ValidateSet('Human','Mirror')][string]$App = 'Mirror')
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
$apkName = if ($App -eq 'Human') { 'HUMAN.apk' } else { 'HUMAN-Cell.apk' }
if (-not $Apk) {
    $builds = Join-Path (Split-Path -Parent $PSScriptRoot) 'outputs\cell-android'
    if (Test-Path -LiteralPath $builds) {
        $Apk = Get-ChildItem -LiteralPath $builds -Directory | ForEach-Object {
            $candidate = Join-Path $_.FullName $apkName
            if (Test-Path -LiteralPath $candidate -PathType Leaf) { Get-Item -LiteralPath $candidate }
        } | Sort-Object LastWriteTime -Descending | Select-Object -First 1 -ExpandProperty FullName
    }
    # Older checkouts can contain an APK from before the two apps were split.
    # Use only an explicit path or a local build for automatic transfers.
}
if (-not $Apk -or -not (Test-Path -LiteralPath $Apk -PathType Leaf)) {
    throw 'Build the signed APK first with Install-Android.ps1, or supply its path with -Apk.'
}
$Apk = (Resolve-Path -LiteralPath $Apk).Path
if ((Split-Path -Leaf $Apk) -cne $apkName) {
    throw "Select the matching $apkName and its .sha256 file for $App."
}
if ((Split-Path -Leaf $Apk) -eq 'HUMAN-model.apk' -or
    ((Split-Path -Leaf $Apk) -eq 'HUMAN.apk' -and
        (Test-Path -LiteralPath (Join-Path (Split-Path -Parent $Apk) 'HUMAN-model.apk')))) {
    throw 'This build has two signed APKs. Use Cell\android\Install-Standalone.ps1 -PackageDirectory <build folder> to install both together.'
}
& node.exe (Join-Path $PSScriptRoot 'android\serve-installer.mjs') $Apk $Phone $tailscale
if ($LASTEXITCODE -ne 0) { throw 'The Android download server stopped unexpectedly.' }
