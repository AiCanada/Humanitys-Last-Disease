# Share one window with Android or iOS, or serve the independent Android app.
[CmdletBinding()]
param([string]$Phone, [string]$Browser, [ValidateSet('4177','4182')][string]$MirrorPort = '4177',
    [ValidateSet('4175','4183')][string]$DesktopPort = '4183',
    [switch]$Independent, [string]$SecondPhone)
$ErrorActionPreference = 'Stop'
if ($PSBoundParameters.ContainsKey('SecondPhone') -and
        ($Independent -or -not $Phone -or -not $SecondPhone -or $Phone -eq $SecondPhone)) {
    throw 'For two Mirror windows, specify different -Phone and -SecondPhone addresses.'
}
. (Join-Path $PSScriptRoot 'Cell.Common.ps1')
$tailscale = Get-CellTailscale
if (-not $tailscale) { throw 'Tailscale is required.' }
if (-not $Phone) {
    $status = Get-CellTailscaleState $tailscale
    $peers = @(Get-CellPhones $status | Where-Object {
        $_.Online -and $_.UserID -eq $status.Self.UserID -and
        (-not $Independent -or $_.OS -eq 'android')
    })
    if ($peers.Count -ne 1) {
        $kind = if ($Independent) { 'Android' } else { 'Android or iOS' }
        throw "Use -Phone with the Tailscale IPv4 address of the $kind device to allow."
    }
    $Phone = $peers[0].TailscaleIPs | Where-Object { $_ -match '^100\.' } | Select-Object -First 1
}
if ($Independent) {
    $Browser = '-'
    if ($PSBoundParameters.ContainsKey('MirrorPort') -or $PSBoundParameters.ContainsKey('DesktopPort')) {
        throw 'The independent app uses port 4180 with the service on 4181.'
    }
} elseif (-not $Browser) {
    $Browser = @(
        (Join-Path $env:ProgramFiles 'Google\Chrome\Application\chrome.exe')
        (Join-Path ${env:ProgramFiles(x86)} 'Microsoft\Edge\Application\msedge.exe')
    ) | Where-Object { Test-Path -LiteralPath $_ } | Select-Object -First 1
}
if (-not $Browser -or -not $Phone) { throw 'Supply -Browser and -Phone.' }
if ($DesktopPort -eq '4175') {
    throw 'Ports 4174 and 4175 are reserved for another program. Use -DesktopPort 4183.'
}
$version = [version](& node.exe -p 'process.versions.node')
if ($version -lt [version]'24.2.0') { throw 'Shared Cell needs Node.js 24.2 or later.' }
$port = if ($Independent) { '4180' } else { $MirrorPort }
$relayArgs = @($Browser, $Phone, $tailscale, $port, $DesktopPort)
if ($SecondPhone) { $relayArgs += $SecondPhone }
& node.exe (Join-Path $PSScriptRoot 'shared.mjs') @relayArgs
if ($LASTEXITCODE -ne 0) { throw 'Shared Cell stopped unexpectedly.' }
