# Install both signed APKs as one Android application. No build tools required.
[CmdletBinding()]
param(
    [string]$PackageDirectory = $PSScriptRoot,
    [string]$DeviceSerial,
    [string]$AdbPath,
    [switch]$IncludeMirror,
    [switch]$VerifyOnly,
    [switch]$CheckRunning
)
$ErrorActionPreference = 'Stop'
# Checking an active pair must never replace a running package.
if ($CheckRunning) {
    $VerifyOnly = $true
    $IncludeMirror = $true
}
$folder = (Resolve-Path -LiteralPath $PackageDirectory).ProviderPath
$base = Join-Path $folder 'HUMAN.apk'
$model = Join-Path $folder 'HUMAN-model.apk'
$mirror = Join-Path $folder 'HUMAN-Cell.apk'
$expected = @{}
$artifacts = @($base, $model)
if ($IncludeMirror) { $artifacts += $mirror }
foreach ($file in $artifacts) {
    $name = Split-Path -Leaf $file
    if (-not (Test-Path -LiteralPath $file -PathType Leaf) -or
        -not (Test-Path -LiteralPath "$file.sha256" -PathType Leaf)) {
        throw "The standalone package needs $name and its .sha256 file."
    }
    $hash = (Get-FileHash -Algorithm SHA256 -LiteralPath $file).Hash.ToLowerInvariant()
    if ([IO.File]::ReadAllText("$file.sha256").Trim() -cne "$hash  $name") {
        throw "Checksum mismatch for $name."
    }
    $expected[$name] = $hash
}
if (-not $AdbPath) {
    $exe = Get-Command adb.exe -ErrorAction SilentlyContinue
    if ($exe) { $AdbPath = $exe.Source }
    else {
        $roots = @($env:ANDROID_SDK_ROOT, $env:ANDROID_HOME, (Join-Path $env:LOCALAPPDATA 'Android\Sdk'),
                   (Join-Path ([Environment]::GetFolderPath('ProgramFilesX86')) 'Android\android-sdk'))
        $AdbPath = $roots | Where-Object { $_ } | ForEach-Object { Join-Path $_ 'platform-tools\adb.exe' } |
            Where-Object { Test-Path -LiteralPath $_ -PathType Leaf } | Select-Object -First 1
    }
}
if (-not $AdbPath) { throw 'Supply -AdbPath or install Android SDK Platform Tools.' }
$AdbPath = (Resolve-Path -LiteralPath $AdbPath).ProviderPath
$devices = @(& $AdbPath devices | ForEach-Object {
    if ($_ -match '^(\S+)\s+device\s*$') { $matches[1] }
})
if (-not $DeviceSerial) {
    if ($devices.Count -ne 1) { throw 'Select one authorized phone using -DeviceSerial.' }
    $DeviceSerial = $devices[0]
}
if ($devices -cnotcontains $DeviceSerial) { throw 'The selected phone is not connected and authorized.' }
function Invoke-StandaloneAdb([string[]]$Arguments) {
    $output = & $AdbPath -s $DeviceSerial @Arguments
    if ($LASTEXITCODE -ne 0) { throw "Android $($Arguments[0]) failed on the selected phone." }
    $output
}
$androidUser = ([string](Invoke-StandaloneAdb @('shell', 'am', 'get-current-user'))).Trim()
if ($androidUser -notmatch '^\d+$') { throw 'The current Android profile is unavailable.' }
$abis = ([string](Invoke-StandaloneAdb @('shell', 'getprop', 'ro.product.cpu.abilist'))).Trim() -split ','
if ($abis -notcontains 'arm64-v8a') { throw 'The standalone engine requires an ARM64 phone.' }

function Get-HumanRunningPair {
    # Restrict diagnostics to this Android user and the two application IDs.
    # Match the engine by parentage so an active job's children do not count
    # as additional listeners. Report no private paths, serials or process IDs.
    $packages = @(Invoke-StandaloneAdb @('shell', 'pm', 'list', 'packages', '--user', $androidUser, '-U', 'org.aicanada.human'))
    $uids = @{}
    foreach ($line in $packages) {
        if ($line.Trim() -cmatch '^package:(org\.aicanada\.human(?:\.cell)?)\s+uid:(\d+)$') {
            $uids[$matches[1]] = $matches[2]
        }
    }
    $localId = $uids['org.aicanada.human']
    $mirrorId = $uids['org.aicanada.human.cell']
    if ($uids.Count -ne 2 -or $localId -eq $mirrorId) { throw 'The apps need two distinct Android app IDs in this profile.' }
    $processes = @(Invoke-StandaloneAdb @('shell', "ps -A -o UID,PID,PPID,NAME | grep -E '^[[:space:]]*($localId|$mirrorId)[[:space:]]' || true"))
    $rows = foreach ($line in $processes) {
        if ($line.Trim() -match '^(\d+)\s+(\d+)\s+(\d+)\s+(\S+)$') {
            [pscustomobject]@{ Owner=$matches[1]; ProcessId=$matches[2]; Parent=$matches[3]; Name=$matches[4] }
        }
    }
    $localApp = @($rows | Where-Object { $_.Owner -eq $localId -and $_.Name -ceq 'org.aicanada.human' })
    $mirrorApp = @($rows | Where-Object { $_.Owner -eq $mirrorId -and $_.Name -ceq 'org.aicanada.human.cell' })
    if ($localApp.Count -ne 1 -or $mirrorApp.Count -ne 1) {
        throw 'Open both icons in this Android profile and wait for both workspaces to load.'
    }
    $launchers = @($rows | Where-Object { $_.Name -ceq 'libProot.so' })
    if ($launchers.Count -ne 1 -or $launchers[0].Owner -ne $localId -or $launchers[0].Parent -ne $localApp[0].ProcessId) {
        throw 'Expected one runtime launched by the green H only.'
    }
    $engine = @($rows | Where-Object {
        $_.Owner -eq $localId -and $_.Parent -eq $launchers[0].ProcessId -and $_.Name -cmatch '^python(?:3(?:\.\d+)?)?$'
    })
    if ($engine.Count -ne 1 -or ($rows | Where-Object { $_.Owner -eq $mirrorId -and $_.Name -like 'python*' })) {
        throw 'Expected one local CPU engine and no compute process owned by Mirror.'
    }
    $services = @(Invoke-StandaloneAdb @('shell', 'dumpsys', 'activity', 'services', 'org.aicanada.human/.cell.PhoneEngineService'))
    if (-not ($services -match "ServiceRecord\{\S+ u$androidUser org\.aicanada\.human/\.cell\.PhoneEngineService\b") -or
        -not ($services -match 'isForeground=true\s+foregroundId=4184\b')) {
        throw 'The standalone foreground service is unavailable. Wait for the phone CPU to start.'
    }
    return @($localId, $localApp[0].ProcessId, $mirrorId, $mirrorApp[0].ProcessId, $launchers[0].ProcessId, $engine[0].ProcessId) -join '/'
}

function Test-HumanInstalledFiles([string]$Package, [hashtable]$Components) {
    $files = @(Invoke-StandaloneAdb @('shell', 'pm', 'path', '--user', $androidUser, $Package))
    if ($files.Count -ne $Components.Count) { return $false }
    $seen = @{}
    foreach ($line in $files) {
        if ($line.Trim() -cnotmatch '^package:(/[a-zA-Z0-9~=+._/-]+/(base|split_humanmodel)\.apk)$') {
            throw 'Unexpected Android package path.'
        }
        $installed = $matches[1]
        $component = $matches[2]
        if ($seen.ContainsKey($component) -or -not $Components.ContainsKey($component)) { return $false }
        $seen[$component] = $true
        $checksum = ([string](Invoke-StandaloneAdb @('shell', 'sha256sum', $installed))).Trim().Split(' ')[0]
        if ($checksum -cnotmatch '^[a-f0-9]{64}$') { throw "Invalid installed checksum for $($Components[$component])." }
        if ($expected[$Components[$component]] -cne $checksum) { return $false }
    }
    return $true
}

if ($CheckRunning) { $startPair = Get-HumanRunningPair }
$localFiles = @{ base = 'HUMAN.apk'; split_humanmodel = 'HUMAN-model.apk' }
$mirrorFiles = @{ base = 'HUMAN-Cell.apk' }
$present = @(Invoke-StandaloneAdb @('shell', 'pm', 'list', 'packages', '--user', $androidUser, '-U', 'org.aicanada.human'))
# A repeated install must not kill an already matching app or interrupt a job.
# Inspect both packages before applying any required update.
$localReady = ($present -cmatch '^package:org\.aicanada\.human\s+uid:\d+\s*$') -and
    (Test-HumanInstalledFiles 'org.aicanada.human' $localFiles)
$mirrorReady = $IncludeMirror -and ($present -cmatch '^package:org\.aicanada\.human\.cell\s+uid:\d+\s*$') -and
    (Test-HumanInstalledFiles 'org.aicanada.human.cell' $mirrorFiles)
if (-not $localReady -and -not $VerifyOnly) {
    Write-Host 'Installing H.U.M.A.N and the local model together. Keep the USB cable connected.'
    Invoke-StandaloneAdb @('install-multiple', '--no-incremental', '--user', $androidUser, '-r', $base, $model)
    $localReady = Test-HumanInstalledFiles 'org.aicanada.human' $localFiles
}
if (-not $localReady) { throw 'Missing components or installed checksum mismatch for H.U.M.A.N and its model.' }
if ($IncludeMirror) {
    if (-not $mirrorReady -and -not $VerifyOnly) {
        Write-Host 'Installing the separate H.U.M.A.N Mirror icon.'
        Invoke-StandaloneAdb @('install', '--no-incremental', '--user', $androidUser, '-r', $mirror)
        $mirrorReady = Test-HumanInstalledFiles 'org.aicanada.human.cell' $mirrorFiles
    }
    if (-not $mirrorReady) { throw 'Missing app or installed checksum mismatch for Mirror.' }
    Write-Host 'Verified H.U.M.A.N Mirror. Open the blue monitor for the shared desktop.'
}
if ($CheckRunning) {
    if ($startPair -cne (Get-HumanRunningPair)) { throw 'An app or engine restarted while checking the installed files.' }
    Write-Host 'Both apps stayed running under separate IDs. Only H.U.M.A.N owns a CPU engine.'
}
Write-Host 'Verified the installed H.U.M.A.N app and model. Open the green H.'
