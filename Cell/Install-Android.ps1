# Build and optionally install the independent H.U.M.A.N app and the desktop mirror.
[CmdletBinding()]
param(
    [string]$HostAddress,
    [string]$SdkRoot,
    [string]$JdkRoot,
    [string]$AdbPath,
    [string]$DeviceSerial,
    [ValidateSet('Both','Human','Mirror')][string]$App = 'Both',
    [ValidateSet('4177','4182')][string]$MirrorPort = '4177',
    [switch]$Portable,
    [switch]$OnDevice,
    [string]$RuntimePackage,
    [switch]$Install,
    [Parameter(DontShow=$true)][ref]$BuildResult
)
$ErrorActionPreference = 'Stop'
$repo = Split-Path -Parent $PSScriptRoot
$source = Join-Path $PSScriptRoot 'android'
if ($RuntimePackage) {
    if (-not $OnDevice) { throw 'Use -RuntimePackage with -App Human -OnDevice.' }
    $RuntimePackage = (Resolve-Path -LiteralPath $RuntimePackage).Path
}
if ($OnDevice -and ($App -eq 'Mirror' -or $Portable -or $HostAddress)) {
    throw 'Use -OnDevice with -App Human or Both and no desktop address or -Portable.'
}
if ($App -eq 'Both') {
    if ($OnDevice -and -not $RuntimePackage) {
        throw 'For the standalone app and Mirror together, add -RuntimePackage with the local runtime folder.'
    }
    $directories = @{}
    foreach ($variant in @('Human', 'Mirror')) {
        $options = @{} + $PSBoundParameters
        if ($OnDevice) {
            # Finish both builds before updating a device. One installer will
            # pin the USB device and Android profile for the whole operation.
            $variantDirectory = $null
            $options.Install = $false
            $options.BuildResult = [ref]$variantDirectory
        }
        if ($variant -eq 'Mirror' -and $OnDevice) {
            $options.Remove('OnDevice')
            $options.Remove('RuntimePackage')
            $options.Portable = $true
        }
        $options.App = $variant
        & $PSCommandPath @options
        if ($OnDevice) { $directories[$variant] = $variantDirectory }
    }
    if ($OnDevice) {
        $pair = Join-Path $directories.Human 'Android'
        New-Item -ItemType Directory -Path $pair | Out-Null
        foreach ($name in @('HUMAN.apk', 'HUMAN-model.apk', 'HUMAN-Cell.apk')) {
            $directory = if ($name -eq 'HUMAN-Cell.apk') { $directories.Mirror } else { $directories.Human }
            $artifact = Join-Path $directory $name
            Copy-Item -LiteralPath $artifact, "$artifact.sha256" -Destination $pair
            $digest = (Get-FileHash -Algorithm SHA256 -LiteralPath (Join-Path $pair $name)).Hash.ToLowerInvariant()
            if ([IO.File]::ReadAllText((Join-Path $pair "$name.sha256")).Trim() -cne "$digest  $name") {
                throw "Invalid paired package copy for $name."
            }
        }
        $installer = Join-Path $directories.Human 'Install-Standalone.ps1'
        Copy-Item -LiteralPath $installer -Destination $pair
        Write-Host "Both apps are ready in $pair" -ForegroundColor Green
        if ($Install) {
            if (-not $AdbPath -and $SdkRoot) { $AdbPath = Join-Path $SdkRoot 'platform-tools\adb.exe' }
            & $installer -PackageDirectory $pair -AdbPath $AdbPath -DeviceSerial $DeviceSerial -IncludeMirror
        }
        if ($null -ne $BuildResult) { $BuildResult.Value = $pair }
    }
    return
}
$human = $App -eq 'Human'
$versionCode = '5'
$versionName = '1.3.1'
$package = if ($human) { 'org.aicanada.human' } else { 'org.aicanada.human.cell' }
$label = if ($human) { 'H.U.M.A.N' } else { 'H.U.M.A.N Mirror' }
$apkName = if ($human) { 'HUMAN.apk' } else { 'HUMAN-Cell.apk' }
$port = if ($human) { '4180' } else { $MirrorPort }
$iconColor = if ($human) { '#076352' } else { '#213E87' }

function Invoke-Native([string]$Program, [string[]]$Arguments) {
    & $Program @Arguments
    if ($LASTEXITCODE -ne 0) {
        throw "$(Split-Path -Leaf $Program) exited with code $LASTEXITCODE."
    }
}

if ($Portable -and $HostAddress) { throw 'Choose a portable APK or a preconfigured desktop address.' }
if ($Install -and -not $Portable -and -not $OnDevice -and -not $HostAddress) {
    . (Join-Path $PSScriptRoot 'Cell.Common.ps1')
    $tailscale = Get-CellTailscale
    if (-not $tailscale) { throw 'Tailscale is required. Supply its IPv4 address with -HostAddress.' }
    $state = Get-CellTailscaleState $tailscale
    if ($state.BackendState -ne 'Running') { throw 'Connect Tailscale before building Cell.' }
    $HostAddress = $state.Self.TailscaleIPs | Where-Object { $_ -match '^100\.' } | Select-Object -First 1
}
if ($HostAddress) {
    $address = $null
    if (-not [Net.IPAddress]::TryParse($HostAddress, [ref]$address) -or
        $address.AddressFamily -ne [Net.Sockets.AddressFamily]::InterNetwork) {
        throw 'HostAddress must be a Tailscale IPv4 address.'
    }
    $octets = $address.GetAddressBytes()
    if ($octets[0] -ne 100 -or $octets[1] -lt 64 -or $octets[1] -gt 127) {
        throw 'HostAddress must be in the Tailscale IPv4 range.'
    }
    $HostAddress = $address.ToString()
}
$initialOrigin = if ($RuntimePackage) { 'http://127.0.0.1:4184' } elseif ($OnDevice) { 'http://127.0.0.1:4181' } elseif ($HostAddress) { "http://${HostAddress}:$port" } else { '' }

if (-not $SdkRoot) {
    $SdkRoot = @($env:ANDROID_SDK_ROOT, $env:ANDROID_HOME,
        (Join-Path $env:LOCALAPPDATA 'Android\Sdk'),
        (Join-Path ${env:ProgramFiles(x86)} 'Android\android-sdk')) |
        Where-Object { $_ -and (Test-Path -LiteralPath (Join-Path $_ 'platforms\android-35\android.jar')) } |
        Select-Object -First 1
}
if (-not $JdkRoot) {
    $jdkParent = Join-Path ${env:ProgramFiles(x86)} 'Android\openjdk'
    $installed = @(Get-ChildItem -LiteralPath $jdkParent -Directory -ErrorAction SilentlyContinue |
        Sort-Object Name -Descending | ForEach-Object FullName)
    $JdkRoot = @($env:JAVA_HOME) + $installed | Where-Object {
        $_ -and (Test-Path -LiteralPath (Join-Path $_ 'bin\javac.exe'))
    } | Select-Object -First 1
}
if (-not $SdkRoot -or -not $JdkRoot) {
    throw 'Install Android SDK platform 35, build-tools 35.0.0 and JDK 17; or pass -SdkRoot and -JdkRoot.'
}
$tools = Join-Path $SdkRoot 'build-tools\35.0.0'
$androidJar = Join-Path $SdkRoot 'platforms\android-35\android.jar'
$javaBin = Join-Path $JdkRoot 'bin'
$aapt = Join-Path $tools 'aapt2.exe'
$d8 = Join-Path $tools 'd8.bat'
$align = Join-Path $tools 'zipalign.exe'
$signer = Join-Path $tools 'apksigner.bat'
$javac = Join-Path $javaBin 'javac.exe'
$jar = Join-Path $javaBin 'jar.exe'
$keytool = Join-Path $javaBin 'keytool.exe'
foreach ($tool in @($androidJar, $aapt, $d8, $align, $signer, $javac, $jar, $keytool)) {
    if (-not (Test-Path -LiteralPath $tool -PathType Leaf)) { throw "Missing build dependency: $tool" }
}
if ($Install) {
    if (-not $AdbPath) { $AdbPath = Join-Path $SdkRoot 'platform-tools\adb.exe' }
    if (-not (Test-Path -LiteralPath $AdbPath -PathType Leaf)) { throw 'ADB was not found.' }
    if (-not $DeviceSerial) {
        $devices = @(& $AdbPath devices | ForEach-Object {
            if ($_ -match '^(\S+)\s+device\s*$') { $matches[1] }
        })
        if ($devices.Count -ne 1) { throw 'Connect exactly one authorized device or pass -DeviceSerial.' }
        $DeviceSerial = $devices[0]
    }
    if ((& $AdbPath -s $DeviceSerial get-state).Trim() -ne 'device') { throw 'The selected Android device is unavailable.' }
    $androidUser = (& $AdbPath -s $DeviceSerial shell am get-current-user | Out-String).Trim()
    if ($androidUser -notmatch '^\d+$') { throw 'Could not identify the active Android profile.' }
    if ($human -and -not $RuntimePackage) {
        $installed = @(& $AdbPath -s $DeviceSerial shell pm path --user $androidUser $package)
        if ($installed -match '/split_humanmodel\.apk$') {
            throw 'The standalone app already has its model. Update it with -OnDevice -RuntimePackage or use -App Mirror to update only Mirror.'
        }
    }
}

# A new local build directory preserves previous APKs. The private signing key and
# machine-specific URL never enter source control.
$build = Join-Path $repo ('outputs\cell-android\' + (Get-Date -Format 'yyyyMMdd-HHmmss') + '-' + [Guid]::NewGuid().ToString('N').Substring(0,8))
$resources = Join-Path $build 'res'
$assets = Join-Path $build 'assets'
$generated = Join-Path $build 'generated'
$classes = Join-Path $build 'classes'
$dex = Join-Path $build 'dex'
New-Item -ItemType Directory -Path $build, $generated, $classes, $dex | Out-Null
Copy-Item -LiteralPath (Join-Path $source 'res') -Destination $resources -Recurse
Copy-Item -LiteralPath (Join-Path $source 'assets') -Destination $assets -Recurse
Copy-Item -LiteralPath (Join-Path $repo 'game-ui\mp4.js') -Destination (Join-Path $assets 'mp4.js')
Copy-Item -LiteralPath (Join-Path $source "icons\$App.xml") -Destination (Join-Path $resources 'drawable\app_mark.xml')

@"
<resources>
    <string name="cell_origin" translatable="false">$initialOrigin</string>
    <string name="app_name" translatable="false">$label</string>
    <color name="icon_background">$iconColor</color>
</resources>
"@ | Set-Content -LiteralPath (Join-Path $resources 'values\endpoint.xml') -Encoding UTF8
if ($human) {
    Invoke-Native (Get-Command python -ErrorAction Stop).Source @('-B', (Join-Path $source 'build_assets.py'), $assets)
}

$localState = Join-Path $env:LOCALAPPDATA 'Humanitys-Last-Disease\Android'
New-Item -ItemType Directory -Force -Path $localState | Out-Null
$keystore = Join-Path $localState 'cell-signing.p12'
$passwordFile = Join-Path $localState 'cell-signing-password.txt'
if (-not (Test-Path -LiteralPath $passwordFile)) {
    if (Test-Path -LiteralPath $keystore) { throw 'The existing local signing key needs its password file.' }
    $bytes = New-Object byte[] 32
    $rng = [Security.Cryptography.RandomNumberGenerator]::Create()
    try { $rng.GetBytes($bytes) } finally { $rng.Dispose() }
    [IO.File]::WriteAllText($passwordFile, [Convert]::ToBase64String($bytes), [Text.Encoding]::ASCII)
}

$oldJavaHome = $env:JAVA_HOME
$oldPath = $env:Path
$env:JAVA_HOME = $JdkRoot
$env:Path = "$javaBin;$oldPath"
try {
    if (-not (Test-Path -LiteralPath $keystore)) {
        Invoke-Native $keytool @('-genkeypair', '-storetype', 'PKCS12', '-keystore', $keystore,
            '-storepass:file', $passwordFile, '-alias', 'human-cell', '-keyalg', 'RSA', '-keysize', '2048',
            '-validity', '10000', '-dname', 'CN=PROJECT H.U.M.A.N Cell')
    }
    $compiled = Join-Path $build 'resources.zip'
    $unsigned = Join-Path $build 'unsigned.apk'
    $aligned = Join-Path $build 'aligned.apk'
    $apk = Join-Path $build $apkName
    $manifest = Join-Path $source 'AndroidManifest.xml'
    if ($RuntimePackage) {
        $python = (Get-Command python -ErrorAction Stop).Source
        Push-Location -LiteralPath $repo
        try { Invoke-Native $python @('-B', '-m', 'Cell.android.embedded', $build) }
        finally { Pop-Location }
        $manifest = Join-Path $build 'Embedded.xml'
        $split = Join-Path $build 'model-unsigned.apk'
        $signedSplit = Join-Path $build 'HUMAN-model.apk'
        Invoke-Native $aapt @('link', '-o', $split, '-I', $androidJar, '--manifest', (Join-Path $build 'Model.xml'),
            '--version-code', $versionCode, '--version-name', $versionName)
    }
    Invoke-Native $aapt @('compile', '--dir', $resources, '-o', $compiled)
    Invoke-Native $aapt @('link', '-o', $unsigned, '-I', $androidJar, '--manifest', $manifest,
        '--java', $generated, '--version-code', $versionCode, '--version-name', $versionName, '--rename-manifest-package', $package,
        '--custom-package', 'org.aicanada.human.cell', '-A', $assets, $compiled)
    $javaFiles = @(Get-ChildItem -LiteralPath (Join-Path $source 'src'), $generated -Recurse -Filter '*.java' | ForEach-Object FullName)
    Invoke-Native $javac (@('-Xlint:deprecation', '-Werror', '-encoding', 'UTF-8', '--release', '8', '-classpath', $androidJar, '-d', $classes) + $javaFiles)
    $classJar = Join-Path $build 'classes.jar'
    Invoke-Native $jar @('cf', $classJar, '-C', $classes, '.')
    Invoke-Native $d8 @('--min-api', '29', '--lib', $androidJar, '--output', $dex, $classJar)
    Add-Type -AssemblyName System.IO.Compression
    Add-Type -AssemblyName System.IO.Compression.FileSystem
    $archive = [IO.Compression.ZipFile]::Open($unsigned, [IO.Compression.ZipArchiveMode]::Update)
    try {
        [void][IO.Compression.ZipFileExtensions]::CreateEntryFromFile($archive, (Join-Path $dex 'classes.dex'), 'classes.dex', [IO.Compression.CompressionLevel]::NoCompression)
    } finally { $archive.Dispose() }
    if ($RuntimePackage) {
        Push-Location -LiteralPath $repo
        try { Invoke-Native $python @('-B', '-m', 'Cell.android.embedded', $build, '--runtime', $RuntimePackage) }
        finally { Pop-Location }
        $modelAligned = Join-Path $build 'model-aligned.apk'
        Invoke-Native $align @('-f', '4', $split, $modelAligned)
        Invoke-Native $signer @('sign', '--ks', $keystore, '--ks-key-alias', 'human-cell', '--ks-pass', "file:$passwordFile", '--out', $signedSplit, $modelAligned)
        Invoke-Native $signer @('verify', '--verbose', $signedSplit)
        $splitHash = (Get-FileHash -LiteralPath $signedSplit -Algorithm SHA256).Hash.ToLowerInvariant()
        [IO.File]::WriteAllText("$signedSplit.sha256", "$splitHash  HUMAN-model.apk" + [char]10, [Text.Encoding]::ASCII)
        Write-Host "Model split: $signedSplit" -ForegroundColor Green
    }
    Invoke-Native $align @('-f', '4', $unsigned, $aligned)
    Invoke-Native $signer @('sign', '--ks', $keystore, '--ks-key-alias', 'human-cell', '--ks-pass', "file:$passwordFile", '--out', $apk, $aligned)
    Invoke-Native $signer @('verify', '--verbose', $apk)
    if ($human) {
        Invoke-Native (Get-Command python -ErrorAction Stop).Source @('-B', (Join-Path $source 'build_assets.py'), '--verify', $apk)
    }
    $hash = (Get-FileHash -LiteralPath $apk -Algorithm SHA256).Hash.ToLowerInvariant()
    [IO.File]::WriteAllText("$apk.sha256", "$hash  $apkName" + [char]10, [Text.Encoding]::ASCII)
    if ($RuntimePackage) {
        Copy-Item -LiteralPath (Join-Path $source 'Install-Standalone.ps1') -Destination $build
    }
    if ($Install) {
        if ($RuntimePackage) {
            & (Join-Path $source 'Install-Standalone.ps1') -PackageDirectory $build -AdbPath $AdbPath -DeviceSerial $DeviceSerial
        } else {
            Invoke-Native $AdbPath @('-s', $DeviceSerial, 'install', '--no-incremental', '--user', $androidUser, '-r', $apk)
        }
        Invoke-Native $AdbPath @('-s', $DeviceSerial, 'shell', 'pm', 'path', '--user', $androidUser, $package)
    }
    Write-Host "APK: $apk" -ForegroundColor Green
    if ($null -ne $BuildResult) { $BuildResult.Value = $build }
} finally {
    $env:JAVA_HOME = $oldJavaHome
    $env:Path = $oldPath
}
