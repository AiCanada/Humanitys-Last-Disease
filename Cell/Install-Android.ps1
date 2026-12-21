# Build and optionally install the standalone Cell client for the shared Game UI.
[CmdletBinding()]
param(
    [string]$HostAddress,
    [string]$SdkRoot,
    [string]$JdkRoot,
    [string]$AdbPath,
    [string]$DeviceSerial,
    [switch]$Portable,
    [switch]$Install
)
$ErrorActionPreference = 'Stop'
$repo = Split-Path -Parent $PSScriptRoot
$source = Join-Path $PSScriptRoot 'android'

function Invoke-Native([string]$Program, [string[]]$Arguments) {
    & $Program @Arguments
    if ($LASTEXITCODE -ne 0) {
        throw "$(Split-Path -Leaf $Program) exited with code $LASTEXITCODE."
    }
}

if ($Portable -and $HostAddress) { throw 'Choose a portable APK or a preconfigured desktop address.' }
if ($Install -and -not $Portable -and -not $HostAddress) {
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
$initialOrigin = if ($HostAddress) { "http://${HostAddress}:4177" } else { '' }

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
}

# A new local build directory preserves previous APKs. The private signing key and
# machine-specific URL never enter source control.
$build = Join-Path $repo ('outputs\cell-android\' + (Get-Date -Format 'yyyyMMdd-HHmmss') + '-' + [Guid]::NewGuid().ToString('N').Substring(0,8))
$resources = Join-Path $build 'res'
$generated = Join-Path $build 'generated'
$classes = Join-Path $build 'classes'
$dex = Join-Path $build 'dex'
New-Item -ItemType Directory -Path $build, $generated, $classes, $dex | Out-Null
Copy-Item -LiteralPath (Join-Path $source 'res') -Destination $resources -Recurse
New-Item -ItemType Directory -Path (Join-Path $resources 'drawable-nodpi') | Out-Null

@"
<resources><string name="cell_origin" translatable="false">$initialOrigin</string></resources>
"@ | Set-Content -LiteralPath (Join-Path $resources 'values\endpoint.xml') -Encoding UTF8
$python = (Get-Command python -ErrorAction Stop).Source
Invoke-Native $python @('-B', '-c', 'import sys; from pathlib import Path; sys.path.insert(0, sys.argv[1]); from cell_pages import png_icon; Path(sys.argv[2]).write_bytes(png_icon(192))', $PSScriptRoot, (Join-Path $resources 'drawable-nodpi\human_icon.png'))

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
    $apk = Join-Path $build 'HUMAN-Cell.apk'
    Invoke-Native $aapt @('compile', '--dir', $resources, '-o', $compiled)
    Invoke-Native $aapt @('link', '-o', $unsigned, '-I', $androidJar, '--manifest', (Join-Path $source 'AndroidManifest.xml'),
        '--java', $generated, '--version-code', '2', '--version-name', '1.1.0', '-A', (Join-Path $source 'assets'), $compiled)
    $javaFiles = @(Get-ChildItem -LiteralPath (Join-Path $source 'src'), $generated -Recurse -Filter '*.java' | ForEach-Object FullName)
    Invoke-Native $javac (@('-encoding', 'UTF-8', '--release', '8', '-classpath', $androidJar, '-d', $classes) + $javaFiles)
    $classJar = Join-Path $build 'classes.jar'
    Invoke-Native $jar @('cf', $classJar, '-C', $classes, '.')
    Invoke-Native $d8 @('--min-api', '29', '--lib', $androidJar, '--output', $dex, $classJar)
    Add-Type -AssemblyName System.IO.Compression
    Add-Type -AssemblyName System.IO.Compression.FileSystem
    $archive = [IO.Compression.ZipFile]::Open($unsigned, [IO.Compression.ZipArchiveMode]::Update)
    try {
        [void][IO.Compression.ZipFileExtensions]::CreateEntryFromFile($archive, (Join-Path $dex 'classes.dex'), 'classes.dex', [IO.Compression.CompressionLevel]::NoCompression)
    } finally { $archive.Dispose() }
    Invoke-Native $align @('-f', '4', $unsigned, $aligned)
    Invoke-Native $signer @('sign', '--ks', $keystore, '--ks-key-alias', 'human-cell', '--ks-pass', "file:$passwordFile", '--out', $apk, $aligned)
    Invoke-Native $signer @('verify', '--verbose', $apk)
    if ($Install) {
        Invoke-Native $AdbPath @('-s', $DeviceSerial, 'install', '-r', $apk)
        Invoke-Native $AdbPath @('-s', $DeviceSerial, 'shell', 'pm', 'path', 'org.aicanada.human.cell')
    }
    Write-Host "APK: $apk" -ForegroundColor Green
} finally {
    $env:JAVA_HOME = $oldJavaHome
    $env:Path = $oldPath
}
