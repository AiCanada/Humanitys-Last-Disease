# H.U.M.A.N for Android

[**Download the signed Android APK**](https://raw.githubusercontent.com/AiCanada/Humanitys-Last-Disease/main/Cell/android/HUMAN-Cell.apk) (Android 10 or later) · [SHA-256 checksum](HUMAN-Cell.apk.sha256).

The app displays the full Game UI in its own immersive window. Generation,
screening and other compute jobs use the connected desktop's configured programs
and GPU. The APK accepts a Tailscale desktop address on first launch, so the same
download works with different installations.

## Connect and install

1. On the Windows desktop, install Humanity's Last Disease using the
   [Windows installer](../../Install%20of%20Humanity%27s%20Last%20Disease.cmd).
2. Install and connect Tailscale on the desktop and Android phone using the same
   account. Install Node.js 24.2 or later and Chrome or Edge on the desktop.
3. From the project directory, launch Game UI on port 4175 and then start
   Shared Cell in a separate PowerShell window.

   ```powershell
   .\scripts\Start-GameUI.ps1 -Port 4175
   .\Cell\Start-SharedCell.ps1
   ```

   If several Android devices are online, pass `-Phone <phone-tailscale-ipv4>`.
   The launcher prints a mirror address such as `http://100.64.0.1:4177/`.
4. Download and install the APK on the phone. Open **H.U.M.A.N** and enter the
   desktop address printed by Shared Cell. The desktop window and Tailscale
   connection stay running while the phone uses the app.

Swipe from a screen edge to reveal Android's system bars. To switch desktop
connections, use **Change desktop** on the connection screen or Back from the
root page. File exports are saved in `Downloads/H.U.M.A.N`.

## Browser-only mirror

Follow the [Shared Cell setup](../README.md#shared-game-ui-on-4177) and open the
printed mirror address in Chrome on the phone. This route uses the browser
directly, with no Android APK installation.

## Build or install from source

On Windows with JDK 17 and Android SDK platform 35 and build-tools 35.0.0,
run the installer script from the project root. For a desktop-independent APK:

```powershell
.\Cell\Install-Android.ps1 -Portable
```

The script signs a new APK under `outputs/cell-android/`. For an authorized USB
device, add `-Install`; omitting `-Portable` with `-Install` preconfigures the
current desktop address. Use `-HostAddress` to preconfigure a specific Tailscale
IPv4 address, and `-SdkRoot`, `-JdkRoot` or `-DeviceSerial` to select an existing
installation or device. The signing key stays in the local user's application
data directory. Android app updates require the same signing key.
