# H.U.M.A.N on iPhone

| Home Screen icon | How it opens | Where jobs run |
| --- | --- | --- |
| Green H · **H.U.M.A.N** | Experimental ARM64 machine in UTM SE | On the phone, inside the virtual machine |
| Blue monitor · **H.U.M.A.N Mirror** | Safari shortcut to a trusted desktop | On the desktop |

The experimental package is a local UTM machine. There is no native iOS
installer in this folder. ARM64 virtual machine tests cannot establish
compatibility, performance or memory limits on a particular iPhone.
[UTM SE uses an interpreter](https://docs.getutm.app/installation/ios/).
Expect slow startup and computation. Test a small job before relying on it.

## Install the local workspace

1. Install [UTM SE](https://docs.getutm.app/installation/ios/) from the App Store.
   Check the available memory and storage before importing. The package asks
   for 3,072 MiB of guest RAM and two virtual CPUs. iOS must also fit the
   emulator. The expandable disk has a 32 GiB limit and includes a 6 GiB
   swap file. Leave space for both the download and its extracted copy, the
   import and subsequent work.
2. Obtain `H.U.M.A.N.utm.zip` and its matching `.sha256` from the same trusted
   build. Verify the archive before transferring it using AirDrop or Files.
   For example, compare the output of these PowerShell commands.

   ```powershell
   Get-FileHash -Algorithm SHA256 -LiteralPath .\H.U.M.A.N.utm.zip
   Get-Content -LiteralPath .\H.U.M.A.N.utm.zip.sha256
   ```

3. In Files, tap the ZIP to extract it. Open the resulting
   `H.U.M.A.N.utm` package in UTM SE and import it. Keep the original until
   the imported copy starts successfully.
4. Start **H.U.M.A.N**. Wait for the local workspace to open and choose
   **Machines**. Confirm the phone CPU indicator, two threads and the
   installed tools. The engine listens on `127.0.0.1:4181` inside this
   guest. Leave the emulator in front while a job runs.
5. For the green icon, use [UTM's Start Virtual Machine action](https://docs.getutm.app/advanced/remote-control/)
   in Shortcuts if your version offers it. Select **H.U.M.A.N**, add the
   shortcut to the Home Screen and use the supplied green H image.
   Otherwise launch it from inside UTM SE.

The guest runs as an unprivileged user with a local browser and a private
disk. SSH, shared folders, shared clipboard and inbound port forwards are
disabled. Networking is available for optional online services. Protect the
phone with a passcode. The guest opens automatically, and its disk can
contain saved work and provider settings. Keep it private.

The guest uses a CPU renderer for the main 3D viewer. Drag to rotate,
use the zoom buttons and save the current view as a PNG. Automatic rotation
starts paused. The CPU viewer draws a backbone trace for the cartoon option.
It omits WebGL-specific lighting effects. Mirror uses the desktop interface.

## Use Mirror alongside it

Start the [shared desktop window](../README.md#shared-game-ui-on-4177).
Connect the iPhone to Tailscale under the same account, open the printed
link in Safari, choose [Add to Home Screen](https://support.apple.com/guide/iphone/open-as-web-app-iphea86e5236/ios)
and name it **H.U.M.A.N Mirror**. Only this icon follows desktop navigation.
Safari downloads and the guest's private files stay separate.

[iOS may suspend background work](https://developer.apple.com/documentation/UIKit/about-the-background-execution-sequence).
Switching to Mirror can pause local computation. Return to UTM SE to check
progress before retrying a request. A desktop job can continue on the
desktop while the local workspace is in front. Save your work and shut the
guest down cleanly before moving its disk.

## Build and verify

Use a Linux or WSL environment with Python 3.11+, Git, curl, gpgv, Ubuntu
cloud image signing keys, genisoimage, QEMU ARM64, qemu-img and AAVMF.
From the repository root, supply a trusted, verified
[ARM64 runtime package](../phone_package.py) and a **new** build directory.

```bash
bash Cell/ios/build.sh /path/to/phone-runtime /path/to/new-build
```

The builder verifies the Ubuntu image against its signed checksums, copies
the local model and runtime and prepares the guest under QEMU. It verifies
the filesystem image format, flattens the disk, tests the ZIP and writes
`package/H.U.M.A.N.utm.zip` and its digest. Nothing is uploaded.

Run `python -B -m unittest Cell.tests.test_phone_packages` for the packaging
checks. Use `node Cell/ios/check_viewer.mjs <browser-executable>` with
Chrome or Edge to test rendering, frame selection, rotation, zoom, PNG
output and isolation from the Android and Mirror pages. This uses a
disposable browser profile and bundled sample data.

For a device acceptance test, disconnect the desktop and check the
local CPU in **Machines**. Open a saved file and restart the guest. After
reconnecting, change tabs through Mirror and check that the local selection
and file survive. Record the iPhone model, iOS version, available memory
and any suspension or restart before claiming device support.
