# H.U.M.A.N for Android

| Icon | Installer | Work and files |
| --- | --- | --- |
| Green H · **H.U.M.A.N** | `HUMAN.apk` and `HUMAN-model.apk` together | Runs on the phone. Exports go to `Downloads/H.U.M.A.N/Standalone`. |
| Blue monitor · **H.U.M.A.N Mirror** | `HUMAN-Cell.apk` | Controls the shared desktop window. Exports go to `Downloads/H.U.M.A.N/Mirror`. |

## Standalone

Use an ARM64 Android 10 or newer device. Allow about 10 GB of free storage
for installation, the private runtime, model and working space. Large jobs need
additional memory and storage. The green H starts the engine when opened.
The phone can run the base model with the USB cable disconnected and desktop
off. Optional online services use the providers you configure.

### Install both icons

1. Use a trusted local build. Keep all three APKs, their matching `.sha256`
   files and `Install-Standalone.ps1` in the same directory. The two standalone
   APKs make **one app**. Installing the base alone leaves the model out.
2. Connect the phone to a Windows computer with Android SDK Platform Tools.
   Authorize USB debugging on the selected phone. In PowerShell, open the
   package directory and run the following commands. Use
   `-DeviceSerial <serial>` on each command when several phones are connected.

   ```powershell
   .\Install-Standalone.ps1 -IncludeMirror
   .\Install-Standalone.ps1 -IncludeMirror -VerifyOnly
   ```

   Omit `-IncludeMirror` for the green H alone. The installer checks the files
   before installation and rereads the installed APK hashes from that Android
   profile. Obtain the checksums from the same trusted build. An update must
   use the original signing key. Close active jobs before installing an update.
   If an app already matches the signed files, the installer skips it. Updating
   only Mirror therefore leaves a matching local engine and its work running.
3. Open **H.U.M.A.N** and wait for the CPU indicator. **Machines** shows the
   phone's engine and saved test results. **Check installed tools** lists
   installed dependencies for each category. This check cannot validate
   scientific results or guarantee that each model fits in device memory.
4. Open **H.U.M.A.N Mirror** and enter the link from
   [the desktop launcher](../README.md#shared-game-ui-on-4177). Keep that
   desktop window and relay open while using Mirror.

### Run both together

The apps have separate Android IDs, storage and navigation histories. The
standalone server listens only on the phone's loopback port `4184`. Its
per-launch session belongs to the green H. Mirror uses the selected
Tailscale peer and port `4177` or `4182`. Only Mirror follows desktop tabs.
Switching apps does not submit a job or copy a form between workspaces.
Closing Mirror leaves the local engine alone.

To check a running pair over authorized USB, open both apps, wait for the
phone CPU and Mirror page to load, then run this command from the package
directory. Select the intended phone with `-DeviceSerial <serial>` if needed.

```powershell
.\Install-Standalone.ps1 -CheckRunning
```

This read-only check verifies all three APKs and compares the Android app IDs,
processes and foreground service before and after verification. It expects
one runtime and one CPU engine owned by the green H. It never installs,
starts or stops an app. To check tab isolation, leave the green H on
**Machines**, change the desktop tab and confirm that only Mirror follows.

Tap **CPU → Stop engine** to stop the local process. This interrupts local
jobs. Completed archives stay on the phone. Open the green H to start the
engine again. Do not clear app data or uninstall it to update the program.

## Build from source

Use Python 3.11 or newer, a JDK 17 toolchain, Android SDK platform 35 and
build-tools 35.0.0. From the repository root, point the build at the verified
ARM64 runtime package prepared by [the package builder](../phone_package.py).
The package needs the pinned model and configuration, clean ARM64 runtime
archives and a matching manifest. The build uses the current workspace source.

```powershell
.\Cell\Install-Android.ps1 -App Both -OnDevice -RuntimePackage <runtime-directory>
```

Both builds finish and pass signature verification before the script assembles
the seven files in a new `Android` directory under `outputs/cell-android/`.
The final line gives its location. Add `-Install -DeviceSerial <serial>` to
install both from that directory on the same phone and Android profile.
Use `-App Human` with the same runtime arguments for just the standalone app.
Use `-App Mirror -Portable` for just Mirror. Keep the signing key private.

## Mirror

Use a working desktop installation, Node.js 24.2 or newer, Chrome or Edge,
and Tailscale on the phone and desktop under the same account. Select only
a trusted phone. Mirror can read the desktop archive, change settings and
start or stop jobs. Use the [standard shared window](../README.md#shared-game-ui-on-4177)
or start a dedicated one from the repository root as follows.

1. For a separate Mirror session, start a fresh Game UI service on port
   `4183`. Existing sessions and their active jobs keep running.

   ```powershell
   wsl.exe -d Ubuntu -- .venv/bin/python -B game-ui/serve.py --port 4183
   ```

2. Start the shared window in a separate terminal.

   ```powershell
   .\Cell\Start-SharedCell.ps1 -Phone <phone-ipv4> -MirrorPort 4182 -DesktopPort 4183
   ```

3. In **H.U.M.A.N Mirror**, enter the full printed URL including `:4182`.
   Keep the shared window open. To switch connections, use **Change desktop**
   or press Back from the root page.

Ports 4174 and 4175 are reserved for another program. To use
[the standard shared session](../README.md#shared-game-ui-on-4177)
with Game UI already on `4183`, omit both port options. Entering just the
desktop IP in Mirror selects the default phone port `4177`. Each phone port
can serve a separate phone and window. Only the selected tab follows the window.
Form entries, scroll position and downloads stay on the device where you used them.

If the desktop at 4183 is outdated, leave its active jobs alone and select
an up-to-date Game UI on 4176 with `-DesktopPort 4176`. The launcher checks
the interface version and required scripts before opening the shared window.

For [browser access](../README.md#phone-browser-access), open the same Mirror
URL in Chrome on Android or Safari on iPhone.

## Edited structures on the phone

In the standalone app, **Edit Structure** opens the tools in **Manual Edits / Hotspots**.
Choose another tab to pause. Return to the editor to resume with the same
working copy and history. Choose **Finish** to save, discard or keep editing.

In **Cell CPU** and **Desktop Mirror**, tap **+** or spread two fingers
to zoom up to **32×** the fitted view. At close range the drawing can
cover the tabs. The zoom number stays visible when you turn the phone.
Slide two fingers together to pan or use the arrows
under **Camera → Pan**. Select **Camera** first when editing. Tap
**X**, **Y** or **Z** below the drawing to face that axis. The same
letter switches sides, for example from **+X** to **−X**. The buttons
give you more room to tap in close-up and fullscreen. **Restore
viewer size** brings the tabs back and keeps your angle. **Reset view**
also restores the original angle.

Results opens with **Ribbons and atoms**. The structure appears in gray
and the binder in dark green on the ribbons and carbon atoms. The other
elements keep their own colors. The key follows you into **Edit Structure**.

**Views** offers the same display styles and camera bookmarks while viewing
and editing. A compact key and orthographic scale bar leave room for the
model on the cover screen. Swipe vertically over a lighting slider to scroll.
Drag horizontally to change the setting. The available lighting, transparency
and smoothing controls depend on WebGL support and graphics memory.

For video, use **MP4 frame size** to choose a supported square resolution.
The phone's separate encoder bridge uses 720 × 720 when the page has no
video encoder. The browser encoder can offer larger sizes. Choose
**4× smoothing for MP4** for smoother edges during a turn.

**Save to Structures** shows where the copy will go. In standalone and
viewer-only mode, the app saves named PDB and mmCIF copies in its own
WebView storage. Each file has a 12 MiB limit. A duplicate name in the
same format leaves the draft open. Choose **Structures → Edited structures**
and search by name to reopen a copy. The download arrow beside the file
makes a backup without switching the current view.

These copies belong to this installation and connection mode. Back up
important files before clearing app data, uninstalling or changing phones.
The device may reclaim browser storage under space pressure. Desktop
connections use the connected service's library. Unsaved edits and undo
history stay in memory and can be lost if Android stops the app.

## Check the installed interface

Run the layout checks against the signed base APK in the full package. This
uses sample records in a temporary Chrome profile and a local server that
serves the APK's own interface. A desktop session and phone are optional.

```powershell
python -B .\Cell\android\check_layout.py "$env:ProgramFiles\Google\Chrome\Application\chrome.exe" --apk .\HUMAN.apk
python -B .\Cell\android\check_layout.py "$env:ProgramFiles\Google\Chrome\Application\chrome.exe" --apk .\HUMAN.apk --standalone
python -B .\Cell\android\check_layout.py "$env:ProgramFiles\Google\Chrome\Application\chrome.exe" --apk .\HUMAN.apk --pair
python -B -m unittest Cell.tests.test_android_pair
node --test Cell/tests/android-download.test.mjs Cell/tests/shared.test.mjs Cell/tests/shared-sync.test.mjs
```

Replace `HUMAN.apk` with the actual path to the signed base APK. Replace
`--apk .\HUMAN.apk` with `--source` to check a temporary build of the
current interface before signing.
The layout suite covers both Fold6 display sizes in portrait and landscape.
The current source checks for both `--standalone` and `--pair` cover touch
zoom to 32×, panning, all six axis directions, taps near the corners of
the axis buttons, resizing and camera reset. The standalone test opens
and closes the editor at 32× and checks the actual distance traveled
during an off-center two-finger drag, including the return trip.
The `--pair` check opens two isolated browser profiles, simulates an active
phone job and renews the Mirror session. It verifies that repeated taps and
two reloads send one start request and that desktop tabs stay separate from
the phone. It uses local test responses and cannot start a real job.
The `--standalone` check uses the app's WebView content policy and the
packaged download script. It covers the synthetic sample, touch editing,
two orientations on each screen, graphics recovery, the smaller viewport
with a keyboard, camera bookmarks, layered transparency, and PNGs with
up to 16× smoothing. It checks MP4 transfer using the browser encoder
and the packaged fallback scripts connected by a message channel in the
test browser. It interrupts a save, retries, tests name
collisions, restarts the browser with the archive offline, reopens both
file formats and verifies backups byte for byte. Older packages without
the editor get the archived viewer checks. The Android message receiver
is simulated. Physical folding, Android Back, process management and
writing into Android Downloads still need a device.

<details>
<summary>Maintenance of older portable and USB-provisioned installations</summary>

The portable build produces `HUMAN.apk` and `HUMAN.apk.sha256` for older
installations with a separate engine or desktop connection. The two-part
standalone build above includes its own runtime. Both versions use the
same green app ID.

## Generate on a provisioned Android phone

Phone CPU generation uses an ARM64 Linux runtime, a CPU PyTorch environment
and the installed RFD4-Proteina model bundle on the phone. The H.U.M.A.N app
connects to that engine through the phone's loopback address.

1. Open **H.U.M.A.N**, tap **API** or **CPU**, and choose
   **Use this phone (CPU generation)**. Confirm the connection reads **CPU**.
   Your workspace now uses the phone's own backend. The desktop can be off.
2. Open **Machines**, choose 100 or 200 residues and tap **Generate test monomer**.
   The benchmark uses four CPU threads, full single precision, and the medium
   recycling schedule.
3. When the test completes, tap **View generated structure**. Completed
   structures also appear in the phone's **Structures** archive.

For an installation provisioned through ADB, start the installed engine again
after a phone reboot. Connect the phone over authorized USB and use its own
provisioning record from the repository root.

```powershell
python .\Cell\start_phone_cpu.py --state <path-to-phone-test-state.json>
```

Omitting `--state` selects the original Fold3 provisioning record. The
launcher checks the recorded device and model before starting its engine.
If the engine is already running, it returns its current status. Use `--adb`
with the path to the Android platform-tools executable when necessary.
The signed APK contains the installed workspace. Phone CPU generation also
requires the separately provisioned runtime and model bundle. Screening,
refolding, and other models may require additional environments and weights.

### H.U.M.A.N

Open the green H to work locally with files and the viewer. You can skip the
connection dialog and reconnect later with **API**. The installed interface and
viewer remain on the phone. With a desktop connection, the desktop handles
generation, screening, reports and provider requests.

1. Start the independent service in one terminal. Substitute your WSL distribution
   for `Ubuntu` if needed.

   ```powershell
   wsl.exe -d Ubuntu -- .venv/bin/python -B game-ui/serve.py --port 4181
   ```

2. In a second terminal, start the relay.

   ```powershell
   .\Cell\Start-SharedCell.ps1 -Phone <phone-ipv4> -Independent
   ```

3. In **H.U.M.A.N**, tap **API**, enter the printed desktop address on port
   `4180` and tap **Connect**. Entering just the desktop IP uses this port.
   This connection has no shared navigation. You can close the Mirror window
   without affecting it.

## Transfer or build the installers

Copy the signed APKs to the phone and open each one to install. To transfer
over Tailscale, run one of the following commands and open the printed link on
the phone. Stop the first transfer server with Ctrl+C before starting the next.
Both use port `4179`.

```powershell
.\Cell\Start-AndroidDownload.ps1 -Phone <phone-ipv4> -App Human -Apk <portable-build-directory>\HUMAN.apk
.\Cell\Start-AndroidDownload.ps1 -Phone <phone-ipv4> -App Mirror -Apk <mirror-build-directory>\HUMAN-Cell.apk
```

To build from source, use Python 3.10 or later, JDK 17, Android SDK platform 35
and build-tools 35.0.0. For USB installs, also install platform-tools and
authorize USB debugging on the chosen device.

```powershell
.\Cell\Install-Android.ps1 -Portable -App Both
```

The script signs both APKs in new folders under `outputs/cell-android/` and
writes their SHA-256 checksums. Choose `-App Human` or `-App Mirror` to build
just one. Add `-Install -DeviceSerial <serial>` for the selected Android device.
Without `-Portable`, `-Install` preconfigures the current desktop's Tailscale
address. Use `-HostAddress` to specify a desktop and `-MirrorPort 4182` for the
alternate Mirror port. Keep the signing key in local application data.
Android requires the same signing key to update an existing installation.

</details>
