# H.U.M.A.N on a phone

| What you want | Open | Where the work runs |
| --- | --- | --- |
| Independent generation | [H.U.M.A.N](#standalone) · green H | On the phone, with the local engine and models installed |
| Full desktop access | [H.U.M.A.N Mirror](#phone-browser-access) · blue monitor | On the desktop, with the shared window open |

## Standalone

**Android** — Install [the app and model together](android/README.md#standalone).
The green H starts the local CPU engine, including after a phone restart.
Open **Machines** to see the engine status and test controls. Your saved runs,
navigation and settings stay separate from Mirror.

**iPhone** — The experimental [on-device package](ios/README.md) runs the
workspace and CPU engine in UTM SE on the phone. Read the verification status
and memory requirements before installing.

The base model runs locally. Online providers need connectivity and your
own configuration. Some desktop screens and refolding models need additional
software, weights or hardware. An entry in a menu does not establish availability.

### On-device CPU generation benchmarks

All four tests used four CPU threads on the phone's ARM64 processor.

#### 100-residue monomer

| Metric | Fold3 | Fold6 · Run 1 | Fold6 · Run 2 |
| --- | ---: | ---: | ---: |
| Generation time | 20m 28s | 13m 21s | ≈ 15m 54s |
| Residues | 100 | 100 | 100 |
| Atoms | 866 | 866 | 866 |
| Highest sampled generator memory | 3.23 GiB | 3.17 GiB | 3.31 GiB |
| Android-recorded peak generator memory | — | 3.50 GiB | 3.50 GiB |
| Verification | ✅ Passed | ✅ Passed | ✅ Passed |

#### 200-residue monomer

| Metric | Fold3 |
| --- | ---: |
| Generation time | 1h 44m 43s |
| Residues | 200 |
| Atoms | 1,487 |
| Peak observed generator memory | 3.69 GiB |
| Minimum available RAM | 2.04 GiB |
| Verification | ✅ Passed |

### Using both icons

Open the green H and wait for the phone CPU. Then open the blue monitor.
Only Mirror follows the shared desktop tab. Starting a job from each icon
submits two different jobs, one on each machine. Switching icons does not
submit a job. Each workspace keeps its own results and settings.

On Android, both apps can stay open together. Exports go to separate
`Downloads/H.U.M.A.N/Standalone` and `Downloads/H.U.M.A.N/Mirror` folders.
Use the [running pair check](android/README.md#run-both-together) to verify
the two apps without reinstalling either one. On iPhone, keep UTM SE in
front during local computation. iOS may suspend background apps.

## Phone browser access

Use **H.U.M.A.N Mirror** for the full desktop interface on Android or iPhone.
The [Android Mirror app](android/README.md#mirror) and both phone browsers
use the same link. Install Tailscale on the computer and phone and sign in
with the same account. Connect both devices, then start the shared window.

1. Start the [shared Game UI](#shared-game-ui-on-4177) on the computer.
2. Open the printed link in Chrome on Android, Safari on iPhone or the Android
   Mirror app. Keep the desktop window and launcher running.
3. For a home screen shortcut, use **Add to Home Screen** in the browser
   menu or Share sheet. Name the shortcut **H.U.M.A.N Mirror**.

## Shared Game UI on 4177

Run these commands in separate PowerShell windows from the repository root.
Ports 4174 and 4175 are reserved for another program. Do not start this interface on either port.
Skip the first command if Game UI is already running on loopback port 4183.
Replace `Ubuntu` with your WSL distribution and `<phone-tailscale-ipv4>` with
the phone's Tailscale IPv4 address.

```powershell
wsl.exe -d Ubuntu -- .venv/bin/python -B game-ui/serve.py --port 4183
```

```powershell
.\Cell\Start-SharedCell.ps1 -Phone <phone-tailscale-ipv4>
```

Omit `-Phone` only when exactly one same-account Android or iOS device is
online. The launcher needs Node.js 24.2+ and Chrome or Edge. No USB connection
is needed for Mirror.

The phone loads the same Game UI and backend as the shared desktop window.
Both use the existing 4183 server. The app sizes its controls for each screen.

If a running desktop uses an older version, keep its tab open while work finishes.
Mirror accepts Game UI on 4183 or 4176. To use an up-to-date desktop already
running on 4176, pass `-DesktopPort 4176`. This changes the loopback service
for the shared window. The phone still connects to the selected Mirror port.
The phone can operate the application, including starting jobs and changing
settings. Only select a trusted phone. Sharing uses a direct
Tailscale IPv4 listener and checks the peer identity and owner. No public listener
or Tailscale Serve rule is installed.

Tab selection follows the shared window in both directions. Unsaved fields,
scroll position, downloads and local browser preferences stay on each device.
Commands go directly to the backend once. Reconnecting does not replay them.
Other desktop tabs keep their own page state. The phone can reconnect while
the shared window is open. Closing the shared window or pressing Ctrl+C in
the launcher ends sharing and removes its temporary browser profile.

The relay rechecks the selected device while running. Losing the trusted
connection closes transfers and expires the Mirror session. Reconnect to
Tailscale and reopen the link. Check the desktop's job list before retrying
an interrupted request.

Run `node --test Cell/tests/shared.test.mjs Cell/tests/shared-sync.test.mjs`
for the relay and tab synchronization checks.

To check concurrent model defaults through the real Mirror relay, use free
loopback ports 4183 and 4182. Start the fixture from the repository root
with `.venv/bin/python -B game-ui/smoke-workflows.py --port 4183 --model-store`.
In a second shell, run `node Cell/android/check_mirror.mjs "$CHROME_BINARY" --defaults`.
The two browser profiles share a temporary preferences folder. The check
simulates a lost connection, a conflicting save and a user-approved retry.
Stop the fixture with Ctrl+C to remove the temporary preferences.

### Android apps

The [standalone installer](android/README.md#standalone) installs the interface,
CPU runtime and model in one operation. It needs no relay after installation.
**H.U.M.A.N Mirror** follows the shared window on 4177 by default. To use a
separate Game UI session, start it on 4183 and use
`-MirrorPort 4182 -DesktopPort 4183` with the launcher. See
[Android installation and source build](android/README.md).

To transfer Mirror over Tailscale, build it with
`.\Cell\Install-Android.ps1 -App Mirror -Portable`, then run
`.\Cell\Start-AndroidDownload.ps1 -App Mirror`. Open the printed link on
the selected Android phone. Port 4179 serves one installer at a time.
Use `-Phone` to select a device and `-Apk` to select a particular signed build.

<details>
<summary>Maintenance notes for existing installations on port 8765</summary>

## Compatibility client on 8765

Cell lets you start the program, read its output and stop it from an Android phone
or an iPhone. It uses the shared form service through a compatibility client.
The desktop now uses the Game UI. Automatic discovery skips its embedded forms
because some controls live in separate desktop tabs. Start a session from Cell
or use the desktop compatibility switch `-LegacyUi` for a discoverable panel.
Existing explicit port settings still work.

## How it works

```
phone browser ──Tailscale (WireGuard)──> this computer :8765    tailscale serve, tailnet only
                                              └─> 127.0.0.1:8766    cell_relay.py
                                                      ├─> /cell/…    Cell's own page: start, output, stop
                                                      └─> 127.0.0.1:<panel port>    the human panel, in WSL
```

The panel listens on `127.0.0.1` at a port that changes on every start, and it was written
for one browser on the same computer. `cell_relay.py` holds a fixed port and stands between
the phone and the panel. The relay sets `HUMAN_PANEL_CLIENT=cell` for its own
launches. The panel stays bound to localhost.

## On this computer

```powershell
cd <checkout>\Cell
.\Start-Cell.ps1              # Tailscale up, relay on, tailnet port open; prints the phone address
.\Get-CellStatus.ps1          # one line per link in the chain, and the recent relay log
.\Install-CellAutostart.ps1   # start Cell by itself when you sign in to Windows
.\Stop-Cell.ps1               # tailnet port closed, relay off
```

If PowerShell refuses to run scripts:
`powershell -ExecutionPolicy Bypass -File .\Start-Cell.ps1`

You do not need to start `human` yourself. The phone starts it. A program you start in a
terminal on the computer is found and mirrored as well.

The computer has to be on, awake, and signed in to Windows. A locked screen is fine.
Without the autostart, Cell is off after every restart until `Start-Cell.ps1` is run again.

## On an Android phone

1. Install **Tailscale** from Google Play and sign in with the same account as this computer.
2. Turn the connection on in the app.
3. In Chrome, open the address `Start-Cell.ps1` printed: `http://100.x.y.z:8765/`.
   Use the numbers, not the `ts.net` name: Chrome treats that name as a public site and
   may insist on https.
4. Chrome menu → **Add to Home screen** gives it an icon.

## On an iPhone

1. Install **Tailscale** from the App Store and sign in with the same account as this computer.
2. Turn the connection on. In the Tailscale app, **Settings → VPN On Demand** keeps it on
   by itself.
3. In Safari, open the same address: `http://100.x.y.z:8765/`.
4. **Share → Add to Home Screen.** It then opens full screen, as its own app, with the
   H.U.M.A.N icon. There is no address bar there, so every Cell page has a **Reload** button,
   and every panel page has a round **Cell** button that leads back to the Cell page.

An iPhone or Android phone runs one VPN at a time, so Tailscale and the WireGuard app
cannot both be connected on the same phone.

## Using it from the phone

**The Cell page** (`/cell/`) is where the phone lands when the program is not running.

- **Start program** starts `human` on the computer. The panel opens on the phone by itself
  a few seconds later. A matching compatibility window opens on the computer.
- **Program output** shows what the terminal would show. **Run log** shows the end of the
  program's own log (`~/.config/Humanitys-Last-Disease/Humanitys-Last-Disease.log` inside WSL).
- **Stop program** interrupts it the way Ctrl+C does.
- **Answer a question from the program** types one line into the program, should it ever
  ask something outside the panel. The panel itself does not need it.

**The panel pages** share the controls of the compatibility window. Cell handles
long requests, browser history and navigation on the phone.

- **Long steps show a Working page.** A phone gives up on a page that takes too long to
  arrive (an iPhone after 60 seconds), and a download or a generation run takes far longer.
  When the program does not answer within a few seconds, the phone is shown a page with
  the progress bar and the output, and moves on to the next panel page by itself when it
  is ready. Locking the phone or losing signal meanwhile does not disturb the run. Open
  the address again and you are taken to wherever the program is now.
- **The browser's Back does not rewind the run.** In the compatibility window, going back in the
  browser sends the program back a step. A phone reloads old tabs on its own and a swipe
  from the screen edge is Back, so through Cell an old address shows the current page.
  An iPhone can also bring an old page back from memory without asking for it again; the
  page notices and moves to the current one. Use the **Back** button on the panel page
  to go back a step.
- **The file picker shows every file.** Phones grey out file types they do not know, such
  as `.cif` and `.pdb`. The program still checks the file after the upload.

The compatibility window and the phone show the same session. When one of them moves the panel
on, the other follows within a second. If both send the same page at once, the program
uses the first and both get its next page.

## HTTPS (optional)

Inside the tailnet the connection is already encrypted by WireGuard, but the address is
`http://`, so browsers label it "Not secure". To get `https://<computer>.<tailnet>.ts.net/`:

1. In the Tailscale admin console, **DNS → Enable HTTPS**. This publishes the computer's
   tailnet name in the public certificate log. The name is the one shown on the Machines
   page, and it can be changed there first.
2. `.\Start-Cell.ps1 -Https`

The setting stays on for later runs. With https, Chrome on Android offers a full install
of the page as an app.

## Using the WireGuard app instead of Tailscale

Tailscale already carries the traffic in WireGuard and needs no router setup. A plain
WireGuard tunnel between the WireGuard apps works too, but you set it up yourself, and no
tunnel is configured on this computer at present.

1. On the computer, make a tunnel that listens, for example `cell.conf`:

   ```ini
   [Interface]
   PrivateKey = <computer private key, from: wg genkey>
   Address = 10.66.0.1/24
   ListenPort = 51820

   [Peer]
   PublicKey = <phone public key>
   AllowedIPs = 10.66.0.2/32
   ```

   Install it from an administrator prompt: `wireguard /installtunnelservice C:\path\to\cell.conf`

2. On the phone, in the WireGuard app:

   ```ini
   [Interface]
   PrivateKey = <phone private key>
   Address = 10.66.0.2/32

   [Peer]
   PublicKey = <computer public key>
   Endpoint = <your home's public address>:51820
   AllowedIPs = 10.66.0.1/32
   PersistentKeepalive = 25
   ```

3. On the router, forward UDP port 51820 to this computer. This is not possible when the
   internet provider puts the home behind carrier-grade NAT.
4. Once, from an administrator PowerShell, let the phone reach the relay on that address:

   ```powershell
   New-NetFirewallRule -DisplayName "Cell relay (WireGuard)" -Direction Inbound -Protocol TCP `
       -LocalPort 8766 -LocalAddress 10.66.0.1 -RemoteAddress 10.66.0.2 -Action Allow
   ```

5. `.\Start-Cell.ps1 -WireGuardAddress 10.66.0.1 -WireGuardPeer 10.66.0.2`

The phone then opens `http://10.66.0.1:8766/`.

## Safety

The panel has no sign-in of its own. Whoever reaches it can start runs, name machines to
run on, and use the saved API keys. Cell therefore checks every connection:

- **Tailnet only.** The port is published with `tailscale serve`, never `tailscale funnel`.
- **Your devices only.** Tailscale tells the relay which device opened each connection,
  and the relay admits only devices signed in to Tailscale as this computer's own user.
  Devices of other users, devices shared in from another tailnet, and tagged devices get a
  "Not allowed" page. When Tailscale itself does not answer, the device is asked to wait
  and nothing is let in. `cell.log` records each device as `allowed` or `REFUSED`.
  `-AnyTailnetDevice` admits every device Tailscale can name instead. `Get-CellStatus.ps1`
  shows which of the two rules the running relay applies.
- **Only its own addresses.** A request that names any other host is refused, so a web
  page elsewhere cannot point its own name at the relay.
- **Only its own pages.** A form or a Start/Stop request is accepted only when it was sent
  by a page of this relay, at the address the phone uses. Another site in the browser, or
  another program's page on the same computer, cannot submit one, and cannot make the
  relay do work with requests it cannot read the answers to.
- **Stopping the relay is for the computer alone.** No phone can do it.
- **The phone is the key.** Anyone holding the unlocked phone can do what you can. If it is
  lost, remove it on the Machines page of the Tailscale admin console.
- The owner check does not cover a plain WireGuard tunnel. There only the address given
  with `-WireGuardPeer` is admitted, and `-WireGuardAddress` is refused without it.

## Limits

- The program's **Grok Bot** question drives the Grok Bot desktop app on the computer. It
  needs the computer's desktop and is unlikely to work while the screen is locked.
- A program the phone started runs under the relay. `Stop-Cell.ps1` refuses to stop the
  relay while it runs; `-Force` interrupts the program first. Restarting the computer ends
  it, as it would end one started in a terminal.
- A program started in a terminal on the computer can be driven and stopped from the phone,
  but its output is on that terminal. The phone shows its run log only.
- Uploads are limited to 200 MB (`--max-upload-mb` on the relay).

## What has been checked

Checked on this computer: the 36 tests below, including the real panel pages served from
WSL; starting the real `human` through the Tailscale address, reading its first page and
stopping it; the Cell page, the Working page and the Cell button in desktop Chrome. Three
reviewers then attacked and exercised private copies of the relay, and what they found
was fixed and is covered by those tests.

Not checked: a real phone browser, either kind. The iPhone path has never been run, since
no iPhone is in the tailnet. `-Https` has not been run because HTTPS is not enabled for
the tailnet. The WireGuard app path has not been run.

## Files

| File | Purpose |
| --- | --- |
| `Start-Cell.ps1` | Start mirroring and print the phone address. `-Https`, `-HttpsPort`, `-AnyTailnetDevice`, `-Program`, `-Distro`, `-Port`, `-RelayPort`, `-PanelPort`, `-WireGuardAddress`, `-WireGuardPeer`, `-Force`, `-Quiet`. |
| `Get-CellStatus.ps1` | Tailscale, relay, access rule, tailnet port, program, panel, phones, autostart, and why the last start failed. Exit code 1 when the mirror is down. |
| `Stop-Cell.ps1` | Stop mirroring. `-Force`, `-TailscaleDown`. |
| `Install-CellAutostart.ps1` | A shortcut in your Startup folder. `-Remove` takes it out. `-StartArguments "-Https"` passes options. |
| `Cell.Common.ps1` | Functions the scripts share. |
| `cell_relay.py` | The relay: owner check, proxy, Working page, routing. |
| `cell_program.py` | Starts, watches and stops the program in WSL. |
| `cell_pages.py` | The Cell page, the phone tags added to panel pages, the icon. |
| `tests/` | `test_cell.py`, a stand-in panel, and a harness that serves the real panel pages. |
| `cell.log`, `cell.pid`, `cell.start.log` | Written while running, or when a start failed; ignored by git. |

## Tests

```powershell
cd <checkout>\Cell
python -m unittest discover -s tests -v
```

Standard library only. One test serves the real panel pages from WSL and is skipped when
WSL or the checkout's `.venv` is missing. It writes nothing outside a temporary folder.
While that one test runs, a phone looking at the Cell page can briefly see its panel.

## Troubleshooting

Run `.\Get-CellStatus.ps1` first. It names the link that is down.

- **The phone cannot connect:** the Tailscale app on the phone must be on and must list
  this computer. After a restart of the computer, sign in to Windows; the autostart then
  starts Cell. If it did not, `Get-CellStatus.ps1` shows why the last start failed.
- **"Not allowed":** the phone is signed in to Tailscale as a different user. Sign in with
  the same account, or start with `-AnyTailnetDevice`.
- **"One moment":** the computer could not ask Tailscale about the phone yet, or the panel
  was busy. The page tries again by itself.
- **Start program does nothing useful:** read the Program output on the Cell page. If the
  environment is in another WSL distribution, start with `-Distro <name>`; if the command
  differs, with `-Program "<command>"`.
- **A program started on the computer is not found:** give its port from the
  `Option panel: http://127.0.0.1:<port>/` line: `.\Start-Cell.ps1 -PanelPort <port>`.

</details>
