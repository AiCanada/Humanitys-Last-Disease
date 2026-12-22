"""Show the local workspace in WebKit inside the on-device ARM64 guest."""

import json
from urllib.error import URLError
from urllib.request import ProxyHandler, build_opener

import gi

gi.require_version("Gtk", "4.0")
from gi.repository import Gio, GLib, Gtk  # noqa: E402

LOCAL = "http://127.0.0.1:4181/"
OPENER = build_opener(ProxyHandler({}))


def main():
    Gtk.init()
    Gtk.Settings.get_default().set_property("gtk-application-prefer-dark-theme", True)
    window = Gtk.Window(title="H.U.M.A.N")
    window.set_default_size(800, 600)
    window.set_decorated(False)
    window.maximize()
    title = Gtk.Label()
    title.set_markup('<span foreground="#90ede0" size="xx-large" weight="bold">H.U.M.A.N</span>')
    message = Gtk.Label(label="Checking the local CPU engine…", wrap=True)
    spinner = Gtk.Spinner(spinning=True)
    spinner.set_size_request(32, 32)
    loading = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=18,
                      halign=Gtk.Align.CENTER, valign=Gtk.Align.CENTER)
    for widget in (title, message, spinner):
        loading.append(widget)
    window.set_child(loading)
    window.present()
    print("HUMAN_WINDOW_READY", flush=True)
    def browser_closed(browser, result):
        browser.wait_finish(result)
        message.set_text("Reopening your workspace…")
        GLib.timeout_add_seconds(5, connect)

    def connect():
        try:
            with OPENER.open(LOCAL + "api/phone-engine", timeout=8) as reply:
                ready = json.load(reply).get("mode") == "phone-cpu"
        except (OSError, ValueError, URLError):
            ready = False
        if not ready:
            message.set_text("Preparing the model on this phone…")
            return GLib.SOURCE_CONTINUE
        print("HUMAN_CPU_READY", flush=True)
        message.set_text("Opening your workspace…")
        # The distro ships Epiphany with its WebKit sandbox and AppArmor profile.
        # Use a regular persistent browser profile so navigation survives a reboot.
        browser = Gio.Subprocess.new(["/usr/bin/epiphany", LOCAL], Gio.SubprocessFlags.NONE)
        browser.wait_async(None, browser_closed)
        return GLib.SOURCE_REMOVE

    loop = GLib.MainLoop()
    window.connect("close-request", lambda *_: loop.quit())
    GLib.timeout_add_seconds(4, connect)
    loop.run()


if __name__ == "__main__":
    main()
