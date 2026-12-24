"""Package only the public Game UI resources for the independent Android app."""

import ast
import json
import re
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
UI = ROOT / "game-ui"


def literal(source: Path, name: str) -> str | tuple[str, ...] | dict[str, tuple[str, ...]]:
    """Read the launcher's static declarations without importing its Python stack."""
    for statement in ast.parse(source.read_text(encoding="utf-8")).body:
        if isinstance(statement, ast.Assign) and any(
            isinstance(target, ast.Name) and target.id == name for target in statement.targets
        ):
            return ast.literal_eval(statement.value)
    raise ValueError(f"Missing {name} in {source.name}")


def bundled_page(bundles: dict[str, tuple[str, ...]]) -> str:
    """Use the desktop page with the exact script bundles available on the phone."""
    html = (UI / "index.html").read_text(encoding="utf-8")
    for route, names in bundles.items():
        if route != "/bundles/optional.js":
            tags = [re.escape(f'<script src="{name[1:]}" defer></script>') for name in names]
            html, count = re.subn(r"\s+".join(tags), f'<script src="{route[1:]}" defer></script>', html)
            if count != 1:
                raise ValueError(f"Script order changed for {route}")
    return html


def build(assets: Path) -> None:
    routes = {}

    def add(route: str, content: bytes, mime: str) -> None:
        if not content or route in routes:
            raise ValueError(f"Invalid or duplicate asset {route}")
        # AAPT2 on Windows can emit literal backslashes for nested -A assets.
        # The URL stays hierarchical, but each asset has a unique flat name.
        name = "ui-" + (route.lstrip("/") or "index.html").replace("/", "-")
        path = assets / name
        if not re.fullmatch(r"ui-[A-Za-z0-9.-]+", name) or path.exists():
            raise ValueError(f"Invalid asset path {route}")
        path.write_bytes(content)
        routes[route] = [name, mime]

    # Keep the same script dependencies and language catalog order as serve.py.
    vendor = ROOT / "website/vendor"
    fonts = ROOT / "docs/_static/fonts"
    secondary = ROOT / "src/rfproteina/disease/secondary_structure.py"
    scripts = {
        "/assets/3dmol.js": (vendor / "3Dmol-min.js").read_bytes(),
        "/assets/secondary.js": literal(secondary, "SECONDARY_STRUCTURE_SCRIPT").encode(),
    }
    bundles = literal(UI / "serve.py", "BUNDLES")
    html = bundled_page(bundles)
    for route, names in bundles.items():
        parts = []
        for name in names:
            if not re.fullmatch(r"/(?:assets/)?[a-z0-9-]+\.js", name):
                raise ValueError(f"Unexpected script {name}")
            parts.append(scripts[name] if name in scripts else (UI / name[1:]).read_bytes())
        add(route, b"\n;\n".join(parts), "application/javascript")
    if "shared-navigation" in html:
        raise ValueError("The installed interface cannot include desktop navigation sync")
    tools = '<div class="session-tools">'
    if html.count(tools) != 1:
        raise ValueError("Session controls missing")
    html = html.replace(
        tools,
        '<div class="session-tools"><a id="phone-connection" href="/cell-connection" '
        'aria-label="Desktop connection" aria-describedby="session-label" title="Desktop connection">API</a>',
    )
    # Restore the phone's last tab before the normal Game UI reads its initial hash.
    html = html.replace(
        "<script ",
        '<script src="phone-cpu.js" defer></script><script src="device-copies.js" defer></script>'
        '<script src="device-backup.js" defer></script><script ',
        1,
    )
    html = html.replace("</head>", '<link rel="stylesheet" href="phone.css"></head>')
    machine_form = '<form id="machine-settings"'
    if html.count(machine_form) != 1:
        raise ValueError("Machines controls missing")
    html = html.replace(
        machine_form,
        """<section id="phone-cpu-test" hidden aria-label="Phone CPU generation">
              <h3 class="overline">Phone CPU generation</h3>
              <label for="phone-cpu-residues">Residues</label>
              <select id="phone-cpu-residues"><option value="100">100</option><option value="200">200</option></select>
              <button type="button" class="action primary" id="phone-cpu-run" disabled>Generate test monomer</button>
              <p id="phone-cpu-status" class="feedback" role="status"></p>
              <button type="button" class="action" id="phone-cpu-result" hidden>View generated structure</button>
              <details id="phone-cpu-profile" hidden>
                <summary>Generation test details</summary>
                <table aria-label="Phone generation test">
                  <thead><tr><th scope="col">Parameter</th><th scope="col">Result</th></tr></thead>
                  <tbody></tbody>
                </table>
              </details>
              <button type="button" class="action" id="phone-tools-check"
                      aria-controls="phone-tools">Check installed tools</button>
              <div id="phone-tools" hidden></div>
            </section>
            """
        + machine_form,
    )
    add("/", html.encode(), "text/html")
    for route, path, mime in (
        ("/game.css", UI / "game.css", "text/css"),
        ("/structure-editor.css", UI / "structure-editor.css", "text/css"),
        ("/locale.js", UI / "locale.js", "application/javascript"),
        ("/report-reader.js", UI / "report-reader.js", "application/javascript"),
        ("/workflow.css", UI / "workflow.css", "text/css"),
        ("/phone.css", HERE / "phone.css", "text/css"),
        ("/phone-cpu.js", HERE / "phone-cpu.js", "application/javascript"),
        ("/device-copies.js", HERE / "device-copies.js", "application/javascript"),
        ("/device-backup.js", HERE / "device-backup.js", "application/javascript"),
        ("/assets/favicon.svg", ROOT / "website/assets/favicon.svg", "image/svg+xml"),
        ("/assets/cage.json", UI / "assets/cage.json", "application/json"),
        ("/assets/atomic-view.webp", UI / "assets/atomic-view.webp", "image/webp"),
        ("/assets/plex-mono.woff2", fonts / "IBMPlexMono-Regular.woff2", "font/woff2"),
    ):
        add(route, path.read_bytes(), mime)
    for link in re.findall(r'<(?:script|link)\b[^>]*\b(?:src|href)="([^"]+)"', html):
        if not link.startswith("/api/") and "/" + link.lstrip("/") not in routes:
            raise ValueError(f"Missing installed asset {link}")
    catalog = {}
    for section in literal(UI / "serve.py", "LANGUAGE_CATALOGS"):
        catalog.update(json.loads((UI / "locales" / f"{section}.fr-CA.json").read_bytes()))
    add("/api/locale/fr-CA", json.dumps(catalog, ensure_ascii=False).encode(), "application/json")
    (assets / "routes.json").write_text(json.dumps(routes, sort_keys=True), encoding="utf-8")
    for name, source in (
        ("3Dmol", vendor / "3Dmol-min.js.LICENSE.txt"),
        ("IBMPlex", fonts / "LICENSE.txt"),
        ("Project", ROOT / "LICENSE"),
    ):
        (assets / f"LICENSE-{name}.txt").write_bytes(source.read_bytes())


def verify(apk: Path) -> None:
    with zipfile.ZipFile(apk) as archive:
        # ZipInfo.filename normalizes backslashes on Windows. Android uses the
        # literal central-directory entries, so validate those exact bytes.
        names = [item.orig_filename for item in archive.infolist()]
        if len(names) != len(set(names)) or any("\\" in name for name in names) or archive.testzip():
            raise ValueError("Invalid APK archive paths or checksums")
        routes = json.loads(archive.read("assets/routes.json"))
        for route, (name, _mime) in routes.items():
            if "assets/" + name not in names or not archive.read("assets/" + name):
                raise ValueError(f"Missing packaged resource {route}")


if __name__ == "__main__":
    if sys.argv[1] == "--verify":
        verify(Path(sys.argv[2]))
    else:
        build(Path(sys.argv[1]))
