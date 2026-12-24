"""Android distribution checks that do not require a phone or Android SDK."""

import importlib.util
import json
import tempfile
import unittest
import zipfile
from pathlib import Path

ANDROID = Path(__file__).resolve().parents[1] / "android"
SPEC = importlib.util.spec_from_file_location("cell_assets", ANDROID / "build_assets.py")
assets = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(assets)


class AndroidAssetsTest(unittest.TestCase):
    def test_app_is_self_contained_and_cannot_inject_mirror_navigation(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            folder = Path(temp)
            assets.build(folder)
            routes = json.loads((folder / "routes.json").read_bytes())
            self.assertIn("/api/locale/fr-CA", routes)
            self.assertIn("/assets/cage.json", routes)
            self.assertIn("/bundles/optional.js", routes)
            self.assertNotIn("/api/settings", routes)
            self.assertNotIn("/shared-navigation.js", routes)
            html = (folder / routes["/"][0]).read_text(encoding="utf-8")
            self.assertIn('href="/cell-connection"', html)
            self.assertLess(html.index('src="phone-cpu.js"'), html.index('src="device-copies.js"'))
            self.assertLess(html.index('src="device-copies.js"'), html.index('src="bundles/workspace.js"'))
            copies = folder / routes["/device-copies.js"][0]
            self.assertEqual(copies.read_bytes(), (ANDROID / "device-copies.js").read_bytes())
            backup = folder / routes["/device-backup.js"][0]
            self.assertEqual(backup.read_bytes(), (ANDROID / "device-backup.js").read_bytes())
            self.assertIn('src="device-backup.js"', html)
            self.assertLess(html.index('src="device-backup.js"'), html.index('src="bundles/workspace.js"'))
            self.assertNotIn('id="mirror-label"', html)
            self.assertEqual((folder / routes["/report-reader.js"][0]).read_bytes(), (assets.UI / "report-reader.js").read_bytes())
            self.assertNotIn("shared-navigation", html)
            self.assertIn('id="scene-edit-structure"', html)
            self.assertIn('href="structure-editor.css"', html)
            stylesheet, mime = routes["/structure-editor.css"]
            self.assertEqual(mime, "text/css")
            self.assertEqual((folder / stylesheet).read_bytes(), (assets.UI / "structure-editor.css").read_bytes())
            workspace = (folder / routes["/bundles/workspace.js"][0]).read_bytes()
            self.assertIn(b"window.StructureLighting =", workspace)
            self.assertIn(b"window.StructureEditor =", workspace)
            catalog = json.loads((folder / routes["/api/locale/fr-CA"][0]).read_bytes())
            self.assertEqual(catalog["Edited structures"], "Structures modifiées")
            for path, (name, mime) in routes.items():
                self.assertEqual(name, Path(name).name)
                self.assertNotIn("\\", name)
                self.assertNotIn("/", name)
                self.assertTrue((folder / name).stat().st_size, path)
                self.assertIn("/", mime)
            files = list(folder.iterdir())
            apk = folder / "portable.apk"
            with zipfile.ZipFile(apk, "w") as archive:
                for file in files:
                    archive.write(file, "assets/" + file.name)
            assets.verify(apk)

    def test_rejects_apk_with_windows_separators_even_on_windows(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            apk = Path(temp) / "invalid.apk"
            with zipfile.ZipFile(apk, "w") as archive:
                archive.writestr("assets/routes.json", '{"/":["workspace/index.html","text/html"]}')
                archive.writestr("assets/workspace/index.html", b"test")
            # Replace the separator in both ZIP headers. Windows ZipInfo.filename
            # normalizes it while reading, unlike Android's AssetManager.
            apk.write_bytes(apk.read_bytes().replace(b"assets/workspace/", b"assets/workspace\\"))
            with self.assertRaisesRegex(ValueError, "archive paths"):
                assets.verify(apk)

    def test_missing_route_fails_before_install(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            apk = Path(temp) / "missing.apk"
            with zipfile.ZipFile(apk, "w") as archive:
                archive.writestr("assets/routes.json", '{"/":["index.html","text/html"]}')
            with self.assertRaisesRegex(ValueError, "Missing packaged resource"):
                assets.verify(apk)
