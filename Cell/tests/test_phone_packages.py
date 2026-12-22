"""Packaging checks that need no phone, model files, or network."""
import gzip
import hashlib
import io
import plistlib
import struct
import tarfile
import tempfile
import unittest
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

from Cell.android import embedded
from Cell.ios import package as ios
from Cell.phone_package import phone_page


class AndroidPackageTest(unittest.TestCase):
    def test_only_installed_app_declares_the_private_service(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            embedded.manifests(root)
            app = ET.parse(root / "Embedded.xml")
            attr = "{" + embedded.ANDROID + "}"
            service = app.find("application/service")
            self.assertEqual(service.get(attr + "exported"), "false")
            self.assertEqual(service.get(attr + "foregroundServiceType"), "specialUse")
            self.assertEqual(app.find("application").get(attr + "extractNativeLibs"), "true")
            self.assertEqual(app.find("application").get(attr + "usesCleartextTraffic"), "false")
            self.assertEqual(app.find("application").get(attr + "networkSecurityConfig"), "@xml/phone_network_security")
            config = ET.parse(Path(embedded.__file__).parent / "res/xml/phone_network_security.xml")
            self.assertEqual(config.find("base-config").get("cleartextTrafficPermitted"), "false")
            self.assertEqual([d.text for d in config.findall("domain-config/domain")], ["127.0.0.1"])
            self.assertEqual(config.find("domain-config").get("cleartextTrafficPermitted"), "true")
            self.assertEqual(app.find("application").get(attr + "allowBackup"), "false")
            self.assertEqual(app.find("application").get(attr + "debuggable"), "false")
            network_permission = "android.permission.ACCESS_NETWORK_STATE"
            self.assertNotIn(network_permission, [x.get(attr + "name") for x in app.findall("uses-permission")])
            mirror = ET.parse(Path(embedded.__file__).with_name("AndroidManifest.xml"))
            self.assertIn(network_permission, [x.get(attr + "name") for x in mirror.findall("uses-permission")])
            split = ET.parse(root / "Model.xml").getroot()
            self.assertEqual(split.get("package"), embedded.PACKAGE)
            self.assertEqual(split.get("split"), "humanmodel")
            self.assertEqual(split.find("application").get(attr + "hasCode"), "false")
            self.assertIsNone(ET.parse(Path(embedded.__file__).with_name("AndroidManifest.xml"))
                              .find("application/service"))

    def test_guest_paths_are_relative(self):
        for value in ("", "/bin", "../escape", "etc/../file", "d//name", "x" * 4097):
            with self.assertRaises(ValueError):
                embedded.record(io.BytesIO(), b"F", value)

    def test_installer_separates_native_code_and_data(self):
        def create(path, contents):
            with tarfile.open(path, "w") as tar:
                for name, payload in contents.items():
                    item = tarfile.TarInfo(name)
                    item.size = len(payload)
                    tar.addfile(item, io.BytesIO(payload))
        binary = b"\x7fELFguest"
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            create(root / "termux-proot-arm64.tar.gz", dict.fromkeys(embedded.LAUNCHER, binary))
            create(root / "system-arm64.tar.gz", {"usr/bin/echo": binary, "etc/timezone": b"UTC"})
            create(root / "venv.tar", {"human-venv/bin/run.py": b"print('ready')"})
            (root / "config.json").write_text("{}", encoding="ascii")
            archive = io.BytesIO()
            data = root / "runtime.gz"
            with zipfile.ZipFile(archive, "w") as apk:
                checksum = embedded.add_environment(apk, root, data)
            self.assertEqual(hashlib.sha256(data.read_bytes()).hexdigest(), checksum)
            with zipfile.ZipFile(archive) as apk:
                self.assertEqual(apk.read(embedded.NATIVE + "libHuman0000.so"), binary)
            with gzip.open(data, "rb") as stream:
                files = {}
                while (kind := stream.read(1)) != b"E":
                    _, name, count = struct.unpack(">III", stream.read(12))
                    key = stream.read(name).decode()
                    files[key] = kind, stream.read(count)
                self.assertEqual(stream.read(), b"")
            self.assertEqual(files["usr/bin/echo"], (b"L", b"/native/libHuman0000.so"))
            self.assertEqual(files["etc/timezone"], (b"F", b"UTC"))
            self.assertIn("opt/human-venv/bin/run.py", files)
            self.assertNotIn(binary, gzip.decompress(data.read_bytes()))


class IPhonePackageTest(unittest.TestCase):
    def test_phone_page_does_not_require_an_android_bridge(self):
        page = phone_page()
        self.assertIn(b'href="#machines"', page["index.html"])
        self.assertNotIn(b"/cell-connection", page["index.html"])
        self.assertIn(b"phone-cpu-test", page["index.html"])
        self.assertIn(b"/api/phone-engine", page["phone-cpu.js"])
        self.assertNotIn(b"/shared-navigation", page["index.html"])

    def test_machine_has_no_base_disk_or_port_forward(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            header = bytearray(104)
            disk = root / "input.qcow2"
            for version, offset, flags in [(3, 0, 1), (2, 104, 0), (3, 0, 4), (1, 0, 0)]:
                struct.pack_into(">4sIQI", header, 0, b"QFI\xfb", version, offset, 0)
                struct.pack_into(">Q", header, 72, flags)
                disk.write_bytes(header)
                with self.assertRaises(ValueError):
                    ios.validate_disk(disk)
            struct.pack_into(">4sIQI", header, 0, b"QFI\xfb", 3, 0, 0)
            disk.write_bytes(header)
            result = ios.package(disk, root / "test", 3072)
            with zipfile.ZipFile(result) as package:
                config = plistlib.loads(package.read("H.U.M.A.N.utm/config.plist"))
                self.assertEqual(config["System"]["Architecture"], "aarch64")
                self.assertEqual(config["System"]["CPUCount"], 2)
                self.assertEqual(config["Network"][0]["PortForward"], [])
                self.assertEqual(config["Sharing"]["DirectoryShareMode"], "None")
                self.assertEqual(package.read("H.U.M.A.N.utm/Data/" + config["Drive"][0]["ImageName"]), header)
            self.assertEqual(Path(str(result) + ".sha256").read_text().split()[0],
                             hashlib.sha256(result.read_bytes()).hexdigest())
