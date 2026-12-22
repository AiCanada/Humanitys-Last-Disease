"""Check device selection and engine startup without contacting a real phone."""

import json
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from Cell.start_phone_cpu import provisioned_phone, start


class ProvisionedPhoneTests(unittest.TestCase):
    def setUp(self):
        self.record = {
            "device": "test-phone",
            "model": "SM-F956W",
            "root": "/data/local/tmp/human-fold6-cpu-20261221-121500",
        }

    def test_fold3_record_and_other_android_devices(self):
        previous = dict(self.record, root=self.record["root"].replace("fold6", "fold3"))
        del previous["model"]
        self.assertEqual(provisioned_phone(previous)[2], "SM-F926W")
        self.assertEqual(provisioned_phone(self.record)[2], "SM-F956W")
        generic = dict(self.record, root=self.record["root"].replace("fold6", "android"), model="Other")
        self.assertEqual(provisioned_phone(generic)[2], "Other")

    def test_refuses_mixed_records_and_invalid_directories(self):
        for key, invalid in [
            ("model", "SM-F926W"), ("model", ""), ("device", None), ("device", "-d"),
            ("root", self.record["root"] + "/../other"), ("root", ""), ("root", 42),
        ]:
            with self.subTest(key=key, value=invalid), self.assertRaises(ValueError):
                provisioned_phone({**self.record, key: invalid})

    def run_with(self, answers):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp, "state.json")
            path.write_text(json.dumps(self.record), encoding="utf-8-sig")
            with patch("Cell.start_phone_cpu.subprocess.run", side_effect=answers) as run:
                self.run_adb = run
                with patch("builtins.print"):
                    start(path, "adb")

    def test_model_mismatch_stops_before_provisioned_files_are_used(self):
        with self.assertRaisesRegex(RuntimeError, "provisioned Android"):
            self.run_with([subprocess.CompletedProcess([], 0, "SM-F926W\n")])
        self.assertEqual(self.run_adb.call_count, 1)

    def test_active_engine_is_never_restarted(self):
        self.run_with([
            subprocess.CompletedProcess([], 0, self.record["model"]),
            subprocess.CompletedProcess([], 0, ""),
            subprocess.CompletedProcess([], 0, '{"mode":"phone-cpu","state":"running"}'),
        ])
        self.assertEqual(self.run_adb.call_count, 3)
        for item in self.run_adb.call_args_list:
            command = item.args[0]
            self.assertEqual(command[:4], ["adb", "-s", "test-phone", "shell"])
            self.assertNotIn("nohup", command[4])


if __name__ == "__main__":
    unittest.main()
