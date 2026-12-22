"""Check archive limits, metadata invalidation and concurrent refreshes."""

import os
import tempfile
import threading
import time
import unittest
from collections.abc import Iterator
from concurrent.futures import Future, ThreadPoolExecutor
from pathlib import Path
from unittest.mock import patch

import library
from library import LibraryIndex, LibrarySnapshot, scan_library


def run_folder(root: Path, name: str) -> Path:
    run = root / "disease_runs/generations/group/target" / name
    run.mkdir(parents=True)
    return run


class LibraryTest(unittest.TestCase):
    def test_nested_generated_samples_are_available_in_the_viewer(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        run = run_folder(root, "phone-cpu")
        samples = run / "inference_samples"
        nested = samples / "monomer-short"
        nested.mkdir(parents=True)
        paths = [samples / "legacy.cif", nested / "monomer-short_generated.cif"]
        for path in paths:
            path.write_text("data_test\n", encoding="utf-8")
        (nested / "linked.cif").symlink_to(paths[0])
        catalog, index = scan_library(root)
        self.assertCountEqual([item["name"] for item in catalog["structures"]], [path.name for path in paths])
        self.assertEqual({structure.path for structure in index.values()}, set(paths))

    def test_slow_reads_overlap_but_preserve_order_and_errors(self) -> None:
        barrier = threading.Barrier(4, timeout=5)
        workers = set()

        def read(i: int) -> int:
            if 8 <= i < 12:
                workers.add(threading.get_ident())
                barrier.wait()
            if i == 21:
                raise ValueError("unreadable")
            return i

        with patch("library.perf_counter", side_effect=[0, 1]):
            results = library.ordered_reads(read, range(32))
            self.assertEqual([next(results) for _ in range(21)], list(range(21)))
            with self.assertRaisesRegex(ValueError, "unreadable"):
                next(results)
        self.assertEqual(len(workers), 4)

        workers.clear()
        with patch("library.perf_counter", side_effect=AssertionError("Known large files need no sample")):
            self.assertEqual(list(library.ordered_reads(read, range(8, 12), large_files=True)), list(range(8, 12)))
        self.assertEqual(len(workers), 4)

    def test_fast_metadata_stays_serial_and_parallel_scan_preserves_order_and_limit(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        for i in range(23):
            run = run_folder(root, f"r-{i:02d}")
            (run / "example.cif").touch()
        with patch("library.ARCHIVE_LIMIT", 11):
            with patch("library.perf_counter", side_effect=[0, 0]), patch("library.ThreadPoolExecutor") as pool:
                serial = LibraryIndex().refresh(root)
                pool.assert_not_called()
            with patch("library.perf_counter", side_effect=[0, 1]):
                parallel = LibraryIndex().refresh(root)
        self.assertEqual(parallel.catalog["runs"], serial.catalog["runs"])
        self.assertEqual(parallel.catalog["structures"], serial.catalog["structures"])
        self.assertTrue(parallel.catalog["truncated"])
        self.assertEqual(len(parallel.runs), 23)

    @patch("library.ARCHIVE_LIMIT", 2)
    def test_sorted_prefix_skips_links_and_keeps_later_runs(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        target = root / "disease_runs/generations/group/target"
        samples = target / "first/inference_samples"
        samples.mkdir(parents=True)
        (target / "second").mkdir()
        (target / "linked").symlink_to(samples, target_is_directory=True)
        (samples / "00.cif").symlink_to(root / "external.cif")
        (root / "external.cif").touch()
        (samples / "01.pdb").mkdir()
        for name in ("Bee.PDB.gz", "alpha.cif", "00.txt"):
            (samples / name).touch()
        exact, _ = scan_library(root)
        self.assertFalse(exact["truncated"])
        for name in ("Z.mmcif", "c.pdb", "Delta.cif"):
            (samples / name).touch()
        catalog, index = scan_library(root)
        self.assertTrue(catalog["truncated"])
        self.assertEqual([run["name"] for run in catalog["runs"]], ["first", "second"])
        self.assertEqual([item["name"] for item in catalog["structures"]], ["alpha.cif", "Bee.PDB.gz"])
        self.assertEqual(catalog["structures"], exact["structures"])
        self.assertEqual([item["id"] for item in catalog["structures"]], list(index))

    def test_unchanged_metadata_is_reused_and_only_modified_records_are_read(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        valid = run_folder(root, "valid") / "generation.json"
        broken = run_folder(root, "broken") / "generation.json"
        missing = run_folder(root, "missing") / "generation.json"
        valid.write_text('{"binder_kind":"protein"}', encoding="utf-8")
        broken.write_text("{", encoding="utf-8")
        index = LibraryIndex()
        with patch("library.read_regular", wraps=library.read_regular) as read:
            cold = index.refresh(root)
            self.assertEqual(read.call_count, 2)
            read.reset_mock()
            self.assertIs(index.refresh(root), cold)
            read.assert_not_called()

            # Atomic replacement with the same size and modification time
            # still changes the identity of the metadata file.
            replacement = valid.with_name("new.json")
            info = valid.stat()
            replacement.write_text('{"binder_kind":"peptide"}', encoding="utf-8")
            os.utime(replacement, ns=(info.st_atime_ns, info.st_mtime_ns))
            replacement.replace(valid)
            missing.write_text('{"binder_kind":"ligand"}', encoding="utf-8")
            changed = index.refresh(root)
            self.assertNotEqual(changed.catalog["revision"], cold.catalog["revision"])
            self.assertEqual({call.args[0] for call in read.call_args_list}, {valid, missing})
            self.assertEqual(read.call_count, 2)
            self.assertEqual(
                {item["name"]: item["binder"] for item in changed.catalog["runs"]},
                {"valid": "peptide", "broken": "", "missing": "ligand"},
            )
            read.reset_mock()
            self.assertIs(index.refresh(root), changed)
            read.assert_not_called()

            # Metadata can change without affecting a public list label.
            valid.write_text('{"binder_kind":"peptide","note":"something changed"}', encoding="utf-8")
            same_list = index.refresh(root)
            self.assertIs(same_list.catalog, changed.catalog)
            self.assertEqual(read.call_count, 1)
            read.reset_mock()
            self.assertIs(index.refresh(root), same_list)
            read.assert_not_called()

    def test_failed_reads_retry_and_concurrent_writes_invalidate_metadata(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        record = run_folder(root, "run") / "generation.json"
        record.write_text('{"binder_kind":"protein"}', encoding="utf-8")
        index = LibraryIndex()
        with patch("library.read_regular", side_effect=ValueError("report_unreadable")):
            self.assertEqual(index.refresh(root).catalog["runs"][0]["binder"], "")
        self.assertEqual(index.refresh(root).catalog["runs"][0]["binder"], "protein")

        record.write_text('{"binder_kind":"ligand"}', encoding="utf-8")
        read_regular = library.read_regular

        def changing_record(*args, **kwargs) -> bytes:
            raw = read_regular(*args, **kwargs)
            record.write_text('{"binder_kind":"peptide"}', encoding="utf-8")
            return raw

        with patch("library.read_regular", side_effect=changing_record):
            self.assertEqual(index.refresh(root).catalog["runs"][0]["binder"], "ligand")
        self.assertEqual(index.refresh(root).catalog["runs"][0]["binder"], "peptide")

    def test_metadata_update_with_original_mtime_is_detected(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        record = run_folder(root, "run") / "generation.json"
        record.write_text('{"binder_kind":"protein"}', encoding="utf-8")
        index = LibraryIndex()
        before = record.stat()
        self.assertEqual(index.refresh(root).catalog["runs"][0]["binder"], "protein")
        # Some filesystems use a coarse kernel clock for ctime. Cross a tick
        # so the test exercises an edit with a changed filesystem version.
        time.sleep(0.02)
        record.write_text('{"binder_kind":"peptide"}', encoding="utf-8")
        os.utime(record, ns=(before.st_atime_ns, before.st_mtime_ns))
        self.assertEqual(record.stat().st_size, before.st_size)
        self.assertEqual(index.refresh(root).catalog["runs"][0]["binder"], "peptide")

    def test_unsupported_change_time_still_reads_available_metadata(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        record = run_folder(root, "run") / "generation.json"
        record.write_text('{"binder_kind":"protein"}', encoding="utf-8")
        index = LibraryIndex()
        with (
            patch("library._change_stamp", return_value=None),
            patch("library.read_regular", wraps=library.read_regular) as read,
        ):
            self.assertEqual(index.refresh(root).catalog["runs"][0]["binder"], "protein")
            self.assertEqual(index.refresh(root).catalog["runs"][0]["binder"], "protein")
            self.assertEqual(read.call_count, 2)

    def test_refresh_replaces_renamed_and_deleted_entries(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        first, second = run_folder(root, "first"), run_folder(root, "second")
        for run in (first, second):
            (run / "generation.json").write_text('{"binder_kind":"protein"}', encoding="utf-8")
            (run / "sample.cif").write_bytes(b"data_fixture\n")
        index = LibraryIndex()
        cold = index.refresh(root)
        rename = first.with_name("renamed")
        first.rename(rename)
        for path in second.iterdir():
            path.unlink()
        second.rmdir()
        extra = run_folder(root, "new")
        (extra / "sample.pdb").touch()
        changed = index.refresh(root)
        self.assertEqual([item["name"] for item in changed.catalog["runs"]], ["new", "renamed"])
        self.assertEqual([item["name"] for item in changed.catalog["structures"]], ["sample.pdb", "sample.cif"])
        for run_id in cold.runs:
            self.assertIsNone(index.run_folder(run_id))
        for structure_id in cold.structures:
            self.assertIsNone(index.structure(structure_id))
        self.assertEqual(changed.structures[changed.catalog["structures"][1]["id"]].coordinates(), b"data_fixture\n")

        (rename / "generation.json").unlink()
        self.assertEqual(index.refresh(root).catalog["runs"][1]["binder"], "")

    def test_scan_helper_returns_owned_catalogue_and_replaces_folder_index(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        run = run_folder(root, "run")
        folders = {}
        catalog, _ = scan_library(root, run_folders=folders)
        run_id = catalog["runs"][0]["id"]
        self.assertEqual(folders, {run_id: run})
        catalog["runs"].clear()
        self.assertEqual(len(scan_library(root)[0]["runs"]), 1)
        run.rmdir()
        scan_library(root, run_folders=folders)
        self.assertEqual(folders, {})

    def test_refresh_never_serves_a_link_replacing_an_indexed_file(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        run = run_folder(root, "run")
        record = run / "generation.json"
        structure = run / "sample.cif"
        record.write_text('{"binder_kind":"protein"}', encoding="utf-8")
        structure.touch()
        index = LibraryIndex()
        snapshot = index.refresh(root)

        outside = root / "external"
        outside.mkdir()
        for path in (record, structure):
            path.rename(outside / path.name)
            path.symlink_to(outside / path.name)
        with self.assertRaises(FileNotFoundError):
            next(iter(snapshot.structures.values())).coordinates()
        refreshed = index.refresh(root)
        self.assertEqual(refreshed.catalog["runs"][0]["binder"], "")
        self.assertEqual(refreshed.catalog["structures"], [])
        self.assertEqual(refreshed.structures, {})

    def test_run_replaced_by_link_after_enumeration_is_skipped(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        run = run_folder(root, "run")
        (run / "generation.json").write_text('{"binder_kind":"protein"}', encoding="utf-8")
        original = library._subfolders

        def swapped(directory: Path) -> Iterator[Path]:
            for folder in original(directory):
                if folder == run:
                    outside = root / "external"
                    run.rename(outside)
                    run.symlink_to(outside, target_is_directory=True)
                yield folder

        with patch("library._subfolders", side_effect=swapped):
            self.assertEqual(LibraryIndex().refresh(root).catalog["runs"], [])

    def test_simultaneous_refreshes_share_one_scan_and_failure(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        run_folder(root, "run")
        index = LibraryIndex()
        real_scan = library._scan_library

        def simultaneous_refresh(*, fail: bool) -> LibrarySnapshot | None:
            started, release = threading.Event(), threading.Event()
            joined = threading.Barrier(4)

            class SharedFuture(Future):
                def result(self, timeout: float | None = None) -> LibrarySnapshot:
                    joined.wait(5)
                    return super().result(timeout)

            def scan(*args) -> LibrarySnapshot:
                started.set()
                if not release.wait(5):
                    raise TimeoutError("test did not release the archive scan")
                if fail:
                    raise OSError("transient scan failure")
                return real_scan(*args)

            result = None
            with patch("library.Future", SharedFuture), patch("library._scan_library", side_effect=scan) as called:
                with ThreadPoolExecutor(max_workers=4) as pool:
                    leader = pool.submit(index.refresh, root)
                    try:
                        self.assertTrue(started.wait(5))
                        followers = [pool.submit(index.refresh, root) for _ in range(3)]
                        joined.wait(5)
                    finally:
                        release.set()
                    if fail:
                        for future in (leader, *followers):
                            with self.assertRaisesRegex(OSError, "transient scan failure"):
                                future.result(5)
                    else:
                        result = leader.result(5)
                        for future in followers:
                            self.assertIs(future.result(5), result)
                called.assert_called_once()
            return result

        result = simultaneous_refresh(fail=False)
        simultaneous_refresh(fail=True)

        # A failed shared scan neither erased the last valid index nor left
        # its callers waiting on the old error during the next refresh.
        run_id = result.catalog["runs"][0]["id"]
        self.assertEqual(index.run_folder(run_id), result.runs[run_id].folder)
        self.assertIs(index.refresh(root), result)

    def test_large_library_keeps_every_run_and_the_original_structure_limit(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        for number in range(library.ARCHIVE_LIMIT * 2):
            run = run_folder(root, f"run-{number:03d}")
            (run / "generation.json").write_text('{"binder_kind":"peptide"}', encoding="utf-8")
            (run / "generated.cif").touch()
        index = LibraryIndex()
        catalog = index.refresh(root).catalog
        self.assertEqual(len(catalog["runs"]), library.ARCHIVE_LIMIT * 2)
        self.assertEqual(len(catalog["structures"]), library.ARCHIVE_LIMIT)
        self.assertTrue(catalog["truncated"])
        with patch("library.read_regular", wraps=library.read_regular) as read:
            self.assertIs(index.refresh(root).catalog, catalog)
            read.assert_not_called()
