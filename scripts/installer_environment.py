"""Checks and private environment copies shared by the desktop installers."""

from __future__ import annotations

import errno
import hashlib
import importlib
import os
import re
import shutil
import stat
import subprocess
import sys
from pathlib import Path
from tempfile import NamedTemporaryFile


def require(condition: object, message: str) -> None:
    if not condition:
        raise SystemExit(message)


def write_record(path: Path, value: str) -> None:
    # Replace rather than truncate a possibly hard-linked previous record.
    with NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            stream.write(value)
            stream.close()
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


def verify_runtime(env: Path) -> None:
    import sysconfig

    require(
        sys.version_info[:2] == (3, 12) and sys.prefix != sys.base_prefix and Path(sys.prefix).resolve() == env,
        "Expected the selected local Python 3.12 environment.",
    )
    for name in ("purelib", "platlib", "scripts"):
        require(
            Path(sysconfig.get_path(name)).resolve().is_relative_to(env),
            "Package location outside the selected environment.",
        )


def check_installation(env: Path, uv: str, mac: bool = False) -> None:
    verify_runtime(env)
    subprocess.run([uv, "--no-config", "pip", "check", "--python", env / "bin/python", "--offline"], check=True)
    if mac:
        sys.path.insert(0, str(Path.cwd() / "src"))
        for module in (
            "rfproteina.disease.cli",
            "rfproteina.disease.generation_report_pdf",
            "rfproteina.disease.generation_report_images",
            "gemmi",
        ):
            importlib.import_module(module)
        from biotite.structure.io.pdbx import CIFFile  # noqa: F401

    sys.path.insert(0, str(Path.cwd() / "game-ui"))
    import serve

    serve.check_installation()


def cached_bytecode(entry: os.DirEntry[str], parent: Path) -> bool:
    # A .pyc outside __pycache__ can be a deliberately sourceless module.
    return (parent.name == "__pycache__" and entry.name.endswith(".pyc")) or (
        entry.name == "__pycache__" and entry.is_symlink()
    )


def independent_link(path: Path, root: Path, aliases: tuple[Path, ...] = ()) -> str:
    """Preserve internal links and relocate absolute links into the source tree."""
    link = os.readlink(path)
    target = Path(os.path.abspath(path.parent / link))
    for tree in (root, *aliases):
        if target.is_relative_to(tree):
            if tree == root and not os.path.isabs(link):
                return link
            return os.path.relpath(root / target.relative_to(tree), path.parent)

    # A virtual environment (including the optional nested tools) normally
    # shares a base Python executable. That is a dependency of the virtual
    # environment, outside the installed packages the upgrade can update.
    # Other external links could let a package installer write outside its
    # private tree. Never dereference them or silently redirect those writes.
    resolved = target.resolve()
    if resolved.is_relative_to(root):
        return os.path.relpath(resolved, path.parent)
    if (
        path.parent.name == "bin"
        and re.fullmatch(r"python(?:\d+(?:\.\d+)?)?", path.name)
        and resolved.parent.name == "bin"
        and re.fullmatch(r"python(?:\d+(?:\.\d+)?)?", resolved.name)
        and not (target.parent.parent / "pyvenv.cfg").exists()
        and not (resolved.parent.parent / "pyvenv.cfg").exists()
    ):
        return str(resolved)
    raise OSError(f"Cannot stage an external writable environment link: {path}")


def remove_entry(path: Path, mode: int) -> None:
    if stat.S_ISDIR(mode):
        shutil.rmtree(path)
    else:
        path.unlink()


def matching_attributes(source: Path, destination: Path) -> bool:
    # Preserve extended attributes (including capabilities) when present. An
    # unchanged executable's bytes alone do not prove that its metadata matches.
    if not hasattr(os, "listxattr"):
        return True
    try:
        names = set(os.listxattr(source, follow_symlinks=False))
        if names != set(os.listxattr(destination, follow_symlinks=False)):
            return False
        return all(
            os.getxattr(source, name, follow_symlinks=False) == os.getxattr(destination, name, follow_symlinks=False)
            for name in names
        )
    except OSError as error:
        return error.errno in (errno.EOPNOTSUPP, errno.ENOSYS)


def same_contents(source: Path, destination: Path, source_stat: os.stat_result, dest_stat: os.stat_result) -> bool:
    if (
        source_stat.st_size != dest_stat.st_size
        or dest_stat.st_nlink != 1
        or (source_stat.st_dev, source_stat.st_ino) == (dest_stat.st_dev, dest_stat.st_ino)
    ):
        return False
    if not matching_attributes(source, destination):
        return False
    # Size and mtime alone can miss a modified package. Compare actual bytes.
    with source.open("rb") as incoming, destination.open("rb") as previous:
        while chunk := incoming.read(256 * 1024):
            if chunk != previous.read(len(chunk)):
                return False
        return not previous.read(1)


class EnvironmentCopy:
    """Copy a package tree, reusing only independently owned verified files."""

    def __init__(self, source: Path, aliases: tuple[Path, ...] = ()):
        self.source = source
        self.aliases = aliases
        self.try_reflink = sys.platform.startswith("linux")
        self.copied = self.copied_bytes = self.reused = self.cache_files = 0

    def copy_regular(self, source: Path, destination: Path, source_stat: os.stat_result) -> None:
        # Linux's previous full copy used cp --reflink=auto. Keep copy-on-write
        # support where available, probing once on filesystems without it.
        if self.try_reflink:
            import fcntl

            with source.open("rb") as reader, destination.open("xb") as writer:
                try:
                    fcntl.ioctl(writer.fileno(), 0x40049409, reader.fileno())  # FICLONE
                except OSError:
                    self.try_reflink = False
                    shutil.copyfileobj(reader, writer, length=1024 * 1024)
            shutil.copystat(source, destination, follow_symlinks=False)
        else:
            shutil.copy2(source, destination, follow_symlinks=False)
        self.copied += 1
        self.copied_bytes += source_stat.st_size

    def copy_directory(self, source: Path, destination: Path, reuse: bool) -> None:
        previous = {}
        if reuse:
            with os.scandir(destination) as contents:
                previous = {entry.name: entry for entry in contents}
            mode = destination.stat().st_mode
            if not mode & stat.S_IWUSR:
                destination.chmod(mode | stat.S_IWUSR)
        else:
            destination.mkdir()

        with os.scandir(source) as contents:
            for entry in contents:
                if cached_bytecode(entry, source):
                    self.cache_files += 1
                    continue
                incoming = source / entry.name
                target = destination / entry.name
                old = previous.pop(entry.name, None)
                source_stat = entry.stat(follow_symlinks=False)
                dest_stat = old.stat(follow_symlinks=False) if old else None
                mode = source_stat.st_mode

                if stat.S_ISDIR(mode):
                    existing_dir = dest_stat is not None and stat.S_ISDIR(dest_stat.st_mode)
                    if dest_stat is not None and not existing_dir:
                        remove_entry(target, dest_stat.st_mode)
                    self.copy_directory(incoming, target, existing_dir)
                    continue
                if stat.S_ISLNK(mode):
                    link = independent_link(incoming, self.source, self.aliases)
                    if dest_stat is not None and stat.S_ISLNK(dest_stat.st_mode) and os.readlink(target) == link:
                        continue
                    if dest_stat is not None:
                        remove_entry(target, dest_stat.st_mode)
                    target.symlink_to(link)
                    shutil.copystat(incoming, target, follow_symlinks=False)
                    continue
                require(stat.S_ISREG(mode), f"Unsupported environment file: {incoming}")
                if (
                    dest_stat is not None
                    and stat.S_ISREG(dest_stat.st_mode)
                    and same_contents(incoming, target, source_stat, dest_stat)
                ):
                    if (mode, source_stat.st_mtime_ns) != (dest_stat.st_mode, dest_stat.st_mtime_ns):
                        shutil.copystat(incoming, target, follow_symlinks=False)
                    self.reused += 1
                    continue
                if dest_stat is not None:
                    remove_entry(target, dest_stat.st_mode)
                self.copy_regular(incoming, target, source_stat)

        # Delete only within the private staging tree, including old bytecode.
        for entry in previous.values():
            remove_entry(destination / entry.name, entry.stat(follow_symlinks=False).st_mode)
        shutil.copystat(source, destination, follow_symlinks=False)


def stage_environment(
    source: Path, destination: Path, *, reuse: bool, aliases: tuple[Path, ...] = ()
) -> EnvironmentCopy:
    require(source.is_dir() and not source.is_symlink(), "Invalid source environment.")
    require(not destination.is_symlink(), "Refusing a linked staging environment.")
    copier = EnvironmentCopy(source, aliases)
    if reuse and destination.is_dir():
        try:
            copier.copy_directory(source, destination, True)
            return copier
        except OSError as error:
            print(f"Incremental copy unavailable ({error}). Rebuilding the private staging environment.", flush=True)
            copier = EnvironmentCopy(source, aliases)
    if destination.exists():
        remove_entry(destination, destination.lstat().st_mode)
    copier.copy_directory(source, destination, False)
    return copier


_MANIFEST = ".human-manifest"
_READY = ".human-ready"


def environment_digest(root: Path) -> tuple[str, list[Path]]:
    """Fingerprint a Mac slot's installed files before reusing that inactive slot."""
    digest = hashlib.sha256()
    bytecode = []

    def visit(folder: Path) -> None:
        with os.scandir(folder) as contents:
            entries = sorted(contents, key=lambda entry: entry.name)
        for entry in entries:
            path = folder / entry.name
            if folder == root and entry.name in (_MANIFEST, _READY):
                continue
            if cached_bytecode(entry, folder):
                bytecode.append(path)
                continue
            mode = entry.stat(follow_symlinks=False).st_mode
            if stat.S_ISDIR(mode):
                # A runtime may create new, empty bytecode directories.
                visit(path)
                continue
            digest.update(os.fsencode(path.relative_to(root)) + b"\0" + str(mode).encode() + b"\0")
            if stat.S_ISLNK(mode):
                independent_link(path, root)
                digest.update(os.fsencode(os.readlink(path)) + b"\0")
            elif stat.S_ISREG(mode):
                if entry.stat(follow_symlinks=False).st_nlink != 1:
                    raise OSError("An installed file has another hard link.")
                with path.open("rb") as stream:
                    digest.update(hashlib.file_digest(stream, "sha256").digest())
            else:
                raise OSError(f"Unsupported environment file: {path}")

    visit(root)
    return digest.hexdigest() + "\n", bytecode


def reuse_macos_slot(env: Path) -> bool:
    verify_runtime(env)
    manifest = env / _MANIFEST
    if manifest.is_symlink() or not manifest.is_file():
        return False
    try:
        digest, bytecode = environment_digest(env)
        with manifest.open("rb") as record:
            if record.read(len(digest) + 1) != digest.encode():
                return False
        for path in bytecode:
            path.unlink()
    except OSError:
        return False
    return True


def record_macos_slot(env: Path, require_private: bool) -> None:
    manifest = env / _MANIFEST
    try:
        digest, _ = environment_digest(env)
        write_record(manifest, digest)
    except OSError:
        manifest.unlink(missing_ok=True)
        if require_private:
            raise


if __name__ == "__main__":
    action, path, *arguments = sys.argv[1:]
    env = Path(path)
    try:
        if action == "verify":
            verify_runtime(env)
        elif action == "reuse-macos":
            sys.exit(0 if reuse_macos_slot(env) else 1)
        elif action == "check":
            uv, platform, *record = arguments
            check_installation(env, uv, mac=(platform == "macos"))
            if record:
                record_macos_slot(env, require_private=(record == ["upgrade"]))
        else:
            raise SystemExit("Unknown environment check.")
    except subprocess.CalledProcessError as error:
        sys.exit(error.returncode)
    except OSError as error:
        sys.exit(f"Installer could not complete the operation: {error}")
