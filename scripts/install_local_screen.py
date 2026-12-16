"""Prepare one isolated CPU installation on Linux. Verification is a separate step."""

import argparse
import hashlib
import shutil
import subprocess
import tarfile
import tempfile
import zipfile
from pathlib import Path
from urllib.request import urlopen

from rfproteina.disease.local_screens import BY_KEY, SCREENS, LocalScreen

PACKAGES = {
    "bbbscope": ("3.11.15", "rdkit==2025.9.5 numpy==1.26.4 scikit-learn==1.8.0 scipy==1.17.1 pandas==3.0.5 "
                 "streamlit==1.68.0 pyarrow==19.0.1"),
    "flps": ("3.12.10", ""),
    "liability_predictor": ("3.9.25", "xgboost==1.6.2 rdkit==2024.9.6 numpy==1.26.4 scipy==1.13.1 "
                            "scikit-learn==1.5.2 matplotlib==3.9.4 tqdm==4.67.1 setuptools==75.8.0"),
    "metapredict": ("3.12.10", "torch==2.8.0+cpu numpy==2.2.6 pytest==8.4.2 ./source"),
    "amesformer": ("3.12.10", "torch==2.3.1+cpu ./source"),
    # Read the pinned supplementary workbooks in isolation. This environment cannot score ligands.
    "ocular_toxicity_qsar": ("3.12.10", "openpyxl==3.1.5 et-xmlfile==2.0.0"),
    "aiki_sol": ("3.12.10", "torch==2.8.0+cpu transformers==4.55.4 ./source"),
    "carcpnu": ("3.12.10", "torch==2.8.0+cpu torch-geometric==2.3.1 numpy==1.26.4 pandas==2.3.0 "
                "scikit-learn==1.7.2 scipy==1.15.3 rdkit==2025.3.6 iterative-stratification==0.1.7 "
                "matplotlib==3.10.1 seaborn==0.13.2 networkx==3.7 setuptools==80.9.0"),
    "lilly_medchem_rules": ("3.12.10", ""),
    "picalculax": ("3.11.15", "rdkit==2024.9.6 numpy==1.26.4"),
}


def download(url: str, path: Path, checksum: str) -> None:
    """Reuse only a matching asset. Never replace a user's existing file."""
    def check(file: Path) -> None:
        with file.open("rb") as stream:
            if hashlib.file_digest(stream, "md5" if len(checksum) == 32 else "sha256").hexdigest() != checksum:
                raise ValueError(f"The checksum failed for {path.name}.")

    if path.exists():
        check(path)
        return
    path.parent.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        data = Path(tmp) / "asset"
        with urlopen(url, timeout=180) as response, data.open("xb") as output:
            shutil.copyfileobj(response, output, 1024 * 1024)
        check(data)
        path.hardlink_to(data)


def install(screen: LocalScreen) -> None:
    version, packages = PACKAGES[screen.key]
    root = screen.root
    root.mkdir(parents=True, exist_ok=True)
    uv = shutil.which("uv") or Path.home() / ".local/bin/uv"

    def run(*args: str | Path) -> None:
        subprocess.run(args, cwd=root, check=True)

    if not (root / "source").exists():
        run("git", "init", "-q", "source")
        run("git", "-C", "source", "fetch", "-q", "--depth=1", screen.source + ".git", screen.revision)
        run("git", "-C", "source", "checkout", "-q", "--detach", screen.revision)
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root / "source", text=True).strip()
    if head != screen.revision:
        raise SystemExit("Upstream revision differs. Preserve this installation and select a new HUMAN_SCREENING_ROOT.")
    run("git", "-C", "source", "diff", "--quiet", "HEAD")
    if not screen.python.is_file():
        run(uv, "venv", "--python", version, screen.environment)
    if packages:
        flags = ["--torch-backend", "cpu"] if "torch==" in packages else []
        run(uv, "pip", "install", "--python", screen.python, *flags, *packages.split())
        run(uv, "pip", "check", "--python", screen.python)
    if screen.key == "flps":
        download("https://biology.mcgill.ca/faculty/harrison/fLPS2examples.tar.gz",
                 root / "fLPS2examples.tar.gz", "75690eed3ff5c6692ea1ac747aca34d460bb9e5c84bc7d1b7504823a63195438")
        with tarfile.open(root / "source/fLPS2programs.tar.gz") as archive:
            archive.extract("fLPS2programs/bin/linux/fLPS2", root, filter="data")
    if screen.key == "lilly_medchem_rules":
        run("make", "-C", "source/supporting_libraries", "-j4", "install")
        run("make", "-C", "source/Molecule", "-j4", "install")
    if screen.key == "aiki_sol":
        download("https://zenodo.org/api/records/20171586/files/apache_tier__aikisol_v2_canonical_147k_full.pt/content",
                 root / "aikisol_v2_canonical_147k_full.pt", "92ab0cc77dfaa78a66094dbf9493b38d")
        revision = "08e4846e537177426273712802403f7ba8261b6c"
        for name, digest in {
            "config.json": "539095c22efc52a09d6147074ba4ca119f76a890df5901213b2b55f7d2f96b2b",
            "special_tokens_map.json": "3aedcd4211c0d43aec4e607ff60a63255f3174ead795e997350f09a5f8cd9ee1",
            "tokenizer_config.json": "7e9161ecdb548ec45a41cbc6b24aa4476fdd418461f491c4207baa99419a29ad",
            "vocab.txt": "0b82cc0a7c7cf9e567b1e5892d793285b9fbae822c964ca48696f7db44598e03",
        }.items():
            download(f"https://huggingface.co/facebook/esm2_t33_650M_UR50D/resolve/{revision}/{name}",
                     root / "tokenizer" / name, digest)
    if screen.key == "carcpnu":
        bundle = root / "CarcPNU-reproducibility-v1.0.0.zip"
        download("https://zenodo.org/records/24273180/files/" + bundle.name, bundle,
                 "ba538f8d050e7c7c1af0097f75fa7470")
        if not (root / bundle.stem).exists():
            with zipfile.ZipFile(bundle) as archive:
                archive.extractall(root)
        run(screen.python, "-I", "source/scripts/fetch_upstream.py")
    lock = subprocess.check_output([uv, "pip", "freeze", "--python", screen.python], cwd=root, text=True)
    (root / "environment.lock").write_text(lock.replace((root / "source").as_uri(), "./source"))
    if screen.blocked:
        print(f"Prepared reference files only for {screen.key}. {screen.blocked}.")
    else:
        print(f"Prepared {screen.key}. Run scripts/verify_local_screen.py {screen.key} to check the native outputs.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method", choices=sorted(screen.key for screen in SCREENS if screen.key in PACKAGES))
    install(BY_KEY[parser.parse_args().method])
