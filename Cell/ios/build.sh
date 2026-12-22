#!/usr/bin/env bash
# Build only in a fresh directory. The host never mounts or executes the guest filesystem.
set -euo pipefail
umask 077
test -f .project-root && test -f pyproject.toml || { echo "Run at the H.U.M.A.N repository root." >&2; exit 1; }
if [ "$#" -ne 2 ]; then echo "Usage: bash Cell/ios/build.sh PHONE_RUNTIME FRESH_BUILDDIR" >&2; exit 2; fi
runtime=$(realpath "$1")
mkdir "$2"
work=$(realpath "$2")
firmware=${AAVMF_DIR:-/usr/share/AAVMF}
data=${QEMU_DATA_DIR:-/usr/share/qemu}
test -f "$firmware/AAVMF_CODE.fd" && test -f "$firmware/AAVMF_VARS.fd"
for exe in python3 curl gpgv sha256sum genisoimage qemu-system-aarch64 qemu-img; do
    command -v "$exe" >/dev/null || { echo "Missing $exe" >&2; exit 1; }
done
# Freeze the packaging step before starting the long guest boot. Editing a
# source file during provisioning must not mix two versions of the build.
cp -- Cell/ios/package.py Cell/ios/Human.png "$work/"
mkdir "$work/image" "$work/seed" "$work/payload"
python3 -B - "$runtime" "$work/payload" <<'PY'
import shutil, sys
from pathlib import Path
from Cell.phone_package import source_archive, verify_package

package, payload = map(Path, sys.argv[1:])
verify_package(package)
source_archive(payload / "source.tar.gz")
for name in ("venv.tar", "model.safetensors", "config.json"):
    shutil.copyfile(package / name, payload / name)
PY
for file in human-session human.service provision.sh workspace.py canvas-viewer.js; do
    tr -d '\r' < "Cell/ios/guest/$file" > "$work/payload/$file"
done
tr -d '\r' < Cell/ios/guest/user-data > "$work/seed/user-data"
bash -n "$work/payload/provision.sh"
bash -n "$work/payload/human-session"
printf 'instance-id: build-human\nlocal-hostname: human\n' > "$work/seed/meta-data"
cd "$work/payload"
sha256sum config.json model.safetensors venv.tar source.tar.gz human-session human.service workspace.py canvas-viewer.js > SHA256SUMS
cd "$work/image"
base=https://cloud-images.ubuntu.com/noble/current
name=noble-server-cloudimg-arm64.img
get_image_file() {
    if [ -n "${HUMAN_IMAGE_DIR:-}" ]; then
        cp -- "$HUMAN_IMAGE_DIR/$1" "$1"
    else
        curl -fsSL --retry 3 "$base/$1" -o "$1"
    fi
}
get_image_file SHA256SUMS
get_image_file SHA256SUMS.gpg
gpgv --keyring /usr/share/keyrings/ubuntu-cloudimage-keyring.gpg SHA256SUMS.gpg SHA256SUMS
awk -v n="*$name" '$2==n || $2==substr(n,2)' SHA256SUMS > expected.sum
test "$(wc -l < expected.sum)" -eq 1
get_image_file "$name"
sha256sum -c expected.sum
cd "$work"
genisoimage -quiet -iso-level 3 -r -volid HUMAN -o payload.iso payload
genisoimage -quiet -rock -joliet -volid cidata -o seed.iso seed
qemu-img create -q -f qcow2 -F qcow2 -b "image/$name" build.qcow2 32G
cp -L "$firmware/AAVMF_VARS.fd" build-efi.fd
# Parse the entire remaining script before waiting for QEMU. The build guest
# only needs a serial console. The exported guest gets a display from UTM.
{
  qemu-system-aarch64 -L "$data" -machine virt,accel=tcg,gic-version=3 -cpu max,sve=off -smp 4 -m 4096 \
    -drive "if=pflash,format=raw,unit=0,file=$firmware/AAVMF_CODE.fd,readonly=on" \
    -drive if=pflash,format=raw,unit=1,file=build-efi.fd \
    -drive file=build.qcow2,if=virtio,format=qcow2 \
    -drive file=seed.iso,if=virtio,format=raw,readonly=on \
    -drive file=payload.iso,if=virtio,format=raw,readonly=on \
    -device virtio-rng-pci -display none \
    -device qemu-xhci -device usb-kbd -device usb-tablet \
    -netdev user,id=net0 -device virtio-net-pci,netdev=net0,romfile= \
    -serial file:console.log -monitor none -no-reboot
  if ! grep -aq 'HUMAN_SETUP_COMPLETE' console.log || grep -aq 'HUMAN_SETUP_FAILED' console.log; then
    echo "Guest setup failed. Review console.log in the new build directory." >&2
    exit 1
  fi
  qemu-img check build.qcow2
  qemu-img convert -f qcow2 -O qcow2 -c -o compat=1.1 build.qcow2 HUMAN.qcow2
  qemu-img check HUMAN.qcow2
  python3 -B "$work/package.py" HUMAN.qcow2 package
  exit 0
}
