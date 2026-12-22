#!/bin/bash
# Runs only during the first boot of the disposable ARM64 build guest.
set -euo pipefail
test "$(uname -m)" = aarch64
test "$(id -u)" = 0
test -e /var/lib/cloud/instance
test "$(findmnt -rn -o LABEL /mnt/human)" = HUMAN
cd /mnt/human
test -f ./human.service
exec > >(tee -a /var/log/human-provision.log /dev/ttyAMA0) 2>&1
trap 'echo "HUMAN_SETUP_FAILED at line $LINENO"' ERR
echo HUMAN_SETUP_STARTED
export DEBIAN_FRONTEND=noninteractive
systemctl disable --now ssh.socket ssh.service 2>/dev/null || true
systemctl mask ssh.socket ssh.service
# Limit this build to the signed package indexes actually used for installation.
cat > /run/human-apt.conf <<'EOF'
Acquire::Languages "none";
Acquire::Retries "3";
Acquire::IndexTargets::deb::DEP-11::DefaultEnabled "false";
Acquire::IndexTargets::deb::CNF::DefaultEnabled "false";
#clear APT::Update::Post-Invoke-Success;
EOF
apt-get -c /run/human-apt.conf update
echo HUMAN_INDEXES_READY
apt-get -c /run/human-apt.conf install --no-install-recommends -y \
    xserver-xorg-core xinit x11-xserver-utils xserver-xorg-input-libinput xserver-xorg-video-fbdev \
    openbox python3-gi gir1.2-gtk-4.0 epiphany-browser xauth dbus-x11 fonts-dejavu-core libgl1 libgl1-mesa-dri libgomp1 libatomic1 \
    libxrender1 libxext6 python3.12 python3.12-venv ca-certificates curl
apt-get clean
echo HUMAN_BROWSER_READY
sha256sum -c SHA256SUMS
test ! -e /opt/human-venv
guest_home=$(getent passwd human | cut -d: -f6)
[[ "$guest_home" =~ ^/[A-Za-z0-9_/-]+$ ]]
test -d "$guest_home"
project="$guest_home/project"
test ! -e "$project"
tar --no-same-owner -xf venv.tar -C /opt
chmod -R a+rX,go-w /opt/human-venv
test -x /opt/human-venv/bin/python
printf '%s\n' "$project/src" > /opt/human-venv/lib/python3.12/site-packages/_rfd4_proteina.pth
install -d -o human -g human "$project"
runuser -u human -- tar -xzf source.tar.gz -C "$project"
# Run the same workspace with the guest's canvas renderer. Keep the normal
# WebGL renderer in browser Mirror and the independently signed Android app.
runuser -u human -- sh -c 'cat canvas-viewer.js >> "$1/Cell/phone-ui/phone-cpu.js"' sh "$project"
install -d /opt/human-model
install -m 0644 model.safetensors config.json /opt/human-model/
sed "s|@PROJECT@|$project|g" human.service > /run/human.service
install -m 0644 /run/human.service /etc/systemd/system/human.service
install -m 0755 human-session /usr/local/bin/human-session
install -m 0644 workspace.py /usr/local/bin/human-workspace
install -d -m 0755 /etc/systemd/system/getty@tty1.service.d
cat > /etc/systemd/system/getty@tty1.service.d/human.conf <<'EOF'
[Service]
ExecStart=
ExecStart=-/sbin/agetty --autologin human --noclear %I linux
EOF
cat > "$guest_home/.bash_profile" <<'EOF'
if [ "$(tty)" = "/dev/tty1" ]; then
    exec startx /usr/local/bin/human-session -- :0 vt1 -nolisten tcp
fi
EOF
chown human:human "$guest_home/.bash_profile"
install -o human -g human -m 0644 /dev/null "$guest_home/.hushlogin"
# Keep the device usable off the network. No particular host MAC is required.
cat > /etc/netplan/50-cloud-init.yaml <<'EOF'
network:
  version: 2
  ethernets:
    lan:
      match:
        name: "en*"
      dhcp4: true
      optional: true
EOF
chmod 0600 /etc/netplan/50-cloud-init.yaml
if ! grep -q '^/human.swap ' /etc/fstab; then
    fallocate -l 6G /human.swap
    chmod 600 /human.swap
    mkswap /human.swap
    echo '/human.swap none swap sw 0 0' >> /etc/fstab
fi
systemctl daemon-reload
systemctl enable human.service getty@tty1.service
systemctl set-default multi-user.target
test -f "$project/Cell/phone-ui/index.html"
test -f "$project/Cell/phone_cpu_engine.py"
test -z "$(find /etc/ssh -name 'ssh_host_*_key' -print -quit)"
touch /etc/cloud/cloud-init.disabled
echo HUMAN_SETUP_COMPLETE
