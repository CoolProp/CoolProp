#!/bin/bash
# EC2 user data (Ubuntu, x86-64 or arm64): build, check and time the density batch, upload, self-terminate.
# Launch with --instance-initiated-shutdown-behavior terminate and a role that can write to $DEST.
# aws_launch.sh fills in the @...@ fields.
exec > /var/log/density-batch.log 2>&1
shutdown -h +60 # hard limit, whatever else happens
set -uxo pipefail
export HOME=/root DEBIAN_FRONTEND=noninteractive
COMMIT=@COMMIT@ DEST=@DEST@/@NAME@
status="FAILED before the build"
finish() {
    echo "$status" > /root/status.txt
    if command -v aws; then
        aws s3 cp /var/log/density-batch.log "$DEST/log.txt"
        aws s3 cp /root/status.txt "$DEST/status.txt"
    fi
    shutdown -h now
}
trap finish EXIT
apt-get update && apt-get install -y git cmake g++ make python3 curl unzip || exit 1
curl -fsS "https://awscli.amazonaws.com/awscli-exe-linux-$(uname -m).zip" -o /root/aws.zip || exit 1
(cd /root && unzip -q aws.zip && ./aws/install) || exit 1
date -u | aws s3 cp - "$DEST/heartbeat.txt" || exit 1
git clone --filter=blob:none https://github.com/CoolProp/CoolProp.git /root/CoolProp && cd /root/CoolProp || exit 1
git checkout "$COMMIT" && git submodule update --init --recursive --depth 1 || exit 1
{ lscpu; g++ --version; uname -a; } > /root/machine.txt
aws s3 cp /root/machine.txt "$DEST/machine.txt"
status="FAILED in the build"
bash dev/density_batch/build_linux.sh || { tail -50 build_batch_*.log; exit 1; }
status="FAILED in the accuracy check"
./build_batch_generic/Main check > check_generic.txt 2>&1 & g=$!
./build_batch_native/Main check > check_native.txt 2>&1 & n=$!
wait $g; rg=$?
wait $n; rn=$?
aws s3 cp check_generic.txt "$DEST/check_generic.txt"
aws s3 cp check_native.txt "$DEST/check_native.txt"
[ $rg -eq 0 ] && [ $rn -eq 0 ] || exit 1
status="FAILED in the timings"
systemctl stop unattended-upgrades apt-daily.timer apt-daily-upgrade.timer snapd.socket snapd
rm -f dev/density_batch/boltzmann_*.txt # the timing script writes these names; stale copies must not be uploaded
bash dev/density_batch/time_when_idle.sh || exit 1
for v in generic native; do
    for r in 1 2; do aws s3 cp "dev/density_batch/boltzmann_${v}_$r.txt" "$DEST/time_${v}_$r.txt" || exit 1; done
done
status=OK
