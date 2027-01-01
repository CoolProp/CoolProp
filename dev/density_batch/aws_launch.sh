#!/bin/bash
# Launch one self-terminating benchmark instance per CPU type.  Dry run unless GO=1.
# Usage: [GO=1] aws_launch.sh <commit> <s3://bucket/prefix> <instance role> <amd64 AMI> <arm64 AMI> type...
set -euo pipefail
commit=$1 dest=$2 role=$3 amd=$4 arm=$5
shift 5
here=$(cd "$(dirname "$0")" && pwd)
dry=--dry-run
[ "${GO:-0}" = 1 ] && dry=--no-dry-run
for t in "$@"; do
    ami=$amd
    case "${t%%.*}" in *g) ami=$arm ;; esac
    ud=$(mktemp)
    sed -e "s|@NAME@|${t%%.*}|g" -e "s|@COMMIT@|$commit|" -e "s|@DEST@|$dest|" "$here/aws_user_data.sh" > "$ud"
    tags="ResourceType=instance,Tags=[{Key=Name,Value=density-batch-${t%%.*}}]"
    rc=0
    out=$(aws ec2 run-instances $dry --image-id "$ami" --instance-type "$t" --count 1 \
        --iam-instance-profile "Name=$role" --metadata-options HttpTokens=required \
        --instance-initiated-shutdown-behavior terminate --user-data "file://$ud" \
        --block-device-mappings 'DeviceName=/dev/sda1,Ebs={VolumeSize=30,VolumeType=gp3,DeleteOnTermination=true}' \
        --tag-specifications "$tags" --query 'Instances[0].InstanceId' --output text 2>&1) || rc=$?
    echo "$t: exit $rc $out"
    rm -f "$ud"
done
