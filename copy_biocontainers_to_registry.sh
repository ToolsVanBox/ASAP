#!/usr/bin/env bash
# copy_biocontainers_to_registry.sh - copy the quay.io/biocontainers images that ASAP uses into our Artifact Registry.
#
# Why: on GCP every task VM pulls its image; the 'biocontainers/...' ones come from quay.io on every pull (an external dependency, rate limits,
# an outage fails tasks). With the copy in our own registry (same region as the VMs) the pull is internal. The GATK4, GATK4-full and asap_r
# images are already there. Nothing else in the pipeline changes: after this has run, swap the docker.registry line in configs/nextflow.config
# (gcp profile) to params.artifact_registry_path.
#
# Layout: quay.io/biocontainers/<name>:<tag>  ->  $REGISTRY/biocontainers/<name>:<tag>   (this is exactly what Nextflow builds from
# 'biocontainers/<name>:<tag>' when docker.registry is $REGISTRY).
#
# Which images: every 'name = "image:tag"' entry of configs/containers.config EXCEPT those that do not come from biocontainers
# (asap_r, smurf, telomerecat; the gatk4* entries are full paths, and are skipped by the pattern). All of them are copied, also those of
# optional modules (SVs, copy number, HLA ...), because once docker.registry points at our registry a missing image would fail that module.
#
# Run in Google Cloud Shell (docker is there; same network as the registry), once:
#   gcloud auth configure-docker europe-west4-docker.pkg.dev
#   bash copy_biocontainers_to_registry.sh --dry-run      # list what would be copied
#   bash copy_biocontainers_to_registry.sh                # copy (images already in the registry are skipped; safe to re-run)
# Options:  --dry-run   only print     --only REGEX   copy only images whose "name:tag" matches REGEX (e.g. --only 'picard|fastqc')
# Env:      REGISTRY (default: the ASAP GCP registry)   CONFIG (default: configs/containers.config next to this script)
#
# Needs only docker and network access to quay.io. Each image is pulled as linux/amd64 (the Batch VMs are amd64), tagged, pushed and removed
# locally again so the Cloud Shell disk does not fill up. No bash 'set -e': a failing image is reported and the next one still runs.

REGISTRY=${REGISTRY:-europe-west4-docker.pkg.dev/pmc-gcp-box-d-pip-resources/pipeline-containers}
CONFIG=${CONFIG:-$(cd "$(dirname "$0")" && pwd)/configs/containers.config}
SRC=quay.io/biocontainers
DRY=0; ONLY=""
while [ $# -gt 0 ]; do
  case "$1" in
    --dry-run) DRY=1 ;;
    --only) shift; ONLY=${1:-} ;;
    *) echo "unknown option: $1"; exit 2 ;;
  esac
  shift
done

[ -r "$CONFIG" ] || { echo "cannot read $CONFIG"; exit 2; }
if [ "$DRY" = 0 ]; then
  command -v docker >/dev/null 2>&1 || { echo "docker not found (run this in Google Cloud Shell)"; exit 2; }
fi

# "name image:tag" per single-quoted entry; the three entries below are not biocontainers images
LIST=$(sed -nE "s/^[[:space:]]*([a-z0-9_]+)[[:space:]]*=[[:space:]]*'([^']+:[^']+)'.*/\1 \2/p" "$CONFIG" | grep -vE '^(asap_r|smurf|telomerecat) ')
[ -n "$ONLY" ] && LIST=$(echo "$LIST" | grep -E "$ONLY")
N=$(echo "$LIST" | grep -c .)
echo "registry : $REGISTRY/biocontainers"
echo "source   : $SRC   ($N images from $CONFIG)"
[ "$DRY" = 1 ] && echo "(dry run: nothing is copied)"
echo

done_n=0; skip_n=0; fail_n=0; FAILED=""
while read -r key img; do
  [ -z "$img" ] && continue
  src="$SRC/$img"; dst="$REGISTRY/biocontainers/$img"
  if [ "$DRY" = 1 ]; then echo "would copy  $img"; continue; fi
  if docker manifest inspect "$dst" >/dev/null 2>&1; then
    echo "skip (already there)  $img"; skip_n=$((skip_n + 1)); continue
  fi
  echo "copy  $img"
  if docker pull --platform linux/amd64 "$src" >/dev/null 2>&1 \
     && docker tag "$src" "$dst" \
     && docker push "$dst" >/dev/null 2>&1; then
    done_n=$((done_n + 1))
  else
    echo "  FAILED: $img"; fail_n=$((fail_n + 1)); FAILED="$FAILED $img"
  fi
  docker rmi "$dst" "$src" >/dev/null 2>&1
done <<EOF
$LIST
EOF

echo
if [ "$DRY" = 0 ]; then
  echo "copied $done_n, already there $skip_n, failed $fail_n"
  [ "$fail_n" -gt 0 ] && echo "failed:$FAILED"
  echo
  echo "check:  gcloud artifacts docker images list $REGISTRY/biocontainers --include-tags"
  [ "$fail_n" -gt 0 ] && exit 1
fi
exit 0
