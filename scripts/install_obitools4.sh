#!/usr/bin/env bash
# Installs OBITools4 (obipcr = in silico PCR) into the ACTIVE conda environment.
# OBITools4 is not on bioconda; this uses the prebuilt binaries of the official
# GitHub release (https://github.com/metabarcoding/obitools4).
#   conda activate primers
#   bash scripts/install_obitools4.sh
set -euo pipefail
VERSION="${OBITOOLS_VERSION:-4.5.3}"

if [[ -z "${CONDA_PREFIX:-}" ]]; then
  echo "No conda environment active: run 'conda activate primers' first." >&2; exit 1
fi
case "$(uname -s)" in Darwin) os=darwin ;; Linux) os=linux ;; *) echo "Unsupported OS: $(uname -s)" >&2; exit 1 ;; esac
case "$(uname -m)" in arm64|aarch64) arch=arm64 ;; x86_64) arch=amd64 ;; *) echo "Unsupported CPU: $(uname -m)" >&2; exit 1 ;; esac

asset="obitools4_${VERSION}_${os}_${arch}.tar.gz"
url="https://github.com/metabarcoding/obitools4/releases/download/Release_${VERSION}/${asset}"
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT

echo "Downloading $asset ..."
curl -fsSL -o "$tmp/$asset" "$url"
mkdir "$tmp/bin" && tar -xzf "$tmp/$asset" -C "$tmp/bin"
find "$tmp/bin" -type f -name 'obi*' -exec cp {} "$CONDA_PREFIX/bin/" \;
[[ "$os" == darwin ]] && xattr -dr com.apple.quarantine "$CONDA_PREFIX"/bin/obi* 2>/dev/null || true

echo "Installed into $CONDA_PREFIX/bin:"
obipcr --version
