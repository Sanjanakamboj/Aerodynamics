#!/usr/bin/env bash
set -euo pipefail

# The runner keeps this private build directory for the rest of the job.
build=$(mktemp -d "${RUNNER_TEMP:?}/xfoil.XXXXXXXX")
cd "$build"
base=https://deb.debian.org/debian/pool/main/x/xfoil
source_tar=xfoil_6.99.dfsg+1.orig.tar.gz
patch_tar=xfoil_6.99.dfsg+1-3.debian.tar.xz
for archive in "$source_tar" "$patch_tar"; do
    curl --fail --silent --show-error --location --retry 3 --output "$archive" "$base/$archive"
done

# SHA-256 digests from Debian's signed xfoil_6.99.dfsg+1-3.dsc.
sha256sum -c - <<EOF
f5ece350981f35f7b5b4cef540c921ffad877b0942591efb88bad76cc08b597a  $source_tar
b6688dc60a8437fbabb0da80fdceb623bcdd6c4f35ca8afbe130f817c6140837  $patch_tar
EOF
tar -xzf "$source_tar" --strip-components=1
tar -xJf "$patch_tar"
while read -r fix; do
    patch -p1 < "debian/patches/$fix"
done < debian/patches/series

# Match precision across libraries and override the packaged debug traps.
# The supplied frplot0 stub omits the optional instability frequency plots.
flags='-O2 -fdefault-real-8 -fallow-argument-mismatch -std=legacy'
make -C plotlib FFLAGS="$flags"
make -C bin xfoil FFLAGS="$flags" FFLOPT="$flags" OSOBJ=frplot0.o
test -x "$build/bin/xfoil"
printf 'XFOIL_BIN=%s\n' "$build/bin/xfoil" >> "${GITHUB_ENV:?}"
