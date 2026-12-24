#!/usr/bin/env bash
# Builds engine-sim-app for how it really runs (profile-guided optimisation): some 2 to 6% faster, the same sound.
#
#   tools/build_profiled.sh [folder]        the result, build-profiled/ as it comes
#
# Its profile, <folder>/engine-sim.profdata, also serves a host that builds the library:
#   cmake ... -DENGINE_SIM_PROFILE_USE=<folder>/engine-sim.profdata
# Needs clang and its profiling runtime (libclang-rt-<version>-dev and llvm on Debian and Ubuntu).
set -euo pipefail

here=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "${1:-$here/build-profiled}"
out=$(cd "${1:-$here/build-profiled}" && pwd)
export CC=${CC:-clang} CXX=${CXX:-clang++}

# The llvm-profdata of the same version as the compiler: another may not read its profiles.
version=$("$CXX" -dumpversion | cut -d. -f1)
profdata=$(command -v "llvm-profdata-$version" || "$CXX" -print-prog-name=llvm-profdata)
command -v "$profdata" > /dev/null || { echo "llvm-profdata is missing: install llvm" >&2; exit 1; }

cmake -S "$here" -B "$out/generate" -DCMAKE_BUILD_TYPE=Release -DENGINE_SIM_PROFILE_GENERATE="$out/profiles"
cmake --build "$out/generate" --parallel --target engine-sim-app

# A four and a V6, with the pipes of both models, on one thread, so that the counts are the same every time.
rm -f "$out"/profiles/*.profraw
for engine in honda_f20c nissan_vq35; do
    script="$here/assets/engines/touge2k/$engine.mr"
    "$out/generate/engine-sim-app" --render pull --seconds 1 --pipes waveguide --threads 1 --out "$out/sounds" "$script" > /dev/null
done
"$out/generate/engine-sim-app" --render steady --seconds 0.2 --pipes euler --threads 1 --out "$out/sounds" "$script" > /dev/null
"$profdata" merge -o "$out/engine-sim.profdata" "$out"/profiles/*.profraw

cmake -S "$here" -B "$out" -DCMAKE_BUILD_TYPE=Release -DENGINE_SIM_PROFILE_USE="$out/engine-sim.profdata"
cmake --build "$out" --parallel --target engine-sim-app
echo "Built $out/engine-sim-app"
