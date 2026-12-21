#!/usr/bin/env bash
# Build preenfm3-Evo with CMake and print exact memory usage (% and free bytes) for every region.
#
# Usage:
#   ./scripts/build.sh                # Build firmware + print memory table
#   ./scripts/build.sh --bootloader   # Build bootloader + print memory table
#   ./scripts/build.sh --all          # Build bootloader + firmware + print both tables
#   ./scripts/build.sh --clean        # Clean build directory before building

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD_DIR="${BUILD_DIR:-$ROOT_DIR/build}"
TARGET="firmware"
DO_CLEAN=0

for arg in "$@"; do
    case "$arg" in
        --firmware)   TARGET="firmware" ;;
        --bootloader) TARGET="bootloader" ;;
        --all)        TARGET="all" ;;
        --clean)      DO_CLEAN=1 ;;
        -h|--help)
            sed -n '2,8p' "$0" | sed 's/^# \{0,1\}//'
            exit 0
            ;;
        *)
            echo "Unknown option: $arg (try --help)" >&2
            exit 1
            ;;
    esac
done

if [[ ! -f "$BUILD_DIR/CMakeCache.txt" ]]; then
    cmake -S "$ROOT_DIR" -B "$BUILD_DIR" -DCMAKE_TOOLCHAIN_FILE="$ROOT_DIR/cmake/arm-none-eabi.cmake"
fi

if [[ "$DO_CLEAN" -eq 1 ]]; then
    cmake --build "$BUILD_DIR" --target clean
fi

CMAKE_TARGETS=()
case "$TARGET" in
    firmware)   CMAKE_TARGETS=(preenfm3_firmware) ;;
    bootloader) CMAKE_TARGETS=(preenfm3_bootloader) ;;
    all)        CMAKE_TARGETS=(preenfm3_bootloader preenfm3_firmware) ;;
esac

cmake --build "$BUILD_DIR" --target "${CMAKE_TARGETS[@]}" -j"$(nproc)"

print_mem_table() {
    local name="$1"
    local elf_file="$BUILD_DIR/${name}"
    local map_file="$BUILD_DIR/${name}.map"
    local bin_file="$BUILD_DIR/${name}.bin"
    if [[ ! -f "$elf_file" || ! -f "$map_file" ]]; then
        return
    fi
    python3 - "$name" "$elf_file" "$map_file" "$bin_file" <<'PY'
import os, re, subprocess, sys

name, elf_path, map_path, bin_path = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
with open(map_path, "r", errors="replace") as f:
    txt = f.read()

mc = re.search(r"Memory Configuration\s*\n\s*Name\s+Origin\s+Length\s+Attributes\s*\n(.*?)\n\s*\n", txt, re.S)
regions = {}
if mc:
    for line in mc.group(1).splitlines():
        m = re.match(r"\s*(\S+)\s+(0x[0-9a-fA-F]+)\s+(0x[0-9a-fA-F]+)", line)
        if m and m.group(1) != "*default*":
            regions[m.group(1)] = (int(m.group(2), 16), int(m.group(3), 16))

used = {r: 0 for r in regions}
out = subprocess.check_output(["arm-none-eabi-objdump", "-h", elf_path], text=True)
lines = out.splitlines()
for i, line in enumerate(lines):
    m = re.match(r"\s*\d+\s+(\S+)\s+([0-9a-fA-F]+)\s+([0-9a-fA-F]+)\s+([0-9a-fA-F]+)", line)
    if not m or i + 1 >= len(lines):
        continue
    flags = lines[i + 1]
    if "ALLOC" not in flags:
        continue
    size = int(m.group(2), 16)
    vma = int(m.group(3), 16)
    lma = int(m.group(4), 16)
    if size == 0:
        continue
    for r, (org, length) in regions.items():
        if org <= vma < org + length:
            used[r] += size
            break
    if "FLASH" in regions and "LOAD" in flags:
        forg, flen = regions["FLASH"]
        if forg <= lma < forg + flen and not (forg <= vma < forg + flen):
            used["FLASH"] += size

bin_sz = os.path.getsize(bin_path) if os.path.exists(bin_path) else 0
print(f"\n=== {name} (bin: {bin_sz:,} B / {bin_sz/1024:.1f} KB) ===")
print(f"{'Region':<10} {'Used':>10} {'Total':>10} {'Free':>10} {'Usage':>8}")
print("-" * 52)
order = ["DTCMRAM", "RAM_D1", "RAM_D2", "RAM_D2B", "RAM_D2C", "RAM_D3", "ITCMRAM", "FLASH"]
for r in order:
    if r not in regions:
        continue
    total = regions[r][1]
    u = used[r]
    free = total - u
    pct = 100.0 * u / total if total else 0.0
    print(f"{r:<10} {u:>9,d} B {total:>9,d} B {free:>9,d} B {pct:>7.2f}%")
PY
}

for t in "${CMAKE_TARGETS[@]}"; do
    print_mem_table "$t"
done
