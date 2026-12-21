#!/usr/bin/env bash
# Build (CMake) and flash preenfm3-Evo over USB DFU (via CDC auto-DFU) or ST-Link (OpenOCD).
#
# Usage:
#   ./scripts/flash_usb.sh                # Build firmware & flash over USB DFU (auto-enters DFU via CDC)
#   ./scripts/flash_usb.sh --stlink       # Build firmware & flash over ST-Link (OpenOCD dual-bank)
#   ./scripts/flash_usb.sh --bootloader   # Build & flash bootloader v1.10 (0x08000000)
#   ./scripts/flash_usb.sh --all          # Build & flash bootloader + firmware
#   ./scripts/flash_usb.sh --no-build     # Skip CMake build, flash existing binary
#
# Environment overrides:
#   CDC_DEV=/dev/ttyACM1   DFU_SUDO=sudo   BUILD_DIR=build

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD_DIR="${BUILD_DIR:-$ROOT_DIR/build}"
METHOD="dfu"
TARGET="firmware"
DO_BUILD=1

for arg in "$@"; do
    case "$arg" in
        --stlink)     METHOD="stlink" ;;
        --dfu)        METHOD="dfu" ;;
        --bootloader) TARGET="bootloader" ;;
        --firmware)   TARGET="firmware" ;;
        --all)        TARGET="all" ;;
        --no-build)   DO_BUILD=0 ;;
        -h|--help)
            sed -n '2,12p' "$0" | sed 's/^# \{0,1\}//'
            exit 0
            ;;
        *)
            echo "Unknown option: $arg (try --help)" >&2
            exit 1
            ;;
    esac
done

# ---------------------------------------------------------------------------
# 1. Build with CMake
# ---------------------------------------------------------------------------
if [[ "$DO_BUILD" -eq 1 ]]; then
    if [[ ! -f "$BUILD_DIR/CMakeCache.txt" ]]; then
        echo "=== Configuring CMake ($BUILD_DIR) ==="
        cmake -S "$ROOT_DIR" -B "$BUILD_DIR" -DCMAKE_TOOLCHAIN_FILE="$ROOT_DIR/cmake/arm-none-eabi.cmake"
    fi

    CMAKE_TARGETS=()
    case "$TARGET" in
        firmware)   CMAKE_TARGETS=(preenfm3_firmware) ;;
        bootloader) CMAKE_TARGETS=(preenfm3_bootloader) ;;
        all)        CMAKE_TARGETS=(preenfm3_bootloader preenfm3_firmware) ;;
    esac

    echo "=== Building: ${CMAKE_TARGETS[*]} ==="
    cmake --build "$BUILD_DIR" --target "${CMAKE_TARGETS[@]}" -j"$(nproc)"
fi

FW_BIN="$BUILD_DIR/preenfm3_firmware.bin"
BL_BIN="$BUILD_DIR/preenfm3_bootloader.bin"

# ---------------------------------------------------------------------------
# 2. Flash via ST-Link (OpenOCD dual-bank)
# ---------------------------------------------------------------------------
if [[ "$METHOD" == "stlink" ]]; then
    if ! command -v openocd >/dev/null 2>&1; then
        echo "Error: openocd not found (sudo apt install openocd)" >&2
        exit 1
    fi
    CMD=""
    if [[ "$TARGET" == "bootloader" || "$TARGET" == "all" ]]; then
        CMD+="program $BL_BIN 0x08000000 verify; "
    fi
    if [[ "$TARGET" == "firmware" || "$TARGET" == "all" ]]; then
        CMD+="program $FW_BIN 0x08020000 verify; "
    fi
    CMD+="reset run; exit"
    echo "=== Flashing via ST-Link (OpenOCD dual-bank) ==="
    openocd -f interface/stlink.cfg -c "set DUAL_BANK 1" -f target/stm32h7x.cfg -c "$CMD"
    exit 0
fi

# ---------------------------------------------------------------------------
# 3. Flash via USB DFU (auto-trigger DFU over CDC if preenfm3 is running)
# ---------------------------------------------------------------------------
if ! command -v dfu-util >/dev/null 2>&1; then
    echo "Error: dfu-util not found (sudo apt install dfu-util)" >&2
    exit 1
fi

DFU_CMD=(dfu-util)
if [[ -n "${DFU_SUDO:-}" ]]; then
    DFU_CMD=("$DFU_SUDO" dfu-util)
fi

is_dfu_present() {
    "${DFU_CMD[@]}" -l 2>/dev/null | grep -q "0483:df11"
}

find_preenfm3_cdc() {
    if [[ -n "${CDC_DEV:-}" && -e "$CDC_DEV" ]]; then
        echo "$CDC_DEV"
        return 0
    fi
    for tty in /sys/class/tty/ttyACM*; do
        [[ -e "$tty" ]] || continue
        local prod_file="$tty/device/../product"
        if [[ -f "$prod_file" ]] && grep -qi "preenfm3" "$prod_file"; then
            echo "/dev/$(basename "$tty")"
            return 0
        fi
    done
    return 1
}

if ! is_dfu_present; then
    if CDC_PATH="$(find_preenfm3_cdc)"; then
        echo "=== Triggering DFU mode via $CDC_PATH ==="
        stty -F "$CDC_PATH" 115200 raw -echo 2>/dev/null || true
        printf "dfu\n" > "$CDC_PATH"
        echo -n "Waiting for STM32 DFU (0483:df11)"
        for _ in $(seq 1 25); do
            sleep 0.2
            if is_dfu_present; then
                echo " OK!"
                break
            fi
            echo -n "."
        done
        echo ""
    fi
fi

if ! is_dfu_present; then
    echo "Error: No STM32 DFU device (0483:df11) found." >&2
    echo "Tips: run with DFU_SUDO=sudo, or enter DFU manually (hold MENU at boot -> DFU), or use --stlink." >&2
    exit 1
fi

if [[ "$TARGET" == "bootloader" ]]; then
    echo "=== Flashing bootloader to 0x08000000 ==="
    "${DFU_CMD[@]}" -a 0 -d 0x0483:0xdf11 -D "$BL_BIN" -s 0x08000000:leave
elif [[ "$TARGET" == "firmware" ]]; then
    echo "=== Flashing firmware to 0x08020000 ==="
    "${DFU_CMD[@]}" -a 0 -d 0x0483:0xdf11 -D "$FW_BIN" -s 0x08020000:leave
else
    echo "=== Flashing bootloader (0x08000000) + firmware (0x08020000) ==="
    "${DFU_CMD[@]}" -a 0 -d 0x0483:0xdf11 -D "$BL_BIN" -s 0x08000000
    "${DFU_CMD[@]}" -a 0 -d 0x0483:0xdf11 -D "$FW_BIN" -s 0x08020000:leave
fi

echo "=== Done! ==="
