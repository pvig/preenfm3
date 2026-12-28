cmake_minimum_required(VERSION 3.20)

project(preenfm3 LANGUAGES C CXX ASM)

set(CMAKE_C_STANDARD 11)
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ---------------------------------------------------------------------------
# TinyUSB (INTERFACE library — configured by each target's tusb_config.h)
# ---------------------------------------------------------------------------
set(TUSB_DIR "${CMAKE_SOURCE_DIR}/third_party/tinyusb/src")
add_library(tinyusb INTERFACE)
target_include_directories(tinyusb INTERFACE
    "${TUSB_DIR}"
)
target_sources(tinyusb INTERFACE
    "${TUSB_DIR}/tusb.c"
    "${TUSB_DIR}/common/tusb_fifo.c"
    "${TUSB_DIR}/device/usbd.c"
    "${TUSB_DIR}/class/audio/audio_device.c"
    "${TUSB_DIR}/class/cdc/cdc_device.c"
    "${TUSB_DIR}/class/midi/midi_device.c"
    "${TUSB_DIR}/class/msc/msc_device.c"
    "${TUSB_DIR}/portable/synopsys/dwc2/dcd_dwc2.c"
    "${TUSB_DIR}/portable/synopsys/dwc2/dwc2_common.c"
)

# ---------------------------------------------------------------------------
# Shared preenfm3lib (INTERFACE so each target uses its own HAL config)
# ---------------------------------------------------------------------------
set(LIB_DIR "${CMAKE_SOURCE_DIR}/lib")
set(BL_DIR "${CMAKE_SOURCE_DIR}/bootloader")
set(FW_DIR "${CMAKE_SOURCE_DIR}/firmware")
add_library(preenfm3lib INTERFACE)
target_include_directories(preenfm3lib INTERFACE
    "${LIB_DIR}/Inc"
)
target_sources(preenfm3lib INTERFACE
    "${LIB_DIR}/Src/adafruit_802_sd.c"
    "${LIB_DIR}/Src/diskio.c"
    "${LIB_DIR}/Src/Encoders.cpp"
    "${LIB_DIR}/Src/fatfs.c"
    "${LIB_DIR}/Src/ff.c"
    "${LIB_DIR}/Src/ff_gen_drv.c"
    "${LIB_DIR}/Src/fonts.c"
    "${LIB_DIR}/Src/ili9341.c"
    "${LIB_DIR}/Src/preenfm3lib.c"
    "${LIB_DIR}/Src/RingBuffer.cpp"
    "${LIB_DIR}/Src/sd_diskio.c"
    "${LIB_DIR}/Src/stm32h7xx_nucleo_bus.c"
    "${LIB_DIR}/Src/syscall.c"
    "${LIB_DIR}/Src/TftDisplay.cpp"
)

# ---------------------------------------------------------------------------
# Bootloader target (v1.10 — TinyUSB MSC + DFU + Auto-Flash + 2MB Bank1/2)
# ---------------------------------------------------------------------------
file(GLOB BL_SRC_FILES CONFIGURE_DEPENDS
    "${BL_DIR}/Src/*.c"
    "${BL_DIR}/Src/*.cpp"
    "${BL_DIR}/Src/usb/*.c"
    "${BL_DIR}/Drivers/STM32H7xx_HAL_Driver/Src/*.c"
)
# Exclude legacy ST USB MSC storage interface (replaced by TinyUSB usb_msc.c)
list(FILTER BL_SRC_FILES EXCLUDE REGEX ".*/Src/usbd_storage_if\\.c$")

add_executable(preenfm3_bootloader
    ${BL_SRC_FILES}
    "${BL_DIR}/Startup/startup_stm32h753vitx.s"
)

target_include_directories(preenfm3_bootloader PRIVATE
    "${BL_DIR}/Inc"
    "${BL_DIR}/Src/usb"
    "${BL_DIR}/Drivers/STM32H7xx_HAL_Driver/Inc"
    "${BL_DIR}/Drivers/STM32H7xx_HAL_Driver/Inc/Legacy"
    "${FW_DIR}/Drivers/STM32H7xx_HAL_Driver/Inc"
    "${BL_DIR}/Drivers/CMSIS/Include"
    "${BL_DIR}/Drivers/CMSIS/Device/ST/STM32H7xx/Include"
)

target_compile_definitions(preenfm3_bootloader PRIVATE
    USE_HAL_DRIVER
    LQFP144
    STM32H753xx
)

target_compile_options(preenfm3_bootloader PRIVATE
    -Os
    -g3
    -fdata-sections
    -ffunction-sections
    -fno-tree-vectorize
)

target_link_libraries(preenfm3_bootloader PRIVATE
    preenfm3lib
    tinyusb
    m
)

target_link_options(preenfm3_bootloader PRIVATE
    -T${BL_DIR}/STM32H753VITX_FLASH.ld
    -Wl,--gc-sections
    -Wl,-Map=${CMAKE_BINARY_DIR}/preenfm3_bootloader.map
    -Wl,--print-memory-usage
)

add_custom_command(TARGET preenfm3_bootloader POST_BUILD
    COMMAND ${CMAKE_OBJCOPY} -O binary $<TARGET_FILE:preenfm3_bootloader> "${CMAKE_BINARY_DIR}/preenfm3_bootloader.bin"
    COMMAND ${CMAKE_SIZE} $<TARGET_FILE:preenfm3_bootloader>
    COMMENT "Generating preenfm3_bootloader.bin"
)

# ---------------------------------------------------------------------------
# 9W9 TR-909 drum engine generated samples & lookup tables (Flash .rodata)
# ---------------------------------------------------------------------------
find_package(Python3 COMPONENTS Interpreter REQUIRED)
set(DRUM909_DIR         "${FW_DIR}/Src/synth/drum909/9W9")
set(DRUM909_GEN_DIR     "${CMAKE_BINARY_DIR}/generated/drum909")
set(DRUM909_GEN_SAMPLES "${DRUM909_GEN_DIR}/x0x_drum_samples.h")
set(DRUM909_GEN_TABLES  "${DRUM909_GEN_DIR}/x0x_drum_tables.h")

add_custom_command(
    OUTPUT "${DRUM909_GEN_SAMPLES}" "${DRUM909_GEN_TABLES}"
    COMMAND ${CMAKE_COMMAND} -E make_directory "${DRUM909_GEN_DIR}"
    COMMAND ${Python3_EXECUTABLE} "${DRUM909_DIR}/tools/gen_drum_samples.py" "${DRUM909_GEN_SAMPLES}"
    DEPENDS
        "${DRUM909_DIR}/tools/gen_drum_samples.py"
        "${DRUM909_DIR}/assets/909/hh.wav"
        "${DRUM909_DIR}/assets/909/ride.wav"
        "${DRUM909_DIR}/assets/909/crash.wav"
    COMMENT "Generating 9W9 TR-909 sample and lookup tables"
    VERBATIM
)
add_custom_target(drum909_generated DEPENDS "${DRUM909_GEN_SAMPLES}" "${DRUM909_GEN_TABLES}")

# ---------------------------------------------------------------------------
# TB-303 (Open303 + Devilfish + RAT) band-limited wavetables (Flash .rodata)
# ---------------------------------------------------------------------------
set(TB303_DIR        "${FW_DIR}/Src/synth/tb303")
set(TB303_GEN_DIR    "${CMAKE_BINARY_DIR}/generated/tb303")
set(TB303_WAVETABLES "${TB303_GEN_DIR}/tb303_wavetables.h")
set(TB303_GENERATOR  "${TB303_GEN_DIR}/gen_wavetables")

find_program(TB303_HOST_CXX NAMES c++ g++ clang++ REQUIRED)
add_custom_command(
    OUTPUT "${TB303_WAVETABLES}"
    COMMAND ${CMAKE_COMMAND} -E make_directory "${TB303_GEN_DIR}"
    COMMAND ${TB303_HOST_CXX} -std=c++11 -O2 -I${TB303_DIR}/open303
            "${TB303_DIR}/tools/gen_wavetables.cpp"
            "${TB303_DIR}/open303/rosic_MipMappedWaveTable.cpp"
            "${TB303_DIR}/open303/rosic_FourierTransformerRadix2.cpp"
            "${TB303_DIR}/open303/rosic_Complex.cpp"
            "${TB303_DIR}/open303/rosic_RealFunctions.cpp"
            "${TB303_DIR}/open303/rosic_NumberManipulations.cpp"
            "${TB303_DIR}/open303/rosic_FunctionTemplates.cpp"
            "${TB303_DIR}/open303/GlobalFunctions.cpp"
            -o "${TB303_GENERATOR}"
    COMMAND "${TB303_GENERATOR}" "${TB303_WAVETABLES}"
    DEPENDS
        "${TB303_DIR}/tools/gen_wavetables.cpp"
        "${TB303_DIR}/open303/rosic_MipMappedWaveTable.cpp"
        "${TB303_DIR}/open303/rosic_MipMappedWaveTable.h"
        "${TB303_DIR}/open303/rosic_FourierTransformerRadix2.cpp"
    COMMENT "Generating TB-303 band-limited wavetables"
    VERBATIM
)
add_custom_target(tb303_generated DEPENDS "${TB303_WAVETABLES}")

# ---------------------------------------------------------------------------
# FMini (Felucca-Engines Minimoog VA) generated lookup tables (Flash .rodata)
# ---------------------------------------------------------------------------
set(FMINI_DIR     "${FW_DIR}/Src/synth/fmini")
set(FMINI_GEN_DIR "${CMAKE_BINARY_DIR}/generated/fmini")
set(FMINI_TABLES  "${FMINI_GEN_DIR}/fe_tables.h")

add_custom_command(
    OUTPUT "${FMINI_TABLES}"
    COMMAND ${CMAKE_COMMAND} -E make_directory "${FMINI_GEN_DIR}"
    COMMAND ${Python3_EXECUTABLE} "${FMINI_DIR}/tools/gen_engine_tables.py" --fs 47916 "${FMINI_TABLES}"
    DEPENDS "${FMINI_DIR}/tools/gen_engine_tables.py"
    COMMENT "Generating FMini engine tables (47916 Hz)"
    VERBATIM
)
add_custom_target(fmini_generated DEPENDS "${FMINI_TABLES}")

# ---------------------------------------------------------------------------
# Firmware target (preenfm3-Evo)
# ---------------------------------------------------------------------------
file(GLOB_RECURSE FW_SRC_FILES CONFIGURE_DEPENDS
    "${FW_DIR}/Src/*.c"
    "${FW_DIR}/Src/*.cpp"
)
# Exclude files duplicated in lib/Src + legacy ST USB stack + TB-303 host generator/FFT files
list(FILTER FW_SRC_FILES EXCLUDE REGEX ".*/Src/(hardware/Encoders\\.cpp|hardware/TftDisplay\\.cpp|utils/RingBuffer\\.cpp|usb_device\\.c|usbd_audio_if\\.c|usbd_conf\\.c|usbd_desc\\.c|usbd_desc_midi\\.c|usbd_midi_if\\.c)$")
list(FILTER FW_SRC_FILES EXCLUDE REGEX ".*/Src/synth/tb303/(tools/.*|open303/(rosic_FourierTransformerRadix2\\.cpp|rosic_MipMappedWaveTable\\.cpp|rosic_Complex\\.cpp|fft4g\\.c))$")
list(FILTER FW_SRC_FILES EXCLUDE REGEX ".*/Src/synth/fmini/(engines|tools)/.*")

file(GLOB FW_HAL_FILES CONFIGURE_DEPENDS
    "${FW_DIR}/Drivers/STM32H7xx_HAL_Driver/Src/*.c"
)

add_executable(preenfm3_firmware
    ${FW_SRC_FILES}
    ${FW_HAL_FILES}
    "${FW_DIR}/Startup/startup_stm32h753vitx.s"
)

target_include_directories(preenfm3_firmware PRIVATE
    "${FW_DIR}/Inc"
    "${FW_DIR}/Src/usb"
    "${FW_DIR}/Src/filesystem"
    "${FW_DIR}/Src/hardware"
    "${FW_DIR}/Src/midi"
    "${FW_DIR}/Src/midipal"
    "${FW_DIR}/Src/MidiController"
    "${FW_DIR}/Src/SimpleEffect"
    "${FW_DIR}/Src/synth"
    "${FW_DIR}/Src/synth/drum909"
    "${FW_DIR}/Src/synth/drum909/9W9"
    "${DRUM909_GEN_DIR}"
    "${FW_DIR}/Src/synth/drum606"
    "${FW_DIR}/Src/synth/efm"
    "${FW_DIR}/Src/synth/org"
    "${FW_DIR}/Src/synth/tb303"
    "${FW_DIR}/Src/synth/tb303/open303"
    "${TB303_GEN_DIR}"
    "${FW_DIR}/Src/synth/fmini"
    "${FW_DIR}/Src/synth/fmini/engines"
    "${FMINI_GEN_DIR}"
    "${FW_DIR}/Src/utils"
    "${FW_DIR}/Drivers/STM32H7xx_HAL_Driver/Inc"
    "${FW_DIR}/Drivers/STM32H7xx_HAL_Driver/Inc/Legacy"
    "${FW_DIR}/Drivers/CMSIS/Include"
    "${FW_DIR}/Drivers/CMSIS/Device/ST/STM32H7xx/Include"
    "${FW_DIR}/Middlewares/Third_Party/FatFs/src"
)

target_compile_definitions(preenfm3_firmware PRIVATE
    USE_HAL_DRIVER
    LQFP144
    STM32H753xx
    TB303_STATIC_TABLES
)

target_compile_options(preenfm3_firmware PRIVATE
    -Ofast
    -g3
    -fdata-sections
    -ffunction-sections
    -fno-strict-aliasing
    -fno-tree-vectorize
)

target_link_libraries(preenfm3_firmware PRIVATE
    preenfm3lib
    tinyusb
    m
)
add_dependencies(preenfm3_firmware drum909_generated tb303_generated fmini_generated)

target_link_options(preenfm3_firmware PRIVATE
    -T${FW_DIR}/preenfm3_2MB.ld
    -Wl,--gc-sections
    -Wl,-Map=${CMAKE_BINARY_DIR}/preenfm3_firmware.map
    -Wl,--print-memory-usage
)

add_custom_command(TARGET preenfm3_firmware POST_BUILD
    COMMAND ${CMAKE_OBJCOPY} -R .ram_d2b -R .ram_d2c -R .ram_d2 -R .ram_d1 -R .ram_d3 -R .instruction_ram -O binary $<TARGET_FILE:preenfm3_firmware> "${CMAKE_BINARY_DIR}/preenfm3_firmware.bin"
    COMMAND ${CMAKE_SIZE} $<TARGET_FILE:preenfm3_firmware>
    COMMENT "Generating preenfm3_firmware.bin"
)
