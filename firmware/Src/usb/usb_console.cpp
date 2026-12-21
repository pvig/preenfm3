/*
 * Compact USB CDC-ACM Console for preenfm3-Evo
 *
 * Compatible with preenfm3-2.00 bootloader v1.10 handoff:
 *   help / version / status / ls [path] / rm <path> / mkdir <path>
 *   push <path> <bytes> / pull <path>
 *   firmware flash (or update) / dfu / reboot
 *
 * All buffers live in .ram_d2b so DTCMRAM usage is strictly 0 bytes.
 */
#include "usb_console.h"

#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "FirmwareUpdate.h"
#include "fatfs.h"
#include "stm32h7xx_hal.h"
#include "tusb.h"
#include "usb_audio.h"
#include "usb_audio_tx.h"
#include "version.h"

#define CON_RAM_SECTION __attribute__((section(".ram_d2b"), aligned(4)))

namespace {

constexpr uint16_t kLineMax = 160;
constexpr uint16_t kPathMax = 96;
constexpr uint16_t kXferBufSize = 512;
constexpr uint32_t kPushTimeoutMs = 5000u;

struct ConsoleState {
    char line[kLineMax];
    char path[kPathMax];
    uint8_t xferBuf[kXferBufSize];
    FIL file;
    uint16_t lineLen;
    uint16_t pushFill;
    uint32_t pushRemaining;
    uint32_t pushLastMs;
    uint32_t pullRemaining;
    uint32_t rebootAtMs;
    bool pushActive;
    bool pullActive;
    bool rebootPending;
};

CON_RAM_SECTION ConsoleState con;

void cdcWrite(const char *s, uint32_t len) {
    uint32_t off = 0;
    uint32_t startMs = HAL_GetTick();
    while (off < len && tud_cdc_connected()) {
        uint32_t avail = tud_cdc_write_available();
        if (avail > 0) {
            uint32_t chunk = (len - off < avail) ? (len - off) : avail;
            uint32_t w = tud_cdc_write(s + off, chunk);
            off += w;
            tud_cdc_write_flush();
        } else {
            tud_task();
            if ((HAL_GetTick() - startMs) > 500u) {
                break;
            }
        }
    }
}

void sendStr(const char *s) {
    cdcWrite(s, (uint32_t)strlen(s));
}

void sendLine(const char *s) {
    sendStr(s);
    sendStr("\n");
}

const char *skipSpaces(const char *p) {
    while (*p == ' ' || *p == '\t') {
        ++p;
    }
    return p;
}

bool parseUint(const char *&p, uint32_t *out) {
    p = skipSpaces(p);
    if (*p < '0' || *p > '9') {
        return false;
    }
    uint32_t v = 0;
    while (*p >= '0' && *p <= '9') {
        v = v * 10u + (uint32_t)(*p - '0');
        ++p;
    }
    *out = v;
    return true;
}

bool buildSdPath(const char *in, char *out, uint16_t outCap) {
    in = skipSpaces(in);
    if (in[0] == 0) {
        if (outCap < 4) return false;
        strcpy(out, "0:/");
        return true;
    }
    if (in[0] == '0' && in[1] == ':') {
        if (strlen(in) >= outCap) return false;
        strcpy(out, in);
        return true;
    }
    const char *prefix = (in[0] == '/') ? "0:" : "0:/";
    size_t pLen = strlen(prefix);
    size_t iLen = strlen(in);
    if (pLen + iLen >= outCap) return false;
    memcpy(out, prefix, pLen);
    memcpy(out + pLen, in, iLen + 1);
    return true;
}

void cmdLs(const char *arg) {
    if (!buildSdPath(arg, con.path, sizeof(con.path))) {
        sendLine("ERR path too long");
        return;
    }
    DIR dir;
    FILINFO fno;
    FRESULT fr = f_opendir(&dir, con.path);
    if (fr != FR_OK) {
        sendLine("ERR opendir");
        return;
    }
    char row[96];
    for (;;) {
        fr = f_readdir(&dir, &fno);
        if (fr != FR_OK || fno.fname[0] == 0) {
            break;
        }
        if ((fno.fattrib & AM_DIR) != 0) {
            snprintf(row, sizeof(row), "d %s\n", fno.fname);
        } else {
            snprintf(row, sizeof(row), "f %lu %s\n", (unsigned long)fno.fsize, fno.fname);
        }
        sendStr(row);
    }
    f_closedir(&dir);
    sendLine("OK");
}

void cmdPush(const char *arg) {
    const char *p = skipSpaces(arg);
    char name[kPathMax];
    uint16_t n = 0;
    while (*p != 0 && *p != ' ' && *p != '\t' && n < (uint16_t)(sizeof(name) - 1)) {
        name[n++] = *p++;
    }
    name[n] = 0;
    uint32_t bytes = 0;
    if (n == 0 || !parseUint(p, &bytes)) {
        sendLine("ERR usage: push <path> <bytes>");
        return;
    }
    if (!buildSdPath(name, con.path, sizeof(con.path))) {
        sendLine("ERR path too long");
        return;
    }
    if (f_open(&con.file, con.path, FA_CREATE_ALWAYS | FA_WRITE) != FR_OK) {
        sendLine("ERR open");
        return;
    }
    char hdr[32];
    snprintf(hdr, sizeof(hdr), "PUSH %lu\n", (unsigned long)bytes);
    sendStr(hdr);
    if (bytes == 0) {
        f_close(&con.file);
        sendLine("OK");
        return;
    }
    con.pushRemaining = bytes;
    con.pushFill = 0;
    con.pushLastMs = HAL_GetTick();
    con.pushActive = true;
}

void cmdPull(const char *arg) {
    if (!buildSdPath(arg, con.path, sizeof(con.path))) {
        sendLine("ERR path too long");
        return;
    }
    FILINFO fno;
    if (f_stat(con.path, &fno) != FR_OK || (fno.fattrib & AM_DIR) != 0) {
        sendLine("ERR not found");
        return;
    }
    if (f_open(&con.file, con.path, FA_READ) != FR_OK) {
        sendLine("ERR open");
        return;
    }
    char hdr[32];
    snprintf(hdr, sizeof(hdr), "PULL %lu\n", (unsigned long)fno.fsize);
    sendStr(hdr);
    if (fno.fsize == 0) {
        f_close(&con.file);
        return;
    }
    con.pullRemaining = (uint32_t)fno.fsize;
    con.pullActive = true;
}

void handleCommand(char *line) {
    const char *p = skipSpaces(line);
    if (*p == 0) {
        return;
    }
    char cmd[24];
    uint16_t n = 0;
    while (*p != 0 && *p != ' ' && *p != '\t' && n < (uint16_t)(sizeof(cmd) - 1)) {
        cmd[n++] = *p++;
    }
    cmd[n] = 0;
    const char *arg = skipSpaces(p);

    if (strcmp(cmd, "help") == 0) {
        sendLine("preenfm3-Evo CDC: version, status, ls [p], rm <p>, mkdir <p>, push <p> <n>, pull <p>, firmware flash, dfu, reboot");
    } else if (strcmp(cmd, "version") == 0) {
        sendStr("preenfm3-Evo ");
        sendLine(PFM3_FIRMWARE_VERSION);
    } else if (strcmp(cmd, "status") == 0) {
        char buf[96];
        snprintf(buf, sizeof(buf), "usb_audio=%d pb_pkt=%lu pb_drop=%lu pb_und=%lu fifo_full=%lu\n",
                 usbAudioGetMode(),
                 (unsigned long)usbAudioPlaybackOutPackets(),
                 (unsigned long)usbAudioPlaybackDropped(),
                 (unsigned long)usbAudioPlaybackUnderruns(),
                 (unsigned long)usbAudioPlaybackFifoFull());
        sendStr(buf);
    } else if (strcmp(cmd, "ls") == 0) {
        cmdLs(arg);
    } else if (strcmp(cmd, "rm") == 0) {
        if (!buildSdPath(arg, con.path, sizeof(con.path)) || f_unlink(con.path) != FR_OK) {
            sendLine("ERR rm");
        } else {
            sendLine("OK");
        }
    } else if (strcmp(cmd, "mkdir") == 0) {
        if (!buildSdPath(arg, con.path, sizeof(con.path)) || f_mkdir(con.path) != FR_OK) {
            sendLine("ERR mkdir");
        } else {
            sendLine("OK");
        }
    } else if (strcmp(cmd, "push") == 0) {
        cmdPush(arg);
    } else if (strcmp(cmd, "pull") == 0) {
        cmdPull(arg);
    } else if ((strcmp(cmd, "firmware") == 0 && strcmp(arg, "flash") == 0) || strcmp(cmd, "update") == 0) {
        pfm3RequestFirmwareUpdate();
        sendLine("OK flashing");
        con.rebootPending = true;
        con.rebootAtMs = HAL_GetTick() + 150u;
    } else if (strcmp(cmd, "dfu") == 0) {
        pfm3RequestDfu();
        sendLine("OK dfu");
        con.rebootPending = true;
        con.rebootAtMs = HAL_GetTick() + 150u;
    } else if (strcmp(cmd, "reboot") == 0) {
        sendLine("OK reboot");
        con.rebootPending = true;
        con.rebootAtMs = HAL_GetTick() + 150u;
    } else {
        sendLine("ERR unknown cmd (try help)");
    }
}

void pumpPush() {
    uint32_t avail = tud_cdc_available();
    if (avail > 0) {
        con.pushLastMs = HAL_GetTick();
        uint32_t space = (uint32_t)(kXferBufSize - con.pushFill);
        uint32_t want = (con.pushRemaining < space) ? con.pushRemaining : space;
        if (avail < want) want = avail;
        uint32_t got = tud_cdc_read(con.xferBuf + con.pushFill, want);
        con.pushFill = (uint16_t)(con.pushFill + got);
        con.pushRemaining -= got;

        if (con.pushFill == kXferBufSize || con.pushRemaining == 0) {
            UINT bw = 0;
            FRESULT fr = f_write(&con.file, con.xferBuf, con.pushFill, &bw);
            con.pushFill = 0;
            if (fr != FR_OK || bw == 0) {
                f_close(&con.file);
                con.pushActive = false;
                sendLine("ERR write");
                return;
            }
            if (con.pushRemaining == 0) {
                FRESULT cfr = f_close(&con.file);
                con.pushActive = false;
                sendLine((cfr == FR_OK) ? "OK" : "ERR close");
            }
        }
    } else if ((HAL_GetTick() - con.pushLastMs) > kPushTimeoutMs) {
        f_close(&con.file);
        con.pushActive = false;
        sendLine("ERR timeout");
    }
}

void pumpPull() {
    uint32_t avail = tud_cdc_write_available();
    if (avail == 0) {
        return;
    }
    uint32_t want = (con.pullRemaining < kXferBufSize) ? con.pullRemaining : kXferBufSize;
    if (avail < want) want = avail;
    UINT br = 0;
    FRESULT fr = f_read(&con.file, con.xferBuf, want, &br);
    if (fr != FR_OK || br == 0) {
        f_close(&con.file);
        con.pullActive = false;
        return;
    }
    tud_cdc_write(con.xferBuf, br);
    tud_cdc_write_flush();
    con.pullRemaining -= br;
    if (con.pullRemaining == 0) {
        f_close(&con.file);
        con.pullActive = false;
    }
}

} // namespace

extern "C" {

void usbConsoleInit(void) {
    memset(&con, 0, sizeof(con));
}

int usbConsoleHoldScreen(void) {
    return 0;
}

void usbConsoleTask(void) {
    if (con.rebootPending) {
        tud_cdc_write_flush();
        if ((int32_t)(HAL_GetTick() - con.rebootAtMs) >= 0) {
            NVIC_SystemReset();
        }
        return;
    }

    if (!tud_cdc_connected()) {
        if (con.pushActive) {
            f_close(&con.file);
            con.pushActive = false;
        }
        if (con.pullActive) {
            f_close(&con.file);
            con.pullActive = false;
        }
        con.lineLen = 0;
        return;
    }

    if (con.pushActive) {
        pumpPush();
        return;
    }
    if (con.pullActive) {
        pumpPull();
        return;
    }

    while (tud_cdc_available() > 0) {
        char ch = 0;
        if (tud_cdc_read(&ch, 1) != 1) {
            break;
        }
        if (ch == '\r') {
            continue;
        }
        if (ch == '\n') {
            con.line[con.lineLen] = 0;
            con.lineLen = 0;
            handleCommand(con.line);
            if (con.pushActive || con.pullActive || con.rebootPending) {
                break;
            }
        } else if (con.lineLen < (uint16_t)(kLineMax - 1)) {
            con.line[con.lineLen++] = ch;
        }
    }
}

} // extern "C"
