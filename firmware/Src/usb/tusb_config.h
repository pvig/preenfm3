#ifndef TUSB_CONFIG_H
#define TUSB_CONFIG_H

#ifdef __cplusplus
extern "C" {
#endif

#define CFG_TUSB_MCU           OPT_MCU_STM32H7
#define CFG_TUSB_OS            OPT_OS_NONE
#define CFG_TUSB_RHPORT0_MODE  OPT_MODE_DEVICE
#define CFG_TUD_MAX_SPEED      OPT_MODE_FULL_SPEED
#define CFG_TUD_ENABLED        1
#define CFG_TUD_ENDPOINT0_SIZE 64

/* Never halt the Cortex-M7 with BKPT #0 when an ST-Link debugger is attached. */
static inline void pfm3TusbNoopBkpt(void) {}
#define CFG_TUSB_DEBUG_BREAKPOINT pfm3TusbNoopBkpt

#ifndef CFG_TUSB_MEM_SECTION
#define CFG_TUSB_MEM_SECTION __attribute__((section(".ram_d3")))
#endif
#ifndef CFG_TUSB_MEM_ALIGN
#define CFG_TUSB_MEM_ALIGN __attribute__((aligned(4)))
#endif

/* MIDI.
   The RX FIFO holds whole USB-MIDI packets until the main loop drains it, and
   a patch dump is one burst: a JP-8000/JP-8080 program is 250-259 bytes, a DX7
   voice dump 163. At 64 bytes the FIFO overflows mid-message and the SysEx is
   lost, which is why engine SysEx import never worked. 512 covers a 288-byte
   message with room for a second one behind it. */
#define CFG_TUD_MIDI            1
#define CFG_TUD_MIDI_RX_BUFSIZE 512
#define CFG_TUD_MIDI_TX_BUFSIZE 128

/* CDC-ACM console (all USB Audio modes).
   32-byte bulk endpoints keep the DFIFO budget within 320 words in 2/6 mode.
   The TX/RX sizes below are the software FIFOs (tu_fifo, in DTCMRAM), not the
   DWC2 hardware DFIFO: they do not touch the 320-word budget. RX must be large
   enough to feed a whole SD sector per main-loop pass, otherwise `push` is
   capped at RX_BUFSIZE bytes per pass. */
#define CFG_TUD_CDC            1
#define CFG_TUD_CDC_TX_BUFSIZE 1024
#define CFG_TUD_CDC_RX_BUFSIZE 1024
#define CFG_TUD_CDC_TX_EPSIZE  32
#define CFG_TUD_CDC_RX_EPSIZE  32
#define CFG_TUD_CDC_NOTIFY     0
/* Keep the CDC FIFO storage out of DTCMRAM (placed in .ram_d2b which has >7 KB free). */
#define CFG_TUD_CDC_FF_BUF_SECTION __attribute__((section(".ram_d2b")))

/* UAC2: mode 1 = one duplex 2ch 24-bit function; mode 2 = one duplex function
   with 6ch 16-bit capture + 2ch 16-bit playback. The descriptors carry the
   real format/sizes; these are the maximum buffers. */
#define CFG_TUD_AUDIO                              1
#define CFG_TUD_AUDIO_ENABLE_EP_IN                 1
#define CFG_TUD_AUDIO_ENABLE_EP_OUT                1
#define CFG_TUD_AUDIO_ENABLE_FEEDBACK_EP           0
#define CFG_TUD_AUDIO_FUNC_1_SAMPLE_RATE           48000
#define CFG_TUD_AUDIO_FUNC_1_N_BYTES_PER_SAMPLE_TX 3
#define CFG_TUD_AUDIO_FUNC_1_N_CHANNELS_TX         6
#define CFG_TUD_AUDIO_FUNC_1_N_BYTES_PER_SAMPLE_RX 3
#define CFG_TUD_AUDIO_FUNC_1_N_CHANNELS_RX         2
#define CFG_TUD_AUDIO_EP_SZ_IN                     588 /* up to 6 ch * 2 B * 49 frames */
#define CFG_TUD_AUDIO_EP_SZ_OUT                    296
#define CFG_TUD_AUDIO_FUNC_1_EP_IN_SZ_MAX          588
#define CFG_TUD_AUDIO_FUNC_1_EP_IN_SW_BUF_SZ       1764
#define CFG_TUD_AUDIO_FUNC_1_EP_OUT_SZ_MAX         296
#define CFG_TUD_AUDIO_FUNC_1_EP_OUT_SW_BUF_SZ      1184

#define CFG_TUD_MSC    0
#define CFG_TUD_HID    0
#define CFG_TUD_VENDOR 0

#ifdef __cplusplus
}
#endif

#endif /* TUSB_CONFIG_H */