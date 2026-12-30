/*
 * Sh101Params.h — Parameter layout for the SH-101 mono synthesizer engine.
 */
#ifndef SYNTH_SH101_SH101PARAMS_H_
#define SYNTH_SH101_SH101PARAMS_H_

#include <stdint.h>

enum Sh101ParamId {
    // Page 1: VCO
    SH101_P_SAW = 0,     // 0..127 Sawtooth level
    SH101_P_PULSE,       // 0..127 Pulse level
    SH101_P_PW,          // 0..127 Pulse width (5%..95%, 64 = 50%)
    SH101_P_SUB_LVL,     // 0..127 Sub-oscillator level
    SH101_P_SUB_MODE,    // 0: -1 Oct Sqr, 1: -2 Oct Sqr, 2: -2 Oct Narrow Pulse
    SH101_P_NOISE,       // 0..127 White noise level
    // Page 2: VCF
    SH101_P_CUTOFF,      // 0..127 IR3109 cutoff
    SH101_P_RESO,        // 0..127 Resonance (self-oscillation near top)
    SH101_P_ENV_MOD,     // 0..127 ADSR -> Cutoff
    SH101_P_LFO_MOD,     // 0..127 LFO -> Cutoff
    SH101_P_KEYTRACK,    // 0..127 Keyboard -> Cutoff (127 = 100%)
    SH101_P_DRIVE,       // 0..127 Output saturation drive
    // Page 3: ENV
    SH101_P_ATTACK,      // 0..127 (min ~0.3 ms analog click)
    SH101_P_DECAY,       // 0..127
    SH101_P_SUSTAIN,     // 0..127
    SH101_P_RELEASE,     // 0..127
    SH101_P_VCA_MODE,    // 0: Env, 1: Gate
    SH101_P_VEL_ACCENT,  // 0..127 Velocity Accent (boosts VCA + Cutoff/Env)
    // Page 4: MOD
    SH101_P_LFO_RATE,    // 0..127 (0.15 Hz .. 25 Hz)
    SH101_P_LFO_WAVE,    // 0: Tri, 1: Sqr, 2: S&H, 3: Noise
    SH101_P_LFO_PITCH,   // 0..127 LFO -> Pitch
    SH101_P_LFO_PWM,     // 0..127 LFO -> PWM
    SH101_P_GLIDE,       // 0..127 Legato Slide / Portamento
    SH101_P_VOLUME,      // 0..127 Master output volume
    SH101_P_ENV_PWM,     // 0..127 ADSR -> PWM
    SH101_P_FLT_SLEW,    // 0..127 VCF rising slew / squelch (0.3 .. 4.0 ms)
    SH101_P_OVERSAMPLE,  // 0: Auto (2x Mono / 1x Poly), 1: 1x, 2: 2x
    SH101_P_COUNT
};

struct Sh101Params {
    uint8_t val[SH101_P_COUNT];
};

#endif /* SYNTH_SH101_SH101PARAMS_H_ */
