/*
 * Tb303Timbre.cpp — Lightweight Open303 (TB-303) monophonic acid synthesizer.
 *
 * Pruned pure-float port preserving Robin Schmidt's original Open303 calibrations:
 *   - Sample rate: kSynthSr = 23958.0f (kHalfBlock = 16 -> 2x linear upsample to 48 kHz)
 *   - Oscillator: PolyBLEP Saw + Stinchcombe asymmetric saturating Square w/ AC HPF (no wavetables)
 *   - Filter: TeeBeeFilter TB_303 Diode Ladder + 150 Hz feedback HPF (cutoff clamped < 9500 Hz)
 *   - Envelopes: mainEnv (pure exp decay), rc1/rc2 leaky integrators, ampEnv (3 ms atk / 1..50 ms rel),
 *                200 Hz LP ampDeClicker, pitchSlewLimiter (60 ms default slide)
 *   - Input/Output conditioning: HPF1 (44.486 Hz), HPF2 (24.167 Hz), AP (14.008 Hz), Notch (7.5164 Hz)
 *   - Accent (vel >= 100): accentDecay = 200 ms, accentAmpRelease = 50 ms, capacitor boost
 *   - Slide (legato noteOn while previous note held): pitch slew without retriggering envelopes
 *   - Acid Drive (replaces dm-Rat): 1-pole HPF ~160 Hz -> DC-offset asymmetric softClip -> DC block
 *                                   -> 1-pole Tone LPF (4.5..6.5 kHz) -> auto gain compensation
 *
 * Zero dynamic allocation, zero double, zero wavetables, zero DTCMRAM (all state in .ram_d2b_cached).
 */
#include "Tb303Timbre.h"

#include <math.h>
#include <string.h>
#include "Common.h"

static constexpr int   kMaxTb303Slots  = 4;
static constexpr int   kMaxHeldNotes   = 12;
static constexpr float kSynthSr        = (float) PREENFM_FREQUENCY; // ~47916 Hz native
static constexpr float kInvSynthSr     = 1.0f / kSynthSr;
static constexpr float kTwoPi          = 6.283185307f;
static constexpr float kPi             = 3.141592654f;
static constexpr float kOneOverSqrt2   = 0.707106781f;
static constexpr float kMaxCutoffHz    = 16000.0f; // Safely below Nyquist (~23958 Hz)

// Stock TB-303 fixed constants (Open303 without Devilfish)
static constexpr float kNormalAmpDecayMs    = 1230.0f;
static constexpr float kAccentDecayMs       = 200.0f;
static constexpr float kNormalAmpReleaseMs  = 1.0f;
static constexpr float kAccentAmpReleaseMs  = 50.0f;
static constexpr float kFeedbackHpfHz       = 150.0f;
static constexpr float kDecayMinMs          = 200.0f;
static constexpr float kDecayMaxMs          = 2000.0f;
static constexpr float kNomCutoffMinHz      = 140.0f;
static constexpr float kNomCutoffMaxHz      = 2394.4119868f;

// =============================================================================
// Fast math helpers (zero double, zero libm tanh/exp in sample loop)
// =============================================================================
static inline float clampf(float x, float lo, float hi) {
    return (x < lo) ? lo : ((x > hi) ? hi : x);
}

static inline float softClip(float x) {
    if (x > 3.0f) return 1.0f;
    if (x < -3.0f) return -1.0f;
    float x2 = x * x;
    return x * (27.0f + x2) / (27.0f + 9.0f * x2);
}

static inline float fastExp2(float p) {
    // Valid accurate approximation for p in [-16 .. +16]
    if (p < -16.0f) p = -16.0f;
    if (p > 16.0f)  p = 16.0f;
    union { float f; uint32_t i; } u;
    float clipp = (p < -126.0f) ? -126.0f : p;
    int w = (int) clipp;
    float z = clipp - (float) w;
    if (z < 0.0f) { z += 1.0f; w -= 1; }
    // 2^z cubic minimax on [0,1]
    float frac = 1.0f + z * (0.693147f + z * (0.240226f + z * 0.066627f));
    u.i = (uint32_t) ((w + 127) << 23);
    return u.f * frac;
}

static inline float fastExp(float x) {
    return fastExp2(x * 1.44269504f);
}

static inline float polyBlep(float t, float dt) {
    if (t < dt) {
        t /= dt;
        return t + t - t * t - 1.0f;
    } else if (t > 1.0f - dt) {
        t = (t - 1.0f) / dt;
        return t * t + t + t + 1.0f;
    }
    return 0.0f;
}

static inline float linToExp(float in, float inMin, float inMax, float outMin, float outMax) {
    float n = (in - inMin) / (inMax - inMin);
    return outMin * fastExp2(n * log2f(outMax / outMin));
}

static inline float dbToAmp(float dB) {
    return fastExp2(dB * (1.0f / 6.0205999f));
}

// =============================================================================
// Pruned Open303 float building blocks
// =============================================================================
struct TbOnePole {
    float b0, b1, a1;
    float x1, y1;

    void reset() { x1 = 0.0f; y1 = 0.0f; }

    void setHighpass(float fc, float sr) {
        float x = expf(-kTwoPi * clampf(fc, 1.0f, sr * 0.42f) / sr);
        b0 =  0.5f * (1.0f + x);
        b1 = -0.5f * (1.0f + x);
        a1 = x;
    }

    void setAllpass(float fc, float sr) {
        float t = tanf(kPi * clampf(fc, 1.0f, sr * 0.42f) / sr);
        float x = (t - 1.0f) / (t + 1.0f);
        b0 = x;
        b1 = 1.0f;
        a1 = -x;
    }

    inline float step(float in) {
        float y = b0 * in + b1 * x1 + a1 * y1;
        x1 = in;
        y1 = y;
        return y;
    }
};

struct TbBiquad {
    float b0, b1, b2, a1, a2;
    float x1, x2, y1, y2;

    void reset() { x1 = x2 = y1 = y2 = 0.0f; }

    void setLowpass12(float freq, float q, float sr) {
        float w = kTwoPi * clampf(freq, 1.0f, sr * 0.42f) / sr;
        float s = sinf(w);
        float c = cosf(w);
        float alpha = s / (2.0f * q);
        float scale = 1.0f / (1.0f + alpha);
        a1 = 2.0f * c * scale;
        a2 = (alpha - 1.0f) * scale;
        b1 = (1.0f - c) * scale;
        b0 = 0.5f * b1;
        b2 = b0;
    }

    void setNotch(float freq, float bwOct, float sr) {
        float w = kTwoPi * clampf(freq, 1.0f, sr * 0.42f) / sr;
        float s = sinf(w);
        float c = cosf(w);
        float alpha = s * sinhf(0.5f * 0.69314718f * bwOct * w / (s > 1e-6f ? s : 1e-6f));
        float scale = 1.0f / (1.0f + alpha);
        a1 = 2.0f * c * scale;
        a2 = (alpha - 1.0f) * scale;
        b0 = scale;
        b1 = -2.0f * c * scale;
        b2 = scale;
    }

    inline float step(float in) {
        float y = b0 * in + b1 * x1 + b2 * x2 + a1 * y1 + a2 * y2;
        x2 = x1; x1 = in;
        y2 = y1; y1 = y;
        return y;
    }
};

struct TbLeakyIntegrator {
    float coeff;
    float y1;
    float tauMs;

    void reset() { y1 = 0.0f; }
    void setState(float v) { y1 = v; }

    void setTimeConstant(float newTauMs, float sr) {
        tauMs = newTauMs;
        if (newTauMs <= 0.0f) {
            coeff = 0.0f;
        } else {
            coeff = expf(-1.0f / (0.001f * newTauMs * sr));
        }
    }

    inline float step(float in) {
        y1 = in + coeff * (y1 - in);
        return y1;
    }
};

struct TbDecayEnv {
    float c;
    float y;
    float tauMs;

    void reset() { y = 0.0f; }

    void setDecayMs(float newTauMs, float sr) {
        tauMs = (newTauMs < 0.5f) ? 0.5f : newTauMs;
        c = expf(-1.0f / (0.001f * tauMs * sr));
    }

    void trigger() {
        y = 1.0f / c;
    }

    inline float step() {
        y *= c;
        return y;
    }
};

// Simple RC-style AR/Decay Amp envelope preserving Open303's 3 ms atk / 1230 ms dec / 1..50 ms rel
struct TbAmpEnv {
    uint8_t noteIsOn;
    float   env;
    float   atkCoeff;
    float   decCoeff;
    float   relCoeff;
    float   curCoeff;

    void reset() { noteIsOn = 0u; env = 0.0f; curCoeff = relCoeff; }

    void init(float sr) {
        atkCoeff = expf(-1.0f / (0.001f * 3.0f * sr)); // Stock 3 ms soft attack
        decCoeff = expf(-1.0f / (0.001f * kNormalAmpDecayMs * sr));
        relCoeff = expf(-1.0f / (0.001f * kNormalAmpReleaseMs * sr));
        curCoeff = relCoeff;
    }

    void setReleaseMs(float ms, float sr) {
        relCoeff = expf(-1.0f / (0.001f * (ms < 0.5f ? 0.5f : ms) * sr));
        if (!noteIsOn) curCoeff = relCoeff;
    }

    void noteOn() {
        noteIsOn = 1u;
        env = 1.0f; // Instant capacitor charge shaped by 200 Hz LP ampDeClicker (stock Open303 feel)
        curCoeff = decCoeff;
    }

    void noteOff() {
        noteIsOn = 0u;
        curCoeff = relCoeff;
    }

    inline float step() {
        env *= curCoeff;
        return env;
    }
};

// Exact Zero-Delay-Feedback (ZDF) 4-pole TB-303 Diode Ladder filter (pure float @ 23958 Hz).
// Preserves Open303's exact resonance skew curve and 150 Hz feedback HPF while eliminating the
// 1-sample Euler phase lag so resonance stays liquid, tuned, and singing from 200 Hz to 9.5 kHz.
struct TbTeeBeeFilter {
    float cutoff;
    float resonanceRaw;
    float resonanceSkewed;
    float g, k, g1c, g2c, g3c;
    float invD1, invD2, invD3, invD4;
    float gLadder;
    float s1, s2, s3, s4;
    float fbLp;       // 1-pole state for feedback HPF
    float fbHpfAlpha; // configurable 40..400 Hz (stock 150 Hz)
    float diodeScale; // configurable internal ZDF softClip drive (stock 0.85)
    float invDiodeScale;

    void init(float sr) {
        (void) sr;
        cutoff = 1000.0f;
        resonanceRaw = 0.5f;
        resonanceSkewed = 0.0f;
        fbHpfAlpha = 0.0193f;
        diodeScale = 0.42f;
        invDiodeScale = 1.0f / 0.42f;
        setResonance(50.0f);
        updateCutoff(1000.0f);
        reset();
    }

    void setFeedbackHpfHz(float hz) {
        float w = kTwoPi * clampf(hz, 40.0f, 400.0f) * kInvSynthSr;
        fbHpfAlpha = w / (1.0f + w);
    }

    void setDiodeDrive(float norm01) {
        diodeScale = 0.18f + clampf(norm01, 0.0f, 1.0f) * 0.77f; // 0.18 (clean) .. 0.95 (warm acid)
        invDiodeScale = 1.0f / diodeScale;
    }

    void reset() {
        s1 = s2 = s3 = s4 = 0.0f;
        fbLp = 0.0f;
    }

    void setResonance(float resPct) {
        resonanceRaw = clampf(0.01f * resPct, 0.0f, 1.0f);
        // Gentle concave curve (exp -0.6): clean singing Q at res 30..60 without early crunch,
        // while still reaching full liquid squelch at high resonance.
        const float denom = 1.0f - 0.54881164f; // 1 - exp(-0.6)
        resonanceSkewed = (1.0f - fastExp(-0.6f * resonanceRaw)) / denom;
        k = 14.5f * resonanceSkewed;
    }

    inline void solve4(float y0, float st1, float st2, float st3, float st4,
                       float &y1, float &y2, float &y3, float &y4) const {
        float r1 = 2.0f * g * y0 + st1;
        float r2 = st2 + g1c * r1;
        float r3 = st3 + g2c * r2;
        float r4 = st4 + g3c * r3;
        y4 = r4 * invD4;
        y3 = (r3 + g * y4) * invD3;
        y2 = (r2 + g * y3) * invD2;
        y1 = (r1 + 2.0f * g * y2) * invD1;
    }

    inline void updateCutoff(float newCutoffHz) {
        cutoff = clampf(newCutoffHz, 20.0f, kMaxCutoffHz);
        // Fast 5th-order tan(pi * fc / sr) approximation (no libm tanf in sample loop)
        float x  = kPi * cutoff * kInvSynthSr;
        float x2 = x * x;
        g = x * (1.0f + x2 * (0.3333333f + x2 * (0.1333333f + x2 * 0.0539683f)));

        float d1 = 1.0f + 2.0f * g;
        invD1 = 1.0f / d1;
        g1c = g * invD1;
        float d2 = d1 - 2.0f * g * g1c;
        invD2 = 1.0f / d2;
        g2c = g * invD2;
        float d3 = d1 - g * g2c;
        invD3 = 1.0f / d3;
        g3c = g * invD3;
        float d4 = (1.0f + g) - g * g3c;
        invD4 = 1.0f / d4;

        // Zero-input response to y0 = 1 (exact ladder feedback gain)
        float t1, t2, t3;
        solve4(1.0f, 0.0f, 0.0f, 0.0f, 0.0f, t1, t2, t3, gLadder);
    }

    inline float step(float in) {
        float t1, t2, t3, y4_s;
        solve4(0.0f, s1, s2, s3, s4, t1, t2, t3, y4_s);

        // Configurable 40..400 Hz 1-pole HPF in feedback loop (preserves fat sub bass at high resonance!)
        fbLp += fbHpfAlpha * (y4_s - fbLp);
        float fbHp = y4_s - fbLp;

        // Closed-form ZDF solve + subtle asymmetric diode-ladder soft saturation (even+odd warmth)
        float y0_lin = (in - k * fbHp) / (1.0f + k * gLadder);
        float y0_d = y0_lin * diodeScale;
        float y0 = softClip(y0_d + 0.03f * y0_d * y0_d) * invDiodeScale;

        float y1, y2, y3, y4;
        solve4(y0, s1, s2, s3, s4, y1, y2, y3, y4);
        s1 = 2.0f * y1 - s1;
        s2 = 2.0f * y2 - s2;
        s3 = 2.0f * y3 - s3;
        s4 = 2.0f * y4 - s4;

        // Gentle level compensation as resonance climbs
        return y4 * (1.0f + 0.65f * resonanceSkewed);
    }
};

struct TbNoteEntry {
    uint8_t note;
    uint8_t velocity;
    float   freqHz;
};

struct Tb303Slot {
    int8_t  ownerTimbre;
    uint8_t idle;
    uint8_t noteCount;
    TbNoteEntry notes[kMaxHeldNotes];

    // Oscillator state (PolyBLEP Saw + Stinchcombe Square AC HPF + PolyBLEP -1 oct Sub)
    float oscPhase;
    float subPhase;
    float sqAcLp;
    float oscFreq;
    float tuning;
    float pitchWheelFactor;

    // Envelopes & modifiers
    float cutoff;
    float envMod;
    float envScaler;
    float envOffset;
    float normalDecay;
    float accentDecayMs;
    float softAtkAlpha;
    float softAtkState;
    float accent;
    float accentGain;
    float slideAccentEnv;
    float ampScaler;

    TbDecayEnv        mainEnv;
    TbAmpEnv          ampEnv;
    TbLeakyIntegrator pitchSlew;
    TbLeakyIntegrator rc1; // ~2.2 ms TB-303 CV rise slew -> liquid squelch attack!
    TbLeakyIntegrator rc2;
    TbBiquad          ampDeClicker;

    // Smoothed live CV parameters (zipper-free liquid sweeps)
    float smCutoff;
    float smEnvMod;
    float smEnvScaler;
    float smEnvOffset;
    float smReso;
    float smSubAmt;
    float smFmAmt;
    float smDrvAmt;
    float smDrvMix;

    // Subtle analog thermal drift & per-note capacitor variance (VCO & VCF life)
    float    driftPhase;
    uint32_t rngState;
    float    noteCutJitter;
    float    notePitchJitter;

    // Open303 filter & conditioning chain
    TbTeeBeeFilter filter;
    TbOnePole      highpass1; // 44.486 Hz pre-filter
    TbOnePole      highpass2; // 24.167 Hz post-filter
    TbOnePole      allpass;   // 14.008 Hz post-filter
    TbBiquad       notch;     // 7.5164 Hz post-filter

    // Ultra-light Acid Drive states (no oversampling)
    float drvHpLp;
    float drvDcLp;
    float drvToneLp;

    // Live MIDI CC modulations
    float modWheel;
};

static Tb303Slot   tb303Slots[kMaxTb303Slots]       __attribute__((section(".ram_d2b_cached")));
static Tb303Params tb303Params[NUMBER_OF_TIMBRES]     __attribute__((section(".ram_d2b_cached")));
static int8_t      tb303TimbreSlot[NUMBER_OF_TIMBRES] __attribute__((section(".ram_d2b_cached")));
static uint8_t     tb303Initialized = 0u;

static void updateEnvModMapping(Tb303Slot &s) {
    // Exact Open303 measured mapping constants (Robin Schmidt)
    const float oF   = 0.048292930943553f;
    const float oC   = 0.294391201442418f;
    const float sLoF = 3.773996325111173f;
    const float sLoC = 0.736965594166206f;
    const float sHiF = 4.194548788411135f;
    const float sHiC = 0.864344900642434f;

    float e = clampf(s.envMod, 0.0f, 1.0f);
    float c = clampf(log2f(s.cutoff / kNomCutoffMinHz) / log2f(kNomCutoffMaxHz / kNomCutoffMinHz), 0.0f, 1.0f);
    // Intermediate taper: keeps a subtle 18% residual 303 pluck at EnvMod=0
    // (stock Open303 = 100% floor, Devilfish = 0%), matching full Open303 curve above 20%
    float envGate = (e < 0.20f) ? (0.18f + 0.82f * (e * 5.0f)) : 1.0f;
    float sLo = (sLoF * e + sLoC) * envGate;
    float sHi = (sHiF * e + sHiC) * envGate;
    s.envScaler = (1.0f - c) * sLo + c * sHi;
    s.envOffset = oF * c + oC;
}

static void initDefaultParams(Tb303Params &p) {
    p.cutoff    = 0.42f;
    p.resonance = 0.68f;
    p.envMod    = 0.65f;
    p.decay     = 0.45f;
    p.accent    = 0.60f;
    p.volume    = 0.82f;

    p.waveform  = 0.0f;  // Saw
    p.tuning    = 0.50f; // 440 Hz
    p.slideTime = 0.26f; // ~60 ms stock TB-303
    p.drive     = 0.20f;
    p.driveTone = 0.60f;
    p.driveMix  = 0.55f;

    // Devilfish-inspired defaults match exact stock TB-303
    p.accentDecay = 0.45f; // ~200 ms
    p.feedbackHpf = 0.57f; // ~150 Hz
    p.diodeDrive  = 0.43f; // 0.85x internal clip
    p.softAttack  = 0.37f; // ~3.0 ms
    p.filterFm    = 0.00f;
    p.subOsc      = 0.00f;
}

static void applyAllParamsToSlot(Tb303Slot &s, const Tb303Params &p) {
    s.cutoff        = linToExp(clampf(p.cutoff, 0.0f, 1.0f), 0.0f, 1.0f, kNomCutoffMinHz, kNomCutoffMaxHz);
    s.envMod        = clampf(p.envMod, 0.0f, 1.0f);
    s.normalDecay   = linToExp(clampf(p.decay, 0.0f, 1.0f), 0.0f, 1.0f, kDecayMinMs, kDecayMaxMs);
    s.accentDecayMs = linToExp(clampf(p.accentDecay, 0.0f, 1.0f), 0.0f, 1.0f, 30.0f, 2000.0f);
    s.accent        = clampf(p.accent, 0.0f, 1.0f);
    s.tuning        = 400.0f + clampf(p.tuning, 0.0f, 1.0f) * 80.0f;
    float slideMs   = 10.0f + clampf(p.slideTime, 0.0f, 1.0f) * 190.0f;
    s.pitchSlew.setTimeConstant(0.2f * slideMs, kSynthSr);
    s.filter.setResonance(clampf(p.resonance, 0.0f, 1.0f) * 100.0f);
    s.filter.setFeedbackHpfHz(linToExp(clampf(p.feedbackHpf, 0.0f, 1.0f), 0.0f, 1.0f, 40.0f, 400.0f));
    s.filter.setDiodeDrive(p.diodeDrive);
    float atkMs     = linToExp(clampf(p.softAttack, 0.0f, 1.0f), 0.0f, 1.0f, 0.3f, 150.0f);
    s.softAtkAlpha  = 1.0f - fastExp(-1.0f / (0.001f * atkMs * kSynthSr));
    float volDb     = -48.0f + clampf(p.volume, 0.0f, 1.0f) * 54.0f; // -48..+6 dB
    s.ampScaler     = dbToAmp(volDb);
    updateEnvModMapping(s);
}

static void initSlotDsp(Tb303Slot &s) {
    s.idle = 1u;
    s.noteCount = 0u;
    s.oscPhase = 0.0f;
    s.subPhase = 0.0f;
    s.sqAcLp = 0.0f;
    s.oscFreq = 110.0f;
    s.pitchWheelFactor = 1.0f;
    s.accentGain = 0.0f;
    s.accentDecayMs = kAccentDecayMs;
    s.softAtkAlpha = 0.007f;
    s.softAtkState = 0.0f;
    s.drvHpLp = 0.0f;
    s.drvDcLp = 0.0f;
    s.drvToneLp = 0.0f;
    s.modWheel = 0.0f;

    s.mainEnv.setDecayMs(600.0f, kSynthSr);
    s.mainEnv.reset();
    s.ampEnv.init(kSynthSr);
    s.ampEnv.reset();
    s.pitchSlew.setTimeConstant(12.0f, kSynthSr);
    s.pitchSlew.reset();
    s.rc1.setTimeConstant(2.2f, kSynthSr);
    s.rc1.reset();
    s.rc2.setTimeConstant(15.0f, kSynthSr);
    s.rc2.reset();
    s.slideAccentEnv = 0.0f;
    s.smCutoff = 1000.0f;
    s.smEnvMod = 0.65f;
    s.smEnvScaler = 3.0f;
    s.smEnvOffset = 0.30f;
    s.smReso   = 68.0f;
    s.smSubAmt = 0.0f;
    s.smFmAmt  = 0.0f;
    s.smDrvAmt = 0.0f;
    s.smDrvMix = 0.0f;
    s.driftPhase = 0.0f;
    s.rngState = 0x303A5C1Du;
    s.noteCutJitter = 1.0f;
    s.notePitchJitter = 1.0f;
    s.ampDeClicker.setLowpass12(200.0f, 0.70710678f, kSynthSr);
    s.ampDeClicker.reset();

    s.filter.init(kSynthSr);
    s.highpass1.setHighpass(44.486f, kSynthSr);
    s.highpass1.reset();
    s.highpass2.setHighpass(24.167f, kSynthSr);
    s.highpass2.reset();
    s.allpass.setAllpass(14.008f, kSynthSr);
    s.allpass.reset();
    s.notch.setNotch(7.5164f, 4.7f, kSynthSr);
    s.notch.reset();
}

static Tb303Slot *acquireSlot(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return nullptr;
    if (!tb303Initialized) tb303Init();
    int8_t idx = tb303TimbreSlot[timbre];
    if (idx >= 0 && idx < kMaxTb303Slots && tb303Slots[idx].ownerTimbre == timbre) {
        return &tb303Slots[idx];
    }
    for (int i = 0; i < kMaxTb303Slots; ++i) {
        if (tb303Slots[i].ownerTimbre < 0) {
            tb303Slots[i].ownerTimbre = (int8_t) timbre;
            tb303TimbreSlot[timbre] = (int8_t) i;
            initSlotDsp(tb303Slots[i]);
            applyAllParamsToSlot(tb303Slots[i], tb303Params[timbre]);
            tb303Slots[i].smCutoff    = tb303Slots[i].cutoff;
            tb303Slots[i].smEnvMod    = tb303Slots[i].envMod;
            tb303Slots[i].smEnvScaler = tb303Slots[i].envScaler;
            tb303Slots[i].smEnvOffset = tb303Slots[i].envOffset;
            tb303Slots[i].smReso      = clampf(tb303Params[timbre].resonance, 0.0f, 1.0f) * 100.0f;
            tb303Slots[i].smSubAmt    = clampf(tb303Params[timbre].subOsc, 0.0f, 1.0f) * 0.55f;
            tb303Slots[i].smFmAmt     = clampf(tb303Params[timbre].filterFm, 0.0f, 1.0f) * 0.65f;
            tb303Slots[i].smDrvAmt    = clampf(tb303Params[timbre].drive, 0.0f, 1.0f);
            tb303Slots[i].smDrvMix    = clampf(tb303Params[timbre].driveMix, 0.0f, 1.0f);
            return &tb303Slots[i];
        }
    }
    return nullptr;
}

void tb303Init() {
    memset(tb303Slots, 0, sizeof(tb303Slots));
    for (int i = 0; i < kMaxTb303Slots; ++i) {
        tb303Slots[i].ownerTimbre = -1;
        initSlotDsp(tb303Slots[i]);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        tb303TimbreSlot[t] = -1;
        initDefaultParams(tb303Params[t]);
    }
    tb303Initialized = 1u;
}

void tb303Reset(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    if (!tb303Initialized) tb303Init();
    int8_t idx = tb303TimbreSlot[timbre];
    if (idx >= 0 && idx < kMaxTb303Slots && tb303Slots[idx].ownerTimbre == timbre) {
        initSlotDsp(tb303Slots[idx]);
        tb303Slots[idx].ownerTimbre = -1;
    }
    tb303TimbreSlot[timbre] = -1;
}

static inline float nextAnalogRand(uint32_t &state) {
    uint32_t x = state;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    state = x;
    return (float) (int32_t) x * (1.0f / 2147483648.0f); // -1.0 .. +1.0
}

static void noteOnInternal(int timbre, uint8_t note, uint8_t velocity, float freqHz) {
    if (velocity == 0u) {
        tb303NoteOff(timbre, note);
        return;
    }
    Tb303Slot *s = acquireSlot(timbre);
    if (s == nullptr) return;

    const bool hasAccent = (velocity >= 100u);
    const bool wasEmpty  = (s->noteCount == 0u);

    if (wasEmpty) {
        // Trigger new note: keep VCO phase free-running like a real analog 303 (zero click: ampEnv starts at 0)
        if (s->idle) {
            // Subtle phase advance from free-running oscillator prevents identical repeated transients
            s->oscPhase += 0.137f + 0.31f * nextAnalogRand(s->rngState);
            if (s->oscPhase >= 1.0f) s->oscPhase -= 1.0f;
            if (s->oscPhase < 0.0f)  s->oscPhase += 1.0f;
            s->subPhase += 0.25f + 0.20f * nextAnalogRand(s->rngState);
            if (s->subPhase >= 1.0f) s->subPhase -= 1.0f;
            if (s->subPhase < 0.0f)  s->subPhase += 1.0f;
            s->sqAcLp = 0.0f;
            s->softAtkState = 0.0f;
            s->filter.reset();
            s->highpass1.reset();
            s->highpass2.reset();
            s->allpass.reset();
            s->notch.reset();
            s->ampDeClicker.reset();
            s->rc1.reset();
            s->rc2.reset();
            s->slideAccentEnv = 0.0f;
            s->drvHpLp = 0.0f;
            s->drvDcLp = 0.0f;
            s->drvToneLp = 0.0f;
        }
        // Per-note analog component tolerance: subtle cutoff & pitch variation on every hit
        s->noteCutJitter   = 1.0f + 0.022f * nextAnalogRand(s->rngState);
        s->notePitchJitter = 1.0f + 0.00145f * nextAnalogRand(s->rngState);
        if (hasAccent) {
            s->accentGain = s->accent;
            s->mainEnv.setDecayMs(s->accentDecayMs, kSynthSr);
            s->ampEnv.setReleaseMs(kAccentAmpReleaseMs, kSynthSr);
        } else {
            s->accentGain = 0.0f;
            s->mainEnv.setDecayMs(s->normalDecay, kSynthSr);
            s->ampEnv.setReleaseMs(kNormalAmpReleaseMs, kSynthSr);
        }
        s->slideAccentEnv = 0.0f;
        s->oscFreq = freqHz;
        s->pitchSlew.setState(freqHz);
        s->mainEnv.trigger();
        s->ampEnv.noteOn();
    } else {
        // Legato Slide (noteOn received before noteOff!)
        s->oscFreq = freqHz;
        if (hasAccent) {
            s->accentGain = s->accent;
            // Reactive legato accent push: swells accent capacitor & VCA without hard env retrigger
            s->slideAccentEnv = 1.0f;
            s->mainEnv.setDecayMs(s->accentDecayMs, kSynthSr);
            s->ampEnv.setReleaseMs(kAccentAmpReleaseMs, kSynthSr);
        } else {
            // Smooth accent tail on legato slide into a non-accented note
            s->accentGain *= 0.85f;
            if (s->accentGain < 0.02f) s->accentGain = 0.0f;
            s->mainEnv.setDecayMs(s->normalDecay, kSynthSr);
            s->ampEnv.setReleaseMs(kNormalAmpReleaseMs, kSynthSr);
        }
    }

    // Push note to front of held-note stack (deduplicating)
    for (int i = 0; i < (int) s->noteCount; ++i) {
        if (s->notes[i].note == note) {
            for (int j = i; j < (int) s->noteCount - 1; ++j) {
                s->notes[j] = s->notes[j + 1];
            }
            s->noteCount--;
            break;
        }
    }
    int shift = (s->noteCount < kMaxHeldNotes) ? (int) s->noteCount : (kMaxHeldNotes - 1);
    for (int i = shift; i > 0; --i) {
        s->notes[i] = s->notes[i - 1];
    }
    s->notes[0] = { note, velocity, freqHz };
    if (s->noteCount < kMaxHeldNotes) {
        s->noteCount++;
    }
    s->idle = 0u;
}

void tb303NoteOn(int timbre, uint8_t note, uint8_t velocity) {
    Tb303Slot *s = acquireSlot(timbre);
    if (s == nullptr) return;
    float a4 = 400.0f + clampf(tb303Params[timbre].tuning, 0.0f, 1.0f) * 80.0f;
    float freqHz = a4 * fastExp2(((float) note - 69.0f) * (1.0f / 12.0f));
    noteOnInternal(timbre, note, velocity, freqHz);
}

void tb303NoteOnFreq(int timbre, uint8_t note, uint8_t velocity, float scalaFreqHz) {
    Tb303Slot *s = acquireSlot(timbre);
    if (s == nullptr) return;
    float tuneMul = (400.0f + clampf(tb303Params[timbre].tuning, 0.0f, 1.0f) * 80.0f) * (1.0f / 440.0f);
    noteOnInternal(timbre, note, velocity, scalaFreqHz * tuneMul);
}

void tb303NoteOff(int timbre, uint8_t note) {
    if (!tb303Initialized || timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    int8_t idx = tb303TimbreSlot[timbre];
    if (idx < 0 || idx >= kMaxTb303Slots || tb303Slots[idx].ownerTimbre != timbre) return;
    Tb303Slot &s = tb303Slots[idx];

    for (int i = 0; i < (int) s.noteCount; ++i) {
        if (s.notes[i].note == note) {
            for (int j = i; j < (int) s.noteCount - 1; ++j) {
                s.notes[j] = s.notes[j + 1];
            }
            s.noteCount--;
            break;
        }
    }
    if (s.noteCount == 0u) {
        s.ampEnv.noteOff();
    } else {
        // Slide back to most recent still-held note
        s.oscFreq = s.notes[0].freqHz;
    }
}

void tb303AllNotesOff(int timbre) {
    if (!tb303Initialized || timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    int8_t idx = tb303TimbreSlot[timbre];
    if (idx < 0 || idx >= kMaxTb303Slots || tb303Slots[idx].ownerTimbre != timbre) return;
    tb303Slots[idx].noteCount = 0u;
    tb303Slots[idx].ampEnv.noteOff();
}

uint8_t tb303RenderBlock(int timbre, float *outStereo, float volumeGain) {
    if (!tb303Initialized || timbre < 0 || timbre >= NUMBER_OF_TIMBRES) {
        memset(outStereo, 0, sizeof(float) * BLOCK_SIZE * 2);
        return 0u;
    }
    int8_t idx = tb303TimbreSlot[timbre];
    if (idx < 0 || idx >= kMaxTb303Slots || tb303Slots[idx].ownerTimbre != timbre) {
        memset(outStereo, 0, sizeof(float) * BLOCK_SIZE * 2);
        return 0u;
    }

    Tb303Slot &s = tb303Slots[idx];
    if (s.idle) {
        memset(outStereo, 0, sizeof(float) * BLOCK_SIZE * 2);
        return 0u;
    }

    const Tb303Params &p = tb303Params[timbre];
    const bool  isSquare  = (p.waveform >= 0.5f);
    const float cvSlew       = 0.0065f; // ~3.2 ms silky CV smoothing @ 47916 Hz
    const float blkSlew      = cvSlew * (float) BLOCK_SIZE;
    const float targetDrvAmt = clampf(p.drive, 0.0f, 1.0f);
    const float targetDrvMix = clampf(p.driveMix, 0.0f, 1.0f);
    const float targetFmAmt  = clampf(p.filterFm, 0.0f, 1.0f) * 0.65f;
    const float targetSubAmt = clampf(p.subOsc, 0.0f, 1.0f) * 0.55f;
    s.smDrvAmt += blkSlew * (targetDrvAmt - s.smDrvAmt);
    s.smDrvMix += blkSlew * (targetDrvMix - s.smDrvMix);
    s.smFmAmt  += blkSlew * (targetFmAmt  - s.smFmAmt);
    s.smSubAmt += blkSlew * (targetSubAmt - s.smSubAmt);
    if (fabsf(targetDrvAmt - s.smDrvAmt) < 0.001f) s.smDrvAmt = targetDrvAmt;
    if (fabsf(targetDrvMix - s.smDrvMix) < 0.001f) s.smDrvMix = targetDrvMix;
    if (fabsf(targetFmAmt  - s.smFmAmt)  < 0.001f) s.smFmAmt  = targetFmAmt;
    if (fabsf(targetSubAmt - s.smSubAmt) < 0.001f) s.smSubAmt = targetSubAmt;

    const Tb303Params &p_unused = p; (void) p_unused;
    const float drvAmt    = s.smDrvAmt;
    const float drvMix    = s.smDrvMix;
    const bool  useDrive  = (drvAmt > 0.005f && drvMix > 0.005f);
    const float drvGain   = 1.0f + drvAmt * 11.0f; // 1x .. 12x
    const float drvComp   = 1.0f / (0.68f + 0.32f * drvGain * 0.45f);
    const float fmAmt     = s.smFmAmt;
    const float subAmt    = s.smSubAmt;
    const float toneFc    = 4500.0f + clampf(p.driveTone, 0.0f, 1.0f) * 4500.0f; // 4.5 .. 9.0 kHz
    const float toneAlpha = clampf(kTwoPi * toneFc * kInvSynthSr / (1.0f + kTwoPi * toneFc * kInvSynthSr), 0.1f, 0.85f);
    const float hp160A    = 0.0206f; // ~160 Hz 1-pole HPF @ 47916 Hz
    const float dcBlkA    = 0.0033f; // ~25 Hz DC blocker @ 47916 Hz
    const float outScale  = s.ampScaler * volumeGain * 1.75f;

    // Block-rate analog thermal drift (~0.4 Hz) — computed once per block instead of 32x
    s.driftPhase += 0.0000083f * (float) BLOCK_SIZE;
    if (s.driftPhase >= 1.0f) s.driftPhase -= 1.0f;
    const float drift = sinf(kTwoPi * s.driftPhase);
    const float driftFreqMul = (1.0f + 0.0016f * drift) * s.notePitchJitter;
    const float driftCutMul  = (1.0f + 0.018f * drift) * s.noteCutJitter;

    // ModWheel slightly lifts cutoff (musical live control)
    const float targetCutoff = clampf(s.cutoff * (1.0f + 0.8f * s.modWheel), 40.0f, kMaxCutoffHz);
    const float targetReso   = clampf(p.resonance, 0.0f, 1.0f) * 100.0f;
    const bool  resoMoving   = (fabsf(targetReso - s.smReso) > 0.05f);
    const float slideAccTau  = (s.accentDecayMs > 40.0f ? s.accentDecayMs : 40.0f) * 0.001f;
    const float slideAccMul  = expf(-kInvSynthSr / slideAccTau);

    if (resoMoving) {
        s.smReso += blkSlew * (targetReso - s.smReso);
        if (fabsf(targetReso - s.smReso) <= 0.05f) s.smReso = targetReso;
        s.filter.setResonance(s.smReso);
    }

    float lastSig = 0.0f;
    float *out = outStereo;

    for (int i = 0; i < BLOCK_SIZE; ++i) {
        // Smooth live cutoff & EnvMod CV per sample so rapid knob/CC sweeps stay completely liquid
        s.smCutoff    += cvSlew * (targetCutoff - s.smCutoff);
        s.smEnvScaler += cvSlew * (s.envScaler  - s.smEnvScaler);
        s.smEnvOffset += cvSlew * (s.envOffset  - s.smEnvOffset);

        // 1. Pitch slew & analog-curved PolyBLEP Saw / Stinchcombe Square + PolyBLEP Sub (-1 oct)
        float instFreq = s.pitchSlew.step(s.oscFreq) * s.pitchWheelFactor * driftFreqMul;
        float dt = clampf(instFreq * kInvSynthSr, 0.0001f, 0.45f);
        float ph = s.oscPhase + dt;
        if (ph >= 1.0f) ph -= 1.0f;
        s.oscPhase = ph;

        float rawSaw = (2.0f * ph - 1.0f) - polyBlep(ph, dt);
        // Subtle RC capacitor curvature on sawtooth (less sterile digital straight line)
        float saw = rawSaw * 0.94f + 0.12f * (rawSaw * rawSaw - 0.333f);
        float osc;
        if (isSquare) {
            // Stinchcombe TB-303 pinched Square derived from Saw via asymmetric saturation + AC coupling
            float shaped = softClip((rawSaw - 0.12f) * 4.5f);
            s.sqAcLp += 0.006f * (shaped - s.sqAcLp);
            osc = (shaped - s.sqAcLp) * 0.92f;
        } else {
            osc = saw;
        }
        if (subAmt > 0.001f) {
            float subDt = dt * 0.5f;
            float sp = s.subPhase + subDt;
            if (sp >= 1.0f) sp -= 1.0f;
            s.subPhase = sp;
            float sub = (sp < 0.5f) ? 1.0f : -1.0f;
            sub += polyBlep(sp, subDt);
            float sp2 = sp + 0.5f;
            if (sp2 >= 1.0f) sp2 -= 1.0f;
            sub -= polyBlep(sp2, subDt);
            osc += sub * subAmt;
        }

        // 2. Open303 Main Envelope with rc1 rise slew (1.1 ms) + Accent capacitor + Filter FM
        float mainEnvRaw = s.mainEnv.step();
        float mainEnvOut = s.rc1.step(mainEnvRaw);
        float slideAcc   = s.slideAccentEnv;
        if (slideAcc > 1e-4f) {
            s.slideAccentEnv = slideAcc * slideAccMul;
        } else {
            slideAcc = 0.0f;
            s.slideAccentEnv = 0.0f;
        }
        float tmp1 = s.smEnvScaler * (mainEnvOut - s.smEnvOffset);
        float accDrive = (mainEnvRaw > slideAcc * 0.72f) ? mainEnvRaw : (slideAcc * 0.72f);
        float tmp2 = (s.accentGain > 0.0f) ? (s.accentGain * s.rc2.step(accDrive)) : s.rc2.step(0.0f);
        float instCutoff = s.smCutoff * driftCutMul * fastExp2(tmp1 + tmp2);
        if (fmAmt > 0.001f) {
            instCutoff *= (1.0f + osc * fmAmt);
        }
        // Update filter coeffs every sample when FM is active, otherwise every 2nd sample (saves 50% divs)
        if (fmAmt > 0.001f || (i & 1) == 0) {
            s.filter.updateCutoff(instCutoff);
        }

        float ampEnvOut = s.ampEnv.step();
        if (s.ampEnv.noteIsOn) {
            ampEnvOut += 0.22f * mainEnvOut + s.accentGain * (2.2f * mainEnvOut + 0.85f * slideAcc);
            // Softly compress accented VCA peaks so accents punch without harsh jumps
            ampEnvOut = softClip(ampEnvOut * 0.55f) * 1.82f;
        }
        // Devilfish Soft Attack (only slows rising edge; at 3 ms matches stock TB-303 snap)
        if (ampEnvOut > s.softAtkState) {
            s.softAtkState += s.softAtkAlpha * (ampEnvOut - s.softAtkState);
        } else {
            s.softAtkState = ampEnvOut;
        }
        ampEnvOut = s.ampDeClicker.step(s.softAtkState);

        // 3. Open303 conditioning & ZDF TB_303 Diode Ladder Filter (+ subtle analog thermal noise floor)
        float sig = -osc + 0.00022f * nextAnalogRand(s.rngState);
        sig = s.highpass1.step(sig);
        sig = s.filter.step(sig);
        sig = s.allpass.step(sig);
        sig = s.highpass2.step(sig);
        sig = s.notch.step(sig);
        sig *= ampEnvOut;

        // 4. Ultra-light Acid Drive (replaces dm-Rat, zero oversampling)
        if (useDrive) {
            // Pre-HPF ~160 Hz keeps sub tight
            s.drvHpLp += hp160A * (sig - s.drvHpLp);
            float pre = sig - s.drvHpLp;
            // Asymmetric polynomial softClip with DC bias for even+odd harmonics
            float dIn = pre * drvGain + 0.14f;
            float clipped = softClip(dIn) - 0.139f; // subtract DC bias of softClip(0.14)
            s.drvDcLp += dcBlkA * (clipped - s.drvDcLp);
            float ac = clipped - s.drvDcLp;
            // Post-Tone LPF (4.5..9.0 kHz) tames harsh aliasing
            s.drvToneLp += toneAlpha * (ac - s.drvToneLp);
            float wet = s.drvToneLp * drvComp;
            sig = sig * (1.0f - drvMix) + wet * drvMix;
        }

        lastSig = sig * outScale;
        *out++ = lastSig;
        *out++ = lastSig;
    }

    // Auto-idle when note is released and signal has died down
    if (!s.ampEnv.noteIsOn && s.ampEnv.env < 1e-4f && fabsf(lastSig) < 1e-5f) {
        s.idle = 1u;
    }
    return 1u;
}

bool tb303HandleMidiCC(int timbre, uint8_t cc, uint8_t value) {
    if (!tb303Initialized) tb303Init();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return false;
    Tb303Params &p = tb303Params[timbre];
    float n = (float) value * (1.0f / 127.0f);
    switch (cc) {
    case 1: {
        int8_t idx = tb303TimbreSlot[timbre];
        if (idx >= 0 && idx < kMaxTb303Slots && tb303Slots[idx].ownerTimbre == timbre) {
            tb303Slots[idx].modWheel = n;
        }
        return true;
    }
    case 7:  p.volume    = n; break;
    case 12: p.drive     = n; break;
    case 13: p.driveMix  = n; break;
    case 16: p.accent    = n; break;
    case 70: p.envMod    = n; break;
    case 71: p.resonance = n; break;
    case 74: p.cutoff    = n; break;
    case 75: p.decay     = n; break;
    default: return false;
    }
    int8_t idx = tb303TimbreSlot[timbre];
    if (idx >= 0 && idx < kMaxTb303Slots && tb303Slots[idx].ownerTimbre == timbre) {
        applyAllParamsToSlot(tb303Slots[idx], p);
    }
    return true;
}

float tb303GetParam(int timbre, int paramId) {
    if (!tb303Initialized) tb303Init();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return 0.0f;
    const Tb303Params &p = tb303Params[timbre];
    switch (paramId) {
    case TB303_CUTOFF:     return p.cutoff;
    case TB303_RESONANCE:  return p.resonance;
    case TB303_ENV_MOD:    return p.envMod;
    case TB303_DECAY:      return p.decay;
    case TB303_ACCENT:     return p.accent;
    case TB303_VOLUME:     return p.volume;
    case TB303_WAVEFORM:   return p.waveform;
    case TB303_TUNING:     return p.tuning;
    case TB303_SLIDE_TIME: return p.slideTime;
    case TB303_DRIVE:      return p.drive;
    case TB303_DRIVE_TONE: return p.driveTone;
    case TB303_DRIVE_MIX:    return p.driveMix;
    case TB303_ACCENT_DECAY: return p.accentDecay;
    case TB303_FEEDBACK_HPF: return p.feedbackHpf;
    case TB303_DIODE_DRIVE:  return p.diodeDrive;
    case TB303_SOFT_ATTACK:  return p.softAttack;
    case TB303_FILTER_FM:    return p.filterFm;
    case TB303_SUB_OSC:      return p.subOsc;
    default:                 return 0.0f;
    }
}

void tb303SetParam(int timbre, int paramId, float value) {
    if (!tb303Initialized) tb303Init();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    float v = clampf(value, 0.0f, 1.0f);
    Tb303Params &p = tb303Params[timbre];
    switch (paramId) {
    case TB303_CUTOFF:     p.cutoff    = v; break;
    case TB303_RESONANCE:  p.resonance = v; break;
    case TB303_ENV_MOD:    p.envMod    = v; break;
    case TB303_DECAY:      p.decay     = v; break;
    case TB303_ACCENT:     p.accent    = v; break;
    case TB303_VOLUME:     p.volume    = v; break;
    case TB303_WAVEFORM:   p.waveform  = (v >= 0.5f) ? 1.0f : 0.0f; break;
    case TB303_TUNING:     p.tuning    = v; break;
    case TB303_SLIDE_TIME: p.slideTime = v; break;
    case TB303_DRIVE:      p.drive     = v; break;
    case TB303_DRIVE_TONE: p.driveTone = v; break;
    case TB303_DRIVE_MIX:    p.driveMix    = v; break;
    case TB303_ACCENT_DECAY: p.accentDecay = v; break;
    case TB303_FEEDBACK_HPF: p.feedbackHpf = v; break;
    case TB303_DIODE_DRIVE:  p.diodeDrive  = v; break;
    case TB303_SOFT_ATTACK:  p.softAttack  = v; break;
    case TB303_FILTER_FM:    p.filterFm    = v; break;
    case TB303_SUB_OSC:      p.subOsc      = v; break;
    default: return;
    }
    int8_t idx = tb303TimbreSlot[timbre];
    if (idx >= 0 && idx < kMaxTb303Slots && tb303Slots[idx].ownerTimbre == timbre) {
        applyAllParamsToSlot(tb303Slots[idx], p);
    }
}

void tb303CopyParamsOut(int timbre, void *dst) {
    if (!tb303Initialized) tb303Init();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || dst == nullptr) return;
    memcpy(dst, &tb303Params[timbre], sizeof(Tb303Params));
}

void tb303CopyParamsIn(int timbre, const void *src) {
    if (!tb303Initialized) tb303Init();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || src == nullptr) return;
    memcpy(&tb303Params[timbre], src, sizeof(Tb303Params));
    int8_t idx = tb303TimbreSlot[timbre];
    if (idx >= 0 && idx < kMaxTb303Slots && tb303Slots[idx].ownerTimbre == timbre) {
        applyAllParamsToSlot(tb303Slots[idx], tb303Params[timbre]);
    }
}
