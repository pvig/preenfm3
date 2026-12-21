#ifndef rosic_EllipticQuarterBandFilter_h
#define rosic_EllipticQuarterBandFilter_h

#include <string.h> // for memmove

// rosic-indcludes:
#include "GlobalDefinitions.h"

namespace rosic {

/**

This is an elliptic subband filter of 12th order using a Direct Form II implementation structure.

preenFM3 note: it ships with two coefficient sets, selected via setBand():
  - QUARTER : 0.226 x Nyquist, designed for the 4x oversampled path.
  - HALF    : 0.452 x Nyquist, designed for the 2x oversampled path so its
              absolute cutoff matches QUARTER (~21.8 kHz at 47.9 kHz base rate).
At 1x (no oversampling) the filter is bypassed by Open303::getSample().

*/

class EllipticQuarterBandFilter {

public:
    enum Band {
        QUARTER = 0, // for 4x oversampling
        HALF         // for 2x oversampling
    };

    //---------------------------------------------------------------------------------------------
    // construction/destruction:

    /** Constructor. */
    EllipticQuarterBandFilter();

    //---------------------------------------------------------------------------------------------
    // parameter settings:

    /** Resets the filter state. */
    void reset();

    /** Selects the coefficient set (QUARTER for 4x, HALF for 2x). Resets the state. */
    void setBand(Band newBand);

    //---------------------------------------------------------------------------------------------
    // audio processing:

    /** Calculates a single filtered output-sample. */
    INLINE double getSample(double in);

    /** Advances internal DF-II state without computing the discarded output y (for decimated oversampled ticks). */
    INLINE void advanceStateOnly(double in);

    //=============================================================================================

protected:
    // state buffer:
    double w[12];

    // active coefficient set (a01..a12 in a[0..11], b00..b12 in b[0..12]):
    const double* a;
    const double* b;
};

//-----------------------------------------------------------------------------------------------
// inlined functions:

INLINE void EllipticQuarterBandFilter::advanceStateOnly(double in) {
    const double tmp = (in + TINY) - ((a[0] * w[0] + a[1] * w[1]) + (a[2] * w[2] + a[3] * w[3])) -
                       ((a[4] * w[4] + a[5] * w[5]) + (a[6] * w[6] + a[7] * w[7])) -
                       ((a[8] * w[8] + a[9] * w[9]) + (a[10] * w[10] + a[11] * w[11]));
    w[11] = w[10]; w[10] = w[9]; w[9] = w[8]; w[8] = w[7];
    w[7]  = w[6];  w[6]  = w[5]; w[5] = w[4]; w[4] = w[3];
    w[3]  = w[2];  w[2]  = w[1]; w[1] = w[0]; w[0] = tmp;
}

INLINE double EllipticQuarterBandFilter::getSample(double in) {
    const double tmp = (in + TINY) - ((a[0] * w[0] + a[1] * w[1]) + (a[2] * w[2] + a[3] * w[3])) -
                       ((a[4] * w[4] + a[5] * w[5]) + (a[6] * w[6] + a[7] * w[7])) -
                       ((a[8] * w[8] + a[9] * w[9]) + (a[10] * w[10] + a[11] * w[11]));

    const double y = b[0] * tmp + ((b[1] * w[0] + b[2] * w[1]) + (b[3] * w[2] + b[4] * w[3])) +
                     ((b[5] * w[4] + b[6] * w[5]) + (b[7] * w[6] + b[8] * w[7])) +
                     ((b[9] * w[8] + b[10] * w[9]) + (b[11] * w[10] + b[12] * w[11]));

    w[11] = w[10]; w[10] = w[9]; w[9] = w[8]; w[8] = w[7];
    w[7]  = w[6];  w[6]  = w[5]; w[5] = w[4]; w[4] = w[3];
    w[3]  = w[2];  w[2]  = w[1]; w[1] = w[0]; w[0] = tmp;

    return y;
}

} // end namespace rosic

#endif // rosic_EllipticQuarterBandFilter_h
