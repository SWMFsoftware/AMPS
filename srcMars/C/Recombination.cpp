#include "Mars.h"

#if _C_SPEC_ >= 0
namespace newMars::Carbon {
// Rosen CO+ recombination with the native PERMIN electron-density
// corrections. Positions and radial offsets are in m. The native densities
// are m^-3 and are converted to cm^-3 for the Rosen coefficient. The final
// event rate is in m^-3 s^-1 and each tracked event produces one C atom.
double RecombinationRate(double* x) {
    cAtmospherePoint point(x);
    return RecombinationRate(point);
}

// Lookups at x itself go through point.Value(field), which is bitwise equal
// to field.Interpolate(x) but converts x once and reuses repeated lookups
// (Te, ne and O2+ are each read up to twice). The radially shifted points
// keep their own Interpolate calls.
double RecombinationRate(cAtmospherePoint& point) {
    double* x = point.x;
    double production_rate = 0.0;
    double t = 0.0;

    if (x[0]*x[0] + x[1]*x[1] + x[2]*x[2] <
        pow(O.PlanetRadius + O.minAltitude,2)) return 0.0;

    double tE, tO2p;

    double r2 = x[0]*x[0] + x[1]*x[1] + x[2]*x[2];
    double r  = sqrt(r2);

    double Altitude = r - _RADIUS_(_TARGET_);

    const double cutoffAlt   = 225.0E3;
    const double MGITMtopAlt = 298750.0;
    const double delZ        = 30.0E3;
    // Electron temperature modification

    double tTe;

    if (Altitude > 250.0E3) {
        tTe = 4200.0
            - 3750.0 * exp((180.0 - Altitude/1000.0)/89.6);
    }
    else {
        tTe = point.Value(Te);
    }
    // Electron density modification

    if (Altitude < cutoffAlt) {

        // Below cutoff: use original M-GITM electron density
        tE = point.Value(E);
    }

    else if (Altitude < MGITMtopAlt) {
        // 225 km <= altitude < M-GITM top

        double vecAbove[3];
        double vecBelow[3];

        // --------------------------------------------------------
        // Upper point for checking electron-density slope.
        // Never allow this point to extend above the M-GITM top.
        // --------------------------------------------------------

        double upperAlt = Altitude + delZ;

        if (upperAlt > MGITMtopAlt)
            upperAlt = MGITMtopAlt;

        // --------------------------------------------------------
        // Lower point used as reference for corrected density.
        // Never allow it below cutoffAlt.
        // --------------------------------------------------------

        double lowerAlt = Altitude - delZ;

        if (lowerAlt < cutoffAlt)
            lowerAlt = cutoffAlt;

        double actualUpperDelZ = upperAlt - Altitude;
        double actualLowerDelZ = Altitude - lowerAlt;

        for (int idim=0; idim<3; idim++) {

            vecAbove[idim] =
                (_RADIUS_(_TARGET_) + upperAlt)
                * (x[idim]/r);

            vecBelow[idim] =
                (_RADIUS_(_TARGET_) + lowerAlt)
                * (x[idim]/r);
        }

        // --------------------------------------------------------
        // Check whether M-GITM electron density increases upward
        // --------------------------------------------------------

        double neHere  = point.Value(E);
        double neAbove = E.Interpolate(vecAbove);

        if (neAbove <= neHere) {

            // Normal profile: electron density decreases upward
            tE = neHere;
        }

        else {
            // Abnormal profile: electron density increases upward
            //
            // Force ne to decrease using the LOCAL O2+ scale height
            // between lowerAlt and the current altitude.

            double nO2pBelow = O2p.Interpolate(vecBelow);
            double nO2pHere  = point.Value(O2p);

            double localHO2p = -1.0;

            if (actualLowerDelZ > 0.0 &&
                nO2pBelow > 0.0 &&
                nO2pHere  > 0.0) {

                double ratio = nO2pHere / nO2pBelow;

                // O2+ must decrease upward
                if (ratio > 0.0 && ratio < 1.0) {

                    localHO2p =
                        -actualLowerDelZ / log(ratio);
                }
            }

            // ----------------------------------------------------
            // Apply correction only if O2+ scale height is valid
            // ----------------------------------------------------

            if (localHO2p > 0.0 &&
                std::isfinite(localHO2p)) {

                double neBelow = E.Interpolate(vecBelow);

                tE =
                    neBelow
                    * exp(-actualLowerDelZ/localHO2p);
            }

            else {

                // O2+ itself does not provide a valid decreasing
                // scale height. Fall back to original M-GITM ne.
                tE = neHere;
            }
        }
    }

    else {
        // Altitude >= M-GITM top

        double vecTop[3];
        double vecBelowTop[3];

        double belowTopAlt = MGITMtopAlt - delZ;

        for (int idim=0; idim<3; idim++) {

            vecTop[idim] =
                (_RADIUS_(_TARGET_) + MGITMtopAlt)
                * (x[idim]/r);

            vecBelowTop[idim] =
                (_RADIUS_(_TARGET_) + belowTopAlt)
                * (x[idim]/r);
        }

        // --------------------------------------------------------
        // Check whether the M-GITM electron profile is abnormal
        // as it approaches the top boundary.
        // --------------------------------------------------------

        double neTop      = E.Interpolate(vecTop);
        double neBelowTop = E.Interpolate(vecBelowTop);

        if (neTop <= neBelowTop) {

            // Normal M-GITM electron profile near top.
            // Keep ordinary AMPS extrapolation.
            tE = point.Value(E);
        }

        else {
            // Electron density increases toward M-GITM top.
            //
            // Anchor ne at the M-GITM top and extrapolate upward
            // using the O2+ scale height evaluated near the top.

            double nO2pTop =
                O2p.Interpolate(vecTop);

            double nO2pBelowTop =
                O2p.Interpolate(vecBelowTop);

            double topHO2p = -1.0;

            if (nO2pTop > 0.0 &&
                nO2pBelowTop > 0.0) {

                double ratio =
                    nO2pTop / nO2pBelowTop;

                // O2+ must decrease upward
                if (ratio > 0.0 && ratio < 1.0) {

                    topHO2p =
                        -delZ / log(ratio);
                }
            }

            if (topHO2p > 0.0 &&
                std::isfinite(topHO2p)) {

                tE =
                    neTop
                    * exp(-(Altitude - MGITMtopAlt)
                          /topHO2p);
            }

            else {

                // Invalid O2+ scale height:
                // retain ordinary AMPS extrapolation
                tE = point.Value(E);
            }
        }
    }
    // Safeguards relative to O2+

    tO2p = point.Value(O2p);

    // ne must at least be >= O2+
    if (tE < tO2p) {

        tE = tO2p;
    }

    // Emergency safeguard for obviously pathological electron
    // density above 240 km
    else if (Altitude > 240.0E3 &&
             tO2p > 0.0 &&
             tE/tO2p > 20.0) {

        tE = tO2p;
    }

    // alpha(Te) in cm^3/s from rate_model (RateCoefficient.h); Rosen gives
    // the legacy 2.75E-7*pow(300/Te,0.55) bit for bit.
         production_rate=Settings().recombination.Evaluate(point.Value(Te))*(point.Value(COp)/1.0E6)*(tE/1.0E6);//point.Value(E);

     return production_rate*1.0e6;
}
}
#endif
