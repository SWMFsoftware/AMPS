// CollisionCO.h: C-O elastic scattering from the Bop & Gacesa data set.
//
// Library code imported from the Hot C handoff (Y. Lee) with D1 approval.
// Origin: srcMars_PDCO/DifferentialCrossSection_C-O-Edependent.h (sha256 cee537579656cc3ea6a800da9062d64678861d7384d77dc71ac2392175ca8543)
// Changes from the origin, all mechanical:
//   - COData arrays from CO_data.h became a runtime table bound by SetTable()
//   - SetTable() checks the 77 x 1801 grid and its 0.01-5 eV, 0-180 degree span
// The physics, constants and operation order are unchanged; the frozen
// Hot C nightly references verify the replay byte for byte.

#ifndef CO_COLLISION_MODEL_INCLUDED
#define CO_COLLISION_MODEL_INCLUDED

// ============================================================================
// Carbon-oxygen (C-O) collision cross-section model for AMPS
// ============================================================================
// Input data: CO_data.h (Bop & Gacesa C-O scattering dataset)
//   COData::energy[77]      : collision energies in eV, from 0.01 to 5.0
//   COData::dcs[77][1801]  : differential cross sections in m^2/sr
//   COData::tcs[77]        : independently supplied total cross sections in m^2
//
// Model construction:
//   - Interpolate DCS and supplied TCS logarithmically in collision energy.
//   - Compute a second TCS by integrating interpolated DCS over solid angle.
//   - Build a scattering-angle CDF from DCS, independently of TCS choice.
//   - Store inverse-CDF angular quantiles on an internal log-energy grid.
//
// Select the collision-frequency TCS in Mars.h:
//   ForwardCollisionCrossSection_CO.InitInternalTable(
//       500, cDiffCrossSection_CO::IntegratedDCS);
//   // OR: cDiffCrossSection_CO::SuppliedTCS
//
// IMPORTANT:
//   - Angles returned by GetRandomScatteringAngle() are in radians.
//   - Collision-energy inputs to this class are in eV, not joules.
//   - Energies below 0.01 eV and above 5 eV are clamped to endpoint layers.
//   - Both TCS modes use the SAME DCS-derived angular CDF.
//   - The model has no independent channel-resolved inelastic treatment.
//   - AMPS rnd() must be declared before this header is included.
//
// ============================================================================

#include <vector>
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <cstdio>

#include "Tables.h"

// Arrays of the selected C-O table (kind dcs-c-o): energy[77] in eV,
// tcs[77] in m^2 and dcs[77*1801] in m^2/sr, energy-major. Bound once by
// cDiffCrossSection_CO::SetTable before InitInternalTable.
struct cCOCollisionTable {
    const double* energy = nullptr;
    const double* tcs = nullptr;
    const double* dcs = nullptr;
};

class cDiffCrossSection_CO {
public:
    // The TCS used by AMPS to decide how frequently C-O collisions occur.
    // SuppliedTCS  : values tabulated in CO_data.h
    // IntegratedDCS: integral of the interpolated DCS over scattering angles
    enum TCSMode {
        SuppliedTCS,
        IntegratedDCS
    };

    // Bind the tabulated data. The grid must be the 77 energies from 0.01 to
    // 5 eV and 1801 angles from 0 to 180 degrees that build() assumes.
    static void SetTable(const newMars::Carbon::Table& table) {
        const auto& energy = table.Doubles("energy_eV", 77);
        const auto& angle = table.Doubles("angle_deg", 1801);
        if (energy.front() != 0.01 || energy.back() != 5.0 || angle.front() != 0.0 || angle.back() != 180.0)
            throw std::runtime_error(table.origin + ": C-O table must span 0.01-5 eV and 0-180 degrees");
        Data().energy = energy.data();
        Data().tcs = table.Doubles("tcs_m2", 77).data();
        Data().dcs = table.Doubles("dcs_m2_sr", 77*1801).data();
    }

private:
    static cCOCollisionTable& Data() { static cCOCollisionTable table; return table; }

    // One precomputed collision-energy layer.
    struct Layer {
        double supplied;       // supplied TCS at this energy, m^2
        double integrated;     // DCS-integrated TCS, m^2
        double mt;             // approximate <1 - cos(theta)> from angular CDF
        std::vector<double> q; // cos(theta) at equal-probability CDF boundaries
    };

    std::vector<Layer> layers;
    double dl = 0;       // spacing in natural-log collision energy
    double maxTCS = 0;   // largest TCS from the selected TCS mode
    TCSMode mode = SuppliedTCS;

    // ------------------------------------------------------------------------
    // Integrate one angular DCS interval.
    //
    // On [theta, theta+h], the DCS is represented by
    //     D(theta+x) = d * exp(a*x),  0 <= x <= h.
    // Return integral_0^h D(theta+x) * sin(theta+x) dx.
    // The factor 2*pi for azimuthal integration is applied AFTER summing all
    // angular intervals in build(). (The expm1-based form improves stability).
    // ------------------------------------------------------------------------
    static double integral(double theta, double h, double a, double d) {
        double z = a*h, c = std::cos(h), s = std::sin(h), ex = std::exp(z);
        double ec = std::expm1(z)*c - 2*std::pow(std::sin(h/2), 2);

        return d*((a*std::sin(theta) - std::cos(theta))*ec
                 + (a*std::cos(theta) + std::sin(theta))*ex*s)/(1 + a*a);
    }

    // Logarithmic interpolation between strictly positive input cross sections:
    // exp(log(a) + w*log(b/a)), where w is the log-energy interpolation weight.
    static double interp(double a, double b, double w) {
        return std::exp(std::log(a) + w*std::log(b/a));
    }

    // ------------------------------------------------------------------------
    // Build the cross sections and angular inverse-CDF for ONE collision energy.
    // Inputs:
    //   e    - collision energy, eV
    //   bins - number of equal-probability angular bins (typically 400)
    // ------------------------------------------------------------------------
    static Layer build(double e, int bins) {
        // 1. Bracket this energy in the 77 source-energy points.
        const double pi = std::acos(-1.0);
        const double* energy = Data().energy;
        int hi = std::upper_bound(energy, energy+77, e)
               - energy;
        int lo = std::max(0, hi-1);
        hi = std::min(76, hi);

        // Interpolation weight on the logarithmic energy scale.
        double w = hi==lo ? 0
                 : std::log(e/energy[lo])
                 / std::log(energy[hi]/energy[lo]);

        // 2. Interpolate the supplied TCS and all 1801 DCS angular values.
        Layer l;
        l.supplied = interp(Data().tcs[lo], Data().tcs[hi], w);
        l.integrated = 0;
        l.mt = 0;

        std::vector<double> d(1801), a(1800), cum(1801, 0);
        const double h = pi/1800; // 1800 intervals from 0 to pi, i.e. 0.1 deg

        for (int i=0; i<1801; ++i) {
            d[i] = interp(Data().dcs[lo*1801+i], Data().dcs[hi*1801+i], w);
        }

        // 3. Integrate the DCS times sin(theta), storing unnormalized CDF.
        // a[i] is the log-linear slope between successive angles.
        for (int i=0; i<1800; ++i) {
            a[i] = std::log(d[i+1]/d[i])/h;
            double v = integral(i*h, h, a[i], d[i]);
            if (!(v>=0) || !std::isfinite(v)) {
                throw std::runtime_error("Invalid CO integral");
            }
            cum[i+1] = cum[i] + v;
        }

        // Multiply by 2*pi to integrate over the full azimuthal angle.
        l.integrated = 2*pi*cum.back();
        if (!(l.integrated>0)) {
            throw std::runtime_error("Invalid CO TCS");
        }

        // 4. Invert the CDF at equally probable quantiles.
        // q[0]=cos(0)=1; q[bins]=cos(pi)=-1.
        // The common factor 2*pi cancels in these normalized probabilities.
        if (bins>0) {
            l.q.resize(bins+1);
            l.q.front() = 1;
            l.q.back() = -1;

            for (int j=1; j<bins; ++j) {
                // Find the source angular interval containing quantile j/bins.
                double target = cum.back()*j/bins;
                int i = std::upper_bound(cum.begin(), cum.end(), target)
                      - cum.begin() - 1;

                // Bisection in that 0.1-degree interval (45 iterations).
                double left = 0, right = h;
                for (int k=0; k<45; ++k) {
                    double m = (left+right)/2;
                    if (cum[i] + integral(i*h, m, a[i], d[i]) < target) {
                        left = m;
                    } else {
                        right = m;
                    }
                }
                l.q[j] = std::cos(i*h + (left+right)/2);
            }

            // Approximate <1-cos(theta)> by averaging midpoint cosines
            // over the bins, each of which has equal scattering probability.
            for (int j=0; j<bins; ++j) {
                l.mt += (1-(l.q[j]+l.q[j+1])/2)/bins;
            }
        }

        return l;
    }

    // Choose which total cross section AMPS receives for a collision event.
    double selected(const Layer& l) const {
        return mode==SuppliedTCS ? l.supplied : l.integrated;
    }

    // Find a precomputed energy layer. Outside 0.01-5 eV, clamp to endpoints.
    // Inside the range, use the lower logarithmic layer (no runtime blending).
    size_t index(double e) const {
        if (layers.empty() || !std::isfinite(e) || e<0) {
            throw std::runtime_error("Invalid CO lookup");
        }
        if (e<=minEnergy) return 0;
        if (e>=maxEnergy) return layers.size()-1;
        return std::min(layers.size()-1,
                        static_cast<size_t>(std::log(e/minEnergy)/dl));
    }

public:
    const double minEnergy = 0.01, maxEnergy = 5.0;

    // ------------------------------------------------------------------------
    // Initialize the runtime lookup tables, typically once in Mars.h.
    //   n    : number of logarithmically spaced internal energy layers
    //   m    : choose supplied TCS or DCS-integrated TCS
    //   bins : number of equal-probability angular CDF bins
    // ------------------------------------------------------------------------
    void InitInternalTable(int n=500, TCSMode m=SuppliedTCS, int bins=400) {
        if (n<2 || bins<1 || !layers.empty()) {
            throw std::runtime_error("Invalid CO initialization");
        }
        mode = m;
        dl = std::log(maxEnergy/minEnergy)/(n-1);

        for (int i=0; i<n; ++i) {
            layers.push_back(build(i==n-1 ? maxEnergy
                                          : minEnergy*std::exp(i*dl), bins));
            maxTCS = std::max(maxTCS, selected(layers.back()));
        }
    }

    // Runtime collision-frequency lookup; returns m^2.
    double GetTotalCrossSection(double e) const {
        return selected(layers[index(e)]);
    }

    // Largest selected precomputed TCS; this does not by itself give SigmaCrMax.
    double GetMaxTotalCrossSection() const {
        return maxTCS;
    }

    // Sample one scattering angle in radians from the DCS-based inverse CDF.
    // Both TCS modes use this identical angular distribution.
    // Two AMPS rnd() calls select the equal-probability bin and location in it.
    double GetRandomScatteringAngle(double e) const {
        const auto& q = layers[index(e)].q;
        size_t j = std::min(q.size()-2,
                            static_cast<size_t>(rnd()*(q.size()-1)));
        return std::acos(std::max(-1.,
                         std::min(1., q[j] + rnd()*(q[j+1]-q[j]))));
    }

    // Approximate expectation of 1-cos(theta), from equal-probability CDF bins.
    double GetMeanAngularFactor(double e) const {
        return layers[index(e)].mt;
    }

    // High-resolution direct reference at an arbitrary energy, used in tests.
    static void Reference(double e, double& supplied,
                          double& integrated, double& mean) {
        Layer l = build(e, 1600);
        supplied = l.supplied;
        integrated = l.integrated;
        mean = l.mt;
    }

    // Export all internal energy layers for validation and plotting.
    // CSV columns: energy, supplied TCS, integrated TCS, selected TCS, mean factor.
    void ExportCO(const char* path) const {
        FILE* f = std::fopen(path, "w");
        if (!f) throw std::runtime_error("CO output failed");

        std::fprintf(f,
            "E_eV,SuppliedTCS_m2,IntegratedDCS_m2,SelectedTCS_m2,MeanAngularFactor\n");

        for (size_t i=0; i<layers.size(); ++i) {
            const auto& l = layers[i];
            std::fprintf(f, "%.17g,%.17g,%.17g,%.17g,%.17g\n",
                         i+1==layers.size() ? maxEnergy
                                            : minEnergy*std::exp(i*dl),
                         l.supplied, l.integrated, selected(l), l.mt);
        }
        std::fclose(f);
    }
};

#endif // CO_COLLISION_MODEL_INCLUDED
