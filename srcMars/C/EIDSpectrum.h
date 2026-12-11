// EIDSpectrum.h: CO2 electron-impact dissociation spectrum (EID).
//
// Library code imported from the Hot C handoff (Y. Lee) with D1 approval.
// Origin: srcMars_EIDCO2/EIDFrequency.h (sha256 4c6c6145d49ed35858a832222a3b9a52e973769e7c3fc38c702ab1835ab90151), as formerly staged by stage_handoff.py
// Changes from the origin, all mechanical:
//   - one class cEID replaces the renamed per-channel copies cEID1561 and cEID1657
//   - the FreqData arrays became per-instance vectors filled from a runtime table
//   - getrnd() returns AMPS rnd(); the unused getMaxEnergy() stub was removed
//   - per-knot spectrum totals are cached after the tail fit (same order and precision)
//   - freq_flat() accessor added for the occupied-energy limit in Carbon.cpp
// The physics, constants and operation order are unchanged; the frozen
// Hot C nightly references verify the replay byte for byte.

// EIDFrequency.h — match MATLAB EID_model fit rules
#ifndef EIDFREQUENCY_H_
#define EIDFREQUENCY_H_

#include <vector>
#include <algorithm>
#include <random>
#include <array>
#include <cmath>
#include <numeric>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <string>
#include "Tables.h"

class cEID {
private:
    int ThisThread = 0;

    static constexpr size_t N_ALT = 80;
    static constexpr size_t N_SZA = 18;
    static constexpr size_t N_BIN = 200;
    static constexpr size_t FIT_WINDOW = 4;
    static constexpr double H_MAX_KM = 300.0;

    mutable std::vector<size_t> highest_valid_alt_{N_SZA, 0};
    mutable std::vector<size_t> lowest_valid_alt_{N_SZA, 0};
    mutable std::vector<double> decay_a_{N_SZA, 0.0};
    mutable std::vector<double> decay_b_{N_SZA, 0.0};
    mutable std::vector<char>   fit_ok_{N_SZA, 0};

    // Channel tables: freq_flat_[(altitude*N_SZA + sza)*N_BIN + bin] in s^-1,
    // altitude centres in km, SZA centres in degrees, energies in eV.
    std::vector<float> freq_flat_;
    std::vector<double> alt_centers_km_, sza_centers_deg_;
    std::vector<float> e_centers_, delta_e_, excess_e_;

    size_t flat_index(size_t a, size_t s, size_t b) const noexcept {
        return a * (N_SZA * N_BIN) + s * N_BIN + b;
    }

    std::array<float, N_ALT*N_SZA> totals_{};
    bool totals_ready_ = false;

    float total_freq_at(size_t a, size_t s) const {
        if (a >= N_ALT || s >= N_SZA) return 0.0f;
        if (totals_ready_) return totals_[a*N_SZA+s];
        size_t idx = flat_index(a, s, 0);
        float sum = 0.0f;
        for (size_t b = 0; b < N_BIN; ++b)
            sum += freq_flat_[idx + b];
        return sum;
    }

    float extrapolate_total(double alt_km, size_t s) const {
        if (s >= N_SZA) return 0.0f;
        if (highest_valid_alt_[s] == 0) return 0.0f;
        return static_cast<float>(std::exp(decay_a_[s] * alt_km + decay_b_[s]));
    }

    void scale_tail_from(size_t last, size_t s_src, size_t s_dst) {
        float ref = total_freq_at(last, s_src);
        if (ref <= 0.0f) return;
        size_t src = flat_index(last, s_src, 0);
        for (size_t a = last + 1; a < N_ALT; ++a) {
            double km = alt_centers_km_[a];
            double pred = std::exp(decay_a_[s_dst] * km + decay_b_[s_dst]);
            float scale = static_cast<float>(pred / ref);
            size_t dst = flat_index(a, s_dst, 0);
            for (size_t b = 0; b < N_BIN; ++b)
                freq_flat_[dst + b] = freq_flat_[src + b] * scale;
        }
    }

public:
    // Copy one tabulated channel. The extrapolation model later rewrites
    // freq_flat_ in place, exactly as the compiled table was rewritten.
    explicit cEID(const newMars::Carbon::Table& table)
        : freq_flat_(table.Floats("freq_flat", N_ALT*N_SZA*N_BIN)),
          alt_centers_km_(table.Doubles("alt_centers_km", N_ALT)),
          sza_centers_deg_(table.Doubles("sza_centers_deg", N_SZA)),
          e_centers_(table.Floats("e_centers", N_BIN)),
          delta_e_(table.Floats("delta_e", N_BIN)),
          excess_e_(table.Floats("excess_e", N_BIN)) {
        int flag = 0;
        if (MPI_Initialized(&flag), flag)
            MPI_Comm_rank(MPI_COMM_WORLD, &ThisThread);
    }

    float freq(size_t a, size_t s, size_t b) const {
        return freq_flat_[a * 3600 + s * 200 + b];
    }

    const auto& alt_centers_km() const { return alt_centers_km_; }
    const auto& sza_centers_deg() const { return sza_centers_deg_; }
    const auto& e_centers() const { return e_centers_; }
    const auto& delta_e() const { return delta_e_; }
    const auto& excess_e() const { return excess_e_; }
    const auto& freq_flat() const { return freq_flat_; }

    constexpr size_t n_alt() const { return N_ALT; }
    constexpr size_t n_sza() const { return N_SZA; }
    constexpr size_t n_bin() const { return N_BIN; }

    double getrnd() const { return rnd(); }

    float total_frequency_at_km(double alt_km, size_t sza_idx) const {
        if (sza_idx >= N_SZA) return 0.0f;

        const auto& alt_vec = alt_centers_km_;
        size_t first = lowest_valid_alt_[sza_idx];
        if (first < N_ALT && alt_km < alt_vec[first])
            return 0.0f;

        auto it = std::lower_bound(alt_vec.begin(), alt_vec.end(), alt_km);
        // Return the first tabulated value at the first altitude center.
	// Keep zero below the grid (subject to the lowest-valid-altitude guard).
	if (it == alt_vec.begin())
	    return (alt_km < alt_vec.front()) ? 0.0f : total_freq_at(0, sza_idx);
        if (it == alt_vec.end())
            return extrapolate_total(alt_km, sza_idx);

        size_t i1 = static_cast<size_t>(it - alt_vec.begin());
        size_t i0 = i1 - 1;
        double f = (alt_km - alt_vec[i0]) / (alt_vec[i1] - alt_vec[i0]);
        return static_cast<float>((1.0 - f) * total_freq_at(i0, sza_idx)
                                  + f * total_freq_at(i1, sza_idx));
    }

    float total_frequency(double alt_km, double sza_deg) const {
        const auto& sza_vec = sza_centers_deg_;
        auto sza_it = std::lower_bound(sza_vec.begin(), sza_vec.end(), sza_deg);

        size_t s0, s1;
        double fs;
        if (sza_it == sza_vec.begin()) {
            s0 = s1 = 0; fs = 0.0;
        } else if (sza_it == sza_vec.end()) {
            s0 = s1 = N_SZA - 1; fs = 0.0;
        } else {
            s1 = static_cast<size_t>(sza_it - sza_vec.begin());
            s0 = s1 - 1;
            fs = (sza_deg - sza_vec[s0]) / (sza_vec[s1] - sza_vec[s0]);
        }
        float v0 = total_frequency_at_km(alt_km, s0);
        float v1 = total_frequency_at_km(alt_km, s1);
        return static_cast<float>((1.0 - fs) * v0 + fs * v1);
    }

    void PrintFrequencyPlot(size_t alt_idx = 0, size_t sza_idx = 0) const {
        if (ThisThread != 0) return;
        char name[128];
        snprintf(name, sizeof(name), "EIDfrequency.alt%zu_sza%zu.dat", alt_idx, sza_idx);
        FILE* f = fopen(name, "w");
        if (!f) return;
        fprintf(f, "VARIABLES=\"Energy [eV]\",\"Frequency [s^-1 eV^-1]\"\n");
        for (size_t b = 0; b < N_BIN; ++b)
            fprintf(f, "%.10e %.10e\n", e_centers_[b], freq(alt_idx, sza_idx, b));
        fclose(f);
    }

    void printdebug(size_t alt_idx = 0, size_t sza_idx = 0) const {
        if (ThisThread != 0) return;
        char name[128];
        snprintf(name, sizeof(name), "cumulativesum.alt%zu_sza%zu.dat", alt_idx, sza_idx);
        FILE* f = fopen(name, "w");
        if (!f) return;
        double total = 0.0;
        for (size_t b = 0; b < N_BIN; ++b) total += freq(alt_idx, sza_idx, b);
        if (total <= 0.0) { fclose(f); return; }
        double cum = 0.0;
        for (size_t b = 0; b < N_BIN; ++b) {
            cum += freq(alt_idx, sza_idx, b);
            fprintf(f, "%.10e\n", cum / total);
        }
        fclose(f);
    }

    void write_total_freq_0_1000km(const std::string& filename = "total_freq_0_1000km_all_sza.dat") const {
        FILE* f = fopen(filename.c_str(), "w");
        if (!f) return;
        fprintf(f, "# Altitude_km");
        for (size_t s = 0; s < N_SZA; ++s)
            fprintf(f, "\tSZA_%.0f_deg", sza_centers_deg_[s]);
        fprintf(f, "\n");
        for (int i = 0; i <= 500; ++i) {
            double alt_km = i * 2.0;
            fprintf(f, "%.1f", alt_km);
            for (size_t s = 0; s < N_SZA; ++s)
                fprintf(f, "\t%.10e", total_frequency(alt_km, sza_centers_deg_[s]));
            fprintf(f, "\n");
        }
        fclose(f);
    }

    void sample_excess_energy_histogram(size_t alt_idx = 0, size_t sza_idx = 0,
                                        int n_samples = 10000,
                                        const std::string& filename = "") const {
        if (ThisThread != 0) return;
        char name[256];
        if (filename.empty())
            snprintf(name, sizeof(name), "excess_energy_histogram.alt%zu_sza%zu.dat", alt_idx, sza_idx);
        else
            strncpy(name, filename.c_str(), sizeof(name) - 1);
        FILE* f = fopen(name, "w");
        if (!f) return;
        double total_flux = 0.0;
        for (size_t b = 0; b < N_BIN; ++b) total_flux += freq(alt_idx, sza_idx, b);
        if (total_flux <= 0.0) { fclose(f); return; }
        std::vector<double> cdf(N_BIN);
        cdf[0] = freq(alt_idx, sza_idx, 0);
        for (size_t b = 1; b < N_BIN; ++b)
            cdf[b] = cdf[b - 1] + freq(alt_idx, sza_idx, b);
        std::vector<int> histogram(N_BIN, 0);
        for (int i = 0; i < n_samples; ++i) {
            double r = getrnd() * total_flux;
            size_t bin = static_cast<size_t>(std::lower_bound(cdf.begin(), cdf.end(), r) - cdf.begin());
            if (bin >= N_BIN) bin = N_BIN - 1;
            histogram[bin]++;
        }
        for (size_t b = 0; b < N_BIN; ++b)
            fprintf(f, "%.10e  %d  %.10e  %.10e\n",
                    excess_e_[b], histogram[b],
                    static_cast<double>(histogram[b]) / n_samples,
                    freq(alt_idx, sza_idx, b) / total_flux);
        fclose(f);
    }

    void zero_below_lowest_nonzero() {
        lowest_valid_alt_.assign(N_SZA, N_ALT);
        for (size_t s = 0; s < N_SZA; ++s) {
            size_t first = N_ALT;
            for (size_t a = 0; a < N_ALT; ++a) {
                if (total_freq_at(a, s) > 0.0f) { first = a; break; }
            }
            lowest_valid_alt_[s] = first;
            if (first == N_ALT) continue;
            for (size_t a = 0; a < first; ++a) {
                size_t idx = flat_index(a, s, 0);
                std::fill(freq_flat_.begin() + idx,
                          freq_flat_.begin() + idx + N_BIN, 0.0f);
            }
        }
    }

    void build_extrapolation_model() {
        totals_ready_ = false;
        highest_valid_alt_.assign(N_SZA, 0);
        decay_a_.assign(N_SZA, 0.0);
        decay_b_.assign(N_SZA, 0.0);
        fit_ok_.assign(N_SZA, 0);

        zero_below_lowest_nonzero();

        for (size_t s = 0; s < N_SZA; ++s)
            for (size_t a = 0; a < N_ALT; ++a)
                if (total_freq_at(a, s) > 0.0f)
                    highest_valid_alt_[s] = a;

        // local fits; accept only n>=4, a<0, H<=300, finite
        for (size_t s = 0; s < N_SZA; ++s) {
            size_t last = highest_valid_alt_[s];
            if (last == 0) continue;

            size_t start = (last + 1 > FIT_WINDOW) ? last + 1 - FIT_WINDOW : 0;
            std::vector<double> x, y;
            for (size_t a = start; a <= last; ++a) {
                float tot = total_freq_at(a, s);
                if (tot <= 0.0f) continue;
                x.push_back(alt_centers_km_[a]);
                y.push_back(std::log(static_cast<double>(tot)));
            }
            if (x.size() < FIT_WINDOW) continue;

            double sx = 0, sy = 0, sxy = 0, sx2 = 0;
            for (size_t i = 0; i < x.size(); ++i) {
                sx += x[i]; sy += y[i];
                sxy += x[i] * y[i]; sx2 += x[i] * x[i];
            }
            double n = static_cast<double>(x.size());
            double denom = n * sx2 - sx * sx;
            if (std::abs(denom) < 1e-12) continue;

            double a = (n * sxy - sx * sy) / denom;
            double b = (sy * sx2 - sx * sxy) / denom;
            if (!std::isfinite(a) || !std::isfinite(b) || a >= 0.0) continue;
            double H = -1.0 / a;
            if (!std::isfinite(H) || H > H_MAX_KM) continue;

            decay_a_[s] = a;
            decay_b_[s] = b;
            fit_ok_[s] = 1;
        }

        std::vector<double> good_a;
        for (size_t s = 0; s < N_SZA; ++s)
            if (fit_ok_[s]) good_a.push_back(decay_a_[s]);

        double a_med = -1.0 / H_MAX_KM;
        if (!good_a.empty()) {
            std::sort(good_a.begin(), good_a.end());
            a_med = good_a[good_a.size() / 2];
        }

        // empty SZA: copy nearest spectrum
        for (size_t s = 0; s < N_SZA; ++s) {
            if (highest_valid_alt_[s] != 0) continue;
            size_t nearest = N_SZA;
            double min_diff = 1e99;
            for (size_t ss = 0; ss < N_SZA; ++ss) {
                if (highest_valid_alt_[ss] == 0) continue;
                double d = std::abs(sza_centers_deg_[s] - sza_centers_deg_[ss]);
                if (d < min_diff) { min_diff = d; nearest = ss; }
            }
            if (nearest >= N_SZA) continue;
            size_t last = highest_valid_alt_[nearest];
            for (size_t a = 0; a < N_ALT; ++a) {
                size_t src = flat_index(a, nearest, 0);
                size_t dst = flat_index(a, s, 0);
                for (size_t b = 0; b < N_BIN; ++b)
                    freq_flat_[dst + b] = freq_flat_[src + b];
            }
            highest_valid_alt_[s] = last;
            lowest_valid_alt_[s] = lowest_valid_alt_[nearest];
            float ref = total_freq_at(last, s);
            if (ref <= 0.0f) ref = 1e-10f;
            decay_a_[s] = a_med;
            decay_b_[s] = std::log(ref) - a_med * alt_centers_km_[last];
        }

        // has data, failed fit: steal median a, keep own spectrum
        for (size_t s = 0; s < N_SZA; ++s) {
            if (fit_ok_[s] || highest_valid_alt_[s] == 0) continue;
            size_t last = highest_valid_alt_[s];
            float ref = total_freq_at(last, s);
            if (ref <= 0.0f) ref = 1e-10f;
            decay_a_[s] = a_med;
            decay_b_[s] = std::log(ref) - a_med * alt_centers_km_[last];
        }

        // write tails for every SZA that has a last altitude
        for (size_t s = 0; s < N_SZA; ++s) {
            size_t last = highest_valid_alt_[s];
            if (last == 0 || last + 1 >= N_ALT) continue;
            scale_tail_from(last, s, s);
        }
        for (size_t a=0; a<N_ALT; ++a)
            for (size_t s=0; s<N_SZA; ++s)
                totals_[a*N_SZA+s] = total_freq_at(a,s);
        totals_ready_ = true;
    }

    double GetExcessEnergy(double alt_km, double sza_deg) const {
        auto sza_it = std::lower_bound(sza_centers_deg_.begin(),
                                       sza_centers_deg_.end(), sza_deg);
        size_t s = (sza_it == sza_centers_deg_.end())
                       ? N_SZA - 1
                       : static_cast<size_t>(sza_it - sza_centers_deg_.begin());
        if (s > 0 && (sza_deg - sza_centers_deg_[s - 1]) <
                         (sza_centers_deg_[s] - sza_deg))
            --s;

        auto alt_it = std::lower_bound(alt_centers_km_.begin(),
                                       alt_centers_km_.end(), alt_km);
        size_t a = (alt_it == alt_centers_km_.end())
                       ? N_ALT - 1
                       : static_cast<size_t>(alt_it - alt_centers_km_.begin());
        if (a > 0 && (alt_km - alt_centers_km_[a - 1]) <
                         (alt_centers_km_[a] - alt_km))
            --a;

        if (lowest_valid_alt_[s] < N_ALT &&
            alt_centers_km_[a] < alt_centers_km_[lowest_valid_alt_[s]])
            return 0.0;

        size_t idx = flat_index(a, s, 0);
        const float* spec = &freq_flat_[idx];
        double total = 0.0;
        for (size_t b = 0; b < N_BIN; ++b) total += spec[b];
        if (total <= 0.0) return 0.0;

        std::vector<double> cdf(N_BIN);
        cdf[0] = spec[0];
        for (size_t b = 1; b < N_BIN; ++b) cdf[b] = cdf[b - 1] + spec[b];

        double r = getrnd() * total;
        size_t bin = static_cast<size_t>(std::lower_bound(cdf.begin(), cdf.end(), r) - cdf.begin());
        if (bin >= N_BIN) bin = N_BIN - 1;

        double excess_eV = excess_e_[bin];
        return excess_eV * 1.60217662e-19;
    }
};

#endif
