// PhotonSpectrum.h: photochemical frequency table and excess-energy sampler.
//
// Library code imported from the Hot C handoff (Y. Lee) with D1 approval.
// Origin: srcMars_PDCO/PhotodissociationFrequency.h (sha256 e3e0e5b6cc00b362d80e1ee26896da4612609d6b69704688f841102415b80455)
// Changes from the origin, all mechanical:
//   - removed the unused getrnd(), which seeded std::random_device; sampling uses AMPS rnd()
//   - the spectrum is passed in from a runtime table (Carbon.cpp) instead of a compiled array
// The physics, constants and operation order are unchanged; the frozen
// Hot C nightly references verify the replay byte for byte.


// Generic photochemical reaction-frequency and excess-energy sampler.
// Applicable to PD CO2, PD CO, and dissociative photoionization of CO.
// Input table: {wavelength [nm], integrated bin frequency [s^-1],
//               total available reaction excess energy [eV]}.
// GetExcessEnergy() returns unpartitioned excess energy in J.
// C recoil energy/velocity partitioning is handled separately in Mars.cpp.

#ifndef PHOTODISSOCIATIONFREQUENCY_H_
#define PHOTODISSOCIATIONFREQUENCY_H_


#include <vector>
#include <algorithm>
#include <random>
#include <cstdio>
#include <iostream>
#include <cmath>
#include "specfunc.h"
#include "constants.h"

struct cPhotodissociationFrequency {
  double Wavelength,Frequency,ExcessEnergy;
};

struct cPhotodissociationFrequency_ComparisonKey {
  bool operator () (const cPhotodissociationFrequency& t1, const cPhotodissociationFrequency& t2) const {
    return t1.Wavelength < t2.Wavelength;
  }
};

struct cPhotodissociation_Frequency {
  double Energy,TotalIntegralFrequency;
  int nPoints,nBin;
  std::vector<cPhotodissociationFrequency> data;
};


#define _PHOTODISSOCIATION__nWAVELENGTH_POINTS_DEFAULT_     400
#define _PHOTODISSOCIATION__nCUMULATIVE_DISTRIBUTION_BINS_  400

class cPhotodissociation {
private:
  bool Initialized;
  int nWavelengthPoints,nCumulativeDistributionBins,ThisThread;

  double dWavelength,**cPhotodissociationFrequencyTable,**cosCumulativeDistributionFunctionFrequencyBins;
  double *TotalFrequencyTable,WavelengthMinimumIntegratedValue,maxTotalFrequency;

  std::vector<cPhotodissociation_Frequency> FrequencyData;

public:

  double minWavelength,maxWavelength;

  cPhotodissociation() {
    Initialized=false,ThisThread=0;
    nWavelengthPoints=_PHOTODISSOCIATION__nWAVELENGTH_POINTS_DEFAULT_;
    nCumulativeDistributionBins=_PHOTODISSOCIATION__nCUMULATIVE_DISTRIBUTION_BINS_;
    dWavelength=-1.0,cPhotodissociationFrequencyTable=NULL,cosCumulativeDistributionFunctionFrequencyBins=NULL;
    WavelengthMinimumIntegratedValue=-1.0,minWavelength=-1.0,maxWavelength=-1.0;
  }

  void Set_nWavelengthPoints(int t) {nWavelengthPoints=t;}
  void Set_nCumulativeDistributionBins(int t) {nCumulativeDistributionBins=t;}

// Optional processLabel affects console output only; old two-argument calls still work.
void AddProfile(int nPoints, const cPhotodissociationFrequency *FrequencyProfile,
                const char *processLabel = "Photochemical reaction") {
    cPhotodissociation_Frequency t;
    int mpiInitFlag = 0;
    MPI_Initialized(&mpiInitFlag);
    if (mpiInitFlag) MPI_Comm_rank(MPI_COMM_WORLD, &ThisThread);

    if (Initialized)
        exit(__LINE__, __FILE__, "Error: model already initialized; cannot add profiles");
    if (nPoints <= 0 || FrequencyProfile == NULL)
        exit(__LINE__, __FILE__, "Error: empty photochemical frequency profile");

    t.nPoints = 0;
    for (int i=0; i<nPoints; ++i) {
        if (FrequencyProfile[i].Wavelength >= WavelengthMinimumIntegratedValue) {
            t.data.push_back(FrequencyProfile[i]);
            t.data.back().Wavelength *= 1.0e-9;  // nm -> m, internal only
            ++t.nPoints;
        }
    }
    if (t.nPoints == 0)
        exit(__LINE__, __FILE__, "Error: no wavelengths remain in profile");

    std::sort(t.data.begin(), t.data.end(),
              cPhotodissociationFrequency_ComparisonKey());

    if (minWavelength < 0.0 || minWavelength < t.data.front().Wavelength)
        minWavelength = t.data.front().Wavelength;
    if (maxWavelength < 0.0 || maxWavelength > t.data.back().Wavelength)
        maxWavelength = t.data.back().Wavelength;

    if (ThisThread == 0)
        std::cout << processLabel << ": wavelength range="
                  << t.data.front().Wavelength / 1.0e-9 << " to "
                  << t.data.back().Wavelength / 1.0e-9 << " [nm]" << std::endl;
    FrequencyData.push_back(t);
}

  std::vector<double> CumulativeSum(
      const std::vector<cPhotodissociationFrequency>& numbers) {
      if (numbers.empty())
          exit(__LINE__, __FILE__, "Error: empty photochemical frequency table");
      std::vector<double> result(numbers.size());
      double sum = 0.0;
      for (size_t i = 0; i < numbers.size(); ++i) {
          const double w = numbers[i].Frequency;
          if (!std::isfinite(w) || w < 0.0)
              exit(__LINE__, __FILE__, "Error: invalid photochemical frequency weight");
          sum += w;
          result[i] = sum;
      }
      if (!(sum > 0.0) || !std::isfinite(sum))
          exit(__LINE__, __FILE__, "Error: zero or invalid total reaction frequency");
      return result;
  }

// Optional filename prevents different reactions overwriting one another.
// The default is retained for compatibility with old no-argument calls.
void PrintFrequencyPlot(const char *filename = "PDfrequency.profile.dat") {
    if (ThisThread != 0) return;
    FILE *fout = fopen(filename, "w");
    if (fout == NULL) return;
    fprintf(fout, "VARIABLES=\"Wavelength [nm]\", "
                  "\"Bin-integrated frequency [s^-1]\", "
                  "\"Excess Energy [eV]\"\n");

    for (size_t i = 0; i < FrequencyData.size(); ++i) {
        for (size_t j = 0; j < FrequencyData[i].data.size(); ++j) {
            const cPhotodissociationFrequency &point = FrequencyData[i].data[j];
            fprintf(fout, "%e %e %e\n", point.Wavelength / 1.0e-9,
                    point.Frequency, point.ExcessEnergy);
        }
    }
    fclose(fout);
}

void printdebug(int nPoints, const cPhotodissociationFrequency *FrequencyProfile,
                const char *filename = "cumulativesum.profile.dat") {
    if (ThisThread != 0) return;
    if (nPoints <= 0 || FrequencyProfile == NULL)
        exit(__LINE__, __FILE__, "Error: empty frequency table");
    std::vector<cPhotodissociationFrequency> profile(
        FrequencyProfile, FrequencyProfile + nPoints);
    std::vector<double> cumSum = CumulativeSum(profile);
    FILE *fout = fopen(filename, "w");
    if (fout == NULL) return;
    for (size_t i = 0; i < cumSum.size(); ++i)
        fprintf(fout, "%e\n", cumSum[i]/cumSum.back());
    fclose(fout);
}

// Maximum excess energy among bins with nonzero reaction frequency.
// Input excess energy: eV
// Return value: J
double getMaxEnergy(int nPoints,const cPhotodissociationFrequency *FrequencyProfile) {

  //  // Check if array is empty
  //  if (nPoints <= 0) {
  //          exit(__LINE__,__FILE__,"Error: array is empty");
  //  }
  //  
  //  // Initialize max with first element
  //  double max = FrequencyProfile[0].ExcessEnergy;
  //  
  //  // Iterate through array to find maximum
  //  for (int i = 1; i < nPoints; i++) {
  //      if (FrequencyProfile[i].ExcessEnergy > max) {
  //          max = FrequencyProfile[i].ExcessEnergy;
  //      }
  //  }
  // //printf("max kineticE: %e\n",max); 
  //  return max*1.60217652E-19;
    
    double maxEnergy = -1.0;

    for (int i = 0; i < nPoints; i++) {
        if (FrequencyProfile[i].Frequency > 0.0 &&
            FrequencyProfile[i].ExcessEnergy > maxEnergy) {

            maxEnergy = FrequencyProfile[i].ExcessEnergy;
        }
    }

    if (maxEnergy < 0.0) {
        exit(__LINE__, __FILE__,
             "Error: no positive-frequency energy bins");
    }

    return maxEnergy * 1.602176634E-19;  // eV -> J
}


// Returns total available reaction excess energy in joules, before recoil
// partitioning in Mars.cpp. The table stores energies in eV.
double GetExcessEnergy(int nPoints,
                       const cPhotodissociationFrequency *FrequencyProfile) {
    if (nPoints <= 0 || FrequencyProfile == NULL)
        exit(__LINE__, __FILE__, "Error: empty photochemical energy table");

    std::vector<cPhotodissociationFrequency> profile(
        FrequencyProfile, FrequencyProfile + nPoints);
    const std::vector<double> cumSum = CumulativeSum(profile);

    const double sample = rnd() * cumSum.back();
    // upper_bound skips zero-probability bins, including when rnd() == 0.
    const size_t idx = std::upper_bound(cumSum.begin(), cumSum.end(), sample)
                       - cumSum.begin();
    if (idx >= profile.size())
        exit(__LINE__, __FILE__, "Error: energy sampler index out of bounds");

    return profile[idx].ExcessEnergy * 1.60217652e-19; // eV -> J
}

};
#endif
