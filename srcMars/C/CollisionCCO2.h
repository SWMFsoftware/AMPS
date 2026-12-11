// CollisionCCO2.h: C-CO2 elastic scattering from the Gacesa data set.
//
// Library code imported from the Hot C handoff (Y. Lee) with D1 approval.
// Origin: srcMars_PDCO/DifferentialCrossSection_C-CO2-Edependent.h (sha256 adb06104858c077283c833ab3ad5da854787865a3757538be12fbbd244dc7ec0)
// Changes from the origin, all mechanical:
//   - none in the code; Carbon.cpp passes the tables from a runtime table to AddProfile()
// The physics, constants and operation order are unchanged; the frozen
// Hot C nightly references verify the replay byte for byte.

//=====================================================
//$Id: DifferentialCrossSection.h,v 1.1 2014/10/27 16:32:03 yunilee Exp $
//=====================================================
//the class definition for the differectial cross section model



#ifndef DIFFERENTIALCROSSSECTION_CCO2_E_H_
#define DIFFERENTIALCROSSSECTION_CCO2_E_H_

#include <string>
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
// [DIAGNOSTICS] Standard-library utilities used by CSV export.

#include "specfunc.h"
#include "constants.h"
//#include "NewCCO2-table_E.h"




struct cDiffCrossSectionAngularProfileCCO2 {
  double ScatteringAngle;
  double DifferentialCrossSection[41];
};

struct cDiffCrossSectionEnergyTableCCO2 {
  double CollisionEnergyData;
};
//extern cDiffCrossSectionEnergyTableCCO2 *tE;

struct cDiffCrossSectionAngularProfile_ComparisonKeyCCO2 {
  bool operator () (const cDiffCrossSectionAngularProfileCCO2& t1, const cDiffCrossSectionAngularProfileCCO2& t2) const {
    return t1.ScatteringAngle < t2.ScatteringAngle;
  }
};

struct CCO2SingleAngularPoint { double ScatteringAngle; double DifferentialCrossSection; };

struct cDiffCrossSection_AngularProfileCCO2 {
  double Energy,TotalIntegralCrossSection;
  int nPoints,nEnergy;
  std::vector<CCO2SingleAngularPoint> data;
};

struct cDiffCrossSection_AngularProfile_ComarisonKeyCCO2 {
  bool operator () (const cDiffCrossSection_AngularProfileCCO2& t1, const cDiffCrossSection_AngularProfileCCO2& t2) const {
    return t1.Energy < t2.Energy;
  }
};

#define _DIFF_CROSS_SECTION_CCO2__nANGULAR_POINTS_DEFAULT_       1801
#define _DIFF_CROSS_SECTION_CCO2__nENERGY_LAYERS_DEFAULT_         500
#define _DIFF_CROSS_SECTION_CCO2__nCUMULATIVE_DISTRIBUTION_BINS_  400

class cDiffCrossSection_CCO2 {
private:
  bool Initialized;
  int nAngularPoints,nEnergyLayers,nCumulativeDistributionBins,ThisThread;

  double dLodEnergy,dScatteringAngle;
  std::vector<std::vector<double> > DifferentialCrossSectionTable,cosCumulativeDistributionFunctionScatteringAngleBins;   //DifferentialCrossSectionTable,CumulativeDistributionTable[Energy Level][Scatterting Angle]
  std::vector<double> TotalCrossSectionTable;
  double ScatteringAngleMinimumIntegratedValue,maxTotalCrossSection;
  std::vector<double> TotalIntegralCrossSection;
//  double *TestTI;
  
  std::vector<cDiffCrossSection_AngularProfileCCO2> CrossSectionData;
  // [DIAGNOSTICS] Count of CDF boundaries initialized for each energy layer.
  std::vector<int> DiagnosticCDFBoundaryCount;

public:

  double minEnergy,maxEnergy;
  double minLogEnergy,maxLogEnergy;
  double minScatteringAngle,maxScatteringAngle;

  cDiffCrossSection_CCO2() {
    Initialized=false,ThisThread=0;
    nAngularPoints=_DIFF_CROSS_SECTION_CCO2__nANGULAR_POINTS_DEFAULT_;
    nEnergyLayers=_DIFF_CROSS_SECTION_CCO2__nENERGY_LAYERS_DEFAULT_;
    nCumulativeDistributionBins=_DIFF_CROSS_SECTION_CCO2__nCUMULATIVE_DISTRIBUTION_BINS_;
    minEnergy=-1.0,maxEnergy=-1.0,minLogEnergy=-1.0,maxLogEnergy=-1.0;
    dLodEnergy=-1.0,dScatteringAngle=-1.0;
    ScatteringAngleMinimumIntegratedValue=-1.0,minScatteringAngle=-1.0,maxScatteringAngle=-1.0,maxTotalCrossSection=-1.0;
  }

  void Set_nAngularPoints(int t) {nAngularPoints=t;}
  void Set_nEnergyLayers(int t) {nEnergyLayers=t;}
  void Set_nCumulativeDistributionBins(int t) {nCumulativeDistributionBins=t;}

  void Set_ScatteringAngleMinimumIntegratedValue_Degrees(double t) {
    //determine the number of the processor
    int mpiInitFlag;
    MPI_Initialized(&mpiInitFlag);
    if (mpiInitFlag==true)  MPI_Comm_rank(MPI_COMM_WORLD,&ThisThread);

    if (ThisThread==0) cout << "Diff. Cross Section for C-CO2: set lower limit on the scattering angles: min Scattering Angle=" << t << " degree" << endl;
    ScatteringAngleMinimumIntegratedValue=t;
  }


   //void AddProfile(double Energy,int nPoints,const cDiffCrossSectionAngularProfileCCO2 *CrossSectionProfile) {
//  void AddProfile(int nEnergy,int nPoints,const cDiffCrossSectionAngularProfileCCO2 *CrossSectionProfile) {
  void AddProfile(int nEnergy,const cDiffCrossSectionEnergyTableCCO2 *EnergyTableCCO2,int nPoints,const cDiffCrossSectionAngularProfileCCO2 *CrossSectionProfile) {

    cDiffCrossSection_AngularProfileCCO2 t;

    int i,e;
    //double TotalIntegralCrossSection=0.0;
   // double TotalIntegralCrossSection2=0.0;

 //TestTI=new double [nEnergy]; 
   double test=0.0;

    //determine the number of the processor
    int mpiInitFlag;
    MPI_Initialized(&mpiInitFlag);
    if (mpiInitFlag==true)  MPI_Comm_rank(MPI_COMM_WORLD,&ThisThread);

    //no additional profiles can be added after the cross section model is initalized
    if (Initialized==true) exit(__LINE__,__FILE__,"Error: the model is already initialied, no additional profileds can be added");

    if(nEnergy<1 || nEnergy>41) exit(__LINE__,__FILE__,"Invalid CCO2 energy count");
    for (e=0;e<nEnergy;e++) {
      t.data.clear();
      for (i=0;i<nPoints;i++) if (CrossSectionProfile[i].ScatteringAngle>=ScatteringAngleMinimumIntegratedValue) {
        CCO2SingleAngularPoint point={CrossSectionProfile[i].ScatteringAngle* (Pi/180.0),CrossSectionProfile[i].DifferentialCrossSection[e]};
        // Preserve original arithmetic order for bitwise comparison.
        point.ScatteringAngle=CrossSectionProfile[i].ScatteringAngle; point.ScatteringAngle*=Pi/180.0;
        t.data.push_back(point);
      }
      t.nPoints=(int)t.data.size();
      if(t.nPoints<2) exit(__LINE__,__FILE__,"CCO2 angular cutoff leaves fewer than two points");
      std::sort(t.data.begin(),t.data.end(),[](const CCO2SingleAngularPoint& a,const CCO2SingleAngularPoint& b){return a.ScatteringAngle<b.ScatteringAngle;});

double testICS=0.0;
    //calcualte the total integral cross section
    for (i=0;i<t.nPoints-1;i++) {
      double alfa,a0,a1;

      a0=t.data[i].ScatteringAngle;
      a1=t.data[i+1].ScatteringAngle;
      alfa=log(t.data[i+1].DifferentialCrossSection/t.data[i].DifferentialCrossSection)/(a1-a0);

//      if (alfa>-50000.0) TotalIntegralCrossSection[e]+=2.0*Pi*(exp(alfa*a1)*(alfa*sin(a1)-cos(a1))-exp(alfa*a0)*(alfa*sin(a0)-cos(a0)))/(1.0+alfa*alfa)*t.data[i].DifferentialCrossSection/exp(alfa*a0);
 //     if (alfa>-50000.0) TotalIntegralCrossSection2=2.0*Pi*(exp(alfa*a1)*(alfa*sin(a1)-cos(a1))-exp(alfa*a0)*(alfa*sin(a0)-cos(a0)))/(1.0+alfa*alfa)*t.data[i].DifferentialCrossSection/exp(alfa*a0);
      if (alfa>-50000.0) testICS+=2.0*Pi*(exp(alfa*a1)*(alfa*sin(a1)-cos(a1))-exp(alfa*a0)*(alfa*sin(a0)-cos(a0)))/(1.0+alfa*alfa)*t.data[i].DifferentialCrossSection/exp(alfa*a0);

      test+=2.0*Pi*0.5*(t.data[i+1].DifferentialCrossSection*sin(a1)+t.data[i].DifferentialCrossSection*sin(a0))*(a1-a0);


//if (ThisThread==0)  {std::cout<<t.data[i].ScatteringAngle<<","<<t.data[i].DifferentialCrossSection<<","<<TotalIntegralCrossSection2<<std::endl;}
     }
   


    t.Energy=EnergyTableCCO2[e].CollisionEnergyData;
    //t.TotalIntegralCrossSection=TotalIntegralCrossSection[e];
    t.TotalIntegralCrossSection=testICS;
    CrossSectionData.push_back(t);

    if ((minEnergy<0.0)||(minEnergy>EnergyTableCCO2[e].CollisionEnergyData)) minEnergy=EnergyTableCCO2[e].CollisionEnergyData;
    if (maxEnergy<EnergyTableCCO2[e].CollisionEnergyData) maxEnergy=EnergyTableCCO2[e].CollisionEnergyData;

    //find the minimum and maximum values of the scattering angle that present in ALL data sets
    if ((minScatteringAngle<0.0)||(minScatteringAngle<t.data[0].ScatteringAngle)) minScatteringAngle=t.data[0].ScatteringAngle;
    if ((maxScatteringAngle<0.0)||(maxScatteringAngle>t.data[t.nPoints-1].ScatteringAngle)) maxScatteringAngle=t.data[t.nPoints-1].ScatteringAngle;

    if (ThisThread==0) std::cout << "Diff. Cross Section for C-CO2: Collision Energy=" << t.Energy*eV2J << "[J] (" << t.Energy << "[eV]), Total Collision Cross Section for C-CO2=" << t.TotalIntegralCrossSection <<
        ", Applied range of scattering angles=" << t.data[0].ScatteringAngle/Pi*180.0 << " to " << t.data[t.nPoints-1].ScatteringAngle/Pi*180.0 << " [degrees]" << std::endl;
  
//if (ThisThread==0) for(i=0;i<t.nPoints-1;i++) {std::cout<<t.data[i].DifferentialCrossSection<<std::endl;}
  }

}

  void InitInternalTable() {
    int iEnergyLayer,iScatteringAnglePoint,l0,l1,il0,il1,i;
    double E,ScattertingAngle,CrossSectionL0,CrossSectionL1,alfa;
    
    //the model cannnot be re-initialized
    if (Initialized==true) exit(__LINE__,__FILE__,"Error: the model is already initialied");
    Initialized=true;

    if (ThisThread==0) {
      cout << "Scattering Angle Limit for C-CO2: " << minScatteringAngle/Pi*180.0 << " to " <<  maxScatteringAngle/Pi*180.0 << "[degrees]" << endl;
    }

    if (CrossSectionData.size()==0) exit(__LINE__,__FILE__,"Error: not differential cross section profile present");

    //If only one prifile for the collision crossection is added to the model => limit the number of the nEnergyLayers to 2: this will be the minimum number of the layers that is consistent with the rest of the differential cross section model
    if (CrossSectionData.size()==1) {
      nEnergyLayers=2;
    }

    if (CrossSectionData.size()>1 && nEnergyLayers<2) {
      exit(__LINE__,__FILE__,"At least two energy layers required");
    }


    std::sort(CrossSectionData.begin(),CrossSectionData.end(),cDiffCrossSection_AngularProfile_ComarisonKeyCCO2());

    minLogEnergy=log(minEnergy);
    maxLogEnergy=log(maxEnergy);
    dLodEnergy=(maxLogEnergy-minLogEnergy)/(nEnergyLayers-1);
    dScatteringAngle=(maxScatteringAngle-minScatteringAngle)/(nAngularPoints-1);

    DifferentialCrossSectionTable.assign(nEnergyLayers,std::vector<double>(nAngularPoints));
    cosCumulativeDistributionFunctionScatteringAngleBins.assign(nEnergyLayers,std::vector<double>(nCumulativeDistributionBins+1));
    DiagnosticCDFBoundaryCount.assign(nEnergyLayers,0);
    TotalCrossSectionTable.assign(nEnergyLayers,0.0);
    TotalIntegralCrossSection.assign(nEnergyLayers,0.0);

    //initialize the cross section table
    for (iEnergyLayer=0;iEnergyLayer<nEnergyLayers;iEnergyLayer++) {
      E=minEnergy*exp(dLodEnergy*iEnergyLayer);
      il0=1,il1=1;

      // [FIX 1] Bracket E using the sorted input energies (lower index l0).
      // Previously, the <=E test immediately selected l0=0 for nearly every E.
      for (l0=0;l0+1<(int)CrossSectionData.size();l0++)
        if (E<CrossSectionData[l0+1].Energy) break;

      if (l0>=(int)CrossSectionData.size()) l0=CrossSectionData.size()-1;
      l1=l0+1;
      if (l1>=(int)CrossSectionData.size()) l1=l0;

      for (iScatteringAnglePoint=0;iScatteringAnglePoint<nAngularPoints;iScatteringAnglePoint++) {
        ScattertingAngle=minScatteringAngle+iScatteringAnglePoint*dScatteringAngle;

        //find the value of the dufferential cross section at each energy levels used for the interpolation
        //the energy level L0
        for (;il0<CrossSectionData[l0].nPoints;il0++) if (ScattertingAngle<=CrossSectionData[l0].data[il0].ScatteringAngle) break;
        // [FIX 3] Protect final angular node against roundoff.
        il0=std::min(il0,CrossSectionData[l0].nPoints-1);
        alfa=log(CrossSectionData[l0].data[il0].DifferentialCrossSection/CrossSectionData[l0].data[il0-1].DifferentialCrossSection)/(CrossSectionData[l0].data[il0].ScatteringAngle-CrossSectionData[l0].data[il0-1].ScatteringAngle);
        // [FIX 2] Apply the angular interpolation slope to L0, as done for L1.
        // Previously, L0 used the value at the preceding input angle unchanged.
        CrossSectionL0=(alfa>-50000.0) ? CrossSectionData[l0].data[il0-1].DifferentialCrossSection*exp(alfa*(ScattertingAngle-CrossSectionData[l0].data[il0-1].ScatteringAngle)) : CrossSectionData[l0].data[il0-1].DifferentialCrossSection;

        //the energy level L1
        for (;il1<CrossSectionData[l1].nPoints;il1++) if (ScattertingAngle<=CrossSectionData[l1].data[il1].ScatteringAngle) break;
        il1=std::min(il1,CrossSectionData[l1].nPoints-1);
        alfa=log(CrossSectionData[l1].data[il1].DifferentialCrossSection/CrossSectionData[l1].data[il1-1].DifferentialCrossSection)/(CrossSectionData[l1].data[il1].ScatteringAngle-CrossSectionData[l1].data[il1-1].ScatteringAngle);
        CrossSectionL1=(alfa>-50000.0) ? CrossSectionData[l1].data[il1-1].DifferentialCrossSection*exp(alfa*(ScattertingAngle-CrossSectionData[l1].data[il1-1].ScatteringAngle)) : CrossSectionData[l1].data[il1-1].DifferentialCrossSection;

        //interpolate the cross section value over the energy
        if (l0!=l1) {
          DifferentialCrossSectionTable[iEnergyLayer][iScatteringAnglePoint]=CrossSectionL0*exp(log(CrossSectionL1/CrossSectionL0)/log(CrossSectionData[l1].Energy/CrossSectionData[l0].Energy)*
            log(E/CrossSectionData[l0].Energy));
        } else DifferentialCrossSectionTable[iEnergyLayer][iScatteringAnglePoint]=CrossSectionL0;

      }

      //get the total collision integral for the current energy level
      //for (i=0,TotalIntegralCrossSection=0.0;i<nAngularPoints-1;i++) {
double TestTI=0.0;
      for (i=0;i<nAngularPoints-1;i++) {
        double a0,a1;

        a0=minScatteringAngle+i*dScatteringAngle;
        a1=minScatteringAngle+(i+1)*dScatteringAngle;
        alfa=log(DifferentialCrossSectionTable[iEnergyLayer][i+1]/DifferentialCrossSectionTable[iEnergyLayer][i])/(a1-a0);

      //  if (alfa>-50000.0) TotalIntegralCrossSection[iEnergyLayer]+=2.0*Pi*(exp(alfa*a1)*(alfa*sin(a1)-cos(a1))-exp(alfa*a0)*(alfa*sin(a0)-cos(a0)))/(1.0+alfa*alfa)*DifferentialCrossSectionTable[iEnergyLayer][i]/exp(alfa*a0);
        if (alfa>-50000.0) TestTI+=2.0*Pi*(exp(alfa*a1)*(alfa*sin(a1)-cos(a1))-exp(alfa*a0)*(alfa*sin(a0)-cos(a0)))/(1.0+alfa*alfa)*DifferentialCrossSectionTable[iEnergyLayer][i]/exp(alfa*a0);
    }
TotalIntegralCrossSection[iEnergyLayer]=TestTI;
      TotalCrossSectionTable[iEnergyLayer]=TotalIntegralCrossSection[iEnergyLayer];
      if (maxTotalCrossSection<TotalIntegralCrossSection[iEnergyLayer]) maxTotalCrossSection=TotalIntegralCrossSection[iEnergyLayer];
      
      //calculate the cumulative distrivution function
      double dCumulativeDistribution,CumulativeDistribution=0.0;
      int iCummulativeDistributionIntervalFilled=0;
      double a0,a1,aHalf;
      int SearchSegment=1;
      double CumulativeDistributionBinIntegralFraction=TotalIntegralCrossSection[iEnergyLayer]/nCumulativeDistributionBins;
      // int testi;

      // [DIAGNOSTICS] Boundary zero is written by the loop initializer below.
      DiagnosticCDFBoundaryCount[iEnergyLayer]=1;
      for (i=0,a0=minScatteringAngle,cosCumulativeDistributionFunctionScatteringAngleBins[iEnergyLayer][0]=cos(minScatteringAngle);i<nAngularPoints-1;i++) {
        a1=minScatteringAngle+(i+1)*dScatteringAngle;
        SearchSegment=1;

        alfa=log(DifferentialCrossSectionTable[iEnergyLayer][i+1]/DifferentialCrossSectionTable[iEnergyLayer][i])/dScatteringAngle;

        dCumulativeDistribution=(alfa>-50000.0) ? 2.0*Pi*(exp(alfa*a1)*(alfa*sin(a1)-cos(a1))-exp(alfa*a0)*(alfa*sin(a0)-cos(a0)))/(1.0+alfa*alfa)*DifferentialCrossSectionTable[iEnergyLayer][i]/exp(alfa*(minScatteringAngle+i*dScatteringAngle)) : 0.0;

        if ((CumulativeDistribution+dCumulativeDistribution)>CumulativeDistributionBinIntegralFraction*(iCummulativeDistributionIntervalFilled+1.0)) {

          for (int nTry=0;(nTry<10)||((CumulativeDistribution+dCumulativeDistribution)>=CumulativeDistributionBinIntegralFraction*(iCummulativeDistributionIntervalFilled+2.0));nTry++) {
            aHalf=0.5*(a0+a1);
            dCumulativeDistribution=(alfa>-50000.0) ? 2.0*Pi*(exp(alfa*aHalf)*(alfa*sin(aHalf)-cos(aHalf))-exp(alfa*a0)*(alfa*sin(a0)-cos(a0)))/(1.0+alfa*alfa)*DifferentialCrossSectionTable[iEnergyLayer][i]/exp(alfa*(minScatteringAngle+i*dScatteringAngle)) : 0.0;

            if ((CumulativeDistribution+dCumulativeDistribution)>CumulativeDistributionBinIntegralFraction*(iCummulativeDistributionIntervalFilled+1.0)) {
              a1=aHalf;
              SearchSegment=0;
              // ++testi
//	cout << CumulativeDistribution << "," << dCumulativeDistribution << "," <<CumulativeDistributionBinIntegralFraction << "," <<iCummulativeDistributionIntervalFilled << "\n";
//cout <<"diffCScheck:"<< DifferentialCrossSectionTable[iEnergyLayer][i] <<"\n";
            }
            else {
              CumulativeDistribution+=dCumulativeDistribution;
              a0=aHalf;
	//cout << CumulativeDistribution << "," << dCumulativeDistribution << "," <<CumulativeDistributionBinIntegralFraction << "," <<iCummulativeDistributionIntervalFilled << "\n";
//cout <<"diffCScheck:"<< DifferentialCrossSectionTable[iEnergyLayer][i] <<"\n";
            }
          }

          if (alfa>-50000.0) CumulativeDistribution+=2.0*Pi*(exp(alfa*a1)*(alfa*sin(a1)-cos(a1))-exp(alfa*a0)*(alfa*sin(a0)-cos(a0)))/(1.0+alfa*alfa)*DifferentialCrossSectionTable[iEnergyLayer][i]/exp(alfa*(minScatteringAngle+i*dScatteringAngle));
          // [FIX 4] Check before writing.
          if (iCummulativeDistributionIntervalFilled>=nCumulativeDistributionBins) exit(__LINE__,__FILE__,"CDF boundary overflow");
          cosCumulativeDistributionFunctionScatteringAngleBins[iEnergyLayer][++iCummulativeDistributionIntervalFilled]=cos(a1);
          // [DIAGNOSTICS] Boundary 0 was initialized at loop start.
          if (iCummulativeDistributionIntervalFilled<=nCumulativeDistributionBins)
            DiagnosticCDFBoundaryCount[iEnergyLayer]=iCummulativeDistributionIntervalFilled+1;

          if (iCummulativeDistributionIntervalFilled>nCumulativeDistributionBins) exit(__LINE__,__FILE__,"Error: iCummulativeDistributionIntervalFilled is out of range");

//cout <<"check0:"<<CumulativeDistribution<<","<<dCumulativeDistribution<<"\n";
          a0=a1;
          if (SearchSegment==0) --i;
          continue;
        }
        else {
          CumulativeDistribution+=dCumulativeDistribution;
          a0=a1;
//cout <<"check:"<<CumulativeDistribution<<","<<dCumulativeDistribution<<"\n";
//          cosCumulativeDistributionFunctionScatteringAngleBins[iEnergyLayer][++iCummulativeDistributionIntervalFilled]=cos(a1);
//++iCummulativeDistributionIntervalFilled;
        }

      }

   //      if (ThisThread==0) {
//for (i=0;i<iCummulativeDistributionIntervalFilled-1;i++) {
//cout <<"diffCScheck:"<< iCummulativeDistributionIntervalFilled<<","<<cosCumulativeDistributionFunctionScatteringAngleBins[iEnergyLayer][iCummulativeDistributionIntervalFilled] <<"\n";
/*if (iCummulativeDistributionIntervalFilled<399) {        
cout <<"diffCScheck:"<<nCumulativeDistributionBins<<","<< iCummulativeDistributionIntervalFilled<<","<<iEnergyLayer<<","<<cosCumulativeDistributionFunctionScatteringAngleBins[iEnergyLayer][iCummulativeDistributionIntervalFilled] <<"\n";
}
}
}*/
//if (ThisThread==0) {
      if (iCummulativeDistributionIntervalFilled<nCumulativeDistributionBins-1) {
/*if (iCummulativeDistributionIntervalFilled==0) {
for (i=0;i<iCummulativeDistributionIntervalFilled-1;i++) {
cout << "diffcheck:"<<cosCumulativeDistributionFunctionScatteringAngleBins[iEnergyLayer][i]<<"\n";
//cout << "diffCheck:"<<iEnergyLayer<<","<< iCummulativeDistributionIntervalFilled<<","<<nCumulativeDistributionBins<<"\n"; 
  }
}*/
    // if (ThisThread==0) {
/*for (i=0;i<iCummulativeDistributionIntervalFilled-1;i++) {
cout <<"diffCScheck:"<<nCumulativeDistributionBins<<","<< iCummulativeDistributionIntervalFilled<<","<<iEnergyLayer<<","<<cosCumulativeDistributionFunctionScatteringAngleBins[iEnergyLayer][iCummulativeDistributionIntervalFilled] <<"\n";
//cout <<"diffCScheck:"<< cosCumulativeDistributionFunctionScatteringAngleBins[iEnergyLayer][i] <<"\n";
}*/
//}
/*for (i=0;i<nAngularPoints-1;i++) { 
if (iEnergyLayer==2) {
cout <<"diffCScheck2:"<< DifferentialCrossSectionTable[iEnergyLayer][i] <<"\n";}
}

      cout << "diffcheck2.5:"<<CumulativeDistribution << endl;

for (i=0;i<iCummulativeDistributionIntervalFilled-1;i++) {
cout <<"diffCScheck3:"<<nCumulativeDistributionBins<<","<< iCummulativeDistributionIntervalFilled<<","<<iEnergyLayer<<","<<cosCumulativeDistributionFunctionScatteringAngleBins[iEnergyLayer][iCummulativeDistributionIntervalFilled] <<"\n";
}*/
exit(__LINE__,__FILE__,"Error: something wrong in the integration of the cumulative distrtibution function");
}
      // [FIX 5] The final quantile is exactly the upper angular endpoint.
      cosCumulativeDistributionFunctionScatteringAngleBins[iEnergyLayer][nCumulativeDistributionBins]=cos(maxScatteringAngle);
      DiagnosticCDFBoundaryCount[iEnergyLayer]=nCumulativeDistributionBins+1;
//}
  //    cout << CumulativeDistribution << endl;
//if (ThisThread==0) {
//for (i=0;i<nCumulativeDistributionBins-1;i++){
//cout<<cosCumulativeDistributionFunctionScatteringAngleBins[iEnergyLayer][i]<<"\n";
//}
//}
    }
 }

  void PrintCrossSectionPlot() {
    int i,j;
    FILE *fout;
    char str[10000];

    if (ThisThread!=0) return;

    //print original data sets
    for (i=0;i<(int)CrossSectionData.size();i++) {
      sprintf(str,"DiffCrossSectionforC-CO2.profile=%i.E=%e[J].E=%e[eV].dat",i,CrossSectionData[i].Energy*eV2J,CrossSectionData[i].Energy);
      fout=fopen(str,"w");
      fprintf(fout,"VARIABLES=\"Scattering Angle [degrees]\", \"Differential Cross Section [raw area/sr]\"");

      for (j=0;j<(int)CrossSectionData[i].data.size();j++) fprintf(fout,"%e %e\n",CrossSectionData[i].data[j].ScatteringAngle/Pi*180.0,CrossSectionData[i].data[j].DifferentialCrossSection);

      fclose(fout);
    }

    //output the interpolated differential cross section
    fout=fopen("DifferentialCrossSectionforC-CO2.dat","w");

    fprintf(fout,"VARIABLES=\"Scattering Angle\"");
    for (i=0;i<nEnergyLayers;i++) fprintf(fout," ,\"Sigma[E=%eV]\"",minEnergy*exp(dLodEnergy*i));
    fprintf(fout,"\n");

    for (i=0;i<nAngularPoints;i++) {
      fprintf(fout,"%e ",(minScatteringAngle+i*dScatteringAngle)/Pi*180.0);

      for (j=0;j<nEnergyLayers;j++) fprintf(fout,"%e ",DifferentialCrossSectionTable[j][i]);
      fprintf(fout,"\n");
    }

    fclose(fout);
//  }

//     //output the cumulative
//     fout=fopen("CumulativeforC-CO2.dat","w");

// //    fprintf(fout,"VARIABLES=\"Scattering Angle\"");
// //    for (i=0;i<nEnergyLayers;i++) fprintf(fout," ,\"Sigma[E=%eV]\"",minEnergy*exp(dLodEnergy*i));
//   //  fprintf(fout,"\n");

//     //for (i=0;i<nAngularPoints;i++) {
//      // fprintf(fout,"%e ",(minScatteringAngle+i*dScatteringAngle)/Pi*180.0);

//       for (j=0;j<nCumulativeDistributionBins;j++) fprintf(fout,"%e \n",cosCumulativeDistributionFunctionScatteringAngleBins[0][j]);
//       fprintf(fout,"\n");
//     //}

//     fclose(fout);
  }

  // [DIAGNOSTICS ONLY] Export internal tables for direct A/B comparison.
  // Call only after InitInternalTable(); no physics tables are modified.
  // prefix examples: "original" or "corrected"; output to current working directory.
  void ExportCCO2DiagnosticCSV(const char* prefix) const {
    if (!Initialized || DifferentialCrossSectionTable.empty() ||
        TotalCrossSectionTable.empty() ||
        cosCumulativeDistributionFunctionScatteringAngleBins.empty()) {
      std::fprintf(stderr,"ERROR: CCO2 diagnostics require initialized tables.\n");
      return;
    }
    if (ThisThread!=0) return;
    const std::string name=(prefix!=NULL && prefix[0]!='\0') ? prefix : "CCO2";
    FILE *ft=std::fopen((name+"_TCS.csv").c_str(),"w");
    FILE *fd=std::fopen((name+"_DCS.csv").c_str(),"w");
    FILE *fc=std::fopen((name+"_CDF.csv").c_str(),"w");
    FILE *fs=std::fopen((name+"_CDF_status.csv").c_str(),"w");
    if (!ft || !fd || !fc || !fs) {
      std::fprintf(stderr,"ERROR: could not open CCO2 diagnostic CSV output.\n");
      if(ft) std::fclose(ft); if(fd) std::fclose(fd);
      if(fc) std::fclose(fc); if(fs) std::fclose(fs);
      return;
    }
    std::fprintf(ft,"layer,Energy_J,Energy_eV,IntegratedTCS_raw\n");
    std::fprintf(fd,"layer,Energy_J,Energy_eV,angle_index,Angle_deg,DCS_raw\n");
    std::fprintf(fc,"layer,Energy_J,Energy_eV,CDF_boundary_index,NominalCDF,Angle_deg,CosAngle_raw,CosRangeValid\n");
    std::fprintf(fs,"layer,Energy_eV,InitializedBoundaries,ExpectedBoundaries,CDFComplete,MonotoneAngle,RangeValid,LastAngle_deg\n");
    for (int k=0;k<nEnergyLayers;k++) {
      const double E=minEnergy*std::exp(dLodEnergy*k);
      std::fprintf(ft,"%d,%.17g,%.17g,%.17g\n",k,E*eV2J,E,TotalCrossSectionTable[k]);
      for(int j=0;j<nAngularPoints;j++) {
        const double theta=minScatteringAngle+j*dScatteringAngle;
        std::fprintf(fd,"%d,%.17g,%.17g,%d,%.17g,%.17g\n",
          k,E*eV2J,E,j,theta*180.0/Pi,DifferentialCrossSectionTable[k][j]);
      }
      int n=(k<(int)DiagnosticCDFBoundaryCount.size()) ? DiagnosticCDFBoundaryCount[k] : 0;
      if (n<0) n=0;
      if (n>nCumulativeDistributionBins+1) n=nCumulativeDistributionBins+1;
      bool monotone=true,rangeValid=true;
      double previous=-1.0, lastAngle=std::numeric_limits<double>::quiet_NaN();
      for (int j=0;j<n;j++) {
        const double c=cosCumulativeDistributionFunctionScatteringAngleBins[k][j];
        const bool valid=std::isfinite(c) && c>=-1.0 && c<=1.0;
        const double theta=valid ? std::acos(c)*180.0/Pi : std::numeric_limits<double>::quiet_NaN();
        if(!valid) rangeValid=false;
        if(valid && j>0 && theta+1e-10<previous) monotone=false;
        if(valid) previous=theta;
        if(j==n-1) lastAngle=theta;
        std::fprintf(fc,"%d,%.17g,%.17g,%d,%.17g,%.17g,%.17g,%d\n",
          k,E*eV2J,E,j,(double)j/nCumulativeDistributionBins,theta,c,valid?1:0);
      }
      std::fprintf(fs,"%d,%.17g,%d,%d,%d,%d,%d,%.17g\n",
        k,E,n,nCumulativeDistributionBins+1,(n==nCumulativeDistributionBins+1)?1:0,
        monotone?1:0,rangeValid?1:0,lastAngle);
    }
    std::fclose(ft);std::fclose(fd);std::fclose(fc);std::fclose(fs);
  }

  //return the total integrate cross section for a particular energy level
  int GetEnergyLayerNumber(double CollisionEnergy) {
    int EnergyLayer;

    if (CollisionEnergy<=minEnergy) EnergyLayer=0;
    else if (CollisionEnergy>=maxEnergy) EnergyLayer=nEnergyLayers-1;
    else EnergyLayer=(int)(log(CollisionEnergy/minEnergy)/dLodEnergy);

    return EnergyLayer;
  }

  double GetTotalCrossSection(double CollisionEnergy) {
    return TotalCrossSectionTable[GetEnergyLayerNumber(CollisionEnergy)];
  }

  double GetRandomScatteringAngle(double CollisionEnergy) {
    int EnergyLayer,CumulativeDistributionBin;
    double cosA0,cosA1;

    EnergyLayer=GetEnergyLayerNumber(CollisionEnergy);
    CumulativeDistributionBin=(int)(rnd()*nCumulativeDistributionBins);

    // [FIX 6] Guard the upper random-number endpoint.
    CumulativeDistributionBin=std::min(CumulativeDistributionBin,nCumulativeDistributionBins-1);

    cosA0=cosCumulativeDistributionFunctionScatteringAngleBins[EnergyLayer][CumulativeDistributionBin];
    cosA1=cosCumulativeDistributionFunctionScatteringAngleBins[EnergyLayer][CumulativeDistributionBin+1];

    return acos(cosA1+rnd()*(cosA0-cosA1));
  }

  double GetMaxTotalCrossSection() {return maxTotalCrossSection;}
};

#endif /* DIFFERENTIALCROSSSECTION_CCO2_E_H_ */
