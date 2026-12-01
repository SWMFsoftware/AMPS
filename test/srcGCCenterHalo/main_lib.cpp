#include "pic.h"
#include "Exosphere.h"

// Link-only hooks for this fixture. It uses no exosphere or SPICE model.
double Exosphere::OrbitalMotion::GetTAA(SpiceDouble) { return 0.0; }
int Exosphere::ColumnIntegral::GetVariableList(char*) { return 0; }
void Exosphere::ColumnIntegral::ProcessColumnIntegrationVector(double*, int) {}
double Exosphere::GetSurfaceTemperature(double, double*) { return 0.0; }
char Exosphere::SO_FRAME[_MAX_STRING_LENGTH_PIC_] = "none";
char Exosphere::IAU_FRAME[_MAX_STRING_LENGTH_PIC_] = "none";
char Exosphere::ObjectName[_MAX_STRING_LENGTH_PIC_] = "none";
void Exosphere::ColumnIntegral::CoulumnDensityIntegrant(
    double*, int, double*, cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>*) {}
double Exosphere::SurfaceInteraction::StickingProbability(int, double&, double) { return 0.0; }

const double DomainLength[3]{8.0, 8.0, 8.0}, DomainCenterOffset[3]{0.0, 0.0, 0.0};
