// Case B's nonzero I3 comparison is a virtual work test on all wall
// orientations. Keep the original uniform-field magnetization deposit
// while changing the trial field in the separate older magnetic buffer.
void RunFoldedWork(FILE* output, int electron) {
  if (periodic) Fail("folded work requires a bounded S2 build");
  std::vector<LocalMarker> markers;
  for (int id=0;id<8;++id) {
    double position[3];
    for (int d=0;d<3;++d) position[d]=(id & (1<<d)) ? side-0.25 : 0.25;
    AddProductionMarker(output,markers,id,position,electron,0.125,0.5);
  }
  Solver::UpdateJMassMatrix();

  // Divide grid work by the represented marker moment and trial field.
  // For one Cartesian wall dimension, the raw S2 weights at h/4 are
  // (9,22,1)/32. D25 folds the exterior term into the nearest real
  // centre, so a trial mask on that layer gathers 31/32 from a matching
  // marker. Products of these independent factors give the wall-edge
  // and vertex coefficients, for every sign combination.
  const double mu=0.125*MomentReference();
  const double weight=std::ldexp(1.0,60);
  const double represented_mu=mu*weight*Solver::Units::MuToGaussian(Solver::Units::ActiveParticleUnits());
  const double h=Solver::length_conv;  // one code length in solver units
  const double volume=h*h*h;
  for (int iz=-1;iz<=1;++iz) for (int iy=-1;iy<=1;++iy) for (int ix=-1;ix<=1;++ix) {
    const Index faces{ix,iy,iz};
    if (faces==Index{0,0,0}) continue;
    const int trial=(ix+1)+3*(iy+1)+9*(iz+1);
    double grid=0.0;
    VisitWorkingSet([&](const Index& origin,const Index& cell,Center* centre) {
      bool selected=true,owned=true;
      for (int d=0;d<3;++d) {
        if (faces[d]) selected=selected && cell[d]==(faces[d]<0 ? 0 : side-1);
        owned=owned && cell[d]>=origin[d] && cell[d]<origin[d]+block_side;
      }
      auto* trial_field=Magnetic(centre,Solver::PrevBOffset);
      std::fill_n(trial_field,3,0.0);
      if (selected) trial_field[2]=FieldReference();
      if (selected && owned) grid-=Magnetization::MomentSlot(centre)[2]*volume/represented_mu;
    });
    for (auto& marker:markers) {
      double gathered[3],derivative[3][3];
      Solver::GetGCMagneticFieldAndGradient(gathered,derivative,marker.x,marker.block,Solver::PrevBOffset);
      std::fprintf(output,"F %d %d %a\n",trial,marker.id,gathered[2]/FieldReference());
    }
    std::fprintf(output,"T %d %a\n",trial,grid);
  }
}
