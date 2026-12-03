// Included by production_smoke.h with its common mesh and marker helpers.
void RunSharedStorage(FILE* output, int electron) {
  if (periodic || (PIC::nTotalThreads!=1 && PIC::nTotalThreads!=2 && PIC::nTotalThreads!=4))
    Fail("GCV-02 case S requires bounded topology and one, two or four ranks");

  // Each quarter-cell site represents the same particle count. In the
  // fixture axes, mu=mu_ref (1+sin(2*pi*x/L)*cos(2*pi*y/L)/2), B=B_ref e_z,
  // E=0 and v_parallel=0. Therefore the only velocity-current term is the
  // grad-B drift from rounding in the interpolation of a constant B.
  std::vector<LocalMarker> markers;
  const double wave_number=2.0*std::acos(-1.0)/side;
  for (int k=0;k<2*side;++k) for (int j=0;j<2*side;++j) for (int i=0;i<2*side;++i) {
    double xyz[3]{0.25+0.5*i,0.25+0.5*j,0.25+0.5*k};
    const int id=i+2*side*(j+2*side*k);
    const double mu=0.125*(1.0+0.5*std::sin(wave_number*xyz[2])*std::cos(wave_number*xyz[1]));
    AddProductionMarker(output,markers,id,xyz,electron,mu,0.5);
  }

  // Read the production deposits and diagnostic curl after the shared
  // corner reduction. Keep the per-block view of each corner alongside a
  // rank-local object ID. Equal physical coordinates alone cannot tell
  // whether two blocks share an object or use separately reduced copies.
  Solver::UpdateJMassMatrix();
  DumpProductionFields(output);
  std::unordered_map<const PIC::Mesh::cDataCornerNode*,std::size_t> object_ids;
  for (unsigned int b=0;b<PIC::DomainBlockDecomposition::nLocalBlocks;++b) {
    const auto* node=PIC::DomainBlockDecomposition::BlockTable[b];
    if (!Physical(node)) continue;
    const auto origin=Origin(node);
    for (int k=0;k<=block_side;++k) for (int j=0;j<=block_side;++j) for (int i=0;i<=block_side;++i) {
      const auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
      const auto id=object_ids.emplace(corner,object_ids.size()).first->second;
      std::fprintf(output,"S %d %d %d %d %d %d %d %zu\n",origin[0],origin[1],origin[2],
          origin[0]+i,origin[1]+j,origin[2]+k,PIC::ThisThread,id);
    }
  }
  DumpCurrentRhs(output);
}
