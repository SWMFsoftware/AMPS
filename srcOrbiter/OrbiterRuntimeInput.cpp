//$Id$
//The runtime input of the Orbiter application (OrbiterRuntimeInput.h)

#include <cerrno>
#include <cmath>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <set>
#include <utility>
#include <vector>

#include "pic.h"
#include "Surface.h"
#include "FacetForces.h"
#include "OrbiterMaterialInput.h"
#include "OrbiterProjectionInput.h"
#include "OrbiterRuntimeInput.h"
#include "PlateScatteringTest.h"
#include "src/general/input/amps_input.h"
#include "src/general/input/amps_input_digest.h"

bool Orbiter::RuntimeInput::Loaded=false;
std::string Orbiter::RuntimeInput::LoadedPath,Orbiter::RuntimeInput::SelectedCase;
std::string Orbiter::RuntimeInput::SelectedWall,Orbiter::RuntimeInput::ResolvedDigest;
int Orbiter::RuntimeInput::nTotalIterations=0;
int Orbiter::RuntimeInput::Seed=0;

namespace {
  namespace In=AMPS::Input;

  struct cValues {
    double Velocity[3],Temperature,NumberDensity[PIC::nTotalSpecies],CharacteristicSpeed;
    long int nIterations;
    int Seed=0;   //run.seed; 0: the key is not given
    bool FacetForcesEnabled=false;
    Orbiter::Materials::Plan MaterialPlan;
    Orbiter::Projection::InputSettings ProjectionSettings;
#if _ORBITER_PLATE_SCATTERING_TEST_ == _PIC_MODE_ON_
    Surface::Beam::Incident beam;
    double wallAngle=45.0;
    int wallSamples=1000000,wallSeed=1729;
#endif
  };

  bool Fail(const In::Assignment &a,const std::string &reason,std::string *error) {
    if (error!=NULL) *error=In::ErrorAt(a.where,reason,a.text).message;
    return false;
  }

  bool ParseNumber(const In::Assignment &a,const std::string &text,double *x,std::string *error) {
    const char *s=text.c_str();
    char *end=NULL;

    errno=0;
    *x=strtod(s,&end);
    while ((end!=NULL)&&((*end==' ')||(*end=='\t'))) end++;

    if ((end==s)||(end==NULL)||(*end!='\0')||(errno==ERANGE)||!std::isfinite(*x)) {
      return Fail(a,"key '"+a.key+"': '"+text+"' is not a finite number",error);
    }

    return true;
  }

  int SpeciesIndex(const std::string &name) {
    for (int s=0;s<PIC::nTotalSpecies;s++) if (name==PIC::MolecularData::GetChemSymbol(s)) return s;
    return -1;
  }

  //the keys of the application block (without the gas-surface interaction block)
  bool ParseApplication(const In::Block &app,bool schema2,cValues *v,const In::Block **gsi,std::string *error) {
    const std::set<std::string> blocks=schema2 ? std::set<std::string>{"upstream","time_step","run","physics","projection"} :
        std::set<std::string>{"upstream","time_step","run","physics"};
    In::Status status=In::RequireOnlyBlocks(app,blocks,"the Orbiter application (srcOrbiter)");
    if (!status.ok()) {if (error!=NULL) *error=status.message; return false;}

    *gsi=NULL;
    In::Block rest=app;
    rest.blocks.clear();

    for (const In::Block &child : app.blocks) {
      if (child.kind=="physics") {
        if (child.name!="gas_surface_interaction" && !(schema2 && child.name=="gas_surface_materials")) {
          const std::string allowed=schema2 ? "gas_surface_interaction or gas_surface_materials" : "gas_surface_interaction";
          if (error!=NULL) *error=In::ErrorAt(child.begin,"block '"+child.Label()+"' is not handled by the Orbiter application (allowed: physics: "+allowed+")").message;
          return false;
        }

        *gsi=&child;
      }
      else if (child.kind!="projection") rest.blocks.push_back(child);
    }

    if (*gsi==NULL) {
      if (error!=NULL) *error=In::ErrorAt(app.begin,"block '"+app.Label()+"' requires the block 'physics: gas_surface_interaction'").message;
      return false;
    }

    status=Orbiter::Projection::ParseInput(app.FindBlock("projection"),&v->ProjectionSettings);
    if (!status.ok()) {if (error!=NULL) *error=status.message; return false;}

    //the keys, with the dotted names of the nested blocks
    std::vector<In::Assignment> items=In::Flatten(rest);
    std::map<std::string,const In::Assignment*> keys;

    for (const In::Assignment &a : items) {
      if (keys.count(a.key)!=0) return Fail(a,"key '"+a.key+"' is given twice",error);
      keys[a.key]=&a;
    }

    std::vector<std::string> required={"schema","upstream.velocity_m_s","upstream.temperature_k","time_step.characteristic_speed_m_s","run.iterations"};
    for (int s=0;s<PIC::nTotalSpecies;s++) required.push_back(std::string("upstream.species.")+PIC::MolecularData::GetChemSymbol(s)+".number_density_m-3");

    for (const std::string &k : required) if (keys.count(k)==0) {
      if (error!=NULL) *error=In::ErrorAt(app.begin,"block '"+app.Label()+"' requires the key '"+k+"'").message;
      return false;
    }

    for (auto &k : keys) {
      bool known=false;

      for (const std::string &r : required) if (r==k.first) known=true;
      if (known) continue;
      // The schema 2 resolver checks this common setting against the MPI communicator.
      if (schema2 && k.first=="run.required_mpi_ranks") continue;
      if (k.first=="run.facet_forces") {
        const auto &a=*k.second;
        if (a.value!="true" && a.value!="false") return Fail(a,"run.facet_forces must be true or false",error);
        v->FacetForcesEnabled=a.value=="true";
#if _ORBITER_PLATE_SCATTERING_TEST_ == _PIC_MODE_ON_
        if (v->FacetForcesEnabled) return Fail(a,"run.facet_forces requires the normal drag sampling run",error);
#endif
        if (v->FacetForcesEnabled && !Orbiter::Sampling::DragCoefficient::SamplingMode) {
          return Fail(a,"run.facet_forces requires CalculateDragCoefficient=on",error);
        }
        continue;
      }

      //run.seed (optional): the seed of the run, an integer in [1, INT_MAX] (OrbiterRuntimeInput.h). It is refused in
      //the builds where it could not do what it says: the plate-scattering test reseeds itself with run.wall_seed, and
      //rnd_seed() of the hybrid mode would give some OpenMP threads of different processes the same stream.
      if (k.first=="run.seed") {
        const auto &a=*k.second;
#if _ORBITER_PLATE_SCATTERING_TEST_ == _PIC_MODE_ON_
        return Fail(a,"run.seed is not used by the plate-scattering test: its seed is run.wall_seed",error);
#elif _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
        return Fail(a,"run.seed is not supported in the hybrid MPI+OpenMP mode: rnd_seed() would give OpenMP threads of "
            "different MPI processes the same seed (OrbiterRuntimeInput.h)",error);
#else
        double x;

        if (ParseNumber(a,a.value,&x,error)==false) return false;
        if ((x<1.0)||(x>(double)INT_MAX)||(x!=floor(x))) return Fail(a,"run.seed must be an integer in [1, 2147483647]",error);
        v->Seed=(int)x;
        continue;
#endif
      }
#if _ORBITER_PLATE_SCATTERING_TEST_ == _PIC_MODE_ON_
      if (k.first=="run.wall_angle_deg" || k.first=="run.wall_samples" || k.first=="run.wall_seed") {
        const auto &a=*k.second;
        double x;
        if (!ParseNumber(a,a.value,&x,error)) return false;
        if (k.first=="run.wall_angle_deg") {
          if (x<0.0 || x>=90.0) return Fail(a,"wall_angle_deg must be in [0,90)",error);
          v->wallAngle=x;
        }
        else {
          if (x<1 || x>INT_MAX || x!=floor(x)) return Fail(a,"expected a positive integer in range",error);
          if (k.first=="run.wall_samples") v->wallSamples=static_cast<int>(x);
          else v->wallSeed=static_cast<int>(x);
        }
        continue;
      }
#endif

      const std::string prefix="upstream.species.";
      if (k.first.compare(0,prefix.size(),prefix)==0) {
        std::string sname=k.first.substr(prefix.size());
        sname=sname.substr(0,sname.find('.'));
        if (SpeciesIndex(sname)<0) return Fail(*k.second,"species '"+sname+"' is not a species of this executable",error);
      }

      return Fail(*k.second,"key '"+k.first+"' is not a key of the Orbiter application",error);
    }

    //the values
    double x;
    const In::Assignment *a;

    a=keys["schema"];
    if (!ParseNumber(*a,a->value,&x,error)) return false;
    if (x!=(schema2 ? 2.0 : 1.0)) return Fail(*a,"use schema = 1 or set schema = 2 in the common application block",error);

    a=keys["upstream.velocity_m_s"];
    {
      std::string text=a->value;
      for (char &c : text) if (c==',') c=' ';

      const char *s=text.c_str();
      char *end=NULL;
      int n=0;

      for (n=0;n<3;n++) {
        errno=0;
        v->Velocity[n]=strtod(s,&end);
        if ((end==s)||(errno==ERANGE)||!std::isfinite(v->Velocity[n])) break;
        s=end;
      }

      while ((*s==' ')||(*s=='\t')) s++;
      if ((n!=3)||(*s!='\0')) return Fail(*a,"key '"+a->key+"': three components (m/s) are required, e.g. '-3000, 0, 0'",error);
      if (v->Velocity[0]*v->Velocity[0]+v->Velocity[1]*v->Velocity[1]+v->Velocity[2]*v->Velocity[2]<=0.0) return Fail(*a,"the upstream velocity must not be zero",error);
    }

    a=keys["upstream.temperature_k"];
    if (ParseNumber(*a,a->value,&v->Temperature,error)==false) return false;
    if (!(v->Temperature>0.0)) return Fail(*a,"the upstream temperature must be > 0 K",error);

    for (int s=0;s<PIC::nTotalSpecies;s++) {
      a=keys[std::string("upstream.species.")+PIC::MolecularData::GetChemSymbol(s)+".number_density_m-3"];
      if (ParseNumber(*a,a->value,v->NumberDensity+s,error)==false) return false;
      if (!(v->NumberDensity[s]>0.0)) return Fail(*a,"the number density must be > 0",error);
    }

    a=keys["time_step.characteristic_speed_m_s"];
    if (ParseNumber(*a,a->value,&v->CharacteristicSpeed,error)==false) return false;
    if (!(v->CharacteristicSpeed>0.0)) return Fail(*a,"the characteristic speed must be > 0",error);

    a=keys["run.iterations"];
    if (ParseNumber(*a,a->value,&x,error)==false) return false;
    if ((x<1.0)||(x>1.0E9)||(x!=floor(x))) return Fail(*a,"the number of iterations must be an integer >= 1",error);
    v->nIterations=(long int)x;

    return true;
  }

  In::Status OnlyKeys(const In::Block &block,const std::set<std::string> &allowed) {
    for (const auto &a : block.assignments) {
      if (allowed.count(a.key)==0) return In::ErrorAt(a.where,
          "key '"+a.key+"' is not allowed in '"+block.Label()+"'",a.text);
    }
    return In::Status::OK();
  }

  In::Status ReadInteger(const In::Block &block,const char *key,int minimum,int *value) {
    const auto *a=block.Find(key);
    if (!a) return In::ErrorAt(block.begin,"block '"+block.Label()+"' requires '"+key+"'");
    std::string error;
    double number;
    if (!ParseNumber(*a,a->value,&number,&error)) return In::Status::Error(error);
    if (number<minimum || number>INT_MAX || number!=std::floor(number)) {
      return In::ErrorAt(a->where,"'"+std::string(key)+"' must be an integer in ["+
          std::to_string(minimum)+", 2147483647]",a->text);
    }
    *value=static_cast<int>(number);
    return In::Status::OK();
  }

  struct cLayout {
    bool Schema2=false;
    int RequiredRanks=0;
    // ResolveCase operates on direct 'case' children. Remap wall children
    // into their own container and keep each wall's full physics block there.
    In::Block Cases,Walls;
  };

  In::Status CheckFlowScope(const In::Block &block,const std::set<std::string> &kinds) {
    const auto status=In::RequireOnlyBlocks(block,kinds,"the schema 2 Orbiter input");
    if (!status.ok()) return status;
    for (const auto &child : block.blocks) {
      if (child.kind!="case" && child.kind!="wall" && !child.name.empty()) {
        return In::ErrorAt(child.begin,"block '"+child.kind+"' must be unnamed");
      }
      if (child.kind=="upstream") {
        auto flowStatus=In::RequireOnlyBlocks(child,{"species"},"the schema 2 upstream block");
        if (!flowStatus.ok()) return flowStatus;
        for (const auto &species : child.blocks) {
          if (species.name.empty() || SpeciesIndex(species.name)<0) {
            return In::ErrorAt(species.begin,"upstream species '"+species.name+"' is not a species of this executable");
          }
          flowStatus=In::RequireOnlyBlocks(species,{},"the schema 2 upstream species block");
          if (!flowStatus.ok()) return flowStatus;
        }
      }
      else if (child.kind=="time_step") {
        const auto timeStatus=In::RequireOnlyBlocks(child,{},"the schema 2 time_step block");
        if (!timeStatus.ok()) return timeStatus;
      }
    }
    return In::Status::OK();
  }

  In::Status PrepareLayout(const In::Block &app,cLayout *layout) {
    const auto *schema=app.Find("schema");
    double number;
    layout->Schema2=schema && ParseNumber(*schema,schema->value,&number,nullptr) && number==2.0;
    layout->Cases=app;
    if (!layout->Schema2) return In::Status::OK();

    auto status=OnlyKeys(app,{"schema"});
    if (!status.ok()) return status;
    const bool fixedFlow=app.FindBlock("case")==nullptr;
    status=CheckFlowScope(app,fixedFlow ? std::set<std::string>{"run","upstream","time_step","wall","projection"} :
        std::set<std::string>{"run","case","wall","projection"});
    if (!status.ok()) return status;
    const auto *commonRun=app.FindBlock("run");
    if (!commonRun) return In::ErrorAt(app.begin,"schema 2 requires a common run block");
    status=OnlyKeys(*commonRun,fixedFlow ? std::set<std::string>{"iterations","required_mpi_ranks","seed","facet_forces"} :
        std::set<std::string>{"iterations","required_mpi_ranks","facet_forces"});
    if (!status.ok()) return status;
    status=In::RequireOnlyBlocks(*commonRun,{},"the schema 2 run block");
    if (!status.ok()) return status;
    status=ReadInteger(*commonRun,"required_mpi_ranks",1,&layout->RequiredRanks);
    if (!status.ok()) return status;

    layout->Cases.blocks.clear();
    layout->Walls.kind="wall_selection";
    layout->Walls.begin=app.begin;
    for (const auto &child : app.blocks) {
      if (child.kind=="case") {
        if (child.name.empty()) return In::ErrorAt(child.begin,"a case block requires a name");
        status=In::RequireNoAssignments(child);
        if (!status.ok()) return status;
        status=CheckFlowScope(child,{"run","upstream","time_step"});
        if (!status.ok()) return status;
        const auto *run=child.FindBlock("run");
        if (!run) return In::ErrorAt(child.begin,"each case requires a run block with its base seed");
        status=OnlyKeys(*run,{"seed"});
        if (!status.ok()) return status;
        status=In::RequireOnlyBlocks(*run,{},"the schema 2 case run block");
        if (!status.ok()) return status;
      }
      if (child.kind=="wall") {
        if (child.name.empty()) return In::ErrorAt(child.begin,"a wall block requires a name");
        status=OnlyKeys(child,{"seed_offset"});
        if (!status.ok()) return status;
        if (child.blocks.size()!=1 || child.blocks.front().kind!="physics" ||
            (child.blocks.front().name!="gas_surface_interaction" && child.blocks.front().name!="gas_surface_materials")) {
          return In::ErrorAt(child.begin,"a wall must contain exactly one complete 'physics: gas_surface_interaction' or 'physics: gas_surface_materials' block");
        }
        if (child.blocks.front().name=="gas_surface_interaction") {
          status=In::RequireOnlyBlocks(child.blocks.front(),{"species"},"the gas-surface interaction input");
          if (!status.ok()) return status;
          for (const auto &species : child.blocks.front().blocks) {
            status=In::RequireOnlyBlocks(species,{},"the gas-surface interaction species block");
            if (!status.ok()) return status;
          }
        }
        layout->Walls.blocks.push_back(child);
        layout->Walls.blocks.back().kind="case";
      }
      else layout->Cases.blocks.push_back(child);
    }
    if (layout->Walls.blocks.empty()) return In::ErrorAt(app.begin,"schema 2 requires at least one named wall block");
    return In::Status::OK();
  }

  In::Status Resolve(const cLayout &layout,const std::string &caseName,const std::string &wallName,In::Block *resolved) {
    if (!layout.Schema2 && !wallName.empty()) {
      return In::ErrorAt(layout.Cases.begin,"-wall requires schema 2. Select a schema 1 wall deck with -i.");
    }
    auto status=In::ResolveCase(layout.Cases,caseName,resolved);
    if (!status.ok() || !layout.Schema2) return status;

    if (wallName.empty()) return In::ErrorAt(layout.Walls.begin,"schema 2 requires -wall NAME");
    if (!layout.Walls.FindBlock("case",wallName)) {
      std::string available;
      for (const auto &wall : layout.Walls.blocks) available+=(available.empty() ? "" : ", ")+wall.name;
      return In::ErrorAt(layout.Walls.begin,"unknown wall '"+wallName+"' (available: "+available+")");
    }
    In::Block wall;
    status=In::ResolveCase(layout.Walls,wallName,&wall);
    if (!status.ok()) return status;

    auto run=std::find_if(resolved->blocks.begin(),resolved->blocks.end(),
        [](const In::Block &b){return b.kind=="run";});
    if (run==resolved->blocks.end()) return In::ErrorAt(resolved->begin,"schema 2 requires a resolved run block");
    int base,offset;
    status=ReadInteger(*run,"seed",1,&base);
    if (status.ok()) status=ReadInteger(wall,"seed_offset",0,&offset);
    if (!status.ok()) return status;
    // Keep each rank's seed in a contiguous interval so a wrapped block
    // cannot silently overlap a different case's interval.
    const auto first=static_cast<std::int64_t>(base)+offset;
    if (first+layout.RequiredRanks-1>INT_MAX) {
      return In::ErrorAt(wall.Find("seed_offset")->where,"resolved rank seed interval exceeds 2147483647");
    }
    for (auto &a : run->assignments) if (a.key=="seed") a.value=std::to_string(first);
    resolved->blocks.push_back(std::move(wall.blocks.front()));
    return In::Status::OK();
  }

  bool ValidateSurface(const In::Block &gsi,cValues *values,std::string *error) {
    if (gsi.name=="gas_surface_materials") {
#if _ORBITER_PLATE_SCATTERING_TEST_ == _PIC_MODE_ON_
      *error=In::ErrorAt(gsi.begin,"facet materials are unavailable in the single-impact plate test").message;
      return false;
#else
      // --check-input and --check-all validate the assignment syntax and
      // coefficients without opening geometry. The production startup
      // verifies coverage against the native triangles' attribute values.
      const auto status=Orbiter::Materials::Parse(gsi,&values->MaterialPlan);
      if (!status.ok()) *error=status.message;
      return status.ok();
#endif
    }
#if _ORBITER_PLATE_SCATTERING_TEST_ == _PIC_MODE_ON_
    values->beam=Orbiter::PlateScatteringTest::ResolveBeam(values->Velocity,values->wallAngle);
    if (!Surface::RuntimeInput::Validate(gsi,error,&values->beam)) return false;
#else
    if (!Surface::RuntimeInput::Validate(gsi,error)) return false;
#endif
    // The adsorption model removes the particles. The application must
    // be compiled with a corresponding source and surface inventory.
    if (_ORBITER_ADSORPTION_MODEL__MODE_==_ORBITER_ADSORPTION_MODEL__MODE__OFF_ &&
        Surface::Model::Code(gsi.Find("model")->value)==Surface::Model::Adsorption) {
      *error=In::ErrorAt(gsi.begin,"the adsorption model is selected, but the executable is compiled without adsorption (_ORBITER_ADSORPTION_MODEL__MODE_)").message;
      return false;
    }
    return true;
  }

  bool Select(const cLayout &layout,const std::string &caseName,const std::string &wallName,
      In::Block *resolved,cValues *values,const In::Block **gsi,std::string *error) {
    const auto status=Resolve(layout,caseName,wallName,resolved);
    if (!status.ok()) *error=status.message;
    else if (ParseApplication(*resolved,layout.Schema2,values,gsi,error) && ValidateSurface(**gsi,values,error)) return true;
    if (layout.Schema2) *error="case '"+caseName+"', wall '"+wallName+"': "+*error;
    return false;
  }

  bool CheckAll(const cLayout &layout,std::string *output,std::string *error) {
    auto cases=layout.Cases.BlocksOfKind("case");
    const In::Block fixed;
    if (cases.empty()) cases.push_back(&fixed);
    std::map<int,std::string> firstSeeds;
    for (const auto *epoch : cases) for (const auto &wall : layout.Walls.blocks) {
      In::Block resolved;
      cValues values;
      const In::Block *gsi;
      if (!Select(layout,epoch->name,wall.name,&resolved,&values,&gsi,error)) return false;
      const std::string name="case '"+epoch->name+"', wall '"+wall.name+"'";
      const auto after=firstSeeds.lower_bound(values.Seed);
      // Compare contiguous intervals using widened arithmetic at INT_MAX.
      if (after!=firstSeeds.end() && static_cast<std::int64_t>(after->first)-values.Seed<layout.RequiredRanks) {
        *error="overlapping rank seed intervals for "+name+" and "+after->second;
        return false;
      }
      if (after!=firstSeeds.begin()) {
        const auto before=std::prev(after);
        if (static_cast<std::int64_t>(values.Seed)-before->first<layout.RequiredRanks) {
          *error="overlapping rank seed intervals for "+name+" and "+before->second;
          return false;
        }
      }
      firstSeeds.emplace_hint(after,values.Seed,name);
    }
    *output="checked "+std::to_string(firstSeeds.size())+" case-wall selections with "+
        std::to_string(static_cast<std::uint64_t>(firstSeeds.size())*layout.RequiredRanks)+" distinct rank seeds\n";
    return true;
  }

  // Report the first failing rank's diagnostic on every rank. This also
  // handles a local I/O failure on a rank other than the one printing stderr.
  bool CollectiveError(const std::string &localError,std::string *error) {
    int rank;
    MPI_Comm_rank(MPI_GLOBAL_COMMUNICATOR,&rank);
    const int localRank=localError.empty() ? INT_MAX : rank;
    int failedRank;
    MPI_Allreduce(&localRank,&failedRank,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
    if (failedRank==INT_MAX) return false;
    std::string reason=localError;
    int length=rank==failedRank ? static_cast<int>(reason.size()) : 0;
    MPI_Bcast(&length,1,MPI_INT,failedRank,MPI_GLOBAL_COMMUNICATOR);
    reason.resize(length);
    MPI_Bcast(reason.data(),length,MPI_CHAR,failedRank,MPI_GLOBAL_COMMUNICATOR);
    if (error) *error="rank "+std::to_string(failedRank)+": "+reason;
    return true;
  }

  bool AgreeOnDigest(std::string digest) {
    std::string rootDigest=digest;
    MPI_Bcast(rootDigest.data(),static_cast<int>(rootDigest.size()),MPI_CHAR,0,MPI_GLOBAL_COMMUNICATOR);
    const int local=digest==rootDigest ? 1 : 0;
    int all;
    MPI_Allreduce(&local,&all,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
    return all==1;
  }
}

bool Orbiter::RuntimeInput::Process(const std::string &path,const std::string &caseName,const std::string &wallName,
    Action action,std::string *output,std::string *error) {
  In::Document document;
  cLayout layout;
  In::Status status=In::ParseFile(path,&document);
  if (status.ok()) status=In::RequireNoAssignments(document.root);
  if (status.ok()) status=In::RequireOnlyBlocks(document.root,{"application"},"the AMPS runtime-input root");
  if (status.ok() && (document.root.blocks.size()!=1 || document.root.blocks.front().name!="orbiter")) {
    status=In::Status::Error(path+": the Orbiter runtime input requires exactly one block '#begin application: orbiter'");
  }
  if (status.ok()) status=PrepareLayout(document.root.blocks.front(),&layout);
  if (CollectiveError(status.message,error)) return false;

  // All ranks must take the same operation, even for an MPMD invocation.
  // Agree on the entire schema 2 deck so listing and exhaustive checking
  // do not accidentally combine results from different case or wall grids.
  const auto invocation=std::to_string(static_cast<int>(action))+'\n'+caseName+'\n'+wallName+'\n';
  const bool fullDeck=layout.Schema2 || action==Action::ListCases || action==Action::ListWalls;
  if (!AgreeOnDigest(AMPS::InputDigest::Sha256Hex(invocation+(fullDeck ? In::ToCanonicalText(document.root) : "")))) {
    if (error) *error="the MPI processes supplied different selections or runtime input decks";
    return false;
  }

  if (action==Action::ListCases || action==Action::ListWalls) {
    if (action==Action::ListWalls && !layout.Schema2) {
      if (error) *error="--list-walls requires schema 2";
      return false;
    }
    const auto &axis=action==Action::ListCases ? layout.Cases : layout.Walls;
    for (const auto *item : axis.BlocksOfKind("case")) *output+=item->name+'\n';
    return true;
  }

  if (layout.Schema2) {
    int size;
    MPI_Comm_size(MPI_GLOBAL_COMMUNICATOR,&size);
    if (size!=layout.RequiredRanks) {
      if (error) *error="required_mpi_ranks = "+std::to_string(layout.RequiredRanks)+
          ", but the running communicator has "+std::to_string(size)+" ranks";
      return false;
    }
  }
  std::string localError;
  if (action==Action::CheckAll) {
    if (!layout.Schema2) {
      if (error) *error="--check-all requires schema 2";
      return false;
    }
    CheckAll(layout,output,&localError);
    return !CollectiveError(localError,error);
  }

  In::Block resolved;
  const In::Block *gsi=nullptr;
  cValues values;
  Select(layout,caseName,wallName,&resolved,&values,&gsi,&localError);
  if (CollectiveError(localError,error)) return false;

  const std::string canonical=In::ToCanonicalText(resolved);
  const std::string digest=AMPS::InputDigest::Sha256Hex(invocation+canonical);
  if (!AgreeOnDigest(digest)) {
    if (error) *error="the MPI processes resolved different runtime inputs";
    return false;
  }
  if (action==Action::CheckInput) {
    *output="#begin application: orbiter\n"+canonical+"#end application\n";
    // A schema 2 receipt contains the fully resolved settings. It records
    // the selected coordinates and rank seed map separately as comments.
    *output+="! case="+caseName+"\n! wall="+wallName+"\n";
    *output+="! resolved_sha256="+AMPS::InputDigest::Sha256Hex(caseName+'\n'+wallName+'\n'+canonical)+'\n';
    if (layout.Schema2) {
      *output+="! rank_seeds=";
      for (int rank=0;rank<layout.RequiredRanks;++rank) {
        *output+=(rank==0 ? "" : ",")+std::to_string(values.Seed+rank);
      }
      *output+='\n';
    }
    return true;
  }
  // The same gas-surface checks passed on all ranks with the same tree
  // before applying the configuration. Nothing has been injected yet.
  const Surface::Beam::Incident *beam=nullptr;
#if _ORBITER_PLATE_SCATTERING_TEST_ == _PIC_MODE_ON_
  beam=&values.beam;
#endif
  if (gsi->name=="gas_surface_interaction") Surface::RuntimeInput::Apply(*gsi,&localError,beam);
  if (CollectiveError(localError,error)) return false;
  Orbiter::Materials::Install(std::move(values.MaterialPlan));
  Orbiter::Projection::ApplyInput(values.ProjectionSettings);
  Orbiter::FacetForces::Enabled=values.FacetForcesEnabled;

  //install the application values
  for (int idim=0;idim<3;idim++) Orbiter::UpstreamBC::Velocity[idim]=values.Velocity[idim];
  Orbiter::UpstreamBC::Temperature=values.Temperature;
  for (int s=0;s<PIC::nTotalSpecies;s++) Orbiter::UpstreamBC::NumberDensity[s]=values.NumberDensity[s];
  Orbiter::CharacteristicSpeed=values.CharacteristicSpeed;
  nTotalIterations=(int)values.nIterations;
  Seed=values.Seed;

#if _ORBITER_PLATE_SCATTERING_TEST_ == _PIC_MODE_ON_
  Orbiter::PlateScatteringTest::SetRunParameters(values.wallAngle,values.wallSamples,values.wallSeed);
#endif
  Loaded=true;
  LoadedPath=path;
  SelectedCase=caseName;
  SelectedWall=wallName;
  ResolvedDigest=layout.Schema2 ? AMPS::InputDigest::Sha256Hex(caseName+'\n'+wallName+'\n'+canonical) : "";
  return true;
}

std::string Orbiter::RuntimeInput::Describe() {
  std::string res;
  char buf[400];

  snprintf(buf,sizeof(buf),"input=%s\ncase=%s\n",LoadedPath.c_str(),SelectedCase.c_str());
  res+=buf;
  if (!SelectedWall.empty()) res+="wall="+SelectedWall+"\nresolved_sha256="+ResolvedDigest+'\n';
  snprintf(buf,sizeof(buf),"upstream_velocity_m_s=%.9e %.9e %.9e\nupstream_temperature_k=%.9e\n",Orbiter::UpstreamBC::Velocity[0],
      Orbiter::UpstreamBC::Velocity[1],Orbiter::UpstreamBC::Velocity[2],Orbiter::UpstreamBC::Temperature);
  res+=buf;

  for (int s=0;s<PIC::nTotalSpecies;s++) {
    snprintf(buf,sizeof(buf),"upstream_number_density_m-3[%s]=%.9e\nmass_kg[%s]=%.9e\n",PIC::MolecularData::GetChemSymbol(s),
        Orbiter::UpstreamBC::NumberDensity[s],PIC::MolecularData::GetChemSymbol(s),PIC::MolecularData::GetMass(s));
    res+=buf;
  }

  snprintf(buf,sizeof(buf),"characteristic_speed_m_s=%.9e\niterations=%i\nboltzmann_constant=%.9e\n",Orbiter::CharacteristicSpeed,nTotalIterations,Kbol);
  res+=buf;

  //the seed only when run.seed is given: without it the description (and the result file of the drag-coefficient test,
  //compared with archived references) is the same as before the key existed
  if (Seed>0) {
    snprintf(buf,sizeof(buf),"seed=%i\nrank_seed_rule=1+((seed-1+rank) mod 2147483647)\n",Seed);
    res+=buf;
  }

  return res;
}

//the seed of one MPI process (OrbiterRuntimeInput.h): the sum is formed in 64 bits, so seed-1+rank cannot overflow, and
//the result is in [1, INT_MAX]
int Orbiter::RuntimeInput::RankSeed(int rank) {
  return 1+(int)(((long long)Seed-1+(long long)rank)%(long long)INT_MAX);
}
