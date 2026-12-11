"""Compatibility changes applied only to the staged pre-merge application."""

import re
from pathlib import Path


def replace_once(source, original, replacement):
    if source.count(original) != 1:
        raise ValueError(f"Unexpected handoff source near {original!r}")
    return source.replace(original, replacement, 1)


def adapt_handoff(application: Path, pdco2_diagnostic: bool):
    for name in ("Mars.cpp", "main.cpp"):
        path = application / name
        source = path.read_text()
        # The current core owns mesh through a pointer and stores the center
        # node offset in cDataCenterNode_static_data.
        source = source.replace("PIC::Mesh::mesh.", "PIC::Mesh::mesh->")
        source = source.replace(
            "PIC::Mesh::cDataCenterNode::LocalParticleVolumeInjectionRateOffset",
            "PIC::Mesh::cDataCenterNode_static_data::LocalParticleVolumeInjectionRateOffset",
        )
        if name == "main.cpp":
            source = replace_once(
                source,
                "nTotalIterations=100;",
                "nTotalIterations=PIC::ModelTestRun::nTotalIteraction;",
            )
            source = replace_once(
                source,
                'sprintf(fname,"%s/test_Mars.dat",PIC::OutputDataFileDirectory);',
                'if (PIC::ThisThread==0)\n'
                '      printf("AMPS: Mars nightly test completed %i iterations\\n",nTotalIterations);\n'
                '    sprintf(fname,"%s/test_Mars.dat",PIC::OutputDataFileDirectory);',
            )
            if application.name == "srcMars_EIDCO2":
                source = replace_once(source, "Init_rnd(-1);", "rnd_seed();")
            if pdco2_diagnostic:
                source = replace_once(
                    source, "CO2.ReadDataFile(_nCO2_MGITM_,fname);",
                    "CO2.ReadDataFile(cDataSetMGITM::HotO_CO2_Column,fname,true);",
                )
        path.write_text(source)

    background = application / "BackgroundAtmosphere.cpp"
    source, count = re.subn(
        r"(?m)^ *PIC::ParticleBuffer::SetI\(BackgroundSpecieNumber,BackgroundAtmosphereParticleData\);\s*$",
        "",
        background.read_text(),
    )
    if count != 1:
        raise ValueError("Expected one tracked-species write in the background generator")
    # The current collision processor receives the background index separately
    # and sets a tracked species only when it retains a background particle.
    background.write_text(source)

    reader = application / "m-gitm.h"
    source = reader.read_text()
    # Hot C lines 3, 4 and 5 declare longitude, latitude and altitude counts.
    # Hot O PERMAX2 puts the longitude count on line 4 and has SZA in column 3.
    source = replace_once(
        source, "void ReadDataFile(int nvar,const char* fname) {",
        "static constexpr int HotO_CO2_Column=7; // zero-based PERMAX2 nCO2\n"
        "\tvoid ReadDataFile(int nvar,const char* fname,bool hasSzaColumn=false) {",
    )
    # Shift the one header read from before longitude to after it for Hot C.
    header_read = "ifile.GetInputStr(str,_MTGCM_READER_STRING_LENGTH_);"
    source = replace_once(
        source,
        f"{header_read}\n\n\t  {header_read}\n\t  ifile.CutInputStr(str1,str);",
        f"{header_read}\n\n\t  if (hasSzaColumn) {header_read}"
        "\n\t  ifile.CutInputStr(str1,str);",
    )
    source = replace_once(
        source, "nLongitudePoints=strtol(str1,&endptr,10);",
        "nLongitudePoints=strtol(str1,&endptr,10);\n"
        f"\t  if (!hasSzaColumn) {header_read} // latitude count",
    )
    source = replace_once(
        source, "//ifile.CutInputStr(str1,str);\n\t\t  ifile.CutInputStr(str1,str);",
        "if (hasSzaColumn) ifile.CutInputStr(str1,str);\n\t\t  ifile.CutInputStr(str1,str);",
    )
    reader.write_text(source)

    if application.name == "srcMars_EIDCO2":
        frequency = application / "EIDFrequency.h"
        source = replace_once(
            frequency.read_text(),
            "double getrnd() const {",
            "double getrnd() const {\n"
            "#if _PIC_NIGHTLY_TEST_MODE_ == _PIC_MODE_ON_\n"
            "        // Draw from the seeded AMPS rank stream in regression mode.\n"
            "        return rnd();\n"
            "#else",
        )
        source = replace_once(source, "return dis(gen);", "return dis(gen);\n#endif")
        frequency.write_text(source)
