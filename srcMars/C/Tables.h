#pragma once
// Hot C library tables: schema, file reader and inline reader.
//
// A table holds the data of one library element: a photon spectrum, an
// electron-impact spectrum or a collision cross-section set. The runtime
// input declares it in a `#begin table: NAME` block, either as a file
//
//   #begin table: PDCO-EQUMIN
//     kind = photon-spectrum
//     file = tables/PDCO-EQUMIN.tbl     ! relative to the model data path
//     sha256 = <64 lowercase hex digits>
//   #end table
//
// or with its values written in the block itself (keys = the kind's arrays
// and scalars, values separated by commas or blanks; '\' continues a line):
//
//   #begin table: my-spectrum
//     kind = photon-spectrum
//     total_frequency_s-1 = 1.0e-06
//     wavelength_nm = 50, 60
//     frequency_s-1 = 4.0e-07, 6.0e-07
//     excess_energy_eV = 1.5, 2.5
//   #end table
//
// Table file format 1 (written by srcMars/C/tools/import_hotc_handoff.py):
//
//   # key = value               metadata; must include format = 1 and kind
//   # any other text            comment
//   @array NAME TYPE COUNT      TYPE is double or float, as in the schema
//   TOKEN ...                   exactly COUNT C numeric literals
//
// Tokens follow C++ literal rules so that a table converted from a header
// holds the bits the compiler stored: a literal with an f/F suffix is
// rounded directly to float; an unsuffixed literal is rounded to double and
// then converted to the array's element type.
//
// Every kind has a fixed schema (Kinds() in Tables.cpp): the arrays it must
// contain, their element types and its required scalars. A table with a
// missing, extra or mistyped array, or a scalar the kind does not define, is
// rejected. Errors throw std::runtime_error naming the file and line.
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace newMars::Carbon {
// One `#begin table` block as the runtime input resolved it.
struct TableSource {
    std::string name;     // Block name, e.g. PDCO-EQUMIN.
    std::string kind;     // photon-spectrum, eid-spectrum, dcs-c-o or dcs-c-co2.
    std::string path;     // Absolute, SHA-256-verified file; empty for an inline table.
    std::string location; // "file:line" of the block, for messages.
    // Inline table: every key of the block except kind (values unparsed).
    std::vector<std::pair<std::string, std::string>> values;
};

struct Table {
    std::string name;                                   // Block name from the runtime input.
    std::string kind;
    std::string origin;                                 // File path or "input table NAME at file:line".
    std::map<std::string, std::string> meta;            // Scalars and file metadata.
    std::map<std::string, std::vector<double>> doubles; // Arrays of element type double.
    std::map<std::string, std::vector<float>> floats;   // Arrays of element type float.

    // Required scalar or metadata value; throws when absent.
    const std::string& Meta(const std::string& key) const;
    // Required scalar parsed as a finite double.
    double Number(const std::string& key) const;
    // Required array of the given element type. A nonzero count must match.
    const std::vector<double>& Doubles(const std::string& name, std::size_t count = 0) const;
    const std::vector<float>& Floats(const std::string& name, std::size_t count = 0) const;
};

// True when `kind` names a table kind of the library.
bool KnownTableKind(const std::string& kind);
// "photon-spectrum, eid-spectrum, ..." for error messages.
std::string TableKindNames();
// Keys an inline table of this kind may carry (its arrays and scalars).
std::vector<std::string> InlineTableKeys(const std::string& kind);
// Read and check a table, from its file or from its inline values.
Table LoadTable(const TableSource& source);
}
