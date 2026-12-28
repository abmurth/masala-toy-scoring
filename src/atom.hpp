// atom.hpp -- the one data type the core and every plugin agree on.
#pragma once

#include <string>

// A single ATOM record from a PDB file, reduced to what any scoring term needs.
// `name` is the trimmed PDB atom name ("CA", "N", "CB", "OD1", ...); `element` is
// the one- or two-letter element symbol, inferred when the file omits columns 77-78.
struct Atom {
    std::string name;
    std::string element;
    int         residue_seq = 0;   // residue number, for |i - j| separation tests
    double      x = 0.0;
    double      y = 0.0;
    double      z = 0.0;
};
