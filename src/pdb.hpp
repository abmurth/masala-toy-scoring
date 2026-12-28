// pdb.hpp -- minimal fixed-column PDB reader.
#pragma once

#include <string>
#include <vector>

#include "atom.hpp"

// Reads ATOM records from `path`. Throws std::runtime_error if the file cannot be
// opened or contains no usable ATOM record.
//
// Only the first MODEL of an NMR ensemble is read, and only altLoc blank or 'A'.
// HETATM is skipped, so waters and ligands do not inflate SASA.
std::vector<Atom> read_pdb(const std::string& path);

// CA atoms only, in file order.
std::vector<Atom> backbone_ca(const std::vector<Atom>& atoms);
