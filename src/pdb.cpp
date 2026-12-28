#include "pdb.hpp"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <stdexcept>

namespace {

// PDB columns are 1-indexed and inclusive; substr is 0-indexed. Returns an empty
// string when the line is short, which is common in hand-edited files.
std::string field(const std::string& line, std::size_t first_col, std::size_t last_col) {
    const std::size_t begin = first_col - 1;
    if (line.size() <= begin) return {};
    const std::size_t len = std::min(last_col - begin, line.size() - begin);
    return line.substr(begin, len);
}

std::string trim(std::string s) {
    const auto not_space = [](unsigned char c) { return !std::isspace(c); };
    s.erase(s.begin(), std::find_if(s.begin(), s.end(), not_space));
    s.erase(std::find_if(s.rbegin(), s.rend(), not_space).base(), s.end());
    return s;
}

// Columns 77-78 hold the element symbol, but plenty of files leave them blank. The
// fallback is the first alphabetic character of the atom name, which is right for
// every standard protein atom (N, CA, CB, OD1, SD, ...) and wrong for the metals and
// two-letter elements this toy does not handle.
std::string element_of(const std::string& line, const std::string& atom_name) {
    const std::string col = trim(field(line, 77, 78));
    if (!col.empty()) return col;
    for (char c : atom_name) {
        if (std::isalpha(static_cast<unsigned char>(c)))
            return std::string(1, static_cast<char>(std::toupper(static_cast<unsigned char>(c))));
    }
    return "C";
}

double parse_coord(const std::string& line, std::size_t first_col, std::size_t last_col,
                   const std::string& what) {
    const std::string raw = trim(field(line, first_col, last_col));
    if (raw.empty()) throw std::runtime_error("ATOM record is missing its " + what + " coordinate");
    try {
        return std::stod(raw);
    } catch (const std::exception&) {
        throw std::runtime_error("could not parse " + what + " coordinate from \"" + raw + "\"");
    }
}

}  // namespace

std::vector<Atom> read_pdb(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open \"" + path + "\"");

    std::vector<Atom> atoms;
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();  // tolerate CRLF

        // Stop at the end of the first model rather than stacking an NMR ensemble.
        if (line.rfind("ENDMDL", 0) == 0) break;
        if (line.rfind("ATOM  ", 0) != 0) continue;

        // altLoc, column 17: keep the blank or the 'A' conformer only, so alternate
        // side-chain positions are not double-counted.
        const std::string alt = field(line, 17, 17);
        if (!alt.empty() && alt != " " && alt != "A") continue;

        Atom a;
        a.name    = trim(field(line, 13, 16));
        a.element = element_of(line, a.name);
        a.x = parse_coord(line, 31, 38, "x");
        a.y = parse_coord(line, 39, 46, "y");
        a.z = parse_coord(line, 47, 54, "z");

        // Residue sequence number, columns 23-26. Insertion codes are ignored; for the
        // |i - j| >= 3 test the sequence number alone is close enough.
        const std::string seq = trim(field(line, 23, 26));
        if (!seq.empty()) {
            try {
                a.residue_seq = std::stoi(seq);
            } catch (const std::exception&) {
                a.residue_seq = 0;
            }
        }

        atoms.push_back(std::move(a));
    }

    if (atoms.empty())
        throw std::runtime_error("no ATOM records found in \"" + path + "\"");
    return atoms;
}

std::vector<Atom> backbone_ca(const std::vector<Atom>& atoms) {
    std::vector<Atom> ca;
    for (const Atom& a : atoms)
        if (a.name == "CA") ca.push_back(a);
    return ca;
}
