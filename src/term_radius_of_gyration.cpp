// term_radius_of_gyration.cpp -- a plugin. The core never includes this file.
//
// Rg over CA atoms: the RMS distance of the CA atoms from their centroid. A compact
// globular protein of N residues sits near 2.2 * N^0.38 angstroms, so ubiquitin
// (76 residues) should land around 11-12.
#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "pdb.hpp"
#include "registry.hpp"
#include "score_term.hpp"

namespace {

class RadiusOfGyration final : public ScoreTerm {
public:
    std::string name() const override { return "radius_of_gyration"; }

    double score(const std::vector<Atom>& atoms) const override {
        const std::vector<Atom> ca = backbone_ca(atoms);
        if (ca.empty()) return 0.0;

        double cx = 0.0, cy = 0.0, cz = 0.0;
        for (const Atom& a : ca) { cx += a.x; cy += a.y; cz += a.z; }
        const double n = static_cast<double>(ca.size());
        cx /= n; cy /= n; cz /= n;

        double sum_sq = 0.0;
        for (const Atom& a : ca) {
            const double dx = a.x - cx, dy = a.y - cy, dz = a.z - cz;
            sum_sq += dx * dx + dy * dy + dz * dz;
        }
        return std::sqrt(sum_sq / n);
    }
};

// Self-registration. A namespace-scope `static bool` is initialised before main(),
// which is how this term announces itself to a core that has never heard of it.
const bool reg_rg = register_term(
    "radius_of_gyration", [] { return std::make_unique<RadiusOfGyration>(); });

}  // namespace
