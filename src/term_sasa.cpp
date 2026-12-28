// term_sasa.cpp -- a plugin. Shrake-Rupley solvent-accessible surface area.
//
// For each atom: lay N points on the sphere of radius (r_atom + r_probe), count the
// ones that fall outside every *other* expanded sphere, and scale the full sphere
// area by that fraction. Sum over atoms.
//
// All atoms, not just CA. A CA-only SASA is meaningless -- it reports the area of a
// string of isolated beads, which looks plausible and is not a surface.
#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "registry.hpp"
#include "score_term.hpp"

namespace {

constexpr int    kSpherePoints = 100;  // points per atom
constexpr double kProbeRadius  = 1.4;  // angstroms: a water molecule

// Deliberately crude radii: carbon and sulfur get 1.7-1.8, everything else 1.5. A real
// implementation uses per-atom-type radii from a parameter set, which is one of the
// things a plugin framework like Masala exists to supply.
double vdw_radius(const std::string& element) {
    if (element == "C") return 1.70;
    if (element == "S") return 1.80;
    return 1.50;  // N, O, and anything unrecognised
}

struct Point { double x, y, z; };

// Golden-spiral (Fibonacci) points on the unit sphere: near-uniform coverage with no
// clustering at the poles, and no random numbers, so the score is deterministic.
std::vector<Point> unit_sphere_points(int n) {
    std::vector<Point> pts;
    pts.reserve(static_cast<std::size_t>(n));
    const double golden_angle = M_PI * (3.0 - std::sqrt(5.0));
    for (int i = 0; i < n; ++i) {
        const double z     = 1.0 - 2.0 * (static_cast<double>(i) + 0.5) / static_cast<double>(n);
        const double r     = std::sqrt(std::max(0.0, 1.0 - z * z));
        const double theta = static_cast<double>(i) * golden_angle;
        pts.push_back({r * std::cos(theta), r * std::sin(theta), z});
    }
    return pts;
}

class Sasa final : public ScoreTerm {
public:
    std::string name() const override { return "sasa"; }

    double score(const std::vector<Atom>& atoms) const override {
        const std::size_t n_atoms = atoms.size();
        if (n_atoms == 0) return 0.0;

        const std::vector<Point> sphere = unit_sphere_points(kSpherePoints);

        std::vector<double> radius(n_atoms);
        for (std::size_t i = 0; i < n_atoms; ++i)
            radius[i] = vdw_radius(atoms[i].element) + kProbeRadius;

        double total = 0.0;
        std::vector<std::size_t> neighbours;

        for (std::size_t i = 0; i < n_atoms; ++i) {
            // Only atoms whose expanded spheres can reach atom i's can occlude it.
            // This is the one optimisation here: it turns an O(n^2 * points) loop into
            // something that finishes instantly on a small protein. Still O(n^2) to
            // build; a grid would fix that and is out of scope.
            neighbours.clear();
            for (std::size_t j = 0; j < n_atoms; ++j) {
                if (j == i) continue;
                const double dx = atoms[i].x - atoms[j].x;
                const double dy = atoms[i].y - atoms[j].y;
                const double dz = atoms[i].z - atoms[j].z;
                const double reach = radius[i] + radius[j];
                if (dx * dx + dy * dy + dz * dz < reach * reach) neighbours.push_back(j);
            }

            int accessible = 0;
            for (const Point& p : sphere) {
                const double px = atoms[i].x + radius[i] * p.x;
                const double py = atoms[i].y + radius[i] * p.y;
                const double pz = atoms[i].z + radius[i] * p.z;

                bool buried = false;
                for (std::size_t j : neighbours) {
                    const double dx = px - atoms[j].x;
                    const double dy = py - atoms[j].y;
                    const double dz = pz - atoms[j].z;
                    if (dx * dx + dy * dy + dz * dz < radius[j] * radius[j]) {
                        buried = true;
                        break;
                    }
                }
                if (!buried) ++accessible;
            }

            const double fraction = static_cast<double>(accessible) / static_cast<double>(kSpherePoints);
            total += fraction * 4.0 * M_PI * radius[i] * radius[i];
        }
        return total;
    }
};

const bool reg_sasa = register_term("sasa", [] { return std::make_unique<Sasa>(); });

}  // namespace
