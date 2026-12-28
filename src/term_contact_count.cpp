// term_contact_count.cpp -- a plugin.
//
// Number of CA-CA pairs closer than 8 A whose residues are at least 3 apart in
// sequence. The separation cut removes the trivial i, i+1 and i, i+2 contacts that
// every chain has regardless of fold, so what is left is a crude measure of tertiary
// packing.
#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "pdb.hpp"
#include "registry.hpp"
#include "score_term.hpp"

namespace {

constexpr double kContactCutoff   = 8.0;  // angstroms
constexpr int    kMinSeparation   = 3;    // |i - j| >= 3

class ContactCount final : public ScoreTerm {
public:
    std::string name() const override { return "contact_count"; }

    double score(const std::vector<Atom>& atoms) const override {
        const std::vector<Atom> ca = backbone_ca(atoms);
        const double cutoff_sq = kContactCutoff * kContactCutoff;

        long count = 0;
        for (std::size_t i = 0; i < ca.size(); ++i) {
            for (std::size_t j = i + 1; j < ca.size(); ++j) {
                if (std::abs(ca[j].residue_seq - ca[i].residue_seq) < kMinSeparation) continue;

                // Squared distance, so no sqrt in the inner loop. The comparison is
                // against the squared cutoff and is exactly equivalent.
                const double dx = ca[i].x - ca[j].x;
                const double dy = ca[i].y - ca[j].y;
                const double dz = ca[i].z - ca[j].z;
                if (dx * dx + dy * dy + dz * dz < cutoff_sq) ++count;
            }
        }
        return static_cast<double>(count);
    }
};

const bool reg_cc = register_term(
    "contact_count", [] { return std::make_unique<ContactCount>(); });

}  // namespace
