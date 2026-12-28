// score_term.hpp -- the plugin interface, and nothing else.
//
// This header is the entire contract between the core and a scoring term. The core
// includes it; each term includes it; the core never includes a term's header. That
// is the point of the exercise: `main` can be compiled without any term existing.
#pragma once

#include <string>
#include <vector>

#include "atom.hpp"

class ScoreTerm {
public:
    virtual ~ScoreTerm() = default;

    // The name this term is looked up by on the command line.
    virtual std::string name() const = 0;

    // One number for the whole structure.
    virtual double score(const std::vector<Atom>& atoms) const = 0;
};
