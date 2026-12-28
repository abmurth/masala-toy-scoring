// registry.hpp -- name -> factory lookup for scoring terms.
#pragma once

#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "score_term.hpp"

using Factory = std::function<std::unique_ptr<ScoreTerm>()>;

// The registry itself. Deliberately a function returning a reference to a
// function-local static: the map is constructed on first call, which is guaranteed
// to happen before any `register_term` can touch it. A namespace-scope
// `std::map<...> g_registry;` would be a genuine static-initialisation-order bug --
// a term in another translation unit may self-register before that map's constructor
// has run, and insert into uninitialised storage.
std::map<std::string, Factory>& registry();

// Returns true always, so it can initialise a namespace-scope `static bool` and thus
// run during static initialisation, before main().
bool register_term(const std::string& name, Factory factory);

// Construct a term by name. Returns nullptr if the name is not registered.
std::unique_ptr<ScoreTerm> make_term(const std::string& name);

// Registered names, sorted (std::map iterates in key order).
std::vector<std::string> registered_names();
