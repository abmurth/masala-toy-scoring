#include "registry.hpp"

std::map<std::string, Factory>& registry() {
    static std::map<std::string, Factory> m;
    return m;
}

bool register_term(const std::string& name, Factory factory) {
    registry()[name] = std::move(factory);
    return true;
}

std::unique_ptr<ScoreTerm> make_term(const std::string& name) {
    auto it = registry().find(name);
    if (it == registry().end()) return nullptr;
    return it->second();
}

std::vector<std::string> registered_names() {
    std::vector<std::string> names;
    names.reserve(registry().size());
    for (const auto& kv : registry()) names.push_back(kv.first);
    return names;
}
