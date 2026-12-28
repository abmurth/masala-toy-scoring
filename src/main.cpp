// main.cpp -- the core.
//
// Note what this file does not include: no term header, no mention of "sasa" or
// "contact_count" anywhere. It knows the Atom type, the ScoreTerm interface and the
// registry. Every term reaches it through static initialisation. Deleting a term's
// .cpp from the build removes the term and this file does not change.
#include <cstdio>
#include <cmath>
#include <exception>
#include <iostream>
#include <string>
#include <vector>

#include "pdb.hpp"
#include "registry.hpp"
#include "score_term.hpp"

namespace {

const char* kUsage =
    "usage: score <structure.pdb> --terms <name>[,<name>...]\n"
    "       score --list\n"
    "\n"
    "  --terms   comma-separated scoring terms to evaluate, in the order given\n"
    "  --list    print the registered term names and exit\n";

std::vector<std::string> split_commas(const std::string& s) {
    std::vector<std::string> out;
    std::string current;
    for (char c : s) {
        if (c == ',') {
            if (!current.empty()) out.push_back(current);
            current.clear();
        } else {
            current.push_back(c);
        }
    }
    if (!current.empty()) out.push_back(current);
    return out;
}

void print_registered(std::ostream& os) {
    for (const std::string& name : registered_names()) os << "  " << name << "\n";
}

// Counts print as integers, areas and lengths with two decimals.
void print_score(const std::string& name, double value) {
    if (value == std::rint(value) && std::fabs(value) < 1e9)
        std::printf("%-22s %10lld\n", name.c_str(), static_cast<long long>(value));
    else
        std::printf("%-22s %10.2f\n", name.c_str(), value);
}

}  // namespace

int main(int argc, char** argv) {
    std::vector<std::string> args(argv + 1, argv + argc);

    if (args.empty() || args[0] == "-h" || args[0] == "--help") {
        std::cout << kUsage;
        return args.empty() ? 2 : 0;
    }

    if (args[0] == "--list") {
        std::cout << "registered terms:\n";
        print_registered(std::cout);
        return 0;
    }

    const std::string path = args[0];
    std::string terms_arg;
    for (std::size_t i = 1; i < args.size(); ++i) {
        if (args[i] == "--terms") {
            if (i + 1 >= args.size()) {
                std::cerr << "error: --terms needs a value\n\n" << kUsage;
                return 2;
            }
            terms_arg = args[++i];
        } else {
            std::cerr << "error: unrecognised argument \"" << args[i] << "\"\n\n" << kUsage;
            return 2;
        }
    }
    if (terms_arg.empty()) {
        std::cerr << "error: no terms requested; pass --terms\n\n" << kUsage;
        return 2;
    }

    const std::vector<std::string> names = split_commas(terms_arg);

    // Resolve every name before reading the file, so a typo fails immediately rather
    // than after the parse.
    std::vector<std::unique_ptr<ScoreTerm>> terms;
    for (const std::string& name : names) {
        std::unique_ptr<ScoreTerm> term = make_term(name);
        if (!term) {
            std::cerr << "error: no scoring term named \"" << name << "\"\n"
                      << "registered terms:\n";
            print_registered(std::cerr);
            return 1;
        }
        terms.push_back(std::move(term));
    }

    try {
        const std::vector<Atom> atoms = read_pdb(path);
        for (const std::unique_ptr<ScoreTerm>& term : terms)
            print_score(term->name(), term->score(atoms));
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
