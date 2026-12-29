# masala-toy-scoring

A ~360-line C++17 program that reads a protein structure and scores it with **swappable
scoring terms chosen by name at runtime**.

That last part is the whole point. It reproduces, at toy scale, the architectural idea behind
[Masala](https://github.com/flatironinstitute/masala_public) — a minimal core, with scoring and
sampling supplied by plugins. Masala keeps its
[standard plugins](https://github.com/flatironinstitute/masala_public_standard_plugins) in a
separate repository from the core for exactly this reason: so that plugin authors never have to
touch core code. The core here (`src/main.cpp`) does not name a single scoring term; terms
announce themselves to it during static initialisation.

No dependencies, no build system, one `g++` line.

## Build and run

```bash
g++ -std=c++17 -O2 -Wall -Wextra -o score src/*.cpp
./score data/1ubq.pdb --terms contact_count,radius_of_gyration,sasa
```

```
contact_count                 177
radius_of_gyration          11.49
sasa                      4867.39
```

`./score --list` prints the registered term names. The input is 1UBQ (ubiquitin, 76 residues),
included in `data/`; any PDB file works — `curl -O https://files.rcsb.org/download/1UBQ.pdb`.

## What the three terms compute

| Term | Atoms | Definition |
|---|---|---|
| `radius_of_gyration` | CA only | RMS distance of the CA atoms from their centroid |
| `contact_count` | CA only | CA–CA pairs under 8 Å with residues ≥ 3 apart in sequence |
| `sasa` | **all atoms** | Shrake–Rupley solvent-accessible surface area, 1.4 Å water probe |

The sequence-separation cut in `contact_count` removes the trivial i, i+1 and i, i+2 contacts
every chain has regardless of fold, so what remains reflects tertiary packing. The inner loop
compares squared distances against a squared cutoff and never calls `sqrt`.

SASA uses all atoms deliberately. A CA-only SASA is meaningless — it measures a string of
isolated beads — and it looks entirely plausible, which is what makes it a trap.

**Sanity checks.** Ubiquitin's Rg is ~11.5 Å, consistent with the 2.2·N^0.38 ≈ 11.6 Å rule for a
compact globular 76-mer. Its SASA is reported in the 4,000–5,000 Å² range; this gives 4,867 Å².
Order-of-magnitude agreement is the pass condition here, not an exact match against a reference
implementation — the radii are crude (1.7 Å carbon, 1.8 Å sulfur, 1.5 Å everything else).

## The architecture

```
main.cpp          the core: argument parsing, output. Names no term.
score_term.hpp    the plugin interface: name() and score(atoms). Nothing else.
registry.hpp/cpp  name -> factory map, and the self-registration hook.
atom.hpp          the one data type the core and every plugin agree on.
pdb.hpp/cpp       fixed-column PDB reader.
term_*.cpp        one plugin each. Never included by the core.
```

A term is a class plus one registration line:

```cpp
const bool reg_rg = register_term("radius_of_gyration",
        [] { return std::make_unique<RadiusOfGyration>(); });
```

`register_term` returns `true` so it can initialise a namespace-scope `static bool`, which runs
before `main`. Adding a fourth term means adding one `.cpp` file. No edit to `main`, no `if`
chain, no `switch`.

Both halves of that claim are verified rather than asserted:

```bash
# the core links and runs with no terms at all
g++ -std=c++17 -O2 -o score_bare src/main.cpp src/registry.cpp src/pdb.cpp
./score_bare --list        # -> "registered terms:" and nothing else

# a term in a file the core has never heard of appears by itself
g++ -std=c++17 -O2 -Isrc -o score_plus src/*.cpp /path/to/term_atom_count.cpp
./score_plus --list        # -> atom_count, contact_count, radius_of_gyration, sasa
```

### The static-initialisation-order trap

The registry is a function-local static:

```cpp
std::map<std::string, Factory>& registry() {
    static std::map<std::string, Factory> m;   // constructed on first call
    return m;
}
```

A namespace-scope `std::map<std::string, Factory> g_registry;` would be a real bug. The order in
which static objects are initialised *across translation units* is unspecified, so a term's
`static bool reg_...` in `term_sasa.cpp` can run before `g_registry`'s constructor does — the
term inserts into uninitialised storage, and then the map's constructor overwrites whatever
survived with an empty map. The symptom is a term that silently vanishes depending on link
order. A function-local static is initialised on first use, which is by construction before any
caller can touch it, so the ordering question never arises.

## Tests

```bash
./tests/run_tests.sh
```

Five checks, each catching a different class of error:

1. **Translation invariance** — +100 Å in x. Exact for all three terms.
2. **Rotation invariance** — 90° about z. Exact for two of the three; see below.
3. **Unknown term name** — `--terms nonsense` must fail with a clear message and a non-zero
   exit, not crash and not silently score zero.
4. **Missing input file** — must be an error, not an empty structure quietly scoring 0.
5. **Fixed-column parsing** — the same file with the chain ID column blanked. A parser that
   splits on whitespace instead of reading fixed columns shifts every coordinate one field left
   and still produces numbers. A fixed-column reader is unmoved.

Checks 1 and 2 are the same geometric-invariance reasoning as the equivariance test suite in
[aidd-generative-protein-design](https://github.com/abmurth/aidd-generative-protein-design).

### Why SASA is not exactly rotation invariant

Test 2 initially failed on `sasa`: 4867.39 → 4898.79, a 0.6% shift. That is not a bug in the
code, and the test now asserts the size of the error instead of pretending it is zero.

The sample points are generated once on the unit sphere in the lab frame and then placed around
each atom. Rotating the structure therefore changes *which* sample points fall inside a
neighbouring sphere, and the quadrature error shifts with it. A 90° rotation about z only
permutes and negates coordinates, so it is exact in floating point — the whole difference is
method, not rounding. It shrinks about as 1/√N:

| points per atom | SASA (Å²) | after 90° rotation | relative difference |
|---|---|---|---|
| 100 | 4867.39 | 4898.79 | +0.65% |
| 400 | 4872.76 | 4860.02 | −0.26% |
| 1600 | 4859.03 | 4864.27 | +0.11% |

So `sasa` is tested to a 2% relative tolerance and the two exact terms to zero. Separating those
two cases is the useful part: a tolerance applied uniformly would have hidden a genuine
regression in `radius_of_gyration` behind a number chosen to accommodate `sasa`.

## What this cannot do

- Static structure only. No repacking, no energy minimisation, no conformational sampling.
- Not a force field. The three terms are geometric descriptors, not energies, and they are not
  on a common scale or physically combinable — the program prints them, it does not sum them.
- SASA radii are two constants and a default, not a parameter set.
- The surface integral moves with the sample points, so SASA is not a smooth function of
  coordinates and has no usable analytic gradient.
- `O(n²)` neighbour search, rebuilt per atom. Fine for a 600-atom protein, wrong for a complex.
- First MODEL and altLoc A only; HETATM skipped, so waters and ligands are excluded.
- Static linking of terms. Masala loads plugins as shared libraries at runtime; this registers
  them at static-initialisation time in one binary. Same lookup-by-name idea, far less machinery.

Deliberately not added: a config-file format, dynamic `.so` loading, multithreading, or a real
force field. Each is a day's work and none teaches anything the registry has not already taught.

## Honest framing

A ~360-line C++ tool with a plugin-registry scoring architecture, including a Shrake–Rupley SASA
term. Not a contribution to Masala, not a Rosetta component — a toy built to understand the
pattern from the inside.
