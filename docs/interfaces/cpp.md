# C++ library

ChargeFW is a C++23 shared library for Linux, used through the `chargefw::chargefw` CMake target. An
assessment keeps its own copies of the molecules and parameter sets, and so does a copy of one of
its plans. Results hold their own charges.
[Assessment and calculation](#assessment-and-calculation) describes how long each stays valid.

## Build and link

ChargeFW requires CMake 3.28 or newer, Ninja, a GCC or Clang toolchain with C++23 support, and installed
development packages for nlohmann/json 3.11.3 or newer, Eigen 3.4 or 5, nanoflann 1.7 or newer,
oneTBB 2022.1 or newer, Gemmi 0.7.4 or newer, and, for the command line, CLI11 2.4 or newer. To build
without them, set `CHARGEFW_FETCH_DEPENDENCIES=ON`; ChargeFW then downloads pinned, checksum-verified
sources of all of them.

```bash
cmake -S . -B build/native-release -G Ninja \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INTERPROCEDURAL_OPTIMIZATION=ON \
    -DCHARGEFW_BUILD_CLI=OFF \
    -DCHARGEFW_BUILD_PYTHON=OFF \
    -DCHARGEFW_BUILD_TESTS=OFF
cmake --build build/native-release --parallel
cmake --install build/native-release --prefix "$PWD/_install" --strip
```

On x86-64, ChargeFW is built for CPUs with AVX2 and FMA (x86-64-v3): Intel Haswell, AMD Excavator, or
newer. Set `CHARGEFW_ENABLE_NATIVE_OPTIMIZATIONS=ON` to build for the CPU of the build machine instead,
for an older CPU or an installation that stays on that machine. Native builds can run faster on CPUs
with AVX-512. Interprocedural optimization alone does not make the binaries CPU-specific.

Use the installed package from another CMake project:

```cmake
find_package(chargefw CONFIG REQUIRED)
target_link_libraries(my_application PRIVATE chargefw::chargefw)
```

To require a minor version, write `find_package(chargefw 3.0 CONFIG REQUIRED)`; it accepts 3.0.x and
refuses 3.1.0, which may change interfaces, as [Versions and changes](../about/versions.md) describes.

Point CMake at the installation when you configure that project:

```bash
cmake -S my_application -B build -DCMAKE_PREFIX_PATH="/path/to/chargefw/_install"
```

Rebuild your application against every ChargeFW release you install, pre-releases included. Releases
do not keep binary compatibility, so each one installs its library under its own name, such as
`libchargefw.so.3.0.0` for 3.0.0, and your application needs the library of the release it was
built against. If that library is no longer installed, the application fails to start with an error
that names it, instead of loading another release.

`<chargefw/version.h>` names the release your application is built against:
`CHARGEFW_VERSION_MAJOR`, `CHARGEFW_VERSION_MINOR`, and `CHARGEFW_VERSION_PATCH` are numbers, and
`CHARGEFW_VERSION_STRING` is the full release, such as `"3.0.0"` or `"3.0.0rc3"`.

Enumerations and `std::variant` types, such as `calculation::RejectionIssue`, may gain values and
alternatives in later releases. Give a `switch` a `default`, and give `std::visit` a fallback
overload, so that your code still compiles.

To build your application against installed ChargeFW, you do not need its dependencies' development
packages. The shared libraries ChargeFW was linked against, including oneTBB and Gemmi when linked
dynamically, must remain available at runtime. With `CHARGEFW_FETCH_DEPENDENCIES=ON`, the native
installation includes the oneTBB and Gemmi runtime libraries, but not their development packages.
If your application also uses a dependency directly, find and link that package separately.

The installation can be moved as a whole: `parameters::load_default_parameter_sets()` finds the bundled
parameter files relative to the loaded library.

## Calculating charges

Build a molecule, assess it, and calculate:

```cpp
#include <chargefw/calculation/calculation.h>
#include <chargefw/core/atom.h>
#include <chargefw/core/bond.h>
#include <chargefw/core/conformer.h>
#include <chargefw/core/molecule.h>
#include <chargefw/core/molecule_collection.h>
#include <chargefw/parameters/io/parameter_set_io.h>

#include <iostream>
#include <utility>
#include <vector>

int main() {
    using namespace chargefw;

    auto atoms = std::vector<core::Atom>{core::Atom{8}, core::Atom{1}, core::Atom{1}};
    auto bonds = std::vector<core::Bond>{core::Bond{0, 1}, core::Bond{0, 2}};
    auto conformers = std::vector<core::Conformer>{core::Conformer{{
        {0.0, 0.0, 0.0},
        {0.96, 0.0, 0.0},
        {-0.24, 0.93, 0.0},
    }}};
    auto molecule = core::Molecule{
        std::move(atoms), std::move(bonds), std::move(conformers), "water"};

    auto request = calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{
            std::vector<core::Molecule>{std::move(molecule)}},
        .parameter_sets = parameters::load_default_parameter_sets(),
        .method_id = "eem",
        .execution = calculation::ExecutionSelection{calculation::ExecutionSelectionMode::full},
    };

    auto assessment = calculation::assess(std::move(request));
    auto result = calculation::calculate(assessment);
    if (!result.calculated()) {
        if (result.failure.has_value()) {
            std::cerr << result.failure->message << '\n';
        }
        return 1;
    }

    for (double value : result.charges->assignment(0).charges.values()) {
        std::cout << value << '\n';
    }
}
```

`assess()` copies the molecules and parameter sets of an lvalue request and moves those of an rvalue
request.

## Reading files and writing results

The readers return `io::ImportedMoleculeRecord` values, which keep each molecule together with
where it came from. The writers take the records and the calculation together, as an
`io::ChargeCalculationResult`:

```cpp
#include <chargefw/io/charge_result.h>
#include <chargefw/io/json_output.h>
#include <chargefw/io/mol2_output.h>
#include <chargefw/io/sdf_input.h>
#include <chargefw/calculation/calculation.h>
#include <chargefw/parameters/io/parameter_set_io.h>

#include <fstream>
#include <iostream>
#include <utility>
#include <vector>

int main() {
    using namespace chargefw;

    auto input = std::ifstream{"paracetamol.sdf"};
    auto reader = io::SdfReader{input, "paracetamol.sdf"};
    auto records = std::vector<io::ImportedMoleculeRecord>{};
    auto molecules = std::vector<core::Molecule>{};
    while (auto record = reader.next()) {
        molecules.push_back(record->molecule);
        records.push_back(std::move(*record));
    }

    auto request = calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::move(molecules)},
        .parameter_sets = parameters::load_default_parameter_sets(),
        .method_id = "eem",
        .parameter_set_id = "EEM_Cheminf_b3lyp_npa",
    };
    // Before assess() takes the request.
    const auto requested = io::make_requested_provenance(request, 0);
    auto assessment = calculation::assess(std::move(request));
    auto execution = calculation::calculate(assessment);
    if (!execution.calculated()) {
        if (execution.failure.has_value()) {
            std::cerr << execution.failure->message << '\n';
        }
        return 1;
    }

    const auto result =
        io::make_charge_calculation_result(std::move(records), requested, std::move(execution));

    auto mol2 = std::ofstream{"paracetamol.mol2"};
    io::Mol2Writer{mol2}.write(result);
    auto json = std::ofstream{"paracetamol.json"};
    io::JsonWriter{json}.write(result);
}
```

| Header | Class |
| --- | --- |
| `chargefw/io/mol_input.h`, `sdf_input.h`, `mol2_input.h` | `MolReader`, `SdfReader`, `Mol2Reader` |
| `chargefw/io/json_input.h` | `JsonReader`, for molecule JSON 1.0 |
| `chargefw/io/pdb_input.h`, `mmcif_input.h` | `PdbReader`, `MmcifReader`, with selection, bond, and conformer options in `StructureOptions` |
| `chargefw/io/component_dictionary.h` | `ComponentDictionary`, a [component dictionary](../guide/input.md#bonds-of-ligands-and-modified-residues); `ComponentDictionary::read(path)` loads the data file of `chargefw-ccd`, and `StructureOptions::components` takes it as a `std::shared_ptr<const ComponentDictionary>` |
| `chargefw/io/mol2_output.h` | `Mol2Writer` |
| `chargefw/io/pqr_output.h` | `PqrWriter`, for one structure read from PDB or mmCIF |
| `chargefw/io/mmcif_output.h` | `MmcifWriter`, which writes a new mmCIF document with one or more charge sets, or with `annotate()` the PDB or mmCIF input with the charges added |
| `chargefw/io/json_output.h` | `JsonWriter`, for result JSON; execution metrics are optional |

`MmcifWriter` also writes several charge sets for the same records into one file. Pass pointers to
results calculated from equal records, for example from copies of `records` above:

```cpp
auto cif = std::ofstream{"paracetamol.cif"};
io::MmcifWriter{cif}.write(std::array{&eem_result, &sqeqp_result});
```

The [mmCIF reference](../reference/formats.md#mmcif) describes when results are refused.

A writer throws `io::OutputError`, a `std::invalid_argument`, for a result its format cannot hold,
before it writes anything:

```cpp
try {
    io::Mol2Writer{mol2}.write(result);
} catch (const io::OutputError& error) {
    if (error.kind() == io::OutputErrorKind::missing_coordinates) { /* write result JSON */ }
    std::println(stderr, "{}", error.what()); // molecule 3: MOL2 output requires coordinates
}
```

`kind()` is the cause, one of the [kinds of the format
reference](../reference/formats.md#charge-output); later versions may add kinds, so give a `switch`
over them a `default` branch. `reason()` says why as text. `molecule_index()` is the input molecule
the error concerns, counted from zero, or empty when it concerns the whole result, and `location()`
gives the conformer, atoms, and bonds as for an issue. `JsonWriter` writes a failed result, with its
reasons.

`chargefw/io/all.h` includes all readers and writers, for applications. They are all in
`chargefw::io`.
A reader can be moved but not copied, and its input stream must stay open until reading is complete. The
records stay valid after the reader is destroyed.

If you supply a stream already positioned partway through a MOL, SDF, or MOL2 file, diagnostic
line numbers start at that position instead of the beginning of the file.

`ImportedMoleculeRecord` holds the molecule, its source identity, import diagnostics, and optional
`MoleculeImportMetadata`: the source atoms (`SourceAtomReference`), conformers
(`SourceConformerReference`), structural labels, connectivity, and residues
(`SourceComponentInstance`). The [format reference](../reference/formats.md) describes what each reader
fills in. Structural labels are shared, immutable objects: to change a site's labels, replace its
`structural_labels` with a new object. `PortableId` holds a record or atom ID that is absent, a
string, or a 64-bit integer.

`make_charge_calculation_result()` checks that the records fit the calculation: their number, their atom
and conformer counts, the assignments, and the method and parameter set. It cannot check that they are
the records you calculated, so pass the same records whose molecules you calculated.

When the request itself fails, `assess()` or `calculate()` throws `std::invalid_argument` and there is
no `ExecutionResult`. A request that is invalid in itself throws
`calculation::RequestError`, a `std::invalid_argument` declared in
`chargefw/calculation/request_error.h`: `kind()` is one of the [kinds of an invalid
request](../guide/results.md#when-a-request-is-invalid), `reason()` is the message, and `option()`
the ID of the method option the error concerns, when it concerns one. To still write result JSON for the records, as the command line does, create the
result with `make_failed_request_result()` and the exception's message. Its `status()` is
`ResultStatus::invalid_input_or_request` and `execution()` is null.
`charges()` gives the charges of a successful calculation, and is null otherwise.
`RequestedCalculationProvenance` records what was requested, for the result JSON. Create it with
`make_requested_provenance(request, threads, fixed_ions)` from your request, the thread limit you
pass to `calculate()`, and the residue names you selected fixed ions by.

## Namespaces

| Namespace | Contents |
| --- | --- |
| `chargefw::core` | Atoms, bonds, molecules, conformers, and the periodic table |
| `chargefw::features` | Prepared topology, geometry, and spatial fragments |
| `chargefw::parameters` | Parameter sets, loading, and atom and bond classification |
| `chargefw::methods` | Method metadata, options, requirements, applicability, and algorithms |
| `chargefw::calculation` | Assessment, plans, execution policy, progress, and calculation |
| `chargefw::parameterization` | Fitting parameter values: templates, value vectors, and normal equations |
| `chargefw::charges` | Charge assignments and charge sets |
| `chargefw::io` | File readers and writers |

The assessment and calculation workflow prepares the molecules, matches parameters, checks
prerequisites, and builds fragments itself. The pieces it uses are public, for code that needs one of
these steps on its own:

| Header | Contents |
| --- | --- |
| `chargefw/core/periodic_table.h` | `core::periodic_table()`: elements by atomic number or symbol |
| `chargefw/features/prepared_molecule.h` | `PreparedMolecule`: cached topology and geometry checks for a molecule, which must outlive it |
| `chargefw/features/conformer_features.h` | `ConformerFeatures`: the geometry of one conformer |
| `chargefw/features/spatial_fragment.h` | `SpatialFragmentBuilder`: the fragments of cutoff and cover execution |
| `chargefw/parameters/classification/parameter_classifier.h` | `classify_parameters()` and `try_classify_parameters()`: match the entries of a parameter set to a molecule's atoms and bonds |
| `chargefw/parameters/models/parameter_view.h` | `ParameterView`: the matched values of one molecule, as a method reads them |
| `chargefw/methods/method_prerequisites.h`, `parameter_prerequisites.h` | `check_method_prerequisites()` and `check_parameter_prerequisites()`: the checks behind a rejection |
| `chargefw/methods/calculation_input.h` | `CalculationInput`, for calling `Method::calculate()` directly; see [Fixed ions](#fixed-ions) |

## Molecules

`core::Molecule` holds:

- a vector of `Atom` values in source order, each with atomic number, formal charge, and optional name;
- single, double, or triple `Bond` values between atom indices;
- zero or more `Conformer` values, each with one position per atom in ångströms; and
- an optional name.

`core::MoleculeCollection` holds molecules in order, with an optional name. Atomic numbers 1 to 100 are
accepted; methods and parameter sets may support fewer elements. The constructors check atomic numbers,
bond indices and duplicates, and the number of positions per conformer, and throw
`std::invalid_argument` on errors. Coordinates that are not finite are kept, but methods that need
geometry then reject the molecule.

## Assessment and calculation

`calculation::AssessmentRequest` contains:

- the `MoleculeCollection` and the parameter sets;
- an optional method ID and parameter-set ID;
- a `MethodScope` for automatic selection without a method ID: `recommended` (default) considers only
  the [recommended methods](../guide/methods.md#available-methods), `all` every method;
- `method_options`, the options of the method named by `method_id`, as `methods::MethodOptions`;
- `parameter_matching`: `ParameterMatching::strict` (default) or `permissive`;
- `execution`, an `ExecutionSelection`: automatic, full, cutoff, or cover, with an optional radius;
- a `ResourcePolicy` with the automatic size limits, where `std::nullopt` removes a limit; and
- optional `FixedIons`, described [below](#fixed-ions).

Parameter-set IDs in one request must be unique. `calculation::assess()` returns an `AssessmentResult`
with the `molecules()`, the possible `plans()` in selection order, the `rejections()` with reasons, the
`default_plan()`, the `input_warnings()`, and the time taken. A plan has its method, parameter set, all option values, an
`ExecutionPolicy` with the mode and radius, and warnings.
[Choosing a method](../guide/methods.md#choosing-a-method) and
[Large structures](../guide/large-structures.md) explain selection and execution.

`calculation::calculate(assessment)` runs the default plan, and `calculate(plan)` a chosen one,
without preparing or checking the molecules again. Both take a thread limit, where `0` uses one
thread per available processor core, and an optional observer, described [below](#progress-and-cancellation). An
assessment or a plan can be calculated repeatedly, also from several threads at once:

```cpp
auto assessment = calculation::assess(std::move(request));
auto serial = calculation::calculate(assessment, 1);
auto parallel = calculation::calculate(assessment, 4);
```

`plans()` and `default_plan()` refer to plans inside the assessment, so they are valid while the
assessment exists; calling them on a temporary, such as `assess(request).default_plan()`, does not
compile. To keep a plan longer, copy it: the copy keeps the molecules and parameter sets of its
assessment in memory, and stays valid after the assessment is destroyed. Moving a plan copies it.
An assessment can be moved into a new object, which takes its plans, but not assigned.

`calculate(plan, candidate)` runs a plan with other values for its parameter set, still
without checking the molecules again; fitting parameters calls it many times. Make the candidate with
`parameterization::with_parameter_values()` from `plan.parameter_set()`, described in [Fitting
parameters](#fitting-parameters), and give it an ID of its own. The result reports that ID. A
candidate with other keys, entry order, or parameter names, one with the plan's own ID, or a plan whose
method has no parameters throws `std::invalid_argument`.

`calculation::estimate(plan, max_threads)` returns a `methods::ResourceEstimate` with the
plan's approximate peak working memory and number of operations; [Threads and
estimates](../guide/large-structures.md#threads-and-estimates) explains them.

## Results and errors

`calculation::ExecutionResult` has an `ExecutionStatus`, an optional `charges::ChargeSet`, the
rejections, the model that was used in `effective`, the `failure` of a calculation that failed, the
time spent on assessment and calculation, and the `input_warnings`. The status is `success`,
`no_executable_plan`, `numerical_failure`, or `cancelled`; failed and cancelled results contain no
charges.

`failure` is set exactly when the status is `numerical_failure`. A `calculation::CalculationFailure`
has its `methods::FailureKind` ([When a calculation fails](../guide/results.md#when-a-calculation-fails)
lists the kinds), the reason in `message`, the molecule index, and its location: the conformer, and
with cutoff or cover execution the atom whose fragment failed, numbered as in the input molecule.

Issues give where they are in a `core::IssueLocation`: an optional conformer index, the atom and bond
index the message names, the other atom of a pair it names, such as two atoms too close, and
`atom_indices` and `bond_indices` with every atom and bond the issue concerns.
`methods::PrerequisiteIssue`, `calculation::ExecutionIssue`, `calculation::InputIssue`,
`calculation::ChargeIssue`, `calculation::CalculationFailure`, `parameters::ClassificationIssue`,
`io::ImportIssue`, and `io::ResultDiagnostic` hold one in `location`. The `message` of an issue gives
the reason and may name atoms and bonds, numbered from one. It does not name the molecule or the
conformer; add them from the indices when you show the issue.

An `InputIssue` is a caution about an input molecule, such as [missing hydrogens](../guide/input.md),
with its kind, a message, the molecule index, and its location.
`AssessmentResult::input_warnings()` and `ExecutionResult::input_warnings` list them in molecule
order. They do not change which method is selected. `atoms_too_close` appears only in
`ExecutionResult::input_warnings`, when the executed method uses coordinates.

`ExecutionResult::charge_warnings` lists `ChargeIssue` values, cautions about the calculated charges,
such as [charges far from the formal charges](../guide/results.md#charges-that-are-probably-wrong). A
`ChargeIssue` has its kind, a message, the molecule index, and its location: the conformer, the atom
furthest from its formal charge, and every affected atom.

A `ChargeSet` has the method ID, the optional parameter-set ID, and the assignments. Methods that use
geometry give one assignment per conformer, the others one per molecule. Each `ChargeAssignment` has a
molecule index, an optional conformer index, and the charges in atom order.
[Results](../guide/results.md) explains assignments and atom order.

Invalid arguments throw `std::invalid_argument`, also from `assess()`. Accessors that check their
index, such as `Molecule::atom()` and `MoleculeCollection::at()`, throw `std::out_of_range`;
`operator[]` and indexing a returned `std::span` do not check, so give them a valid index.

Every reader throws `io::ParseError`, a `std::runtime_error`, for input it refuses, including
values a molecule cannot hold, such as a bond of an atom to itself:

```cpp
try {
    auto reader = chargefw::io::SdfReader{input, "ligands.sdf"};
    while (auto record = reader.next()) { /* ... */ }
} catch (const chargefw::io::ParseError& error) {
    if (error.kind() == chargefw::io::ParseErrorKind::no_records) { /* wrong file or format */ }
    std::println(stderr, "{}", error.what()); // ligands.sdf:5: record 1 ('x'): unknown element ...
}
```

`kind()` is the cause, one of the [kinds of the format
reference](../reference/formats.md#format-overview); later versions may add kinds, so give a
`switch` over them a `default` branch. `reason()` says why as text, and `location()` gives the
source name and, where the reader knows them, the line counted from one, the record index counted
from zero, and the record ID. The MOL, SDF, and MOL2 readers give the line and the record; the
molecule JSON reader the record; the PDB reader the line only for text that is not ASCII. The mmCIF
reader gives the line for most errors in the text of the file, such as a syntax error, and the data
block as the record for errors it finds while reading the atoms of that block. A reader whose stream
fails, such as a file that was not opened, throws a `std::runtime_error` that is not a `ParseError`.

A valid
assessment reports methods that do not apply as rejections, and `default_plan()` is null when none
applies; it has no status. `calculate()` reports failures and cancellation through the
`ExecutionStatus`. A method that cannot calculate throws a `methods::MethodFailure` with its kind
and reason, and `calculate()` reports it as `numerical_failure`. Charges that are not finite
numbers, such as those of singular equations, are `no_solution` there too; if you call
`Method::calculate()` yourself, they reach you as `charges::NonFiniteCharges`, a
`std::invalid_argument`. Any other exception from a method is an error in ChargeFW and reaches the
caller of `calculate()` as `std::logic_error`; `std::bad_alloc` when memory runs out reaches it
unchanged.

## Fixed ions

`AssessmentRequest::fixed_ions` keeps chosen atoms as fixed point charges, as described in
[Fixed ions](../guide/fixed-ions.md). Its `sources` pair a charge with a molecule index and an atom index
in the collection. Unlike the command line and Python, C++ takes the charges directly, not ion names from
the catalog. Leave it empty for ordinary calculations.

Each source must refer to a different atom, have a finite charge, and refer to an atom without bonds.
Every affected molecule needs at least one atom that is not a source, and at least one conformer, with
finite coordinates throughout. No atom that is not a source may sit exactly at a source's position. Invalid sources throw
`calculation::RequestError` with kind `invalid_fixed_ions`. With
sources, only methods that support fixed ions are assessed, and the formal charges of the source atoms do
not count toward the charge of the calculated atoms. A successful result contains the fixed charges at
their atoms, and `ExecutionResult::effective` records the sources.

A method called directly, through `Method::calculate()`, has no thread limit of its own. When its
system of equations has 1,500 or more unknowns, an expensive method uses the threads of the oneTBB
arena it is called from. Outside any arena, that is oneTBB's default concurrency, within any limit
your program has set for oneTBB, and not ChargeFW's one thread per core. To limit it, call it inside a
`oneapi::tbb::task_arena` of the size you want.

Code that calls a method directly, through `Method::calculate()`, passes fixed charges as a
`std::span<const methods::FixedPointSource>` after the parameter view in
`methods::CalculationInput`; each source has a position and a charge. The input refers to the
sources without copying them, so the source elements and their storage must stay valid for every
call that uses the input; the span object itself need not. Such code must check
`MethodRequirements::supports_fixed_point_sources` itself and pass an empty span to other methods,
set the target charge to the charge of the calculated atoms, supply finite charges and coordinates
with no source at an atom's position, and assemble the results; the method calculates only the atoms
it is given. The last argument, reference charges, is used by ChargeFW's cutoff and cover execution;
leave it empty.

## Methods and parameter sets

To look up a method by ID, use `methods::method_registry().find(id)`, which returns a pointer or
`nullptr` if the ID is unknown, or `.require(id)`, which returns a reference and throws
`std::invalid_argument` if the ID is unknown.

`methods::method_registry()` lists the built-in methods by descending priority, then ID, with their
metadata, notes, requirements, and option schemas. `MethodMetadata::recommended` tells whether the
method's charges are recommended for general use. `methods::to_string()` formats the declared time
and memory complexity, and `Method::estimate()` returns the approximate memory and operations of
one molecule of a given `TargetSize`. A method supports cutoff and cover when
`ResourceRequirements::supports_cutoff` and `supports_cover` are set. For a method that keeps the
total charge of every bonded part, `Method::reference_charges(input)` returns the reference charge of
each atom. For one that keeps only the total of the whole molecule, it returns `std::nullopt`, and
every atom's reference charge is an equal share of that total; see
[How cutoff and cover work](../guide/large-structures.md#how-cutoff-and-cover-work).

`methods::Method` is the interface of the built-in methods. You cannot add a method of your own:
requests select methods by ID from `methods::method_registry()`, which holds only the built-in
methods.

`parameters::load_default_parameter_sets()` loads the bundled parameter sets, and
`parameters::load_parameter_sets_json_directory()` the sets in another directory. Both group the
sets by method ID and order each method's sets by descending priority, then ID.
`parameters::load_parameter_set_json_file()` loads one file, and `load_parameter_set_json()` one set
from a `std::istream`, with an optional name for the stream. A file whose content they refuse throws
`parameters::ParseError`, a `std::runtime_error` declared in
`<chargefw/parameters/io/parse_error.h>`: its `kind()` is `malformed`, or `unsupported` for a file
of another format version, `reason()` says why, starting with the member of the file, and
`source_name()` names the file. A file that cannot be opened throws a `std::runtime_error` that is
not a `ParseError`, so catch `ParseError` first. So does an installation whose bundled sets are
missing. `save_parameter_set_json()` writes a set to a
`std::ostream` in the same format, which loads back as an equal set. The format lists the parameter
names once for all atom entries and once for all bond entries, so writing a set whose entries have
different names throws `std::invalid_argument`. These functions are declared in
`<chargefw/parameters/io/parameter_set_io.h>`. The [parameter-set
format](../reference/parameter-format.md) describes the files.

`parameters::compatible()`, declared in `<chargefw/parameters/models/parameter_set.h>`, tells whether
two sets have the same method, entry keys, and parameter names, in the same order, so that they differ
only in their values and descriptive metadata.

`<chargefw/parameters/io/parameter_data_paths.h>` declares
`parameters::bundled_parameter_directory()`, the directory with the bundled sets of the installed
library, and `parameters::default_parameter_directories()`, every directory
`load_default_parameter_sets()` searches.

## Fitting parameters

`chargefw::parameterization` provides the pieces for fitting parameter values to reference charges;
from Python, `fit()` does the whole fit, as [Fitting parameters](fitting.md) describes. It is
experimental and may change in any release, as [Versions and changes](../about/versions.md)
describes. Start from a
template:
`parameterization::make_parameter_template()`, declared in
`<chargefw/parameterization/parameter_template.h>`, makes one entry for every atom type and bond type
that occurs in a `PreparedMoleculeCollection` under the classifiers you choose, gives each entry the
parameter names you pass in a `ParameterNames`, and sets all values to zero. Pass the names the
method's `requirements()` lists, and the method ID in the metadata. Every atom of those molecules
matches an entry when the names include atom parameters, and every bond when they include bond
parameters. With `coordination_bonds` set, the template also has an entry with the
coordination classifier for every pair of atom types that a coordination bond of the molecules joins.
With the last argument, `groups`, set, the atoms of ionized groups get atom entries with the group
classifier, in front of the others (when the names include atom parameters); bond entries always use
the atom classifier, which cannot be the group classifier itself.

`parameter_layout()` and `parameter_values()`, declared in
`<chargefw/parameterization/parameter_vector.h>`, list the values of a set in a fixed order: the common
parameters, then each atom entry, then each bond entry, each with its parameters in stored order. Each
value is a `ParameterSlot` with its `ParameterScope`, entry index, and name. `with_parameter_values()`
copies a set with new values in that order and new metadata, keeping its keys, names, and method. Pass
such a copy to `calculation::calculate(plan, candidate)` to calculate with other values.

`normal_equations(plan, candidate, references, weights, max_threads)`, declared in
`<chargefw/parameterization/normal_equations.h>`, returns what a weighted least-squares fit of the
charges needs at the candidate's values, from exact derivatives. With the charges q, your
reference charges y, your weights w, and the derivatives J of the charges with respect to the values
of `parameter_layout(candidate)`, the result holds:

- `charges`: q;
- `sum_of_squares`: Σ (wᵢ (qᵢ − yᵢ))²;
- `gauss_newton`: Jᵀ diag(w²) J, one row and one column per value, row by row;
- `gradient`: Jᵀ diag(w²) (q − y), one per value.

Give one reference charge and one weight per charge, in the order of the result's assignments with the
charges of each assignment in atom order, fixed ions included. A weight of 0 leaves a charge out. Fixed
ions keep their prescribed charges, so they change only the sum of squares. The plan must use full
execution, and the method must have exact derivatives, as `has_exact_derivatives(method)` reports:
EEM, SQE, SQE+q0, and SQE+qp. The result is the same for any number of threads. Invalid arguments
throw `std::invalid_argument`. A calculation that fails throws `calculation::CalculationFailed`, whose
`failure()` is the `CalculationFailure` that `calculate()` would report. When the charges exist but the
sums or derivatives are not finite numbers, for example with very large weights,
`NonFiniteNormalEquations` is thrown; a fit cannot use these values.

`entry_counts(plan)`, declared in `<chargefw/parameterization/parameter_entries.h>`, counts
the calculated atoms and bonds that each entry of the plan's set matches; fixed ions are not counted,
and an entry with the coordination classifier counts the coordination bonds it matches. A
type with few atoms is poorly determined by your molecules. `single_bond_entries(plan)`
returns, for each atom entry, a `SingleBondEntry` with three facts about your molecules:
`single_bonded`, whether every atom of the entry has exactly one bond and none is bonded to another
atom with one bond; `bond_entries`, the bond entries of those bonds; and `exclusive_bonds`, whether
those bond entries match only such bonds of this entry. A coordination bond that the set matched
counts as a bond in all three. A molecule calculated with fixed ions is not looked at: its atom
entries are not single bonded, and the bond entries it uses are not exclusive. What follows from
them depends on the method.
In the SQE methods, such an atom exchanges charge only through its bond, so when the entry is single
bonded and has bond entries that are exclusive, the Python fitting profile holds its hardness and lets
the `kappa` of those bonds take up the difference.

## Progress and cancellation

Derive from `calculation::CalculationObserver` and pass it as the last argument of `calculate()` to
receive progress for the computation, each molecule or conformer, and the fragments of cutoff and cover,
or to cancel. The calculation does not take ownership of the observer. Callbacks may run on several
worker threads at once, so they must be thread-safe and must not throw. A cancelled calculation returns
no charges.
