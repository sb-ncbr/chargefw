# Python

The `chargefw` package reads molecules, calculates charges, and returns them as NumPy arrays.
[Installation](../getting-started/installation.md#python-package) describes how to install it, the
[examples](../examples/index.md) show complete scripts, and the
[Python API reference](../reference/python-api.md) lists every class and attribute.

```python
import chargefw

molecules = chargefw.io.read("molecules.sdf", format="sdf")
result = chargefw.calculate(molecules, method="eem", parameter_set="EEM_Cheminf_b3lyp_npa")
print(result.assignments[0].values)
```

Calculations run in the calling thread, but release Python's global interpreter lock while they work,
so several calculations can run at the same time in different threads.

## Reading molecules

`chargefw.io.read()` reads a file and `chargefw.io.parse()` reads text. Both need the format:
`"mol"`, `"sdf"`, `"mol2"`, `"molecule-json"`, `"pdb"`, or `"mmcif"`; the file extension is not used.
`chargefw.io.INPUT_FORMATS` lists them. `read()` also reads gzip-compressed files, such as
`structure.cif.gz`, which it recognizes by their content. Both read the whole input and return a
`MoleculeCollection`:

| Input | Molecules in the collection | Options |
| --- | --- | --- |
| MOL | One molecule with one conformer | |
| SDF, MOL2 | One molecule per record, one conformer each | |
| Molecule JSON | One molecule per entry | `conformers` |
| PDB | One molecule; models that match the first become conformers | `selection`, `bonds`, `conformers` |
| mmCIF | One molecule per data block with coordinates | `selection`, `bonds`, `conformers` |

For PDB and mmCIF, `selection` is `"all"` (default), `"polymers-and-ligands"`, or `"polymers"`;
`bonds` is `"hybrid"` (default), `"templates"`, `"explicit"`, or `"none"`; `conformers` is `"all"`
(default) or `"first"`. The [format reference](../reference/formats.md#pdb-and-mmcif-input) explains them,
and [Preparing input](../guide/input.md) what a molecule needs before a calculation.

`components` names a
[component dictionary](../guide/input.md#bonds-of-ligands-and-modified-residues) for the bonds of
ligands and modified residues in PDB and mmCIF input. Pass the path of its file for one call; the
file is then loaded in that call. To read many structures, load it once and pass the object:

```python
import chargefw_ccd

components = chargefw.io.ComponentDictionary(chargefw_ccd.path())
for path in ["1EHZ.cif", "1L2Y.cif"]:
    molecules = chargefw.io.read(path, format="mmcif", components=components)
```

Installing `chargefw[ccd]` alone does not change which bonds are read; only `components` does.

```python
molecules = chargefw.io.read("structure.cif", format="mmcif", selection="polymers-and-ligands")

for molecule in molecules:
    print(
        molecule.name,
        molecule.atom_count,
        molecule.bond_count,
        molecule.conformer_names,
        int(molecule.formal_charges.sum()),
    )
```

A reader that ignores part of a record says so in `molecule.import_warnings`, a tuple of
`chargefw.ImportIssue` with a `kind`, a `message`, and the file `line` when known. For example,
partial charges in a MOL2 or mmCIF file give `partial_charges_ignored`, and bonds to symmetry-related
copies in a crystal structure give `symmetry_connections_ignored`. Molecules created in Python have none.

```python
for issue in molecules[0].import_warnings:
    print(issue.kind, issue.message)
```

### Molecules from arrays

Build a `Molecule` directly when you have the data as arrays:

```python
molecule = chargefw.Molecule(
    atomic_numbers=[8, 1, 1],
    formal_charges=[0, 0, 0],
    bonds=[[0, 1, 1], [0, 2, 1]],
    coordinates=[[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]],
    name="water",
)
```

| Argument | Value |
| --- | --- |
| `atomic_numbers` | Integers of shape `(N,)`, 1 to 100 |
| `formal_charges` | Integers of shape `(N,)`; default all zero |
| `bonds` | Rows `(first_atom, second_atom, order)` of shape `(B, 3)`, with order 1, 2, or 3 |
| `coordinates` | Ångströms, shape `(N, 3)` for one conformer or `(C, N, 3)` for several |
| `name`, `atom_names`, `conformer_names` | Optional names |
| `atom_ids` | Optional IDs, strings or 64-bit integers; default the atom positions |
| `source_name`, `record_index`, `record_id` | Optional record of where the molecule came from |
| `coordination_bonds` | Optional rows `(first_atom, second_atom)` of shape `(C, 2)`: metal coordination, kept apart from `bonds` (see [Metal coordination](../reference/formats.md#metal-coordination)) |

ChargeFW copies the arrays and checks them: bonds of an atom to itself, repeated bonds, indices out of
range, non-integer values, and shapes that do not fit are errors. So is a coordination bond between two
atoms that a bond already joins. The molecule's arrays are read-only,
and `coordinates` always has the shape `(C, N, 3)`, with `C = 0` when there are none. Coordinates that
are not finite are kept, but methods that need geometry then reject the molecule.

`chargefw.MoleculeCollection` holds several molecules, in order, with an optional name. The molecules
and collections cannot be changed after they are created.

### Where atoms came from

Molecules read from a file have a `source_mapping` that links them back to the file:

- `source_mapping.atoms`: for every atom, its position in the file and its ID where the format has
  IDs;
- `source_mapping.conformers`: for every conformer, its model or record and the file sites of its atoms,
  with chain, residue, and atom labels, alternate location, and insertion code for PDB and mmCIF;
- `source_mapping.components`: for PDB and mmCIF, the residues, each with its name and atom indices;
- the format and the reading options that were used, and whether the file contained bonds.

A molecule built from arrays has `source_mapping` set to `None`, even when the arrays came from another
molecule. `molecule.atom_ids` holds the file's atom IDs, or the atom positions when the format has none.

### Periodic table

`chargefw.periodic_table` holds the elements by atomic number. Index it by number or by symbol to get an
`Element` with `atomic_number`, `symbol`, `name`, `period`, and `group`; `group` is 1 to 18, or `None`
for the lanthanides after La and the actinides after Ac (La and Ac are in group 3):

```python
symbols = [chargefw.periodic_table[number].symbol for number in molecule.atomic_numbers]
print(chargefw.periodic_table["Se"].atomic_number, "Fm" in chargefw.periodic_table)
```

## Calculating charges

`chargefw.calculate()` takes a molecule, a collection, or any iterable of molecules, and the following
keyword arguments:

| Argument | Value |
| --- | --- |
| `method` | Method ID or `Method`; default `None`, chosen automatically |
| `parameter_set` | Parameter-set ID or `ParameterSet`; requires `method` |
| `method_scope` | Methods automatic selection may use: `"recommended"` (default) or `"all"`, which adds the [methods not recommended](../guide/methods.md#available-methods) for general use; `"all"` cannot be combined with `method` |
| `method_options` | Options of the named method, such as `{"iters": 8}`; requires `method` |
| `parameter_matching` | `"strict"` (default) or `"permissive"`; see [permissive matching](../reference/parameter-format.md#strict-and-permissive-matching) |
| `execution` | `"auto"` (default), `"full"`, `"cutoff"`, or `"cover"`; see [Large structures](../guide/large-structures.md) |
| `radius` | Fragment radius in ångströms, at least `8.0`; required with `"cutoff"` and `"cover"`, optional with `"auto"` (default 12), not allowed with `"full"` |
| `cutoff_threshold` | Size of the largest molecule above which `"auto"` uses cutoff for [expensive methods](../guide/large-structures.md#what-chargefw-does-by-default); default `20_000` atoms, `"unlimited"` for no limit |
| `cover_threshold` | Size of the largest molecule above which `"auto"` uses cover for expensive methods; default `80_000` atoms, `"unlimited"` for no limit |
| `threads` | Maximum number of threads; by default, and with `0`, one per available processor core |
| `fixed_ions` | Residue names of ions to keep as fixed charges; see [below](#fixed-ions) |
| `settings` | The choices of an earlier plan, instead of the arguments that make them; see [One model for all molecules](#one-model-for-all-molecules) |
| `observer` | Receives progress and can cancel; see [Progress and cancellation](#progress-and-cancellation) |

Thresholds must satisfy `cutoff_threshold <= cover_threshold`. To remove both limits, pass
`cutoff_threshold="unlimited"` and `cover_threshold="unlimited"`; `cutoff_threshold="unlimited"`
alone is an error, `cover_threshold="unlimited"` alone keeps the cutoff limit.

Name both the method and the parameter set when results must be reproducible. Automatic selection, as
described in [Choosing a method](../guide/methods.md#choosing-a-method), is deterministic, but its order
is not a recommendation for a particular molecule.

### One model for all molecules

A single `calculate()` call uses one method, parameter set, and execution mode for all molecules it is
given. If they do not apply to one molecule of a collection, the calculation fails. Automatic selection
likewise chooses a model that applies to every molecule. `result.assignments_by_molecule` groups the
charges by input molecule:

```python
result = chargefw.calculate(molecules, method="eem", parameter_set="EEM_Cheminf_b3lyp_npa")

for molecule, assignments in zip(molecules, result.assignments_by_molecule, strict=True):
    for assignment in assignments:
        print(molecule.name, assignment.conformer_index, assignment.values)
```

To let every molecule get its own model, calculate them one by one; each call then selects
separately:

```python
for molecule in molecules:
    result = chargefw.calculate(molecule)
    print(molecule.name, result.plan.method.id, result.plan.execution.mode)
```

Separate calls also choose separately: when you calculate a series of structures one file at a
time, each can get another parameter set or execution mode. A structure of 19,500 atoms is calculated
in full, and one of 20,500 atoms with cutoff. To calculate later structures with the choices ChargeFW
made for the first one, pass its `result.plan.settings` as `settings`:

```python
first = chargefw.io.read("wild-type.cif", format="mmcif")
reference = chargefw.calculate(first, fixed_ions=chargefw.COMMON_IONS)

for path in ["mutant-1.cif", "mutant-2.cif"]:
    structure = chargefw.io.read(path, format="mmcif")
    result = chargefw.calculate(structure, settings=reference.plan.settings)
```

The settings hold the method, the parameter set, the value of every method option, the parameter
matching, the execution mode with its radius, and the fixed-ion names you requested, also those not
found in the first structure. `calculate()` uses exactly these. If they do not apply to a structure,
for example because the parameter set has no values for one of its atoms, it raises
[`NoExecutablePlanError`](#errors) instead of choosing something else. If every choice is already
named in your call, you do not need settings.

`settings` cannot be combined with `method`, `parameter_set`, `method_scope`, `method_options`,
`parameter_matching`, `execution`, `radius`, or `fixed_ions`. You can still pass `threads`. The
execution mode stays the same for every structure: settings from a structure that was calculated in
full also calculate a structure of 100,000 atoms in full, with a warning and the memory that
requires (see [Large structures](../guide/large-structures.md)). If your structures differ that much
in size, or you want any other choice, name the arguments in the call instead of passing settings.

### Fixed ions

`fixed_ions` takes residue names such as `["MG", "CA"]`, or `chargefw.COMMON_IONS` or
`chargefw.ALL_IONS`. Each selected residue must be a single atom of the ion's element, without bonds;
names that are not in the structure are ignored. [Fixed ions](../guide/fixed-ions.md) describes the
model and the catalog.

```python
result = chargefw.calculate(
    molecules, method="sqeqp", parameter_set="SQEqp_Schindler2021_CCD_gen", fixed_ions=["MG"]
)
```

## Results

`calculate()` returns a `CalculationResult`:

| Attribute | Content |
| --- | --- |
| `assignments` | All sets of charges, as `ChargeAssignment` values |
| `assignments_by_molecule` | The same, grouped by input molecule |
| `plan` | The method, parameter set, options, execution mode and radius, and warnings that were used; `plan.settings` calculates other molecules with the same choices |
| `requested` | What was requested |
| `molecules` | The input molecules |
| `status` | `"success"`, or the reason for a failure |
| `rejections` | Rejected methods and parameter sets with reasons |
| `input_warnings` | Cautions about the input molecules, such as [missing hydrogens](../guide/input.md) |
| `charge_warnings` | Cautions about the calculated charges, such as [charges far from the formal charges](../guide/results.md#charges-that-are-probably-wrong) |
| `failure` | Why a numerical failure gave no charges, a `CalculationFailure`; otherwise `None` |
| `timings` | Time spent selecting and calculating |

A `ChargeAssignment` has the charges in `values`, a read-only NumPy `float64` array in atom order, and
`molecule_index`, `conformer_index` (`None` for methods without geometry), `source`, and `atom_ids`.
`numpy.asarray(assignment)` also returns the charges. [Results](../guide/results.md) explains
assignments, conformers, and atom order.

`result.assignment(molecule_index=0, conformer_index=1)` returns one assignment. For methods that
use geometry, `conformer_index` is required, also for molecules with one conformer; for the other
methods, omit it.

With fixed ions, `result.requested.fixed_ions` holds the names you passed and
`result.plan.fixed_ions.sources` the ions that were fixed, each with its residue name in
`component_id`, its molecule and atom index, and its charge.

### Warnings

ChargeFW returns charges also when it finds a problem that can make them wrong. `calculate()`, and
for problems in the file `chargefw.io.read()` and `chargefw.io.parse()`, then raise a Python
warning, which Python prints with the line of your code that called ChargeFW:

```text
script.py:4: InputWarning: molecule 1 ('1CRN'): the molecule contains carbon but no hydrogen atoms; if its hydrogens were not added, add them before calculating (hydrogens_missing; see result.input_warnings)
  result = chargefw.calculate(molecules, method="eem")
```

| Warning | Raised for |
| --- | --- |
| `chargefw.InputWarning` | `hydrogens_missing` and `atoms_too_close` by `calculate()`; `unbonded_residue_atoms`, `symmetry_connections_ignored`, `bond_orders_unknown`, and `component_entries_rejected` by reading |
| `chargefw.ChargeWarning` | `charge_out_of_range` by `calculate()`: the charges are probably wrong |

Both derive from `chargefw.ChargeFWWarning`. A call that finds the same problem in several molecules
raises one warning that counts them. Other cautions, such as partial charges in the file that
ChargeFW does not use, raise no warning. Every caution, with the atoms it concerns, is recorded in
`molecule.import_warnings`, `result.input_warnings`, `result.charge_warnings`, and
`result.plan.warnings`. A calculation that fails raises its [error](#errors) instead of warnings;
the cautions are in the error's `result`.

Python's warning filters hide a warning or turn it into an exception:

```python
import warnings

warnings.simplefilter("ignore", chargefw.InputWarning)
warnings.simplefilter("error", chargefw.ChargeWarning)
```

### Errors

Invalid arguments raise `TypeError` or `ValueError`, a file that cannot be opened raises `OSError`,
and a calculation that runs out of memory raises `MemoryError`. ChargeFW's own errors derive from
`chargefw.ChargeFWError`.

Molecules or a parameter set that `chargefw.io.read()`, `chargefw.io.parse()`, or
`chargefw.read_parameter_set()` cannot read raise `chargefw.ParseError`, which is also a
`ValueError`:

```python
try:
    molecules = chargefw.io.read("ligands.sdf", format="sdf")
except chargefw.ParseError as error:
    print(error.kind)  # malformed
    print(error.reason)  # unknown element symbol 'Xx'
    print(error.line)  # 5
    print(error.line_text)  #     0.0000    0.0000    0.0000 Xx  0  0
```

`kind` is the cause as a code, one of the [kinds of the format
reference](../reference/formats.md#format-overview), and `reason` says why as text. For a parameter
set, `kind` is `"unsupported"` when the set is for a method ChargeFW does not have or in a format
version this version of ChargeFW does not read, `"invalid_encoding"` when the file is not UTF-8, and
otherwise `"malformed"`.

`source_name`, `line`, `record_index`, and `record_id` say where, as far as the reader knows. `line`
counts from one and `record_index` from zero. MOL, SDF, and MOL2 files give the line and the record;
molecule JSON gives the record; PDB gives the line only for text that is not ASCII. mmCIF gives the
line for most errors in the text of the file, such as a syntax error, and the data block as the
record for errors found while reading the atoms of that block. A file that `chargefw.io.read()`
cannot read as UTF-8 gives the line. `line_text` is the text of that line without its line ending.
Fields that are not known are `None`; `line_text` is also `None` when the input ends before the line
or the file could not be decoded.

A request for `assess()` or `calculate()` that is invalid in itself raises
`chargefw.RequestError`, which is also a `ValueError`:

```python
try:
    result = chargefw.calculate(molecules, method="eem", execution="cutoff")
except chargefw.RequestError as error:
    print(error.kind)  # invalid_execution
    print(error.reason)  # cutoff and cover execution require a radius
```

`kind` is one of the [kinds of an invalid request](../guide/results.md#when-a-request-is-invalid),
and `reason` is also the message. For `"invalid_method_option"`, `option` is the ID of the option
when the error concerns one option, and otherwise `None`. An argument of the wrong type, such as
`method_options=["iters"]`, is still a `TypeError`. A value outside a fixed set of names, such as an
unknown `execution`, is a plain `ValueError`, and so is a negative `threads`. An option value of a
type the method does not declare, such as `method_options={"iters": "many"}` for PEOE, is a
`RequestError`.

A calculation that fails raises a `chargefw.CalculationError`:

- `NoExecutablePlanError`: no method and parameter set apply with the requested settings;
- `NumericalFailureError`: the calculation failed, for example did not converge;
- `CalculationCancelledError`: the calculation was cancelled.

The message of `NoExecutablePlanError` names the first five rejected methods or parameter sets, each
with its first reason:

```text
no method and parameter set apply to the molecules:
  method 'peoe': molecule 1 ('1L2Y'): the method supports only molecules in which every bonded part has zero total formal charge
```

The message of `NumericalFailureError` names the molecule, the conformer, and with cutoff or cover
execution the atom whose fragment failed, then the reason:

```text
molecule 1 ('pair'), conformer 2: the calculation gave charges that are not finite numbers, for example because its equations have no unique solution; check the geometry or use another parameter set
```

`error.result.failure` gives the same as fields: its `kind`, such as `"no_solution"`, the reason in
`message`, `molecule_index`, `conformer_index`, and `atom_index`.

The exception's `result` holds the complete result, with every reason; it can still be written as
result JSON:

```python
try:
    result = chargefw.calculate(molecules, method="qeq", parameter_set="QEq_original")
except chargefw.CalculationError as error:
    chargefw.io.write("failed-result.json", error.result, format="result-json")
    raise
```

The message of a reason does not name the molecule, conformer, method, or parameter set: the molecule
and the conformer are those at `molecule_index` and `conformer_index`, and the method and parameter
set are those of the rejection. The
`molecule_index`, `atom_index`, `bond_index`, and `conformer_index` of a reason count from zero; the
numbers in its message count from one.

## Writing results

`chargefw.io.write()` writes a result to a file and `chargefw.io.dumps()` returns it as text. The format
is `"result-json"`, `"mol2"`, `"mmcif"`, or `"pqr"`; `chargefw.io.OUTPUT_FORMATS` lists them:

```python
chargefw.io.write("charged.cif", result, format="mmcif")
chargefw.io.write("charged.mol2", result, format="mol2")
```

An mmCIF file can hold the charges of several methods for the same molecules. Pass the results as a
list; each becomes a separate charge set:

```python
sqeqp = chargefw.calculate(molecules, method="sqeqp")
eem = chargefw.calculate(molecules, method="eem")
chargefw.io.write("charged.cif", [sqeqp, eem], format="mmcif")
```

The other formats hold one result. The [mmCIF reference](../reference/formats.md#mmcif) lists the rules.

`write()` creates a new structure from the atoms and bonds that were calculated. To write the PDB or
mmCIF input with the charges added instead, use `chargefw.io.annotate()`:

```python
molecules = chargefw.io.read("structure.cif", format="mmcif", selection="polymers")
result = chargefw.calculate(molecules)
chargefw.io.annotate("structure-charged.cif", result)
```

The result keeps the text of the input, so `annotate()` needs neither the input file nor
`molecules`. It also takes a list of results. Charges that are already in the input are an error
unless you pass `if_exists="replace"`, or `if_exists="append"` to keep them and add the new charge
sets after them. `annotate()` raises [`OutputError`](#writing-results) for molecules that were not
read from one PDB or mmCIF input, and for charges it may not replace. [Charges added to
the input structure](../reference/formats.md#charges-added-to-the-input-structure) describes the
file.

MOL2 and mmCIF can be written for input in any format, but only for molecules with coordinates; PQR
only for a structure read from PDB or mmCIF, with one model. [Choosing an output
format](../guide/results.md#choosing-an-output-format) compares the formats, and the [format
reference](../reference/formats.md#charge-output) describes them. A file that cannot be written
raises an `OSError`, such as `PermissionError`. A failed write can leave an incomplete file, but the
result itself stays usable.

A result the format cannot hold raises `chargefw.OutputError`, which is also a `ValueError`, before
anything is written:

```python
try:
    chargefw.io.write("ligands.mol2", result, format="mol2")
except chargefw.OutputError as error:
    print(error.kind)  # missing_coordinates
    print(error.molecule_index)  # 2
    print(error)  # molecule 3: MOL2 output requires coordinates
```

`kind` is the cause as a code, one of the [kinds of the format
reference](../reference/formats.md#charge-output), and `reason` says why as text. `molecule_index`
is the molecule the error concerns, or `None` when it concerns the whole result. Where the error
concerns them, `conformer_index`, `atom_index`, `other_atom_index`, `bond_index`, `atom_indices`,
and `bond_indices` say where in the molecule, as for an [issue](../reference/python-api.md#issues).
All count from zero; the message counts from one. The `attach_charges()` functions for
[RDKit](#rdkit) and [Gemmi](#gemmi) raise it too, for a target that changed or already has charges,
or for a failed calculation.

A format name that ChargeFW does not know raises a `ValueError` that is not an `OutputError`. A
failed result can still be written as result JSON, with its reasons.

Record and atom IDs are strings or 64-bit integers; NumPy integers are converted to Python integers.
Result JSON keeps integer IDs as numbers. MOL2 and mmCIF write them as text where the format needs a name.

## Methods and parameter sets

`chargefw.methods` and `chargefw.parameter_sets` look up methods and parameter sets by ID. Both list
their entries in the order automatic selection tries them: methods as in the [method
table](../guide/methods.md#available-methods), parameter sets grouped by method. Pass the ID or the
object to `calculate()`:

```python
eem = chargefw.methods["eem"]
print(eem.full_name, eem.time_complexity, eem.requires_coordinates, eem.supports_cover)

for parameter_set in eem.parameter_sets.values():
    print(parameter_set.id, parameter_set.name)

iterations = chargefw.methods["peoe"].options["iters"]
print(iterations.default, iterations.minimum, iterations.maximum)
```

A `Method` has its name, publication, `notes`, `recommended`, `requires_coordinates`,
`requires_bonds`, `time_complexity` and `memory_complexity`, `supports_cutoff`, `supports_cover`,
`supports_fixed_ions`, `options`, and
`parameter_sets`. A method that requires coordinates
needs finite coordinates for every conformer and gives one assignment per conformer. These attributes
describe the method in general; whether it applies to particular molecules shows only when you
calculate or [assess](#assessing-before-calculating). `formal` and `dummy` are not charge models: they
return the formal charges and zeros.

A `ParameterSet` has its metadata and `atom_keys` and `bond_keys`, the atom and bond types it has values
for, in the order they are matched:

```python
peptide = chargefw.parameter_sets["SQEqp_Schindler2021_PUB_pept"]
for key in peptide.atom_keys:
    print(key.element, key.classifier, key.type)
for key in peptide.bond_keys:
    print([(atom.element, atom.type) for atom in key.atoms], key.classifier, key.type)
```

Element `"*"` matches every element. The [parameter-set format](../reference/parameter-format.md)
explains classifiers and types.

To use a parameter set from your own file, read it with `chargefw.read_parameter_set()` and pass the
result together with its method:

```python
my_set = chargefw.read_parameter_set("my_eem_set.json")
result = chargefw.calculate(molecules, method=my_set.method, parameter_set=my_set)
```

The set's ID must differ from the IDs in `chargefw.parameter_sets`; reading a file that reuses one
raises `ValueError`, and a file that does not follow the format raises `chargefw.ParseError`. Such a
set is not added to `chargefw.parameter_sets`; results report it in `plan.parameter_set`.

`chargefw.write_parameter_set(path, parameter_set)` writes any parameter set, bundled or your own, to a
JSON file in the same format. Pass a `ParameterSet` object, not its ID; for a bundled set, use
`chargefw.parameter_sets["EEM_Baek1991"]`.
To fit the values of a parameter set to your own reference charges, see
[Fitting parameters](fitting.md).

## Assessing before calculating

`chargefw.assess()` takes the same molecules and arguments as `calculate()`, without `observer`, and
checks which methods and parameter sets apply, without calculating. Use it to see the reasons for
rejections, compare the possible plans, or calculate several plans without preparing the molecules
again; the [parameter-set comparison example](../examples/compare_parameter_sets.md) does that.

```python
assessment = chargefw.assess(molecule, method="eem", execution="full")

for plan in assessment.plans:
    print(plan.method.id, plan.parameter_set.id, plan.execution.mode, plan.warnings)

if assessment.default_plan is None:
    for rejection in assessment.rejections:
        for issue in rejection.issues:
            print(rejection.method.id, issue.kind, issue.message)
```

An `Assessment` has the possible `plans` in selection order, the `rejections`, the `default_plan`
that `calculate()` would use, the `input_warnings` of all molecules, and the time taken in `seconds`. A `Plan` has its method, parameter
set, all option values, `execution` with the execution mode and radius, and warnings.
`plan.parameter_set` is `None` for methods without parameter sets.

`plan.calculate()` calculates the molecules the plan was assessed with; they are not prepared
again. A plan estimates its memory and number of operations before you run it:

```python
plan = assessment.default_plan
if plan is not None:
    estimate = plan.estimate(threads=4)
    print(estimate.memory_bytes / 2**30, estimate.operations)
    result = plan.calculate(threads=4)
```

[Threads and estimates](../guide/large-structures.md#threads-and-estimates) explains the numbers.
`threads=None` in `estimate()` and `calculate()` uses the `threads` of the assessment; another value
overrides it for that call.

A plan keeps its molecules and stays usable after the assessment is deleted. Several threads can
calculate the same plan at once. To calculate other molecules with the choices of a plan, pass
`plan.settings` as `settings` to `calculate()` or `assess()`, as described in
[One model for all molecules](#one-model-for-all-molecules).

## Progress and cancellation

Pass a subclass of `chargefw.CalculationObserver` as `observer` to `calculate()` or `plan.calculate()`
to receive progress and to cancel:

```python
from threading import Event, Lock

import chargefw


class RecordingObserver(chargefw.CalculationObserver):
    def __init__(self) -> None:
        self.events: list[chargefw.CalculationProgress] = []
        self.cancellation = Event()
        self.lock = Lock()

    def on_progress(self, progress: chargefw.CalculationProgress) -> None:
        with self.lock:
            self.events.append(progress)

    def cancelled(self) -> bool:
        return self.cancellation.is_set()


observer = RecordingObserver()
result = chargefw.calculate(molecule, method="qeq", parameter_set="QEq_original", observer=observer)
```

Each `CalculationProgress` has a `phase`: `"computation_started"`, `"target_started"`,
`"fragment_progress"`, `"target_finished"`, or `"computation_finished"`. A target is one conformer of a
molecule for methods that use geometry, and one molecule for the others. Fragment progress comes only
from cutoff and cover, at limited frequency. The event also has the execution mode, method ID, target
and fragment counts, molecule and conformer index, and elapsed seconds; fields unrelated to the phase are
zero or `None`.

`on_progress()` can be called from several worker threads, in any order; it holds the global interpreter
lock, but protect shared state with a lock as above. An exception in it is reported through
`sys.unraisablehook` and does not stop the calculation. Selection before the calculation sends no
progress.

When `cancelled()` returns true, ChargeFW stops before the next molecule, conformer, or fragment and
raises `CalculationCancelledError`; its result has status `"cancelled"` and no charges.

## RDKit

`pip install "chargefw[rdkit]"` installs the RDKit integration in `chargefw.io.rdkit`.

```python
from chargefw.io import rdkit as chargefw_rdkit

molecule = chargefw_rdkit.from_mol(rdkit_molecule, bond_conversion="single")
result = chargefw.calculate(molecule, method="qeq", parameter_set="QEq_original")
chargefw_rdkit.attach_charges(rdkit_molecule, result)
```

`from_mol()` copies an RDKit molecule as it is: it does not sanitize, add or remove hydrogens,
protonate, or generate coordinates. Every hydrogen must be an explicit atom; call `Chem.AddHs()`
first for molecules from SMILES. A 2D conformer, such as one from `Compute2DCoords()`, is an error,
because a 2D layout is not a geometry: embed 3D coordinates, remove the conformers for methods that
need no geometry, or mark a real flat geometry with `conformer.Set3D(True)`. RDKit also marks a
conformer 2D when it reads a flat molecule from a molfile that declares no dimension. By default,
only single, double, and triple bonds are accepted. `bond_conversion="single"` turns aromatic and
dative bonds into single bonds, as ChargeFW's file readers do with aromatic bonds; other bond types,
such as ionic, hydrogen, or zero-order bonds, remain errors. A molecule that `from_mol()` refuses
raises a `ParseError` with `kind` `"unsupported"` and the `source_name` you gave.

`attach_charges()` stores the charges of one assignment as a double property of each atom, named by
`property_name` (default `ChargeFWPartialCharge`), and as a property list that RDKit writes to SD files.
Existing properties of that name are an error unless you pass `if_exists="replace"`.

Pass the molecule that was given to `from_mol()`, or a copy of it, and do not change it in between: the
charges are matched to its atoms by index and describe the molecule as it was read. ChargeFW refuses a
molecule whose atom count, elements, or formal charges no longer match. It does not check bonds or
coordinates, so reordered atoms of the same element, changed bonds, or new coordinates go unnoticed:
the charges then sit on the wrong atoms or belong to another structure.

`molecule_index` selects the input molecule (default `0`). If you omit `conformer_index` and that
molecule has one set of charges, it is used. Otherwise, pass `conformer_index`: the conformer's
position in the ChargeFW molecule, counted from 0, not the RDKit conformer ID. Selection follows `result.assignment()`,
with the same errors; see {ref}`selecting-an-assignment`.
When selection fails, the RDKit molecule is left unchanged. The property belongs to the molecule,
not to a conformer, so keep separate copies or property names to store several sets of charges.

## Gemmi

ChargeFW reads PDB and mmCIF files without the Gemmi Python package. To convert Gemmi objects, install
the integration with `pip install "chargefw[gemmi]"`. `chargefw.io.gemmi` can be imported
without it; its functions then raise an `ImportError` that says what to install.

```python
import chargefw.io.gemmi

molecules = chargefw.io.gemmi.from_document(document)
result = chargefw.calculate(molecules, method="qeq", parameter_set="QEq_original")

charged = chargefw.io.gemmi.to_document(result)
charged.write_file("charged.cif")

# Or add the charges to the original document, keeping all its other data.
chargefw.io.gemmi.attach_charges(document, result)
document.write_file("charged-with-source-metadata.cif")
```

`from_document()` and `from_structure()` write the Gemmi object as mmCIF text and read it with
ChargeFW's own reader, so the `selection`, `bonds`, and `conformers` options behave as for files.

For a structure read from a file, use `from_document()` for mmCIF, or `chargefw.io.read()`. They use
the bonds the file records, such as the bonds of ligands, of disulfide bridges, and of the hydrogens a
preparation tool added:

```python
document = gemmi.cif.read("structure.cif")
molecules = chargefw.io.gemmi.from_document(document)  # bonds="hybrid" by default

molecules = chargefw.io.read("structure.pdb", format="pdb", bonds="hybrid")
```

`from_structure()` is for a structure you changed with Gemmi after reading it, for example by removing
waters or keeping one chain, or one you built. `source_mapping` links each charge back to the Gemmi
atom: `site.position` is the index of the atom when you go through the structure's models, chains,
residues, and atoms in order. Atoms that ChargeFW did not read, such as other alternate locations or
atoms left out by `selection`, are skipped. For the prepared Trp-cage miniprotein
[1l2y-h.cif](../guide/1l2y-h.cif):

```python
import chargefw
import chargefw.io.gemmi
import gemmi

structure = gemmi.read_structure("1l2y-h.cif")
structure.remove_waters()  # or any other change you make with Gemmi

molecules = chargefw.io.gemmi.from_structure(structure)
result = chargefw.calculate(molecules, method="sqeqp")
assignment = result.assignment(molecule_index=0, conformer_index=0)
sites = molecules[0].source_mapping.conformers[assignment.conformer_index].sites

# The Gemmi residue and atom of every site, in the order of site.position
gemmi_atoms = [
    (residue, atom)
    for model in structure
    for chain in model
    for residue in chain
    for atom in residue
]
residue, atom = gemmi_atoms[sites[0].position]
print(residue.name, residue.seqid.num, atom.name, f"{assignment.values[0]:+.3f}")

# Total charge of each residue
for component in molecules[0].source_mapping.components[:3]:
    residue, _ = gemmi_atoms[sites[component.atom_indices[0]].position]
    charge = assignment.values[component.atom_indices].sum()
    print(residue.name, residue.seqid.num, f"{charge:+.3f}")
```

```text
ASN 1 N -1.048
ASN 1 +0.195
LEU 2 +0.078
TYR 3 +0.058
```

Build the atom list from the structure you passed to `from_structure()`. If you change the structure
afterwards, the positions no longer match.

`from_structure()` takes bonds from ChargeFW's residue templates and from the links between residues
that a `gemmi.Structure` keeps in `structure.connections`. With `bonds="hybrid"`, the default,
covalent links and disulfide bridges are added to the template bonds as single bonds.
`bonds="templates"` leaves the links out, and `"none"` reads no bonds. PDB `CONECT` records, which
Gemmi keeps in `structure.conect_map`, are not used. Templates cover common amino acids, nucleotides,
and water, so a ligand or modified residue gets no bonds within it unless you pass a component
dictionary as `components`; links in `structure.connections` still connect it to other residues. This matters wherever bonds are used: in methods that work on
bonds, such as the SQE methods and the topology-based methods, and in parameter sets whose atom types
depend on bonds. Such a calculation fails, or proceeds with the incomplete bonds without a warning. For a
structure with ligands, pass `components`, use `from_document()` or `chargefw.io.read()`, or a method that uses only
coordinates with a parameter set that types atoms by element alone, such as QEq.

`to_document()` creates a new mmCIF document, the same as `chargefw.io.dumps(..., format="mmcif")`; it
does not copy other data of the input.

`attach_charges(document, result)` adds the charges to the document that was passed to
`from_document()`. Both functions also take a list of results for the same molecules, one charge set
each. Do not change the document between `from_document()` and `attach_charges()`: the charges are
matched to its atoms by `_atom_site.id` and describe the structure as it was read. ChargeFW refuses a
document whose blocks, atom sites, IDs, models, elements, labels, coordinates, or formal charges no
longer match, and leaves it unchanged; it does not check other data, such as occupancies and B factors.
Existing charge data is an error unless you pass `if_exists="replace"` or `if_exists="append"`. The
function replaces the document's blocks, so get block objects such as `document.sole_block()` again
afterwards.
