# ChargeFW TODO

This file lists unfinished product, integration, scientific-qualification, distribution, and project
infrastructure work. Implemented behavior is documented under [`docs/`](docs/), and developer and release
procedures are in [DEVELOPMENT.md](DEVELOPMENT.md) and [RELEASING.md](RELEASING.md).

## Distribution

- [ ] When Gemmi releases a version that builds with nanobind 3 or has CPython 3.15 wheels
  ([project-gemmi/gemmi#471](https://github.com/project-gemmi/gemmi/issues/471)), move the
  Gemmi pins to it (`pyproject.toml`, `cmake/dependencies.cmake`, the CI and container installs, and
  the license notice) and remove the nanobind build constraint from `tests/python/build-constraints.txt`,
  `pyproject.toml`, `docker/Dockerfile.fedora-45`, the installation guide, and RELEASING.md.

- [ ] Set the `Development Status` classifier in `pyproject.toml` to `5 - Production/Stable` in the
  release that is announced; until then it stays `4 - Beta`.

- [ ] Publish the Figshare item before the ChargeFW publication, and add a badge with its DOI to
  `README.md`.

## Integrations

- [ ] ACC III migration: the development ACC runs on ChargeFW 3, and production still uses
  ChargeFW2. Outside ChargeFW, the Mol* partial-charges extension should read `parameter_set` of
  charges dictionary 1.1; until it does, ACC writes `method/parameter set` into `method` for its
  viewer.

## Parameterization

- [ ] Fit to several targets at once: electrostatic potentials at points, and the response of the
  charges to external charges, which needs a second plan with fixed sources. The targets share one
  parameter layout (`parameters::compatible()`); `fit()` takes a list of them and reports diagnostics
  per target, and `fit(evaluator, references)` stays the shorthand for one charge target. Planned for
  3.1.0: branch `multi-target` holds the difference normal equations, their Python binding, and
  explicit per-atom fixed charges in `fixed_ions`, which need a new attribute in `RequestedCalculation`
  and `CalculationSettings`.
- [ ] Charged groups: find resonance groups and formal charges shared within them (carboxylate,
  guanidinium) from the bond graph into `features::TopologyFeatures`, independent of atom order and of
  the resonance form in the input; add an ionic-group atom classifier and a resonance bond
  classification; and give SQE with shared initial charges its own method ID, because sets fitted with
  sharing are valid only with it. Decide first which groups count.
- [ ] Profile `fit()` with many small molecules: a fit to 25,628 fragments of at most 257 atoms used
  about 6 of 16 cores. Measure where the time goes before changing anything.
- [ ] Investigate an atom classifier that sees beyond the first neighbors, such as the neighbors' bond
  orders and formal charges or the second shell, as a new classifier value. Hydroxyl oxygens of
  carboxylic acids and of alcohols share every first-neighbor type. Whether it is worth adding depends
  on the accuracy finer types can give, which is still to be measured.
- [ ] Let SQE, SQE+q0, and SQE+qp move charge along the coordination bonds that molecules now carry
  (read from mmCIF `metalc` and PDB `LINK` to a metal, never inferred), so that a bound metal can
  exchange charge with its ligands instead of being held as a fixed ion. Other methods keep ignoring
  them. Planned: a coordination bond entry keyed by metal and donor element that only coordination
  bonds match and that gives kappa; a coordination bond without such an entry, or touching a selected
  fixed ion, is dropped, and the result records each one as used or dropped with the reason; atom
  types keep ignoring coordination bonds; a metal with kept coordination bonds needs atom
  parameters and an input formal charge. Two places that rebuild molecules drop the coordination
  bonds today and must remap them: the fixed-ion partition when ions are selected
  (`src/calculation/fixed_charge_partition.cpp`) and the cutoff and cover fragments
  (`src/features/spatial_fragment.cpp`). Writing `metalc` rows to generated mmCIF is not done.
