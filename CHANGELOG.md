# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- `ScenarioReductionBlock::set_nb_reduced()` and `get_nb_reduced()`, the
  number K of representatives as a datum of the reduction problem, which
  `DiscreteScenarioSet::init_representative_pool()` sets for its Solver

### Changed

- the makefiles give the shared library of the module by default, a DLL on
  Windows, as CMake does, and its objects with `SMSppSTATIC` [see
  `lib/makefile-shared` of SMS++]

- the library is kept in whoever links it by a source that calls its
  `SMSpp_force_load_` function, the tests and the tools take the static
  libraries whole by the `WHOLE_ARCHIVE` feature of CMake and copy the DLLs
  next to them only where there are any, and the installed run-time path is
  the one of `smspp_install_rpath()`, with no test on the system or on the
  compiler [see `SMSppModule.cmake` of SMS++]; CMake 3.24 or later is needed

### Fixed

- `ScenarioGenerator::new_ScenarioGenerator()` reads its factory, which
  `MultiStageScenarioGenerator` shares, by `SMSpp_find_or_load()` of SMS++,
  which loads the plugin that registers a class that the program does not
  link (e.g., `DiscreteScenarioSet`), as the factories of the core do

- the `StochasticBlock` built with an inner `Block` is its father, as with
  `set_inner_block()`: the constructor put it among its sub-`Block`s, and
  its destructor deletes it, without making itself its father, so that the
  `Modification`s of the inner `Block` did not reach it; `StochasticBlock_test`
  checks it

- `DiscreteScenarioSet::compute_scenario_distance()` throws
  `std::invalid_argument` if a component of either scenario is not finite,
  instead of giving NaN, the difference of two infinite components

- `ScenarioGenerator::new_ScenarioGenerator()` reads the factory of
  `ScenarioGenerator` under the shared lock of the factories of SMS++
  (`SMSpp_factory_mutex()`), as `new_Block()` and `new_Solver()` do, and
  constructs the object out of it, while before it read it with no lock,
  racing with a plugin that registers a class in it, which a thread may be
  loading meanwhile under the exclusive lock

- `DiscreteScenarioSet::init_representative_pool()` removes and deletes
  the Solver of its ScenarioReductionBlock, since the `clear()`-ed
  BlockSolverConfig that it applies at the end is the very one that has
  registered them, while before a clone made apart removed nothing [see
  `BlockSolverConfig::apply()` of SMS++]

- `DiscreteScenarioSet::init_representative_pool()` works with a Solver:
  the pool is the whole set, with its weights, while the Solver reads it
  (before, it was emptied first, so that the Solver threw), the Solver is
  told K by the `ScenarioReductionBlock` and is detached and deleted
  afterwards, the representatives are chosen among all the scenarios also
  after an earlier restriction, and a reduction is given back by a later
  call only with the same K and the same configuration (before, the cached
  one was lost, leaving the pool empty, or reused for any K)

- the documentation of `ScenarioGenerator::new_ScenarioGenerator()` no
  longer tells to register a class name with parentheses by
  `SMSpp_insert_in_factory_cpp_0`, which pastes the name into that of its
  force-load function, but points to the `_t` macros for a template

- the exponent `ell` of `DiscreteScenarioSet` (`get_ell()`, `set_ell()`) is
  1 by default, the Kantorovich distance that `ScenarioReductionSolver`
  minimizes, rather than 2, which no Solver used; its documentation gives
  the formula of the Wasserstein distance between the scenarios and their
  representatives, and the sources (Dupacova, Groewe-Kuska and Roemisch
  2003, Heitsch and Roemisch 2003)

- the documentation of `DiscreteScenarioSet::init_representative_pool()`
  and `set_config()` says how the representatives and their weights are
  chosen, with a Solver and without, and which configurations are accepted

- `test_imssg` discards on purpose the value it reads only to see the
  exception

## [0.10.0] - 2026-11-16


### Fixed

- the two testers use `smspp_terminate()` of the core, with which each aborts
  with a message when `std::terminate()` is called with no exception, e.g.,
  by the destructor of a `std::thread` that can still be joined, where
  rethrowing the null exception crashed

- the installed module `smspp.stochasticblock` could not be imported, since
  its package gave the interface of the module the target of the library by
  its name in the build tree, which an installed package does not have

## [0.9.0] - 2026-11-03

### Added

- the makefiles build the C++20 module `smspp.stochasticblock` when
  `SMSppMOD` is not empty (e.g., `make SMSppMOD=1`), with clang++ 16 or
  later [see `lib/makefile-mod` of SMS++]

- the C++20 module `smspp.stochasticblock` (`src/StochasticBlock.cppm`),
  which exports every name that the headers declare at namespace scope and
  re-exports `smspp`, so that a source file can write `import
  smspp.stochasticblock;` in place of the `#include` of the headers; it is
  built with the CMake option `SMSpp_BUILD_MODULE`, as the target
  `SMS++::StochasticBlock_module`

### Changed

- `set_data()` takes the data as a `std::span< const double >` (a
  `std::vector< double >` converts to it), in place of the overloads for a
  vector and for an iterator, as `DataMapping::set_data()` does; the tester
  registers its methods with spans

- the README leaves the channels that distribute SMS++ to the
  installation guide of the wiki (Installing-SMS++), keeping the names
  of the packages of the module

- the pipeline builds the module also with its makefiles, after CMake, and
  runs on a change of the makefiles too [see `ci/makefile` of the umbrella]

- `SMSpp_BUILD_MODULE` no longer stops the configuration when the C++20
  module cannot be built, i.e., with a CMake older than 3.28, a generator
  other than Ninja or Visual Studio, a compiler other than Clang 16 (with
  `clang-scan-deps`) or MSVC 19.34, or a module it imports that is not
  there: the option is turned off with a warning that says why, and the
  build goes on with the headers [see `cmake/CheckModule.cmake` of SMS++]

### Fixed

- on Windows, the executables that copy their DLLs next to themselves
  are linked one at a time (a job pool of Ninja), since two copies of the
  same DLL into one directory collided (e.g., with the clang++ of MSYS2)

- with the compilers of MinGW (MSYS2) the target asks whoever links it
  for the symbol that forces the module in, as with MSVC and on macOS:
  the linker imports a DLL only for the symbols asked for, so that a
  program that used none had the module left out and its classes
  missing from the factory

- the factory of `ScenarioGenerator` is defined in a source file instead of
  the header, so that there is one also when the libraries are DLLs of
  Windows, each of which had a copy of its own

- the makefiles of the tests and of the tools build also with g++: they
  take the option that stops at the first error and the one of the
  debugging information, which clang++ and g++ spell differently
  (`-ferror-limit=1` and `-glldb` against `-fmax-errors=1` and `-ggdb`),
  from `SMSppSWERR` and `SMSppSWDBG` of `lib/makefile-OS` of SMS++

- `DiscreteScenarioSet::init_random_pool()` with scenarios of different
  probability no longer draws until it has met enough distinct scenarios,
  which never ended when fewer scenarios than asked had a positive
  probability and could take very long when the probabilities were skewed:
  the pool is drawn in one pass (Efraimidis and Spirakis), with the same
  distribution as successive draws without replacement, in the order those
  draws would give rather than in the arbitrary order of a hash set; the
  scenarios of probability 0 are taken last, uniformly, and a negative or
  non-finite probability is refused

## [0.8.0] - 2026-10-09

### Added

- the tests of `MultiStageDiscreteScenarioSet` and of
  `IndependentMultiStageScenarioGenerator`, which were built by the makefile
  and never run, are registered with ctest as
  `MultiStageDiscreteScenarioSet_unit_test` and
  `IndependentMultiStageScenarioGenerator_unit_test`, labelled
  `StochasticBlock`

### Changed

- the test of the discrete distribution needs nothing but the module and
  the core: the reduction to representatives, which is asked of a Solver of
  another module (`ScenarioReductionSolver` or a `:MILPSolver`) and which
  the test used to skip when that module was not linked, is tested in
  ScenarioReductionSolver, hence the test no longer links MILPSolver

- the test of the discrete distribution removes the files it leaves behind
  with `std::filesystem`, rather than with a call to the shell that says
  nothing when it fails

- whoever links the module keeps it: the classes of a module register
  themselves in the factory from a static initialiser, and a linker that
  drops what looks unused takes the registration away with it, so the target
  now tells whoever links it to keep the symbol that forces the module in,
  and on ELF, where naming the symbol is not enough, the library as a whole

### Fixed

- on macOS a program linking the module lost the classes the module
  registers in the factories when the linker dropped the library, as it
  does under `-dead_strip_dylibs`, which conda sets: the target now asks the
  linker for the symbol that forces the module in (`-u`), which ld64,
  unlike the ELF linker, counts as a use of the library

- the module does not depend on CapacitatedFacilityLocationBlock: the
  sub-problem of the scenario reduction is built through the factory, so
  neither the makefiles nor the packages require that module

## [0.7.0] - 2026-09-12

### Added

- `ScenarioReductionBlock`, and `DiscreteScenarioSet::load_from_memory()` and
  `get_scenario()`: a DiscreteScenarioSet is a container of the data, whose
  reduction is left to a Solver such as those of ScenarioReductionSolver

- `IndependentMultiStageScenarioGenerator`, the multi-stage scenario generator
  whose stages are independent

### Changed

- StochasticBlock no longer links CapacitatedFacilityLocationBlock, which
  nothing in it uses since the scenario reduction moved to
  ScenarioReductionSolver

- a multi-stage scenario generator is navigated through Views only: the
  internal cursor is gone, `descend()` and `climb()` move the View itself,
  which has `clone()`

- (re-)defining the pool is the only write on a scenario generator: a View
  requires an initialized pool and detects having been invalidated by a new
  one

- the pool of a node is reduced through the DiscreteScenarioSet machinery, the
  node keeping its children as the universe and only restricting the pool the
  Views read; this is a local heuristic, not the selection of scenarios a tree
  asks for

- the version of the module is the git tag of its repository, or the
  VERSION.txt of a release tarball, and the shared library carries it: its
  SONAME is major.minor while the major is 0, and it is installed with an
  RPATH relative to itself, so that an installed tree keeps working wherever
  it is moved

### Fixed

- `ScenarioGenerator::serialize()` writes the type attribute

## [0.6.0] - 2025-12-12

### Added

- makefile-s and -c

- comprehensive test suite for DiscreteScenarioSet scenario reduction

- ScenarioReductionConfig class following SMS++ Configuration pattern

- [big] implemented scenario reduction functionality in
  DiscreteScenarioSet using CapacitatedFacilityLocationBlock

- unit tests of DiscreteScenarioSet

- [huge] DiscreteScenarioSet implementation of ScenarioGenerator

- [huge] new general ScenarioGenerator interface

### Changed

- optimized compute\_transport\_cost\_matrix (only computes upper
  triangle coefficients)

- better way to do sampling without replacement using
  std::discrete\_distribution which does sampling with replacement
  and keeping new indices in an unordered set

- wrapped debug couts with NDEBUG flag, refactoring tests

- StochasticBlock now depends on CapacitatedFacilityLocationBlock to
  implement scenario reduction capabilities

- adapted to new standard organization of makefiles

### Fixed

- BlockConfig ownership issue in set\_scenario\_reduction\_config

- compute\_scenario\_distance to properly compute ell Wasserstein
  of the euclidean norm by default.

- makefiles

## [0.5.0] - 2024-02-29

## [0.4.3] - 2024-02-29

### Changed

- Adapt to new CMake / makefile organisation

## [0.4.2] - 2022-07-01

### Added

- Define the sense of the Objective of the StochasticBlock.

### Changed

- Default argument for "issueAMod" parameter in set_data() becomes eNoBlck

- Update load() and print() interfaces.

## [0.4.1] - 2021-12-08

### Added

- Makefile.

### Changed

- CMake file.

## [0.4.0] - 2021-05-02

### Changed

- Maintenance release.

## [0.3.0] - 2020-09-16

### Changed

- Maintenance release.

## [0.2.0] - 2020-03-06

### Added

- (De)serialization considering a vector of SimpleDataMappingBase.

## [0.1.0] - 2020-01-02

### Added

- First test release.

[Unreleased]: https://gitlab.com/smspp/stochasticblock/-/compare/0.10.0...develop
[0.10.0]: https://gitlab.com/smspp/stochasticblock/-/compare/0.9.0...0.10.0
[0.9.0]: https://gitlab.com/smspp/stochasticblock/-/compare/0.8.0...0.9.0
[0.8.0]: https://gitlab.com/smspp/stochasticblock/-/compare/0.7.0...0.8.0
[0.7.0]: https://gitlab.com/smspp/stochasticblock/-/compare/0.6.0...0.7.0
[0.6.0]: https://gitlab.com/smspp/stochasticblock/-/compare/0.4.3...0.6.0
[0.4.3]: https://gitlab.com/smspp/stochasticblock/-/compare/0.4.2...0.4.3
[0.4.2]: https://gitlab.com/smspp/stochasticblock/-/compare/0.4.1...0.4.2
[0.4.1]: https://gitlab.com/smspp/stochasticblock/-/compare/0.4.0...0.4.1
[0.4.0]: https://gitlab.com/smspp/stochasticblock/-/compare/0.3.0...0.4.0
[0.3.0]: https://gitlab.com/smspp/stochasticblock/-/compare/0.2.0...0.3.0
[0.2.0]: https://gitlab.com/smspp/stochasticblock/-/compare/0.1.0...0.2.0
[0.1.0]: https://gitlab.com/smspp/stochasticblock/-/tags/0.1.0
