# MCRustLum

MCRustLum is a Rust project for modelling charge-transport processes using
Monte Carlo simulations. It is primarily being developed for feldspar, but the
underlying approach can be applied to other crystal systems.

Analytical solvers are planned for a future release.


## Understanding the code

Start with the [codebase guide](docs/CODEBASE_GUIDE.md) for the simulation and
chronology workflows, units, reading order, and a list of documentation additions.
Functions, structs, enums, traits, and public fields are documented in the source. Detailed documentation can be found in the accompanying [website](https://dtuluminescencephysics.github.io/MCRustLUM/luminescence/).

Build the full reference, including private helpers locally:

```console
cargo doc --workspace --no-deps --document-private-items
```

Open `target/doc/luminescence/index.html`, or the `common`, `physics`, `io`, `mc`, and
`chronology` crate indexes in the same directory. Check declaration coverage with
`python3 scripts/check_documentation.py`; run examples with
`cargo test --workspace --doc`.

## Project status

> [!IMPORTANT]
> MCRustLum is under active development

## Requirements

- A current [Rust toolchain](https://www.rust-lang.org/tools/install)
- Cargo, which is installed with Rust

## Building

Build every crate in the workspace with optimisations enabled:

```console
cargo build --workspace --release
```

## Testing

Run all unit and documentation tests:

```console
cargo test --workspace
```

## Input configuration

Simulation settings are grouped in [`input.toml`](input.toml). The application
copies this file into the experiment directory before starting a run.

## Workspace structure

| Crate | Purpose | Workspace Dependencies | External Dependencies |
| --- | --- | --- | --- |
| `common` | Shared structs and backend behaviour | — |`rand` 0.10.0, `rand_distr` 0.6.0, `ndarray` 0.17.2, `serde` 1.0, bincode `2.0`|
| `physics` | Crystal geometry, numerical operations, rate equations, and time-temperature profiles | `common` |`rand` 0.10.0,  `ndarray` 0.17.2 |
| `io` | Grouped simulation inputs, defaults, and TOML loading |`common` | `csv` 1.3, `toml` 0.8, `plotters` 0.3.7, `serde` 1.0, `arrow` 60.1, `parquet` 60.1, bincode `2.0`  |
| `mc` | Monte Carlo simulation setup and state management | `common`, `physics` `io` | `rand` 0.10.0, `serde` 1.0, `rayon` 1.12.0 |
| `chronology` | Thermochronology simulation setup and state management | `common`, `physics`, `io`, `mc` | `rand` 0.10.0, `statrs` 0.19, `serde` 1.0 |
| `luminescence` | Application entry point | `common`, `io`, `mc` `chronology` | — |

External dependency versions show the requirements declared in `Cargo.toml`; exact resolved versions are recorded in [`Cargo.lock`](Cargo.lock).
## Running

Run with an automatically numbered experiment directory:

```console
cargo run --release -p luminescence -- [Options]
```
### Options:
| Short Flag | Long Flag | Input | Purpose | Default |
| --- | ---- | --- | --- | --- |
| -f | --folder |  NAME   | Experiment folder | automatic numbering |
| -r | --repetitions | NUMBER  | Repetitions | 1000 |
| -e | --experiments | NUMBER  | Experiments | 1 |
| -s | --seed | NUMBER  | Random seed | 0 |
| -m | --monte | NAME | Run/ Process/ Plot/ None a Monte Carlo Simulation, Process and Plot require a folder to be specified and a run to be completed | Run |
| -i | --input | NAME | Input toml file | input.toml |
| -c | --chron | NAME | Run/ Process/ Plot/ None a Thermochronology experiment, Process and Plot require a folder to be specified and a run to be completed | None |
| -p | --profiles | NUMBER  | Number of profiles to test during a thermochronology experiment | 10000 |
| -t | --time | NAME | Thermochronology input toml file | chron_input.toml |
| -h | --help | — | Show help information | — |

The original single positional experiment-folder name is also supported."

For multiple threads: 
```console
RAYON_NUM_THREADS=# cargo run -p luminescence -- [Options]
```
Where the number of threads can be specified.
## Output
The output behaviour needs to be overhauled to produce better outputs files 
that can be easily used in other graphing software or for further result 
interpretation. But the current behaviour is set as follows.
 
The output layout is `run/<name>/`, containing the copied input file, `input.toml`. The
results are consolidated for each experiment in to a file consolidated `average_fill_{#num}.parquet` 
and `average_event_{#num}.parquet`. Various SVG plots are created for each experiment by default. The plots include
mean filling with standard-deviation limits, median filling with interquartile
limits, temperature against time, and aggregate event frequencies. More control of result presentation will be available in later versions. 

Automatic file naming use the first available `experiment_N`, starting with `experiment_1`.

## License

Copyright © 2026 Oliver Bramley, Technical University of Denmark.

MCRustLum is licensed under the
[GNU Affero General Public License version 3.0 only](LICENSE)
(`AGPL-3.0-only`).