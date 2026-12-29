![GROOPS Logo](docs/html/static/groops_banner.png)

The **Gravity Recovery Object Oriented Programming System (GROOPS)** is a software
toolkit written in C++ that enables users to perform core geodetic tasks. Key features
include gravity field recovery from satellite and terrestrial data, determination of
satellite orbits from Global Navigation Satellite System (GNSS) measurements, and
processing of GNSS constellations and ground station networks.

Most tasks and algorithms are optionally parallelized through the Message Passing
Interface (MPI), enabling a smooth transition from single-CPU desktop computers to large
distributed computing environments for resource-intensive tasks.

For intuitive setup of complex workflows, GROOPS includes a graphical user interface
(GUI) where configuration files can be created and edited.

- [Citing GROOPS](#citing-groops)
- [Installation](#installation)
- [Working with GROOPS](#working-with-groops) with the [Documentation](https://groops-devs.github.io/groops/html/index.html)
- [VS Code setup](#vs-code-setup)
- [Contributing](#contributing)
- [License](#license)
- [Contributors](#contributors)

## Citing GROOPS

If you use data sets computed with GROOPS in a publication or publish the data itself, please cite our [reference paper](https://doi.org/10.1016/j.cageo.2021.104864):

> Mayer-Guerr, T., Behzadpour, S., Eicker, A., Ellmer, M., Koch, B., Krauss, S., Pock, C., Rieser, D., Strasser, S., Suesser-Rechberger, B., Zehentner, N., & Kvas, A. (2021). GROOPS: A software toolkit for gravity field recovery and GNSS processing. *Computers & Geosciences*, 104864. https://doi.org/10.1016/j.cageo.2021.104864

## Installation

GROOPS is written in C++ and contains some legacy Fortran code.
The graphical user interface (GUI) is also written in C++ and depends on the Qt toolkit.

Detailed step-by-step instructions for Microsoft Windows, Linux, and macOS
can be found in the [Installation Guide](INSTALL.md).

## Working with GROOPS

After a successful installation, our user [Documentation](https://groops-devs.github.io/groops/html/index.html)
is the best place to get familiar with the features and workflows of GROOPS.

Using GROOPS also requires **additional data**, which are updated daily on our
[FTP server](https://ftp.tugraz.at/pub/ITSG/groops/).
You can download it either from the data directory or as a single large
[zip file](https://ftp.tugraz.at/pub/ITSG/groops/data.zip) with the same contents.

## VS Code setup

The repository contains ready-to-use Visual Studio Code settings in
[`.vscode/launch.json`](.vscode/launch.json) and
[`.vscode/tasks.json`](.vscode/tasks.json) for building and running GROOPS and
for building the GROOPS GUI. Open the repository root as the VS Code workspace folder.

### Prerequisites

- CMake and a C++ compiler.
- For `groopsGui`, Qt 6.4 or newer including the Qt 6 development package.
  On Ubuntu/Debian, install it with `sudo apt install qt6-base-dev`.
- `gdb` for the debug launch configurations (not required for running or building only).

Debug builds use `source/build-debug` for GROOPS and `gui/build-debug` for the GUI. Release
builds use the separate directories `source/build-release` and `gui/build-release`. CMake
creates these build directories automatically during configuration.

### Linux-specific settings

The provided VS Code tasks and launch configurations are tailored to Linux:

- The configure tasks use POSIX shell syntax (`test -f ... || ...`) to skip configuration
  when `CMakeCache.txt` already exists.
- The debug launch configurations use GDB at `/usr/bin/gdb` (`MIMode: "gdb"` and
  `miDebuggerPath`), and their setup commands are GDB-specific.
- The build-only launch configurations use `/bin/true` as the dummy program executed after
  the pre-launch task.
- The executable paths (`source/build-debug/groops`, `source/build-release/groops`,
  `gui/build-debug/groopsGui`, and `gui/build-release/groopsGui`) assume Linux binary names
  without an `.exe` suffix.

To use the setup on Windows or macOS, adjust the shell commands, debugger
path/type and setup commands, dummy program, and executable paths accordingly.

### Tasks

Task labels use hyphenated names with `groops-` / `groopsGui-` prefixes, while launch configuration names use the `groops:` / `groopsGui:` prefix.

The following tasks are available via **Tasks: Run Task**:

| Task | Depends on | Description |
|---|---|---|
| `groops-configure-debug` | — | Configures GROOPS with CMake in `source/build-debug` (Debug) when not already configured; CMake creates `source/build-debug`. |
| `groops-build-debug` | `groops-configure-debug` | Configures if needed and builds `source/build-debug/groops` (Debug). This is the default build task (`Ctrl+Shift+B`). |
| `groops-configure-release` | — | Configures GROOPS with CMake in `source/build-release` (Release) when not already configured; CMake creates `source/build-release`. |
| `groops-build-release` | `groops-configure-release` | Configures if needed and builds `source/build-release/groops` (Release). |
| `groopsGui-configure-debug` | — | Configures the GUI with CMake and Qt 6 in `gui/build-debug` (Debug) when not already configured; CMake creates `gui/build-debug`. |
| `groopsGui-build-debug` | `groopsGui-configure-debug` | Configures if needed and builds `gui/build-debug/groopsGui` (Debug). |
| `groopsGui-configure-release` | — | Configures the GUI with CMake and Qt 6 in `gui/build-release` (Release) when not already configured; CMake creates `gui/build-release`. |
| `groopsGui-build-release` | `groopsGui-configure-release` | Configures if needed and builds `gui/build-release/groopsGui` (Release). |

Task dependencies are transitive: `groops-build-debug` depends on
`groops-configure-debug`; `groops-build-release` depends on `groops-configure-release`
(and similarly for the GUI tasks). The configure tasks use CMake `-S`/`-B`, create their
build directories automatically, and skip configuration when the build directory already
contains `CMakeCache.txt`. To force a reconfigure, delete the relevant `CMakeCache.txt` (or the
entire build directory) and run the configure task again.

### Launch configurations

The following configurations are available in the **Run and Debug** view:

| Configuration | Pre-launch task | Inputs | Description |
|---|---|---|---|
| `groops: Debug (build)` | `groops-build-debug` | `groopsConfigFile`, `groopsRunDir` | Builds GROOPS, then starts `source/build-debug/groops` under GDB. |
| `groops: Debug (no build)` | — | `groopsConfigFile`, `groopsRunDir` | Starts the existing `source/build-debug/groops` under GDB without building. |
| `groops: Run (build)` | `groops-build-debug` | `groopsConfigFile`, `groopsRunDir` | Builds GROOPS, then runs it without the debugger. |
| `groops: Run (no build)` | — | `groopsConfigFile`, `groopsRunDir` | Runs the existing `source/build-debug/groops` without building or debugging. |
| `groops: Build Debug` | `groops-build-debug` | — | Builds GROOPS (Debug) and exits without launching a program. |
| `groops: Build Release` | `groops-build-release` | — | Builds GROOPS (Release) and exits without launching a program. |
| `groopsGui: Build Debug` | `groopsGui-build-debug` | — | Builds the GUI (Debug) and exits without launching a program. |
| `groopsGui: Build Release` | `groopsGui-build-release` | — | Builds the GUI (Release) and exits without launching a program. |

The debug and run configurations prompt for the config XML file and the absolute run directory. The
debug configurations use `/usr/bin/gdb`; the run-only configurations launch the binary
directly. The pre-launch task is transitive: `groops-build-debug` in turn runs
`groops-configure-debug`, while `groops-build-release` runs `groops-configure-release`;
the GUI release build similarly runs `groopsGui-configure-release`. The build
configurations execute `/bin/true` after their `preLaunchTask`, so they perform only the
build.

The Debug executables are written to `source/build-debug/groops` and
`gui/build-debug/groopsGui`; the Release executables are written to
`source/build-release/groops` and `gui/build-release/groopsGui`. They are not copied to
`bin/` by the build tasks.

## Contributing

We welcome all contributions, including improving documentation, reporting or fixing
bugs, implementing new features, and answering questions from users in
[GitHub Discussions](https://github.com/groops-devs/groops/discussions).

Please see [CONTRIBUTING.md](CONTRIBUTING.md) for guidelines on reporting issues,
proposing features, and submitting pull requests.

To get familiar with the GROOPS source code, see [DEVELOPING.md](DEVELOPING.md).

## License

GROOPS is licensed under the GNU General Public License v3.0, as found in the [LICENSE](LICENSE) file.
This license applies to all files in the repository unless otherwise indicated.

Information about bundled external source code licensed under different terms can be found
in [`source/external/README.md`](source/external/README.md).


## Contributors

Parts of GROOPS originate from developments in the Astronomical, Physical and
Mathematical Geodesy Group at the University of Bonn, Germany.
Since 2010, it has been developed and maintained at Graz University of Technology, Austria.

Here is a list of current and past contributors:

[Torsten Mayer-Guerr](https://github.com/tmayerguerr), Annette Eicker, Daniel Rieser, Norbert Zehentner,
Christian Pock, [Matthias Ellmer](https://github.com/x49), Beate Koch,
[Andreas Kvas](https://github.com/akvas), Saniya Behzadpour, [Sebastian Strasser](https://github.com/sestras),
Sandro Krauss, Barbara Suesser-Rechberger, [Patrick Dumitraschkewitz](https://github.com/zhedumi),
Felix Oehlinger, [Andreas Strasser](https://github.com/ajs8041), and [Valerin Stokanic](https://github.com/ValerinTUG).
