# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

**MS-GLIA** is a glia-enhanced NEURON simulation framework (derived from BrainCell by Savtchenko et al., Nat. Commun. 2018). It simulates neuron–glia interactions with nanoscopic extracellular space geometry. Cell types supported: Neuron, Astrocyte, Microglia, Oligodendrocyte.

## Build & Run

### Compile NMODL mechanisms (Windows, run once or when .mod files change)

```powershell
# From repo root — builds both Astrocyte and Neuron mechs
.\build_mechs.ps1

# Or from Mechanisms\Common\ directly:
.\build_mechs.ps1 -isBuildMechsForAstrocyte $true -isBuildMechsForNeuron $true -isPauseOnExit $false
```

The build script copies `.mod` files from `Mechanisms\Common\MOD_files\` and the cell-specific folder (`Mechanisms\Astrocyte\`, `Mechanisms\Neuron\`, or `Mechanisms\Microglia\`) into `Mechanisms\temp_folder\`, runs `mknrndll.bat` (requires `%NEURONHOME%` set), and places `nrnmech.dll` under `Mechanisms\<CellType>\` and `Nanogeometry\<CellType>\`.

### Run the simulation (NEURON GUI)

```bash
nrngui init.hoc
# or headless:
nrniv init.hoc
```

### Run FUS post-processing analysis

```bash
python FUS_analysis.py
```

Edit the `CELL_FILES` dict at the top of `FUS_analysis.py` to point to your result `.txt` files. Output goes to `FUS_analysis_output/`.

## Architecture

### Startup flow (`init.hoc`)

1. Loads `_Code/CellTypeConstants.hoc` — defines `CELL_TYPE_*` and `MICROGLIA_TYPE_*` constants.
2. Loads `_Code/InterModular/InterModularLoads.hoc` — shared utilities (math, RNG, string, section utils).
3. `theEntryPoint()` shows the **RoadmapWidget** (GUI selection for cell type and geometry mode).
4. User choice sets `isBaseOrNanoStart`, `cellType`, then `roadmapChosenHandler()` branches:
   - **Base geometry**: imports geometry → runs cell-specific prologue (`initNeuron.hoc`, `initAstrocyte.hoc`, or `initMicroglia.hoc`) → calls `prologueCompleteHandler()`.
   - **Nano geometry**: loads exported nano HOC file directly → `prologueCompleteHandler()`.
5. `prologueCompleteHandler()` loads `_Code/MainUI/MainProgram.hoc` and calls `runMain()`.

### Key subsystems

| Subsystem | Location | Purpose |
|-----------|----------|---------|
| Cell type constants | `_Code/CellTypeConstants.hoc` | Enum for cell types + microglia activation states (Ramified/Hyper-ramified/Reactive/Amoeboid) |
| Main UI | `_Code/MainUI/` | Per-cell geometry panels (`NeuronGeometryPanel.hoc`, `AstrocyteGeometryPanel.hoc`, `MicrogliaGeometryPanel.hoc`), `CellInit.hoc`, `CellUpdate.hoc` |
| Mechanisms | `Mechanisms/{Common,Neuron,Astrocyte,Microglia}/MOD_files/` | NMODL files; Common mechs are always included, cell-specific mechs override on name conflict |
| Biophysics config | `Biophysics/{Neuron,Astrocyte,Microglia}/Sim*.json` | JSON parameter sets loaded per simulation type |
| Export/Import | `_Code/Export/`, `_Code/Import/` | GUI-driven export to standalone HOC runner files; import of SWC/HOC morphologies |
| Extracellular diffusion | `_Code/Extracellular/` | Inside-out diffusion solver (CPU/GPU via Numba), RxD backend, animated players |
| Simulations | `_Code/Simulations/Sims/` | Specialised sims (LFP, myelinated axon) with Python helpers |

### Mechanism organisation

- `Mechanisms/Common/` — shared across all cell types: Ca dynamics (`CAl`, `capump`, `cadifus`), K⁺ (`Kir4`, `kpump`, `IPotassium`), gap junctions, cytokines (`il6`, `il1b`), FUS mechanosensors (`FUS_field`, `piezo1`, `piezo2`, `trpv4`, `trpa1`, `trpc1/3/6`).
- `Mechanisms/Neuron/` — neuron-specific: `na3n`, `naxn`, `h`, `kadist`, `kaprox`, `kdrca1`, `AMPASyn`, `GABA_tonic`.
- `Mechanisms/Astrocyte/` — glial transporters: `GAT1_Bicho`, `GAT1_current`, `kdrglia`, `Kir`, gap-Ca variants.
- `Mechanisms/Microglia/` — microglial channels: `Kir21`, `KCa31`, `THIK1`, `Kv13`, `P2X7`, `P2Y12`, `L_VDCC`, `NCX`, `PMCA`, `SOCE`, `CaER`, `MG_activation`.

### FUS analysis pipeline (`FUS_analysis.py`)

Reads tab-separated simulation output (up to 18 columns: `t, V_dend, V_soma, P, Tension, Ca_dend, Ca_soma, ipiezo1_d/s, ipiezo2_d/s, itrpv4_d/s, itrpa1_d/s, F_seg, i_mech, delta_ca`). Handles legacy 6/7/8/13/14-column files. Generates:
- Overview plot (all protocols overlaid)
- Per-protocol plots (P+Tension, V, Ca)
- Per-protocol channel current plots (Piezo1/2, TRPV4, TRPA1)
- Dendrite vs soma comparison
- Cross-cell comparison (if multiple entries in `CELL_FILES`)
- `FUS_analysis_output/FUS_summary.csv`

Per-protocol result scripts for figures are in `fus path/` and `fus phys/` with hardcoded absolute paths — update `FUS_FILE`, `SINGLE_FILE`, `SAVE_DIR` at the top of each script when running on a different machine.

### Cytokine analysis scripts

`Results cytokines_new_embc/cytokines.py` and `soma_dend.py` analyse cytokine (IL-1β, IL-6, TNF-α) dynamics from simulation text files. `OUTPUT_DIR` and data paths at the top of these files are hardcoded to the local machine path and must be updated before use.

## Important conventions

- `.mod` files must be recompiled after any change via `build_mechs.ps1`. The compiled `nrnmech.dll` must be in the same folder as the HOC entry point or in `Nanogeometry/<CellType>/`.
- `isAstrocyteOrNeuron` (legacy binary flag) is now derived from `cellType` via `getIsAstrocyteOrNeuron()` — do not set it directly; use `setCellType()`.
- Biophysics JSON files in `Biophysics/<CellType>/` are named `Sim<Feature>.json` and loaded by the GUI; adding a new simulation type requires a matching JSON and HOC/Python wiring.
- `Mechanisms/temp_folder/` is auto-generated during build and deleted on success — do not store permanent files there.
