# DARSim Studio

DARSim Studio is a browser interface for the **DARSim** reservoir simulator
(<https://github.com/ADMIRE-Public/darsim>). You pick a test case, change its input, look at the
grid, rock properties, wells and fractures in 3D, run DARSim in MATLAB, and browse the results.

The interface runs on your own computer. A small Python program (`darsim_server.py`) serves the page
at <http://127.0.0.1:8766> and starts MATLAB for the runs. Nothing is uploaded anywhere.

See `Documentation/DARSim_Studio_Guide.pdf` for the full guide.

## What you need

| | |
|---|---|
| **MATLAB** | R2022b or newer, with these toolboxes: **Curve Fitting** (required), **Symbolic Math** (needed for the *BlackOil* fluid model) and **Parallel Computing** (needed only for runs on more than one core) |
| **Python** | 3.9 or newer. Only the standard library is used, so you don't need `pip install` |
| **A browser** | a recent Chrome, Edge, Firefox or Safari |
| **Internet** | for the first start, which downloads DARSim from GitHub (about 150 MB). git is used if it is installed; it is not required |

## Start

Unzip the folder anywhere, for example in Documents. Then:

* **Windows:** double-click `Start_DARSim_Studio.bat`.
  * If Python is missing, the window offers to install it for you; answer **Y**, then double-click the file again.
  * You can also install Python yourself from <https://www.python.org/downloads/>; tick *"Add python.exe to PATH"* in the installer.
  * If Windows SmartScreen warns about the file, choose *More info → Run anyway*.
* **macOS:** double-click `Start_DARSim_Studio.command`.
  * The first time, macOS may say it can't verify the file. In that case right-click it, choose **Open**, then **Open** again.
* **Linux:** in a terminal, in this folder, run `./Start_DARSim_Studio.sh` (or `python3 darsim_server.py`).

A terminal window opens and your browser shows the interface. Keep that window open while you work.
To stop DARSim Studio, close the window or press **Ctrl+C** in it.

The first start takes a few minutes while DARSim downloads. The header then shows `darsim @ <commit>`.
Every later start checks GitHub for a newer DARSim. You can also press **Update from GitHub**.

## Using it

1. **Choose a case** in the *Test case* menu. It lists:
   * the **Examples** of DARSim; their *Description (PDF)* link explains each one;
   * the **Integration tests** Test01–Test29, tagged with grid type, fluid model and features;
   * **Your runs**.

   Or press **New case…** to make a case of your own. Give it a name, then choose:
   * the grid and permeability: homogeneous, or a field from the *permeability library* (the `Permeabilities/`
     folder, see its README.md, plus the permeability files of the DARSim examples and tests). For a field you choose
     the number of cells and the start cell, so the case can use a cut of it; a map shows the cut. The full 3D
     SPE10 model 2 (60×220×85, kx/ky/kz and porosity) is there as a set;
   * porosity, gravity, total time, initial pressure and temperature;
   * relative permeability and capillary pressure: the table of Test07 (with or without its Pc), Corey kr with
     Brooks–Corey Pc, or the Linear, Quadratic or Brooks–Corey (Burdine) models with residual saturations, end
     points and exponents (with a plot of the curves), and hysteresis. Every choice is written as a lookup table;
   * the two wells (injector and producer in opposite corner columns).

   The case is created in `DARSim_Studio_Workspace/Cases/<name>` and listed under *Your cases*. Edit the rest in
   the sidebar and press **Save** (or Ctrl/Cmd+S). In *Fluid*, **Kr & Pc from Corey parameters…** rewrites
   the lookup table of any case. The analytical relperm models (Linear, Quadratic, Corey) have their own inputs;
   press **Convert to lookup table** to run them, since this DARSim version only runs the table model.
2. **Change the input** in the sidebar: grid, permeability, porosity, fluid, initial conditions, wells,
   fractures and simulator settings. The *Geometry*, *Mesh*, *Permeability* and *Porosity* tabs show the case in 3D.
   * Problems with the input are listed at the top of the sidebar before you run.
   * The *Input deck* tab shows the text files DARSim will read.
3. **Press ▶ Run simulation.** The *Run log* tab shows MATLAB's output as it runs.
   * When an integration test finishes, it is compared automatically with that test's reference results.
4. **Look at the results** in the *Results* tab (3D fields over time) and the *Production* tab (well curves).
   * Cartesian, corner-point and unstructured grids, and fracture cells, are all drawn.
   * For an ADM run, tick **ADM grid** to see the adaptive multilevel grid DARSim used at each report step;
     it changes as you move the time slider. The variable *ADM level (grid used)* colours cells by level.

Each run gets its own folder in `DARSim_Studio_Workspace/Runs` in your home folder; your own cases are in `DARSim_Studio_Workspace/Cases`. The downloaded
DARSim copy is in `DARSim_Studio_Workspace/darsim`. You can delete runs with *Browse cases & runs…*.

## Troubleshooting

* **"MATLAB not found"** (red MATLAB chip in the header): click the chip and choose your MATLAB, or type its path, e.g.
  * Windows: `C:\Program Files\MATLAB\R2025a\bin\matlab.exe`
  * macOS: `/Applications/MATLAB_R2025a.app/bin/matlab`
  * Linux: `/usr/local/MATLAB/R2025a/bin/matlab`
* **"Toolboxes missing"** (orange MATLAB chip): click it to see which toolboxes are missing.
  * Cases using the BlackOil model need the Symbolic Math Toolbox. They run if you set *Fluid → Fluid model* to *Compositional*.
  * Without the Parallel Computing Toolbox, DARSim runs on one core; DARSim Studio handles this automatically.
* **"DARSim not downloaded" / "Update failed":** check your internet connection, then press **Update from GitHub**.
* **The page does not load:** make sure the terminal window is still open, then go to <http://127.0.0.1:8766>.
  If another program uses that port, start with `--port 8777` and open <http://127.0.0.1:8777>.
* **Test20 and Test21 show "≠ benchmark":** this is expected. The reference output stored for these
  fractured tests differs slightly from what the current DARSim produces. It is not a problem with your setup.

## Files

| file | purpose |
|---|---|
| `Start_DARSim_Studio.bat` / `.command` / `.sh` | starters for Windows / macOS / Linux |
| `darsim_server.py` | the local server (Python standard library only) |
| `DARSim_Studio.html` | the interface |
| `DARSimLogo2.png`, `vendor/` | logo and the three.js 3D library |
| `Permeabilities/` | permeability library offered by *New case…* (312 fields: SPE10 including the full 3D model, Egg model, geostatistical ensembles, …) |
| `Documentation/` | the installation and user guide (`DARSim_Studio_Guide.pdf`), with how DARSim works inside |
| `matlab_compat/gcp.m` | used only when the Parallel Computing Toolbox is missing |

`darsim_config.json` is created on the first start. It stores your MATLAB choice and the workspace folder.
