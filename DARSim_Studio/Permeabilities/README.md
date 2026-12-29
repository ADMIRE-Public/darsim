# Permeability library

Field files in this folder and its sub-folders are offered by **New case…** and by *Permeability → Choose from the permeability
library…*, next to the permeability files that the DARSim examples and integration tests include.
A run copies the chosen file into its run folder; the file here is never changed.

## File format (as DARSim reads it)

```
nx
ny
nz
k(1,1,1)
k(2,1,1)
...
```

The first three values are the grid size; then follow nx·ny·nz values, one per cell, x fastest, then y, then z.
Values may be separated by spaces or new lines. Use the extension `.txt` or `.dat`.

## Contents

Imported from the old DARSim2 repository <https://gitlab.com/darsim/DARSim2/Permeability> (all values in mD):

| folder | fields | grid |
|---|---|---|
| `SPE10/` | top (Tarbert) and bottom (Upper Ness) layer of SPE10 model 2 | 220×60×1 |
| `SPE10_full/` | SPE10 model 2, the whole model: kx, ky, kz and porosity as one set (see below) | 60×220×85 |
| `Layered/` | 2 layers, 5 layers (100×10×1); barriers (99×99×1) | |
| `DARSim_channels/` | high/low-permeability channels, connected / not connected / cut | 216×54×1 |
| `EggModel/` | 100 Egg model realisations | 60×60×7 |
| `EggModel_21layers/` | 100 Egg model realisations with 21 layers | 60×60×21 |
| `Geostatistical_00deg/` … `_98deg/` | 20 realisations per correlation direction | 100×100×1 |
| `Patchy/` | patchy 3D fields, log10 values (`Logarithmic`) | 64³, 128³ |

Files whose original header was only `nx ny` were given `nz = 1`. The 256³ patchy field (16.8 million cells) was left out.

## Optional description: `<name>.json` and `_info.json`

Next to `MyField.txt`, a `MyField.json` can say what the values are:

```json
{
  "unit": "mD",
  "scale": "Linear",
  "length": [365.76, 670.56, 51.816],
  "description": "SPE10 model 2, layers 1-85"
}
```

* `unit`: `mD` or `m2`. Without it, values below 1e-6 are taken as m², larger ones as mD.
* `scale`: `Linear` or `Logarithmic` (values are log10 of the permeability).
* `length`: domain size in metres, the default domain size of a new case.

An `_info.json` in a folder gives the same keys for all its files; a file's own `<name>.json` overrides them.

### Sets

`"set": {"X": file, "Y": file, "Z": file, "POROSITY": file}` in `_info.json` lists the files as one entry. Choosing it
in New case links kx, ky, kz (and, if ticked, the porosity) from their own files, all cut to the same box.

### SPE10_full

From the SPE Comparative Solution Project, dataset 2 (https://www.spe.org/web/csp/datasets/set02.htm,
`por_perm_case2a.zip`), written by `dev_tools/import_spe10.py`. Cells are 20 × 10 × 2 ft (6.096 × 3.048 × 0.6096 m).
SPE numbers layers from the top, while DARSim's z points up, so the layers are flipped: k 1–50 is Upper Ness (bottom),
k 51–85 Tarbert (top). 27,579 cells have zero porosity; DARSim has no inactive cells, so porosity is floored at 0.001.

`dev_tools/make_spe10_case.py <port> <name> <nx ny nz> <i0 j0 k0> <days> <studio dir>` builds a case in `Cases/` on a
running Studio: SPE10 geometry, central injector and four corner producers (6000 psi initial, producers at 4000 psi,
5000 bbl/day injection scaled to the cut), quadratic kr with Swc = Sor = 0.2, no Pc, 0.3 / 3 cp.
