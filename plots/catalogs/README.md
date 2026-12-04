# Plot catalogs

The catalog data `plotNgc.m` draws: NGC/IC objects, named bright stars,
constellation stick figures and constellation boundaries. They are the catalogs
astrometry.net 0.97 compiles into its `plot-constellations` program, converted
from its C source files (in its `catalogs/` folder) to MATLAB&reg; `.mat` files by
`tools/buildPlotCatalogs.m`, with the values unchanged.

The data come from three outside sources, each with its own license, so there
is one file per source. These licenses apply to the data files in this folder
only; the MATLAB code that reads them is under the port's own license.

| File | Variables | Source | License |
|---|---|---|---|
| `openNgcCatalog.mat` | `ngc`, `ngcNames` | OpenNGC | [CC BY-SA 4.0](LICENSE-CC-BY-SA-4.0.txt) |
| `stellariumCatalog.mat` | `brightStars`, `constellations` | Stellarium, with Hipparcos positions | [GPL 2.0 or later](LICENSE-GPL-2.0.txt) |
| `constellationBoundaries.mat` | `boundaries` | VizieR catalogue VI/49 | Free use with acknowledgement (below) |

## openNgcCatalog.mat

NGC and IC objects (position and size) and their common names, from
[OpenNGC](https://github.com/mattiaverga/OpenNGC) by Mattia Verga, licensed
under the [Creative Commons Attribution-ShareAlike 4.0 International license](https://creativecommons.org/licenses/by-sa/4.0/)
(full text in `LICENSE-CC-BY-SA-4.0.txt`).

Changes: astrometry.net converted OpenNGC's `NGC.csv` to C arrays
(`openngc-entries.c`, `openngc-names.c`), keeping each object's position, major
axis and common names; `buildPlotCatalogs.m` converted those arrays to this
file. A changed version of this file must also be shared under CC BY-SA 4.0.

## stellariumCatalog.mat

- `brightStars`: the names of bright stars from the Western sky culture of
  [Stellarium](https://stellarium.org), with positions and magnitudes from the
  Hipparcos catalogue (ESA&reg; 1997, VizieR I/239), joined by astrometry.net's
  `brightstars.py` (`brightstars-data.c`).
- `constellations`: the constellation stick figures (line segments between
  stars, and those stars' positions) of Stellarium's Western sky culture,
  extracted by astrometry.net's `grab-stellarium-constellations`
  (`stellarium-constellations.c`), with the full constellation names from
  astrometry.net's `constellations.c`.

Copyright Stellarium's team. The Stellarium release this data was taken from
is licensed under the GNU&reg; General Public License, version 2 or (at your option)
any later version (full text of version 2 in `LICENSE-GPL-2.0.txt`).
Current Stellarium releases offer the Western sky culture's text and data under
CC BY-SA. A changed version of this file must also be distributed under GPL 2.0
or later.

## constellationBoundaries.mat

The IAU constellation boundaries (J2000) from Davenhall, A. C. and Leggett,
S. K., "A Catalogue of Constellation Boundary Data" (1989), CDS catalogue
[VI/49](https://cdsarc.cds.unistra.fr/viz-bin/cat/VI/49), as extracted by
astrometry.net (`constellation-boundaries-data.c`).

This research has made use of the VizieR catalogue access tool, CDS,
Strasbourg, France.

## Rebuilding

From astrometry.net 0.97's source tree:

```matlab
buildPlotCatalogs("path/to/astrometry.net-0.97/catalogs")
```
