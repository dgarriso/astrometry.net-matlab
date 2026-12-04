# astrometry.net Plate Solver for MATLAB

This repo contains a fast, faithful port of the astrometry.net v0.97 plate solver to MATLAB&reg;.  Like astrometry.net's `solve-field` executable, the MATLAB code takes an image of the night sky and returns image metadata including the celestial coordinates (RA and Dec), the image field of view (FOV) in arcminutes, and the orientation. It works for both blind solves and hinted solves and supports most of the command line options that astrometry.net's `solve-field` executable supports.  The MATLAB code has been used to solve over 500 images with the same solutions as `solve-field`, almost all within 1.0e-5 arcseconds (see [Known differences](#known-differences) for the exceptions).  MATLAB execution time is, on average, 1.44 times that of `solve-field`. Approximately 31% of the images actually solve faster in the MATLAB ported code.

The code is written entirely in the MATLAB language and runs on any platform that MATLAB supports (Windows&reg;, Mac&reg;, and Linux&reg;). It does make use of some functions from the Image Processing Toolbox&trade; and the Statistics and Machine Learning Toolbox&trade;. It does not use any mex functions or any calls to external libraries.

## The Plate Solving Problem

A plate solver takes as input a photograph of the night sky and, given the pattern of stars in the image, calculates the exact celestial coordinates of the where the telescope is pointing.  It also returns the image's field of view, pixel scale, and orientation.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="documentation/images/plate-solve-dark.png">
    <img src="documentation/images/plate-solve-light.png" width="700"
       alt="A photograph of stars in the Pleiades, and a
            table of the image's metadata">
  </picture>
</p>

Plate solving is a difficult problem.  Real images often contain noise, vignetting, and artifacts like satellite trails.  A successful plate solving algorithm must deal with unknown scale, unknown rotation, and unknown parity (whether the image is mirrored). Blind solving, with no hint of field of view or sky position, means searching the whole sky at every possible scale.

## The invention of astrometry.net

Prior to 2010, plate solvers matched a pattern of stars, typically triangles, against a star catalog in the neighborhood of a known position. Those solvers worked well when the telescope's pointing and the image scale were roughly known.  However, blind solving was a combinatorially large and effectively unsolvable problem.

In 2010, Dustin Lang and David Hoggs and their collaborators published a new approach to make blind solving both fast and robust. (Lang, et al. 2010).  The approach incorporated the following ideas.

* **Quads**. Take four of the brightest stars in the image. The two farthest apart define a coordinate frame. Use the positions of the other two stars to create a scale-invariant and rotation-invariant code. This process is called *geometric hashing*.
* **Index files**. Build the same codes ahead of time from a star catalog for quads of different sizes spread across the whole sky. Store the codes for those quads in a k-d tree.
* **Fast lookup**. Use a nearest neighbor search to quickly find the catalog quads which match an image quad even among millions of catalog quads. A match is a hypothesis of the image's celestial coordinates.
* **Bayesian verification**. Using the hypothesized solution, try to predict where other catalog stars should appear in the image.  Comparing the prediction with where stars actually are in the image increases the odds that the match is right.  Only a match with overwhelming high odds (a billion to one by default) will be accepted. Low odds indicate a coincidental match which is rejected.
* **The final fit**. The matched stars give the image position, scale, and rotation, refined using a simple imaging polynomial (SIP) to account for edge distortion.

The astrometry.net plate solver (`solve-field.exe`) can solve a wide variety of images. Since 2010, it has grown to be an open-source project and includes the [nova.astrometry.net](https://nova.astrometry.net) website is where users can upload their own images to be solved.  To date, over 16 million images have been solved on the nova.astrometry.net website.  

The astrometry.net software is used by professional and amateur astronomers for

* Recovery of lost or mislabeled data
* Real-time telescope pointing and tracking
* astrometry of transient objects (e.g. asteroids, comets, etc.)
* image stacking

## My motivation for creating a MATLAB port

I do some amateur astrophotography myself and I wanted a plate solver to use as a tool in my own imaging pipeline.  The astrometry.net plate solver is the gold standard but is built for Linux. I wanted to run it on Windows but no one, to date, has been able to port the code to Windows. It can be run on Windows using a Linux emulator like Cygwin or WSL. Furthermore, it is a command line program written in C. As a MATLAB user (and not a C programmer), I found it difficult to connect it to other parts of my imaging pipeline written in MATLAB.

For me, MATLAB is the natural choice.  It runs on Windows, Mac, and Linux, and I use it drive other parts of my imaging pipeline. Having a MATLAB native implementation also allows me to take advantage of other capabilities of MATLAB and specialized functionality available in toolboxes such as Image Processing, Image Acquisition, Statistics and Machine Learning, and Instrument Control. 

## How the port was created

When I began this project, I had four objectives:

* The port must be done exclusively in the MATLAB language – no mex or external libraries
* It must be able to "blind solve" a wide variety of images
* Results must be identical to those results from astrometry.net's `solve-field` executable
* The code must be reasonably fast compared to the compiled astrometry.net C code

The port was achieved using agentic AI over the course of ~120 hours.  The code was ported stage-by-stage against the C code of astrometry.net 0.97. At the end of each stage, the code was checked against the output of the real program before moving on.

One of the side benefits of this project was the creation of a document 
(*documents/PlateSolvingAlgorithm.md*) that contains a detailed description of how the astrometry.net plate solving algorithm actually works.  It includes the overall control flow from image to solution.  It also contains a detailed description of each step in the process -- star extraction, quad building, index search, verification, and WCS fitting -- along with the underlying mathematics.

## Robustness, Accuracy, and Performance

The MATLAB port has been tested against a local build of the astrometry 0.97 `solve-field` executable using 500 images taken from [nova.astrometry.net](https://nova.astrometry.net). Each program was run with the same optional arguments for each image.  All images in the test set were solved -- blind vs hinted, different image bit-depths, a wide range of FOV's, and from locations all over the sky.

Every one of the 500 solutions is identical to the `solve-field` solution -- the same index files, the same quad, the same matched stars, and the same match statistics. The exceptions are two search counters saved with each match, which are slightly higher in 41 images, and the WCS of the 3 images solved with a SIP order of 4 or 5, which differs by up to 0.13 pixels (see [Known differences](#known-differences)). The WCS solutions of the other 497 images agree to within 1.0e-5 arcseconds.  The extracted star lists (the .axy files) are byte-identical for all 500 images. 

**Note:** This is not to say that the code is bug-free. There there may be code paths not covered by the test set.

Speed was measured per image by comparing the ratio of the MATLAB solution time to the `solve-field` solution time (without plotting).  The mean performance ratio was 1.44x, with a maximum of 5.3x and a minimum of 0.16x. The MATLAB port is faster than `solve-field` on 157 of the test images.  Short solves are where the MATLAB code does best with a median of 0.88x for images that `solve-field` solves in less than 10 seconds.  Hinted solves have a median ratio of 0.99x, blind solves have a median ratio of 1.49x. The plot below shows a log-log scatter plot of MATLAB execution time vs. `solve-field` execution times clustered around the line y = x.

<p align="center">
  <img src="documentation/images/matlab-vs-solve-field-time.png" width="560"
       alt="Log-log scatter of MATLAB time against solve-field time for 500 images,
            blind and hinted, clustered around the line y = x">
</p>

Both programs were timed on a Debian&reg; Linux 13 machine with a 4-core Intel&reg; Core&trade; i7-7500U processor @ 2.70 GHz and 12 GB of memory.

## The Index Files

To use the software, you will need a set of index files. An index file is a pre-built catalog of star quads of one range of sizes (FOV's) covering the whole sky as a series of healpix tiles.  The solver needs the index files that contain the quads that match the size of your images.  It uses the same index files as the `solve-field` executable. If you have a local copy of astrometry.net you can point the MATLAB solver to the same directory.

astrometry.net publishes several series, each built from a different star catalog:

- **5200 (LITE), built from Gaia:** the newest series (2020) and the one to use for narrow fields, up to about 3° wide. Its files are large: the sky is split into 48 tiles at each scale, and the smallest scales are many gigabytes.
- **4100, built from Tycho-2:** bright stars only, for fields wider than about 20
  arcminutes. The files are small.
- **4200, built from 2MASS (near-infrared J band):** covers the same quad sizes as
  index files 4111 to 4118, so it is a second catalog for wide fields, not a
  replacement for either of the others. It is optional.

Fields between about 20 arcminutes and 3° use both 5200 and 4100.

How do you decide which index files you need?  The solver tries quads whose size is between 10% of your image's smaller size up to the size of the images's diagonal. For example, an image of 40 x 60 arcminutes would require quads from about 4 to 72 arcminutes contained in the index files 5202 - 5206 and 4107 - 4110.  The table below will help you decide what index files you need.

<details>
<summary>Every index scale: quad sizes and download sizes</summary>

| Field width | 5200 series  | 4100 series  | Download |
| ----------- | ------------ | ------------ | -------- |
| 10′         | 5200 to 5204 | —            | 35 GB    |
| 15′         | 5200 to 5205 | —            | 36 GB    |
| 20′         | 5200 to 5206 | —            | 36 GB    |
| 30′         | 5201 to 5206 | 4107         | 19 GB    |
| 45′         | 5202 to 5206 | 4107 to 4109 | 9.8 GB   |
| 1°          | 5203 to 5206 | 4107 to 4109 | 4.9 GB   |
| 1.5°        | 5204 to 5206 | 4107 to 4111 | 2.5 GB   |
| 2°          | 5205 to 5206 | 4107 to 4111 | 1.3 GB   |
| 3°          | 5206         | 4107 to 4113 | 660 MB   |
| 4°          | —            | 4107 to 4113 | 350 MB   |
| 6°          | —            | 4108 to 4115 | 190 MB   |
| 10°         | —            | 4110 to 4116 | 46 MB    |
| 15°         | —            | 4111 to 4117 | 21 MB    |
| 20°         | —            | 4112 to 4118 | 11 MB    |
| 30°         | —            | 4113 to 4119 | 6 MB     |
| 45°         | —            | 4114 to 4119 | 3 MB     |
| 60°         | —            | 4115 to 4119 | 2 MB     |
| 90°         | —            | 4116 to 4119 | 1 MB     |

</details>

## Requirements and installation

- MATLAB R2026b: Earlier releases should work but have not been tested
- Image Processing Toolbox
- Statistics and Machine Learning Toolbox
- Any operating system MATLAB runs on: Windows, macOS or Linux
- Index files (previous section)

All three of the required products are included in [MATLAB&reg; Home&reg;](https://www.mathworks.com/products/matlab-home.html). To install:

1. **Get the code.** Clone or download this repository, then add its folders to the
   MATLAB path:
   
   ```matlab
   >> cd astrometry-matlab      % your install directory
   >> addAstrometryPaths
   ```

2. **Download the index files** for the field widths of your images (see the previous section), and put each series in its own folder. The 4100 and 4200 series are at [data.astrometry.net](http://data.astrometry.net/), and the 5200 LITE series is at
   [portal.nersc.gov/project/cosmo/temp/dstn/index-5200/LITE](https://portal.nersc.gov/project/cosmo/temp/dstn/index-5200/LITE/).
   If you already have astrometry.net installed, you can use its data folder instead.  For example, my indices are in
   
   ```matlab
   D:\astrometry-indices\5200
   D:\astrometry-indices\4100
   ```

3. **Tell the MATLAB software where the index files are.** Save the folders once with
   `astrometrySettings`. It takes the place of astrometry.net's `astrometry.cfg` file,
   and the settings are kept across MATLAB sessions:
   
   ```matlab
   astrometrySettings(IndexDirectory=["D:/astrometry-indices/5200", "D:/astrometry-indices/4100"])
   ```
   
   Run `astrometrySettings` with no arguments to see the current settings:
   
   ```
   >> astrometrySettings
   astrometrySettings:
     IndexDirectory:   "D:/astrometry/5200"
                       "D:/astrometry/4100"
     IndexFiles:       (not set)
     InParallel:       false (default)
     IndexMemoryLimit: 2048 MB (default)
   ```

Each folder is scanned (not recursively) for `.fits` files, which are then tried folder by
folder in the order you list the folders, and within a folder in reverse name order
(largest quads first), as astrometry.net does.  If you haven't saved the location of the index files using `astrometrySettings` as decribed above, you can pass the index directory when calling `solveImage` and `solveField`.   A `IndexDirectory` value passed in a call always takes precedence over what is specified using `astrometrySettings`:

```matlab
results = solveImage("astroImages/image.jpg", IndexDirectory="D:/astrometry/4100");
```

`astrometrySettings` also saves `IndexFiles`, `InParallel` and `IndexMemoryLimit`;
the defaults suit most computers. MATLAB keeps these settings per release: when you
install a new MATLAB release, accept its offer to import your previous settings, or
run `astrometrySettings` again.

## Running the software

The MATLAB function,`solveImage`, does everything `solve-field` does: it finds the stars, solves the field, and (with `CreatePlots=true`) draws the plots. A scale hint makes the solve much faster:

```matlab
results = solveImage("astroImages/image.jpg", ConsoleOutput=true,...
    CreatePlots=true, ScaleUnits="arcsecperpix", ScaleLow=93.4,...
    ScaleHigh=114.2);
```

With `ConsoleOutput=true` it prints what `solve-field` prints:

```
Extracting sources...
simplexy: found 40 sources.
Solving...
Field 1 did not solve (index index-4119.fits, field objects 1-10).
...
  log-odds ratio 49.0029 (1.91297e+21), 20 match, 0 conflict, 17 distractors, 89 index.
  RA,Dec = (200.503,-22.4197), pixel scale 102.258 arcsec/pix.
Field 1: solved with index index-4115.fits.
Field center: (RA,Dec) = (200.622400, -22.462565) deg.
Field center: (RA H:M:S, Dec D:M:S) = (13:22:29.376, -22:27:45.234).
Field size: 17.9516 x 18.8288 degrees
Field rotation angle: up is -48.6896 degrees E of N
Field parity: neg
Your field contains:
  Part of the constellation Hydra (Hya)
  The star Kraz (β Crv / 9 Crv)
  ...
```

The `results` output variable is a MATLAB struct which contains information about the solution, files created, timing, etc. The field`results.solution` holds the answer (center RA and Dec, pixel scale, field size, rotation, parity, and the full WCS), and `results.files` contains the names of the files written. By default they are written next to the image, as `solve-field` writes them:

| File                                                | Contents                                          |
| --------------------------------------------------- | ------------------------------------------------- |
| `image.axy`                                         | The extracted stars                               |
| `image.wcs`                                         | The WCS solution, as a FITS header                |
| `image.match`                                       | The matching quad and its statistics              |
| `image.rdls`                                        | The catalog stars in the field (RA, Dec)          |
| `image.corr`                                        | The image star - catalog star correspondences     |
| `image.solved`                                      | An empty marker that the field solved             |
| `image-objs.png`, `image-indx.png`, `image-ngc.png` | The three plots (created when `CreatePlots=true`) |

The three individual steps are also public functions. You can use them to run individual steps in the process:

- `extractStars` finds the stars in an image and writes the `.axy` star list.
- `solveField` solves a `.axy` star list.
- `createPlots` draws the plots of a solved field.

**Trying it out.** Ten example images come with the software. With index files 5203 to
5206 and 4107 to 4119 saved, they all solve in about a minute. See
[`examples/README.md`](examples/README.md) for the `solveImage` call for each image, the required index file(s), and the solution it should find.

## Supported image formats

The image can be a JPEG (`.jpg`, `.jpeg`), PNG (`.png`), TIFF (`.tif`, `.tiff`), FITS (`.fits`, `.fit`, `.fts`) or camera raw file (`.cr2`, `.cr3`, `.nef`, `.nrw`, `.arw`, `.raf`, `.orf`, `.rw2`, `.pef`, `.dng`). JPEG, PNG and TIFF images are converted to grayscale exactly as `solve-field` converts them (with the netpbm tools), so the star list is the same. A raw file is read with the Image Processing Toolbox's `rawread` function and converted as `solve-field` converts it with `dcraw -4` (16-bit linear sRGB, with dcraw's demosaicing), which gives the same image as dcraw on the test files; only cameras with a Bayer sensor are supported (not Fujifilm X-Trans or Sigma Foveon). A TIFF is read from its first page, with its Orientation tag applied. Two things to know about TIFF, both the same as in `solve-field`: a 16-bit TIFF
keeps only 8 bits of precision (see [Known limitations](#known-limitations)), and floating-point, signed, 32-bit, gray-with-alpha and CMYK TIFFs are not supported. For 16-bit data, PNG or FITS is the better choice.

## Optional arguments

`solveImage` takes every option of `extractStars` and `solveField` as a name-value
argument. Most solves need only a few:

- **Scale hints:** `ScaleLow`, `ScaleHigh` and `ScaleUnits` (`"degwidth"`,
  `"arcminwidth"`, `"arcsecperpix"` or `"focalmm"`).
- **Position hints:** `RA`, `Dec` and `Radius`, in degrees. Only the index files near
  that position are searched.
- **`DownsampleFactor`:** shrink a large image before finding stars; much faster
  extraction.
- **`OutputDirectory`**, **`CreatePlots`** and **`ConsoleOutput`**.

The rest tune the star finder, the quad search and the verification; they are listed,
with defaults and units, on the [reference pages](#documentation).

**Faster solves.** A blind solve searches every index at every scale; a hint narrows
it down. A scale hint (for example ±10% of the pixel scale) skips the index files of
the wrong scales, and a position hint skips those of the wrong part of the sky.
Downsample very large images (`DownsampleFactor=2` or more), and save only the index folders that match your equipment's field of view (see [The Index Files](#the-index-files)).

## astrometry.net option equivalents

Each name-value argument is an equivalent of one of the command line options provided by the astrometry.net's `solve-field` or `image2xy` executables. In the table below, a dash means there is none; "(false)" marks an option that does what `false` does.

<details>
<summary>Show the full table</summary>

| MATLAB Name-Value Argument | astrometry.net `solve-field` option | astrometry.net image2xy option |
| -------------------------- | ----------------------------------- | ------------------------------ |
| `ScaleLow`                 | `-L`, `--scale-low`                 | —                              |
| `ScaleHigh`                | `-H`, `--scale-high`                | —                              |
| `ScaleUnits`               | `-u`, `--scale-units`               | —                              |
| `RA`                       | `-3`, `--ra`                        | —                              |
| `Dec`                      | `-4`, `--dec`                       | —                              |
| `Radius`                   | `-5`, `--radius`                    | —                              |
| `CreatePlots`              | `-p`, `--no-plots` (false)          | —                              |
| `OutputDirectory`          | `-D`, `--dir`                       | —                              |
| `ConsoleOutput`            | —                                   | —                              |
| `DownsampleFactor`         | `-z`, `--downsample`                | `-d`                           |
| `HalfBox`                  | —                                   | `-s`                           |
| `PsfSigma`                 | —                                   | `-w`                           |
| `NoiseSigma`               | `--sigma`                           | `-g`                           |
| `PeakSignificance`         | `--nsigma`                          | `-p`                           |
| `SaddleSignificance`       | —                                   | `-a`                           |
| `MaxObjectSize`            | —                                   | `-m`                           |
| `GlobalBackground`         | —                                   | `-G`                           |
| `NoBackgroundSubtraction`  | `--no-background-subtraction`       | `-b`                           |
| `MaxObjects`               | `--objs`                            | —                              |
| `Invert`                   | `--invert`                          | —                              |
| `IndexDirectory`           | `--index-dir`                       | —                              |
| `IndexFiles`               | `--index-file`                      | —                              |
| `InParallel`               | —                                   | —                              |
| `IndexMemoryLimit`         | —                                   | —                              |
| `Parity`                   | `-8`, `--parity`                    | —                              |
| `Depth`                    | `-d`, `--depth`                     | —                              |
| `QuadSizeMin`              | `-q`, `--quad-size-min`             | —                              |
| `QuadSizeMax`              | `-Q`, `--quad-size-max`             | —                              |
| `CodeTolerance`            | `-c`, `--code-tolerance`            | —                              |
| `PixelError`               | `-E`, `--pixel-error`               | —                              |
| `VerifyUniformize`         | `--no-verify-uniformize` (false)    | —                              |
| `VerifyDedup`              | `--no-verify-dedup` (false)         | —                              |
| `OddsToTuneUp`             | `--odds-to-tune-up`                 | —                              |
| `OddsToSolve`              | `--odds-to-solve`                   | —                              |
| `OddsToReject`             | `--odds-to-reject`                  | —                              |
| `OddsToStopLooking`        | `--odds-to-stop-looking`            | —                              |
| `Tweak`                    | `-T`, `--no-tweak` (false)          | —                              |
| `TweakOrder`               | `-t`, `--tweak-order`               | —                              |
| `CrpixCenter`              | `--crpix-center`                    | —                              |
| `Crpix`                    | `--crpix-x`, `--crpix-y`            | —                              |
| `WriteFiles`               | —                                   | —                              |
| `Verbose`                  | `-v`                                | —                              |
| `MatchAstrometrySort`      | —                                   | —                              |

</details>

## Testing and verification

The test images used to measure the accuracy and performance of the MATLAB port come from [nova.astrometry.net](https://nova.astrometry.net). From about 1,100 solved images downloaded from the site, 500 were chosen to span the range of real submissions: spread evenly over pixel scale (log-spaced bins from 0.08 to 370 arcseconds per pixel) and bit depth, balanced between monochrome and color, with every rare kind included (32-bit images, high noise, large nebulae and galaxies), and, between similar candidates, preferring the one farther from those already chosen on the sky. 8-bit images are tested as JPEG files, the rest as FITS files.

Each image was solved with the `solve-field` command used by the solver on the site as recovered from the image's job log. The commands of 137 images were then changed so that the test set also covers options the site's commands don't use: no downsampling and other downsampling factors (8-bit JPEGs without downsampling in particular), the star extractor's settings (noise level, detection threshold, background subtraction, number of stars), focal-length scale hints, quad sizes, code tolerance, pixel error, the odds thresholds, search depths, named index files, the verification settings, SIP orders 1, 4 and 5, and no tweaking. Ten slow blind solves among them were given a scale hint. The MATLAB port was then given the same command.

| Characteristic                   | Breakdown (of 500)                                                                                                                                          |
| -------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Hints                            | &bull;blind: 348<br/>&bull;scale hints: 79<br/>&bull;position hints: 36<br/>&bull;scale and position hints: 37                                              |
| File type                        | &bull;JPEG: 264<br/>&bull;FITS: 236                                                                                                                         |
| Bit depth                        | &bull;8-bit: 264<br/>&bull;16-bit: 123<br/>&bull;32-bit: 5<br/>&bull;32-bit: float 63<br/>&bull;64-bit: float 45                                            |
| Color                            | &bull;monochrome: 249<br/>&bull;color: 251                                                                                                                  |
| Pixel scale (arcsec/pixel)       | &bull;under 1: 146<br/>&bull;1-3: 92<br/>&bull;3-10: 71<br/>&bull;10-60: 85<br/>&bull;60 and over: 106                                                      |
| Field of view <br/>(longer side) | &bull;under 0.5°: 136<br/>&bull;0.5-1°: 51<br/>&bull;1-3°: 75<br/>&bull;3-10°: 77<br/>&bull;10-30°: 105<br/>&bull;30° and over: 56                          |
| Declination                      | &bull;+60° to +90°: 58<br/>&bull;+30° to +60°: 135<br/>&bull;0° to +30°: 156<br/>&bull;-30° to 0°: 96<br/>&bull;-60° to -30°: 37<br/>&bull;-90° to -60°: 18 |
| Image sizes                      | 0.2 to 100 megapixels (median 2.1)                                                                                                                          |

The images themselves are not in this repository, except for the ten included in
[`examples/`](examples/).  You can use those images to try out the software after you download it. See that folder's [README](examples/README.md) for details.

PNG and TIFF input were tested separately, on 33 files made from test images: 8- and
16-bit, gray and color, palette, alpha, 1- and 4-bit gray, gamma, LZW, multi-page and all
eight TIFF orientations. For every kind `solve-field` reads correctly, the grayscale image
and the `.axy` are identical to `solve-field`'s, and full solves of eight of them (with the
original images' commands) give the same solutions.

Camera raw input was tested on five cameras that dcraw 9.28 knows: Canon&reg; EOS 70D and EOS 5D Mark II (CR2), Nikon&reg;
D800 (NEF), Pentax&reg; 645Z (PEF) and Sony&reg; A7R (ARW), 126 frames in all. The decoded image is
identical, pixel for pixel, to `dcraw -4`'s on every one of them (ISO 100 to 12800, portrait
frames included). On 11 star frames of the EOS 70D and on the 20 raw images of the
test set (5 per camera, 0.45 to 20 arcseconds per pixel, fields from 1 to 43
degrees), the `.axy` files and full solves are identical to `solve-field`'s. The FUJIFILM&reg;
GFX100S (RAF, 103 megapixels), which dcraw 9.28 cannot decode, was tested on 5 images of the
same set by giving `solve-field` a PNG made from the raw file by the port: the `.axy` files and
solves are identical, which checks everything after the decoding.

## Known differences

In testing against `solve-field` 0.97, the MATLAB port found the same solution for all
500 test images: the same index, quad, matched stars and match statistics. The
differences below are in secondary outputs and rare edge cases. Each one is understood, and none has changed a solution in the test set:

- **Search counters.** Two diagnostic counters saved with each match, the numbers of
  quads matched and of quads with an acceptable scale (QMATCHED and QSCALEOK in the `.match` file), can be slightly higher than `solve-field`'s (41 of the 500 test
  images, by 1 to 6). When a code lies outside the range of the code tree,
  `solve-field`'s k-d tree search takes a fallback path that truncates the tree's split
  values and misses some codes within the tolerance; the MATLAB search finds them. See the porting notes of `kdtreeRangeSearch`.
- **SIP fits of order 4 and higher.** With `TweakOrder` 4 or more, the WCS can differ
  from `solve-field`'s by a small fraction of a pixel (at most 0.13 pixels in the test
  set), and the log-odds slightly, on the same matched stars. The fit's design matrix
  holds powers of the pixel offsets up to the SIP order, and its condition number is
  about 1e13 to 1e14 at order 4 and 1e17 at order 5, at or past the limit of double
  precision. MATLAB's least-squares solver (QR with column pivoting) and GSL's (QR
  without pivoting) then differ by rounding, and neither answer is more correct than
  the other. Orders up to 3 (the default is 2) agree to machine precision. See the
  porting notes of `fitSipWcs`.
- **Two-match tweak steps with a fixed `Crpix`.** With a fixed reference pixel, a tweak step that has exactly two matched stars fits a rotation whose mirroring is decided by rounding noise in `solve-field`'s SVD, which the port does not reproduce. This has only been seen on a false solve forced with a very low `OddsToSolve`. See the porting notes of `fitTanWcs`.
- **The `.axy` header.** `extractStars` writes the header of a `solve-field` run with no options, so ANTWEAK is always T and ANTWEAKO always 2, even with `Tweak=false` or another `TweakOrder`. `solveField` takes these from its options, not from the file.
- **TIFF orientations 5 to 8.** A TIFF whose Orientation tag turns it by 90 degrees is
  rotated as the TIFF standard says. `solve-field`'s `tifftopnm` (netpbm 11.10) returns a mirrored square crop of it, padded with zeros, so `solve-field` finds different stars. Such files are rare.
- **Camera raw files of untested cameras.** dcraw decides some things per camera: the
  crop of Canon images, the saturation level, which cameras keep their raw colors, the
  bit depth of some formats. The port reproduces the rules these come from (dcraw's camera
  tables, its default saturation, Sony's 12-bit ARW2) and is identical to dcraw on the five
  cameras tested, but dcraw's per-camera code is not ported line by line, so on another
  camera the image can differ from dcraw's. Raw files from cameras dcraw 9.28 does not know
  (Canon CR3 and most cameras released after 2018) cannot be read by
  `solve-field` at all; the port reads them with LibRaw's camera data.
- **The plots.** The plots are drawn with MATLAB graphics, so they look like `solve-field`'s but are not pixel-identical.

## Known limitations

- A 16-bit TIFF keeps only 8 bits of precision, as in `solve-field`: its `tifftopnm` reads TIFFs through libtiff's 8-bit interface. Faint stars can be lost: on one 16-bit test
  image, 60 stars are found from the TIFF against 253 from the same pixels as a PNG.
  Save 16-bit images as PNG or FITS instead.
- Converting a camera raw file takes longer than dcraw does: about 10 s for a 20-megapixel image, against 4 s.
- An 8-bit image (JPEG, 8-bit PNG or TIFF, or 8-bit FITS) with no `DownsampleFactor` uses astrometry.net's sliding-median background, which is slower in MATLAB than in C: about 0.6 s for a 4-megapixel image and up to about 7 s for a 12-megapixel image with a steep background, against 0.3 s. Give `DownsampleFactor` (2 or more) for large images.
- Long blind searches are the slowest case: a median of about 1.5 times `solve-field`'s time, and up to about 4 times (see [Robustness, Accuracy, and Performance](#robustness-accuracy-and-performance)).

## Not supported

The port covers solving an image, not every way of running `solve-field`. There are some features in the MATLAB port that are not (currently) supported:

- other inputs: lists of files, star lists in place of an image (`solveField` reads a
  `.axy` instead), FITS extensions other than the primary one
- other image formats: GIF, BMP, PPM/PGM, compressed (`.gz`, `.fz`) files, the TIFF
  kinds listed under [Supported image formats](#supported-image-formats), and raw files from Fujifilm X-Trans, Sigma Foveon, monochrome or four-color sensors
- SourceExtractor as an alternative to the built-in star extractor
- The star extractor options `--no-remove-lines`, `--uniformize` and `--resort`
- CPU-time limits, verifying an existing WCS, and distortion pre-correction
- custom output file names, the `.new` FITS file, KMZ and SCAMP outputs, and the plot options `--plot-scale` and `--plot-bg`
- the backend config file (`astrometrySettings` takes its place)
- sexagesimal RA and Dec (use degrees)

The reference pages list every unsupported `solve-field` and `image2xy` option.

## Documentation

- **Reference pages:** [`documentation/index.html`](documentation/index.html), one page per public function in the style of the MATLAB documentation (open it in a browser).
- **`help`:** `help solveImage`, `help extractStars`, `help solveField`,
  `help createPlots` and `help astrometrySettings` show the same information in the Command Window. Every internal function has help text too.
- **The algorithm:** [`documentation/PlateSolvingAlgorithm.md`](documentation/PlateSolvingAlgorithm.md), also as a [PDF](documentation/PlateSolvingAlgorithm.pdf).
- **The example images:** [`examples/README.md`](examples/README.md), with each image's `solveImage` call and solution.

## Contributing

Bug reports and pull requests are welcome. Please include the image (or a link to it) and the call that shows the problem. If possible, verify that the image is solved by astrometry's `solve-field` with the equivalent set of options.  Any proposed changes to the solver should keep the results identical to `solve-field`'s.

## Credits and citation

astrometry.net is the work of Dustin Lang, David W. Hogg and the astrometry.net team.
This port would not exist without their algorithm, their code and their index files.
If you use this software in published work, please cite the astrometry.net paper:

> Lang, D., Hogg, D. W., Mierle, K., Blanton, M., & Roweis, S. 2010, "Astrometry.net: Blind astrometric calibration of arbitrary astronomical images", *The Astronomical Journal*, 139, 1782.

The raw files used for testing (camera raw files from the Canon EOS 5D Mark II, Nikon D800, Pentax 645Z, Sony A7R and Fujifilm GFX100S, and FITS images from an Apogee F16M) are by Wei-Hao Wang (王為豪), who makes his raw astrophotography files available in [his Google Drive&trade; folder](https://drive.google.com/drive/folders/0B9-mgz7OQ4fnYzJHLTdwZzRldEU). The test results for them are based on his data.

## License

The MATLAB port is released under the [BSD 3-Clause License](LICENSE). It is derived from
astrometry.net's own source files, which are under a 3-clause BSD license, so their copyright notice is kept in [THIRD_PARTY_NOTICES.txt](THIRD_PARTY_NOTICES.txt), together with the notices
for the FreeBSD quicksort and the 4.4BSD random-number generator whose behavior the port reproduces, and the notice of dcraw, whose raw-file conversion the port reproduces for camera raw images (dcraw is free for all uses except its Foveon functions, which are not ported).

astrometry.net as a whole is distributed under the GPL because it links GPL libraries such as GSL. The port uses none of them, and its sliding-median background filter is written from the published algorithms rather than ported from astrometry.net's GPL-licensed `ctmf.c`.

Two folders hold material under its own license:

- [plots/catalogs](plots/catalogs/README.md): the catalog data drawn on the NGC plot, from OpenNGC (CC BY-SA 4.0), Stellarium (GPL 2.0 or later) and the VizieR catalogue VI/49.
- [examples](examples/README.md): the example images, from nova.astrometry.net under CC BY 3.0.

The index files are not part of this software and are not distributed with it; they are
downloaded separately from astrometry.net (see [The Index Files](#the-index-files)).
