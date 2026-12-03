# Examples

Ten images are provided for trying out the software. Each folder holds one image. They come from the 500-image test set the port was verified against (see
[Testing and verification](../README.md#testing-and-verification)), chosen to cover JPEG and FITS images (16-bit, 32-bit integer, 32-bit and 64-bit floating point), mono and color, blind solves and solves with scale or position hints, and fields from 10 arcminutes to 38 degrees wide.

## What you need

The index files 5203 to 5206 and 4107 to 4119, about 5 GB, saved with
`astrometrySettings` (see [Index files](../README.md#index-files)). With these, all ten examples solve in about a minute in total. Other index files are fine too: with more of them the searches take longer, and an image may solve against a different index file, with the same solution.

## The solutions

These are the solutions astrometry.net 0.97's `solve-field` finds; `solveImage` finds the same ones. RA and Dec are the center of the image. The field of view is width × height, in degrees when the width is a degree or more.

| Example | RA (°) | Dec (°) | Field of view | Index file needed |
|---|---|---|---|---|
| AN14977311 | 134.90737 | −46.02990 | 42.9′ × 28.6′ | 5206 |
| AN5775120 | 188.00341 | 14.42250 | 56.7′ × 36.7′ | 5206 |
| AN10901088 | 308.57519 | 7.35585 | 31.5′ × 70.1′ | 4109 |
| AN6732680 | 302.56924 | 58.81675 | 3.34° × 3.34° | 4111 |
| AN6316435 | 32.42145 | 68.51089 | 38.15° × 31.92° | 4118 |
| AN12209007 | 354.90953 | 6.91157 | 9.9′ × 9.9′ | 5203 |
| AN12708079 | 218.38922 | 21.87870 | 29.0′ × 19.3′ | 5205 |
| AN9269065 | 108.23082 | 13.00346 | 20.7′ × 15.8′ | 5205 |
| AN5764984 | 84.75365 | −2.15419 | 3.42° × 1.92° | 4112 |
| AN9515209 | 183.93820 | 13.06430 | 30.0′ × 30.1′ | 5206 |

## Solving the examples in MATLAB

From this folder, run the example's `solveImage` call:

```matlab
>> solveImage("AN14977311/AN14977311.jpg", DownsampleFactor=2, ConsoleOutput=true)

>> solveImage("AN5775120/AN5775120.jpg", DownsampleFactor=2, ConsoleOutput=true)

>> solveImage("AN10901088/AN10901088.jpg", DownsampleFactor=2, ConsoleOutput=true)

>> solveImage("AN6732680/AN6732680.jpg", DownsampleFactor=2, ConsoleOutput=true)

>> solveImage("AN6316435/AN6316435.jpg", DownsampleFactor=1, ScaleLow=20, ...
       ScaleHigh=50, ScaleUnits="degwidth", Parity="neg", ConsoleOutput=true)

>> solveImage("AN12209007/AN12209007.fits", DownsampleFactor=2, ConsoleOutput=true)

>> solveImage("AN12708079/AN12708079.fits", DownsampleFactor=2, ...
       RA=218.354, Dec=21.887, Radius=1, ConsoleOutput=true)

>> solveImage("AN9269065/AN9269065.fits", DownsampleFactor=2, ...
       ScaleLow=0.608, ScaleHigh=0.912, ScaleUnits="arcsecperpix", ...
       RA=108.25, Dec=13.016667, Radius=15, ConsoleOutput=true)

>> solveImage("AN5764984/AN5764984.fits", DownsampleFactor=2, ConsoleOutput=true)

>> solveImage("AN9515209/AN9515209.fits", DownsampleFactor=2, ConsoleOutput=true)
```

The scale and position hints in these calls are the ones from the image's original submission; the calls without hints are blind solves. Each folder also holds the image's three plots (`-objs.png`, `-indx.png` and `-ngc.png`) as `solveImage` draws them on Linux; add `CreatePlots=true` to draw them again. `ConsoleOutput=true` prints the same console output that astrometry.net's `solve-field` prints. Without `OutputDirectory`, the output files (`.axy`, `.wcs`, `.match`, `.rdls`, `.corr` and `.solved`) are written next to the image; solving it again overwrites them.

## Credits and licenses

Each image was submitted to [nova.astrometry.net](https://nova.astrometry.net) by one of its users, who made it available under the
[Creative Commons Attribution 3.0 Unported license](https://creativecommons.org/licenses/by/3.0/)
(CC BY 3.0). The images are included here unmodified. The example name is "AN" followed by the image's nova number:

| Example | Uploaded by | Source |
|---|---|---|
| AN14977311 | anonymous | [nova.astrometry.net/user_images/14977311](https://nova.astrometry.net/user_images/14977311) |
| AN5775120 | anonymous | [nova.astrometry.net/user_images/5775120](https://nova.astrometry.net/user_images/5775120) |
| AN10901088 | Gottfried Rotter | [nova.astrometry.net/user_images/10901088](https://nova.astrometry.net/user_images/10901088) |
| AN6732680 | NickRowell | [nova.astrometry.net/user_images/6732680](https://nova.astrometry.net/user_images/6732680) |
| AN6316435 | julian | [nova.astrometry.net/user_images/6316435](https://nova.astrometry.net/user_images/6316435) |
| AN12209007 | pkolenczuk | [nova.astrometry.net/user_images/12209007](https://nova.astrometry.net/user_images/12209007) |
| AN12708079 | m.g.l.bakker | [nova.astrometry.net/user_images/12708079](https://nova.astrometry.net/user_images/12708079) |
| AN9269065 | CZ | [nova.astrometry.net/user_images/9269065](https://nova.astrometry.net/user_images/9269065) |
| AN5764984 | anonymous | [nova.astrometry.net/user_images/5764984](https://nova.astrometry.net/user_images/5764984) |
| AN9515209 | astromiki | [nova.astrometry.net/user_images/9515209](https://nova.astrometry.net/user_images/9515209) |

Thanks to all of them for sharing their images.
