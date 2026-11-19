# How Astrometry.net Solves the Sky

*A Detailed Walkthrough of the Blind Plate-Solving Algorithm*

The original 2010 astrometry.net paper describes this algorithm in a few paragraphs. This document works through the same algorithm stage by stage, with the geometry, the statistics, and the loop structure made explicit — written for an amateur astronomer who already knows what plate solving does, and wants to understand how it actually works.

## Contents

- [Part 1 — Overview](#part-1--overview)
  - [1.1 What blind plate solving actually has to do](#11-what-blind-plate-solving-actually-has-to-do)
  - [1.2 The pipeline, stage by stage](#12-the-pipeline-stage-by-stage)
  - [1.3 The complete loop structure](#13-the-complete-loop-structure)
  - [1.4 What persists across a search, and what doesn’t](#14-what-persists-across-a-search-and-what-doesnt)
  - [1.5 How to read the rest of this document](#15-how-to-read-the-rest-of-this-document)
- [Part 2 — Star Extraction](#part-2--star-extraction)
  - [2.1 Purpose, and what a raw image becomes](#21-purpose-and-what-a-raw-image-becomes)
  - [2.2 Background estimation](#22-background-estimation)
  - [2.3 Noise estimation](#23-noise-estimation)
  - [2.4 Thresholding](#24-thresholding)
  - [2.5 Peak detection: connected components](#25-peak-detection-connected-components)
  - [2.6 Deblending — splitting a blob into individual stars](#26-deblending--splitting-a-blob-into-individual-stars)
  - [2.7 Centroiding: the sub-pixel position](#27-centroiding-the-sub-pixel-position)
  - [2.8 Flux measurement and final list construction](#28-flux-measurement-and-final-list-construction)
  - [2.9 Data produced](#29-data-produced)
- [Part 3 — Quad Building](#part-3--quad-building)
  - [3.1 Purpose](#31-purpose)
  - [3.2 Why four stars, and why a code at all](#32-why-four-stars-and-why-a-code-at-all)
  - [3.3 The geometric construction](#33-the-geometric-construction)
  - [3.4 Canonicalization: making one shape produce one code](#34-canonicalization-making-one-shape-produce-one-code)
  - [3.5 Scale and geometric validity constraints](#35-scale-and-geometric-validity-constraints)
  - [3.6 Star selection strategy: the star-count loop](#36-star-selection-strategy-the-star-count-loop)
  - [3.7 Deduplication](#37-deduplication)
  - [3.8 Data produced](#38-data-produced)
- [Part 4 — The Reference Index and Its Search](#part-4--the-reference-index-and-its-search)
  - [4.1 Purpose: two different kinds of query](#41-purpose-two-different-kinds-of-query)
  - [4.2 What’s inside an index file](#42-whats-inside-an-index-file)
  - [4.3 Picking which index files to search](#43-picking-which-index-files-to-search)
  - [4.4 The k-d tree data structure](#44-the-k-d-tree-data-structure)
  - [4.5 Range search: how a query is answered](#45-range-search-how-a-query-is-answered)
  - [4.6 “Jitter” and matching tolerance: two different things](#46-jitter-and-matching-tolerance-two-different-things)
  - [4.7 What a code-match query returns](#47-what-a-code-match-query-returns)
  - [4.8 Data produced / consumed](#48-data-produced--consumed)
- [Part 5 — Verification: the Bayesian Log-Odds Test](#part-5--verification-the-bayesian-log-odds-test)
  - [5.1 The two competing hypotheses](#51-the-two-competing-hypotheses)
  - [5.2 Per-star probability models](#52-per-star-probability-models)
  - [5.3 The role of “uniformize”: calibrating the background rate](#53-the-role-of-uniformize-calibrating-the-background-rate)
  - [5.4 The per-star log-odds contribution](#54-the-per-star-log-odds-contribution)
  - [5.5 A real, documented asymmetry: missing counterparts](#55-a-real-documented-asymmetry-missing-counterparts)
  - [5.6 Matching radius: three distinct scopes](#56-matching-radius-three-distinct-scopes)
  - [5.7 The sequential test: accumulation, order, and stopping](#57-the-sequential-test-accumulation-order-and-stopping)
  - [5.8 The tune-up zone: a genuine three-way decision](#58-the-tune-up-zone-a-genuine-three-way-decision)
  - [5.9 Loop-back: what happens on rejection](#59-loop-back-what-happens-on-rejection)
  - [5.10 Data produced / consumed](#510-data-produced--consumed)
- [Part 6 — WCS Fitting: TAN Projection and SIP Distortion](#part-6--wcs-fitting-tan-projection-and-sip-distortion)
  - [6.1 The TAN (gnomonic) projection model](#61-the-tan-gnomonic-projection-model)
  - [6.2 Initial fit from four points: closed-form orthogonal Procrustes](#62-initial-fit-from-four-points-closed-form-orthogonal-procrustes)
  - [6.3 Refit from many points, after verification](#63-refit-from-many-points-after-verification)
  - [6.4 The SIP polynomial distortion model](#64-the-sip-polynomial-distortion-model)
  - [6.5 Fitting the SIP terms: two independent least-squares solves](#65-fitting-the-sip-terms-two-independent-least-squares-solves)
  - [6.6 The iterative “tweak” refinement loop](#66-the-iterative-tweak-refinement-loop)
  - [6.7 Final outputs](#67-final-outputs)
  - [6.8 Data produced / consumed, by sub-step](#68-data-produced--consumed-by-sub-step)
- [Part 7 — Putting It Together](#part-7--putting-it-together)
  - [7.1 Why this design works without a human in the loop](#71-why-this-design-works-without-a-human-in-the-loop)
  - [7.2 Glossary](#72-glossary)
- [Appendix A — Notation Reference](#appendix-a--notation-reference)
- [Appendix B — Data Flow Across the Whole Pipeline](#appendix-b--data-flow-across-the-whole-pipeline)

## Part 1 — Overview

### 1.1 What blind plate solving actually has to do

Every amateur astronomer who has used *plate solving* knows the outward behavior: you hand it an image with no metadata at all — no telescope pointing model, often not even a rough guess at where the camera was aimed — and it hands back the exact mapping between pixels and sky coordinates, typically in a few seconds. Internally, this is a surprisingly hard search problem. A single 1000×1000 pixel star field might contain a few hundred detected stars. The reference catalog it is being matched against contains well over a billion. There is no shortcut that tries camera orientations one at a time — the space of possible pointings, rotations, and scales is continuous and effectively infinite.

Astrometry.net’s answer is to never search over camera orientation at all. Instead it searches for small, local *shapes*: geometric patterns formed by a handful of stars that are independent of where the telescope was pointed, how the camera was rotated, and (up to a known ambiguity) what the plate scale was. If a shape built from four stars in the image matches a shape built from four stars in the catalog closely enough, that match implies a specific camera pointing — which can then be checked, almost for free, against every other star visible in the frame. This is the single idea the whole algorithm is built around, usually called *geometric hashing*. Everything in this document is really just the machinery needed to make that idea work reliably: how the shapes are built, how they are searched for efficiently against a billion-star catalog, and — the part the original paper says the least about — how the algorithm decides, entirely on its own and without a human ever looking at the result, that a candidate match is trustworthy.

That last point is worth dwelling on before the details start. A geometric-hash search over a large catalog will, occasionally, turn up a coincidental match: four stars in the image that happen to form the same shape as four unrelated stars somewhere else on the sky, purely by chance. If the algorithm accepted every shape match as a solution, it would regularly report confidently wrong answers. What makes astrometry.net trustworthy is a second, independent layer: a statistical test (Part 5) that takes a candidate match, projects the surrounding catalog into the image, and asks whether the *rest* of the field agrees. A coincidental 4-star match essentially never survives contact with the other few hundred stars in the frame.

### 1.2 The pipeline, stage by stage

At the highest level, going from a raw image to a finished astrometric solution passes through the following stages. Each one is the subject of its own Part later in this document; this section only names them and shows how they connect.

1. **Star extraction (Part 2).** Detect point sources in the raw image and reduce it to a list of stars, each with a sub-pixel pixel position and a brightness.
2. **Index and scale-range selection (Part 4).** Using whatever field-of-view estimate is available (even a very loose one), decide which pre-built reference-catalog index files could plausibly contain a match, and in what order to try them.
3. **Quad building (Part 3).** From the image’s own star list, form small groups of four stars and reduce each group’s geometry to a compact numeric code — a shape fingerprint, independent of position, rotation, and scale.
4. **Index search (Part 4).** Look up each code in a searchable index built the same way from real catalog stars, using a k-d tree range search. A hit proposes a tentative correspondence: these four image stars are those four catalog stars.
5. **Provisional WCS fit (Part 6).** From just the four matched points, fit a first-pass World Coordinate System (WCS) — the mapping between pixels and sky coordinates.
6. **Statistical verification (Part 5).** Project the surrounding catalog through that provisional WCS and compare it, star by star, against the rest of the image’s own detections. Accumulate evidence for and against the hypothesis that this WCS is correct, and decide: accept, reject, or attempt one quick refinement (“tune-up”) before deciding again.
7. **Final WCS refinement (Part 6).** Once a candidate is accepted, refit the WCS using every verified correspondence (not just the original four), and optionally fit a polynomial distortion correction (SIP) that absorbs any residual optical distortion.
8. **Output.** Write the final solution: the fitted WCS, and the full correspondence between image stars and catalog stars.

On paper that reads like a straight-line pipeline. It is not. Nearly every stage from (3) through (6) sits inside a loop, and a failure at verification does not restart the whole search — it quietly resumes one level up, at the next candidate. Understanding *where* the algorithm loops, and what exactly triggers each loop-back, is at least as important as understanding the stages themselves, so the rest of this section works through that structure in detail before Parts 2–6 fill in the mathematics.

### 1.3 The complete loop structure

Figure 1.1 lays out the full pipeline with every loop made explicit. The nesting, from outermost to innermost, is:

- **Loop A — index batches.** The reference index is split across many files, each covering one small patch of sky at one band of quad physical sizes (Part 4.3). Every batch of index files whose scale band could plausibly match the image is tried in turn.
- **Loop B — star count.** Within a given index batch, the search does not consider the whole star list at once. It starts with only the brightest star and admits one more star at a time, re-attempting the search after each admission (Part 3.6). This is the search’s notion of “trying fainter stars if the bright ones alone don’t solve it.”
- **Branches 1 and 2.** At each star count, the newly admitted star is tried in two distinct roles: as a new quad’s primary corner star, and as an additional (“extra”) star folded into quads whose corners were already fixed at an earlier, smaller star count.
- **Loop C — candidate quads**, **Loop D — code variants**. For each eligible grouping of stars, every valid quad and every symmetry variant of its code (Part 3.4) is generated and queried against the index.
- **Loop E — index hits.** Each code query can return more than one candidate reference quad. Every hit is tried: a provisional WCS is fit, and the candidate is sent to verification.

A rejection at verification does not unwind the whole search — it resumes at exactly the next iteration of Loop E (the next index hit), or, once that is exhausted, the next iteration of Loop D, then C, and so on outward. An acceptance does the opposite: it immediately collapses *every* enclosing loop at once and proceeds straight to final refinement. There is, by default, no “keep searching for a possibly better match” behavior — the first candidate whose statistical evidence clears the acceptance threshold is the answer.

![Figure 1.1](algorithmFigures/figure-1.1.png)

**Figure 1.1.** *The full nested-loop structure, from raw image to written solution. Loops A–E are described in §1.3; the reject/tune-up/accept split is the verification decision covered in Part 5.*

A field that never produces an acceptable match exhausts this whole structure from the inside out: once the star-count cap is reached with nothing accepted, the search gives up on the current index batch and moves to the next one (Loop A); once every batch is exhausted, the field is reported unsolved. A configured wall-clock or CPU-time budget is checked at multiple points throughout — roughly once per second of search time, and explicitly before starting each new batch — and can abort the whole search early, functionally the same as exhaustion except the outcome is reported as time-limited rather than search-space-exhausted.

### 1.4 What persists across a search, and what doesn’t

- The detected star list itself is built once, by extraction, and never rebuilt mid-search. “Increasing depth” in Loop B means admitting more of an already-fixed, brightness-sorted list — not re-detecting stars.
- Diagnostic counters (quads tried, codes matched, scale-compatible quads, stars verified) accumulate across the entire search, not per batch or per star count — useful for understanding how much work a solve actually did.
- A running best-evidence value is tracked across every candidate verified, whether accepted or not. It never gates the search; it exists purely so that a field which fails to solve can still report how close the closest candidate came.
- Per-field geometric bookkeeping used by verification — in particular, which pairs of detected stars are close enough together that they likely represent one physical star seen twice (Part 3.7) — is computed once for the whole field and reused across every candidate, rather than recomputed per quad.
- Exact duplicate quads are avoided structurally, by how the star-index ranges in Loops B/C are bounded, rather than by remembering and filtering previously tried combinations.

### 1.5 How to read the rest of this document

Parts 2 through 6 each cover one stage from the list in §1.2, in the order the algorithm actually executes them, going into full mathematical detail: the governing equations, the data each stage consumes and produces, and — explicitly flagged wherever it occurs — any additional looping internal to that stage beyond the master structure already described above. Part 7 closes with a short synthesis of why this design works as a fully automatic, human-review-free system, plus a glossary. Appendix A collects every symbol used in the document in one table; Appendix B is a single data-flow table spanning the whole pipeline.

A note on scope: this document describes the *algorithm* — the mathematics and control flow astrometry.net actually executes — not any particular software implementation of it. Every equation and every loop condition described here was checked directly against the original astrometry.net C source, cross-referenced against a from-scratch, line-by-line port of that source built specifically to make the algorithm’s exact behavior easy to study.

## Part 2 — Star Extraction

### 2.1 Purpose, and what a raw image becomes

Extraction turns a raw image — a grid of intensity values, nothing more — into a catalog of point-source detections. Every later stage works entirely off this catalog; none of them ever look at the raw pixels again. Concretely, extraction takes the raw image and produces a list of stars, each carrying a sub-pixel *position* (x, y in pixel coordinates), a *flux* (background-subtracted brightness at the detection), and the *local sky background* at that position. The list is sorted brightest-first and cleaned of obvious artifacts before being handed onward.

Before detection begins, the image is mildly smoothed and block-averaged down to a coarser working resolution (this reduces both processing cost and pixel-level noise); all detection happens on this downsampled image, and star positions are rescaled back to full-resolution pixel coordinates only at the very end.

### 2.2 Background estimation

A star sits on top of a smoothly varying sky background — twilight glow, light pollution, vignetting — and that background has to be estimated and subtracted before any consistent brightness threshold can be applied. This is done by grid-based median filtering with interpolation, using one tunable parameter: a half-box size H (a spacing of 100 pixels by default).

A sparse grid of nodes, spaced H pixels apart, is laid across the image (extending slightly past both edges). At each grid node, a box of half-width H around that node (clipped to the image) is extracted, and the *median* pixel value inside that box becomes the background estimate at that one node:

<a id="eq-2.2-1"></a>

```math
\operatorname{grid}(j,i) = \operatorname{median}\left\{\, I(y,x) \;:\; |y-y_j| \le H,\ \ |x-x_i| \le H \,\right\} \tag{2.2-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\operatorname{grid}(j,i)$ | Background estimate at the grid node in grid row $j$, grid column $i$ |
| $I(y,x)$ | Value of the (downsampled) image pixel at row $y$, column $x$ |
| $x_i,\ y_j$ | Pixel column and row of grid node $(j, i)$ |
| $H$ | Half-box size: grid spacing and box half-width (100 pixels by default) |

![Figure 2.1](algorithmFigures/figure-2.1.png)

**Figure 2.1.** *The sparse median-filtering grid. At every grid node, the median of a surrounding half-width-H box becomes that node’s background estimate; only a coarse grid of these nodes is ever computed directly.*

The median is deliberately robust: it is essentially unaffected by the handful of bright stars that might happen to fall inside any one box, unlike a mean would be. The full-resolution background surface is then reconstructed from this sparse grid by a separable piecewise-quadratic interpolation kernel, applied independently along each axis and combined as a tensor product:

<a id="eq-2.2-2"></a>

```math
B(j_p,i_p) = \sum_j \sum_i \operatorname{grid}(j,i)\; w_y(j_p,j)\; w_x(i_p,i) \tag{2.2-2}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $B(j_p,i_p)$ | Interpolated background at pixel row $j_p$, column $i_p$ |
| $j_p,\ i_p$ | Row and column of the pixel whose background is being estimated |
| $j,\ i$ | Row and column indices of the grid nodes (summed over) |
| $\operatorname{grid}(j,i)$ | Median background estimate at grid node $(j, i)$ ([Equation (2.2-1)](#eq-2.2-1)) |
| $w_y(j_p,j),\ w_x(i_p,i)$ | One-dimensional interpolation weights along $y$ and $x$: the kernel $w(d)$ of [Equation (2.2-3)](#eq-2.2-3), evaluated at the fractional distance between the pixel and the node |

where the one-dimensional kernel weight, as a function of the fractional distance d from a grid node (in units of the half-box size), is

<a id="eq-2.2-3"></a>

```math
w(d) = \begin{cases} 0.75 - d^2 & 0 \le d < 0.5 \\ 0.5\,(d - 1.5)^2 & 0.5 \le d < 1.5 \\ 0 & d \ge 1.5 \end{cases} \tag{2.2-3}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $w(d)$ | One-dimensional interpolation kernel weight |
| $d$ | Distance from a grid node, as a fraction of the half-box size $H$ |

This is a Catmull-Rom–like kernel: it produces a smooth, continuously varying background surface from a small number of median samples, without the ringing artifacts a naive spline could introduce near sharp local variations.

![Figure 2.2](algorithmFigures/figure-2.2.png)

**Figure 2.2.** *The piecewise-quadratic interpolation kernel used along each axis to reconstruct a smooth background surface from the sparse median grid.*

This background surface $B$ ([Equation (2.2-2)](#eq-2.2-2)) is subtracted directly from the (downsampled) image; every later step in extraction works on this background-subtracted image, never the raw one.

An 8-bit image (a JPEG, or an 8-bit FITS image) extracted with no downsampling is handled differently, as in solve-field: the background at every pixel is the exact median of the full half-width-H box around that pixel (with the image's edge pixels repeated beyond its border), not an interpolated grid, and the detection and saddle thresholds default to 4σ and 2σ instead of 8σ and 5σ. H is reduced to fit an image smaller than 2H+1 pixels.

The subtraction can be switched off (`NoBackgroundSubtraction`, solve-field’s `--no-background-subtraction`) for an image whose background is already near zero, such as one a survey pipeline has already background-subtracted. The later steps then work on the image as it is: each star’s flux is its pixel value, and its background is 0. A fixed global background level (`GlobalBackground`, image2xy’s `-G`) also switches the subtraction off; that level is added to the detection threshold instead (§2.4) and moved from each star’s flux to its background (§2.8).

### 2.3 Noise estimation

A single global noise level σ is also needed — not for subtraction, but to set a detection threshold (§2.4) relative to the typical size of random pixel-to-pixel fluctuations. It is estimated, before background subtraction, from the *downsampled* image via a robust pairwise-difference method. Pixels are sampled on a coarse grid, and for each sample the absolute difference between two pixels separated diagonally by a fixed 5-pixel lag is recorded:

<a id="eq-2.3-1"></a>

```math
d_k = \left|\, I(y_k, x_k) - I(y_k + 5,\ x_k + 5) \,\right| \tag{2.3-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $d_k$ | Absolute difference for noise sample $k$ |
| $I(y,x)$ | Value of the downsampled image pixel at row $y$, column $x$ (before background subtraction) |
| $x_k,\ y_k$ | Pixel column and row of sample $k$ on the coarse sampling grid |

If only a handful of samples are available, σ is simply the RMS of these differences. Otherwise, a more outlier-robust order-statistic estimator is used: since the difference of two independent Gaussian samples has standard deviation √2 times the per-pixel σ, a chosen quantile of the |d| distribution can be inverted through the Gaussian error function to recover σ without ever computing a plain (outlier-sensitive) standard deviation:

<a id="eq-2.3-2"></a>

```math
k = \left\lfloor N_{\mathrm{diff}} \cdot \operatorname{erf}\!\left(N_\sigma / \sqrt{2}\right) \right\rfloor, \qquad \sigma = \frac{q_{k+1}}{N_\sigma \sqrt{2}} \tag{2.3-2}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $k$ | Rank of the order statistic used |
| $N_{\mathrm{diff}}$ | Number of sampled differences $d_k$ ([Equation (2.3-1)](#eq-2.3-1)) |
| $N_\sigma$ | Quantile parameter: starts at 0.7 and steps up by 0.1 until the estimate is valid |
| $q_{k+1}$ | The $(k+1)$-th smallest of the sampled differences $d_k$ |
| $\sigma$ | Estimated global per-pixel noise level |

starting from a quantile parameter $N_\sigma = 0.7$ and stepping upward by 0.1 until a valid (non-degenerate) estimate is obtained. Because it works from an order statistic rather than a sum of squares, this estimator tolerates a meaningful fraction of the sampled pairs landing on stars or cosmic rays without being thrown off.

### 2.4 Thresholding

After background subtraction, the image is smoothed once more with a Gaussian matching the assumed stellar point-spread function width $\sigma_{\mathrm{psf}}$ (1.0 pixel by default) — this is what actually gets thresholded, not the raw background-subtracted image, because matched-filtering against the expected star shape improves the detection signal-to-noise ratio. The detection threshold applied to this smoothed image is

<a id="eq-2.4-1"></a>

```math
\mathrm{limit} = \frac{\sigma}{2\sqrt{\pi}\,\sigma_{\mathrm{psf}}}\; p_{\mathrm{lim}} \tag{2.4-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\mathrm{limit}$ | Detection threshold applied to the PSF-smoothed, background-subtracted image |
| $\sigma$ | Global per-pixel noise level ([Equation (2.3-2)](#eq-2.3-2)) |
| $\sigma_{\mathrm{psf}}$ | Assumed stellar point-spread-function width, as a Gaussian sigma (1.0 pixel by default) |
| $p_{\mathrm{lim}}$ | Peak significance: number of noise-sigma required for a detection (8.0 by default) |

where $p_{\mathrm{lim}}$ (“peak significance,” 8.0 by default) is the number of noise-sigma required for a detection, and the factor $2\sqrt{\pi}\,\sigma_{\mathrm{psf}}$ rescales the raw per-pixel noise level into the equivalent noise level *after* PSF smoothing — so $p_{\mathrm{lim}}$ has a consistent meaning (“how many sigma of the smoothed image”) no matter what PSF width is assumed.

### 2.5 Peak detection: connected components

A binary significance mask is built from every pixel exceeding the threshold, then dilated: every pixel within a square box of half-width $\lfloor 3\sigma_{\mathrm{psf}} \rfloor$ pixels (3 by default) of any thresholded pixel is also marked “on.” This padding keeps the low-significance wings around a bright core attached to its own detection, and merges nearby detections that the raw threshold alone would have split apart.

This mask is then labeled into connected components using 8-connectivity (a pixel belongs to the same blob as any of its 8 neighbors, not only the 4 orthogonal ones), giving every disjoint island of “on” pixels a unique blob label. Any blob smaller than 3×3 pixels, or larger than a configured maximum size (2000×2000 by default — this excludes enormous saturated or extended regions from the expensive deblending step below), is discarded before any further processing.

### 2.6 Deblending — splitting a blob into individual stars

A single connected blob frequently contains more than one star — a close visual double, or several members of a crowded cluster or nebula, all merged together by the threshold above. This step is the algorithmic heart of extraction: deciding, for every local brightness maximum inside a blob, whether it is a genuinely separate star or merely a bump on the wing of a brighter neighbor.

For each surviving blob, a bounding-box cutout is extracted and lightly re-smoothed. Every interior pixel that exceeds a floor (set to σ) and is the strictly brightest pixel in its own 3×3 neighborhood is flagged as a *candidate peak*. Candidates are then sorted brightest-first and pruned one at a time, from faintest to brightest, by two independent tests — each comparing a candidate only against candidates *brighter* than itself:

#### The saddle-connectivity test

For a candidate peak of brightness $I_{\mathrm{pk}}$, a re-threshold level is set some number of noise-sigma below the candidate’s own height — the “saddle significance,” s, 5.0 by default — but never below the noise floor σ, nor above 99% of the peak’s own height:

<a id="eq-2.6-1"></a>

```math
\mathrm{level} = \operatorname{clip}\!\left(I_{\mathrm{pk}} - s\,\sigma,\ \ \sigma,\ \ 0.99\, I_{\mathrm{pk}}\right) \tag{2.6-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\mathrm{level}$ | Re-threshold level for the saddle-connectivity test |
| $\operatorname{clip}(a,\ lo,\ hi)$ | $a$, limited to the range $[lo, hi]$ |
| $I_{\mathrm{pk}}$ | Brightness of the candidate peak |
| $s$ | Saddle significance (5.0 by default) |
| $\sigma$ | Global per-pixel noise level ([Equation (2.3-2)](#eq-2.3-2)) |

The cutout is re-thresholded at this level and re-labeled into connected components, exactly as in §2.5, but now local to just this one blob. If the candidate’s pixel now falls in the same connected component as any brighter candidate, it is discarded: raising the threshold nearly all the way up to the candidate’s own height still leaves an unbroken bridge of bright pixels connecting it to the brighter peak, meaning the valley (the *saddle*) between them is not deep enough — less than s sigma below the fainter peak’s own height — to count as two separate stars.

![Figure 2.3](algorithmFigures/figure-2.3.png)

**Figure 2.3.** *The saddle-connectivity test. Left: a shallow valley between two peaks means the fainter one is merged into the brighter. Right: a deep enough valley (at least s sigma below the fainter peak) keeps both as separate detections.*

#### The minimum-separation test

Independently of the saddle test, a candidate closer than a fixed distance $d_{\mathrm{lim}}$ (1.0 pixel by default) to any brighter candidate is discarded outright:

<a id="eq-2.6-2"></a>

```math
(\Delta x)^2 + (\Delta y)^2 < d_{\mathrm{lim}}^2 \tag{2.6-2}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\Delta x,\ \Delta y$ | Pixel offsets between the candidate peak and a brighter candidate |
| $d_{\mathrm{lim}}$ | Minimum separation between peaks (1.0 pixel by default) |

#### A real subtlety: the brightest peak is never tested

Because pruning proceeds from faintest to brightest, and each candidate is only ever compared against candidates brighter than itself, the single brightest peak in a blob is never compared against anything at all — it is unconditionally kept, in every case, with no way for it to be discarded as a “satellite” of anything else. Every fainter local maximum is judged purely by its relationship to brighter peaks, never to fainter ones. A further wrinkle: a fainter peak is tested against its brighter “anchor” using that anchor’s own, still-unpruned position — even if the anchor itself later turns out to be merged into a still-brighter peak. A chain of closely spaced peaks can therefore each independently point to a not-yet-resolved intermediate peak, rather than all pointing to the blob’s single ultimate maximum.

Two caps bound how many peaks this step can ever produce: a per-blob cap of 1000 candidates, and a whole-image cap of 10,000 accumulated peaks. The whole-image cap is enforced simply by halting the scan over remaining blobs the moment it is reached, in raster order of blob label — not by any brightness-based selection — so an extremely crowded field can specifically lose peaks from whichever blobs happen to be scanned last.

### 2.7 Centroiding: the sub-pixel position

Every surviving peak gets a sub-pixel position from a closed-form two-stage fit, first attempted on the 3×3 pixel neighborhood around the integer peak location.

For each of the 3 rows, a parabola is fit to that row’s 3 pixel values ($I_{0}$, $I_{1}$, $I_{2}$ as a function of local column position 0, 1, 2):

<a id="eq-2.7-1"></a>

```math
a = 0.5\,(I_2 - 2 I_1 + I_0), \qquad b = I_1 - I_0 - a, \qquad x^* = -\frac{b}{2a} \tag{2.7-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $I_0,\ I_1,\ I_2$ | Pixel values at local positions 0, 1, 2 along one row (or column) of the 3×3 neighborhood |
| $a,\ b$ | Quadratic and linear coefficients of the parabola through those three values |
| $x^*$ | Position of the parabola's peak along that row, in local coordinates (0 to 2) |

giving a column-position estimate for each row (rejected if the fit is degenerate, a = 0, or the result falls outside the 3×3 box). The identical fit applied to each column gives a row-position estimate. A line is then fit through the resulting three row-based estimates:

<a id="eq-2.7-2"></a>

```math
m_x = \frac{x^*_2 - x^*_0}{2}, \qquad b_x = \frac{1}{3} \sum_{\mathrm{row}} x^*_{\mathrm{row}} \tag{2.7-2}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $m_x$ | Slope of the line through the three row-fit peak positions (change in $x$ per row) |
| $b_x$ | Mean of the three row-fit peak positions |
| $x^*_0,\ x^*_2$ | Peak positions from the parabola fits ([Equation (2.7-1)](#eq-2.7-1)) of rows 0 and 2 |
| $x^*_{\mathrm{row}}$ | Peak position from the parabola fit of each row (summed over the three rows) |

(and symmetrically for the three column-based estimates), and the two lines — one describing how the row-fit x-position varies with row, the other how the column-fit y-position varies with column — are solved simultaneously for their intersection, the sub-pixel centroid:

<a id="eq-2.7-3"></a>

```math
\hat{x} = \frac{m_x(b_y - m_y - 1) + b_x}{1 + m_x m_y}, \qquad \hat{y} = m_y(\hat{x} - 1) + b_y \tag{2.7-3}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\hat{x},\ \hat{y}$ | Sub-pixel centroid within the 3×3 neighborhood |
| $m_x,\ b_x$ | Slope and mean of the row-fit line ([Equation (2.7-2)](#eq-2.7-2)) |
| $m_y,\ b_y$ | Slope and mean of the column-fit line (the same construction applied to the columns) |

![Figure 2.4](algorithmFigures/figure-2.4.png)

**Figure 2.4.** *Sub-pixel centroiding: independent parabolic fits along each row and column are combined into an intersection point — the sub-pixel peak position within the 3×3 neighborhood.*

If this fails — the intersection falls outside the 3×3 box, or any of the row/column parabolas was degenerate — the identical procedure is retried on a 5×5 neighborhood sampled every other pixel (treated as a coarser 3×3 grid), with a successful result scaled back down by 2×. If that also fails, the position falls back to the plain integer, dead-reckoned pixel location.

### 2.8 Flux measurement and final list construction

Each peak’s centroid is rounded to the nearest integer pixel in the background-subtracted, downsampled image. Flux is read directly from that image at the rounded pixel; the local background is recovered as the difference between the original (pre-subtraction) pixel value and the flux. Positions are then rescaled from downsampled pixel coordinates back to full-resolution FITS pixel coordinates, consistent with each downsampled pixel representing the average of an S×S block of original pixels:

<a id="eq-2.8-1"></a>

```math
x_{\mathrm{full}} = (x_{\mathrm{ds}} - 0.5) \cdot S + 0.5 \tag{2.8-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $x_{\mathrm{full}}$ | Position in full-resolution FITS pixel coordinates (the same formula applies to $y$) |
| $x_{\mathrm{ds}}$ | Position in downsampled pixel coordinates |
| $S$ | Downsample factor: each downsampled pixel averages an $S \times S$ block of original pixels |

The list is then post-processed in three steps before being handed to the solving stage:

1. **Line-artifact removal.** X and Y positions are separately binned into 1-pixel-wide histograms; any bin whose occupancy is statistically implausible under a Poisson model of the expected count is flagged as an artifact (a satellite trail, a hot-pixel column) and every source in that bin is dropped.
2. **Brightness sort.** Sources are sorted independently by flux and by (flux + background), and the two orderings are interleaved — best of each first — so genuinely bright sources cluster near the front of the list regardless of which measure ranks them highest.
3. **Spatial uniformization.** The brightness-sorted list is binned into a roughly 10-bin spatial grid (sized to the field’s aspect ratio) and re-ordered round-robin by within-bin rank — all rank-0 sources across every bin first, then all rank-1, and so on — so that one dense cluster of many faint-but-detected sources cannot bury genuinely brighter, spatially isolated sources far down the list.

This spatial re-ordering matters downstream: quad building (Part 3) and the star-count loop (Part 1, Loop B) both work through the star list from the front, so a list dominated early on by one crowded region would bias the whole search toward that one part of the sky before ever trying anything else.

### 2.9 Data produced

Extraction hands the solver a list of detected stars, each carrying:

- **Position —** sub-pixel (x, y), full-resolution image pixel coordinates.
- **Flux —** background-subtracted brightness at the detection.
- **Local background —** the sky level at that position, before subtraction.

together with one noise estimate σ for the whole image (not per star) and the original image dimensions. The list handed onward is already cleaned of line/trail artifacts, sorted brightest-first by an interleaved flux/total-flux criterion, and spatially uniformized so that no single crowded region dominates its front end.

## Part 3 — Quad Building

### 3.1 Purpose

Quad building converts the field’s own detected star list (Part 2) into small groups of four stars — *quads* — and reduces each group’s geometry to a short numeric vector, its *code*. These codes are exactly the search keys queried against the pre-built reference index in Part 4. This section covers only the image side: building quads live, at solve time, from the stars this particular image happened to detect. The reference-catalog side — how the same codes were computed once, offline, from real catalog stars — is covered in Part 4.

### 3.2 Why four stars, and why a code at all

Four points in a plane carry eight numbers of raw positional information. But any rigid-plus-scale transformation — 2 degrees of freedom for translation, 1 for rotation, 1 for uniform scale, 4 in total — can be applied to those four points without changing their intrinsic shape at all. Fix a canonical frame that removes exactly those 4 degrees of freedom, and what remains is a 4-number “shape fingerprint” that does not care where the four stars sit in the image, how the image happens to be rotated, or what the plate scale is.

This is the core trick, usually called *geometric hashing*. Instead of brute-force comparing every triangle or angle formed by field stars against every triangle formed by catalog stars — a combinatorial explosion against a billion-star catalog — both sides independently reduce their star groupings to points in a small, fixed-dimensional code space. Matching an image quad against the catalog then becomes an ordinary nearest-neighbor lookup in that space (Part 4), not a geometric search.

### 3.3 The geometric construction

Two of a candidate quad’s stars are designated the *backbone pair*, labeled A (the origin of the local frame) and B (its far corner). With

<a id="eq-3.3-1"></a>

```math
\vec{d} = B - A = (d_x, d_y), \qquad s = |\vec{d}\,|^2 = d_x^2 + d_y^2 \tag{3.3-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $A,\ B$ | Pixel positions of the backbone stars: $A$ (the code frame's origin) and $B$ (its far corner) |
| $\vec{d}$ | Backbone separation vector |
| $d_x,\ d_y$ | Components of $\vec{d}$ (pixels) |
| $s$ | Squared backbone separation (pixels²) |

a similarity transform (rotation plus uniform scale, no shear) is built so that A lands at the code frame’s origin (0, 0) and B lands at its opposite corner (1, 1) — that is, A and B sit on the *diagonal* of a unit square, not on one of its edges. The rotation-and-scale pair used to do this is

<a id="eq-3.3-2"></a>

```math
\cos\theta = \frac{d_x + d_y}{s}, \qquad \sin\theta = \frac{d_y - d_x}{s} \tag{3.3-2}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\theta$ | Rotation angle of the local code frame |
| $\cos\theta,\ \sin\theta$ | Rotate-and-scale pair; not a true cosine/sine, since their squares sum to $2/s$ |
| $d_x,\ d_y$ | Components of the backbone separation vector ([Equation (3.3-1)](#eq-3.3-1)) |
| $s$ | Squared backbone separation ([Equation (3.3-1)](#eq-3.3-1)) |

The two quantities in [Equation (3.3-2)](#eq-3.3-2) are not a literal cosine/sine pair — cos²θ + sin²θ = 2/s, not 1 — because the same two numbers simultaneously encode both the rotation angle and a uniform scale factor of √2/|d⃗|. This is a deliberate economy: one 2-number pair does the work a separate angle and scale would otherwise need.

Every other (“extra”) star P in the quad is mapped into this same frame by translating relative to A and applying the identical rotate-scale map:

<a id="eq-3.3-3"></a>

```math
x_P = p_x\cos\theta + p_y\sin\theta, \qquad y_P = -p_x\sin\theta + p_y\cos\theta \tag{3.3-3}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $x_P,\ y_P$ | Code-frame coordinates of extra star $P$ |
| $p_x,\ p_y$ | Pixel offsets of $P$ from backbone star $A$: $p_x = P_x - A_x$, $p_y = P_y - A_y$ |
| $\cos\theta,\ \sin\theta$ | Rotate-and-scale pair ([Equation (3.3-2)](#eq-3.3-2)) |

with $p_x = P_x - A_x$ and $p_y = P_y - A_y$. For a 4-star quad with two extras C and D, the code is the 4-vector ($x_{C}$, $y_{C}$, $x_{D}$, $y_{D}$); a 5-star quad (up to 3 extras) yields a 6-vector. Because A and B are fixed at (0, 0) and (1, 1) by construction, the code’s dimensionality is exactly the number of residual shape degrees of freedom left over after removing translation, rotation, and scale — nothing more.

![Figure 3.1](algorithmFigures/figure-3.1.png)

**Figure 3.1.** *Left: four field stars in raw pixel coordinates, with the backbone pair A, B defining a baseline. Right: the same quad after the rotate-scale transform — A and B are fixed at opposite corners of a unit square, and the extras’ positions inside it are the shape code.*

### 3.4 Canonicalization: making one shape produce one code

A given physical 4-star configuration is ambiguous in several ways that have to be resolved so the *same* quad always produces the *same* searchable code, no matter which arbitrary choices were made while generating it.

#### Backbone exchange (A ↔ B)

Swapping which of the two backbone stars is called A versus B is algebraically equivalent to reflecting the whole code through the unit square’s center, (0.5, 0.5):

<a id="eq-3.4-1"></a>

```math
c \;\longmapsto\; 1 - c \qquad \text{(every code coordinate, on } A \leftrightarrow B \text{ exchange)} \tag{3.4-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $c$ | Any code coordinate ($x$ or $y$ of an extra star) |
| $A \leftrightarrow B$ | Exchange of the two backbone stars |

applied to every code coordinate at once (with the A/B star labels swapped to match). This variant is generated unconditionally for every candidate quad — both orderings are always searched.

#### Parity (the mirror ambiguity)

Because the true handedness of the image — whether it appears flipped relative to the sky, as from a mirror in the optical path — is not known in advance, a second, independent variant is produced by swapping each extra star’s own x and y code coordinates: a reflection across the square’s diagonal, representing the mirror image of the quad. Both parities are searched unless the caller has already restricted the search to one, in which case only that one is produced.

![Figure 3.2](algorithmFigures/figure-3.2.png)

**Figure 3.2.** *The four code variants a single raw geometric quad produces: normal, backbone-exchanged, parity-flipped, and both. All are valid encodings of the same physical four stars, and (unless the search is restricted to one parity) all are searched.*

#### Extras ordering

With more than one extra star, there is no inherent reason one particular star should be labeled “C” rather than “D.” Every ordering is tried, but two pruning rules — applied only when the reference index being searched requests them — discard orderings that cannot possibly be canonical, so the same physical quad is not searched redundantly under every one of its equivalent labelings. The primary rule requires consecutive extras’ code-x values to be non-decreasing, up to the geometric code tolerance τ:

<a id="eq-3.4-2"></a>

```math
x_{\mathrm{extra}_k} \le x_{\mathrm{extra}_{k+1}} + 1.5\,\tau \tag{3.4-2}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $x_{\mathrm{extra}_k}$ | Code-frame $x$ coordinate of the $k$-th extra star in the ordering being tested |
| $\tau$ | Geometric code tolerance |

A second rule additionally bounds the *running mean* of the code-x values at every prefix length, not just the full quad, pruning partial orderings as early as possible during quad construction.

### 3.5 Scale and geometric validity constraints

#### Backbone separation (scale)

A candidate 4-star grouping is only built into a quad at all if the squared A–B distance s falls within a pixel-space range derived from the reference index being searched: that index’s own known quad-size range in arcseconds, combined with the image’s assumed plate-scale bounds. Writing the index’s size range as [$\theta_{\mathrm{min}}$, $\theta_{\mathrm{max}}$] and the image’s plate-scale bounds (arcsec/pixel) as [$u_{\mathrm{lo}}$, $u_{\mathrm{hi}}$]:

<a id="eq-3.5-1"></a>

```math
AB_{\min} = \frac{\theta_{\min}}{u_{\mathrm{hi}}} - f, \qquad AB_{\max} = \frac{\theta_{\max}}{u_{\mathrm{lo}}} + f \tag{3.5-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $AB_{\min},\ AB_{\max}$ | Allowed range of the backbone $A$–$B$ distance (pixels) |
| $\theta_{\min},\ \theta_{\max}$ | The index file's quad-size range (arcsec) |
| $u_{\mathrm{lo}},\ u_{\mathrm{hi}}$ | The image's plate-scale bounds (arcsec/pixel) |
| $f$ | Fudge term: how far a star can move (pixels) before it alone exceeds the code tolerance ([Equation (4.3-2)](#eq-4.3-2)) |

where the fudge term $f$ ([Equation (4.3-2)](#eq-4.3-2)) accounts for how far a star could move, in pixels, before it alone would exceed the code tolerance τ — guarding against rejecting quads that sit right at the nominal size boundary before code matching (Part 4) ever gets a chance to judge them. This gate is checked at two stages: a cheap, broad version — the union of every attached index’s own range — is applied first, before the more expensive per-star geometry (§3.3) is computed at all.

#### Extras’ bounding region (“in box”)

Given a backbone pair that already passed the scale gate, a candidate extra star, transformed into the local frame as ($x_{P}$, $y_{P}$), is only admitted if it lies within the circle circumscribing the unit square — centered at (0.5, 0.5), radius 1/√2 — with a small tolerance margin:

<a id="eq-3.5-2"></a>

```math
(x_P^2 - x_P) + (y_P^2 - y_P) \le \tau\,(\sqrt{2} + \tau) \tag{3.5-2}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $x_P,\ y_P$ | Code-frame coordinates of candidate extra star $P$ ([Equation (3.3-3)](#eq-3.3-3)) |
| $\tau$ | Geometric code tolerance |

Since A and B sit exactly at two opposite corners of the unit square, this circle is precisely the *smallest* circle containing that square — so extras must land close to (not necessarily strictly inside) the square itself, not merely anywhere in the image (see the dashed circle in Figure 3.1, right panel). Only extras passing this test are eligible; a quad’s full extras set is then any combination of eligible stars for that backbone pair, not filtered further by brightness.

### 3.6 Star selection strategy: the star-count loop

Field stars enter this stage already sorted brightest-first (Part 2). Quad building only ever works within a bounded window of that list — the N brightest stars currently under consideration, capped at 1000 regardless of configuration. Within that window, every pair of stars (with one preceding the other in the sorted list) is tried as a backbone candidate subject to the scale gate above; for each surviving pair, every eligible other star in the window may serve as an extra, and every admissible combination of extras is enumerated — brightness ordering only decides which stars are *in the window at all*, not which combinations are tried once a backbone pair is fixed.

The window itself grows under the outer star-count loop introduced in Part 1 (§1.3, Loop B): the search is run against stars 1 through n for successively larger n, one star admitted at a time. At each new star count, the newly admitted star is tried both as a fresh quad’s primary corner (Branch 1) and as an additional extra folded into quads whose corners were already fixed at an earlier, smaller count (Branch 2) — so a star that was too faint to anchor a quad by itself can still contribute once a suitable backbone pair has already been found among brighter stars. The loop advances to the next star count once every quad reachable at the current count has been tried without an accepted match, and stops — for this index batch — the moment either an accepted match is found anywhere, or the configured star-count cap is reached.

### 3.7 Deduplication

Separately from quad construction itself, a per-field precomputation identifies pairs of *detections* — not quads — in the field’s own star list that sit so close together in pixel space that they likely represent the same physical star, seen twice (a blended source, or an extraction artifact), rather than two genuinely distinct stars. This closeness test is computed once per field and reused across every quad-candidate verification attempt the search performs, rather than being re-derived for each one. It matters later, in Part 5: without it, a single physical star could be double-counted as two independent matches (or mismatches) during statistical verification, quietly inflating or deflating the evidence for a candidate solution.

### 3.8 Data produced

Each surviving quad candidate carries forward:

- **Constituent stars —** the 4 (or up to 5) field-star indices making up the quad.
- **Canonical roles —** which two stars are the backbone pair A (origin) and B (mapped to (1,1)), and the canonical order of the remaining extras.
- **Code vector —** the 4-number (or 6-number) local-frame coordinates of the extras — the invariant shape fingerprint used as the search key.
- **Parity flag —** whether this is the “normal” or mirror-reflected code variant.
- **Backbone-order flag —** whether A and B were exchanged.
- **Scale —** the squared A–B pixel separation, retained for bookkeeping against each index’s own expected size range.

Downstream, each code vector is queried directly against a reference index’s own catalog-derived codes (Part 4), and the star/role/parity/order metadata is exactly what lets a matched code be turned back into a concrete correspondence between specific field stars and specific catalog stars.

## Part 4 — The Reference Index and Its Search

### 4.1 Purpose: two different kinds of query

Testing every combination of four detected stars against every conceivable four-star combination drawn live from a catalog of well over a billion Gaia stars is computationally impossible. Instead, the catalog is pre-processed once, offline, into a searchable database: every plausible reference quad’s code (built the same way as Part 3, but from real catalog stars) is computed in advance and organized into a spatial search structure — a k-d tree — so that, at solve time, a single query returns only the handful of reference quads whose code lies near the query code, in time roughly logarithmic in catalog size rather than linear.

This reference database answers two genuinely different kinds of query during a single solve, against two different trees built from the same underlying star catalog:

1. **Code matching.** Given a 4-dimensional code vector computed from four image-detected stars (Part 3), search a tree of pre-computed reference-quad codes for reference quads whose code lies within a small tolerance of the query code. This is how a candidate correspondence between four image stars and four catalog stars is first proposed.
2. **Star retrieval.** Once a tentative correspondence has been used to fit a candidate WCS (Part 6), the solver needs every other catalog star that falls inside the field of view that WCS implies, to check whether the rest of the image agrees with the rest of the catalog (Part 5). This is a spatial radius query — every reference star within angular distance r of sky position p — against a tree of reference star positions, not quad codes.

Both queries are answered by the same underlying range-search algorithm (§4.5), but the two trees hold different data at different dimensionality: a 4-D tree of quad-shape codes for query type 1, and a 3-D tree of star positions on the unit sphere for query type 2.

### 4.2 What’s inside an index file

A single index file is the pre-built database for one small patch of sky, at one band of quad physical sizes. Conceptually it bundles a star catalog subset, a list of reference quads, the quad codes themselves, and two pre-built k-d trees.

#### A star catalog subset

Every reference star relevant to this patch, stored as a 3-D unit-sphere position vector:

<a id="eq-4.2-1"></a>

```math
\hat{s} = (\cos\delta\cos\alpha,\ \ \cos\delta\sin\alpha,\ \ \sin\delta) \tag{4.2-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\hat{s}$ | The star's unit position vector |
| $\alpha$ | Right ascension |
| $\delta$ | Declination |

(right ascension/declination converted to Cartesian direction cosines — this avoids the pole and wraparound singularities of angular coordinates, and turns angular-distance queries into ordinary Euclidean-distance queries). Each star also carries a small integer “sweep” number, a brightness-rank proxy assigned when the index was built — stars in each small sky cell were kept up to a density limit in roughly brightness order, and the sweep number records which pass admitted a given star. This lets verification (Part 5) reason preferentially about brighter stars without carrying an actual magnitude value through this query path.

- **A list of reference quads**, each recording the star IDs of its (typically four) constituent stars, pointing back into the star list above.
- **The quad codes themselves** — each reference quad’s pre-computed shape code (§3.3, computed identically to the image side), which is what the code-search tree is built over.
- **Two pre-built k-d trees** — one over star positions, one over quad codes — each stored with its own split values, a per-leaf record of which contiguous rows of data it owns, and the scale/offset values needed to reconstruct real coordinates from the compact fixed-point integers actually stored on disk.

Each index file also carries header metadata: which healpix tile of the sky it covers (or an “all-sky” flag for very coarse scales, where tiling is unnecessary), the tessellation’s resolution parameter, symmetry flags used to prune duplicate star orderings (Part 3.4), and — critically — the quad-size range this file covers: an upper and lower bound, in arcseconds, on the physical size (the backbone A–B distance) of every quad stored in it.

#### Healpix tiling and scale bands

The whole sky is partitioned into equal-area healpix tiles. For a given tile, there is not just one index file — there are several, one per scale band, each covering a distinct, non-overlapping range of quad physical sizes. This exists because a small field of view needs densely packed, small quads (and produces astronomically many of them per tile), while a huge field of view needs relatively few, very large quads and can even use a single all-sky file with no tiling at all. Because a real image’s angular scale is rarely known exactly in advance, the solver must be prepared to try more than one scale band — which is precisely why solving involves a search over multiple index files (Part 1, Loop A), not just one.

![Figure 4.1](algorithmFigures/figure-4.1.png)

**Figure 4.1.** *Every sky tile has several scale-band index files, each covering a non-overlapping range of quad physical sizes. The solver selects every band overlapping the image’s own plausible range (shaded) — often more than one, when the scale is only loosely known.*

### 4.3 Picking which index files to search

The image’s plate scale is known only within a range [$u_{\mathrm{lo}}$, $u_{\mathrm{hi}}$] (arcsec/pixel — from field-of-view hints if available, or a wide engine-wide default otherwise). Combined with configurable fractional bounds on how large a quad is allowed to be relative to the image’s own dimensions, this becomes a plausible quad-size range in arcseconds for the current image:

<a id="eq-4.3-1"></a>

```math
f_{\min} = q_{\min} \cdot \min(w, h) \cdot u_{\mathrm{lo}}, \qquad f_{\max} = q_{\max} \cdot \sqrt{w^2 + h^2} \cdot u_{\mathrm{hi}} \tag{4.3-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $f_{\min},\ f_{\max}$ | Plausible quad-size range for the image (arcsec) |
| $q_{\min}$ | Smallest allowed quad size, as a fraction of the image's smaller dimension (0.1 by default) |
| $q_{\max}$ | Largest allowed quad size, as a fraction of the image diagonal (1.0 by default) |
| $w,\ h$ | Image width and height (pixels) |
| $u_{\mathrm{lo}},\ u_{\mathrm{hi}}$ | The image's plate-scale bounds (arcsec/pixel) |

Every candidate index file’s own stored range [$\theta_{\mathrm{lo}}$, $\theta_{\mathrm{hi}}$] is tested for overlap against $[f_{\min}, f_{\max}]$ ([Equation (4.3-1)](#eq-4.3-1)); a file is selected only if its band overlaps the image’s plausible range, with a fallback to the nearest available band if nothing overlaps at all, so the search degrades gracefully rather than finding no candidates. This selection happens per index file, so a solve with real scale uncertainty routinely selects several scale bands — and, for wide sky coverage, several healpix tiles — simultaneously; these get grouped into memory-bounded batches and searched as the outer index-batch loop (Part 1, Loop A).

Once a batch is chosen, each index’s own scale band is converted back into an acceptable pixel-space quad-size range for filtering image-side candidate quads (this is exactly the gate of [Equation (3.5-1)](#eq-3.5-1), Part 3.5), including a fudge term for how far the code-matching tolerance (§4.6) lets a quad’s shape drift:

<a id="eq-4.3-2"></a>

```math
\mathrm{scaleFudge} = \theta_{\max} \cdot \frac{1}{\sqrt{2}} \cdot \frac{\tau_{\mathrm{code}}}{u_{\mathrm{hi}}} \tag{4.3-2}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\mathrm{scaleFudge}$ | Fudge term $f$ of [Equation (3.5-1)](#eq-3.5-1) (pixels) |
| $\theta_{\max}$ | The index's largest quad size (arcsec) |
| $\tau_{\mathrm{code}}$ | Code tolerance |
| $u_{\mathrm{hi}}$ | Upper plate-scale bound (arcsec/pixel) |

### 4.4 The k-d tree data structure

A k-d tree recursively partitions a set of points in D-dimensional space: at each interior node, the point set is split along one coordinate axis at a threshold value, sending points below it to a left child and points at or above it to a right child, recursing until a small enough group remains as a leaf. The tree used here is a complete, array-encoded binary tree — node n’s children live at array positions 2n+1 and 2n+2 — with no bounding boxes stored per node; a separate boundary array marks, for each leaf, the contiguous run of rows of the underlying data array it owns.

Two distinct trees, at two distinct dimensionalities, live in every index file:

- **The code tree** operates in 4 dimensions for the 4-star quads used throughout — the code vector ($x_{C}$, $y_{C}$, $x_{D}$, $y_{D}$) from Part 3.3 (6 dimensions for 5-star quads).
- **The star tree** operates in 3 dimensions — the plain unit-sphere Cartesian position vectors of §4.2.

Both trees store their coordinates on disk in quantized fixed-point form (16- or 32-bit integers, not doubles) to save space; each dimension has its own minimum value and a shared per-tree scale factor, and a stored integer is converted back to a real coordinate by

<a id="eq-4.4-1"></a>

```math
\mathrm{value} = \mathrm{raw}/\mathrm{scale} + \mathrm{minval}_j \tag{4.4-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\mathrm{value}$ | Real coordinate value |
| $\mathrm{raw}$ | Fixed-point integer stored on disk |
| $\mathrm{scale}$ | The tree's shared scale factor |
| $\mathrm{minval}_j$ | The tree's minimum value along dimension $j$ |

A split node’s stored integer packs together which dimension it splits on and the quantized split value along that dimension, using a small number of low bits (just enough to represent ⌈log₂D⌉) as the embedded dimension index and the remainder as the threshold.

### 4.5 Range search: how a query is answered

Both query types reduce to the same operation: given a query point and a squared radius r², return every stored point within Euclidean distance r. The traversal is an explicit, stack-based descent from the root:

- At a leaf, every point in its stored row range is checked directly: compute the squared distance to the query point, and keep it if that distance does not exceed r².
- At an interior node with split dimension j and threshold $s_{j}$, the query coordinate $q_{j}$ is compared against $s_{j}$. The child on the query’s own side is always descended; the other child is descended only if it could still hold a point within r:

<a id="eq-4.5-1"></a>

```math
q_j < s_j:\quad \text{descend right too iff } (s_j - q_j) \le r \tag{4.5-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $q_j$ | The query point's coordinate along dimension $j$ |
| $s_j$ | The node's split threshold along dimension $j$ |
| $j$ | The node's split dimension |
| $r$ | Search radius |

That is: the perpendicular distance from the query point to the splitting hyperplane is compared against the search radius. If the hyperplane is farther away than r, no point on its far side can possibly lie within r of the query, and that entire subtree is skipped without being visited at all — this pruning is what gives a k-d tree its speed advantage over scanning the whole catalog directly: for a tight tolerance, only a small number of nodes near the query point are ever touched.

![Figure 4.2](algorithmFigures/figure-4.2.png)

**Figure 4.2.** *Left: a range-query traversal visits only the nodes (green) that could contain a matching point; entire subtrees (red) are pruned without inspection. Right: the geometric test behind the pruning — a splitting hyperplane farther from the query point than the search radius r can be skipped entirely.*

Results are returned unsorted by distance — neither query type sorts along this path; sorting, where it matters, happens afterward for a different purpose (by brightness/sweep rank, during verification).

### 4.6 “Jitter” and matching tolerance: two different things

Two tolerances are in play here, and it matters that they are not the same quantity.

**Code-space matching tolerance** is a single fixed value — a configured code tolerance τ — squared once into r² = τ² and used unconditionally as the k-d tree search radius for every code query, regardless of which index is being searched. It represents how much shape-drift (from centroiding noise, distortion, catalog position error) is tolerated before two quads still count as “the same shape.”

**Jitter**, by contrast, is a per-index quantity read from that specific index file’s own header (falling back to a documented default, 1.0 arcsec, only if the header value is absent or exactly zero) — a positional-uncertainty estimate baked in when that index was built from the source catalog; different index files carry visibly different jitter values. Jitter is not used during the code search itself — it is used during verification (Part 5), once a WCS has been fit from a candidate quad, to set the expected positional scatter (in pixels) of a correctly matched star pair:

<a id="eq-4.6-1"></a>

```math
\sigma_{\mathrm{base}}^2 = \mathrm{verifyPix}^2 + \left(\frac{\mathrm{jitter}}{\mathrm{scale}}\right)^2 \tag{4.6-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\sigma_{\mathrm{base}}^2$ | Baseline positional variance of a correctly matched star (pixels²) |
| $\mathrm{verifyPix}$ | Fixed centroiding-noise term (pixels) |
| $\mathrm{jitter}$ | The index's positional uncertainty (arcsec), read from its header |
| $\mathrm{scale}$ | Fitted plate scale (arcsec/pixel) |

where “scale” is the fitted plate scale (arcsec/pixel) and verifyPix is a separate, fixed centroiding-noise term — this same quantity reappears, with its full role, as $\sigma_{\mathrm{base}}^2$ in [Equation (5.2-1)](#eq-5.2-1), Part 5.2. So: code tolerance controls the k-d tree code-search radius (this section); jitter controls the star-position acceptance radius used afterward in scoring (Part 5) — two different tolerances, applied at two different stages, over the two different trees described in §4.4.

### 4.7 What a code-match query returns

A single code query returns a (possibly empty) list of hits, each one conceptually a candidate correspondence: which reference quad matched, how far its code was from the query code (useful downstream for diagnostics), and — resolved immediately — which specific reference-catalog star IDs and sky positions make up that quad. Since the query code was itself built from four particular image-detected stars in a known role order (backbone A, B and extras C, D …), a hit directly implies a tentative one-to-one correspondence between those four image stars and four specific catalog stars — exactly the input the next stage needs to attempt a WCS fit (Part 6), after which the star-retrieval query (§4.1, type 2) pulls the surrounding reference stars needed to verify or reject that fit (Part 5).

### 4.8 Data produced / consumed

The index provides, as a queryable resource, per sky patch and scale band: a 3-D k-d tree over reference star positions (each tagged with a brightness-rank sweep value); a 4-D k-d tree over pre-computed reference-quad shape codes; a quad-to-star-ID lookup table; and header metadata (sky tile, quad-size band, per-index jitter, symmetry flags).

- **A code-match query returns:** the set of reference quads within code-tolerance of a query code, each with its code-space error and resolved star IDs and sky positions — candidate 4-star correspondences to feed a WCS fit.
- **A star-retrieval query returns:** every reference star within a given angular radius of a given sky position, with position, catalog ID, and brightness rank — the comparison set used to verify or refute a candidate WCS.

## Part 5 — Verification: the Bayesian Log-Odds Test

This is the most mathematically important stage in the whole pipeline, and the one the original astrometry.net paper says the least about. Once the geometric-hash search (Parts 3–4) finds a 4-star quad in the image whose shape matches a quad in the reference index closely enough to be a candidate, that candidate is only a proposal — it yields a trial WCS (Part 6) and a rough field center and radius on the sky. Verification exists to answer, by statistics alone and without a human ever looking at the result: is this trial WCS the *true* mapping between image pixels and sky, or is it geometric noise — a coincidental 4-star shape match with no real correspondence at all?

### 5.1 The two competing hypotheses

The test does not re-examine the 4 quad stars — they are excluded from scoring and reinserted afterward as certainties. It recruits every *other* star visible in the field and asks the same question of each one:

- **H₀ (true match):** the candidate WCS is correct. The image genuinely depicts this patch of sky, so every real detected star near a catalog star’s predicted pixel location is that catalog star, offset only by ordinary centroiding and astrometric noise.
- **H₁ (false match):** the candidate WCS is wrong — an accident of the quad-hash search finding a coincidentally similar 4-star shape. There is no real physical correspondence between the detected stars and the projected catalog stars; any apparent alignment is chance.

### 5.2 Per-star probability models

For a detected (“test”) star i, let $r_{i}$ be the pixel-space residual between its detected position and its nearest projected catalog (“reference”) star, under the candidate WCS. Two competing densities are computed for that residual.

#### Under H₀ — the positional-error model

A genuinely matched star’s detected position is drawn from an isotropic 2-D Gaussian around its true catalog-predicted pixel location, with variance $\sigma_{i}^{2}$. This variance is not a single global constant. It is the sum of the assumed centroiding error and the index’s own intrinsic positional jitter (§4.6), translated into pixels via the fitted plate scale — the same quantity as [Equation (4.6-1)](#eq-4.6-1):

<a id="eq-5.2-1"></a>

```math
\sigma_{\mathrm{base}}^2 = \mathrm{verifyPix}^2 + \left(\frac{\mathrm{jitter}}{\mathrm{scale}}\right)^2 \tag{5.2-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\sigma_{\mathrm{base}}^2$ | Baseline positional variance of a correctly matched star (pixels²) |
| $\mathrm{verifyPix}$ | Fixed centroiding-noise term (pixels) |
| $\mathrm{jitter}$ | The index's positional uncertainty (arcsec), read from its header |
| $\mathrm{scale}$ | Fitted plate scale (arcsec/pixel) |

and, when the distance-from-quad variance bonus is enabled (it is, by default), it additionally grows with a star’s distance $R_{i}$ from the matched quad’s own center, relative to the quad’s own squared radius Q²:

<a id="eq-5.2-2"></a>

```math
\sigma_i^2 = \sigma_{\mathrm{base}}^2 \left(1 + \frac{R_i^2}{Q^2}\right) \tag{5.2-2}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\sigma_i^2$ | Positional variance for test star $i$ (pixels²) |
| $\sigma_{\mathrm{base}}^2$ | Baseline positional variance ([Equation (5.2-1)](#eq-5.2-1)) |
| $R_i$ | Distance of star $i$ from the matched quad's center (pixels) |
| $Q^2$ | The matched quad's squared radius (pixels²) |

This is a deliberate, real feature, not an approximation error: a WCS fit from a small 4-star baseline is more trustworthy close to that baseline than far from it, because unmodeled optical distortion and small residual scale or rotation error both tend to grow with extrapolation distance — so the positional tolerance is widened the farther a star sits from the quad.

Because it is not known in advance which of the $N_{R}$ nearby reference stars a given detection should correspond to, and because not every detected star is expected to have a real counterpart at all (some fraction are noise, defects, or genuinely uncatalogued objects — the “distractor” population, at an assumed rate δ, 0.25 by default), the true H₀ density is a mixture: with probability 1 − δ the star is real and its identity is a priori uniform over the $N_{R}$ candidates; with probability δ it is a distractor and contributes nothing informative. Evaluating only the nearest reference star — the dominant term of that mixture — gives:

<a id="eq-5.2-3"></a>

```math
p_{\mathrm{fg}}(\vec{r}_i) = \frac{1 - \delta}{2\pi\sigma_i^2 N_R} \exp\!\left(-\frac{|\vec{r}_i|^2}{2\sigma_i^2}\right) \tag{5.2-3}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $p_{\mathrm{fg}}(\vec{r}_i)$ | Foreground (true-match) density for star $i$ under $H_0$ |
| $\vec{r}_i$ | Pixel residual between test star $i$ and its nearest projected reference star |
| $\delta$ | Distractor rate (0.25 by default) |
| $\sigma_i^2$ | Positional variance for star $i$ ([Equation (5.2-2)](#eq-5.2-2)) |
| $N_R$ | Number of nearby reference stars |

#### Under H₁ — pure chance

If the WCS is wrong, a detected star’s position carries no relationship to any catalog star; it is modeled as uniformly distributed over the effective search area $A_{\mathrm{eff}}$ (pixels²):

<a id="eq-5.2-4"></a>

```math
p_1(\vec{r}\,) = \frac{1}{A_{\mathrm{eff}}} \tag{5.2-4}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $p_1(\vec{r}\,)$ | Density of a detected star's position under $H_1$ (false match) |
| $\vec{r}$ | Residual between a detected star and its nearest projected reference star |
| $A_{\mathrm{eff}}$ | Effective search area (pixels²; [Equation (5.3-1)](#eq-5.3-1)) |

### 5.3 The role of “uniformize”: calibrating the background rate

$A_{\mathrm{eff}}$ is not simply the full image area. The field is divided into a grid whose cell size is tied to the index’s own build resolution (its healpix cut scale, converted to pixels via the fitted plate scale) — each cell is roughly one catalog-resolution element wide. Two distinct things happen with this grid, and it matters to keep them separate:

1. **Processing order.** Field stars are re-interleaved round-robin across bins (one star per bin per pass, each bin’s own brightness order preserved) instead of being scored in raw brightness order. Without this, a dense bright cluster in one corner of the field could dominate the early rounds of the sequential test below, letting it accept or bail based on one crowded patch before ever sampling the rest of the frame.
2. **Area calibration.** Combined with the radius-of-relevance filter (§5.6, [Equation (5.6-2)](#eq-5.6-2)), bins outside the relevant radius are dropped from consideration for both test and reference stars, and $A_{\mathrm{eff}}$ is shrunk proportionally:

<a id="eq-5.3-1"></a>

```math
A_{\mathrm{eff}} = WH \cdot \frac{n_{\mathrm{good\ bins}}}{n_w\, n_h} \tag{5.3-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $A_{\mathrm{eff}}$ | Effective search area (pixels²) |
| $W,\ H$ | Image width and height (pixels) |
| $n_{\mathrm{good\ bins}}$ | Number of grid cells inside the radius of relevance |
| $n_w,\ n_h$ | Number of grid cells across and down the image |

This keeps the “chance” density $p_1 = 1/A_{\mathrm{eff}}$ ([Equation (5.2-4)](#eq-5.2-4)) calibrated to the actual sub-region of the field being searched rather than the whole frame — important because a false-positive-rate estimate normalized to the whole image would be systematically too optimistic once most of the image has already been excluded as irrelevant. Note precisely what this is *not*: the background density is uniform *within* the relevant region — it does not vary cell-by-cell with local star crowding beyond that binary in/out-of-radius decision.

![Figure 5.1](algorithmFigures/figure-5.1.png)

**Figure 5.1.** *The two competing models for a single star’s position. Left, H₀: a real match falls in a Gaussian around its predicted position. Right, H₁: a false match is uniformly distributed over the effective search area.*

### 5.4 The per-star log-odds contribution

Both densities combine into one log-likelihood-ratio term per star, with a subtlety: the “distractor” explanation is itself part of the H₀ world (even a correct WCS still expects a δ fraction of uncatalogued or noise detections), so the H₀ density actually used is a floored version:

<a id="eq-5.4-1"></a>

```math
p_0(\vec{r}_i) = \max\left[\, p_{\mathrm{fg}}(\vec{r}_i),\ \ \left(\delta + (1 - \delta)\frac{\mu}{N_R}\right)\frac{1}{A_{\mathrm{eff}}} \,\right] \tag{5.4-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $p_0(\vec{r}_i)$ | Density used for star $i$ under $H_0$: the foreground density, floored by the distractor term |
| $p_{\mathrm{fg}}(\vec{r}_i)$ | Foreground (true-match) density ([Equation (5.2-3)](#eq-5.2-3)) |
| $\delta$ | Distractor rate (0.25 by default) |
| $\mu$ | Number of stars already confirmed as matches earlier in this pass |
| $N_R$ | Number of nearby reference stars |
| $A_{\mathrm{eff}}$ | Effective search area (pixels²; [Equation (5.3-1)](#eq-5.3-1)) |

Here μ is the running count of stars already confirmed as genuine new matches earlier in this same pass — a dynamic correction: once μ reference stars have already been claimed by earlier (typically brighter) detections, a later detection landing near an already-claimed star is modeled as at least as likely to be a coincidental duplicate as a fresh distractor, which raises the floor as verification proceeds. The per-star log-likelihood-ratio is then, exactly:

<a id="eq-5.4-2"></a>

```math
\ell_i = \log p_0(\vec{r}_i) - \log p_1(\vec{r}_i) \tag{5.4-2}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\ell_i$ | Log-odds (log-likelihood-ratio) contribution of test star $i$ |
| $p_0(\vec{r}_i)$ | Density under $H_0$ ([Equation (5.4-1)](#eq-5.4-1)) |
| $p_1(\vec{r}_i)$ | Density under $H_1$ ([Equation (5.2-4)](#eq-5.2-4)) |

with two concrete cases. For a real match — the Gaussian term wins, and only if the nearest reference star lies within a hard gate (§5.6, [Equation (5.6-1)](#eq-5.6-1)) — this reduces to:

<a id="eq-5.4-3"></a>

```math
\ell_i = \log\frac{1 - \delta}{N_R} - \frac{d_i^2}{2\sigma_i^2} \qquad \text{(real match, within the } 5\sigma \text{ gate)} \tag{5.4-3}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\ell_i$ | Log-odds contribution of test star $i$ |
| $\delta$ | Distractor rate (0.25 by default) |
| $N_R$ | Number of nearby reference stars |
| $d_i$ | Distance between star $i$ and its nearest projected reference star (pixels): $d_i = |\vec{r}_i|$ |
| $\sigma_i^2$ | Positional variance for star $i$ ([Equation (5.2-2)](#eq-5.2-2)) |

strong positive evidence for H₀, decaying with normalized squared distance. For a distractor, duplicate, or out-of-range detection — the floor wins, or nothing lies within the gate at all — it reduces to a small, fixed, non-positive amount of evidence:

<a id="eq-5.4-4"></a>

```math
\ell_i = \log\left(\delta + (1 - \delta)\frac{\mu}{N_R}\right) \qquad \text{(distractor / duplicate / out-of-range)} \tag{5.4-4}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\ell_i$ | Log-odds contribution of test star $i$ |
| $\delta$ | Distractor rate (0.25 by default) |
| $\mu$ | Number of stars already confirmed as matches earlier in this pass |
| $N_R$ | Number of nearby reference stars |

### 5.5 A real, documented asymmetry: missing counterparts

A detected field star with no plausible catalog star nearby is explicitly scored, every time, as a distractor via the floor term of [Equation (5.4-1)](#eq-5.4-1) — mild negative evidence. A catalog star with no detected counterpart, however, is ***never*** individually penalized anywhere in this test: the scoring loop only ever iterates over detected (test) stars, never over unmatched reference stars. An unmatched reference star’s only influence is indirect — it is one more member of $N_{R}$, which dilutes the Gaussian peak amplitude for every other star’s match test, and it participates in the area/uniformize bookkeeping above. There is no term of the form “this bright catalog star should have been detected but wasn’t, therefore evidence against H₀.”

Duplicate-match conflicts are resolved explicitly rather than by a fixed rule: if a second test star’s nearest reference star is already claimed by an earlier one, both alternatives — keep the old claim (demote the new star to distractor) versus switch (demote the old star, retroactively re-summing every intervening distractor star’s own μ-dependent floor term) — are computed explicitly, and whichever gives the larger total log-odds is kept. This state-dependent, retroactive adjustment is exactly why this scoring loop must run strictly sequentially, star by star, rather than all at once.

### 5.6 Matching radius: three distinct scopes

Three different radii operate at different scopes here, and should not be conflated.

1. **The per-star positional tolerance** $\sigma_{i}^{2}$ — the Gaussian width itself (§5.2, [Equation (5.2-2)](#eq-5.2-2)), growing with distance from the quad center.
2. **The hard nearest-neighbor gate.** A detected star can only be considered a candidate match for its nearest reference star at all if it lies within 5σ of the predicted position:

<a id="eq-5.6-1"></a>

```math
d_i^2 \le 25\,\sigma_i^2 \tag{5.6-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $d_i$ | Distance between test star $i$ and its nearest projected reference star (pixels) |
| $\sigma_i^2$ | Positional variance for star $i$ ([Equation (5.2-2)](#eq-5.2-2)); the gate is $d_i \le 5\sigma_i$ |

beyond which the foreground density is treated as exactly zero, and the star falls automatically to the distractor floor — the concrete answer to “how close is close enough to be the same star.”

**The radius of relevance (RoR):** a broader, per-candidate spatial cutoff — not a point-matching tolerance, but a decision about which stars are even eligible to enter the scoring pool at all, centered on the quad center.

<a id="eq-5.6-2"></a>

```math
\mathrm{ror}^2 = Q^2 \cdot \max\left(1,\ \ \frac{A\,(1 - \delta)}{4\pi N_R\, \sigma_{\mathrm{base}}^2} - 1\right) \tag{5.6-2}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\mathrm{ror}$ | Radius of relevance, around the matched quad's center (pixels) |
| $Q^2$ | The matched quad's squared radius (pixels²) |
| $A$ | Full field area, $W \times H$ (pixels²) |
| $\delta$ | Distractor rate (0.25 by default) |
| $N_R$ | Number of nearby reference stars |
| $\sigma_{\mathrm{base}}^2$ | Baseline positional variance ([Equation (5.2-1)](#eq-5.2-1)) |

where A = W×H is the full field area. Both test and reference stars outside this radius of the quad center are dropped before scoring, and $A_{\mathrm{eff}}$ is correspondingly shrunk (§5.3, [Equation (5.3-1)](#eq-5.3-1)). The floor of Q² guarantees the relevant region is never smaller than the matched quad’s own footprint.

![Figure 5.2](algorithmFigures/figure-5.2.png)

**Figure 5.2.** *Three nested radii, all centered on the matched quad, operating at different scopes: the per-star Gaussian tolerance σᵢ, the hard 5σ acceptance gate, and the much broader radius of relevance that decides which stars enter scoring at all.*

### 5.7 The sequential test: accumulation, order, and stopping

Field stars enter the loop in the uniformized order from §5.3 — brightness-descending, then round-robin interleaved across spatial bins. Reference stars are pre-sorted by their index-build sweep number. The running log-odds is a simple cumulative sum — a Sequential Probability Ratio Test statistic — updated one star at a time:

<a id="eq-5.7-1"></a>

```math
\Lambda_n = \sum_{i=1}^{n} \ell_i \tag{5.7-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\Lambda_n$ | Running (cumulative) log-odds after $n$ test stars |
| $n$ | Number of test stars scored so far |
| $\ell_i$ | Log-odds contribution of test star $i$ ([Equation (5.4-2)](#eq-5.4-2)) |

checked against two thresholds after every single star: a *bail-out* threshold, below which the loop abandons this candidate immediately (an extremely permissive default, log(10⁻¹⁰⁰) ≈ −230.3, so this fires only for genuinely catastrophic mismatches and mainly exists as a performance safety valve), and a *stop-looking* threshold, above which the loop can accept early on overwhelming confidence — disabled by default (set to +∞), so on the default configuration the loop simply runs to completion (all test stars, or bail-out) rather than stopping early on confidence alone.

Critically, the number ultimately reported as this candidate’s evidence, K, is *not* the running total at the point the loop stops — it is the maximum cumulative log-odds reached at any point during the whole pass:

<a id="eq-5.7-2"></a>

```math
K = \max_n \Lambda_n \tag{5.7-2}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $K$ | Peak log-odds of the verification pass: the candidate's reported evidence |
| $\Lambda_n$ | Running log-odds after $n$ test stars ([Equation (5.7-1)](#eq-5.7-1)) |

recorded together with the star index at which that peak occurred. A companion “worst log-odds” value is also tracked — the lowest running total seen up to and including that peak — a robustness margin: how close the eventual best evidence state came to cratering on its way up.

![Figure 5.3](algorithmFigures/figure-5.3.png)

**Figure 5.3.** *A representative accepted candidate. The running log-odds Λₙ climbs as real matches accumulate positive evidence, dips slightly on distractors, and crosses the accept threshold well before the field star list is exhausted.*

### 5.8 The tune-up zone: a genuine three-way decision

There is no fixed star-count cap distinct from the natural “every test star in this candidate’s relevant region” list — the loop simply runs until it bails, stops-looking, or exhausts that list. What is a real three-way decision is comparing the peak evidence K against two independently configurable thresholds — a lower “to-tune” threshold (log(10⁶) ≈ 13.8 by default) and a higher “to-keep” threshold (log(10⁹) ≈ 20.7 by default):

- **K below both:** reject outright. Nothing further happens for this candidate — no correspondence table, no refit, and control returns to the quad-search loop (§5.9).
- **to-tune ≤ K < to-keep:** the tune-up zone. A cheap, low (first-)order SIP distortion correction (Part 6.6) is fit from the correspondences found so far, and the entire verification pass above is re-run from scratch against the newly tuned WCS — unconditionally, whether or not the tune-up numerically succeeded — this time tested against the full to-keep threshold alone. A modest distortion correction can lift a borderline candidate’s evidence over the acceptance bar because it tightens the effective positional residuals for many stars at once.
- **K ≥ to-keep:** accepted (either on the first pass, or after the tune-up re-verification). A final, full-order SIP refinement is then fit for the final solution (Part 6.6) — this last step does not re-verify, it only refines the already-accepted WCS using the full trusted correspondence list.

The to-keep threshold is capped: it is the smaller of log(10⁹) and the log of the odds to solve (`OddsToSolve`, 10⁹ by default). At the default the two are equal, so a kept candidate is a solution. If the odds to solve are set higher than 10⁹, a candidate between the two is still kept and given the final refinement, but it solves the field only if the refinement’s own final score reaches the odds to solve; otherwise it is rejected and the search goes on (§5.9).

### 5.9 Loop-back: what happens on rejection

If a candidate is rejected — K never reaches the to-tune/to-keep thresholds after the (possibly tune-up-extended) verification pass — control returns unconditionally to the outer quad-search loop that produced this candidate’s 4-star quad and its provisional WCS fit (Part 1, Loop E). That loop simply proceeds to its next candidate: the next k-d tree code-match hit, from which a fresh quad, fresh provisional WCS, and fresh call into this same verification stage are produced. This is the critical loop-back edge for the whole pipeline: *verification reject resumes the candidate-quad enumeration loop, not star extraction or index loading* — those upstream stages are never revisited per rejected candidate. Only an accepted candidate breaks out of that outer loop and ends the search for this field.

### 5.10 Data produced / consumed

#### In

- A candidate WCS — the provisional TAN fit from the 4-star quad (Part 6.2), or on the tune-up/final passes, a low-order SIP-distorted variant of it.
- The full detected field-star list in pixel space, already deduplicated of near-overlapping detections (Part 3.7), in brightness order.
- Reference catalog stars retrieved from the index within a bounding circle of the tentative field center and radius (Part 4.1, query type 2), to be projected through the candidate WCS.
- Tuning parameters: the positional-error budget, index jitter, distractor ratio δ, the log-odds thresholds, and the distance-from-quad variance-growth flag.
- The identity of the originating quad’s own 4 star/catalog pairs, excluded from general scoring and reinserted afterward as certain, infinite-odds matches.

#### Out

- A scalar peak log-odds K and its accompanying worst-case margin.
- An accept/reject verdict against the tune/keep thresholds.
- If accepted: a full field-star-to-catalog-star correspondence table (a match index, or one of several explicit non-match codes — distractor, conflict, filtered, bailed-out, stopped-looking — for every field star), plus a parallel per-star log-odds array. This full list, not just the original 4 quad pairs, is what the final WCS distortion fit (Part 6) consumes.

## Part 6 — WCS Fitting: TAN Projection and SIP Distortion

This part covers turning a set of pixel↔sky correspondences into a mathematical astrometric solution: first a simple TAN (gnomonic tangent-plane) fit from just the four points of a matched quad (§6.2), then, once a match is verified with many more correspondences, a refit using all of them (§6.3), and finally an optional polynomial distortion correction — SIP — layered on top to absorb any residual optical distortion (§6.4–§6.7).

### 6.1 The TAN (gnomonic) projection model

A solved field carries a reference pixel (“CRPIX”), a reference sky position (“CRVAL,” converted to a unit vector r̂₀), and a 2×2 “CD matrix” that jointly encodes plate scale, rotation, and any skew — this is the standard FITS World Coordinate System convention. Given a pixel (x, y), define its offset from the reference pixel:

<a id="eq-6.1-1"></a>

```math
U = x - \mathrm{crpix}_1, \qquad V = y - \mathrm{crpix}_2 \tag{6.1-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $U,\ V$ | Pixel offsets from the reference pixel |
| $x,\ y$ | Pixel position |
| $\mathrm{crpix}_1,\ \mathrm{crpix}_2$ | Reference pixel (CRPIX) |

The intermediate world coordinates (degrees) are the linear CD-matrix map, written out component by component:

<a id="eq-6.1-2"></a>

```math
\xi = CD_{11}\,U + CD_{12}\,V, \qquad \eta = CD_{21}\,U + CD_{22}\,V \tag{6.1-2}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\xi,\ \eta$ | Intermediate world coordinates (degrees) |
| $CD_{11},\ \ldots,\ CD_{22}$ | Elements of the CD matrix |
| $U,\ V$ | Pixel offsets from the reference pixel ([Equation (6.1-1)](#eq-6.1-1)) |

This is turned into a unit vector on the celestial sphere via an explicit local tangent-plane basis built at r̂₀. First, convert to radians (with a sign flip on the first coordinate — a long-standing, explicitly documented convention in the original source, carried through exactly rather than re-derived):

<a id="eq-6.1-3"></a>

```math
x_{\mathrm{rad}} = -\operatorname{deg2rad}(\xi), \qquad y_{\mathrm{rad}} = \operatorname{deg2rad}(\eta) \tag{6.1-3}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $x_{\mathrm{rad}},\ y_{\mathrm{rad}}$ | Intermediate world coordinates in radians, with the sign of the first one flipped |
| $\xi,\ \eta$ | Intermediate world coordinates in degrees ([Equation (6.1-2)](#eq-6.1-2)) |
| $\operatorname{deg2rad}$ | Conversion from degrees to radians |

An orthonormal basis tangent to the sphere at r̂₀ is built (special-cased at the celestial poles), and the unit vector toward the pixel’s sky position is

<a id="eq-6.1-4"></a>

```math
\vec{n} = x_{\mathrm{rad}}\,\hat{\imath} + y_{\mathrm{rad}}\,\hat{\jmath} + \hat{r}_0, \qquad \hat{n} = \vec{n}/|\vec{n}| \tag{6.1-4}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\vec{n}$ | Unnormalized direction toward the pixel's sky position |
| $\hat{n}$ | Unit vector toward the pixel's sky position |
| $x_{\mathrm{rad}},\ y_{\mathrm{rad}}$ | Intermediate world coordinates in radians ([Equation (6.1-3)](#eq-6.1-3)) |
| $\hat{\imath},\ \hat{\jmath}$ | Orthonormal basis vectors tangent to the sphere at $\hat{r}_0$ |
| $\hat{r}_0$ | Unit vector toward the tangent point (CRVAL) |

![Figure 6.1](algorithmFigures/figure-6.1.png)

**Figure 6.1.** *Gnomonic (TAN) projection: straight rays from the sphere’s center, through each star, onto a flat plane tangent to the sphere at the field center. This is the projection every pixel↔sky conversion in this document ultimately relies on.*

[Equation (6.1-1)](#eq-6.1-1) to [Equation (6.1-4)](#eq-6.1-4) are the exact inverse gnomonic reprojection, valid over an entire hemisphere — not merely a small-angle approximation — breaking down only at 90° from the tangent point.

The forward direction (sky → pixel) inverts the same construction: project the star’s unit vector onto the tangent basis (the identical gnomonic projection used again in §6.2, [Equation (6.2-2)](#eq-6.2-2)), convert to intermediate world coordinates in degrees, then invert the 2×2 CD matrix in closed form:

<a id="eq-6.1-5"></a>

```math
\mathrm{det} = CD_{11}\,CD_{22} - CD_{12}\,CD_{21} \tag{6.1-5}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\mathrm{det}$ | Determinant of the CD matrix |
| $CD_{11},\ \ldots,\ CD_{22}$ | Elements of the CD matrix |

<a id="eq-6.1-6"></a>

```math
U = \frac{CD_{22}\,\xi - CD_{12}\,\eta}{\mathrm{det}}, \qquad V = \frac{-CD_{21}\,\xi + CD_{11}\,\eta}{\mathrm{det}} \tag{6.1-6}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $U,\ V$ | Pixel offsets from the reference pixel |
| $\xi,\ \eta$ | Intermediate world coordinates (degrees) |
| $CD_{11},\ \ldots,\ CD_{22}$ | Elements of the CD matrix |
| $\mathrm{det}$ | Determinant of the CD matrix ([Equation (6.1-5)](#eq-6.1-5)) |

Points on the far side of the sky (behind the tangent plane) are flagged invalid rather than projected. Plain RA/Dec ↔ unit-vector conversions, used throughout this Part, are the standard spherical ones:

<a id="eq-6.1-7"></a>

```math
\vec{n} = (\cos\delta\cos\alpha,\ \ \cos\delta\sin\alpha,\ \ \sin\delta), \qquad \alpha = \operatorname{atan2}(n_y, n_x), \qquad \delta = \arcsin(n_z) \tag{6.1-7}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\vec{n}$ | Unit vector toward a sky position |
| $n_x,\ n_y,\ n_z$ | Components of $\vec{n}$ |
| $\alpha$ | Right ascension |
| $\delta$ | Declination |

### 6.2 Initial fit from four points: closed-form orthogonal Procrustes

Fitting a WCS from exactly the four correspondences supplied by a matched quad is not a general affine least-squares problem — it is a weighted orthogonal Procrustes problem (a rotation, possibly a reflection, plus one uniform scale, no shear), solved in closed form via a 2×2 singular value decomposition. The same routine, described here for N = 4, is reused unchanged for the larger-N refit in §6.3.

With weights $w_{i}$ (uniform, all 1, for the plain quad fit), first compute the field centroid and center the pixel points around it:

<a id="eq-6.2-1"></a>

```math
\vec{f}_{\mathrm{cm}} = \frac{\sum_i w_i\, \vec{f}_i^{\,\mathrm{raw}}}{\sum_i w_i}, \qquad \vec{f}_i = \vec{f}_i^{\,\mathrm{raw}} - \vec{f}_{\mathrm{cm}} \tag{6.2-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\vec{f}_i^{\,\mathrm{raw}}$ | Pixel position of field star $i$ |
| $w_i$ | Weight of correspondence $i$ |
| $\vec{f}_{\mathrm{cm}}$ | Weighted centroid of the field-star positions |
| $\vec{f}_i$ | Centered pixel position of field star $i$ |

Each catalog star is projected onto the tangent plane around a reference direction r̂ (for the plain fit, the weighted centroid of the catalog stars’ own unit vectors, normalized) using the same gnomonic construction as §6.1:

<a id="eq-6.2-2"></a>

```math
p_{i,x} = \frac{\hat{s}_i \cdot \hat{\eta}}{\hat{s}_i \cdot \hat{r}}, \qquad p_{i,y} = \frac{\hat{s}_i \cdot \hat{\xi}}{\hat{s}_i \cdot \hat{r}} \tag{6.2-2}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $p_{i,x},\ p_{i,y}$ | Tangent-plane coordinates of catalog star $i$ |
| $\hat{s}_i$ | Unit position vector of catalog star $i$ |
| $\hat{r}$ | Reference direction: the tangent point |
| $\hat{\xi},\ \hat{\eta}$ | Unit vectors spanning the plane tangent to the sphere at $\hat{r}$ |

(undefined, and rejected, wherever a star sits behind the tangent plane). These projected points are centered the same way as the field points ([Equation (6.2-1)](#eq-6.2-1)). The cross-covariance matrix of the two centered point sets is formed, and its 2×2 singular value decomposition gives the rotation directly:

<a id="eq-6.2-3"></a>

```math
\mathrm{cov} = U \Sigma V^{\mathsf{T}}, \qquad R = V U^{\mathsf{T}} \tag{6.2-3}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\mathrm{cov}$ | 2×2 weighted cross-covariance matrix of the centered field points $\vec{f}_i$ ([Equation (6.2-1)](#eq-6.2-1)) and the centered projected catalog points $\vec{p}_i$ ([Equation (6.2-2)](#eq-6.2-2)) |
| $U,\ V$ | Orthogonal matrices of left and right singular vectors (not the pixel offsets of [Equation (6.1-1)](#eq-6.1-1)) |
| $\Sigma$ | Diagonal matrix of singular values |
| $R$ | Fitted rotation matrix |

The rotation $R = VU^{\mathsf{T}}$ of [Equation (6.2-3)](#eq-6.2-3) is the textbook orthogonal Procrustes solution. Unlike a common variant that flips the sign of the smallest singular vector to force det(R) = +1, no such correction is applied here, so R can in principle include a reflection — in practice this never happens on real astrometric data, because a camera’s CD-matrix parity is fixed physically by its optics, not discovered by the fit.

Scale is not taken from the singular values of the covariance (a more common Procrustes convention); instead it is the ratio of the two point sets’ total weighted variances:

<a id="eq-6.2-4"></a>

```math
\mathrm{scale} = \sqrt{\frac{\sum_i w_i\, |\vec{p}_i|^2}{\sum_i w_i\, |\vec{f}_i|^2}} \tag{6.2-4}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\mathrm{scale}$ | Fitted plate scale (radians per pixel) |
| $w_i$ | Weight of correspondence $i$ |
| $\vec{p}_i$ | Centered projected position of catalog star $i$ ([Equation (6.2-2)](#eq-6.2-2)) |
| $\vec{f}_i$ | Centered pixel position of field star $i$ ([Equation (6.2-1)](#eq-6.2-1)) |

(radians per pixel, then converted to degrees per pixel). The CD matrix is assembled directly as rotation times scale, with no transpose:

<a id="eq-6.2-5"></a>

```math
CD = R \cdot \mathrm{scale} \tag{6.2-5}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $CD$ | The fitted CD matrix |
| $R$ | Fitted rotation matrix ([Equation (6.2-3)](#eq-6.2-3)) |
| $\mathrm{scale}$ | Fitted plate scale ([Equation (6.2-4)](#eq-6.2-4)), converted to degrees per pixel |

CRPIX is set to the field centroid $\vec{f}_{\mathrm{cm}}$ ([Equation (6.2-1)](#eq-6.2-1)), and CRVAL is r̂ converted back to RA/Dec — the star centroid becomes the reference sky position. Because this is a single, closed-form 2×2 SVD, not an iterative solver, the quad fit is one deterministic algebraic computation with no convergence loop of its own.

![Figure 6.2](algorithmFigures/figure-6.2.png)

**Figure 6.2.** *The closed-form fit, illustrated for four points. Left: the field (pixel) points and their catalog (projected sky) counterparts, centered on their own centroids. Right: after applying the fitted rotation and scale, the two point sets align — residual gaps are ordinary centroiding and catalog noise.*

### 6.3 Refit from many points, after verification

Once a candidate is verified with a much larger set of accepted correspondences (Part 5), the identical routine from §6.2 is reused, now with N far larger than 4 and with non-uniform weights: each matched star’s weight is derived from its own log-odds contribution (Part 5.4) via a logistic map, so that stronger individual matches pull the fit harder than marginal ones:

<a id="eq-6.3-1"></a>

```math
w(\mathrm{logodds}) = \frac{e^{\mathrm{logodds}}}{1 + e^{\mathrm{logodds}}} \tag{6.3-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $w$ | Fit weight of a matched star |
| $\mathrm{logodds}$ | That star's log-odds contribution $\ell_i$ ([Equation (5.4-2)](#eq-5.4-2)) |

(clamped to exactly 1 for very large log-odds, to avoid needless numerical overflow). There is no separate “general least-squares” formulation for N > 4 — the same centroid/covariance/SVD machinery ([Equation (6.2-1)](#eq-6.2-1) to [Equation (6.2-5)](#eq-6.2-5)) generalizes directly to any point count ≥ 2; the closed-form solution is exact regardless of N, simply averaged over more points, which tightens the fit statistically without changing its mathematical form.

### 6.4 The SIP polynomial distortion model

SIP (Simple Imaging Polynomial) adds a two-dimensional power-series correction in pixel space, applied before the CD-matrix/TAN step, to absorb whatever residual distortion the linear WCS above cannot represent (field curvature, lens distortion, and similar optical effects). Given pixel offsets u = x − CRPIX₁ and v = y − CRPIX₂, the forward distortion — taken to run from an “ideal,” undistorted linear-TAN pixel position to the real, optically distorted one — is

<a id="eq-6.4-1"></a>

```math
X = u + \sum_{p+q \le n} A_{pq}\, u^p v^q + \mathrm{crpix}_1 \tag{6.4-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $X$ | Distorted (real) pixel $x$ coordinate |
| $u,\ v$ | Pixel offsets from the reference pixel: $u = x - \mathrm{crpix}_1$, $v = y - \mathrm{crpix}_2$ |
| $A_{pq}$ | Forward SIP coefficient of the $u^p v^q$ term |
| $p,\ q$ | Exponents of $u$ and $v$ |
| $n$ | Forward SIP order |
| $\mathrm{crpix}_1$ | Reference pixel, $x$ coordinate |

<a id="eq-6.4-2"></a>

```math
Y = v + \sum_{p+q \le n} B_{pq}\, u^p v^q + \mathrm{crpix}_2 \tag{6.4-2}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $Y$ | Distorted (real) pixel $y$ coordinate |
| $u,\ v$ | Pixel offsets from the reference pixel: $u = x - \mathrm{crpix}_1$, $v = y - \mathrm{crpix}_2$ |
| $B_{pq}$ | Forward SIP coefficient of the $u^p v^q$ term |
| $p,\ q$ | Exponents of $u$ and $v$ |
| $n$ | Forward SIP order |
| $\mathrm{crpix}_2$ | Reference pixel, $y$ coordinate |

where n is the SIP order (a small integer — order 1 for the cheap tune-up pass of Part 5.8, and a higher configured order, typically 2–4, for the final fit), and the sum runs over the full triangular set of monomials $u^p v^q$ with $p + q \le n$.

![Figure 6.3](algorithmFigures/figure-6.3.png)

**Figure 6.3.** *A regular grid of ideal pixel positions (left) and the same grid after applying a SIP polynomial correction (right). The distortion grows with distance from the reference pixel — exactly the kind of residual optical effect SIP is meant to absorb after the linear WCS has already been fit.*

The inverse distortion (AP, BP), used to go from real, distorted pixel coordinates back to the undistorted linear-TAN position, is a structurally identical power series with independently fit coefficients (its own order n′, which need not equal n):

<a id="eq-6.4-3"></a>

```math
u = U + \sum_{p+q \le n'} AP_{pq}\, U^p V^q, \qquad v = V + \sum_{p+q \le n'} BP_{pq}\, U^p V^q \tag{6.4-3}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $u,\ v$ | Undistorted pixel offsets from the reference pixel |
| $U,\ V$ | Distorted (real) pixel offsets from the reference pixel |
| $AP_{pq},\ BP_{pq}$ | Inverse SIP coefficients of the $U^p V^q$ term |
| $p,\ q$ | Exponents of $U$ and $V$ |
| $n'$ | Inverse SIP order |

A confirmed, source-verified asymmetry, easy to miss: the pixel-to-sky direction applies the forward A, B polynomial directly to an already-distorted pixel position (rather than first undistorting it), while the sky-to-pixel direction applies the separately fit inverse AP, BP polynomial. This is deliberate in the original algorithm — evaluating A, B at the observed, distorted position is treated as a good-enough local approximation, avoiding an iterative inverse solve at query time; AP, BP exist precisely so the reverse direction can be made accurate without any iteration. AP, BP are not an algebraic inverse of A, B — SIP polynomials are not analytically invertible in general — they come from an independent fit (§6.5).

### 6.5 Fitting the SIP terms: two independent least-squares solves

#### Forward fit (A, B)

Given M correspondences, each catalog star is projected onto the tangent plane around the current WCS’s CRVAL (the same gnomonic projection as §6.2, [Equation (6.2-2)](#eq-6.2-2)), giving target intermediate-world-coordinate values. A design matrix is built over every monomial $u^p v^q$ with $p + q \le n$, evaluated at each correspondence’s CRPIX-relative pixel offset and weighted by $w_{i}$:

<a id="eq-6.5-1"></a>

```math
P_{i,j} = w_i\, u_i^{p_j}\, v_i^{q_j} \tag{6.5-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $P_{i,j}$ | Design-matrix element: row $i$ (correspondence), column $j$ (monomial) |
| $w_i$ | Weight of correspondence $i$ |
| $u_i,\ v_i$ | Pixel offsets of correspondence $i$ from the reference pixel |
| $p_j,\ q_j$ | Exponents of monomial $j$ |

Two ordinary least-squares problems, sharing this same design matrix, are then solved (in the numerical implementation, via a single QR factorization reused for both right-hand sides):

<a id="eq-6.5-2"></a>

```math
P\,\vec{x}_1 = w \odot \xi, \qquad P\,\vec{x}_2 = w \odot \eta \tag{6.5-2}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $P$ | Design matrix ([Equation (6.5-1)](#eq-6.5-1)) |
| $\vec{x}_1,\ \vec{x}_2$ | Unknown coefficient vectors of the $\xi$ and $\eta$ fits |
| $w$ | Vector of correspondence weights $w_i$ |
| $\xi,\ \eta$ | Vectors of the catalog stars' target intermediate world coordinates (degrees) |
| $\odot$ | Element-by-element product |

The solution’s first three entries (the order-0 and order-1 terms) are the fitted shift and linear (CD) terms; when the fit is configured to re-derive the CD matrix from this pass, those three entries become the new CD matrix directly, and the remaining translation is carried forward to correct CRVAL afterward. The higher-order entries, still expressed in the world-coordinate (degree) basis, are un-mixed back into pixel-space A, B coefficients by multiplying through the closed-form inverse CD matrix:

<a id="eq-6.5-3"></a>

```math
A_{pq} = (CD^{-1})_{11}\, x_{1,j} + (CD^{-1})_{12}\, x_{2,j} \tag{6.5-3}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $A_{pq}$ | Forward SIP coefficient of the $u^p v^q$ term |
| $(CD^{-1})_{11},\ (CD^{-1})_{12}$ | Elements of the inverse CD matrix |
| $x_{1,j},\ x_{2,j}$ | Entries of the solution vectors $\vec{x}_1$, $\vec{x}_2$ ([Equation (6.5-2)](#eq-6.5-2)) for monomial $j$, the column of $u^p v^q$ |

#### Inverse fit (AP, BP)

A regular synthetic grid of $10(n'+1) \times 10(n'+1)$ pixel positions spanning the image (in CRPIX-relative coordinates, where n′ is the inverse-polynomial order) is generated. Each grid point is pushed through the just-fitted forward polynomial ([Equation (6.4-1)](#eq-6.4-1), [Equation (6.4-2)](#eq-6.4-2)) to get its corresponding distorted position. A second design matrix is built from monomials of these *distorted* coordinates, and two more least-squares solves recover AP, BP by fitting them to the *negative* of the forward displacement — so that evaluating AP, BP at a distorted position approximately reproduces the negative of the original displacement. This is a numerical polynomial-inversion-by-resampling, not a closed-form algebraic inverse, and — because its grid size grows with the square of the inverse order — it is the more expensive of the two SIP fits.

If a CRVAL shift was requested alongside this fit, the fitted translation is converted from world units into a pixel offset via the inverse CD matrix, refined once through the just-fit AP, BP polynomial, and applied via a dedicated shift operation: CRPIX is displaced by the offset, a corresponding new CRVAL is obtained by re-projecting the old CRPIX through the shifted WCS, and the CD matrix is rotated by a small correction angle

<a id="eq-6.5-4"></a>

```math
\theta = -\Delta\alpha \cdot \sin\delta_{\mathrm{new}} \tag{6.5-4}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\theta$ | Rotation correction applied to the CD matrix |
| $\Delta\alpha$ | Change in right ascension of the tangent point (CRVAL) |
| $\delta_{\mathrm{new}}$ | Declination of the new tangent point |

accounting for the fact that “north” rotates slightly whenever the tangent point moves in right ascension away from the celestial pole; CRPIX itself is restored to its original value afterward, so only CRVAL and the CD matrix actually change.

### 6.6 The iterative “tweak” refinement loop

The full SIP fit is not applied once and left alone — it is embedded in its own double loop, run over (polynomial order, annealing step), distinct from every loop already described in Part 1. This is an annealing-style iterative refinement, not a fixed-point convergence loop with a residual-based stopping test. The outer loop ramps the SIP order upward, from a starting order (1, or the order of a pre-existing solution if refining one) up to the target final order; the inner loop runs exactly 100 fixed steps per order, each producing an interpolation weight

<a id="eq-6.6-1"></a>

```math
\gamma_{\mathrm{step}} = 0.9^{\,\mathrm{step}}, \qquad \gamma_{99} = 0 \tag{6.6-1}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\gamma_{\mathrm{step}}$ | Annealing weight at an inner-loop step |
| $\mathrm{step}$ | Inner-loop step number, 0 to 99 |

![Figure 6.4](algorithmFigures/figure-6.4.png)

**Figure 6.4.** *The annealing weight used inside each SIP order’s 100-step inner loop. Matching tolerance starts loose (γ ≈ 1, easy to match distant stars) and tightens to γ = 0 by the end of the order, progressively demanding a cleaner fit.*

At each (order, step) iteration: every reference star is projected through the *current* WCS+SIP solution (kept only if it lands inside the image bounds); a per-field-star match tolerance is computed that shrinks as γ anneals toward 0,

<a id="eq-6.6-2"></a>

```math
\sigma_i^2 = \left(\sigma_{\mathrm{field}}^2 + \sigma_{\mathrm{index}}^2\right)\left(1 + \gamma\, \frac{R_i^2}{R_{\mathrm{quad}}^2}\right) \tag{6.6-2}
```

**Where:**

| Symbol | Meaning |
|---|---|
| $\sigma_i^2$ | Match tolerance (variance) for field star $i$ (pixels²) |
| $\sigma_{\mathrm{field}}^2$ | Positional variance of the field stars (centroiding error) |
| $\sigma_{\mathrm{index}}^2$ | Positional variance of the index stars (jitter, in pixels) |
| $\gamma$ | Annealing weight ([Equation (6.6-1)](#eq-6.6-1)) |
| $R_i$ | Distance of star $i$ from the current quad-center estimate (pixels) |
| $R_{\mathrm{quad}}$ | The matched quad's radius (pixels) |

where $R_{i}$ is the field star’s pixel distance from the current quad-center estimate and $R_{\mathrm{quad}}$ is the matched quad’s own radius — so early steps (γ ≈ 1) give stars far from the quad center a loose, generous matching tolerance, while late steps (γ → 0) tighten that tolerance toward a uniform, demanding value everywhere. The same star-list-verification machinery from Part 5 is then re-run against this iteration’s projected positions and tolerance, producing a fresh set of accepted correspondences; a fresh weighted quad-center estimate and a fresh SIP fit (§6.5, forward and inverse, at the current order) follow from those correspondences — in short, every single iteration re-derives expected sky positions from the current solution, re-matches against the real detected stars, and refits, before moving to the next step.

There is no residual-RMS convergence test that ends this loop early — its only stopping condition is the fixed iteration structure itself: the target order is reached, and every order runs its full 100 steps. Two abnormal conditions (no reference stars project inside the image at some iteration, or fewer than 2 matched correspondences) are treated as an ordinary “tweak failed” outcome, not an error. After the whole double loop completes, one final, un-annealed pass (γ fixed at 1) recomputes the definitive match assignment against the very last fitted SIP solution — this final pass’s matches, not the last inner-loop iteration’s own, are what get reported as the solution’s final star correspondences.

Two tweak calls are made per accepted candidate: a cheap order-1 “tune-up” pass first (Part 5.8), then a full final tweak at the configured target SIP order. The second call resumes annealing from where the first left off, rather than restarting from a bare TAN fit.

### 6.7 Final outputs

A completed WCS solution consists of: the reference pixel CRPIX; the reference sky position CRVAL; the 2×2 CD matrix (no separate scale/rotation/shear parameters are stored — all three are folded into its four entries); the image dimensions, used to bound valid pixel coordinates; and, if a tweak succeeded, the SIP coefficient arrays A, B (forward, order n) and AP, BP (inverse, order n′). Together these let any pixel be converted to RA/Dec (SIP-distort, then CD-map, then gnomonic-deproject) and any RA/Dec converted back to a pixel (gnomonic-project, then invert the CD matrix, then SIP-undistort), closing the loop to sub-pixel accuracy for a well-fit solution. When no SIP tweak has succeeded, the same accessors still work, with an all-zero SIP correction reducing exactly to the plain TAN fit.

### 6.8 Data produced / consumed, by sub-step

- **Initial quad fit (§6.2):** consumes exactly 4 correspondences (catalog unit-sphere position ↔ field pixel position) plus scale-hint bounds and a cheap code-tolerance pre-check; produces a trial WCS (CRPIX, CRVAL, CD) and a scalar plate scale, or an outright rejection if a scale sanity check fails — no iteration, no residuals reported.
- **Full refit (§6.3):** consumes the identical closed-form routine but with N ≫ 4 verified correspondences and per-star log-odds-derived weights; produces an updated CD, CRPIX, CRVAL — the same output shape as the quad fit, just statistically tighter.
- **SIP tweak (§6.6):** consumes all field-star pixel positions, all candidate reference-star sky positions, field/index positional-jitter estimates, the matched quad’s center and radius, a distractor-density ratio and log-odds bail threshold (for the reused verification step), and the starting SIP order(s); produces, per iteration, a refreshed correspondence list, per-star log-odds, and a refit SIP-wrapped WCS, and at the end of the whole double loop, the final SIP solution (CD, CRPIX, CRVAL, A, B, AP, BP), the final match assignment and log-odds, and the total log-odds score for the candidate — or a null result if some iteration ran out of usable reference stars or matches.

## Part 7 — Putting It Together

### 7.1 Why this design works without a human in the loop

Step back from the individual stages and the design has a clear logic to it, built from two ideas that are each simple on their own and powerful in combination.

The first idea, geometric hashing (Part 3), turns an intractable search — match this image against a billion-star catalog with no prior knowledge of pointing, rotation, or scale — into a tractable one, by reducing small groups of stars to shape fingerprints that a k-d tree (Part 4) can search in time roughly logarithmic in catalog size. This alone would not be trustworthy: a geometric-hash search over a big enough catalog will, sooner or later, turn up a coincidental shape match that has nothing to do with the real sky. If the algorithm stopped there, it would occasionally hand back confident, silently wrong answers — the worst possible failure mode for a fully automatic tool nobody is watching.

The second idea, the sequential Bayesian log-odds test (Part 5), is what makes stopping there unnecessary. A 4-star coincidence is cheap; surviving contact with a few hundred *other* stars in the same field is not. By projecting the surrounding catalog through the candidate WCS and asking, star by star, whether the rest of the field agrees, the algorithm converts “does this shape match” into “how much independent evidence, accumulated across dozens or hundreds of stars, supports this exact pointing.” A coincidental quad match essentially never accumulates that much independent evidence, because there is no reason for it to — the rest of the field, under a wrong WCS, looks exactly like the uniform chance model of H₁ (§5.2, [Equation (5.2-4)](#eq-5.2-4)) says it should. A correct match, by contrast, keeps producing positive evidence for as long as there are stars left to check, because it is not built on top of a coincidence at all.

Everything else in this document — the loop structure of Part 1, the careful scale-band bookkeeping of Part 4, the annealed tweak loop of Part 6 — exists in service of making these two ideas fast and robust in practice: trying enough candidate quads, at enough plausible scales, quickly enough, and refining an accepted match’s WCS precisely enough that the final answer is not just statistically confident but numerically accurate to a small fraction of a pixel.

### 7.2 Glossary

| **Term** | **Meaning** |
|---|---|
| Quad | A group of (typically) four stars whose geometry is reduced to a shape code, independent of position, rotation, and scale (Part 3). |
| Code | The numeric vector (4 or 6 dimensions) describing a quad’s shape in its own local, canonical frame (Part 3.3). |
| Backbone pair (A, B) | The two stars in a quad that define its local frame’s origin (A) and far corner (B, fixed at (1,1)) (Part 3.3). |
| Extras (C, D, …) | The remaining stars in a quad, whose positions in the local frame make up the code (Part 3.3). |
| Geometric hashing | Reducing local star groupings to points in a small shape space so matching becomes a nearest-neighbor lookup rather than a geometric search (Part 3.2). |
| Index (reference index) | The pre-built, offline-computed database of reference-catalog star positions and quad codes, organized as k-d trees, searched at solve time (Part 4). |
| Healpix | The equal-area tessellation scheme used to partition the sky into index-file tiles (Part 4.2). |
| Scale band | One of several non-overlapping ranges of quad physical size (arcsec) that a given sky tile’s index files are split across (Part 4.2). |
| k-d tree | A recursive, axis-aligned spatial partitioning data structure used here for both quad-code search and star-position search (Part 4.4). |
| Jitter | A per-index positional-uncertainty estimate, baked in at index-build time, used to set the matching tolerance during verification (Part 4.6). |
| Code tolerance | A single, fixed search radius in code space, used for every quad code-matching query (Part 4.6). |
| WCS (World Coordinate System) | The mathematical mapping between pixel coordinates and sky coordinates: CRPIX, CRVAL, the CD matrix, and optionally SIP distortion terms (Part 6). |
| TAN / gnomonic projection | The standard tangent-plane sky projection used throughout this algorithm (Part 6.1). |
| SIP | Simple Imaging Polynomial — a pixel-space polynomial distortion correction layered on top of the linear WCS (Part 6.4). |
| Tweak | The iterative, annealed refinement loop that alternates re-matching stars and refitting the SIP solution (Part 6.6). |
| H₀ / H₁ | The two competing hypotheses in verification: the candidate WCS is correct, versus it is a coincidental false match (Part 5.1). |
| Distractor | A detected star (or catalog star) with no real counterpart — noise, a defect, or an uncatalogued object — modeled at an assumed background rate δ (Part 5.2). |
| Log-odds (Λ, K) | The accumulated statistical evidence for H₀ over H₁; K is the peak value reached during a verification pass (Part 5.7). |
| Radius of relevance (RoR) | The spatial cutoff, centered on the matched quad, deciding which stars are even eligible to enter verification scoring (Part 5.6). |
| Uniformize (verification) | Spatially re-ordering field stars across a grid of bins so no single crowded region dominates the sequential log-odds test, and calibrating the effective background area accordingly (Part 5.3). |
| Tune-up | A cheap, low-order SIP refit attempted for a borderline verification candidate before a final accept/reject decision (Part 5.8). |

## Appendix A — Notation Reference

Symbols are grouped by the Part in which they are first introduced. A few common symbols (σ, δ, τ) are reused across Parts with related but distinct meanings; each entry below notes which.

### Part 2 — Extraction

| **Symbol** | **Meaning** |
|---|---|
| $H$ | Half-box size for the background median grid (pixels). |
| $B(j,i)$ | Interpolated background surface at pixel (i, j). |
| $\sigma$ | Global per-pixel noise estimate (extraction context). |
| $\sigma_{\mathrm{psf}}$ | Assumed stellar point-spread-function width (pixels). |
| $p_{\mathrm{lim}}$ | “Peak significance” — detection threshold, in units of smoothed-image sigma. |
| $s$ | Saddle significance — how many sigma below a candidate peak’s own height the saddle re-threshold is set. |
| $d_{\mathrm{lim}}$ | Minimum pixel separation between two candidate peaks. |
| $\hat{x},\ \hat{y}$ | Sub-pixel centroid position within a 3×3 (or 5×5) neighborhood. |
| $S$ | Downsample factor between working resolution and full image resolution. |

### Part 3 — Quad building

| **Symbol** | **Meaning** |
|---|---|
| $A,\ B$ | A quad’s backbone stars — origin and far corner of its local code frame. |
| $C,\ D,\ \ldots$ | A quad’s “extra” stars, whose local-frame positions form the code. |
| $\vec{d} = B - A$ | The backbone separation vector. |
| $s = \lvert\vec{d}\,\rvert^2$ | Squared backbone separation (pixels²). |
| $\theta$ | Rotation angle of the local code frame (encoded jointly with scale, §3.3). |
| $\tau$ | Geometric code tolerance, used to bound valid extras’ ordering and the in-box test (distinct from the code-space search tolerance of Part 4.6, though related). |

### Part 4 — Index and k-d tree

| **Symbol** | **Meaning** |
|---|---|
| $\hat{s}$ | A catalog star’s unit-sphere position vector. |
| $[\theta_{\min}, \theta_{\max}]$ | An index file’s own stored quad-size range (arcsec). |
| $[u_{\mathrm{lo}}, u_{\mathrm{hi}}]$ | The image’s assumed plate-scale bounds (arcsec/pixel). |
| $[f_{\min}, f_{\max}]$ | The image’s resulting plausible quad-size range (arcsec). |
| $s_j$ | A k-d tree node’s split threshold along dimension j. |
| $r$ | Search radius for a k-d tree range query. |
| $\mathrm{jitter}$ | Per-index positional-uncertainty estimate (arcsec), from that index file’s own header. |

### Part 5 — Verification

| **Symbol** | **Meaning** |
|---|---|
| $H_0,\ H_1$ | True-match and false-match hypotheses. |
| $\vec{r}_i$ | Pixel-space residual between detected star i and its nearest projected catalog star. |
| $\sigma_{\mathrm{base}}^2$ | Baseline per-star positional variance (centroiding noise + index jitter, in pixels²). |
| $\sigma_i^2$ | σbase², inflated by distance from the quad center (Part 5.2). |
| $R_i,\ Q$ | A field star’s distance from the quad center, and the quad’s own radius. |
| $N_R$ | Number of nearby reference (catalog) stars considered. |
| $\delta$ | Assumed distractor rate — the fraction of stars with no real counterpart (verification context). |
| $\mu$ | Running count of stars already confirmed as genuine matches earlier in the current pass. |
| $A_{\mathrm{eff}}$ | Effective background search area (pixels²), after uniformize binning and RoR filtering. |
| $\ell_i$ | Per-star log-likelihood-ratio contribution. |
| $\Lambda_n$ | Running (cumulative) log-odds after n stars. |
| $K$ | Peak log-odds reached during a verification pass — the candidate’s reported evidence. |
| $\mathrm{ror}$ | Radius of relevance — spatial cutoff for eligibility to enter scoring. |

### Part 6 — WCS fitting

| **Symbol** | **Meaning** |
|---|---|
| CRPIX, CRVAL | Reference pixel and reference sky position of a WCS solution. |
| CD | The 2×2 matrix encoding plate scale, rotation, and skew. |
| $\xi,\ \eta$ | Intermediate world coordinates (degrees) on the tangent plane. |
| $\hat{r}_0$ | Unit vector toward the WCS tangent point. |
| $R,\ \mathrm{scale}$ | Fitted rotation matrix and uniform scale, from the Procrustes fit. |
| $w_i$ | Per-correspondence fit weight (uniform for the quad fit; log-odds-derived for the refit). |
| $u,\ v$ | CRPIX-relative pixel offsets, the SIP polynomials’ own coordinates. |
| $A,\ B$ / $AP,\ BP$ | Forward and inverse SIP polynomial coefficient arrays. |
| $n,\ n'$ | Forward and inverse SIP polynomial orders. |
| $\gamma_{\mathrm{step}}$ | Tweak-loop annealing weight (Part 6.6). |

## Appendix B — Data Flow Across the Whole Pipeline

A single table spanning every stage: what each one consumes, what it produces, and where that output is consumed next.

| **Stage** | **Consumes** | **Produces** |
|---|---|---|
| Extraction (Part 2) | Raw image (pixel intensities). | Sorted star list: sub-pixel position, flux, local background, per-image noise σ. |
| Index selection (Part 4.3) | Image dimensions, plate-scale bounds. | A batch of candidate index files (sky tile × scale band). |
| Quad building (Part 3) | Star list (windowed by star count); an index batch’s scale range. | Candidate quads: constituent stars, canonical roles, code vector, parity/order flags. |
| Index search (Part 4.5–3.7) | A quad code; the index’s code tree. | Candidate reference quads: matched star IDs and sky positions — a tentative 4-point correspondence. |
| Provisional WCS fit (Part 6.2) | Exactly 4 pixel↔sky correspondences. | A trial WCS (CRPIX, CRVAL, CD) and plate scale, or rejection. |
| Verification (Part 5) | Trial WCS; full field star list; nearby reference stars (Part 4.7, query type 2). | Peak log-odds K; accept/reject/tune-up verdict; if accepted, a full correspondence table with per-star log-odds. |
| Full refit (Part 6.3) | The full verified correspondence table. | A tightened WCS (CRPIX, CRVAL, CD). |
| SIP tweak (Part 6.5–5.6) | Field/reference star positions; quad center and radius; starting SIP order. | Final WCS with SIP coefficients (A, B, AP, BP); final match assignment; final log-odds. |
| Output | The final WCS and correspondence table. | Written solution files: fitted WCS, star correspondences. |
