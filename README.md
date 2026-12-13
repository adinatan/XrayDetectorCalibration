# X-ray detector pose calibration in MATLAB
Adi Natan

## First run

Open **START_HERE.m**. Select one example in the first line of settings and press Run for the entire script. All editable settings are in this file. The script resets the configuration for each pass.

| example | Dataset | Geometry assumptions |
|---|---|---|
| 'xcs' (default) | ePix 2M run 9, LaB6 | 18 keV, 80 mm start, surveyed panels, bank processing and run-specific exclusions |
| 'aps' | PILATUS3 2M, LaB6 | 59 keV, 780 mm start, one-based planar coordinates and CdTe seams |
| 'cxi' | JUNGFRAU 4M, SF6 | Trimmed shot energy, 80 mm start, 2.4 mm uniform gas column, 9 mm aperture and 16 by 16 blocks |
| 'all' | xcs, aps, cxi in order | A fresh configuration per run. Compact results are retained in results.xcs, results.aps and results.cxi. Full maps in the workspace belong to the last run. |
| 'custom' | Your own MAT file | Supply its detector, sample, energy and geometry explicitly |


## Changing data

Edit the matching case in START_HERE.m. Copy settings into 'custom' for a new run. Check the variables under Input fields and the advanced reference settings lower in the same script. For Xe start with the JUNGFRAU settings, set reference to 'xe', backgroundOrder to -1 and file to your own Xe data. Verify cell length, aperture and energy. Any empty-cell subtraction requires a scale consistent with the image normalization.

For a new powder start with length_mm = 0, blockSize = 1 and minRadius_mm = 0. Remove the supplied rectangles for new data. Each rectangle belongs to one particular image. Set appropriate initialPose and halfWidth values. The APS and XCS examples require at least 10 selected pixels on each of the first six lines. For partial coverage use the custom case.

Use a recent 64-bit MATLAB with several GB of free RAM. CPU is the default. Only the powder search supports gpuArray acceleration. The older one-argument driver and configuration helpers have been retired. After running the main script, a programmatic rerun uses `out = detector_calibration(file,cfg)`.

Prepare one mean intensity image, calibrated for gain and pedestal, before applying geometry or polarization corrections. Match the blank normalization to incident flux and exposure. Blank subtraction is optional. A MATLAB struct with the same fields also works. Use `whos('-file','my_xe.mat')` and compare with [DETECTORS.md](DETECTORS.md). The optional Python exporter is specific to LCLS-I xpptut15 run 610. In a Bash psana environment run `python export_run610.py --shots 2000 --output new610.mat` for a fresh equal-shot mean.

- For surveyed arrays use micrometres for all three maps. The default relative depth is minus the deviation of Z from its finite mean. Use cfg.geometry.depthSign = 1 if Z increases downstream. Supply cfg.geometry.zReference_um for a fixed reference plane. Mask values above zero are good. Check that pixel outlines and panel orientations agree with the survey.
- For flat frames X and Y equal one-based column and row times pitch. Convert a beam center in pixels with `initialPose(1:2) = [col row]*pitch_um/1000`. Check the sign of Y against the lab frame. PILATUS -1 and -2 sentinel values are masked. Use rectangles with rows [panel firstRow lastRow firstCol lastCol].
- Set energy_keV to a verified value. Leaving it empty uses the mean of the middle 50% of finite positive photon_energy values in eV, minus cfg.beam.energyOffset_eV. Energy is held fixed throughout.
- The fitted pose describes a rigid detector. Rotate about X then Y. Distance is measured from the sample midpoint to the beam intercept on the reference plane. The code preserves relative panel positions. It does not refine individual modules or roll. Use a survey to establish azimuth zero.
- Gas integration uses five Gauss-Legendre points along a uniform column, including pixel area, local normal, inverse-square falloff and polarization at each depth. X polarization is the default. Set cfg.geometry.polFractionY = 1 for Y or 0.5 for unpolarized. The model excludes attenuation, window scattering, nonuniform density and sensor parallax. Estimate the effective interaction length separately if apertures shorten the illuminated region.
- For a powder set length_mm = 0, adapt the beamstop mask and select a q range containing at least four visible lines. Inspect the result with narrower or shifted bounds if the search locks to another set of rings. Small detectors with fewer than six blocks can trigger a coverage warning. Inspect angular coverage before changing cfg.powder.validation.minTiles.

## Reference choices

| Selection | Meaning and use |
|---|---|
| sf6 | Default for the gas cell. Octahedral independent-atom model with S–F length 1.561 Å and assumed S–F, cis and trans F–F RMS widths 0.044, 0.061 and 0.056 Å. Edit cfg.ref.rSF_A and cfg.ref.rms_A. These are approximate room-temperature inputs. |
| xe, kr, ar, ne, he | Elastic atomic intensity with optional real and imaginary anomalous terms cfg.ref.fp and cfg.ref.fpp in electrons. Both default to zero. Supply energy-specific terms if needed. |
| n2, o2, i2, co2 | Simple linear molecular models with nominal bonds 1.098, 1.2075, 2.6663 and 1.162 Å. No vibrational damping unless cfg.ref.pairRMS_A is provided. |
| molecule | Supply cfg.ref.atoms as a cell array of element symbols, cfg.ref.xyz_A as an N by 3 matrix and optional scalar or symmetric pair RMS matrix in Å. |
| lab6, cif | Bundled COD 1000057 LaB6 with a = 4.1570 Å or a compatible crystal file via cfg.ref.file. Check generated lines for custom CIFs. |
| lab6_660c, ceo2, si | Nominal cubic line positions using 4.156826, 5.411651 and 5.4312 Å. Override cfg.ref.lattice_A with the certificate value at sample temperature. |
| agbeh | Silver behenate spacing 58.38 Å, orders 1–10 for small angles. Start with fitRange = [0.05 1.1] and verify low-q coverage and distance. |
| peaks | Your own sorted powder line positions and positive relative intensities. Weak lines below 0.004 of maximum are filtered by default. |
| tabulated | A continuous intensity curve sampled over the full q range. Optional uncertainty sets relative weights at the starting pose. |

For absolute geometry prefer a characterized powder with many resolved lines or SF6 with clear oscillations. Xe is useful for checking the intensity response. Its smooth curve makes distance sensitive to background, detector response and the scattering model. Verify Xe against a structured standard under the same geometry. The default Xe fit has only a free scale. SF6 adds a quadratic background. Vary background order and fit range to test stability. The gas models omit Compton scattering. An energy-specific tabulation can include it.

### Tables

The supplied CSVs are calculated references. sf6_table.csv covers 0–10.1 Å⁻¹ and tables/ contains nine other gas curves to 12 Å⁻¹ at 0.002 Å⁻¹ spacing and four *_peaks.csv files with unit line weights. The latter encode allowed positions only. Use the corresponding named powder preset for its default search settings. No measured Xe file is included.

~~~matlab
% In the cxi block use these settings. Keep its background and cell length.
reference = 'tabulated';
referenceFile = fullfile(folder,'sf6_table.csv');
~~~

Provide headerless numeric CSV or whitespace columns q, I and optional sigma, a MAT file with q, I and optional sigma, or set cfg.ref.q, cfg.ref.I and cfg.ref.sigma directly with cfg.ref.file empty. Use strictly increasing q in Å⁻¹ and positive sigma. In intensity mode use the scattering curve before pixel response and gas depth averaging. Samples that could leave the table over the allowed poses are excluded. Extend the curve or narrow the bounds if too few samples remain. In peaks mode sigma is ignored.

## What to inspect

1. Check out.params in mm, mm, mm, degrees, degrees. Check out.fit.converged, out.fit.atBound and out.validation. For regular frames out.beamXY_px gives column and row.
2. Look for systematic residuals versus q or panel. Powder search scores candidate poses against a line lookup table, reassigns rings and refines on selected pixels. Intensity search fits the continuous pattern with linear scale and background coefficients. Block averages approximate the response at the mean pixel geometry. Compare with blockSize = 1 for individual pixels or use smaller blocks of at least four pixels per side.
3. Review out.uncertainty.leaveOneOut and jackknifeSE. The blocks are modules or angular sectors. Powder errors condition on ring assignments. They exclude energy, lattice, cell and common survey uncertainties. A failed reliability flag calls for further checks.
4. Use out.mask for valid pixels. out.geom.qMap is midpoint q, phiMap is atan2(Y,X) in radians. qMeanMap and qSigmaMap summarize response-weighted depth variation. Multiply the input after blank subtraction by out.geom.totalCorr once. out.TP contains corrected q and azimuth bin sums, means and counts. out.profile is the radial mean. The fitting range applies to fitting, while output maps cover the detector.
5. Set saveResult = true to save out beside the script. Rename prior results before rerunning with the same filename.

## Reading the powder plots
 
See previews/ for reference plots from the three bundled runs.


The orange ticks are calculated LaB6 positions. Only occupied positive bins enter the log plot. The middle panel shows q versus azimuth to reveal ring curvature, panel discontinuities and missing coverage. Its intensity display uses the 5th to 99.5th percentile range. The bottom panel shows medians and central 68% spreads for rings with at least 10 assigned pixels. These spreads describe the observed line width and are not parameter uncertainties. out.rings retains all lines, including sparse ones. out.fit.bestAssignment.keep identifies each included pixel. The weighted RMS uses all assigned pixels.

Across the first six lines, the largest absolute difference between the experimental radial maximum within ±0.055 Å⁻¹ and the expected q was 0.0096 Å⁻¹ on ePix and 0.0035 Å⁻¹ on PILATUS (rounded up). These checks use the bundled bin widths. Both examples passed the module jackknife reliability checks.
