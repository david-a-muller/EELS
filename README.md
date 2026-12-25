# EELS Browser

**Use it online: <https://david-a-muller.github.io/EELS/>**

Analysis of electron energy-loss spectra and spectrum images in a web browser. Everything is in one `index.html`: open it in any modern browser, or host it on GitHub Pages. Data are processed locally and never uploaded. Four simulated datasets are built in for teaching.

## What it does

- **Data**: energy calibration from one known peak or channel and a dispersion, or from two known peaks clicked in the spectrum; edge identification, spike removal, energy alignment (zero-loss peak or cross-correlation, including shifts measured on the low-loss half of dual EELS), cropping, and binning set separately for energy, x and y.
- **Denoise**: PCA and weighted PCA (Keenan and Kotula scaling for Poisson noise). The number of components is suggested from the random-matrix (Marchenko-Pastur) noise limit for weighted PCA, and from the knee of the scree plot for unweighted PCA. A check compares the recorded and denoised spectra of regions A and B and warns when real signal is being lost. The heavy matrix step runs in a small WebAssembly kernel (source in `gram.c`, embedded in the page) shared across processor cores, with a plain JavaScript fallback. It works in single precision, and repeats the sum in double when the variances span more than about seven decades, as with a strong zero-loss peak.
- **Background**: linear, exponential, power law and LCPL (linear combination of power laws), each with local background averaging (LBA). LCPL uses the 20th and 80th percentile exponents of the map by default. Fits are log-linear, as in CSILAB, or Poisson maximum likelihood.
- **Elastic scattering correction**: with dual EELS, edge signals can be divided by the bright-field image made by summing the low loss at each pixel (maximum scaled to 1), to make up for electrons scattered outside the spectrometer. If the low loss is not open yet, "Add a low loss from a file" brings it in beside the core loss. It is applied after background subtraction and carries through to maps, spectra, fits, MCR and saved data. After [Zhu et al., Appl. Phys. Lett. 103, 141908 (2013)](https://doi.org/10.1063/1.4823704).
- **Peak fit**: weighted non-linear least squares on background-subtracted spectra, with Gaussian, Lorentzian, pseudo-Voigt, Voigt, asymmetric, Gaussian-convolved-with-a-rectangle, edge-step (arctangent or error function), falling-edge, straight-line, constant and reference-spectrum components. Parameters can be free, fixed or tied. Fit a region, then every pixel, to map areas, centres, widths and ratios.
- **Profile**: draw a line on any map and average the rows on either side of it, over a width you set. The plot shows the mean at each point with error bars or a band of 1 or 2 standard deviations, or 1 or 2 standard errors of the mean (SEM). Rows can be lined up by cross-correlation before averaging, each by itself or as a straight tilt. The profile is fitted with the same components, constraints and handles as the Peak fit tab.
- **Region fits**: fit the average of region A or region B with the same model; once both are fitted, their results are listed side by side.
- **Fit maps**: "Fit every pixel" repeats the region fit in each pixel and groups the resulting maps by peak. Click a map to see that pixel's spectrum and fit. The fits run in a second small WebAssembly kernel (`fit.c`), shared across processor cores.
- **Continuum and white lines**: before peak fitting, remove one or two arctangent steps joined to the levels at the ends of the fit window, or a smooth curve that skips a marked zone. Then map the L3 and L2 (or M5 and M4) areas, their ratio, and their sum divided by the step height, with counting errors. On the Background tab, spectra can be divided by the edge jump to compare regions.
- **MCR**: alternating least squares with non-negativity, started from the purest pixels, varimax-rotated PCA, or reference spectra.
- **Figures**: Arial, 18 point by default. PNG (300 dpi), PDF and SVG with editable text, and CSV. PDFs name Arial without embedding it.
- **Saving data**: the spectrum image as processed, or background subtracted for any edge, as DM4, DM3, HyperSpy `.hspy`, Berkeley `.emd`, NeXus, Nion `.ndata1`, TIFF stack, TIA `.ser`, Ripple, PantaRhei `.prz` or NumPy `.npz`, all with calibration. Region A's average spectrum saves as `.msa` or `.csv`. Velox `.emd` files can be read but not written. All settings save as JSON.

## File formats

DM3, DM4, Velox `.emd` with EELS from an Iliad spectrometer, HyperSpy `.hspy`, Berkeley `.emd`, NeXus and other HDF5, TIA `.ser`, EMSA `.msa`, Ripple `.rpl` + `.raw`, Nion `.ndata1`, PantaRhei `.prz`, NumPy `.npy`/`.npz`, uncompressed TIFF stacks, CSV or text, and raw binary. Strips that Velox recorded over the same energy range are added together. Ranges that touch or overlap are joined into one spectrum image, scaled by exposure. Ranges with a gap between them stay separate signals, and "Plot every energy range on one axis" shows them together in counts per ms. Energy calibration and alignment apply to every simultaneously recorded range by default, so drift measured on the zero-loss peak also corrects the core-loss ranges. If an HDF5 file is read wrongly, "Make a file report" on the Data tab describes its layout as text.

For Velox files the app loads every simultaneously recorded energy range and applies the stored calibration: energy offset and dispersion, detector intensity offset and scale, and pixel size. Beam energy, angles and exposure are shown and saved with the settings. Velox images and EDS data are not read.

HDF5 files need an internet connection, because the reader (h5wasm) is loaded from a CDN.

## Checks

Tested against independent references: backgrounds against a NumPy port of `fitBG.m`; PCA against HyperSpy; peak fits and their standard errors against `scipy.optimize.least_squares`; spike removal against SciPy; file readers against RosettaSciIO on its own test files, including a Velox EELS file. The Voigt profile and the continuum curves are checked against SciPy and NumPy, and the white-line errors against simulated noise. Line-profile fits agree with SciPy, and their quoted errors with the scatter in simulated noise.

## Credits and licence

Developed by David A. Muller and Claude. Background fitting, LBA, LCPL, spike removal and alignment are ported from [CSILAB](https://github.com/muller-group-cornell/CSILAB) (Elliot Padgett, Megan Holtz, Paul Cueva, Julia Mundy, Huolin Xin, Peter Ercius, David Muller). File formats follow [RosettaSciIO](https://github.com/hyperspy/rosettasciio), PCA weighting follows [HyperSpy](https://github.com/hyperspy/hyperspy), and edge energies come from [eXSpy](https://github.com/hyperspy/exspy). The step continuum and edge normalisation follow X-ray absorption practice and were suggested by [KherveFitting](https://github.com/KherveFitting/KherveFitting) (Gwilherm Kerherve); the code here is independent of it.

These projects are all licensed under the GNU GPL v3, so this app should be released under GPL v3 or later too.
