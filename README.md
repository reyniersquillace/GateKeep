# Dependencies
<li>click (because I like it)</li>
<li>astropy</li>
<li><a href="https://github.com/demorest/sdmpy/tree/8c211b8c5e221c2dd2e6518c6fe1fbb32a1a65f8">sdmpy</a></li>
<li>CASA</li>

### process_bins.py

This script is for processing binned visibilities from bdf_bin_split.py by applying the calibration products derived from running the CASA pipeline on the averaged image.

I made the difficult decision to use argparse instead of click for ease of running on nmpost. Please appreciate my sacrifice.

Overview: 
  1. importasdm  (SDM -> MS, skipped if the MS already exists)
  2. tb.removecols: gets rid of any empty columns in the MS files. This is CRUCIAL! Without this step, tclean will try to use empty columns as though they are real values instead of just not applying them, and your images will be corrupted.
  3. flagdata:     get rid of autocorrelations for the same reason as above. Then flag everything that got flagged in the pipeline run.
  4. applycal:      Apply the exact same calibration steps as on the avg image. 
  5. flagdata:      Second flagdata pass on the calibrated data.
  6. statwt:        Reweight visibilities based on calibrated noise.
  7. tclean:        Magic step that makes images.
  8. exportfits:    Save those images as fits.
  9. imstat:        Print image stats.

Usage in CASA:
```
    execfile('process_bins.py')
    run(PARSER.parse_args([
        '--source', 'J2250+69',
        '--root', '26A-616.sb50632086.eb50789226.61204.75160366898',
        '--pipeline-log', '9c8317b6-casa-20261015-203351.log',
    ]))
```

### fit_flux_centroid.py

Takes gated FITS images and fits a flux centroid to them in two passes. The general algorithm is described in Main et al 2027 (submitted to ApJ). In short, it needs a guestimate of the source coordinates in pixels (sent in via `--x` and `--y` and does a small search in a box around those coordinates. In this first pass, it performs unforced photometry to get both S/N and a localization. Then it takes the bin with the highest S/N and uses those coordinates for forced photometry in a second iteration.

Example usage:

`python3 fit_flux_centroid.py --x 2086 --y 1873 --avg-image <averaged_image_from_bdf_bin_split>.fits --psr-name J0951+5006 --plot-cutouts <file_name_before_bin_number>`

The argument here is the root of the file names for your bins. For example, if your bins are called:

`26A-613.sb50617327.eb50694302.61179.843471053246.bin0001_image_cell0p5as_4096.fits`
`26A-613.sb50617327.eb50694302.61179.843471053246.bin0002_image_cell0p5as_4096.fits`  
`etc.`

then you will send in `26A-613.sb50617327.eb50694302.61179.843471053246` as the argument.
