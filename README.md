# Dependencies
<li>click (because I like it)</li>
<li>astropy</li>
<li><a href="https://github.com/demorest/sdmpy/tree/8c211b8c5e221c2dd2e6518c6fe1fbb32a1a65f8">sdmpy</a></li>
<li>CASA</li>

### fit_flux_centroid.py</header>

Takes gated FITS images and fits a flux centroid to them in two passes. The general algorithm is described in Main et al 2027 (submitted to ApJ). In short, it needs a guestimate of the source coordinates in pixels (sent in via `--x` and `--y` and does a small search in a box around those coordinates. In this first pass, it performs unforced photometry to get both S/N and a localization. Then it takes the bin with the highest S/N and uses those coordinates for forced photometry in a second iteration.

Example usage:

`python3 fit_flux_centroid.py --x 2086 --y 1873 --avg-image <averaged_image_from_bdf_bin_split>.fits --psr-name J0951+5006 --plot-cutouts <file_name_before_bin_number>`

The argument here is the root of the file names for your bins. For example, if your bins are called:

`26A-613.sb50617327.eb50694302.61179.843471053246.bin0001_image_cell0p5as_4096.fits`
`26A-613.sb50617327.eb50694302.61179.843471053246.bin0002_image_cell0p5as_4096.fits`  
`etc.`

then you will send in `26A-613.sb50617327.eb50694302.61179.843471053246` as the argument.
