import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.colors import CenteredNorm
from matplotlib.patches import Ellipse
mpl.rcParams['font.family'] = 'monospace'
mpl.rcParams['font.size'] = 16
plt.ioff()

from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
from astropy.nddata import Cutout2D
from astropy.modeling import models, fitting
from astropy.stats import mad_std
from astropy.io import fits
from astropy.visualization import ImageNormalize, AsinhStretch

import click
import logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s %(levelname)s %(name)s: %(message)s',
)
log = logging.getLogger(__name__)

"""SHUT UP ASTROPY!!!!"""
import warnings
from astropy.wcs import FITSFixedWarning
from astropy.utils.exceptions import AstropyWarning

warnings.filterwarnings('ignore', category=FITSFixedWarning)
warnings.filterwarnings('ignore', category=AstropyWarning)

FWHM_TO_SIGMA = 1.0 / (2 * np.sqrt(2 * np.log(2)))
PIXEL_X = 2066
PIXEL_Y = 1709

def get_flux_rms(data):

    rms_jy = mad_std(data, ignore_nan=True)

    return rms_jy

def get_beam_in_pixels(header):
    
    pixscale_deg = proj_plane_pixel_scales(WCS(header).celestial)[0]
    sigma_maj_pix = header['BMAJ'] * FWHM_TO_SIGMA / pixscale_deg
    sigma_min_pix = header['BMIN'] * FWHM_TO_SIGMA / pixscale_deg

    return sigma_maj_pix, sigma_min_pix

def get_image_rotation(header):

    theta_pix = np.deg2rad(header['BPA']) + np.pi / 2

    return theta_pix

def get_cutout_data(data, position_guess, sigma_maj_pix, sigma_min_pix):
   
    size_pix = int(np.ceil(4 * max(sigma_maj_pix, sigma_min_pix)))
    cutout = Cutout2D(data, position = position_guess, size=size_pix)
    cutout_data = cutout.data
    yy, xx = np.mgrid[0:cutout_data.shape[0], 0:cutout_data.shape[1]]

    return cutout, cutout_data, xx, yy

def fit_centroid(header, cutout, cutout_data, xx, yy, sigma_maj_pix, sigma_min_pix, theta_pix, rms_jy, fix_position):

    g_init = models.Gaussian2D(
        amplitude=np.nanmax(cutout_data),
        x_mean=(cutout_data.shape[1] - 1) / 2,
        y_mean=(cutout_data.shape[0] - 1) / 2,
        x_stddev=sigma_maj_pix,
        y_stddev=sigma_min_pix,
        theta=theta_pix,
    )
    g_init.x_stddev.fixed = True
    g_init.y_stddev.fixed = True
    g_init.theta.fixed = True
    g_init.amplitude.bounds = (-50 * rms_jy, 100 * rms_jy)
    g_init.x_mean.bounds = (0, cutout_data.shape[1] - 1)               
    g_init.y_mean.bounds = (0, cutout_data.shape[0] - 1)

    if fix_position:
        g_init.x_mean.value = cutout.input_position_cutout[0]
        g_init.y_mean.value = cutout.input_position_cutout[1]
        g_init.x_mean.fixed = True
        g_init.y_mean.fixed = True

    fitter = fitting.TRFLSQFitter()
    g_fit = fitter(g_init, xx, yy, cutout_data, estimate_jacobian=True)
    
    flux_jy = g_fit.amplitude.value
    x_peak, y_peak = (g_fit.x_mean.value + cutout.origin_original[0],
                      g_fit.y_mean.value + cutout.origin_original[1])
    wcs2d = WCS(header).celestial
    sky_peak = wcs2d.pixel_to_world(x_peak, y_peak)

    return flux_jy, sky_peak, x_peak, y_peak

def get_position_uncertainty_radec(header, snr, dec_deg):

    sigma_maj_deg = header['BMAJ'] * FWHM_TO_SIGMA / snr
    sigma_min_deg = header['BMIN'] * FWHM_TO_SIGMA / snr
    bpa = np.deg2rad(header['BPA'])

    sigma_dec = np.sqrt((sigma_maj_deg * np.cos(bpa))**2 + (sigma_min_deg * np.sin(bpa))**2)
    sigma_ra_ang = np.sqrt((sigma_maj_deg * np.sin(bpa))**2 + (sigma_min_deg * np.cos(bpa))**2)
    sigma_ra = sigma_ra_ang / np.cos(np.deg2rad(dec_deg))

    return sigma_ra, sigma_dec

def get_cutout_to_plot(data, position_guess, size=20):

    cutout = Cutout2D(data, position=position_guess, size=size)

    return cutout

def make_cutout_figure(psr_name):

    fig, ax = plt.subplots(4, 4, figsize = (12, 12))
    ax = ax.flatten()

    if psr_name is not None:
        fig.suptitle(f'Gated Imaging of PSR {psr_name}')
    else:
        fig.suptitle(f'Gated Imaging')

    return fig, ax

def populate_cutout_figure(ax, i, cutout_data, norm, sigma_maj_pix, sigma_min_pix, theta_pix):

    im = ax[i].imshow(cutout_data,
            origin='lower',
            aspect='equal',
            cmap='managua',
            norm=norm,
            )
    ax[i].set_title(f'Bin {i:02d}')
    ax[i].set_xticks([])
    ax[i].set_yticks([])

    ny, nx = cutout_data.shape
    pad_frac = 0.15
    beam_fwhm_maj = sigma_maj_pix / FWHM_TO_SIGMA
    beam_fwhm_min = sigma_min_pix / FWHM_TO_SIGMA

    beam_ellipse = Ellipse(
        xy=(pad_frac * nx, pad_frac * ny),
        width=beam_fwhm_maj,
        height=beam_fwhm_min,
        angle=np.rad2deg(theta_pix),
        facecolor='white',
        edgecolor='black',
        lw=0.8,
    )
    ax[i].add_patch(beam_ellipse)

    return im

def process_file(filename, rough_pixel_center, plot_cutouts, fixed_position_pix=None):

    with fits.open(filename) as hdul:
        data = np.squeeze(hdul[0].data)
        header = hdul[0].header

    sigma_maj_pix, sigma_min_pix = get_beam_in_pixels(header)
    theta_pix = get_image_rotation(header)

    center = fixed_position_pix if fixed_position_pix is not None else rough_pixel_center
    cutout, cutout_data, xx, yy = get_cutout_data(data, center, sigma_maj_pix, sigma_min_pix)
    flux_rms = get_flux_rms(data)

    flux_jy, sky_peak, x_peak, y_peak = fit_centroid(
        header, cutout, cutout_data, xx, yy, sigma_maj_pix, sigma_min_pix, theta_pix, flux_rms,
        fix_position=(fixed_position_pix is not None),
    )

    local_peak = np.unravel_index(np.nanargmax(cutout_data), cutout_data.shape)
    true_x = local_peak[1] + cutout.origin_original[0]
    true_y = local_peak[0] + cutout.origin_original[1]
    log.info(f'fit says: {x_peak:.2f}, {y_peak:.2f}')
    log.info(f'argmax says: {true_x}, {true_y}')

    log.info(f'S = {flux_jy * 1e3:.3f} +- {flux_rms * 1e3:.3f} mJy.')
    log.info(f'Best coordinates: {sky_peak.to_string("hmsdms")}')

    plot_info = None
    if plot_cutouts:
        plot_cutout = get_cutout_to_plot(data, center)

        plot_info = {
            'cutout_data': plot_cutout.data,
            'sigma_maj_pix': sigma_maj_pix,
            'sigma_min_pix': sigma_min_pix,
            'theta_pix': theta_pix,
        }

    return flux_jy, flux_rms, sky_peak, (x_peak, y_peak), plot_info

def forced_photometry(filename, sky_position):

    with fits.open(filename) as hdul:
        data = np.squeeze(hdul[0].data)
        header = hdul[0].header

    position_pix = WCS(header).celestial.world_to_pixel(sky_position)

    sigma_maj_pix, sigma_min_pix = get_beam_in_pixels(header)
    theta_pix = get_image_rotation(header)

    cutout, cutout_data, xx, yy = get_cutout_data(data, position_pix, sigma_maj_pix, sigma_min_pix)
    flux_rms = get_flux_rms(data)

    flux_jy, sky_peak, x_peak, y_peak = fit_centroid(
        header, cutout, cutout_data, xx, yy, sigma_maj_pix, sigma_min_pix, theta_pix, flux_rms,
        fix_position=True,
    )

    snr = flux_jy / flux_rms
    log.info(f'Forced photometry at {sky_position.to_string("hmsdms")}:')
    log.info(f'S = {flux_jy * 1e3:.3f} +- {flux_rms * 1e3:.3f} mJy (SNR = {snr:.1f}).')
    log.info(f'Coordinates: {sky_peak.to_string("hmsdms")}')

    return flux_jy, flux_rms, sky_peak

@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.argument("root")
@click.option(
    "--pixel_x", "--x",
    type=float,
    required=True,
    help="Guess at x-coordinate in pixels of PSF center.",
)
@click.option(
    "--pixel_y", "--y",
    type=float,
    required=True,
    help="Guess at y-coordinate in pixels of PSF center.",
)
@click.option(
    "--plot-prof/--no-plot-prof",
    default=False,
    required=False,
    help="Display phase plot.",
)
@click.option(
    "--plot-cutouts/--no-plot-cutouts",
    default=False,
    required=False,
    help="Display cutout plot.",
)
@click.option(
    "--psr-name", "--psr",
    default=None,
    required=False,
    help="Name of pulsar :3",
)
@click.option(
    "--avg-image",
    default=None,
    required=False,
    type=str,
    help="Path to the time-averaged image FITS file; if given, run forced photometry there at the fixed centroid.",
)
@click.option(
    "--file-ext",
    default="image_cell0p5as_4096.fits",
    type=str,
    help="everything in the file name after bin00XX_",
)
def main(root, pixel_x, pixel_y, plot_prof, plot_cutouts, psr_name, avg_image, file_ext):
    
    rough_pixel_center = (pixel_x, pixel_y)

    bin_numbers = [f"{i:02d}" for i in range(16)]
    flux = np.zeros(16)
    flux_err = np.zeros(16)
    coord_ra = np.zeros(16)
    coord_dec = np.zeros(16)

    results_pass1 = []
    for i in range(16):
        filename = f'{root}.bin00{bin_numbers[i]}_{file_ext}'
        flux_jy, flux_rms, sky_peak, pix, _ = process_file(filename, rough_pixel_center, plot_cutouts=False)
        results_pass1.append((flux_jy, flux_rms, sky_peak, pix))

    snr_pass1 = np.array([f / r for f, r, _, _ in results_pass1])
    best_bin = np.argmax(snr_pass1)             
    fixed_position_pix = results_pass1[best_bin][3]
    log.info(f'Using bin {best_bin:02d} to fix centroid at pixel {fixed_position_pix}.')

    fixed_position_pix = results_pass1[best_bin][3]
    fixed_position_sky = results_pass1[best_bin][2]
    log.info(f'Using bin {best_bin:02d} to fix centroid at pixel {fixed_position_pix}.')

    avg_flux_jy, avg_flux_rms = None, None
    if avg_image is not None:
        avg_flux_jy, avg_flux_rms, avg_sky_peak = forced_photometry(avg_image, fixed_position_sky)
    
    plot_infos = []
    for i in range(16):
        print(f'bin {i}')
        filename = f'{root}.bin00{bin_numbers[i]}_{file_ext}'
        flux_jy, flux_rms, sky_peak, pix, plot_info = process_file(
            filename, rough_pixel_center, plot_cutouts, fixed_position_pix=fixed_position_pix
        )
        flux[i] = flux_jy
        flux_err[i] = flux_rms
        coord_ra[i] = sky_peak.ra.deg
        coord_dec[i] = sky_peak.dec.deg
        plot_infos.append(plot_info)

    log.info('SNR per bin:')
    for i in range(16):
        log.info(f'Bin {i:02d}: SNR = {flux[i] / flux_err[i]:.1f}')

    peak_bin = np.argmax(flux)
    mean_flux_err = np.sqrt(np.sum(flux_err**2)) / 16
    log.info(f'Mean flux density is {np.mean(flux)*1e6:.3f} +- {mean_flux_err*1e6:.3f} uJy.')
    log.info(f'Peak flux density is {np.max(flux)*1e6:.3f} +- {flux_err[peak_bin]*1e6:.3f} uJy in bin {peak_bin}.')
    log.info(f'Best position is:')
    log.info(f'{coord_ra[peak_bin]:.6f}')
    log.info(f'{coord_dec[peak_bin]:.6f}')

    if plot_cutouts:
        fig, ax = make_cutout_figure(psr_name)
        vmax = 1.1 * np.max(flux) * 1e3
        norm = CenteredNorm(vcenter=0.0, halfrange=vmax)

        for i, info in enumerate(plot_infos):
            im = populate_cutout_figure(
                ax, i, info['cutout_data'] * 1e3, norm,
                sigma_maj_pix=info['sigma_maj_pix'],
                sigma_min_pix=info['sigma_min_pix'],
                theta_pix=info['theta_pix'],
            )

        fig.colorbar(im, ax=ax, label='Flux density (mJy/beam)', shrink=0.8)
        plt.show()

    if plot_prof:
        plt.plot(flux*1e3, 'k-o')
        plt.xlabel('Bin')
        plt.ylabel('S (mJy)')
        plt.show()

    best_header = fits.getheader(f'{root}.bin00{bin_numbers[best_bin]}_image_cell0p5as_4096.fits')
    sigma_ra_deg, sigma_dec_deg = get_position_uncertainty_radec(
        best_header, flux[best_bin] / flux_err[best_bin], coord_dec[best_bin]
    )
    log.info(f'1-sigma uncertainty: RA = {sigma_ra_deg * 3600:.4f}", Dec = {sigma_dec_deg * 3600:.4f}".')
    if avg_flux_jy is not None:
        avg_snr = avg_flux_jy / avg_flux_rms
        log.info(f'Average image: S = {avg_flux_jy * 1e6:.3f} +- {avg_flux_rms * 1e6:.3f} uJy (SNR = {avg_snr:.1f}).')

if __name__ == "__main__":
    main()
