"""
process_bins.py

This script is for processing binned visibilities from bdf_bin_split.py
by applying the calibration products derived from running the CASA
pipeline on the averaged image.

I made the difficult decision to use argparse instead of click for ease
of running on nmpost. Please appreciate my sacrifice.

Overview: 
  1. importasdm  (SDM -> MS, skipped if the MS already exists)
  2. tb.removecols: gets rid of any empty columns in the MS files. 
                   This is CRUCIAL! Without this step, tclean will try
                   to use empty columns as though they are real values
                   instead of just not applying them, and your images will
                   be corrupted.
  3. flagdata:     get rid of autocorrelations for the same reason as above.
                   Then flag everything that got flagged in the pipeline run.
  4. applycal      Apply the exact same calibration steps as on the avg image. 
  5. flagdata      Second flagdata pass on the calibrated data.
  6. statwt        Reweight visibilities based on calibrated noise.
  e. tclean        Magic step that makes images.
  f. exportfits    Save those images as fits.
  g. imstat        Print image stats.

Usage in CASA:
    execfile('process_bins.py')
    run(PARSER.parse_args([
        '--source', 'J2250+69',
        '--root', '26A-616.sb50632086.eb50789226.61204.75160366898',
        '--pipeline-log', '9c8317b6-casa-20261015-203351.log',
    ]))

LLM Usage Statement: I described the architecture to Claude, then it generated
the initial script. I went through and tested everything and made substantial changes
as well as rewriting much of the documentation to hopefully be less eye-glazingly 
technical.

"""

import ast
import os
import re
import sys
import argparse

# known L-band RFI at the VLA
# scraped from the NRAO website
LBAND_RFI_RANGES_MHZ = [
    (995, 1005,     'RATSCAT_radar'),
    (1025, 1150,    'aircraft_DME'),
    (1028, 1032,    'IFF_transponder_1030'),
    (1088, 1092,    'IFF_transponder_1090'),
    (1166, 1186,    'GPS_Galileo_GLONASS_L5'),
    (1198, 1202,    'VLA_modem_internal'),
    (1217, 1237,    'GPS_L2'),
    (1243, 1251,    'GLONASS_L2'),
    (1252, 1256,    'aeronautical_radar'),
    (1266, 1270,    'aeronautical_radar_COMPASS_E6'),
    (1308, 1312,    'FAA_ASR_ARSR4_radar'),
    (1315, 1319,    'FAA_ASR_ARSR4_radar'),
    (1328, 1332,    'FAA_ASR_ARSR4_radar'),
    (1335, 1339,    'FAA_ASR_ARSR4_radar'),
    (1376, 1386,    'GPS_L3_NUDET'),
    (1398, 1402,    'internal_birdie_1400'),  
    (1406, 1410,    'internal_birdie_1408'),  
    (1437, 1453,    'WSMR_telemetry_balloons'),
    (1525, 1564,    'INMARSAT'),
    (1564, 1586,    'GPS_L1'),
    (1604, 1608,    'GLONASS_L1'),
    (1614, 1618,    'GLONASS_L1'),
    (1618, 1627,    'Iridium'),
    (1640, 1644,    'VLA_2nd_harmonic'),
    (1668, 1680,    'weather_radiosondes'),
    (1683, 1709,    'GOES_NOAA_weather_satellites'),
    (1745, 1770,    'PCS_cell_uplink'),
    (1850, 1930,    'PCS_cell_base_stations'),
]

# these are defaults and can be changed with click options
REF_CELL = '1arcsec'
REF_IMSIZE = 2048

PARSER = argparse.ArgumentParser(
    description='Pipeline for processing the binned visibilities from'
                'bdf_bin_split.py and applying the same calibration to'
                'them as the CASA pipeline carried out on the avg image.')

PARSER.add_argument('--source', required=True,
                     help='Target field name for tclean, e.g. J2250+69. '
                          'Must match the FIELD subtable NAME exactly.')
PARSER.add_argument('--root', required=True,
                     help='Root/base name baked into the .avg.ms and bin '
                          'SDM/MS filenames, e.g. '
                          '26A-616.sb50632086.eb50789226.61204.75160366898')
PARSER.add_argument('--pipeline-log', required=True,
                     help='Path to the CASA log from the recipereducer run on'
                          'the average file.')
PARSER.add_argument('--n-bins', type=int, default=16,
                     help='Number of phase bins, bin0000..bin{n-1} '
                          '(default: 16)')
PARSER.add_argument('--imsize', type=int, default=None,
                     help='Square tclean image size in pixels.'
PARSER.add_argument('--cell', default='0.5arcsec',
                     help="tclean cell size, e.g. '0.5arcsec'") 
PARSER.add_argument('--weighting', default='briggs')
PARSER.add_argument('--robust', type=float, default=0.5)
PARSER.add_argument('--niter', type=int, default=5000)
PARSER.add_argument('--nsigma', type=float, default=3.0)
PARSER.add_argument('--deconvolver', default='hogbom')
PARSER.add_argument('--gridder', default='standard')
PARSER.add_argument('--specmode', default='mfs')

PARSER.add_argument('--skip-manual-rfi', action='store_true',
                     help="Don't run manual flagging with known VLA RFI.")
PARSER.add_argument('--skip-postcal-rflag', action='store_true',
                     help="Don't run post-calibration RFlagging.")

def _arcsec(cellstr):
    """Parse an 'Narcsec' string to a float."""
    m = re.match(r'^\s*([0-9.]+)\s*arcsec\s*$', cellstr)
    if not m:
        raise ValueError(
            f"Can't auto-scale imsize from cell={cellstr!r} (expected "
            f"'<number>arcsec'). Pass --imsize explicitly instead.")
    return float(m.group(1))


def resolve_imsize(args):
    """Return the imsize to use: args.imsize if passed, otherwise
    auto-scale imsize from args.cell to preserve the baseline FOV."""
    if args.imsize is not None:
        return args.imsize
    ref_px = _arcsec(REF_CELL)
    cell_px = _arcsec(args.cell)
    imsize = round(REF_IMSIZE * ref_px / cell_px)
    print(f'[run] auto-scaled imsize={imsize} from cell={args.cell!r} to '
          f'preserve the baseline FOV ({REF_CELL} x {REF_IMSIZE}px)')
    return imsize


def check_avg_flagcmds(flagcmd_file):
    if not os.path.exists(flagcmd_file):
        raise FileNotFoundError(
            f'[flagcmd] {flagcmd_file} not found. This should have been '
            f'written by the hifv_flagdata stage of the .avg.ms pipeline '
    size = os.path.getsize(flagcmd_file)
    if size == 0:
        raise ValueError(f'[flagcmd] {flagcmd_file} is empty.'
    print(f'[flagcmd] Using {flagcmd_file} ({size} bytes) as the flagging '
          f'recipe for every bin.')


def build_lband_rfi_flagfile(lband_rfi_file):
    """Write a flagdata list-mode command file that manually excises the
    known L-band RFI bands in LBAND_RFI_RANGES_MHZ."""
    lines = []
    for lo, hi, reason in LBAND_RFI_RANGES_MHZ:
        lines.append(f"mode='manual' spw='{lo}~{hi}MHz' reason='{reason}'")
    with open(lband_rfi_file, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print(f'[lband_rfi] Wrote {len(lines)} manual excision commands to '
          f'{lband_rfi_file}.')

def _find_task_call(log_text, after_marker, task_name, what):
    """Finds the task call in the pipeline log after the position marker."""
    marker_pos = log_text.find(after_marker)
    if marker_pos == -1:
        raise RuntimeError(
            f"[pipeline-log] Could not find {what}: the marker "
            f"{after_marker!r} does not appear anywhere in --pipeline-log. "
            f"Is this really the log from the recipereducer run that "
            f"produced <root>.avg.ms's calibration?")

    call_marker = f'Executing {task_name}('
    call_pos = log_text.find(call_marker, marker_pos)
    if call_pos == -1:
        raise RuntimeError(
            f"[pipeline-log] Could not find {what}: no "
            f"{call_marker!r} line found after {after_marker!r}. The "
            f"pipeline run in this log may not have reached that stage, "
            f"or its log format doesn't match what this parser expects.")

    line_start = call_pos + len('Executing ')
    line_end = log_text.find('\n', call_pos)
    if line_end == -1:
        line_end = len(log_text)
    call_text = log_text[line_start:line_end].strip()
    if not call_text.endswith(')'):
        raise RuntimeError(
            f"[pipeline-log] Found {what} at byte offset {call_pos}, but "
            f"its line doesn't end in ')' as expected -- the call may span "
            f"multiple lines in this log, which this parser doesn't "
            f"handle. Line content: {call_text!r}")
    return call_text


def _parse_call_kwargs(call_text, task_name):
    """Convert task string into dictionary."""
    tree = ast.parse(call_text, mode='eval')
    call = tree.body
    if not isinstance(call, ast.Call) or call.func.id != task_name:
        raise RuntimeError(
            f"[pipeline-log] Expected a bare {task_name}(...) call, got: "
            f"{call_text!r}")
    kwargs = {}
    for kw in call.keywords:
        kwargs[kw.arg] = ast.literal_eval(kw.value)
    return kwargs


def parse_real_applycal_recipe(log_text):
    """Return kwargs of applycal run in the pipeline log."""
    call_text = _find_task_call(
        log_text, 'Executing pipeline task hifv_applycals()', 'applycal',
        "the real stage-14 applycal() call")
    kwargs = _parse_call_kwargs(call_text, 'applycal')

    required = ('gaintable', 'gainfield', 'interp', 'spwmap', 'calwt',
                'antenna', 'applymode', 'parang')
    missing = [k for k in required if k not in kwargs]
    if missing:
        raise RuntimeError(
            f"[pipeline-log] The real applycal() call is missing expected "
            f"keyword(s) {missing} -- got keys {sorted(kwargs)}. Refusing "
            f"to guess at defaults for these.")

    n = len(kwargs['gaintable'])
    for k in ('gainfield', 'interp', 'spwmap', 'calwt'):
        if len(kwargs[k]) != n:
            raise RuntimeError(
                f"[pipeline-log] applycal()'s {k!r} has {len(kwargs[k])} "
                f"entries but gaintable has {n} -- the parsed call doesn't "
                f"look internally consistent.")

    print(f'[calibration] Parsed the real applycal() recipe from '
          f'--pipeline-log: {n} gaintables.')
    for tbl, interp in zip(kwargs['gaintable'], kwargs['interp']):
        print(f'  [real-pipeline] {tbl}  (interp={interp!r})')

    return {k: kwargs[k] for k in required}


def parse_real_statwt_recipe(log_text):
    """Return kwargs of statwt call in the pipeline log."""
    call_text = _find_task_call(
        log_text, 'Executing pipeline task hifv_statwt()', 'statwt',
        "the real stage-16 statwt() call")
    kwargs = _parse_call_kwargs(call_text, 'statwt')
    kwargs.pop('vis', None)
    print(f'[calibration] Parsed the real statwt() recipe from '
          f'--pipeline-log: {kwargs}')
    return kwargs


def load_pipeline_log(path):
    if not os.path.exists(path):
        raise FileNotFoundError(f'[pipeline-log] {path} not found.')
    with open(path, 'r', errors='replace') as f:
        return f.read()


def process_bin(i, args, imsize_px, flagcmd_file, lband_rfi_file,
                 applycal_kwargs, statwt_kwargs):
    root = args.root
    binname = f'{root}.bin{i:04d}'
    ms = binname + '.ms'
    imsize = [imsize_px, imsize_px]
    cell_tag = args.cell.replace('.', 'p').replace('arcsec', 'as')
    image = binname + f'_image_cell{cell_tag}_{imsize_px}'  # cell + imsize
                                                              # baked into the
                                                              # name so a
                                                              # later run at
                                                              # a different
                                                              # resolution
                                                              # can't collide
                                                              # with an
                                                              # existing
                                                              # tclean product
    fits = image + '.fits'

    # a. import
    if not os.path.exists(ms):
        print(f'[{binname}] importasdm...')
        importasdm(asdm=binname, vis=ms)
    else:
        print(f'[{binname}] {ms} already exists, skipping importasdm.')

    # strip empty columns
    # this is VITAL to getting uncorrupted data products!!!
    tb.open(ms, nomodify=False)
    spectrum_cols = [c for c in ('WEIGHT_SPECTRUM', 'SIGMA_SPECTRUM')
                     if c in tb.colnames()]
    if spectrum_cols:
        print(f'[{binname}] Removing unpopulated column(s) {spectrum_cols} '
              f'to match avg.ms\'s structure (see module docstring / '
              f'project notes on the WEIGHT_SPECTRUM bug)...')
        tb.removecols(spectrum_cols)
    tb.close()

    # strip autocorrelations
    print(f'[{binname}] flagdata (removing autocorrelations)...')
    flagdata(vis=ms,
             mode='manual',
             autocorr=True,
             action='apply',
             flagbackup=True)

    # rerun flagging from pipeline log
    print(f'[{binname}] flagdata (replaying avg.ms flag commands)...')
    flagdata(vis=ms,
             mode='list',
             inpfile=flagcmd_file,
             action='apply',
             flagbackup=True)

    # excise known RFI at the VLA site
    if not args.skip_manual_rfi:
        print(f'[{binname}] flagdata (manual L-band RFI excision)...')
        try:
            flagdata(vis=ms,
                     mode='list',
                     inpfile=lband_rfi_file,
                     action='apply',
                     flagbackup=True)
        except Exception as e:
            print(f'[{binname}] WARNING: manual L-band RFI excision step '
                  f'failed/matched nothing ({e!r}) -- skipping it for this '
                  f'bin. If this happens on every bin, this dataset likely '
                  f"isn't in L-band (or doesn't overlap LBAND_RFI_RANGES_MHZ) "
                  f'-- rerun with --skip-manual-rfi to avoid the repeated '
                  f'warning spam.')

    # run same calibration as in pipeline log
    print(f'[{binname}] applycal (real pipeline recipe from --pipeline-log)...')
    applycal(vis=ms,
             applymode=applycal_kwargs['applymode'],
             flagbackup=True,
             parang=applycal_kwargs['parang'],
             antenna=applycal_kwargs['antenna'],
             gaintable=applycal_kwargs['gaintable'],
             gainfield=applycal_kwargs['gainfield'],
             interp=applycal_kwargs['interp'],
             spwmap=applycal_kwargs['spwmap'],
             calwt=applycal_kwargs['calwt'])

    # more RFlagging after calibration
    if not args.skip_postcal_rflag:
        print(f'[{binname}] flagdata (post-calibration rflag, matched to '
              f'the real pipeline\'s target-vla checkflag)...')
        for corr in ('RR', 'RL', 'LR', 'LL'):
            flagdata(vis=ms,
                     mode='rflag',
                     datacolumn='corrected',
                     correlation=f'ABS_{corr}',
                     ntime='scan',
                     combinescans=False,
                     extendflags=False,
                     winsize=3,
                     timedevscale=4.0,
                     freqdevscale=4.0,
                     action='apply',
                     flagbackup=True)

    # run same statwt as in pipeline log
    print(f'[{binname}] statwt (real pipeline recipe from --pipeline-log)...')
    statwt(vis=ms, **statwt_kwargs)

    # make image
    print(f'[{binname}] tclean (cell={args.cell}, imsize={imsize_px}, '
          f'FOV={_arcsec(args.cell) * imsize_px:.0f} arcsec)...')
    tclean(vis=ms, imagename=image, field=args.source,
           antenna='*&*',
           specmode=args.specmode, deconvolver=args.deconvolver,
           gridder=args.gridder, imsize=imsize, cell=[args.cell],
           weighting=args.weighting, robust=args.robust,
           niter=args.niter, nsigma=args.nsigma, threshold='0mJy',
           interactive=False)

    # export as fits
    print(f'[{binname}] exportfits...')
    exportfits(imagename=image + '.image', fitsimage=fits, overwrite=True)

    # statistics report
    stats = imstat(imagename=image + '.image')
    peak_jy = float(stats['max'][0])
    rms_jy = 1.4826 * float(stats['medabsdevmed'][0])
    snr = peak_jy / rms_jy if rms_jy > 0 else float('nan')
    print(f'[{binname}] peak={peak_jy*1000:.4f} mJy  '
          f'rms={rms_jy*1000:.4f} mJy  SNR={snr:.2f}')

    return {'bin': binname, 'peak_mJy': peak_jy * 1000,
            'rms_mJy': rms_jy * 1000, 'snr': snr}

def run(args):
    root = args.root
    flagcmd_file = root + '.avg.flagcmds.txt'
    flagcmd_file = root + '.flagcmds.txt'
    lband_rfi_file = root + '.lband_manual_rfi.txt'

    imsize_px = resolve_imsize(args)

    print(f'[run] source={args.source!r}  root={root!r}  '
          f'n_bins={args.n_bins}  cell={args.cell}  imsize={imsize_px}')

    check_avg_flagcmds(flagcmd_file)
    if not args.skip_manual_rfi:
        build_lband_rfi_flagfile(lband_rfi_file)

    print(f'[pipeline-log] Reading {args.pipeline_log!r}...')
    log_text = load_pipeline_log(args.pipeline_log)
    applycal_kwargs = parse_real_applycal_recipe(log_text)
    statwt_kwargs = parse_real_statwt_recipe(log_text)

    results = []
    for i in range(args.n_bins):
        binname = f'{root}.bin{i:04d}'
        try:
            results.append(process_bin(i, args, imsize_px, flagcmd_file,
                                        lband_rfi_file, applycal_kwargs,
                                        statwt_kwargs))
        except Exception as e:
            print(f'[{binname}] FAILED -> {e}')
            continue

    print('\n=== Summary ===')
    print(f'{"bin":<10} {"peak (mJy)":>12} {"rms (mJy)":>12} {"SNR":>8}')
    for r in results:
        print(f'{r["bin"].split(".")[-1]:<10} {r["peak_mJy"]:>12.4f} '
              f'{r["rms_mJy"]:>12.4f} {r["snr"]:>8.2f}')
    return results


def _looks_like_our_args(argv):
    required = ('--source', '--root', '--pipeline-log')
    return any(a in required or a.split('=')[0] in required for a in argv)

if _looks_like_our_args(sys.argv[1:]):
    _args = PARSER.parse_args(sys.argv[1:])
    run(_args)
else:
    print(__doc__)
    print('No recognized CLI arguments found (normal right after execfile() '
          'in an interactive CASA session -- CASA\'s own argv does not '
          'count). Call run(PARSER.parse_args([...])) yourself, e.g.:\n'
          '  run(PARSER.parse_args(["--source", "J2250+69", "--root", '
          '"26A-616.sb50632086.eb50789226.61204.75160366898", '
          '"--pipeline-log", "9c8317b6-casa-20261015-203351.log"]))')
