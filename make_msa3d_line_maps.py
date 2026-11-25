'''
    Filename: make_msa3d_line_maps.py
    Notes: Performs emission line fitting on MSA-3D datacubes and stores them in fits files
    Author : Ayan
    Created: 06-02-26
    Example: run make_msa3d_line_maps.py --do_all_obj --tie_vdisp
             run make_msa3d_line_maps.py --id 2145 --plot_line_flux_maps --save_linefit_plot --ncores 4
             run make_msa3d_line_maps.py --id 2145 --plot_line_quant_maps --snr_cut 3
             run make_msa3d_line_maps.py --id 2145 --plot_rgb
             run make_msa3d_line_maps.py --id 2145 --debug_linefit 15,12
             run make_msa3d_line_maps.py --do_all_obj --save_linefit_plot --plot_line_flux_maps --plot_line_quant_maps --ncores 6
             run make_msa3d_line_maps.py --do_all_obj --make_speccat --snr_cut 3
             run make_msa3d_line_maps.py --do_all_obj --make_speccat --snr_cut 3 --tie_vdisp --tie_doublets --save_linefit_plot --ncores 3
'''

from header import *
from util import *

if not hasattr(sys.modules['__main__'], '__spec__'):
    sys.modules['__main__'].__spec__ = None # this is to prevent the AttributeError: module '__main__' has no attribute '__spec__'

start_time = datetime.now()

# --------------------------------------------------------------------------------------------------------------------
def read_msa3d_catalog(catalog_file):
    '''
    Reads in the redshift catalog of MSA-3D, curtails it to appropriate redshift (for availability of necessary lines)
    Returns pandas dataframe
    '''
    msa_3d_wave_lim = [970, 1820] # NIRSpec G140H/F100LP wavelength range in nm
    columns = ['id', 'ra', 'dec', 'type', 'redshift', 'mass', 'sfr', 'ssfr', 'Zgrad_kpc', 'Zgrad_kpc_u', 'Zgrad_re', 'Zgrad_re_u', 'num']
    df = pd.read_csv(catalog_file, delim_whitespace=True, comment='#', names=columns)
    ndf = len(df)

    # ----------curtail dataframe to relevant redshifts------------
    hbeta_zlim = get_zrange_for_line('H-beta', obs_wave_range=msa_3d_wave_lim)
    halpha_zlim = get_zrange_for_line('H-alpha', obs_wave_range=msa_3d_wave_lim)
    zlim = (hbeta_zlim[0], halpha_zlim[1])
    df = df[df['redshift'].between(zlim[0], zlim[1])].reset_index(drop=True)
    print(f'{len(df)} of {ndf} galaxies remain after redshift cut of {zlim[0]:.2f} < z < {zlim[1]:.2f}')

    return df

# --------------------------------------------------------------------------------------------------------------------
def get_important_lines(args, lines=['H-beta', 'OIII-5007', 'H-alpha'], wave_col='rest_wave', label_col='labels'):
    '''
    Function to make dataframe with just a few important lines and their rest-wavelength windows
    Returns dataframe
    '''
    important_lines = lines
    df = pd.DataFrame({wave_col: [rest_wave_dict[item] for item in important_lines], label_col: important_lines})
    df[f'{wave_col}_range'] = df[wave_col].map(lambda x: pd.Interval(x - args.mask_window, x + args.mask_window))

    return df

# --------------------------------------------------------------------------------------------------------------------
def check_for_gaps(cube_err, wavelengths, df_imp_lines, args, wave_col='rest_wave', flam_u_col='flam_u', label_col='labels'):
    '''
    Accepts error cube and wavelength array corresponding to an IFU datacube
    Checks for gaps in spectra (err = 0) and checks if these gaps coincide with any of the lines in df_imp_lines
    Returns list of unreliable lines
    '''    
    rest_wave_arr = wavelengths / (1 + args.z) # converting to rest-frame wavelength, in Angstrom
    flux_err=np.sqrt(np.nansum(np.nansum(cube_err**2, axis=1),axis=1))
    df_spec = pd.DataFrame({wave_col: rest_wave_arr, 
                            flam_u_col: flux_err.astype(np.float64),
                            }) # typesetting to float64 to avoid big-endian/little-endian problem
    bad_waves = df_spec[df_spec[flam_u_col] <= 0][wave_col]

    df = df_imp_lines.copy()
    df['reliable'] = df[f'{wave_col}_range'].apply(lambda x: not any((bad_waves > x.left) & (bad_waves <= x.right)))
    unreliable_lines = df[~df['reliable']][label_col].values
    
    return unreliable_lines

# --------------------------------------------------------------------------------------------------------------------
def get_ifu_cube(cube_fits_file, args=None, df_imp_lines=None):
    '''
    Reads in the IFU datacube from a given filename
    Also reads in the corresponding errorcube, if that filename is provided
    Returns both cubes as 3D numpy arrays as well as the wavelength array and the wcs info
    '''
    print(f'\tReading in IFU cube from {cube_fits_file}..')
    hdul = fits.open(cube_fits_file)
    cube = hdul[0].data
    cube_err = hdul[2].data

    # -------chopping to a uniform pixel dimension--------
    if args.chop_fov:
        ny, nx = np.shape(cube)[1:]
        cube = cube[:, int(ny/2 - msa_npix_y/2): int(ny/2 + msa_npix_y/2), int(nx/2 - msa_npix_x/2): int(nx/2 + msa_npix_x/2)]
        cube_err = cube_err[:, int(ny/2 - msa_npix_y/2): int(ny/2 + msa_npix_y/2), int(nx/2 - msa_npix_x/2): int(nx/2 + msa_npix_x/2)]

    # ----------getting the wavelength array----------
    header = hdul[0].header
    n_wave = header['NAXIS3']
    wcs = pywcs.WCS(header)
    pixel_coords = np.stack([np.zeros(n_wave), np.zeros(n_wave), np.arange(n_wave)], axis=1)
    wavelengths = wcs.all_pix2world(pixel_coords, 0)[:, 2]
    wavelengths *= 1e10 # from meters to Angstroms

    # -----------converting flux units from MJy/sr to ergs/s/cm^2/A-----------
    w = pywcs.WCS(header)
    pixel_area_deg2 = pywcs.utils.proj_plane_pixel_area(w) # pixel area in deg^2 directly from the CD matrix
    pixel_area_sr = pixel_area_deg2 * (np.pi / 180)**2 # convert to sr
    cube = cube * 1e6 * pixel_area_sr # conversion factor from MJy/sr to Jy/pix
    cube_err = cube_err * 1e6 * pixel_area_sr # conversion factor from MJy/sr to Jy/pix
    
    factors = 2.99792458e-5 / (wavelengths**2) # conversion factor from Jy to ergs/s/cm^2/A
    constant_factor = 1e-19

    cube = cube * factors[:, np.newaxis, np.newaxis] / constant_factor
    cube_err = cube_err * factors[:, np.newaxis, np.newaxis] / constant_factor

    # -------determining whether file has gaps in important wavelength window---------
    if df_imp_lines is None:
        unreliable_lines = []
    else:
        unreliable_lines = check_for_gaps(cube_err, wavelengths, df_imp_lines, args)

    return cube, cube_err, wavelengths, wcs, constant_factor, unreliable_lines

# --------------------------------------------------------------------------------------------------------------------
def linefit_cube(cube, wavelengths, args, cube_err=None, flam_col='flam', flam_u_col='flam_u', wave_col='rest_wave', label_col='labels', cont_col='cont', snr_thresh=1., flux_factor=1.):
    '''
    Runs spaxel-by-spaxel emission line fitting of the emission line list provided (as args.line_list)
    Accounts for the corresponding errorcube, if provided
    Returns N x 2D emission line maps, including corresponding uncertainties
    '''
    nx, ny = np.shape(cube)[1:]
    rest_wave_arr = wavelengths / (1 + args.z) # converting to rest-frame wavelength, in Angstrom

    # ---------initialising dataframe for lines to fit-----------------
    df_lines = pd.DataFrame({wave_col: [rest_wave_dict[item] for item in args.line_list], label_col: args.line_list})
    df_lines = df_lines[df_lines[wave_col].between(np.min(rest_wave_arr), np.max(rest_wave_arr))]
    print(f'\tFitting cube for ID {args.id}..')

    # ---------determining groups of lines to be fitted together----------
    df_lines = df_lines.sort_values(wave_col)
    line_groups = []
    current_group = [df_lines.iloc[0]]
    for i in range(1, len(df_lines)):
        if df_lines.iloc[i][wave_col] - current_group[-1][wave_col] < args.group_gap:
            current_group.append(df_lines.iloc[i])
        else:
            line_groups.append(current_group)
            current_group = [df_lines.iloc[i]]
    line_groups.append(current_group)
    label_groups = [[line[label_col] for line in group] for group in line_groups]
    if not args.silent: print(f'\t\tTrying to fit {len(df_lines)} lines in {len(line_groups)} groups: {label_groups}..')

   # ---------initialising fit result dict-----------------
    fit_results = {}
    params = ['flux', 'flux_err', 'flux_snr', 'vel', 'vel_err', 'sigma', 'sigma_err']
    for label in df_lines[label_col]:
        fit_results[label] = {p: np.full((np.shape(cube)[1], np.shape(cube)[2]), np.nan) for p in params}

    start_time3 = datetime.now()
    
    # ----------parallelising--------------
    if args.ncores > 1:
        spaxel_indices = [(x, y) for y in range(ny) for x in range(nx)]
        worker_func = partial(linefit_spaxel, cube=cube, cube_err=cube_err, rest_wave_arr=rest_wave_arr, df_lines=df_lines, line_groups=line_groups, args=args, flam_col=flam_col, flam_u_col=flam_u_col, wave_col=wave_col, label_col=label_col, cont_col=cont_col, snr_thresh=snr_thresh, flux_factor=flux_factor) # Use partial to fix the arguments that don't change

        print(f'\t\tStarting fit on {ny*nx} spaxels using {args.ncores} cores...')
        
        with Pool(processes=args.ncores) as pool:
            raw_results = pool.map(worker_func, spaxel_indices) # map returns results in the order of spaxel_indices
            
        for x, y, res in raw_results:
            if res is not None:
                for label, vals in res.items():
                    for param in params:
                        fit_results[label][param][x, y] = vals[param]

        print(f'\nParallely completed fitting ID {args.id} in {timedelta(seconds=(datetime.now() - start_time3).seconds)}')
    else:
    # --------------looping over all spaxels: series---------------
        for i in range(nx):
            for j in range(ny):
                if args.debug_linefit is not None: i, j = args.debug_linefit

                # ------------calling line fitter for this spaxel---------------
                i, j, fit_results_spaxel = linefit_spaxel((i, j), cube, cube_err, rest_wave_arr, df_lines, line_groups, args, flam_col=flam_col, flam_u_col=flam_u_col, wave_col=wave_col, label_col=label_col, cont_col=cont_col, flux_factor=flux_factor)                
                    
                # ---------printing fit results and exiting, for debugging mode---------
                if args.debug_linefit is not None:
                    print(f'\n\t\tFit results for spaxel ({i},{j}) are:')

                    df_fit = pd.DataFrame(columns=np.hstack(['line', params]))
                    for line in list(fit_results_spaxel.keys()):
                        this_row = [line]
                        for param in params: this_row.append(fit_results_spaxel[line][param])
                        df_fit.loc[len(df_fit)] = this_row
                    print(df_fit)
                    sys.exit(f'Stopping at pixel ({i},{j}) since --debug_linefit is turned on..')
                else:
                    plt.close()

                # ---------populating the fitted dict------------
                for label in df_lines[label_col]:
                    for param in params:
                        fit_results[label][param][i, j] = fit_results_spaxel[label][param]
    
        print(f'\nSerially completed fitting ID {args.id} in {timedelta(seconds=(datetime.now() - start_time3).seconds)}')

    return fit_results

# --------------------------------------------------------------------------------------------------------------------
def linefit_spaxel(coords, cube, cube_err, rest_wave_arr, df_lines, line_groups, args, flam_col='flam', flam_u_col='flam_u', wave_col='rest_wave', label_col='labels', cont_col='cont', snr_thresh=1., flux_factor=1.):
    '''
    Runs emission line fitting on one spectrum (spaxel) of the emission line wavelengths provided (df_lines)
    Accounts for the corresponding error spectrum, if provided
    Returns N emission line fluxes, including corresponding uncertainties
    '''
    i, j = coords
    if not args.silent: print(f'\t\tFitting spectrum in cell ({(i * np.shape(cube)[2] + j + 1)}/{np.shape(cube)[1] * np.shape(cube)[2]}) ({i},{j})..')
    flux = cube[:, i, j]
    if cube_err is None: flux_err = np.zeros(np.shape(flux))
    else: flux_err = cube_err[:, i, j]

   # ---------initialising fit result dict-----------------
    fit_results_spaxel = {}
    params = ['flux', 'flux_err', 'flux_snr', 'vel', 'vel_err', 'sigma', 'sigma_err']
    for label in df_lines[label_col]:
        fit_results_spaxel[label] = {p: np.nan for p in params}
    
    # --------checking to ensure fitting only for not too noisy spaxels---------
    signal = np.nanmedian(flux)
    if cube_err is None: noise = np.nanstd(flux)
    else: noise = np.nanmedian(flux_err)
    snr = signal / noise

    if snr < snr_thresh:
        print(f'\t\t..spaxel too noisy, so skipping fitting..')
        return (i, j, fit_results_spaxel)

    # -------initiliasing and filtering spectrum dataframe------------
    df_spec = pd.DataFrame({wave_col: rest_wave_arr, 
                            flam_col: flux.astype(np.float64),
                            flam_u_col: flux_err.astype(np.float64),
                            }) # typesetting to float64 to avoid big-endian/little-endian problem
    check_cols = [flam_col,flam_u_col]
    df_spec = df_spec.dropna(subset=check_cols)
    df_spec = df_spec[np.isfinite(df_spec[check_cols]).all(axis=1)]
    df_spec = df_spec[df_spec[flam_u_col] > 0]

    # ------------calling line fitter for this spaxel---------------
    try:
        if len(df_spec) > 0:
            fit_results_spaxel = linefit_spectrum(df_spec, df_lines, line_groups, args, i=i, j=j, flam_col=flam_col, flam_u_col=flam_u_col, wave_col=wave_col, label_col=label_col, cont_col=cont_col, flux_factor=flux_factor)                
        elif not args.silent:
            print(f'\t\t..no valid spectrum in this spaxel. Moving on..')
    except Exception as e:
        print(f'\t\t..failed spectra fitting for this spaxel due to {e}. Moving on..')

    return (i, j, fit_results_spaxel)

# --------------------------------------------------------------------------------------------------------------------
def gaussian(x, amp, mean, sigma):
    return amp * np.exp(-(x - mean)**2 / (2 * sigma**2))

# --------------------------------------------------------------------------------------------------------------------
def global_gaussian_model(x, *popt, rest_waves=None, g_labels=None, tie_vdisp=False, tie_doublets=False):
    '''
    Computes n-component Gaussian model for n emission lines.
    Supports tied velocity dispersion and tied doublet ratios.
    '''
    model = np.zeros_like(x, dtype=float)
    
    p_idx = 2 if tie_vdisp else 1
    shared_sigma = popt[1] if tie_vdisp else None
    
    fitted_amps = {}
    fitted_sigs = {}

    for i, rest_wave in enumerate(rest_waves):
        label = g_labels[i] if g_labels is not None else None

        # --- 1. Line Amplitude ---
        if tie_doublets and label in DOUBLET_RATIOS:
            primary_label, ratio = DOUBLET_RATIOS[label]
            amp = fitted_amps[primary_label] * ratio
        else:
            amp = popt[p_idx]
            p_idx += 1
            if label: 
                fitted_amps[label] = amp
                
        # --- 2. Line Sigma ---
        if tie_vdisp:
            sig_kms = shared_sigma
        else:
            if tie_doublets and label in DOUBLET_RATIOS:
                primary_label, _ = DOUBLET_RATIOS[label]
                sig_kms = fitted_sigs[primary_label]
            else:
                sig_kms = popt[p_idx]
                p_idx += 1
                if label: 
                    fitted_sigs[label] = sig_kms

        # --- 3. Add Gaussian ---
        mu = rest_wave * (1 + popt[0] / c_km_s)
        sigma_wave = (sig_kms * mu) / c_km_s
        model += gaussian(x, amp, mu, sigma_wave)
            
    return model

# --------------------------------------------------------------------------------------------------------------------
def linefit_spectrum(df_spec, df_lines, line_groups, args, i='X', j='X', flam_col='flam', flam_u_col='flam_u', wave_col='rest_wave', label_col='labels', cont_col='cont', flux_factor=1.):
    '''
    Runs emission line fitting on one spectrum (spaxel) of the emission line wavelengths provided (df_lines)
    Accounts for optional velocity dispersion tying (args.tie_vdisp) and doublet ratio tying (args.tie_doublets).
    '''
    fit_results_spaxel = {}
    params = ['flux', 'flux_err', 'flux_snr', 'vel', 'vel_err', 'sigma', 'sigma_err']
    for label in df_lines[label_col]:
        fit_results_spaxel[label] = {p: np.nan for p in params}

    # -----------continuum fitting (with masking)-----------
    cont_mask = np.ones(len(df_spec), dtype=bool)
    for line_wave in df_lines[wave_col]:
        cont_mask &= (np.abs(df_spec[wave_col].values - line_wave) > args.mask_window)
    df_spec_masked = df_spec[cont_mask]
    
    y_filled = np.interp(df_spec[wave_col], df_spec_masked[wave_col], df_spec_masked[flam_col])
    df_spec[cont_col] = uniform_filter1d(y_filled, size=50, mode='nearest')
    contsub_col = 'flam_contsub'
    df_spec[contsub_col] = df_spec[flam_col] - df_spec[cont_col]

    # --------------plotting the spectrum------------------------
    if args.save_linefit_plot or args.debug_linefit is not None:
        fig, ax = plt.subplots(1, figsize=(12, 3), layout='constrained')

        ax = plot_line_fit_spaxel(ax, df_spec, df_lines, args, popt=None, flam_col=flam_col, flam_u_col=flam_u_col, wave_col=wave_col, label_col=label_col, cont_col=cont_col, contsub_col=contsub_col, flux_factor=flux_factor)
        ax = plot_linelist(ax, df_lines, fontsize=args.fontsize / args.fontfactor, color='cornflowerblue')
        for line_wave in df_lines[wave_col]: ax.axvspan(line_wave - args.mask_window, line_wave + args.mask_window, color='gray', alpha=0.2)

    # -----------fitting different chunks of lines together---------------
    for index2, group in enumerate(line_groups):
        g_waves = [l[wave_col] for l in group]
        g_labels = [l[label_col] for l in group]
        
        min_w, max_w = min(g_waves) - args.fit_padding, max(g_waves) + args.fit_padding
        df_chunk = df_spec[df_spec[wave_col].between(min_w, max_w)]
        if len(df_chunk) < 5: continue

        sig_kmps_guess = 200.
        vel_guess = 100.
        vel_bound = 500

        # Base parameter vector setup
        if args.tie_vdisp:
            p0 = [vel_guess, sig_kmps_guess]
            lbounds = [-vel_bound, 0.]
            ubounds = [vel_bound, vel_bound]
        else:
            p0 = [vel_guess]
            lbounds = [-vel_bound]
            ubounds = [vel_bound]

        # Add parameters per line (skipping secondary lines if doublets are tied)
        for this_line_wave, this_label in zip(g_waves, g_labels):
            if args.tie_doublets and this_label in DOUBLET_RATIOS:
                continue  # Skip adding independent fit parameters for tied secondary lines

            this_df_chunk = df_chunk[df_chunk[wave_col].between(this_line_wave - args.mask_window, this_line_wave + args.mask_window)]
            if len(this_df_chunk) > 0:
                this_amp_guess = this_df_chunk[contsub_col].max()
                max_err = this_df_chunk[this_df_chunk[contsub_col] == this_amp_guess][flam_u_col].values[0]
                this_amp_bound = this_amp_guess + args.amp_factor * max_err
                this_amp_guess = max(this_amp_guess, 0)
            else:
                this_amp_guess, this_amp_bound = 0., 0.001

            if args.tie_vdisp:
                p0 = np.hstack([p0, [this_amp_guess]])
                lbounds = np.hstack([lbounds, [0]])
                ubounds = np.hstack([ubounds, [this_amp_bound]])
            else:
                p0 = np.hstack([p0, [this_amp_guess, sig_kmps_guess]])
                lbounds = np.hstack([lbounds, [0, 0]])
                ubounds = np.hstack([ubounds, [this_amp_bound, vel_bound]])

        # Define custom model wrapper
        def group_model(t_x, *params):
            return global_gaussian_model(
                t_x, *params, 
                rest_waves=g_waves, 
                tie_vdisp=args.tie_vdisp, 
                tie_doublets=args.tie_doublets, 
                g_labels=g_labels
            )

        #try:
        popt, pcov, infodict, _, _ = curve_fit(
            group_model, df_chunk[wave_col], df_chunk[contsub_col], 
            p0=p0, sigma=df_chunk[flam_u_col], bounds=(lbounds, ubounds), 
            maxfev=10000, full_output=True, absolute_sigma=True, method='dogbox'
        )
        perr = np.sqrt(np.diag(pcov))
        
        v_fit, v_err = popt[0], perr[0]

        # Reconstruct parameter index mappings for results
        fitted_amps, fitted_amp_errs = {}, {}
        fitted_sigs, fitted_sig_errs = {}, {}
        
        param_idx = 2 if args.tie_vdisp else 1
        if args.tie_vdisp:
            shared_sig, shared_sig_err = popt[1], perr[1]

        for label in g_labels:
            if args.tie_doublets and label in DOUBLET_RATIOS:
                continue
            fitted_amps[label], fitted_amp_errs[label] = popt[param_idx], perr[param_idx]
            param_idx += 1
            if not args.tie_vdisp:
                fitted_sigs[label], fitted_sig_errs[label] = popt[param_idx], perr[param_idx]
                param_idx += 1

        # Populate fit_results_spaxel dictionary
        for ind, label in enumerate(g_labels):
            if args.tie_doublets and label in DOUBLET_RATIOS:
                primary_label, ratio_factor = DOUBLET_RATIOS[label]
                amp_fit = fitted_amps[primary_label] * ratio_factor
                amp_err = fitted_amp_errs[primary_label] * ratio_factor
            else:
                amp_fit = fitted_amps[label]
                amp_err = fitted_amp_errs[label]

            if args.tie_vdisp:
                sig_fit, sig_err = shared_sig, shared_sig_err
            else:
                if args.tie_doublets and label in DOUBLET_RATIOS:
                    primary_label, _ = DOUBLET_RATIOS[label]
                    sig_fit, sig_err = fitted_sigs[primary_label], fitted_sig_errs[primary_label]
                else:
                    sig_fit, sig_err = fitted_sigs[label], fitted_sig_errs[label]

            # Integrated Flux Calculation
            mu_w = g_waves[ind] * (1 + ufloat(v_fit, v_err) / c_km_s)
            sig_w = (ufloat(sig_fit, sig_err) * mu_w) / c_km_s
            flux = ufloat(amp_fit, amp_err) * sig_w * np.sqrt(2 * np.pi) * flux_factor
            
            flux_err = compute_flux_err(
                amp_fit, mu_w.n, sig_w.n, df_chunk, 
                flam_col=flam_col, contsub_col=contsub_col, 
                flam_u_col=flam_u_col, wave_col=wave_col, cont_col=cont_col, ax=None
            ) * flux_factor
            flux = ufloat(flux.n, flux_err)

            fit_results_spaxel[label] = {
                'flux': flux.n, 'flux_err': flux.s, 
                'flux_snr': flux.n / flux.s if flux.s > 0 else np.nan,
                'vel': v_fit, 'vel_err': v_err,
                'sigma': sig_fit, 'sigma_err': sig_err
            }

        # ---------plotting the fit onto the observed spectrum-----------
        if args.save_linefit_plot or args.debug_linefit is not None:
            x_arr = np.linspace(min_w, max_w, 100)
            model_flux = group_model(x_arr, *popt)
            model_cont = np.interp(x_arr, df_chunk[wave_col], df_chunk[cont_col])
            total_model = model_flux + model_cont # need to add the continuum back in just for plotting purposes
            ax.plot(x_arr, total_model, color='k', lw=1.5, linestyle='--', label='Fitted model', zorder=5)
            ax.plot(x_arr, group_model(x_arr, *p0) + model_cont, color='b', lw=1.5, linestyle='dotted', label='Initial model', zorder=5)
            ax.text(0.01, 0.95 - index2 * 0.1, f'nfev = {infodict["nfev"]}', ha='left', va='top', color='k', transform=ax.transAxes)
        '''
        except Exception as e:
            print(f'Fit failed due to: {e}')
        '''
    # --------------saving the spectrum plot------------------------
    if args.save_linefit_plot or args.debug_linefit is not None:
        figname = f'{args.id}_pixel_{i}-{j}_linefit.png'
        save_fig(fig, args.linefit_fig_dir, figname, args, silent=args.debug_linefit is None)
         
    return fit_results_spaxel

# --------------------------------------------------------------------------------------------------------------------
def compute_flux_err(amp, mu, sigma, df, flam_col='flam', contsub_col='flam_contsub', flam_u_col='flam_u', wave_col='rest_wave', cont_col='cont', model_frac=0.1, ax=None):
    '''
    Function to compute the error on flux (area aunder gaussian) based on deviation from best-fit gaussian model
    '''
    popt = [amp, mu, sigma]
    df['model'] = gaussian(df[wave_col], *popt)

    df = df[df['model'] > np.nanmax(df['model']) * model_frac] # selecting a window within which model flux drops to model_frac fraction of its peak value
    delta_wave = np.median(np.diff(df[wave_col]))

    df['flux_deviation'] = df['model'] - df[contsub_col]
    df['area_deviation'] = df['flux_deviation'] * delta_wave
    err = np.sqrt(np.sum(df['area_deviation'] ** 2))

    if ax is not None:
        ax.plot(df[wave_col], df[flam_col], ls='solid', c='g')
        ax.plot(df[wave_col], df['model'] + df[cont_col], ls='dashed', c='darkgreen')
        ax.plot(df[wave_col], df['flux_deviation'] + df[cont_col], ls='dotted', c='darkgreen')
        ax.axhline(0, c='k', lw=0.5, ls='dotted')

    return err

# --------------------------------------------------------------------------------------------------------------------
def plot_line_fit_spaxel(ax, df_spec, df_lines, args, popt=None, color='orangered', flam_col='flam', flam_u_col='flam_u', wave_col='rest_wave', label_col='labels', cont_col='cont', contsub_col='flam_contsub', flux_factor=1.):
    '''
    Plots the spectrum along one spaxel in the given axis handle, for debugging purposes
    Returns the axis handle
    '''
    # ---------------plot the observed spectrum---------------
    ax.step(df_spec[wave_col], df_spec[flam_col], lw=1, c=color, alpha=1, where='mid')
    #ax.scatter(df_spec[wave_col], df_spec[flam_col], lw=0, c=color, alpha=1, s=5)
    ax.plot(df_spec[wave_col], df_spec[cont_col], lw=1, c='grey', alpha=1)
    ax.fill_between(df_spec[wave_col], (df_spec[flam_col] - df_spec[flam_u_col]/2), (df_spec[flam_col] + df_spec[flam_u_col]/2), lw=0, color=color, alpha=0.5, step='pre')#, drawstyle='steps')

    # -----------plot the fitted spectrum--------------------
    if popt is not None:
        x_arr = np.linspace(df_spec[wave_col].min(), df_spec[wave_col].max(), 1000)
        total_model = global_gaussian_model(x_arr, *popt, rest_waves=df_lines[wave_col].values, tie_vdisp=args.tie_vdisp)
        ax.plot(x_arr, total_model, color='k', lw=1.5, linestyle='--', label='Fitted model', zorder=5)

    if args.show_log_flux: ax.set_yscale('log')

    # ----------------annotate axis labels---------------
    ax.set_xlabel(r'Rest-frame wavelength ($\AA$)', fontsize=args.fontsize)
    if flux_factor == 1: ax.set_ylabel(r'f$_{\lambda}$ (ergs/s/cm$^2$/A)', fontsize=args.fontsize)
    else: ax.set_ylabel(r'f$_{\lambda}$' + f'({flux_factor:.0e} ' + r'ergs/s/cm$^2$/A)', fontsize=args.fontsize)
    #if not args.show_log_flux: ax.set_ylim(0, args.flam_max) # flam_max should be in units of 1e-19 ergs/s/cm^2/A
    ax.tick_params(axis='both', which='major', labelsize=args.fontsize)

    # ---observed wavelength axis-------
    ax2 = ax.twiny()
    ax2.set_xlim(ax.get_xlim())
    ax2.xaxis.set_major_locator(ticker.MaxNLocator(nbins=5, prune='both'))
    ax2.set_xticklabels(['%.2F' % (item * (1 + args.z) / 1e4) for item in ax2.get_xticks()], fontsize=args.fontsize)
    ax2.set_xlabel(r'Observed wavelength ($\mu$)', fontsize=args.fontsize)

    return ax

# --------------------------------------------------------------------------------------------------------------------
def plot_linelist(ax, df_lines, fontsize=10, color='cornflowerblue'):
    '''
    Plots a list of emission line wavelengths on the given axis
    Returns axis handle
    '''
    last_flipped = True # flip switch for determining if last label was placed to the left or right of the vertical line

    for index in range(len(df_lines)):
        this_wave = df_lines.iloc[index]['rest_wave']
        ax.axvline(this_wave, c=color, lw=1, alpha=0.5)
        if last_flipped:
            xpos = this_wave - np.diff(ax.get_xlim())[0] * 0.04
        else:
            xpos = this_wave + np.diff(ax.get_xlim())[0] * 0.01
        last_flipped = not last_flipped
        ypos = ax.get_ylim()[1] * 0.98
        ax.text(xpos, ypos, df_lines.iloc[index]['labels'].strip(), rotation=90, va='top', ha='left', fontsize=fontsize)

    return ax

# --------------------------------------------------------------------------------------------------------------------
def get_emission_line_map(line, fit_results, args, log_flux_min=-21, log_flux_max=-18, dered=True):
    '''
    Retrieve the emission map for a given line from the given dictionary of emission lines
    Returns the 2D line map and the corresponding 2D uncertainty map
    '''
    if args.nodered: dered = False
    # ---------getting the spatillay resolved flux---------------
    line_map = fit_results[line]['flux']
    line_map_err = fit_results[line]['flux_err']

    # --------curtailing to real values only-------------------
    mask = ~(np.isfinite(line_map))
    if args.snr_cut is not None:
        snr_map = line_map / line_map_err
        mask = mask | (snr_map < args.snr_cut)
    if log_flux_max is not None: mask = mask | (line_map > 10 ** log_flux_max)
    if log_flux_min is not None: mask = mask | (line_map < 10 ** log_flux_min)
    line_map = np.where(mask, np.nan, line_map)
    line_map_err = np.where(mask, np.nan, line_map_err)

    # ---------getting integrated flux------------
    ny, nx = np.shape(line_map)
    integrate_map = line_map[int(ny/2 - args.upto_pix): int(ny/2 + args.upto_pix), int(nx/2 - args.upto_pix): int(nx/2 + args.upto_pix)]
    integrate_map_err = line_map_err[int(ny/2 - args.upto_pix): int(ny/2 + args.upto_pix), int(nx/2 - args.upto_pix): int(nx/2 + args.upto_pix)]
    int_flux = np.nansum(integrate_map)
    int_flux_err = np.sqrt(np.nansum(integrate_map_err ** 2))

    line_int = ufloat(int_flux, int_flux_err)

    # -----------getting the dereddened flux value-----------------
    if dered and args.EB_V_map is not None:
        line_wave = rest_wave_dict[line]
        line_map_quant = get_dereddened_flux(unp.uarray(line_map, line_map_err), line_wave, args.EB_V_map)
        line_map = unp.nominal_values(line_map_quant)
        line_map_err = unp.std_devs(line_map_quant)

        line_int = get_dereddened_flux(line_int, line_wave, args.EB_V_int)
    
    line_map_obj = np.ma.masked_where(mask, unp.uarray(line_map, line_map_err))

    return line_map_obj, line_int

# --------------------------------------------------------------------------------------------------------------------
def save_line_maps_fits(fit_results, maps_fits_file, wcs, args):
    '''
    Saves the N x 2D emission line maps as N-extension fits files, along with other relevant header info
    '''
    # ------------setting up primary header---------------
    w2d = wcs.dropaxis(2)
    spatial_header = w2d.to_header()
    primary_hdu = fits.PrimaryHDU(header=spatial_header)

    primary_hdu.header['CONTENT'] = 'Emission Line Maps'
    primary_hdu.header['ID'] = args.id
    primary_hdu.header['REDSHIFT'] = args.z
    
    hdul = fits.HDUList([primary_hdu])

    params = [
        ('flux', 'FLUX', 'erg/s/cm2'),
        ('flux_err', 'FLUX_ERR', 'erg/s/cm2'),
        ('vel', 'VEL', 'km/s'),
        ('vel_err', 'VEL_ERR', 'km/s'),
        ('sigma', 'SIGMA', 'km/s'),
        ('sigma_err', 'SIGMA_ERR', 'km/s')
    ]

    # ------------looping over fitted lines---------------
    for label in list(fit_results.keys()):   
        line_data = fit_results[label]

        for key, ext_suffix, unit in params:
            data = line_data.get(key)
            if data is None: continue
                
            hdu = fits.ImageHDU(data=data.astype(np.float32), header=spatial_header)
            hdu.header['EXTNAME'] = f'{label}_{ext_suffix}'
            hdu.header['LINE'] = label
            hdu.header['BUNIT'] = unit
            hdul.append(hdu)

    hdul.writeto(maps_fits_file, overwrite=True)
    print(f'Successfully saved {len(hdul)-1} extensions to {maps_fits_file}"')
    return

# --------------------------------------------------------------------------------------------------------------------
def plot_2D_map(image, ax, label, args, cmap='cividis', clabel='', takelog=True, vmin=None, vmax=None, hide_xaxis=False, hide_yaxis=False, hide_cbar=True, hide_cbar_ticks=False, cticks_integer=True):
    '''
    Plots a given 2D image in a given axis
    Returns the axis handle
    '''
    if takelog:
        if np.ma.isMaskedArray(image):
            new_mask = image <= 0
            image[new_mask] = 1e-9 # arbitrary fill value to bypass unumpy's inability to handle math domain errors
            image = np.ma.masked_where(image.mask | new_mask, np.log10(image.data))
        else:
            image =  np.log10(image.data)

    p = ax.imshow(image, cmap=cmap, origin='lower', extent=args.extent, vmin=vmin, vmax=vmax)
    
    # -----------plotting rectanlge correpsonding to integrated measurent area-------------
    ax.add_patch(plt.Rectangle((- args.upto_arcsec, - args.upto_arcsec), 2 * args.upto_arcsec, 2 * args.upto_arcsec, lw=0.5, color='r', fill=False))
    
    ax.scatter(0, 0, marker='x', s=10, c='grey')
    
    ax = annotate_axes(ax, 'Offset (arcsec)', 'Offset (arcsec)', fontsize=args.fontsize / args.fontfactor, label=label, clabel=clabel, hide_xaxis=hide_xaxis, hide_yaxis=hide_yaxis, hide_cbar=hide_cbar, p=p, hide_cbar_ticks=hide_cbar_ticks, cticks_integer=cticks_integer)
    ax.set_aspect('equal') 

    return ax

# --------------------------------------------------------------------------------------------------------------------
def plot_line_flux_maps(fit_results, args):
    '''
    Plots the N emission line flux maps in one figure and saves it to file
    Returns the figure handle
    '''
    # --------------setting up figures------------------------
    show_log = False #True
    nrow, ncol = 2, 3
    if show_log: cmin, cmax, ncbins = -21, -18, 6
    else: cmin, cmax, ncbins = 1e-20, 1e-19, 4
    cmin_snr, cmax_snr = 1, 10
    cmap = 'cividis'
    fig, axes = plt.subplots(nrow, ncol, figsize=(7, 7.5), layout='constrained')

    if args.plot_snr:
        fig_snr, axes_snr = plt.subplots(nrow, ncol, figsize=(8, 6), layout='constrained')
    
    # ----------plot line maps--------------------
    available_lines = list(fit_results.keys())
    lines_to_plot = ['H-beta', 'OIII-5007', 'H-alpha', 'NII-6584', 'SII-6717', 'SII-6730']
    for index, fitted_line in enumerate(lines_to_plot):
        row = index // ncol
        col = index % ncol
        if fitted_line not in available_lines:
            axes[row, col].set_visible(False)
            continue
        
        # ------------extract linemap from fit_results dict--------------
        line_map, _  = get_emission_line_map(fitted_line, fit_results, args, log_flux_min=None, log_flux_max=None, dered=False)
        fluxmap = unp.nominal_values(line_map.data)

        # ------------plot linemap--------------
        axes[row, col] = plot_2D_map(fluxmap, axes[row, col], f'{fitted_line}', args, cmap=cmap, takelog=show_log, vmin=cmin, vmax=cmax, hide_xaxis=row < nrow - 1, hide_yaxis=col > 0)

        if args.plot_snr:
            errmap = unp.std_devs(line_map.data)
            snrmap = fluxmap / errmap
            axes_snr[row, col] = plot_2D_map(snrmap, axes_snr[row, col], f'{fitted_line}: SNR', args, cmap=cmap, takelog=False, vmin=cmin_snr, vmax=cmax_snr, hide_xaxis=row < nrow - 1, hide_yaxis=col > 0)

    # --------common colorbar------------------
    fig = make_colorbar_top(fig, axes, f'ID {args.id}: Log flux (ergs/s/cm^2)' if show_log else f'ID {args.id}: Flux (ergs/s/cm^2)', cmap, cmin, cmax, ncbins, args.fontsize, aspect=60)
    if args.plot_snr: fig_snr = make_colorbar_top(fig_snr, axes_snr, f'{args.id}: SNR', cmap, cmin_snr, cmax_snr, ncbins, args.fontsize, aspect=60)

    # ----------to remove empty subplots--------------------
    for ind in range(index + 1, nrow * ncol):
        row = ind // ncol
        col = ind % ncol
        axes[row, col].remove()
        if args.plot_snr: axes_snr[row, col].remove()

     # ---------saving figures-------------------
    figname = f'{args.id}_fluxmaps{tie_vdisp_text}{tie_doublet_text}{snr_cut_text}.png'
    save_fig(fig, args.fig_dir, figname, args)    
    if args.plot_snr: save_fig(fig_snr, args.fig_dir, Path(str(figname).replace('flux', 'snr')), args)

    return fig

# --------------------------------------------------------------------------------------------------------------------
def plot_line_quant_maps(fit_results, line, args):
    '''
    Plots the emission line flux and kinematic maps in one figure and saves it to file
    Returns the figure handle
    '''
    # --------------setting up figures------------------------
    nrow, ncol = 1, 3
    cmin_dict = {'flux': -21, 'vel': -100, 'sigma': 0}
    cmax_dict = {'flux': -18, 'vel': 100, 'sigma': 200}
    cmap_dict = {'flux': 'cividis', 'vel':'PuOr', 'sigma': 'plasma'}
    take_log_dict = {'flux': True, 'vel': False, 'sigma': False}
    
    cmin_snr, cmax_snr = 1, 10
    
    fig, axes = plt.subplots(nrow, ncol, figsize=(10, 4.5))
    fig.subplots_adjust(left=0.07, right=0.93, top=0.9, bottom=0.1, wspace=0.3)
    if args.plot_snr:
        fig_snr, axes_snr = plt.subplots(nrow, ncol, figsize=(10, 4.5), layout='constrained')

    # ----------looping through fitted parameters--------------------
    for index, param in enumerate(['flux', 'vel', 'sigma']):
        map = fit_results[line][param]
        axes[index] = plot_2D_map(map, axes[index], f'{param}', args, cmap=cmap_dict[param], takelog=take_log_dict[param], vmin=cmin_dict[param], vmax=cmax_dict[param], hide_xaxis=False, hide_yaxis=index > 0, hide_cbar=False)

        if args.plot_snr:
            map_u = fit_results[line][f'{param}_err']
            snrmap = map / map_u
            axes_snr[index] = plot_2D_map(snrmap, axes_snr[index], f'{param}: SNR', args, cmap='viridis', takelog=False, vmin=cmin_snr, vmax=cmax_snr, hide_xaxis=False, hide_yaxis=index > 0, hide_cbar=False)

    fig.text(0.1, 0.98, f'ID {args.id}: {line}', fontsize=args.fontsize, c='k', ha='left', va='top')
    if args.plot_snr: fig_snr.text(0.15, 0.9, f'ID {args.id}: {line} SNR', fontsize=args.fontsize, c='k', ha='left', va='top')

    # ---------saving figures-------------------
    figname = f'{args.id}_{line}_fitted_maps{tie_vdisp_text}{tie_doublet_text}{snr_cut_text}.png'
    save_fig(fig, args.fig_dir, figname, args)    
    if args.plot_snr: save_fig(fig_snr, args.fig_dir, Path(str(figname).replace('maps', 'snr')), args)

    return fig

# --------------------------------------------------------------------------------------------------------------------
def compute_rgb(fit_results, args, rlines='SII-6717,SII-6730', glines='H-alpha', blines='OIII-5007'):
    '''
    Computes the RGB image using the given r, g and b lines
    Returns the axis handle
    '''
    available_lines = list(fit_results.keys())
    # ------------get RGB lines-----------------------
    norm_factor = 1e-20 # ergs/s/cm^2
    image_arr = []
    for lines in [rlines, glines, blines]:
        images = []
        for line in lines.split(','):
            if line not in available_lines: return line
            line_map, _  = get_emission_line_map(line, fit_results, args, dered=False)
            images.append(unp.nominal_values(line_map.data))
        img = np.sum(np.array(images), axis=0) / norm_factor
        
        bkg = np.nanmedian(img)
        img = img - bkg
        image_arr.append(img)

    # -------create RGB image---------
    pctl, maximum = 99.9, 0.
    for img in image_arr:
        val = np.nanpercentile(img, pctl)
        if val > maximum: maximum = val

    #rgb_image = make_rgb(image_arr[0], image_arr[1], image_arr[2], interval=ManualInterval(vmin=0, vmax=maximum), stretch=SqrtStretch())
    rgb_image = make_lupton_rgb(image_arr[0], image_arr[1], image_arr[2], Q=500, stretch=0.1)

    return rgb_image

# --------------------------------------------------------------------------------------------------------------------
def plot_rgb(rgb_image, args, given_ax=None):
    '''
    Plots the RGB image using the given r, g and b lines
    Returns the axis handle
    '''
    if given_ax is None: fig, ax = plt.subplots(1, figsize=(4, 4), layout='constrained')
    else: ax = given_ax
    ax.set_facecolor('k')
    extent = (-args.upto_arcsec, args.upto_arcsec, -args.upto_arcsec, args.upto_arcsec)

    p = ax.imshow(rgb_image, origin='lower', extent=extent, alpha=1)
    
    # -----------plotting rectanlge correpsonding to integrated measurent area-------------
    ax.scatter(0, 0, marker='x', s=10, c='grey')
    ax.set_aspect('equal') 
    if given_ax is None: ax = annotate_axes(ax, 'Offset (arcsec)', 'Offset (arcsec)', fontsize=args.fontsize, label=f'{args.id}')

    # ---------saving figures-------------------
    if given_ax is None:
        figname = f'{args.id}_rgb{tie_vdisp_text}{tie_doublet_text}.png'
        save_fig(fig, args.fig_dir, figname, args)    

    return ax

# --------------------------------------------------------------------------------------------------------------------
def read_line_maps_fits(filename, args):
    '''
    Reads a multi-extension FITS file and reconstructs the fit_results dictionary.
    Returns:
    fit_results: dict. Format {label: {param: 2D array}}
    spatial_header: astropy.io.fits.Header. The WCS/spatial info
    '''
    print(f'Reading existing maps fits file from {filename}')
    fit_results = {}
    
    hdul = fits.open(filename)
    spatial_header = hdul[0].header
    suffix_to_key = {
        'FLUX': 'flux',
        'FLUX_ERR': 'flux_err',
        'VEL': 'vel',
        'VEL_ERR': 'vel_err',
        'SIGMA': 'sigma',
        'SIGMA_ERR': 'sigma_err'
    }
    
    # Loop through all extensions starting from index 1
    for i in range(1, len(hdul)):
        extname = hdul[i].name
        
        if '_' not in extname:
            continue
            
        # Split the EXTNAME into the line label and the parameter suffix
        parts = extname.rsplit('_', 3) # any number greater than 1 (say, 3) because we know there can be more than one "_" in the name
        label = parts[0]
        suffix = '_'.join(parts[1:])
        
        if suffix not in suffix_to_key:
            continue
        
        if label not in fit_results:
            fit_results[label] = {}
        
        dict_key = suffix_to_key[suffix]
        data = hdul[i].data.copy()
        
        # -------chopping to a uniform pixel dimension--------
        if args.chop_fov:
            ny, nx = np.shape(data)
            data = data[int(ny/2 - msa_npix_y/2): int(ny/2 + msa_npix_y/2), int(nx/2 - msa_npix_x/2): int(nx/2 + msa_npix_x/2)]
        
        fit_results[label][dict_key] = data

    return fit_results, spatial_header

# --------------------------------------------------------------------------------------------------------------------
# Theoretical flux ratios (primary / secondary)
DOUBLET_RATIOS = {
    # 'secondary_label': ('primary_label', theoretical_ratio)
    'OIII-5007': ('OIII-4959', 2.984),  # A(5007) = A(4959) * 2.984
    'NII-6584':  ('NII-6548',  2.942),  # A(6584) = A(6548) * 2.942
}

# --------------------------------------------------------------------------------------------------------------------
if __name__ == "__main__":
    args = parse_args()
    if not args.keep: plt.close('all')
    args.fontfactor = 1.2
    args.id_arr = args.id
    
    # -------------setup directories and global variables----------------
    cube_fits_dir = args.input_dir / 'cubes'
    maps_fits_dir = args.output_dir / 'maps'
    args.fig_dir = args.output_dir / 'plots'

    catalog_file = args.input_dir / 'redshifts.dat'
    tie_vdisp_text = '_tie_vdisp' if args.tie_vdisp else ''
    tie_doublet_text = '_tie_doublet' if args.tie_doublets else ''
    snr_cut_text = f'_snr{args.snr_cut}' if args.snr_cut is not None else ''

    # ----------------reading in catalog---------------------
    df_imp_lines = get_important_lines(args)
    df = read_msa3d_catalog(catalog_file)
    if not args.do_all_obj:
        df = df[df['id'].isin(args.id_arr)].reset_index(drop=True)

    # -------------setting up dataframe for spec cat if needed---------------
    if args.make_speccat:
        df_spec = pd.DataFrame(columns = np.hstack([['id'], np.hstack([[f'log_{item}_flux', f'log_{item}_err', f'{item}_snr'] for item in args.line_list])]))

    # ----------------looping over the objects in this chunk-------------
    for index, obj in df.iterrows():
        start_time2 = datetime.now()
        print(f'Commencing ({index + 1}/{len(df)}) ID {obj["id"]}..')
        args.id =obj['id']
        args.z = obj['redshift']
        args.upto_arcsec = args.upto_kpc * cosmo.arcsec_per_kpc_proper(args.z).value # arcsec
        args.upto_pix = args.upto_arcsec / msa_pix_size_arcsec

        # ------determining directories and filenames---------
        args.cube_fits_file = cube_fits_dir / f'cube_square_medians_{args.id:d}_hdr_rect_err.fits'
        args.maps_fits_file = maps_fits_dir / f'{args.id:05d}{tie_vdisp_text}{tie_doublet_text}.maps.fits'

        args.linefit_fig_dir = args.fig_dir / f'{args.id}_linefit_plots'
        args.linefit_fig_dir.mkdir(exist_ok=True, parents=True)
        
        # --------------running line fitting over the cube-----------------------------
        if not os.path.exists(args.maps_fits_file) or args.clobber or args.debug_linefit is not None:
            # -----------read in the cube--------------
            cube, cube_err, wavelengths, wcs, flux_factor, unreliable_lines = get_ifu_cube(args.cube_fits_file, args=args, df_imp_lines=df_imp_lines)
            if len(unreliable_lines) > 0:
                print(f'\n\t{unreliable_lines} lie in detector gap for object {args.id}, therefore not proceeding with fitting; continuing to next object')
                if not args.debug_linefit:
                    continue

            # -----------emission line fitting--------------
            fit_results = linefit_cube(cube, wavelengths, args, cube_err=cube_err, snr_thresh=1., flux_factor=flux_factor)

            # -----------save the emission maps in fits file-------------
            save_line_maps_fits(fit_results, args.maps_fits_file, wcs, args)
        else:
            fit_results, spatial_header = read_line_maps_fits(args.maps_fits_file, args)

        # --------determine map extent----------------
        msa_npix_y, msa_npix_x = np.shape(fit_results['OIII-5007']['flux'])
        msa_arcsec_span_x  = msa_npix_x * msa_pix_size_arcsec
        msa_arcsec_span_y  = msa_npix_y * msa_pix_size_arcsec
        args.extent = (-msa_arcsec_span_x/2, msa_arcsec_span_x/2, -msa_arcsec_span_y/2, msa_arcsec_span_y/2)

        # --------plot the emission line maps-------------
        if args.plot_line_flux_maps:
            fig = plot_line_flux_maps(fit_results, args)
        if args.plot_line_quant_maps:
            line = 'H-alpha'
            if line in list(fit_results.keys()):
                fig = plot_line_quant_maps(fit_results, line, args)
            else:
                print(f'\t{line} is not available for object {args.id}')
        if args.plot_rgb:
            rlines, glines, blines = 'SII-6717,SII-6730', 'H-alpha', 'OIII-5007'
            rgb_image = compute_rgb(fit_results, args, rlines=rlines, glines=glines, blines=blines)
            if type(rgb_image) == str:
                print(f'\nCannot compute RGB with {rlines}, {glines} and {blines} because {rgb_image} does not exist for this object; try with a different line.')
            else:
                rgb_image = cut_2Dmap(rgb_image, args.upto_pix)
                ax = plot_rgb(rgb_image, args)
        # ------------make spec cat------------------------
        if args.make_speccat:
            available_lines = list(fit_results.keys())
            this_row_dict = {'id': args.id}
            for item in args.line_list:
                this_row_dict.update({f'log_{item}_flux': np.nan, f'log_{item}_err': np.nan, f'{item}_snr': np.nan})
                if item in available_lines:
                    _, line_int  = get_emission_line_map(item, fit_results, args, log_flux_min=None, log_flux_max=None, dered=False)
                    if line_int.s > 0:
                        line_snr = line_int.n / line_int.s
                        log_line_int = unp.log10(line_int).tolist()
                        this_row_dict.update({f'log_{item}_flux': log_line_int.n, f'log_{item}_err': log_line_int.s, f'{item}_snr': line_snr})
                    else:
                        this_row_dict.update({f'log_{item}_flux': np.log10(line_int.n), f'log_{item}_err': np.nan, f'{item}_snr': np.nan})

            df_spec = pd.concat([df_spec, pd.DataFrame([this_row_dict])], ignore_index=True)
            
        print(f'\nCompleted ID {args.id} in {timedelta(seconds=(datetime.now() - start_time2).seconds)}, {len(df) - index - 1} to go!')
   
    # -----------write sepccat to file----------
    if args.make_speccat and args.do_all_obj:
        df_spec.to_csv(args.output_dir / 'catalogs' / f'speccat{tie_vdisp_text}{tie_doublet_text}{snr_cut_text}.csv', index=None)
    
    print(f'Completed in {timedelta(seconds=(datetime.now() - start_time).seconds)}')
