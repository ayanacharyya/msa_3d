'''
    Filename: plot_relations.py
    Notes: Performs metallicity and SFR maps from MSA-3D emission line maps and stores them in fits files
    Author : Ayan
    Created: 30-03-26
    Example: run plot_relations.py --Zdiag NB --snr_cut 3 --fit_correlation
             run plot_relations.py --Zdiag R3 --snr_cut 3 --fit_correlation
             run plot_relations.py --Zdiag NB --snr_cut 3 --tie_vdisp --tie_doublets --fit_correlation
'''

from header import *
from util import *
from make_metallicity_sfr_maps import odr_fit, plot_fitted_line

start_time = datetime.now()

# --------------------------------------------------------------------------------------------------------------------
def get_SFMS_Popesso23(log_mass_min, log_mass_max, redshift, nbins=40):
    '''
    Computes an empirical SFMS based on Popesso+23 (https://arxiv.org/abs/2203.10487) Eq 10, for given redshift
    Then returns a two-part log SFR array based on an input minimum and maximum log mass; the two part are based on the lower limit of this empirical relation and any extrapolation below it
    Returns two tuples: (log_mass1, log_SFR1) and (log_mass2, log_SFR2)
    '''
    a0, a1, b0, b1, b2 = ufloat(0.2,0.02), ufloat(-0.034, 0.002), ufloat(-26.134,0.015), ufloat(4.722, 0.012), ufloat(-0.1925, 0.0011)  # Table 2, Eq 10
    log_mass_low_lim = 8.7 # lower limit of mass they fitted up to

    age_at_z = cosmo.age(redshift).value # Gyr

    log_mass1 = np.linspace(log_mass_min, log_mass_low_lim, nbins//2)
    log_SFR1 = (a1 * age_at_z + b1) * log_mass1 + b2 * (log_mass1) ** 2 + b0 + a0 * age_at_z

    log_mass2 = np.linspace(log_mass_low_lim, log_mass_max, nbins//2)
    log_SFR2 = (a1 * age_at_z + b1) * log_mass2 + b2 * (log_mass2) ** 2 + b0 + a0 * age_at_z

    log_mass_arr = np.hstack([log_mass1, log_mass2])
    log_sfr_arr = np.hstack([log_SFR1, log_SFR2])
    if type(log_sfr_arr[0]) != np.float64: log_sfr_arr = unp.nominal_values(log_sfr_arr) # if it is an uncertainties array then just take the nominal values

    sfms_func = interp1d(log_mass_arr, log_sfr_arr, kind='linear', fill_value='extrapolate')
    return sfms_func

# --------------------------------------------------------------------------------------------------------------------
def make_subplot(xcol, ycol, df, ax, args, colorcol=None, cmap='plasma', color='cornflowerblue', size=50, do_fit=False, hide_xaxis=False, hide_yaxis=False):
    '''
    Accepts dataframe, and column names to plot, and plots those on a given axis handle, then annotates the axes based on label dictionaries
    Returns the axis
    '''
    p = ax.scatter(df[xcol], df[ycol], s=size, lw=1, ec='k', c=df[colorcol] if colorcol is not None else color, cmap=cmap)

    xerr = [df['vdisp_50'] - df['vdisp_16'], df['vdisp_84'] - df['vdisp_50']] if xcol == 'vdisp_50' else df[xcol + '_u'] if xcol + '_u' in df else None
    yerr = [df['vdisp_50'] - df['vdisp_16'], df['vdisp_84'] - df['vdisp_50']] if ycol == 'vdisp_50' else df[ycol + '_u'] if ycol + '_u' in df else None
    ax.errorbar(df[xcol], df[ycol], yerr=yerr, xerr=xerr, fmt='none', lw=1, color=color, alpha=0.7, zorder=-5)

    # -----------fitting scatter plot----------------------
    if do_fit:
        linefit_odr = odr_fit(df, quant_x=xcol, quant_y=ycol, recenter_y=False)
        xarr = np.linspace(vmin_dict[xcol] * 1.10 if vmin_dict[xcol] is not None else df[xcol].min() * 0.8, 
                           vmax_dict[xcol] * 0.95 if vmax_dict[xcol] is not None else df[xcol].max() * 1.2, 
                           20)
        ax = plot_fitted_line(ax, linefit_odr, xarr, 'salmon', args, quant=ycol, label=f'Slope = {linefit_odr[0]: .2f}')

    # ----------annotating plot----------------------------------
    ax = annotate_axes(ax, f'{label_dict[xcol]} ({unit_dict[xcol]})', f'{label_dict[ycol]} ({unit_dict[ycol]})', xlim=[vmin_dict[xcol], vmax_dict[xcol]], ylim=[vmin_dict[ycol], vmax_dict[ycol]], args=args, hide_cbar=colorcol is None, p=p, clabel=label_dict[colorcol] if colorcol is not None else '', hide_xaxis=hide_xaxis, hide_yaxis=hide_yaxis)
    #ax = annotate_axes(ax, f'{label_dict[xcol]} ({unit_dict[xcol]})', f'{label_dict[ycol]} ({unit_dict[ycol]})', xlim=[df[xcol].min() * 0.9, df[xcol].max() * 1.1], ylim=[df[ycol].min() * 1.1, df[ycol].max() * 1.1], args=args, hide_cbar=colorcol is None, p=p, clabel=label_dict[colorcol] if colorcol is not None else '', hide_xaxis=hide_xaxis, hide_yaxis=hide_yaxis)

    return ax

# --------------------------------------------------------------------------------------------------------------------
def plot_tmix_vdisp(df, args, cmap='plasma'):
    '''
    Makes and saves a 4-panel plot: Z-SFR slope vs mass, tmix vs mass, tmix vs vdisp and tmix vs vdisp from Juan
    Returns figure handle
    '''
    fig, axes = plt.subplots(2, 2, figsize=(10, 6))
    fig.subplots_adjust(left=0.1, right=0.90, bottom=0.12, top=0.98, wspace=0.6, hspace=0.3)
    axes = axes.flatten()

    axes[0] = make_subplot('log_mass', 'logZ_logSFR_slope', df, axes[0], args, colorcol='redshift', do_fit=False, cmap=cmap)
    axes[1] = make_subplot('log_mass', 't_mix', df, axes[1], args, colorcol='redshift', do_fit=False, cmap=cmap)
    axes[2] = make_subplot('vdisp_mean', 't_mix', df, axes[2], args, colorcol='log_mass', do_fit=args.fit_correlation, cmap=cmap)
    #axes[3] = make_subplot('vdisp_50', 't_mix', df, axes[3], args, colorcol='log_mass', do_fit=args.fit_correlation, cmap=cmap)
    axes[3] = make_subplot('sigma0', 't_mix', df, axes[3], args, colorcol='log_mass', do_fit=args.fit_correlation, cmap=cmap)

    # ----------save figure---------------
    figname = f'all_relations_Z_{args.Zdiag}{tie_vdisp_text}{tie_doublet_text}{snr_cut_text}.png'
    save_fig(fig, args.fig_dir, figname, args)

    return fig

# --------------------------------------------------------------------------------------------------------------------
def plot_new_tmix_estimates(df, args, cmap='plasma', colorcol=None, fixed_color = 'cornflowerblue', do_fit=True):
    '''
    Makes and saves a 4-panel plot: Z-SFR slope vs mass, tmix vs mass, tmix vs vdisp and tmix vs vdisp from Juan
    Returns figure handle
    '''
    tmix_cols = ['t_mix_ms', 't_mix_halo', 't_mix_ks', 't_mix_foggie']
    xcols = ['log_mass', 'sigma0']    
    args.fontsize /= 1.2

    # --------setting up figure------------
    fig, axes = plt.subplots(len(tmix_cols), len(xcols), figsize=(2 + 2 * len(xcols), 2 + 1.3 * len(tmix_cols)))
    fig.subplots_adjust(left=0.15, right=0.98 if colorcol is None else 0.85, bottom=0.1, top=0.98, wspace=0.0, hspace=0.0)
    axes = np.atleast_2d(axes)

    for i, ycol in enumerate(tmix_cols):
        for j, xcol in enumerate(xcols):
            ax = axes[i][j]
            p = ax.scatter(df[xcol], df[ycol], s=50, lw=1, ec='k', c=df[colorcol] if colorcol is not None else fixed_color, cmap=cmap)

            xerr = df[xcol + '_u'] if xcol + '_u' in df else None
            yerr = df[ycol + '_u'] if ycol + '_u' in df else None
            ax.errorbar(df[xcol], df[ycol], yerr=yerr, xerr=xerr, fmt='none', lw=1, color=fixed_color, alpha=0.7, zorder=-5)

            # -----------fitting scatter plot----------------------
            if do_fit:# and 'foggie' in ycol:
                xarr = np.linspace(vmin_dict[xcol] * 1.10 if vmin_dict[xcol] is not None else df[xcol].min() * 0.8, 
                                vmax_dict[xcol] * 0.95 if vmax_dict[xcol] is not None else df[xcol].max() * 1.2, 
                                20)
                ycol_to_fit = f'log_{ycol}'
                yerr_to_log = df[ycol + '_u'] if ycol + '_u' in df else np.zeros(len(df))
                quant = unp.log10(unp.uarray(df[ycol], yerr_to_log)) # taking log before fitting, so that polynomial fitting is in log space; carrying the t_mix errors into log space
                df[ycol_to_fit] = unp.nominal_values(quant)
                df[ycol_to_fit + '_u'] = unp.std_devs(quant)

                linefit_odr = odr_fit(df, quant_x=xcol, quant_y=ycol_to_fit, recenter_y=False)

                fit_color = 'salmon'
                yarr = 10 ** (np.poly1d(linefit_odr)(xarr)) # taking anti-log again before plotting
                y_fitted = unp.nominal_values(yarr)
                y_low = unp.nominal_values(yarr) - unp.std_devs(yarr)
                y_up = unp.nominal_values(yarr) + unp.std_devs(yarr)

                ax.plot(xarr, y_fitted, color=fit_color, lw=1, ls='dashed')
                #ax.fill_between(xarr, y_low, y_up, color=fit_color, lw=0, alpha=0.3)
                
                value_text = f'Slope = {linefit_odr[0]: .2f}'
                ax.text(0.1, 0.05, value_text, c=fit_color, fontsize=args.fontsize / args.fontfactor, ha='left', va='bottom', transform=ax.transAxes)
            
            # ----------annotating plot----------------------------------
            ax = annotate_axes(ax, f'{label_dict[xcol]} ({unit_dict[xcol]})', f'{label_dict[ycol]} ({unit_dict[ycol]})', 
                               xlim=[vmin_dict[xcol], vmax_dict[xcol]], ylim=[vmin_dict[ycol], vmax_dict[ycol]], args=args, 
                               hide_xaxis=i < len(tmix_cols) - 1, hide_yaxis=j > 0)
            ax.set_yscale('log')

    # -----single shared colorbar on the right-------
    if colorcol is not None:
        cbar_ax = fig.add_axes([0.855, 0.10, 0.015, 0.88])
        cbar = fig.colorbar(p, cax=cbar_ax)
        cbar.set_label(label_dict[colorcol], fontsize=args.fontsize)
        cbar.ax.tick_params(labelsize=args.fontsize)

    # ----------save figure---------------
    colortext = f'_colorby_{colorcol}' if colorcol is not None else ''
    figname = f'all_tmix_Z_{args.Zdiag}{tie_vdisp_text}{tie_doublet_text}{snr_cut_text}{colortext}.png'
    save_fig(fig, args.fig_dir, figname, args)

    return fig

# --------------------------------------------------------------------------------------------------------------------
def plot_tmix_gamma_space(df, args, xcol='sigma_sfr', ycol='logZ_logSFR_slope', gammas=[1.0, 1.5, 2.0], a=1.2, cmap='viridis'):
    '''
    Visualizes the analytic t_mix parameter space (Slope S vs. Sigma_SFR) 
    color-shaded by the implied mixing timescale t_mix for different values of 
    inflow scaling index gamma, with observed galaxy data overlaid.
    '''
    # ------setting up figure-----------    
    args.fontsize = 10
    fig, axes = plt.subplots(1, len(gammas), figsize=(12, 4), sharey=True)
    fig.subplots_adjust(left=0.05, right=0.93, bottom=0.12, top=0.9, wspace=0.02)
    cbar_ax = fig.add_axes([0.94, 0.15, 0.01, 0.7])

    # ---define grid bounds based on data range------
    sfr_min = max(0.5, df[xcol].min() * 0.7)
    sfr_max = df[xcol].max() * 1.15
    slope_min = min(-4.0, df[ycol].min() * 1.1)
    slope_max = max(4.0, df[ycol].max() * 1.1)
    
    sigma_grid = np.linspace(sfr_min, sfr_max, 250)
    slope_grid = np.linspace(slope_min, slope_max, 250)
    SIG, SLOPE = np.meshgrid(sigma_grid, slope_grid)
    
    gamma_labels = {
        1.0: r"$\gamma = 1.0$ (Uniform Inflow, $a \propto \Sigma_{\rm SFR}^0$)",
        1.5: r"$\gamma = 1.5$ (Moderate Burst, $a \propto \Sigma_{\rm SFR}^{0.5}$)",
        2.0: r"$\gamma = 2.0$ (Strong Burst, $a \propto \Sigma_{\rm SFR}^{1.0}$)"
    }

    cbar_mappable = None

    for idx, (ax, gamma) in enumerate(zip(axes, gammas)):
        # -----compute local depletion timescale t_dep [Myr]-------
        t_dep = B / (SIG ** beta)
        
        # -----compute ratio epsilon = t_mix / t_dep------
        #num = SLOPE
        #denom = beta - a * (gamma - 1) + SLOPE * (1 - a)
        num = SLOPE - beta
        a_local = a * ((SIG / sigma_sfr_0) ** (gamma - 1.0))
        denom = SLOPE * (1.0 - a_local) - a_local * (gamma - 1.0)
        eps = num / denom
        t_mix = eps * t_dep
        
        # --------filter for physically valid steady-state regime (t_mix > 0 and Z > 0)------
        valid_mask = (eps > 0) & (1 - (1 - a_local) * eps > 0) & (t_mix < 5000)
        t_mix_masked = np.where(valid_mask, t_mix, np.nan)
        
        # -----filled contours of log10(t_mix in Myr)------
        log_tmix = np.log10(t_mix_masked)
        levels = np.linspace(1.5, 3.5, 40) # 30 Myr to ~3000 Myr
        cf = ax.contourf(SIG, SLOPE, log_tmix, levels=levels, cmap=cmap, extend='both')
        if idx == len(gammas) - 1:
            cbar_mappable = cf
            
        # -----overlay contour lines for standard t_mix benchmarks---------
        cs = ax.contour(SIG, SLOPE, t_mix_masked, levels=[50, 100, 200, 500, 1000], colors='white', linewidths=1.2, linestyles='--')
        ax.clabel(cs, inline=True, fontsize=args.fontsize / args.fontfactor, fmt='%d Myr', colors='white')
                
        # ------plot observed data-------
        pos_mask = df[ycol] >= 0
        neg_mask = df[ycol] < 0

        ax.scatter(df.loc[pos_mask, xcol], df.loc[pos_mask, ycol], c='cyan', edgecolors='k', s=70, zorder=6, label=r'Observed ($S \geq 0$)')        
        ax.scatter(df.loc[neg_mask, xcol], df.loc[neg_mask, ycol], c='cornflowerblue', edgecolors='k', s=70, zorder=6, label=r'Observed ($S < 0$)')
        if ycol + '_u' in df:
            ax.errorbar(df[xcol], df[ycol], yerr=df[ycol + '_u'], ecolor='grey', capsize=0, lw=0.5, zorder=4, fmt='none')
        
        # -----annotate galaxy IDs------
        if idx == 0:
            for _, row in df.iterrows():
                ax.annotate(f"{int(row['id'])}", (row[xcol], row[ycol]), textcoords="offset points", xytext=(4, 4), 
                            fontsize=args.fontsize / args.fontfactor, color='w', weight='bold', path_effects=[path_effects.withStroke(linewidth=1.5, foreground='black')])
            
        # -----title and formatting------
        ax.axhline(0, color='white', linestyle=':', alpha=0.8, linewidth=1.2)
        title_str = gamma_labels.get(gamma, f"$\gamma = {gamma}$")
        ax.set_title(title_str, fontsize=args.fontsize, fontweight='bold', pad=10)
        ax.set_xlabel(r"$\Sigma_{\rm SFR}\ [M_\odot\ {\rm yr}^{-1}\ {\rm kpc}^{-2}]$", fontsize=args.fontsize)
        if idx == 0:
            ax.set_ylabel(r"Slope $S = d\log Z / d\log \Sigma_{\rm SFR}$", fontsize=args.fontsize)
            ax.legend(loc='best', fontsize=args.fontsize / args.fontfactor, framealpha=0.8)
            
        ax.set_ylim(slope_min, slope_max)
        ax.set_xlim(sfr_min, sfr_max)
        ax.grid(True, linestyle='--', alpha=0.2, color='gray')

    # -----add colorbar--------
    cbar = fig.colorbar(cbar_mappable, cax=cbar_ax)
    cbar.set_label(r"$\log_{10}(t_{\rm mix}\ [{\rm Myr}])$", fontsize=args.fontsize)
    
    cbar_ticks = [1.5, 2.0, 2.5, 3.0]
    cbar.set_ticks(cbar_ticks)
    #cbar.set_ticklabels(['30 Myr', '100 Myr', '316 Myr', '1 Gyr', '3.16 Gyr'])

    # ----------save figure---------------
    figname = f'tmix_gamma_space_{args.Zdiag}{tie_vdisp_text}{tie_doublet_text}{snr_cut_text}.png'
    save_fig(fig, args.fig_dir, figname, args)

    return fig

# --------------------------------------------------------------------------------------------------------------------
def plot_tmix_accretion_space(df, args, ycol='logZ_logSFR_slope', gammas=[1.0, 1.5, 2.0], cmap_tmix='viridis', cmap_mass='plasma'):
    '''
    Plots the parameter space of Slope S vs. Accretion Fraction a0, 
    color-shaded by t_mix for three values of gamma. 
    Overlays observed galaxy horizontal slope lines color-coded by stellar mass.
    '''
    # ------setting up figure-----------    
    args.fontsize = 10
    fig, axes = plt.subplots(1, len(gammas), figsize=(12, 4), sharey=True)
    fig.subplots_adjust(left=0.05, right=0.86, bottom=0.12, top=0.9, wspace=0.02)
    cbar1_ax = fig.add_axes([0.87, 0.15, 0.01, 0.7])
    cbar2_ax = fig.add_axes([0.93, 0.15, 0.01, 0.7])
    
    # ----grid definition: Accretion Fraction (a0) vs Slope (S)------
    slope_min = min(-4.0, df[ycol].min() * 1.1)
    slope_max = max(4.0, df[ycol].max() * 1.1)
    a_min, a_max = 0, 3
    a_grid = np.linspace(a_min, a_max, 250)
    slope_grid = np.linspace(slope_min, slope_max, 250)
    A_GRID, SLOPE = np.meshgrid(a_grid, slope_grid)
    
    # -----representative sample depletion timescale (using mean Sigma_SFR ~ 11.5 Msun/yr/kpc^2)------
    mean_sfr = df['sigma_sfr'].mean()
    t_dep_ref = B / (mean_sfr ** beta)  # ~110 Myr
    
    gamma_labels = {
        1.0: r"$\gamma = 1.0$ (Uniform Inflow)",
        1.5: r"$\gamma = 1.5$ (Moderate Burst Inflow)",
        2.0: r"$\gamma = 2.0$ (Strong Burst Inflow)"
    }

    cbar_tmix_mappable = None
    sc_mass_mappable = None

    for idx, (ax, gamma) in enumerate(zip(axes, gammas)):
        # ---compute epsilon = t_mix / t_dep-------
        #num = SLOPE
        #denom = beta - A_GRID * (gamma - 1) + SLOPE * (1 - A_GRID)
        num = SLOPE - beta
        a_local = A_GRID * ((mean_sfr / sigma_sfr_0) ** (gamma - 1.0))
        denom = SLOPE * (1.0 - a_local) - a_local * (gamma - 1.0)
        eps = num / denom
        t_mix = eps * t_dep_ref
        
        # ---mask unphysical steady-state regions (t_mix <= 0 or Z <= 0)-------
        valid_mask = (eps > 0) & (1 - (1 - a_local) * eps > 0) & (t_mix < 5000)
        t_mix_masked = np.where(valid_mask, t_mix, np.nan)
        
        # ----contour map of log10(t_mix)--------
        log_tmix = np.log10(t_mix_masked)
        levels = np.linspace(1.5, 3.5, 40)
        cf = ax.contourf(A_GRID, SLOPE, log_tmix, levels=levels, cmap=cmap_tmix, extend='both')
        if idx == len(gammas) - 1:
            cbar_tmix_mappable = cf
            
        # ---iso-mixing timescale lines (in Myr)-------
        cs = ax.contour(A_GRID, SLOPE, t_mix_masked, levels=[50, 100, 200, 500, 1000], colors='white', linewidths=1.2, linestyles='--')
        ax.clabel(cs, inline=True, fontsize=8, fmt='%d Myr', colors='white')
            
        # --overlay observed galaxy slopes color-coded by Stellar Mass (log_mass)-----
        norm_mass = plt.Normalize(df['log_mass'].min(), df['log_mass'].max())
        sm = plt.cm.ScalarMappable(cmap=cmap_mass, norm=norm_mass)
        sc_mass_mappable = sm
        
        for _, row in df.iterrows():
            line_color = sm.to_rgba(row['log_mass'])
            # Draw horizontal line across a0 range representing the galaxy slope
            ax.axhline(row[ycol], color=line_color, alpha=0.7, linewidth=1.5)
            
            # -------Label galaxy ID near left axis-----
            if idx == 0:
                ax.annotate(f"ID {int(row['id'])}", 
                            (0.05, row[ycol]), 
                            xytext=(3, 2),
                            textcoords="offset points",
                            fontsize=args.fontsize/args.fontfactor, 
                            color='white', 
                            weight='bold',
                            path_effects=[path_effects.withStroke(linewidth=1.5, foreground='black')])

        # ---title & formatting--------
        ax.axhline(0, color='white', linestyle=':', alpha=0.8, linewidth=1.2)
        ax.set_title(gamma_labels.get(gamma, f"$\gamma = {gamma}$"), fontsize=args.fontsize, fontweight='bold', pad=10)
        ax.set_xlabel(r"Accretion Fraction $a_0 = \mathcal{I}_0 / \Sigma_0$", fontsize=args.fontsize)
        if idx == 0:
            ax.set_ylabel(r"Slope $S = d\log Z / d\log \Sigma_{\rm SFR}$", fontsize=args.fontsize)
            
        ax.set_ylim(slope_min, slope_max)
        ax.set_xlim(a_min, a_max)
        ax.grid(True, linestyle='--', alpha=0.2, color='gray')

    # -----colorbar 1: Mixing Timescale (t_mix)-------
    cbar1 = fig.colorbar(cbar_tmix_mappable, cax=cbar1_ax)
    cbar1.set_label(r"Implied $\log_{10}(t_{\rm mix}\ [{\rm Myr}])$", fontsize=args.fontsize)
    cbar1.set_ticks([1.5, 2.0, 2.5, 3.0, 3.5])

    # ----colorbar 2: Stellar Mass (log_mass)-----
    cbar2 = fig.colorbar(sc_mass_mappable, cax=cbar2_ax)
    cbar2.set_label(r"Stellar Mass $\log_{10}(M_* / M_\odot)$", fontsize=args.fontsize)

    # ----------save figure---------------
    figname = f'tmix_accr_space_{args.Zdiag}{tie_vdisp_text}{tie_doublet_text}{snr_cut_text}.png'
    save_fig(fig, args.fig_dir, figname, args)

    return fig

# --------------------------------------------------------------------------------------------------------------------
def plot_tmix_parameter_space(df, args, xcol='sigma_sfr', ycol='logZ_logSFR_slope', colorcol='log_mass', gammas=[1.0, 1.5, 2.0], a_arr=[0.1, 0.5, 1.0], cmap_tmix='plasma', cmap_mass='viridis'):
    '''
    Visualizes the analytic t_mix parameter space (Slope S vs. Sigma_SFR) 
    color-shaded by the implied mixing timescale t_mix for different values of 
    inflow scaling index gamma, and accretion fraction a0, with observed galaxy data overlaid.
    '''
    # ------setting up figure-----------    
    args.fontsize = 10
    nrow, ncol = len(a_arr), len(gammas)
    fig, axes = plt.subplots(nrow, ncol, figsize=(4 * ncol, 2.5 * nrow), sharey=True, sharex=True)
    fig.subplots_adjust(left=0.05, right=0.86, bottom=0.08, top=0.98, wspace=0.02, hspace=0.02)
    cbar1_ax = fig.add_axes([0.87, 0.1, 0.01, 0.8])
    cbar2_ax = fig.add_axes([0.93, 0.1, 0.01, 0.8])

    # ---define grid bounds based on data range------
    sfr_min = df[xcol].min()
    sfr_max = df[xcol].max() * 1.15
    slope_min = min(-8.0, df[ycol].min() * 1.1)
    slope_max = max(8.0, df[ycol].max() * 1.1)
    
    sigma_grid = np.linspace(sfr_min, sfr_max, 250)
    slope_grid = np.linspace(slope_min, slope_max, 250)
    SIG, SLOPE = np.meshgrid(sigma_grid, slope_grid)
    
    gamma_labels = {
        1.0: r"$\gamma = 1.0$ (Uniform Inflow, $a \propto \Sigma_{\rm SFR}^0$)",
        1.5: r"$\gamma = 1.5$ (Moderate Burst, $a \propto \Sigma_{\rm SFR}^{0.5}$)",
        2.0: r"$\gamma = 2.0$ (Strong Burst, $a \propto \Sigma_{\rm SFR}^{1.0}$)"
    }

    cbar_tmix_mappable = None
    cbar_mass_mappable = None

    for row_id, a in zip(range(nrow), a_arr):
        for col_id, gamma in zip(range(ncol), gammas):
            ax = axes[row_id][col_id]
        
            # -----compute local depletion timescale t_dep [Myr]-------
            t_dep = B / (SIG ** beta) # in Myr
            
            # -----compute ratio epsilon = t_mix / t_dep------
            #num = SLOPE
            #denom = beta - a * (gamma - 1) + SLOPE * (1 - a)
            num = SLOPE - beta
            a_local = a * ((SIG / sigma_sfr_0) ** (gamma - 1.0))
            denom = SLOPE * (1.0 - a_local) - a_local * (gamma - 1.0)
            eps = num / denom
            t_mix = eps * t_dep # in Myr
            
            # --------filter for physically valid steady-state regime (t_mix > 0 and Z > 0)------
            valid_mask = (eps > 0) & (1 - (1 - a_local) * eps > 0)
            t_mix_masked = np.where(valid_mask, t_mix, np.nan)
            
            # -----filled contours of log10(t_mix in Myr)------
            log_tmix = np.log10(t_mix_masked)
            levels = np.linspace(1.5, 3.5, 40) # 30 Myr to ~3000 Myr
            cf = ax.contourf(SIG, SLOPE, log_tmix, levels=levels, cmap=cmap_tmix, extend='both')
            if row_id == nrow - 1:
                cbar_tmix_mappable = cf
                
            # -----overlay contour lines for standard t_mix benchmarks---------
            cs = ax.contour(SIG, SLOPE, t_mix_masked, levels=[50, 100, 200, 500, 1000], colors='white', linewidths=1.2, linestyles='--')
            ax.clabel(cs, inline=True, fontsize=args.fontsize / args.fontfactor, fmt='%d Myr', colors='white')
                    
            # ------plot observed data-------
            pos_mask = df[ycol] >= 0
            neg_mask = df[ycol] < 0

            cm1 = ax.scatter(df.loc[pos_mask, xcol], df.loc[pos_mask, ycol], c=df.loc[pos_mask, colorcol], cmap=cmap_mass, vmin=9, vmax=11, edgecolors='k', s=70, zorder=6)        
            cm2 = ax.scatter(df.loc[neg_mask, xcol], df.loc[neg_mask, ycol], c=df.loc[neg_mask, colorcol],  cmap=cmap_mass, vmin=9, vmax=11, edgecolors='k', s=70, zorder=6)
            if ycol + '_u' in df:
                ax.errorbar(df[xcol], df[ycol], yerr=df[ycol + '_u'], ecolor='grey', capsize=0, lw=0.5, zorder=4, fmt='none')

            if row_id == nrow - 1:
                cbar_mass_mappable = cm1

            # -----annotate galaxy IDs------
            if False: #row_id == 0 and col_id == 0:
                for _, row in df.iterrows():
                    ax.annotate(f"{int(row['id'])}", (row[xcol], row[ycol]), textcoords="offset points", xytext=(4, 4), 
                                fontsize=args.fontsize / args.fontfactor, color='w', weight='bold', path_effects=[path_effects.withStroke(linewidth=1.5, foreground='black')])
                
            # -----title and formatting------
            ax.axhline(0, color='white', linestyle=':', alpha=0.8, linewidth=1.2)
            #title_str = gamma_labels.get(gamma, f"$\gamma = {gamma}$")
            #ax.set_title(title_str, fontsize=args.fontsize, fontweight='bold', pad=10)
            ax = annotate_axes(ax, r"$\Sigma_{\rm SFR}\ [M_\odot\ {\rm yr}^{-1}\ {\rm kpc}^{-2}]$", r"$d\log Z / d\log \Sigma_{\rm SFR}$", 
                            xlim=[sfr_min, sfr_max], ylim=[slope_min, slope_max], args=args, label=rf'$\gamma$ = {gamma:.1f}' + '\n' + rf'$a_0$ = {a:.1f}', 
                            hide_xaxis=row_id < nrow - 1, hide_yaxis=col_id > 0, hide_cbar=True, bbox=True)            
            ax.grid(True, linestyle='--', alpha=0.2, color='gray')

    # -----colorbar 1: Mixing Timescale (t_mix)-------
    cbar1 = fig.colorbar(cbar_tmix_mappable, cax=cbar1_ax)
    cbar1.set_label(r"Implied $\log_{10}(t_{\rm mix}\ [{\rm Myr}])$", fontsize=args.fontsize)
    cbar1.set_ticks([1.5, 2.0, 2.5, 3.0, 3.5])

    # ----colorbar 2: Stellar Mass (log_mass)-----
    cbar2 = fig.colorbar(cbar_mass_mappable, cax=cbar2_ax)
    cbar2.set_label(r"Stellar Mass $\log_{10}(M_* / M_\odot)$", fontsize=args.fontsize)

    # ----------save figure---------------
    figname = f'tmix_param_space_{args.Zdiag}{tie_vdisp_text}{tie_doublet_text}{snr_cut_text}.png'
    save_fig(fig, args.fig_dir, figname, args)

    return fig

# --------------------------------------------------------------------------------------------------------------------
def estimate_gamma_and_a0(
    df: pd.DataFrame,
    sigma_ref: float = 30.0,
    gamma_slope: float = 0.6,
    gamma_min: float = 1.0,
    gamma_max: float = 2.5,
    a0_ms_base: float = 1.0,
    a0_ms_alpha: float = 0.8,
    f_baryon: float = 0.16,
    t_repl_myr: float = 200.0,
) -> pd.DataFrame:
    """
    Estimate inflow burstiness index (gamma) and three accretion-to-SFR ratios (a0):
      1) a0_delta_ms : from offset relative to the star-forming main sequence
      2) a0_halo     : from halo accretion scaling (M_star -> M_halo -> Mdot_baryon / SFR)
      3) a0_ks_gas   : from inverting the Kennicutt-Schmidt relation for gas surface density
    """
    out = df.copy()

    # 1. Estimate gamma from velocity dispersion (prefer sigma0, fallback to vdisp_mean)
    if "sigma0" in out.columns:
        vdisp = (
            out["sigma0"].fillna(out["vdisp_mean"])
            if "vdisp_mean" in out.columns
            else out["sigma0"]
        )
    elif "vdisp_mean" in out.columns:
        vdisp = out["vdisp_mean"]
    else:
        raise ValueError("DataFrame must contain 'sigma0' or 'vdisp_mean'.")

    excess_turb = np.clip((vdisp - sigma_ref) / sigma_ref, 0.0, None)
    out["gamma_est"] = np.clip(1.0 + gamma_slope * excess_turb, gamma_min, gamma_max)

    # Consistent SFR and log_sfr
    if "sfr" in out.columns:
        sfr = out["sfr"].astype(float)
    elif "log_sfr" in out.columns:
        sfr = 10.0 ** out["log_sfr"].astype(float)
    else:
        raise ValueError("DataFrame must contain 'sfr' or 'log_sfr'.")

    if "log_sfr" in out.columns:
        log_sfr = out["log_sfr"].astype(float)
    else:
        log_sfr = np.log10(np.clip(sfr, 1e-12, None))

    z = out["redshift"].astype(float)
    log_mstar = out["log_mass"].astype(float)

    # 2a. a0 from Star-Forming Main Sequence offset (z ~ 1-2 approximation)
    sfms_func = get_SFMS_Popesso23(np.min(out['log_mass']), np.max(out['log_mass']), np.median(out['redshift']))

    log_sfr_ms = sfms_func(log_mstar)
    delta_ms = log_sfr - log_sfr_ms
    out["a0_delta_ms"] = a0_ms_base * (10.0 ** (a0_ms_alpha * delta_ms))

    # 2b. a0 from Halo Mass accretion rate
    log_mhalo = 12.0 + 0.65 * (log_mstar - 10.3) - 0.25 * (z - 1.2)
    mhalo = 10.0 ** log_mhalo
    mdot_halo = 46.1 * ((mhalo / 1e12) ** 1.1) * (((1.0 + z) / 2.2) ** 2.2)
    mdot_baryon_in = f_baryon * mdot_halo
    out["a0_halo"] = mdot_baryon_in / np.clip(sfr, 1e-8, None)

    # 2c. a0 from inverting KS law: Sigma_SFR [Msun/yr/kpc^2] = ks_A * (Sigma_g [Msun/pc^2])^ks_alpha
    sigma_sfr = np.clip(out["sigma_sfr"].astype(float), 1e-8, None)
    sigma_g_kpc2_myr = B * (sigma_sfr ** (1 / alpha))
    out["a0_ks_gas"] = (sigma_g_kpc2_myr / t_repl_myr) / sigma_sfr

    return out

# --------------------------------------------------------------------------------------------------------------------
def compute_tmix_from_accretion(
    df: pd.DataFrame,
    a0_col: str = "a0_delta_ms",
    gamma_col: str = "gamma_est",
    slope_col: str = "logZ_logSFR_slope",
    slope_err_col: str = "logZ_logSFR_slope_u",
    sfr_surf_col: str = "sigma_sfr",
    out_col: str = '',
    propagate_err: bool = True,
) -> pd.DataFrame:
    """
    Compute effective metal-mixing timescale t_mix [Myr] (and optional uncertainty)
    using a chosen a0 column and gamma column.
    """
    out = df.copy()

    for col in (a0_col, gamma_col, slope_col, sfr_surf_col):
        if col not in out.columns:
            raise ValueError(f"Column '{col}' not found in DataFrame.")

    S = out[slope_col].to_numpy(dtype=float)
    a0 = out[a0_col].to_numpy(dtype=float)
    gamma = out[gamma_col].to_numpy(dtype=float)
    sigma_sfr = np.clip(out[sfr_surf_col].to_numpy(dtype=float), 1e-8, None)

    t_dep_myr = B / (sigma_sfr ** beta) # t_dep = Sigma_g / Sigma_SFR; in Myr (because of the unit conversion in KSR of Sigma_g from Msun/pc^2 to Msun/kpc^2)
    #num = S
    #denom = beta - a0 * (gamma - 1.0) + S * (1.0 - a0)
    num = S - beta
    a_local = a0 * ((sigma_sfr / sigma_sfr_0) ** (gamma - 1.0))
    denom = S * (1.0 - a_local) - a_local * (gamma - 1.0)
    eps = num / denom
    t_mix = eps * t_dep_myr

    # Physical steady-state conditions: t_mix > 0 and equilibrium Z > 0
    z_denom = 1.0 - (1.0 - a_local) * eps
    valid = (eps > 0.0) & (z_denom > 0.0)

    col_name = f"t_mix_{a0_col}" if out_col == '' else out_col
    out[col_name] = np.where(valid, t_mix, np.nan)

    if propagate_err:
        # ------propagating slope uncertainty deterministically with unumpy (only S carries an error here)------
        # missing / non-finite slope errors give NaN t_mix errors rather than being silently treated as zero
        if slope_err_col in out.columns:
            dS = out[slope_err_col].to_numpy(dtype=float)
        else:
            print(f'WARNING: {slope_err_col} not found in dataframe; {col_name}_u will be NaN')
            dS = np.full(len(out), np.nan, dtype=float)

        S_u = unp.uarray(S, dS)
        denom_u = S_u * (1.0 - a_local) - a_local * (gamma - 1.0)
        eps_u = (S_u - beta) / denom_u
        t_mix_u = eps_u * t_dep_myr
        out[f"{col_name}_u"] = np.where(valid, unp.std_devs(t_mix_u), np.nan)

    return out

# --------------------------------------------------------------------------------------------------------------------
def compute_tmix_from_foggie_fits(
    df: pd.DataFrame,
    fit_df_name: str,
    mass_col: str = 'log_mass',
    slope_col: str = 'logZ_logSFR_slope',
    slope_err_col: str = 'logZ_logSFR_slope_u',
    sfr_surf_col: str = 'sigma_sfr',
    out_col: str = '',
    propagate_err: bool = True,
) -> pd.DataFrame:
    '''
    Compute effective metal-mixing timescale t_mix [Myr] (and optional uncertainty)
    for each galaxy by matching its stellar mass to mass-binned FOGGIE accretion fits
    (a0, a0_err, gamma, gamma_err, sigma_0) stored in fit_df.
    '''
    out = df.copy()

    for col in (mass_col, slope_col, sfr_surf_col):
        if col not in out.columns:
            raise ValueError(f"Column '{col}' not found in DataFrame.")

    fitted_parms = pd.read_csv(fit_df_name)

    # Keep only bins with valid fitted parameters and determine bin edges from columns
    fitted_parms = fitted_parms.dropna(subset=['log_mass_min', 'log_mass_max', 'a0', 'gamma']).sort_values('log_mass_min').reset_index(drop=True)
    if len(fitted_parms) == 0:
        raise ValueError("No valid mass-bin fitted_parms found in fit_df.")

    # Build monotonic bin edges from log_mass_min / log_mass_max
    bin_edges = list(fitted_parms['log_mass_min'].to_numpy(dtype=float))
    last_max = float(fitted_parms['log_mass_max'].iloc[-1])
    if last_max > bin_edges[-1]:
        bin_edges.append(last_max)
    bin_edges = np.array(bin_edges, dtype=float)

    # Assign each galaxy to its mass bin index
    bin_idx = pd.cut(out[mass_col], bins=bin_edges, labels=False, include_lowest=True)
    in_bin = pd.notna(bin_idx).to_numpy()

    # Map bin-level fit parameters onto each galaxy row
    n_rows = len(out)
    a0_arr = np.full(n_rows, np.nan, dtype=float)
    a0_err_arr = np.full(n_rows, 0.0, dtype=float)
    gamma_arr = np.full(n_rows, np.nan, dtype=float)
    gamma_err_arr = np.full(n_rows, 0.0, dtype=float)
    sigma0_arr = np.full(n_rows, float(sigma_sfr_0), dtype=float)
    matched_bin_arr = np.full(n_rows, np.nan, dtype=float)

    for idx, row in fitted_parms.iterrows():
        m_mask = (bin_idx == idx) & in_bin
        a0_arr[m_mask] = float(row['a0'])
        a0_err_arr[m_mask] = float(row['a0_err']) if 'a0_err' in row and pd.notna(row['a0_err']) else 0.0
        gamma_arr[m_mask] = float(row['gamma'])
        gamma_err_arr[m_mask] = float(row['gamma_err']) if 'gamma_err' in row and pd.notna(row['gamma_err']) else 0.0
        if 'sigma_0' in row and pd.notna(row['sigma_0']):
            sigma0_arr[m_mask] = float(row['sigma_0'])
        matched_bin_arr[m_mask] = idx

    S = out[slope_col].to_numpy(dtype=float)
    sigma_sfr = np.clip(out[sfr_surf_col].to_numpy(dtype=float), 1e-8, None)
    t_dep_myr = B / (sigma_sfr ** beta)

    # Nominal arrays for physical validity masking
    a_local_nom = a0_arr * ((sigma_sfr / sigma0_arr) ** (gamma_arr - 1.0))
    denom_nom = S * (1.0 - a_local_nom) - a_local_nom * (gamma_arr - 1.0)
    eps_nom = (S - beta) / denom_nom
    z_denom_nom = 1.0 - (1.0 - a_local_nom) * eps_nom
    valid = in_bin & np.isfinite(a0_arr) & np.isfinite(gamma_arr) & (eps_nom > 0.0) #& (z_denom_nom > 0.0)

    col_name = 't_mix_foggie' if out_col == '' else out_col
    out['foggie_mass_bin'] = matched_bin_arr

    if propagate_err:
        # missing / non-finite slope errors give NaN t_mix errors rather than being silently treated as zero
        if slope_err_col in out.columns:
            dS = out[slope_err_col].to_numpy(dtype=float)
        else:
            print(f'WARNING: {slope_err_col} not found in dataframe; {col_name}_u will be NaN')
            dS = np.full(n_rows, np.nan, dtype=float)

        S_u = unp.uarray(S, dS)
        a0_u = unp.uarray(a0_arr, a0_err_arr)
        gamma_u = unp.uarray(gamma_arr, gamma_err_arr)

        a_local_u = a0_u * ((sigma_sfr / sigma0_arr) ** (gamma_u - 1.0))
        denom_u = S_u * (1.0 - a_local_u) - a_local_u * (gamma_u - 1.0)
        eps_u = (S_u - beta) / denom_u
        t_mix_u = eps_u * t_dep_myr

        out[col_name] = np.where(valid, unp.nominal_values(t_mix_u), np.nan)
        out[f'{col_name}_u'] = np.where(valid, unp.std_devs(t_mix_u), np.nan)
    else:
        t_mix = eps_nom * t_dep_myr
        out[col_name] = np.where(valid, t_mix, np.nan)

    return out

# ------defining constants------
A = 2.5e-4 # from Kennicutt1998
alpha = 1.5 # from Kennicutt and De Los Reyes 2021
beta = 1 - (1/alpha)
B = 1. / (A ** (1 / alpha)) # in Myr
sigma_sfr_0 = 1.

# -----label and limit dicts------------
label_dict = {'redshift':'Redshift', 'log_mass':'Log stellar mass', 'log_sfr':'Log SFR', 'Zgrad_kpc':r'$\nabla_r$Z', 'Zgrad_re':r'$\nabla_r$Z', 'logZ_logSFR_slope':r'$\nabla_r$Z - $\Sigma_{\rm SFR}$ slope', 'vdisp_mean':r'Mean $\sigma_{\rm disp}$', 'vdisp_50':r'Median $\sigma_{\rm disp}$', 't_mix':r'$t_{\rm mix}$', 't_mix_ms':r'$t_{\rm mix,MS}$', 't_mix_halo':r'$t_{\rm mix,halo}$', 't_mix_ks':r'$t_{\rm mix,KS}$', 't_mix_foggie':r'$t_{\rm mix,FOGGIE}$', 'sigma0':r'Juan $\sigma_{\rm disp}$'}
unit_dict = {'redshift':'', 'log_mass':r'M$_{\odot}$', 'log_sfr':r'M$_{\odot}$/yr', 'Zgrad_kpc':'dex/kpc', 'Zgrad_re':r'dex/r$_e$', 'logZ_logSFR_slope':'', 'vdisp_mean':'km/s', 'vdisp_50':'km/s', 't_mix':'Myr', 'sigma0':'km/s', 't_mix_ms':'Myr', 't_mix_halo':'Myr', 't_mix_ks':'Myr', 't_mix_foggie':'Myr'}

# for Zdiag = 'NB'
# vmin_dict = {'redshift':0.9, 'log_mass':8.0, 'log_sfr':-4.0, 'Zgrad_kpc':-2, 'Zgrad_re':-2, 'logZ_logSFR_slope':-100, 'vdisp_mean':50, 'vdisp_50':50, 't_mix':-300, 'sigma0':None, 't_mix_ms':None, 't_mix_halo':None, 't_mix_ks':None, 't_mix_foggie':None}
# vmax_dict = {'redshift':1.9, 'log_mass':11.0, 'log_sfr':1.0, 'Zgrad_kpc':2, 'Zgrad_re':2, 'logZ_logSFR_slope':100, 'vdisp_mean':150, 'vdisp_50':150, 't_mix':1000, 'sigma0':None, 't_mix_ms':None, 't_mix_halo':None, 't_mix_ks':None, 't_mix_foggie':None}

vmin_dict = {'redshift':0.9, 'log_mass':8.0, 'log_sfr':-4.0, 'Zgrad_kpc':-2, 'Zgrad_re':-2, 'logZ_logSFR_slope':-100, 'vdisp_mean':50, 'vdisp_50':50, 't_mix':-300, 'sigma0':None, 't_mix_ms':10, 't_mix_halo':10, 't_mix_ks':10, 't_mix_foggie':10}
vmax_dict = {'redshift':1.9, 'log_mass':11.0, 'log_sfr':1.0, 'Zgrad_kpc':2, 'Zgrad_re':2, 'logZ_logSFR_slope':100, 'vdisp_mean':150, 'vdisp_50':150, 't_mix':1000, 'sigma0':None, 't_mix_ms':1000, 't_mix_halo':2000, 't_mix_ks':2000, 't_mix_foggie':4000}

# for Zdiag = 'R3'
# vmin_dict = {'redshift':0.9, 'log_mass':8.0, 'log_sfr':-4.0, 'Zgrad_kpc':-2, 'Zgrad_re':-2, 'logZ_logSFR_slope':-0.5, 'vdisp_mean':50, 'vdisp_50':50, 't_mix':-100, 'sigma0':None, 't_mix_ms':None, 't_mix_halo':None, 't_mix_ks':None, 't_mix_foggie':None}
# vmax_dict = {'redshift':1.9, 'log_mass':11.0, 'log_sfr':1.0, 'Zgrad_kpc':2, 'Zgrad_re':2, 'logZ_logSFR_slope':0.7, 'vdisp_mean':150, 'vdisp_50':150, 't_mix':300, 'sigma0':None, 't_mix_ms':None, 't_mix_halo':None, 't_mix_ks':None, 't_mix_foggie':None}

# --------------------------------------------------------------------------------------------------------------------
if __name__ == "__main__":
    args = parse_args()
    if not args.keep: plt.close('all')
    args.fontfactor = 1.2
    args.id_arr = args.id
    
    # -------------setup directories and global variables----------------
    args.fig_dir = args.output_dir / 'plots'
    tie_vdisp_text = '_tie_vdisp' if args.tie_vdisp else ''
    tie_doublet_text = '_tie_doublet' if args.tie_doublets else ''
    snr_cut_text = f'_snr{args.snr_cut}' if args.snr_cut is not None else ''
    Z_SFR_slope_file = args.output_dir / 'catalogs' / f'Z_{args.Zdiag}_SFR_slopes{tie_vdisp_text}{tie_doublet_text}{snr_cut_text}.csv'
    Juan_vdisp_file = args.input_dir / 'v_over_sigma.csv'

    # -----------read dataframe-------------------
    df = pd.read_csv(Z_SFR_slope_file)
    df_juan = pd.read_csv(Juan_vdisp_file)
    df = df.merge(df_juan[['gal_id', 'sigma0', 'sigma0_errm']], left_on='id', right_on='gal_id', how='inner')
    df = df.rename(columns={'sigma0_errm': 'sigma0_u'})

    # -----------curtail dataframe-------------------
    def_omit_ids = [12071, 11944, 11843, 10863, 9527, 9337, 7561, ]
    maybe_omit_ids = [29470, 11225, 8512, 4391, 2145, ]
    omit_ids = [8576] #def_omit_ids + maybe_omit_ids
    df = df[~df['id'].isin(omit_ids)]
    
    df['logZ_logSFR_slope_snr'] = np.abs(df['logZ_logSFR_slope']) / df['logZ_logSFR_slope_u']
    #df = df[df['logZ_logSFR_slope_snr'] > 3]

    # -------compute estimated quantities---------
    df = estimate_gamma_and_a0(df)

    # Compute t_mix for each a0 prescription
    df = compute_tmix_from_accretion(df, a0_col="a0_delta_ms", out_col="t_mix_ms")
    df = compute_tmix_from_accretion(df, a0_col="a0_halo", out_col="t_mix_halo")
    df = compute_tmix_from_accretion(df, a0_col="a0_ks_gas", out_col="t_mix_ks")
    df = compute_tmix_from_foggie_fits(df, out_col='t_mix_foggie', fit_df_name='/Users/acharyya/Library/CloudStorage/GoogleDrive-ayan.acharyya@inaf.it/My Drive/FOGGIE_CRAFT/Oct7/data/sfra_fits_sigma_sfr_vs_sigma_accr_rate_shell.csv')

    # ---------make plots----------------
    #fig_tmix_vdisp = plot_tmix_vdisp(df, args, cmap='plasma')
    #fig_tmix_gspace = plot_tmix_gamma_space(df, args, xcol='sigma_sfr', ycol='logZ_logSFR_slope', gammas=[1.0, 1.5, 2.0], a=1.2, cmap='plasma')
    #fig_tmix_aspace = plot_tmix_accretion_space(df, args, ycol='logZ_logSFR_slope', gammas=[1.0, 1.5, 2.0], cmap_tmix='viridis', cmap_mass='plasma')
    #fig_tmix_parspace = plot_tmix_parameter_space(df, args, xcol='sigma_sfr', ycol='logZ_logSFR_slope', colorcol='log_mass', gammas=[1.0, 1.5, 2.0], a_arr=[0.1, 0.5, 1.0], cmap_tmix='plasma', cmap_mass='viridis')
    #fig_tmix = plot_new_tmix_estimates(df, args)
    fig_tmix = plot_new_tmix_estimates(df, args, colorcol = 'redshift')

    print(f'Completed in {timedelta(seconds=(datetime.now() - start_time).seconds)}')
