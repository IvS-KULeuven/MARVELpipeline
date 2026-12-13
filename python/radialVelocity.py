import numpy as np
import pandas as pd
from astropy.io import fits
from templateConstruction import TemplateSpectrum
from dopplerVelocityEstimation import doppler_velocity_from_ccf_using_all_traces
from dopplerVelocityEstimation import doppler_velocity_from_lstsq_using_all_traces




class RadialVelocityExtractor:
    """
    Class that computes the radial velocity from the wavelength calibrated 1D optimally extracted spectra
    compared to a pre-computed template spectrum, following Zechmeister et al. (2018, Sect. 2.1):
    a least-squares fit per order/fiber (pixels weighted with their flux uncertainties, outlying pixels rejected,
    only pixels inside the template's wavelength range), combined into a weighted mean over all orders/fibers
    after rejecting deviating ones. See dopplerVelocityEstimation.py.
    """

    def __init__(self, exclude_fibers: list = None, exclude_orders: list = None, clip_kappa: float = 5.0):
        """
        INPUT:
            - exclude_fibers: fibers not to use (the calibration fiber 1 is never used)
            - exclude_orders: orders not to use
            - clip_kappa:     rejection threshold, in robust standard deviations, for outlying pixels and for
                              deviating orders/fibers
        """

        self.exclude_fibers = exclude_fibers
        self.exclude_orders = exclude_orders
        self.clip_kappa = clip_kappa



    def run(self, spectrum_paths: [str], wavelength_paths: [str], template_path: str, output_path_vrad_per_trace: [str],
            output_path_vrad_time_series: str):
        """
        Compute the radial velocity Doppler shifts of the given spectra compared to the given template spectrum.

        INPUT:
            - spectrum_paths:   list of absolute paths to the FITS files with the 1D optimally extracted spectra.
                                Their flux uncertainties (column "spectrum_error") are used if present.
            - wavelength_paths: list of absolute paths to the FITS files with the wavelength points corresponding to
                                each spectrum path.
            - template_path:    absolute path to the FITS file containing the template
            - output_path_vrad_per_trace:   list of paths to FITS files that will contain info on the vrad computed for
                                            each order/fiber separately, one file per spectrum.
            - output_path_vrad_time_series: absolute path to the csv file to which the radial velocities will be written.
                                            An existing file is overwritten. The radial velocities written to this
                                            file are a weighted average over all orders/fibers. If no velocity could
                                            be measured for a spectrum, its vrad and vrad_err are NaN.

        OUTPUT:
            - the output files will be created/modified.
        """

        # Load the template spectrum

        template = TemplateSpectrum.from_saved_template(template_path)

        # Loop over all spectra and compute the vrad compared to template spectrum. Spectra for which this fails
        # keep NaN values.

        global_vrads = np.full(len(spectrum_paths), np.nan)        # Vrad averaged over all orders/fibers, for each spectrum  [m/s]
        global_vrad_errs = np.full(len(spectrum_paths), np.nan)    # corresponding uncertainties                              [m/s]

        for ispectrum, (spectrum_path, wavelength_path) in enumerate(zip(spectrum_paths, wavelength_paths)):

            # First find a crude estimate of the vrad using a cross-correlation function (CCF)

            orders_ccf, fibers_ccf, vrads_per_trace_ccf = doppler_velocity_from_ccf_using_all_traces(
                    spectrum_path, wavelength_path, template, template_is_dict=True,
                    exclude_fibers=self.exclude_fibers, exclude_orders=self.exclude_orders)
            if not np.any(np.isfinite(vrads_per_trace_ccf)):
                print(f"Unable to compute vrad for spectrum {spectrum_path}: no order/fiber in common with the template")
                continue
            initial_guess_vrad = float(np.nanmedian(vrads_per_trace_ccf))

            # Then find a better estimate of the vrad using weighted least-squares (LSTSQ)

            global_vrad, global_vrad_err, orders_lstsq, fibers_lstsq, vrads_per_trace_lstsq, vrads_var_per_trace_lstsq, \
            reduced_chisquares_per_trace, continuum_coefficients_per_trace, is_used =                                \
                doppler_velocity_from_lstsq_using_all_traces(spectrum_path, wavelength_path, template, initial_guess_vrad,
                                                             template_is_dict=True, exclude_fibers=self.exclude_fibers,
                                                             exclude_orders=self.exclude_orders,
                                                             clip_kappa=self.clip_kappa)
            global_vrads[ispectrum] = global_vrad
            global_vrad_errs[ispectrum] = global_vrad_err
            if not np.isfinite(global_vrad):
                print(f"Unable to compute vrad for spectrum {spectrum_path}: the fit failed in all orders/fibers")

            # Both functions loop over the same orders/fibers in the same order; verify explicitly as a sanity check.

            if orders_ccf != orders_lstsq or fibers_ccf != fibers_lstsq:
                raise RuntimeError(f"RadialVelocityExtractor.run(), spectrum {spectrum_path}: the orders/fibers of the "
                                   "CCF and the LSTSQ radial velocity computations differ")

            # Save the per order information to a FITS file

            output_hdu_list = fits.HDUList([fits.PrimaryHDU()])
            table_header = fits.Header()
            table_header['EXTNAME'] = "Radial velocities per order"
            table_header['VRAD'] = (global_vrad, "Weighted mean vrad of the used traces [m/s]")
            table_header['VRADERR'] = (global_vrad_err, "Uncertainty of VRAD [m/s]")
            table_header['CONTVAR'] = ("scaled wavelength", "Continuum polynomial variable, mapped to [-1,1]")
            columnList = [fits.Column(name='order',             format='I', array=np.array(orders_lstsq, dtype=int)),
                          fits.Column(name='fiber',             format='I', array=np.array(fibers_lstsq, dtype=int)),
                          fits.Column(name='vrad_ccf',          format='D', array=np.array(vrads_per_trace_ccf, dtype=float)),
                          fits.Column(name='vrad_lstsq',        format='D', array=np.array(vrads_per_trace_lstsq, dtype=float)),
                          fits.Column(name='vrad_err_lstsq',    format='D', array=np.sqrt(np.array(vrads_var_per_trace_lstsq, dtype=float))),
                          fits.Column(name='reduced_chisquare', format='D', array=np.array(reduced_chisquares_per_trace, dtype=float)),
                          fits.Column(name='used',              format='L', array=np.asarray(is_used, dtype=bool))]

            continuum_coefficients_per_trace = np.array(continuum_coefficients_per_trace)
            for n in range(continuum_coefficients_per_trace.shape[1]):
                columnList.append(fits.Column(name=f"continuum_coef_a{n}", format='D',                     \
                                              array=continuum_coefficients_per_trace[:,n]))

            coldefs = fits.ColDefs(columnList)
            new_table_hdu = fits.BinTableHDU.from_columns(columns=coldefs, header=table_header)
            output_hdu_list.append(new_table_hdu)
            output_hdu_list.writeto(output_path_vrad_per_trace[ispectrum], overwrite=True)


        # Save the global radial velocities (i.e. averaged over all traces) for all spectra to a single CSV file
        # TODO: Extract the time stamp from the FITS file and also write it to the CSV file

        df = pd.DataFrame.from_dict({"vrad": global_vrads, "vrad_err": global_vrad_errs})
        df.to_csv(output_path_vrad_time_series, index=False, header=True, mode='w')
