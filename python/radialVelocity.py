import re
import numpy as np
from numpy.polynomial.chebyshev import Chebyshev, chebfit
from astropy.io import fits
import astropy.units as u
from specutils import Spectrum
from specutils.analysis import correlation




class RadialVelocityExtractor: 
    """
    Class that computes the radial velocity from the wavelength calibrated 1D optimally extracted spectra
    """

    def __init__(self):
        pass



    def run(self, one_dim_optimally_extracted_spectra_paths, template_path, rv_output_path):
        """

        Input:
            - one_dim_optimallly_extracted_spectra_paths: list of absolute paths to the FITS files with the 1D optimally extracted orders
            - template_path:                              absolute path to the FITS file containing the template 
            - rv_output_path:                             absolute path to the csv file that will contain the radial velocities
        """

        pass










def estimate_doppler_velocity(wavelengths, spectrum_obs, spectrum_weights, template, initial_guess_vrad,            \
                              delta_vrad=50.0, polynomial_degree=3):
    """
    Estimate the radial velocity shift between an observed spectrum and a template spectrum.

    For a grid of radial velocities a linear fit
        \chi^2 = \sum{w_i ( y(\lambda_i) - F(\lambda'_i) p(\lambda_i) )^2
    is performed where y is the observed spectrum, F() the template, \lambda'_i the Doppler shifted wavelengths, 
    and p() is polynomial to model the continuum scaling between the observed spectrum and the template.  
    The top 3 velocities with the best chi-squares, are then used to compute the final best estimate 
    of the radial velocity. See also Zechmeister et al. (2018).

    INPUT:
        - wavelengths:        ndarray, wavelengths of the observed spectrum  [nm]
        - spectrum_obs:       ndarray, flux values of the observed spectrum  [arbitratry units]
        - spectrum_weights:   ndarray, weights of the squared residuals      [same units as spectrum_obs squared]
        - template:           function object, should be callable like `template(wavelengths)` and should cover 
                              the same wavelength range as the array `wavelengths`
        - initial_guess_vrad: crude guess of the radial velocity shift between the observed spectrum and the BSpline spectrum  [m/s]
        - delta_vrad:         the radial velocity step used to scan for the best vrad estimate.  [m/s]
                              The smaller this step, the longer the computation time, but the more precise the result.
        - polynomial_degree:  The polynomial degree do model the continuum of the observed spectrum.

    OUTPUT:
        - best_vrad:      best estimate of the Doppler velocity   [m/s]
        - best_vrad_var:  variance of best_vrad                   [(m/s)^2]
        - chisquare:      chi-square of the linear continuum fit using the final best vrad estimate
        - continuum_coef: ndarray, the coefficients of the Chebyshev polynomial to model the continuum. 
    """

    # Generate the Vrad values for which we will compute the chi-square

    vrad_candidates = [initial_guess_vrad]
    for n in range(1,50):
        vrad_candidates.insert(0, initial_guess_vrad - n * delta_vrad)
        vrad_candidates.append(initial_guess_vrad + n * delta_vrad)
    vrad_candidates = np.array(vrad_candidates)    

    # For every vrad candidate, fit the continuum and find out the chi-square
    
    chisquares = np.zeros_like(vrad_candidates)                                  # For each vrad: the chisquare of the polynomial fit
    coefficients = np.zeros((len(vrad_candidates), polynomial_degree+1))         # For each vrad: the fitted polynomial coefficients

    for ivrad in range(len(vrad_candidates)):
        doppler_shifted_wavelengths = wavelengths / (1.0 + vrad_candidates[ivrad] / 299792458.0)
        spectrum_theo = template(doppler_shifted_wavelengths) 
        weights = np.sqrt(spectrum_weights * spectrum_theo**2)                   # Weights of the UNsquared residuals 
        signal = spectrum_obs/spectrum_theo
        coef, (chisquare, rank, singular_values, rcond) = chebfit(wavelengths, signal, w=weights, deg=polynomial_degree, full=True)
        chisquares[ivrad] = chisquare
        coefficients[ivrad] = coef

    # Find the vrad in our grid that leads to the lowest chi-square and fit a parabole to get the very best vrad estimate
    # as well as its variance

    imin = np.argmin(chisquares)
    if imin == 0 or imin == len(chisquares)-1:
        print("Search around CCF minimum not wide enough")
        return

    best_vrad = vrad_candidates[imin] - 0.5 * delta_vrad * (chisquares[imin+1] - chisquares[imin-1])                    \
                                            / (chisquares[imin-1] - 2*chisquares[imin] + chisquares[imin+1]) 

    best_vrad_var = 2.0 * delta_vrad**2 / (chisquares[imin-1] - 2*chisquares[imin] + chisquares[imin+1])

    # Compute the continuum coefficients of this very best vrad estimate

    lightspeed = 299792458.0
    doppler_shifted_wavelengths = wavelengths / (1.0 + best_vrad / lightspeed)
    spectrum_theo = template(doppler_shifted_wavelengths) 
    weights = np.sqrt(spectrum_weights * spectrum_theo**2)                   # Weights of the UNsquared residuals 
    signal = spectrum_obs/spectrum_theo
    continuum_coef, (chisquare, rank, singular_values, rcond) = chebfit(wavelengths, signal, w=weights, deg=polynomial_degree, full=True)

    # That's it!
    # The chi-square is wrapped in an array, so just extract the value.

    return best_vrad, best_vrad_var, chisquare[0], continuum_coef









def best_velocity_from_cross_correlation(wavelengths, spectrum_obs, spectrum_template):
    """
    Estimate the radial velocity that causes the Doppler shift between the observed and the template spectrum 
    using cross-correlation.

    INPUT:
        - wavelengths:    ndarray, wavelengths of both the observed and template spectrum   [nm]
        - spectrum_obs:   ndarray, observed spectrum flux values                            [arbitraty units]
        - spectrum_temp:  ndarray, template spectrum flux values                            [same units as spectrum_obs]

    OUTPUT:
        - best_vrad: estimate of the Doppler shift radial velocity [m/s]
    """

    spec_obs =  Spectrum(spectral_axis=wavelengths * u.nm, flux=spectrum_obs * u.dimensionless_unscaled)
    spec_temp = Spectrum(spectral_axis=wavelengths * u.nm, flux=spectrum_template * u.dimensionless_unscaled)
    corr, lag = correlation.template_correlate(spec_obs, spec_temp, lag_units=u.Unit('m / s'))
    best_velocity = lag[np.argmax(corr)].value
    return best_velocity



