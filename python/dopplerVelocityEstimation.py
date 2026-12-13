import re
import numpy as np
from numpy.typing import NDArray
from collections.abc import Callable
from numpy.polynomial.chebyshev import chebfit, chebval
from astropy.io import fits
import astropy.units as u
from specutils import Spectrum
from specutils.analysis import correlation



lightspeed = 299792458.0



def doppler_velocity_from_lstsq_for_one_trace(wavelengths: NDArray, spectrum_obs: NDArray, spectrum_weights: NDArray,        \
                                              template: Callable[[NDArray], NDArray], initial_guess_vrad: float,             \
                                              delta_vrad: float=100.0, polynomial_degree: int=3):
    r"""
    Estimate the radial velocity shift between an observed spectrum and a template spectrum using
    Least-Squares fitting.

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
                              The polynomial is a Chebyshev series in scaled_wavelengths(wavelengths), i.e. the
                              wavelengths mapped linearly onto [-1, 1], where Chebyshev polynomials are well-conditioned.

    OUTPUT:
        - best_vrad:      best estimate of the Doppler velocity   [m/s]
        - best_vrad_var:  variance of best_vrad                   [(m/s)^2]
        - chisquare:      chi-square of the linear continuum fit using the final best vrad estimate
        - continuum_coef: ndarray, the coefficients of the Chebyshev polynomial to model the continuum,
                          as a function of scaled_wavelengths(wavelengths).
        If the search for the chi-square minimum wanders more than 50 km/s from initial_guess_vrad, None is returned.
    """

    # Variable of the continuum polynomial: the wavelengths mapped onto [-1, 1]. Fitting a Chebyshev series directly
    # in nm (x ~ 500) makes the least-squares problem extremely ill-conditioned.

    x = scaled_wavelengths(wavelengths)

    # First find out in which direction we need to search for the best vrad. Lower or higher than our current initial guess?
    # The candidates must be spaced by delta_vrad, as the parabolic interpolation below assumes a uniform grid.

    vrad_candidates = [initial_guess_vrad - delta_vrad, initial_guess_vrad, initial_guess_vrad + delta_vrad]
    chisquares = []
    coefficients = []
    for ivrad in range(len(vrad_candidates)):
        doppler_shifted_wavelengths = wavelengths / (1.0 + vrad_candidates[ivrad] / lightspeed)
        spectrum_theo = template(doppler_shifted_wavelengths)
        weights = np.sqrt(spectrum_weights * spectrum_theo**2)                   # Weights of the UNsquared residuals
        signal = spectrum_obs/spectrum_theo
        coef, (chisquare, rank, singular_values, rcond) = chebfit(x, signal, w=weights, deg=polynomial_degree, full=True)
        chisquares.append(chisquare[0])
        coefficients.append(coef)

    if (chisquares[1] <=chisquares[0]) and (chisquares[1] <= chisquares[2]):  # We already found a minimum, no further searching required.
        sign = 0.0
        best_vrad = vrad_candidates[1]
        best_chisquare = chisquares[1]
        continue_searching = False
    elif chisquares[0] < chisquares[2]:                                       # Search vrads that are lower than our initial guess
        sign = -1.0
        best_vrad = vrad_candidates[0]
        best_chisquare = chisquares[0]
        continue_searching = True
    else:                                                                     # Search vrads that are higher than our initial guess
        sign = +1.0
        best_vrad = vrad_candidates[2]
        best_chisquare = chisquares[2]
        continue_searching = True

    # Continue searching until you found a minimum

    negative_fluxes_already_reported = False
    while continue_searching:
        vrad_candidate = best_vrad + sign * delta_vrad

        # First check if we didn't go to far astray. If so, simply give up.

        if np.abs(vrad_candidate - initial_guess_vrad) > 50000.0:
            print(f"Search around CCF minimum (vrad={initial_guess_vrad}) not wide enough")
            return None

        # We haven't given up and are testing another vrad

        doppler_shifted_wavelengths = wavelengths / (1.0 + vrad_candidate / lightspeed  )
        spectrum_theo = template(doppler_shifted_wavelengths)
        if np.any(spectrum_theo < 0.0) and not negative_fluxes_already_reported:
            print("Doppler velocity from least-squares: negative fluxes detected in the template spectrum.")
            negative_fluxes_already_reported = True

        weights = np.sqrt(spectrum_weights * spectrum_theo**2)                   # Weights of the UNsquared residuals
        signal = spectrum_obs/spectrum_theo
        coef, (chisquare, rank, singular_values, rcond) = chebfit(x, signal, w=weights, deg=polynomial_degree, full=True)

        # Save the new values. The chi-square is wrapped in an array, so just extract the value.

        chisquare = chisquare[0]
        vrad_candidates.append(vrad_candidate)
        chisquares.append(chisquare)
        coefficients.append(coef)

        # Test if we found a minimum. If so, stop searching.

        if chisquare <= best_chisquare:
            best_vrad = vrad_candidate
            best_chisquare = chisquare
        else:
            continue_searching = False


    # We have been appending the vrad_candidates list, even if we were testing decreasing vrad candidates.
    # So, first sort the vrad_candidates array, and modify the other arrays accordingly.

    vrad_candidates = np.array(vrad_candidates)
    chisquares = np.array(chisquares)
    coefficients = np.array(coefficients)
    indices_sorted = np.argsort(vrad_candidates)
    vrad_candidates = vrad_candidates[indices_sorted]
    chisquares = chisquares[indices_sorted]
    coefficients = coefficients[indices_sorted]

    # Find the vrad in our grid that leads to the lowest chi-square and fit a parabole to get the very best vrad estimate
    # as well as its variance

    imin = np.argmin(chisquares)

    best_vrad = vrad_candidates[imin] - 0.5 * delta_vrad * (chisquares[imin+1] - chisquares[imin-1])                    \
                                            / (chisquares[imin-1] - 2*chisquares[imin] + chisquares[imin+1])

    best_vrad_var = 2.0 * delta_vrad**2 / (chisquares[imin-1] - 2*chisquares[imin] + chisquares[imin+1])

    # Compute the continuum coefficients of this very best vrad estimate

    doppler_shifted_wavelengths = wavelengths / (1.0 + best_vrad / lightspeed)
    spectrum_theo = template(doppler_shifted_wavelengths)
    weights = np.sqrt(spectrum_weights * spectrum_theo**2)                   # Weights of the UNsquared residuals
    signal = spectrum_obs/spectrum_theo
    continuum_coef, (chisquare, rank, singular_values, rcond) = chebfit(x, signal, w=weights, deg=polynomial_degree, full=True)

    # That's it! The chi-square is wrapped in an array, so just extract the value.

    return best_vrad, best_vrad_var, chisquare[0], continuum_coef









def scaled_wavelengths(wavelengths: NDArray) -> NDArray:
    """
    Map wavelengths linearly onto the interval [-1, 1], the domain where Chebyshev polynomials are well-conditioned.

    INPUT:
        - wavelengths: ndarray, wavelengths of one order/fiber [nm]

    OUTPUT:
        - ndarray of the same length, with the smallest wavelength mapped to -1 and the largest to +1
    """

    minimum, maximum = np.min(wavelengths), np.max(wavelengths)
    return 2.0 * (wavelengths - minimum) / (maximum - minimum) - 1.0







def robust_standard_deviation(values: NDArray) -> float:
    """
    Standard deviation estimated from the median absolute deviation, insensitive to outliers.

    INPUT:
        - values: 1D ndarray

    OUTPUT:
        - 1.4826 * median(|values - median(values)|)
    """

    return 1.4826 * np.median(np.abs(values - np.median(values)))







def doppler_velocity_from_lstsq_with_outlier_rejection(wavelengths: NDArray, spectrum_obs: NDArray, spectrum_errors,
                                                       template: Callable[[NDArray], NDArray], initial_guess_vrad: float,
                                                       template_wavelength_range=None, delta_vrad: float = 50.0,
                                                       polynomial_degree: int = 3, clip_kappa: float = 5.0,
                                                       search_margin: float = 3000.0):
    """
    Radial velocity of one order/fiber of an observed spectrum with respect to a template, following
    Zechmeister et al. (2018, Sect. 2.1):
        1. only pixels that stay inside the wavelength range of the template, for velocities within search_margin of
           the initial guess, are used. Outside that range the template is not constrained by data;
        2. each pixel is weighted with 1/sigma^2, where sigma is its flux uncertainty;
        3. a least-squares fit (doppler_velocity_from_lstsq_for_one_trace()) gives a first velocity;
        4. pixels deviating more than clip_kappa robust standard deviations from that fit (cosmic hits, bad pixels)
           get weight 0, and the fit is repeated (Eqs. 12-13);
        5. the velocity variance from the curvature of the chi-square (Eq. 11) is multiplied by the reduced chi-square.
           With correct flux uncertainties the latter is close to 1; without uncertainties (unit weights) the scaling
           is what turns the variance into (m/s)^2.

    INPUT:
        - wavelengths:               ndarray, wavelengths of the observed spectrum [nm]
        - spectrum_obs:              ndarray, flux values of the observed spectrum
        - spectrum_errors:           ndarray with the flux uncertainties, or None to give all pixels the same weight
        - template:                  callable, template(wavelengths) gives the template flux at wavelengths in the
                                     template frame
        - initial_guess_vrad:        starting value of the search [m/s]
        - template_wavelength_range: (minimum, maximum) wavelength [nm] where the template is constrained by data,
                                     or None to use all pixels
        - delta_vrad:                step of the velocity grid of the least-squares search [m/s]
        - polynomial_degree:         degree of the Chebyshev polynomial that models the continuum
        - clip_kappa:                rejection threshold for outlying pixels, in robust standard deviations
        - search_margin:             see step 1 [m/s]

    OUTPUT:
        None if the fit failed, otherwise a tuple with
        - vrad:                  best estimate of the radial velocity [m/s]
        - vrad_var:              its variance [(m/s)^2]
        - reduced_chisquare:     chi-square of the final fit divided by its number of degrees of freedom
        - continuum_coef:        Chebyshev coefficients of the continuum, in scaled_wavelengths() of the pixels used
        - num_pixels_used:       number of pixels in the final fit
        - num_pixels_rejected:   number of pixels rejected as outliers
    """

    # 1. Keep only pixels inside the wavelength range of the template, for all velocities the search may explore

    is_inside = np.isfinite(spectrum_obs) & np.isfinite(wavelengths)
    if spectrum_errors is not None:
        is_inside &= np.isfinite(spectrum_errors) & (spectrum_errors > 0)
    if template_wavelength_range is not None:
        minimum_wavelength, maximum_wavelength = template_wavelength_range
        lowest_shift = 1.0 + (initial_guess_vrad - search_margin) / lightspeed
        highest_shift = 1.0 + (initial_guess_vrad + search_margin) / lightspeed
        is_inside &= (wavelengths / highest_shift >= minimum_wavelength) & (wavelengths / lowest_shift <= maximum_wavelength)

    num_parameters = polynomial_degree + 2                          # continuum coefficients + the velocity
    if np.sum(is_inside) < 10 * num_parameters:
        return None

    # 2. Normalise the flux (and its uncertainty) to a median of 1. This changes nothing in the fit, but keeps the
    #    numbers of order unity. Weights are 1/sigma^2, or 1 when there are no uncertainties.

    flux_scale = np.median(spectrum_obs[is_inside])
    wavelengths = wavelengths[is_inside]
    flux = spectrum_obs[is_inside] / flux_scale
    errors = np.ones_like(flux) if spectrum_errors is None else spectrum_errors[is_inside] / flux_scale
    weights = 1.0 / errors**2

    # 3. and 4. Fit, reject outlying pixels by giving them weight 0, fit again

    num_pixels_rejected = 0
    for iteration in range(2):
        result = doppler_velocity_from_lstsq_for_one_trace(wavelengths, flux, weights, template, initial_guess_vrad,
                                                           delta_vrad=delta_vrad, polynomial_degree=polynomial_degree)
        if result is None:
            return None
        vrad, vrad_var, chisquare, continuum_coef = result
        if iteration == 0:
            model = chebval(scaled_wavelengths(wavelengths), continuum_coef)                                         \
                    * template(wavelengths / (1.0 + vrad / lightspeed))
            normalised_residuals = (flux - model) / errors
            is_used = np.abs(normalised_residuals) <= clip_kappa * robust_standard_deviation(normalised_residuals)
            num_pixels_rejected = int(np.sum(~is_used))
            weights = np.where(is_used, weights, 0.0)
            initial_guess_vrad = vrad

    # 5. Rescale the variance with the reduced chi-square

    num_pixels_used = int(np.sum(weights > 0))
    reduced_chisquare = chisquare / (num_pixels_used - num_parameters)
    vrad_var = vrad_var * reduced_chisquare
    if not (np.isfinite(vrad) and np.isfinite(vrad_var) and vrad_var > 0):
        return None

    return vrad, vrad_var, reduced_chisquare, continuum_coef, num_pixels_used, num_pixels_rejected







def weighted_mean_velocity(vrads, vrads_var, clip_kappa: float = 5.0):
    """
    Combine the radial velocities of the individual orders/fibers of one spectrum into one value.

        1. Orders/fibers whose velocity deviates more than clip_kappa times a robust scatter from the median are
           rejected. A single order/fiber in which the search ended in a wrong local minimum would otherwise dominate
           the result, because such a minimum can be narrow and get a very small formal error. The scatter is the
           robust standard deviation of the velocities, but at least the median formal error.
        2. The others are averaged with weights 1/variance (Eq. 14 of Zechmeister et al. 2018). The uncertainty is
           the weighted rms divided by sqrt(N - 1) (Eq. 15), or the formal error if only one order/fiber is left.

    INPUT:
        - vrads:      velocities of the orders/fibers [m/s]. NaN for orders/fibers where the fit failed.
        - vrads_var:  their variances [(m/s)^2]
        - clip_kappa: rejection threshold

    OUTPUT:
        - vrad:      weighted mean velocity [m/s], NaN if no order/fiber is usable
        - vrad_err:  its uncertainty [m/s], NaN if no order/fiber is usable
        - is_used:   boolean ndarray, True for the orders/fibers that were used
    """

    vrads = np.asarray(vrads, dtype=float)
    vrads_var = np.asarray(vrads_var, dtype=float)
    is_used = np.isfinite(vrads) & np.isfinite(vrads_var) & (vrads_var > 0)
    if not np.any(is_used):
        return np.nan, np.nan, is_used

    # 1. Reject deviating orders/fibers

    deviations = vrads - np.median(vrads[is_used])
    scatter = max(robust_standard_deviation(deviations[is_used]), np.sqrt(np.median(vrads_var[is_used])))
    is_used &= np.abs(np.where(is_used, deviations, np.inf)) <= clip_kappa * scatter

    # 2. Weighted mean and its uncertainty

    weights = 1.0 / vrads_var[is_used]
    vrad = np.sum(weights * vrads[is_used]) / np.sum(weights)
    num_used = int(np.sum(is_used))
    if num_used == 1:
        return vrad, np.sqrt(vrads_var[is_used][0]), is_used
    weighted_variance = np.sum(weights * (vrads[is_used] - vrad)**2) / np.sum(weights)
    vrad_err = np.sqrt(weighted_variance / (num_used - 1))
    return vrad, vrad_err, is_used







def trace_tables(hdu_list):
    """
    Map (order, fiber) to the table of each order/fiber in an opened FITS file with tables named
    "order: <order>, fiber: <fiber>".

    INPUT:
        - hdu_list: an opened FITS file

    OUTPUT:
        - dictionary {(order, fiber): HDU}
    """

    tables = {}
    for hdu in hdu_list[1:]:
        match = re.match(r'order: (\d+), fiber: (\d+)', hdu.header.get('EXTNAME', ''))
        if match is not None:
            tables[(int(match.group(1)), int(match.group(2)))] = hdu
    return tables







def template_for_trace(template, order: int, fiber: int, template_is_dict: bool):
    """
    The template of one order/fiber as a function of wavelength, and the wavelength range where it is valid.

    INPUT:
        - template:         either template[order][fiber](wavelengths) if template_is_dict is True,
                            or template(order, wavelengths) otherwise
        - order, fiber:     the order/fiber
        - template_is_dict: see template

    OUTPUT:
        - (callable template_of_trace(wavelengths), (minimum, maximum) wavelength [nm] or None if unknown),
          or (None, None) if the template has no such order/fiber
    """

    if template_is_dict:
        try:
            template_of_trace = template[order][fiber]
        except KeyError:
            return None, None
        wavelength_range = template_of_trace.wavelength_range() if hasattr(template_of_trace, "wavelength_range") else None
        return template_of_trace, wavelength_range
    else:
        return (lambda wavelengths: template(order, wavelengths)), None







def doppler_velocity_from_lstsq_using_all_traces(spectrum_path: str, wavelength_path: str, template,
                                                 initial_guess_vrad: float, template_is_dict=True,
                                                 exclude_fibers: list = None, exclude_orders: list = None,
                                                 delta_vrad: float = 50.0, polynomial_degree: int = 3,
                                                 clip_kappa: float = 5.0, use_flux_errors: bool = True):
    """
    Estimate the radial velocity Doppler shift between an observed spectrum and a template: least-squares per
    order/fiber (doppler_velocity_from_lstsq_with_outlier_rejection()), combined with weighted_mean_velocity().

    INPUT:
        - spectrum_path:       absolute path to the FITS file of the 1D optimally-extracted observed spectrum, all orders/fibers.
                               If it has a column "spectrum_error", these flux uncertainties weigh the pixels.
        - wavelength_path:     absolute path to the FITS file with the wavelengths of all orders/fibers, corresponding to spectrum_path.
                               Tables are matched with those of spectrum_path by name.
        - template:            callable, is either called with:
                                   - template[order][fiber](wavelengths)           if template_is_dict == True
                                   - template(order, wavelengths)                  if template_is_dict == False
        - initial_guess_vrad:  rough estimate of the radial Doppler velocity shift [m/s]
        - template_is_dict:    boolean, determines how the template is called.
        - exclude_fibers:      do not include the fiber in the vrad computation, when it is in this list.
        - exclude_orders:      do not include the order in the vrad computation, when it is in this list.
        - delta_vrad:          step of the velocity grid [m/s]
        - polynomial_degree:   degree of the continuum polynomial
        - clip_kappa:          rejection threshold for outlying pixels and for deviating orders/fibers
        - use_flux_errors:     if False, ignore the column "spectrum_error" and weigh all pixels equally

    OUTPUT:
        - global_vrad:             weighted mean radial velocity over all usable orders/fibers [m/s], NaN if none
        - global_vrad_err:         its uncertainty [m/s]
        - orders, fibers:          lists with the order and fiber of each order/fiber considered
        - vrads, vrads_var:        lists with the velocity [m/s] and its variance [(m/s)^2] of each, NaN if it failed
        - reduced_chisquares:      list with the reduced chi-square of each fit, NaN if it failed
        - continuum_coefficients:  list with the Chebyshev coefficients of the continuum of each (in scaled
                                   wavelengths, see scaled_wavelengths()), NaN if it failed
        - is_used:                 boolean ndarray, True for the orders/fibers included in global_vrad
    """

    orders, fibers, vrads, vrads_var, reduced_chisquares, continuum_coefficients = [], [], [], [], [], []

    with fits.open(spectrum_path) as spectrum_hdu_list, fits.open(wavelength_path) as wavelengths_hdu_list:
        spectrum_tables = trace_tables(spectrum_hdu_list)
        wavelength_tables = trace_tables(wavelengths_hdu_list)

        for order, fiber in sorted(spectrum_tables):

            # Only science fibers (fiber 1 is the calibration fiber) that are not excluded

            if fiber == 1 or (exclude_fibers is not None and fiber in exclude_fibers) \
                          or (exclude_orders is not None and order in exclude_orders):
                continue

            orders.append(order)
            fibers.append(fiber)

            # Wavelengths, fluxes and (if available) flux uncertainties of this order/fiber

            result = None
            template_of_trace, template_wavelength_range = template_for_trace(template, order, fiber, template_is_dict)
            if template_of_trace is not None and (order, fiber) in wavelength_tables:
                table = spectrum_tables[(order, fiber)].data
                wavelengths = np.array(wavelength_tables[(order, fiber)].data['wavelength'], dtype=float)
                spectrum = np.array(table['spectrum'], dtype=float)
                errors = np.array(table['spectrum_error'], dtype=float)                                            \
                         if use_flux_errors and 'spectrum_error' in table.columns.names else None
                result = doppler_velocity_from_lstsq_with_outlier_rejection(
                                wavelengths, spectrum, errors, template_of_trace, initial_guess_vrad,
                                template_wavelength_range=template_wavelength_range, delta_vrad=delta_vrad,
                                polynomial_degree=polynomial_degree, clip_kappa=clip_kappa)

            # A failed order/fiber is kept with NaN values, so that the output lists stay aligned with orders/fibers

            if result is None:
                vrads.append(np.nan)
                vrads_var.append(np.nan)
                reduced_chisquares.append(np.nan)
                continuum_coefficients.append(np.full(polynomial_degree + 1, np.nan))
            else:
                vrads.append(result[0])
                vrads_var.append(result[1])
                reduced_chisquares.append(result[2])
                continuum_coefficients.append(result[3])

    global_vrad, global_vrad_err, is_used = weighted_mean_velocity(vrads, vrads_var, clip_kappa)

    return global_vrad, global_vrad_err, orders, fibers, vrads, vrads_var, reduced_chisquares, continuum_coefficients, \
           is_used











def doppler_velocity_from_ccf_for_one_trace(wavelengths: NDArray, spectrum_obs: NDArray, spectrum_template: NDArray):
    """
    Estimate the radial velocity that causes the Doppler shift between the observed and the template spectrum
    (one order, one fiber) using cross-correlation.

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











def doppler_velocity_from_ccf_using_all_traces(spectrum_path: str, wavelength_path: str, template, template_is_dict = True,
                                               exclude_fibers: list = None, exclude_orders: list = None):
    """
    Estimate the radial velocity Doppler shift between the observed spectrum and a reference template with
    cross-correlation, for each order/fiber separately. Meant as a starting value: take the median over all
    orders/fibers.

    INPUT:
        - spectrum_path:      absolute path to the FITS file of the 1D optimally-extracted observed spectrum, all orders/fibers
        - wavelength_path:    absolute path to the FITS file with the wavelengths of all orders/fibers, corresponding to spectrum_path.
                              Tables are matched with those of spectrum_path by name.
        - template:           callable, is either called with:
                                  - template[order][fiber](wavelengths)           if template_is_dict == True
                                  - template(order, wavelengths)                  if template_is_dict == False
        - template_is_dict:   boolean, determines how the template is called.
        - exclude_fibers:     do not include the fiber in the vrad computation, when it is in this list.
        - exclude_orders:     do not include the order in the vrad computation, when it is in this list.

    OUTPUT:
        - orders, fibers:      lists with the order and fiber of each order/fiber considered (the same as those of
                               doppler_velocity_from_lstsq_using_all_traces())
        - initial_guess_vrads: list with the radial velocity estimate of each [m/s], NaN if the template lacks it
    """

    initial_guess_vrads, orders, fibers = [], [], []

    with fits.open(spectrum_path) as spectrum_hdu_list, fits.open(wavelength_path) as wavelengths_hdu_list:
        spectrum_tables = trace_tables(spectrum_hdu_list)
        wavelength_tables = trace_tables(wavelengths_hdu_list)

        for order, fiber in sorted(spectrum_tables):

            # Only science fibers (fiber 1 is the calibration fiber) that are not excluded

            if fiber == 1 or (exclude_fibers is not None and fiber in exclude_fibers) \
                          or (exclude_orders is not None and order in exclude_orders):
                continue

            orders.append(order)
            fibers.append(fiber)

            template_of_trace, template_wavelength_range = template_for_trace(template, order, fiber, template_is_dict)
            if template_of_trace is None or (order, fiber) not in wavelength_tables:
                initial_guess_vrads.append(np.nan)
                continue

            # Extract the spectrum order and remove the NaN values

            wavelengths = np.array(wavelength_tables[(order, fiber)].data['wavelength'], dtype=float)
            spectrum = np.array(spectrum_tables[(order, fiber)].data['spectrum'], dtype=float)
            good = np.isfinite(spectrum) & np.isfinite(wavelengths)
            wavelengths, spectrum = wavelengths[good], spectrum[good]

            # Compute a first rough estimate of the Doppler shift between the template and this spectrum

            vrad = doppler_velocity_from_ccf_for_one_trace(wavelengths, spectrum, template_of_trace(wavelengths))
            initial_guess_vrads.append(vrad)

    return orders, fibers, initial_guess_vrads
