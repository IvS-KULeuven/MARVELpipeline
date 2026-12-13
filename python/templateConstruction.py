"""
Template spectrum construction

Builds a high signal-to-noise template spectrum of the star, separately for each echelle order and science fiber,
by co-adding all observed spectra. The approach follows Zechmeister et al. (2018, A&A 609, A12), Sects. 2 and 2.3.

The model
---------
The flux of observed spectrum n at pixel i (one order, one fiber) is modelled as

    f_n,i  =  p_n(lambda_i) * F( lambda_i / (1 + v_n / c) )                                                  (1)

where
    F        is the template: the stellar spectrum in the reference frame (that of the reference spectrum),
    v_n      is the radial velocity of spectrum n with respect to that frame,
    p_n      is a low-degree polynomial that absorbs differences in flux level and continuum shape
             (e.g. a different exposure time, seeing or fiber coupling),
    c        is the speed of light.

The template F is a cubic B-spline in ln(lambda) with uniformly spaced knots, by default about one knot per pixel.
A B-spline is a linear combination of fixed, localised basis functions, F(x) = sum_k b_k B_k(x), so fitting F to data
is a *linear* least-squares problem in the coefficients b_k. Each data point only overlaps 4 basis functions, so
the normal equations are banded and can be solved in a time proportional to the number of knots.

The algorithm
-------------
    Step 0.  Initial template: a least-squares B-spline through the reference spectrum alone (the spectrum with the
             highest signal-to-noise ratio).
    Step 1.  Radial velocities: the velocity v_n of every spectrum with respect to the current template. It is measured
             in every order/fiber with the least-squares velocity estimation of dopplerVelocityEstimation.py (started
             from a cross-correlation estimate in the first iteration), using only pixels inside the wavelength range
             of the template and rejecting outlying pixels. The velocities of all orders/fibers are then combined
             into a weighted mean, after rejecting deviating orders/fibers.
    Step 2.  Co-adding, for each order and fiber separately:
               a. shift every spectrum into the template frame: lambda' = lambda / (1 + v_n / c);
               b. fit the continuum polynomial p_n of every spectrum against the current template, and divide it out;
               c. take the flux uncertainty sigma of every pixel from the extraction (column "spectrum_error").
                  For spectra without that column, the noise level of every spectrum is instead estimated from its
                  residuals with respect to a first co-add of all spectra with equal weights;
               d. fit ONE weighted least-squares B-spline to the points of all spectra together. Written as
                      chi^2 = sum_n,i  p_n,i^2 w_n,i  ( f_n,i / p_n,i  -  F(lambda'_n,i) )^2                  (2)
                  the normalised fluxes f/p are fitted with weights p^2 w, where w = 1/sigma^2;
               e. reject outliers (e.g. cosmic hits) with kappa-sigma clipping and refit, a few times.
    Steps 1 and 2 are repeated a given number of times. Every iteration starts from better velocities and a better
    template, so the template gets sharper.

Because the spectra are taken at different barycentric velocities, they sample the stellar spectrum at different
sub-pixel positions. Co-adding them into one B-spline therefore yields a template that is better sampled than any
individual spectrum, without having to interpolate or resample the data.

Notes on the current implementation
-----------------------------------
- Each fiber gets its own template, because the wavelength solution is currently derived from the calibration fiber
  and applied to all fibers, while the science fibers are shifted along the order by up to ~2 pixels with respect
  to each other. A common template for all fibers would be blurred by these shifts.
- The flux uncertainties of the extraction are used as weights, both when co-adding and when measuring velocities.
  The fitted chi-squares are still rescaled by the reduced chi-square, so that the outlier rejection and the
  velocity uncertainties remain correct if these uncertainties are somewhat off (e.g. a slightly wrong CCD gain).
  For spectra without uncertainties, the noise is estimated from the data (constant per order of one spectrum).
- A small second-order difference penalty on the B-spline coefficients (a "P-spline", Eilers & Marx 1996) keeps the
  coefficients well defined between data points, e.g. in gaps, or when all spectra sample almost the same
  wavelengths so that some knot intervals contain no data. It hardly affects intervals that do contain data.
- No barycentric correction is applied yet: the velocities v_n include the barycentric motion of the observer.

Template FITS file
------------------
    Primary HDU:      header with the construction parameters.
    One table HDU per order/fiber, named "order: <order>, fiber: <fiber>", with columns
                          coefficient         B-spline coefficient b_k
                          coefficient_error   uncertainty of b_k (Eq. 18 of Zechmeister et al. 2018)
                          num_points          number of data points that contribute to b_k
                      and header keywords LOGWSTRT and LOGWSTEP: the knots are at ln(lambda/nm) = LOGWSTRT + j * LOGWSTEP,
                      j = 0, ..., (number of coefficients + 3).
    HDU "INPUT_SPECTRA":  the paths of the spectra used, which one was the reference, and their radial velocities
                          in each iteration.
"""

import re
import numpy as np
from numpy.polynomial import chebyshev
from scipy import sparse
from scipy.interpolate import BSpline
from scipy.linalg import solveh_banded
from astropy.io import fits
from dopplerVelocityEstimation import doppler_velocity_from_ccf_for_one_trace,    \
                                      doppler_velocity_from_lstsq_for_one_trace



SPEED_OF_LIGHT = 299792458.0                         # [m/s]
SPLINE_DEGREE = 3                                    # Cubic B-splines
TRACE_NAME_PATTERN = r'order: (\d+), fiber: (\d+)'   # Name of the FITS table of one order/fiber
ERROR_COLUMN_NAME = "spectrum_error"                 # Column with the flux uncertainties in the extracted spectra
INPUT_SPECTRA_TABLE_NAME = "INPUT_SPECTRA"





class TraceTemplate:
    """
    The template spectrum of one order and one fiber: a cubic B-spline in ln(wavelength) with uniformly spaced knots.

    The knots are at ln(lambda) = log_wavelength_start + j * log_wavelength_step, for j = 0, ..., num_coefficients + 3.
    The spline is fully determined by the data in the interval between knot 3 and knot num_coefficients.
    """

    def __init__(self, log_wavelength_start, log_wavelength_step, coefficients, coefficient_errors=None,
                 num_points=None, num_rejected=0):
        """
        Input:
            log_wavelength_start: ln(lambda/nm) of the first knot
            log_wavelength_step:  distance between consecutive knots in ln(lambda)
            coefficients:         B-spline coefficients b_k
            coefficient_errors:   uncertainty of each coefficient (optional)
            num_points:           number of data points contributing to each coefficient (optional)
            num_rejected:         number of data points rejected as outliers during the fit
        """

        self.log_wavelength_start = float(log_wavelength_start)
        self.log_wavelength_step = float(log_wavelength_step)
        self.coefficients = np.asarray(coefficients, dtype=float)
        num_coefficients = len(self.coefficients)
        self.coefficient_errors = (np.full(num_coefficients, np.nan) if coefficient_errors is None
                                   else np.asarray(coefficient_errors, dtype=float))
        self.num_points = (np.zeros(num_coefficients, dtype=int) if num_points is None
                           else np.asarray(num_points, dtype=int))
        self.num_rejected = int(num_rejected)

        knots = uniform_knot_vector(self.log_wavelength_start, self.log_wavelength_step, num_coefficients)
        self.spline = BSpline(knots, self.coefficients, SPLINE_DEGREE, extrapolate=True)



    def __call__(self, wavelengths):
        """
        Evaluate the template.

        Input:
            wavelengths: wavelengths in the template frame [nm]

        Output:
            template flux at these wavelengths, see evaluate_log()
        """

        return self.evaluate_log(np.log(wavelengths))



    def evaluate_log(self, log_wavelengths):
        """
        Evaluate the template as a function of ln(wavelength).

        Outside the range constrained by data (see wavelength_range()) the template is held at its value at the
        nearest edge. Extrapolating the cubic polynomial pieces instead would quickly produce runaway values: a
        spectrum that is Doppler shifted by a few km/s with respect to the template has ~10 pixels outside that range,
        and these would dominate any least-squares fit.

        Input:
            log_wavelengths: ln(wavelength / nm) in the template frame

        Output:
            template flux
        """

        knots = self.spline.t
        return self.spline(np.clip(log_wavelengths, knots[SPLINE_DEGREE], knots[-SPLINE_DEGREE - 1]))



    def wavelength_range(self):
        """
        Wavelength interval in which the template is constrained by data.

        Output:
            (minimum wavelength, maximum wavelength) [nm]
        """

        knots = self.spline.t
        return np.exp(knots[SPLINE_DEGREE]), np.exp(knots[-SPLINE_DEGREE - 1])





class TemplateSpectrum:
    """
    Template spectrum of a star for all orders and science fibers, built by co-adding observed spectra.

    Use TemplateSpectrum.create_template() to build one from observed spectra, persist() to save it, and
    TemplateSpectrum.from_saved_template() to read it back. The template of one order and fiber is evaluated with

        template[order][fiber](wavelengths)

    which is the form expected by the functions in dopplerVelocityEstimation.py (with template_is_dict=True).
    """

    def __init__(self, trace_templates, spectrum_paths, wavelength_paths, index_reference_spectrum,
                 velocities_per_iteration, parameters):
        """
        Input:
            trace_templates:           dictionary {(order, fiber): TraceTemplate}
            spectrum_paths:            paths of the 1D spectra used to build the template
            wavelength_paths:          paths of the corresponding wavelength files
            index_reference_spectrum:  index in spectrum_paths of the reference spectrum
            velocities_per_iteration:  array (number of iterations, number of spectra) with the radial velocity of
                                       each spectrum relative to the template frame, in each iteration [m/s]
            parameters:                dictionary with the construction parameters, saved in the FITS header
        """

        self.trace_templates = trace_templates
        self.spectrum_paths = list(spectrum_paths)
        self.wavelength_paths = list(wavelength_paths)
        self.index_reference_spectrum = int(index_reference_spectrum)
        self.velocities_per_iteration = np.atleast_2d(np.asarray(velocities_per_iteration, dtype=float))
        self.parameters = dict(parameters)



    def __getitem__(self, order):
        """
        Templates of all fibers of one order.

        Input:
            order: echelle order number

        Output:
            dictionary {fiber: TraceTemplate}, so that template[order][fiber](wavelengths) gives the template flux
        """

        templates_of_order = {fiber: trace for (trace_order, fiber), trace in self.trace_templates.items()
                              if trace_order == order}
        if not templates_of_order:
            raise KeyError(f"No template available for order {order}")
        return templates_of_order



    def evaluate(self, order, fiber, wavelengths):
        """
        Evaluate the template of one order and fiber.

        Input:
            order:       echelle order number
            fiber:       fiber number
            wavelengths: wavelengths in the template frame [nm]

        Output:
            template flux at these wavelengths
        """

        return self.trace_templates[(order, fiber)](wavelengths)



    def available_traces(self):
        """
        List the orders and fibers for which a template is available.

        Output:
            sorted list of (order, fiber) tuples
        """

        return sorted(self.trace_templates.keys())



    @classmethod
    def create_template(cls, spectrum_paths: list[str], wavelength_paths: list[str],
                        index_reference_spectrum: int = None, num_iterations: int = 2, knots_per_pixel: float = 1.0,
                        continuum_degree: int = 3, clip_kappa: float = 5.0, max_clip_iterations: int = 3,
                        penalty: float = 1e-3, exclude_fibers: list = None, exclude_orders: list = None,
                        calibration_fiber: int = 1, verbose: bool = False) -> 'TemplateSpectrum':
        """
        Build a template by co-adding observed spectra (see the module documentation for the algorithm).

        Input:
            spectrum_paths:           paths to the FITS files with the 1D optimally extracted spectra (all orders and
                                      fibers). All of them are co-added into the template.
            wavelength_paths:         paths to the FITS files with the corresponding wavelengths, one per spectrum.
                                      The HDUs are matched with those of the spectrum file by name.
            index_reference_spectrum: index in spectrum_paths of the spectrum that defines the template frame and the
                                      initial template. Should be the one with the highest signal-to-noise ratio.
                                      If None, the spectrum with the highest total flux in the science fibers is taken.
            num_iterations:           number of times the radial velocities are measured and the spectra co-added
            knots_per_pixel:          number of B-spline knot intervals per pixel. About 1 resolves the spectrum
                                      as finely as it is sampled; use more for many spectra with a good spread in
                                      barycentric velocity, fewer for noisy data.
            continuum_degree:         degree of the Chebyshev polynomial p_n that matches the continuum of each
                                      spectrum to the template
            clip_kappa:               data points deviating more than clip_kappa times the (reduced chi-square
                                      scaled) noise from the template are rejected, both when co-adding and when
                                      measuring velocities. Also the threshold to reject deviating orders/fibers when
                                      combining their velocities.
            max_clip_iterations:      maximum number of fit-and-reject iterations per order/fiber
            penalty:                  strength of the second-order difference penalty on the B-spline coefficients,
                                      relative to the typical weight of the data per coefficient
            exclude_fibers:           fibers for which no template is made (the calibration fiber is always excluded)
            exclude_orders:           orders for which no template is made
            calibration_fiber:        number of the calibration fiber
            verbose:                  print progress information

        Output:
            TemplateSpectrum object
        """

        num_spectra = len(spectrum_paths)
        if len(wavelength_paths) != num_spectra:
            raise ValueError("Need exactly one wavelength file for each spectrum file.")
        if num_iterations < 1:
            raise ValueError("num_iterations must be at least 1.")

        excluded_fibers = set(exclude_fibers or []) | {calibration_fiber}
        excluded_orders = set(exclude_orders or [])

        with SpectrumCollection(spectrum_paths, wavelength_paths, excluded_fibers, excluded_orders) as spectra:

            # Choose the reference spectrum if not given. The template frame is the rest frame of this spectrum.

            if index_reference_spectrum is None:
                index_reference_spectrum = spectra.index_of_highest_flux()
            if verbose:
                print(f"Template construction: {num_spectra} spectra, {len(spectra.traces)} orders/fibers, "
                      f"reference spectrum: {spectrum_paths[index_reference_spectrum]}, flux uncertainties "
                      f"{'from the extraction' if spectra.has_errors else 'estimated from the data'}", flush=True)

            # Step 0: initial template = least-squares B-spline through the reference spectrum alone.
            # No velocity shift and no continuum polynomial: the reference spectrum defines the frame and the flux scale.

            trace_templates = {}
            for order, fiber in spectra.traces:
                wavelengths, flux, errors = spectra.read_trace(index_reference_spectrum, order, fiber)
                trace_templates[(order, fiber)] = coadd_trace([wavelengths], [flux], [errors], np.zeros(1), None,
                                                              knots_per_pixel, continuum_degree, clip_kappa,
                                                              max_clip_iterations, penalty)

            parameters = {"NITER": num_iterations, "KNOTPPIX": knots_per_pixel, "CONTDEG": continuum_degree,
                          "CLIPKAPP": clip_kappa, "CLIPITER": max_clip_iterations, "PENALTY": penalty,
                          "SPLDEG": SPLINE_DEGREE, "REFINDEX": index_reference_spectrum, "NSPECTRA": num_spectra,
                          "FLUXERR": spectra.has_errors}
            template = cls(trace_templates, spectrum_paths, wavelength_paths, index_reference_spectrum,
                           np.zeros((0, num_spectra)), parameters)

            velocities_per_iteration = []
            velocities = None

            for iteration in range(1, num_iterations + 1):

                # Step 1: radial velocity of each spectrum with respect to the current template. In the first iteration
                # the least-squares search starts from a cross-correlation estimate, afterwards from the previous value.

                velocities, uncertainties = measure_velocities(spectra, template, velocities, continuum_degree,
                                                               clip_kappa)
                velocities_per_iteration.append(velocities)
                if verbose:
                    print(f"  iteration {iteration}: velocities relative to the template frame [m/s]: "
                          f"{np.array2string(velocities, precision=1, max_line_width=200)}\n"
                          f"               uncertainties [m/s]: "
                          f"{np.array2string(uncertainties, precision=2, max_line_width=200)}", flush=True)

                # Step 2: co-add all spectra, order by order and fiber by fiber, using these velocities and the
                # current template (needed for the continuum polynomials).

                new_trace_templates = {}
                for order, fiber in spectra.traces:
                    wavelengths_per_spectrum, flux_per_spectrum, errors_per_spectrum = [], [], []
                    for ispectrum in range(num_spectra):
                        wavelengths, flux, errors = spectra.read_trace(ispectrum, order, fiber)
                        wavelengths_per_spectrum.append(wavelengths)
                        flux_per_spectrum.append(flux)
                        errors_per_spectrum.append(errors)
                    new_trace_templates[(order, fiber)] = coadd_trace(wavelengths_per_spectrum, flux_per_spectrum,
                                                                      errors_per_spectrum, velocities,
                                                                      template.trace_templates[(order, fiber)],
                                                                      knots_per_pixel, continuum_degree, clip_kappa,
                                                                      max_clip_iterations, penalty)

                template = cls(new_trace_templates, spectrum_paths, wavelength_paths, index_reference_spectrum,
                               np.array(velocities_per_iteration), parameters)

        return template



    def persist(self, output_fits_path: str):
        """
        Save the template to a FITS file (see the module documentation for the layout).

        Input:
            output_fits_path: path of the FITS file to write

        Output:
            None
        """

        primary_hdu = fits.PrimaryHDU()
        for keyword, value in self.parameters.items():
            primary_hdu.header[keyword] = value
        hdu_list = fits.HDUList([primary_hdu])

        for (order, fiber), trace in sorted(self.trace_templates.items()):
            table = fits.BinTableHDU.from_columns([
                fits.Column(name="coefficient", format="D", array=trace.coefficients),
                fits.Column(name="coefficient_error", format="D", array=trace.coefficient_errors),
                fits.Column(name="num_points", format="J", array=trace.num_points)])
            table.header["EXTNAME"] = f"order: {order}, fiber: {fiber}"     # Set directly, 'name=' would upper-case it
            table.header["LOGWSTRT"] = (trace.log_wavelength_start, "ln(lambda/nm) of the first knot")
            table.header["LOGWSTEP"] = (trace.log_wavelength_step, "Knot spacing in ln(lambda)")
            table.header["NREJECT"] = (trace.num_rejected, "Number of data points rejected as outliers")
            hdu_list.append(table)

        num_iterations = self.velocities_per_iteration.shape[0]
        columns = [fits.Column(name="spectrum_path", format=f"{max(len(p) for p in self.spectrum_paths)}A",
                               array=np.array(self.spectrum_paths)),
                   fits.Column(name="wavelength_path", format=f"{max(len(p) for p in self.wavelength_paths)}A",
                               array=np.array(self.wavelength_paths)),
                   fits.Column(name="is_reference", format="L",
                               array=np.arange(len(self.spectrum_paths)) == self.index_reference_spectrum)]
        for iteration in range(num_iterations):
            columns.append(fits.Column(name=f"velocity_iteration_{iteration + 1}", format="D",
                                       array=self.velocities_per_iteration[iteration]))
        input_table = fits.BinTableHDU.from_columns(columns)
        input_table.header["EXTNAME"] = INPUT_SPECTRA_TABLE_NAME
        hdu_list.append(input_table)

        hdu_list.writeto(output_fits_path, overwrite=True)



    @classmethod
    def from_saved_template(cls, template_input_path: str) -> 'TemplateSpectrum':
        """
        Read a template that was saved with persist().

        Input:
            template_input_path: path to the template FITS file

        Output:
            TemplateSpectrum object
        """

        with fits.open(template_input_path) as hdu_list:
            parameters = {keyword: hdu_list[0].header[keyword] for keyword in
                          ("NITER", "KNOTPPIX", "CONTDEG", "CLIPKAPP", "CLIPITER", "PENALTY", "SPLDEG", "REFINDEX",
                           "NSPECTRA", "FLUXERR") if keyword in hdu_list[0].header}

            trace_templates = {}
            for hdu in hdu_list[1:]:
                match = re.match(TRACE_NAME_PATTERN, hdu.header.get("EXTNAME", ""))
                if match is None:
                    continue
                order, fiber = int(match.group(1)), int(match.group(2))
                trace_templates[(order, fiber)] = TraceTemplate(hdu.header["LOGWSTRT"], hdu.header["LOGWSTEP"],
                                                                hdu.data["coefficient"], hdu.data["coefficient_error"],
                                                                hdu.data["num_points"], hdu.header.get("NREJECT", 0))

            input_table = hdu_list[INPUT_SPECTRA_TABLE_NAME].data
            spectrum_paths = [str(path).strip() for path in input_table["spectrum_path"]]
            wavelength_paths = [str(path).strip() for path in input_table["wavelength_path"]]
            index_reference_spectrum = int(np.flatnonzero(input_table["is_reference"])[0])
            velocity_columns = sorted((name for name in input_table.columns.names if name.startswith("velocity_iteration_")),
                                      key=lambda name: int(name.rsplit("_", 1)[1]))
            velocities_per_iteration = np.array([input_table[name] for name in velocity_columns])

        return cls(trace_templates, spectrum_paths, wavelength_paths, index_reference_spectrum,
                   velocities_per_iteration.reshape(len(velocity_columns), len(spectrum_paths)), parameters)





class SpectrumCollection:
    """
    Read access to the orders/fibers of a set of extracted spectra and their wavelengths.

    The FITS files are kept open (memory mapped), so that one order/fiber of all spectra can be read at a time,
    without holding all spectra in memory. Use as a context manager ("with SpectrumCollection(...) as spectra:"),
    so that the files are closed afterwards.
    """

    def __init__(self, spectrum_paths, wavelength_paths, excluded_fibers, excluded_orders):
        """
        Input:
            spectrum_paths:   paths to the FITS files with the 1D extracted spectra
            wavelength_paths: paths to the FITS files with the corresponding wavelengths
            excluded_fibers:  set of fiber numbers to ignore
            excluded_orders:  set of order numbers to ignore
        """

        self.spectrum_files = [fits.open(path, memmap=True) for path in spectrum_paths]
        self.wavelength_files = [fits.open(path, memmap=True) for path in wavelength_paths]

        # Map the name of each order/fiber table to its HDU index, separately for every file, so that the spectrum and
        # wavelength of an order/fiber are always matched by name, not by position.

        self.spectrum_hdu_index = [self._index_by_trace(hdu_list) for hdu_list in self.spectrum_files]
        self.wavelength_hdu_index = [self._index_by_trace(hdu_list) for hdu_list in self.wavelength_files]

        # The orders/fibers to process: those present in every spectrum and wavelength file, minus the excluded ones

        common_traces = set.intersection(*(set(index) for index in self.spectrum_hdu_index + self.wavelength_hdu_index))
        self.traces = sorted((order, fiber) for order, fiber in common_traces
                             if fiber not in excluded_fibers and order not in excluded_orders)

        # Flux uncertainties are used only if every spectrum file has them (column "spectrum_error"), so that all
        # spectra are weighted in the same way.

        self.has_errors = all(ERROR_COLUMN_NAME in hdu_list[index[self.traces[0]]].columns.names
                              for hdu_list, index in zip(self.spectrum_files, self.spectrum_hdu_index)) \
                          if self.traces else False



    @staticmethod
    def _index_by_trace(hdu_list):
        """
        Map (order, fiber) to the HDU index for all HDUs named "order: <order>, fiber: <fiber>".

        Input:
            hdu_list: an opened FITS file

        Output:
            dictionary {(order, fiber): HDU index}
        """

        index = {}
        for ihdu, hdu in enumerate(hdu_list):
            match = re.match(TRACE_NAME_PATTERN, hdu.header.get("EXTNAME", ""))
            if match is not None:
                index[(int(match.group(1)), int(match.group(2)))] = ihdu
        return index



    def read_trace(self, ispectrum, order, fiber):
        """
        Read the wavelengths, fluxes and flux uncertainties of one order/fiber of one spectrum, without the pixels
        that have no valid value (NaN).

        Input:
            ispectrum: index of the spectrum
            order:     echelle order number
            fiber:     fiber number

        Output:
            wavelengths: [nm]
            flux:        flux, same length as wavelengths
            errors:      flux uncertainties, same length as wavelengths, or None if not all spectra have them
        """

        table = self.spectrum_files[ispectrum][self.spectrum_hdu_index[ispectrum][(order, fiber)]].data
        flux = np.array(table["spectrum"], dtype=float)
        wavelengths = np.array(self.wavelength_files[ispectrum][self.wavelength_hdu_index[ispectrum][(order, fiber)]]
                               .data["wavelength"], dtype=float)
        is_valid = np.isfinite(flux) & np.isfinite(wavelengths)

        if self.has_errors:
            errors = np.array(table[ERROR_COLUMN_NAME], dtype=float)
            is_valid &= np.isfinite(errors) & (errors > 0)
            return wavelengths[is_valid], flux[is_valid], errors[is_valid]
        else:
            return wavelengths[is_valid], flux[is_valid], None



    def index_of_highest_flux(self):
        """
        Index of the spectrum with the highest total flux in the selected orders/fibers. For spectra of the same star
        taken with the same instrument this is the one with the highest signal-to-noise ratio.

        Output:
            index of the spectrum
        """

        total_flux = [sum(np.sum(self.read_trace(ispectrum, order, fiber)[1]) for order, fiber in self.traces)
                      for ispectrum in range(len(self.spectrum_files))]
        return int(np.argmax(total_flux))



    def close(self):
        """Close all FITS files."""

        for hdu_list in self.spectrum_files + self.wavelength_files:
            hdu_list.close()



    def __enter__(self):
        """Enter the context: return the collection itself."""
        return self



    def __exit__(self, exception_type, exception_value, traceback):
        """Leave the context: close the files."""
        self.close()





def measure_velocities(spectra, template, initial_velocities, continuum_degree, clip_kappa,
                       velocity_step=50.0, search_margin=3000.0):
    """
    Measure the radial velocity of each spectrum with respect to the template (Step 1 in the module documentation).

    For every order/fiber the velocity is found with the least-squares method of dopplerVelocityEstimation.py
    (chi-square on a velocity grid, continuum polynomial fitted at each grid point, parabola through the minimum).
    The velocities of all orders/fibers of one spectrum are then combined into one value:
        - orders/fibers whose velocity deviates more than clip_kappa robust standard deviations from the median
          are rejected. A single order/fiber in which the search ended in a wrong local minimum would otherwise
          dominate the result, because such a minimum can be narrow and get a very small formal error;
        - the remaining ones are averaged with weights 1/variance (Eq. 14 of Zechmeister et al. 2018), and the
          uncertainty is computed from their weighted scatter (Eq. 15).

    Input:
        spectra:            SpectrumCollection with the spectra and the orders/fibers to use
        template:           TemplateSpectrum
        initial_velocities: starting values of the least-squares search, one per spectrum [m/s]. If None, the median
                            over all orders/fibers of a cross-correlation estimate is used.
        continuum_degree:   degree of the continuum polynomial fitted together with the velocity
        clip_kappa:         rejection threshold, in robust standard deviations, for deviating pixels and for
                            deviating orders/fibers
        velocity_step:      step of the velocity grid of the least-squares search [m/s]
        search_margin:      pixels that would fall outside the template's wavelength range when shifted by the
                            initial velocity +- this margin are not used [m/s]

    Output:
        velocities:  array with the radial velocity of each spectrum relative to the template frame [m/s]
        uncertainty: array with the corresponding uncertainties [m/s]
    """

    num_spectra = len(spectra.spectrum_files)
    velocities = np.zeros(num_spectra)
    uncertainties = np.zeros(num_spectra)

    for ispectrum in range(num_spectra):

        # Starting value: cross-correlation in every order/fiber, then the median over all of them

        if initial_velocities is None:
            ccf_velocities = []
            for order, fiber in spectra.traces:
                wavelengths, flux, errors = spectra.read_trace(ispectrum, order, fiber)
                ccf_velocities.append(doppler_velocity_from_ccf_for_one_trace(wavelengths, flux,
                                                                              template.evaluate(order, fiber, wavelengths)))
            initial_velocity = float(np.median(ccf_velocities))
        else:
            initial_velocity = float(initial_velocities[ispectrum])

        # Least-squares velocity of every order/fiber

        trace_velocities, trace_variances = [], []
        for order, fiber in spectra.traces:
            wavelengths, flux, errors = spectra.read_trace(ispectrum, order, fiber)
            result = measure_trace_velocity(wavelengths, flux, errors, template.trace_templates[(order, fiber)],
                                            initial_velocity, velocity_step, continuum_degree, search_margin,
                                            clip_kappa)
            if result is not None:
                trace_velocities.append(result[0])
                trace_variances.append(result[1])

        if len(trace_velocities) < 2:
            raise RuntimeError(f"Radial velocity estimation failed for {spectra.spectrum_files[ispectrum].filename()}")
        trace_velocities = np.array(trace_velocities)
        trace_variances = np.array(trace_variances)

        # Reject deviating orders/fibers, then take the weighted mean of the others

        deviations = trace_velocities - np.median(trace_velocities)
        scatter = max(robust_standard_deviation(deviations), np.sqrt(np.median(trace_variances)))
        is_used = np.abs(deviations) <= clip_kappa * scatter
        weights = 1.0 / trace_variances[is_used]
        velocities[ispectrum] = np.sum(weights * trace_velocities[is_used]) / np.sum(weights)
        weighted_variance = np.sum(weights * (trace_velocities[is_used] - velocities[ispectrum])**2) / np.sum(weights)
        uncertainties[ispectrum] = np.sqrt(weighted_variance / max(np.sum(is_used) - 1, 1))

    return velocities, uncertainties





def measure_trace_velocity(wavelengths, flux, errors, trace_template, initial_velocity, velocity_step,
                           continuum_degree, search_margin, clip_kappa):
    """
    Radial velocity of one order/fiber of one spectrum with respect to the template.

    Input:
        wavelengths:      wavelengths of the pixels [nm]
        flux:             observed flux
        errors:           flux uncertainties, or None to give all pixels the same weight
        trace_template:   TraceTemplate of this order/fiber
        initial_velocity: starting value of the search [m/s]
        velocity_step:    step of the velocity grid [m/s]
        continuum_degree: degree of the continuum polynomial
        search_margin:    see measure_velocities() [m/s]
        clip_kappa:       pixels deviating more than clip_kappa robust standard deviations from the best fit are
                          rejected

    Output:
        (velocity, variance) in [m/s] and [(m/s)^2], or None if the search failed
    """

    # Only use pixels that remain within the wavelength range of the template while the search explores velocities
    # around the starting value. Outside that range the template is not constrained by data.

    minimum_wavelength, maximum_wavelength = trace_template.wavelength_range()
    lowest_shift = 1.0 + (initial_velocity - search_margin) / SPEED_OF_LIGHT
    highest_shift = 1.0 + (initial_velocity + search_margin) / SPEED_OF_LIGHT
    is_inside = (wavelengths / highest_shift >= minimum_wavelength) & (wavelengths / lowest_shift <= maximum_wavelength)
    num_parameters = continuum_degree + 1
    if np.sum(is_inside) < 10 * num_parameters:
        return None
    flux_scale = np.median(flux[is_inside])
    wavelengths, flux = wavelengths[is_inside], flux[is_inside] / flux_scale
    errors = np.ones_like(flux) if errors is None else errors[is_inside] / flux_scale

    # Fit, reject outlying pixels (cosmic hits, bad pixels), and fit again with these pixels at zero weight
    # (Eqs. 12-13 of Zechmeister et al. 2018). Unrejected, a handful of cosmic hits can increase the velocity scatter
    # of an order several times. Each pixel is weighted with 1 / error^2.

    weights = 1.0 / errors**2
    for iteration in range(2):
        result = doppler_velocity_from_lstsq_for_one_trace(wavelengths, flux, weights, trace_template, initial_velocity,
                                                           delta_vrad=velocity_step, polynomial_degree=continuum_degree)
        if result is None:
            return None
        velocity, variance, chisquare, continuum_coefficients = result
        if iteration == 0:
            model = chebyshev.chebval(wavelengths, continuum_coefficients)                                             \
                    * trace_template(wavelengths / (1.0 + velocity / SPEED_OF_LIGHT))
            normalised_residuals = (flux - model) / errors
            is_used = np.abs(normalised_residuals) <= clip_kappa * robust_standard_deviation(normalised_residuals)
            weights = np.where(is_used, 1.0 / errors**2, 0.0)
            initial_velocity = velocity

    # Scale the variance from the chi-square curvature by the reduced chi-square (Zechmeister et al. 2018, Sect. 2.1).
    # Without flux uncertainties (unit weights) this is what turns it into (m/s)^2; with uncertainties the reduced
    # chi-square should be close to 1, and the scaling corrects for uncertainties that are somewhat off.

    reduced_chisquare = chisquare / (np.sum(weights > 0) - num_parameters - 1)
    variance = variance * reduced_chisquare
    if not (np.isfinite(velocity) and np.isfinite(variance) and variance > 0):
        return None
    return velocity, variance





def coadd_trace(wavelengths_per_spectrum, flux_per_spectrum, errors_per_spectrum, velocities, current_template,
                knots_per_pixel, continuum_degree, clip_kappa, max_clip_iterations, penalty):
    """
    Co-add one order/fiber of several spectra into one template B-spline (Step 2 in the module documentation).

    Input:
        wavelengths_per_spectrum: list with the wavelengths of each spectrum [nm]
        flux_per_spectrum:        list with the fluxes of each spectrum
        errors_per_spectrum:      list with the flux uncertainties of each spectrum. If any of them is None, the noise
                                  of each spectrum is estimated from the data instead.
        velocities:               radial velocity of each spectrum relative to the template frame [m/s]
        current_template:         TraceTemplate used to fit the continuum polynomial of each spectrum. If None
                                  (initial template from a single spectrum), no continuum polynomial is fitted.
        knots_per_pixel:          number of knot intervals per pixel
        continuum_degree:         degree of the continuum polynomial of each spectrum
        clip_kappa:               outlier rejection threshold
        max_clip_iterations:      maximum number of fit-and-reject iterations
        penalty:                  relative strength of the smoothness penalty, see fit_penalised_bspline()

    Output:
        TraceTemplate
    """

    use_errors = all(errors is not None for errors in errors_per_spectrum)
    log_wavelengths_all, normalised_flux_all, continuum_all, errors_all = [], [], [], []

    for wavelengths, flux, errors, velocity in zip(wavelengths_per_spectrum, flux_per_spectrum, errors_per_spectrum,
                                                   velocities):

        # Scale the flux (and its uncertainty) to a median of 1, so that the template has a flux scale of order unity
        # and all spectra start at a comparable level.

        flux_scale = np.median(flux)
        flux = flux / flux_scale
        if use_errors:
            errors_all.append(errors / flux_scale)

        # (a) Shift into the template frame: Eq. (1) gives F at lambda' = lambda / (1 + v/c).
        #     The template is a function of ln(lambda'), which for a Doppler shift is a constant offset.

        log_wavelengths = np.log(wavelengths) - np.log1p(velocity / SPEED_OF_LIGHT)

        # (b) Continuum polynomial: least-squares fit of flux = p * F, i.e. of flux / F with weights F^2,
        #     as a Chebyshev polynomial in the wavelength scaled to [-1, 1].

        if current_template is None:
            continuum = np.ones_like(flux)
        else:
            continuum = fit_continuum(wavelengths, flux, current_template.evaluate_log(log_wavelengths), continuum_degree)

        log_wavelengths_all.append(log_wavelengths)
        normalised_flux_all.append(flux / continuum)
        continuum_all.append(continuum)

    log_wavelengths = np.concatenate(log_wavelengths_all)
    normalised_flux = np.concatenate(normalised_flux_all)
    continuum = np.concatenate(continuum_all)
    spectrum_index = np.repeat(np.arange(len(log_wavelengths_all)), [len(x) for x in log_wavelengths_all])

    # Uniform knots in ln(lambda) over the range covered by the data, about knots_per_pixel knot intervals per pixel
    # of one spectrum.

    pixels_per_spectrum = np.median([len(wavelengths) for wavelengths in wavelengths_per_spectrum])
    num_intervals = max(int(round(knots_per_pixel * pixels_per_spectrum)), 1)
    log_wavelength_min, log_wavelength_max = log_wavelengths.min(), log_wavelengths.max()
    log_wavelength_step = (log_wavelength_max - log_wavelength_min) / num_intervals
    log_wavelength_start = log_wavelength_min - SPLINE_DEGREE * log_wavelength_step
    num_coefficients = num_intervals + SPLINE_DEGREE
    knots = uniform_knot_vector(log_wavelength_start, log_wavelength_step, num_coefficients)

    # (c) Flux uncertainty sigma of each pixel, giving the weight w = 1 / sigma^2.
    #     If the extraction did not provide uncertainties, estimate one noise level per spectrum in this order/fiber:
    #     first co-add with the same noise level for all spectra (weights p^2), then take the robust scatter of each
    #     spectrum's flux residuals, flux - p * F, as its noise.

    weights = continuum**2
    if use_errors:
        weights /= np.concatenate(errors_all)**2
    elif len(log_wavelengths_all) > 1:
        coefficients = fit_penalised_bspline(log_wavelengths, normalised_flux, weights, log_wavelength_start,
                                             log_wavelength_step, num_coefficients, penalty)[0]
        flux_residuals = (normalised_flux - BSpline(knots, coefficients, SPLINE_DEGREE)(log_wavelengths)) * continuum
        for ispectrum in range(len(log_wavelengths_all)):
            is_this_spectrum = spectrum_index == ispectrum
            noise = max(robust_standard_deviation(flux_residuals[is_this_spectrum]), 1e-12)
            weights[is_this_spectrum] /= noise**2

    # (d) Eq. (2): the normalised fluxes f/p are fitted with weights p^2 / sigma^2.
    # (e) Fit, reject outliers, refit. A point is an outlier if its normalised residual (residual / noise) exceeds
    #     clip_kappa times the square root of the reduced chi-square, i.e. kappa times the actual scatter.

    is_used = np.ones(len(normalised_flux), dtype=bool)
    for clip_iteration in range(max(max_clip_iterations, 1)):
        coefficients, coefficient_errors, num_points = fit_penalised_bspline(
            log_wavelengths[is_used], normalised_flux[is_used], weights[is_used],
            log_wavelength_start, log_wavelength_step, num_coefficients, penalty)
        spline = BSpline(knots, coefficients, SPLINE_DEGREE)
        normalised_residuals = (normalised_flux - spline(log_wavelengths)) * np.sqrt(weights)
        reduced_chisquare = np.mean(normalised_residuals[is_used]**2)
        new_is_used = np.abs(normalised_residuals) <= clip_kappa * np.sqrt(reduced_chisquare)
        if np.array_equal(new_is_used, is_used):
            break
        is_used = new_is_used

    return TraceTemplate(log_wavelength_start, log_wavelength_step, coefficients, coefficient_errors, num_points,
                         num_rejected=int(np.sum(~is_used)))





def fit_continuum(wavelengths, flux, template_flux, degree):
    """
    Fit the continuum polynomial p of Eq. (1): the least-squares solution of flux = p * template_flux.
    Writing the residuals as template_flux * (flux / template_flux - p), this is a polynomial fit to
    flux / template_flux with weights template_flux^2.

    Input:
        wavelengths:   wavelengths of the pixels [nm]
        flux:          observed flux
        template_flux: template evaluated at the (Doppler-shifted) wavelengths of the pixels
        degree:        degree of the Chebyshev polynomial

    Output:
        continuum: the fitted polynomial evaluated at each pixel
    """

    # Scale the wavelengths to [-1, 1], where Chebyshev polynomials are well-conditioned
    scaled_wavelengths = 2.0 * (wavelengths - wavelengths.min()) / (wavelengths.max() - wavelengths.min()) - 1.0

    # Pixels where the template is (close to) zero carry no information on the continuum and would divide by zero
    is_usable = template_flux > 1e-3 * np.median(np.abs(template_flux))

    # Fit, then reject pixels deviating more than 5 robust standard deviations (cosmic hits, bad pixels), and refit.
    # Without this, a few wild pixels can tilt the polynomial of an entire order.
    for iteration in range(2):
        coefficients = chebyshev.chebfit(scaled_wavelengths[is_usable], flux[is_usable] / template_flux[is_usable],
                                         degree, w=template_flux[is_usable])      # chebfit weights the unsquared residuals
        continuum = chebyshev.chebval(scaled_wavelengths, coefficients)
        residuals = flux - continuum * template_flux
        is_usable &= np.abs(residuals) <= 5.0 * robust_standard_deviation(residuals[is_usable])
    return continuum





def uniform_knot_vector(log_wavelength_start, log_wavelength_step, num_coefficients):
    """
    Knot vector of a cubic B-spline with uniformly spaced knots.

    Input:
        log_wavelength_start: position of the first knot
        log_wavelength_step:  distance between consecutive knots
        num_coefficients:     number of B-spline coefficients (= number of basis functions)

    Output:
        array with num_coefficients + 4 knots
    """

    return log_wavelength_start + log_wavelength_step * np.arange(num_coefficients + SPLINE_DEGREE + 1)





def fit_penalised_bspline(x, values, weights, knot_start, knot_step, num_coefficients, penalty):
    """
    Weighted least-squares fit of a cubic B-spline with uniform knots, with a small second-order difference penalty
    on the coefficients (a P-spline). Minimises

        sum_i w_i (y_i - sum_k b_k B_k(x_i))^2  +  lambda * sum_k (b_k - 2 b_(k+1) + b_(k+2))^2

    The penalty keeps the coefficients of knot intervals without data defined (it then interpolates smoothly between
    neighbouring coefficients). lambda = penalty * the median diagonal element of the data part of the normal matrix,
    so that penalty is relative to the typical weight of the data per coefficient.

    Every point x_i overlaps only 4 consecutive basis functions, so the normal matrix is banded with 3 super-diagonals
    and is solved with a banded Cholesky decomposition in a time proportional to the number of coefficients.

    Input:
        x:                positions of the data points (here: ln wavelength), within the base interval of the spline
        values:           data values y_i
        weights:          weights w_i (1 / variance)
        knot_start:       position of the first knot
        knot_step:        distance between knots
        num_coefficients: number of B-spline coefficients
        penalty:          relative penalty strength (0 = no penalty)

    Output:
        coefficients:       B-spline coefficients b_k
        coefficient_errors: 1 / sqrt(sum_i w_i B_k(x_i)), the approximate uncertainty of b_k that ignores the
                            covariances (Eq. 18 of Zechmeister et al. 2018)
        num_points:         number of data points within the support of each basis function
    """

    knots = uniform_knot_vector(knot_start, knot_step, num_coefficients)

    # Rounding can put the extreme points a hair outside the base interval of the spline; move them back inside.
    x = np.clip(x, knots[SPLINE_DEGREE], knots[num_coefficients])

    # Sparse design matrix: element (i, k) is B_k(x_i), with only 4 non-zero elements per row.
    design_matrix = BSpline.design_matrix(x, knots, SPLINE_DEGREE).tocsr()

    # Normal equations (D^T W D) b = D^T W y, stored in the "upper banded" form expected by solveh_banded:
    # row (3 - j) holds the j-th super-diagonal.
    normal_matrix = (design_matrix.T @ design_matrix.multiply(weights[:, None])).tocsr()
    right_hand_side = design_matrix.T @ (weights * values)
    banded_matrix = np.zeros((SPLINE_DEGREE + 1, num_coefficients))
    for offset in range(SPLINE_DEGREE + 1):
        banded_matrix[SPLINE_DEGREE - offset, offset:] = normal_matrix.diagonal(offset)

    # Add the penalty lambda * P^T P, where P takes second differences of the coefficients (bandwidth 2).
    if penalty > 0:
        data_diagonal = banded_matrix[SPLINE_DEGREE]
        penalty_strength = penalty * np.median(data_diagonal[data_diagonal > 0])
        second_differences = sparse.diags([1.0, -2.0, 1.0], [0, 1, 2], shape=(num_coefficients - 2, num_coefficients))
        penalty_matrix = (second_differences.T @ second_differences).tocsr()
        for offset in range(3):
            banded_matrix[SPLINE_DEGREE - offset, offset:] += penalty_strength * penalty_matrix.diagonal(offset)

    coefficients = solveh_banded(banded_matrix, right_hand_side)

    # Per-coefficient diagnostics
    weight_per_coefficient = design_matrix.T @ weights
    with np.errstate(divide="ignore"):
        coefficient_errors = 1.0 / np.sqrt(weight_per_coefficient)
    num_points = np.asarray((design_matrix > 0).sum(axis=0)).ravel()

    return coefficients, coefficient_errors, num_points





def robust_standard_deviation(values):
    """
    Standard deviation estimated from the median absolute deviation, insensitive to outliers.

    Input:
        values: 1D array

    Output:
        1.4826 * median(|values - median(values)|)
    """

    return 1.4826 * np.median(np.abs(values - np.median(values)))
