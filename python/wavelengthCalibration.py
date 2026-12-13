"""
Wavelength calibration

Derives one global wavelength solution from the ThAr lines fitted in the calibration fiber of the master ThAr
spectrum, and evaluates it at the along-order pixel coordinates of each extracted spectrum.

Following Bauer et al. (2015), the model is not the wavelength itself but order * wavelength, as a function of the
along-order pixel coordinate and the order number. By the grating equation this product varies smoothly over the CCD.
It is modelled with a 2D Chebyshev polynomial in the normalised pixel coordinate and the normalised order number,
including all terms up to a given total degree. ThAr lines that deviate too much from the fit are iteratively rejected.

Current limitations (see also the TODO in WavelengthCalibration):
  - the solution is derived from the calibration fiber and applied to all fibers, although the science fibers are
    shifted along the order by up to ~2 pixels with respect to the calibration fiber;
  - the simultaneous etalon spectra are not yet used, so instrumental drifts after the ThAr exposure are not corrected;
  - orders without ThAr lines (currently 33-39) rely on extrapolation of the polynomial.
"""

import re
import numpy as np
from numpy.polynomial import chebyshev
from astropy.io import fits



SPEED_OF_LIGHT = 299792458.0                                      # [m/s]
THAR_TABLE_NAME = "ThAr lines fitting results"                    # Name of the HDU with the fitted ThAr lines





class WavelengthCalibration:
    """
    Class that performs a wavelength calibration: wavelength as a function of the along-order pixel coordinate.

    TODO: - derive a solution for each fiber, as the fibers are shifted with respect to each other along the order
          - use the etalon peaks in the calibration fiber to track the instrumental drift of each exposure
    """

    def __init__(self, polynomial_degree=6, clip_sigma=4.0, max_iterations=20, max_error_center=0.05,
                 max_error_sigma=0.2, num_rows=10560, lowest_order=33, highest_order=98):
        """
        Input:
            polynomial_degree:  maximum total degree (pixel degree + order degree) of the 2D Chebyshev polynomial
            clip_sigma:         ThAr lines with a residual larger than this many times the robust scatter of the
                                residuals are rejected, iteratively
            max_iterations:     maximum number of rejection iterations
            max_error_center:   ThAr lines with a larger uncertainty on their fitted center [pix] are not used
            max_error_sigma:    ThAr lines with a larger uncertainty on their fitted width [pix] are not used
            num_rows:           number of CCD rows; the pixel coordinate 0 ... num_rows-1 is mapped onto [-1, 1]
            lowest_order:       lowest echelle order number on the CCD; the order range is mapped onto [-1, 1]
            highest_order:      highest echelle order number on the CCD
        """

        self.polynomial_degree = polynomial_degree
        self.clip_sigma = clip_sigma
        self.max_iterations = max_iterations
        self.max_error_center = max_error_center
        self.max_error_sigma = max_error_sigma
        self.num_rows = num_rows
        self.lowest_order = lowest_order
        self.highest_order = highest_order



    def run(self, one_dim_optimal_extracted_paths: list[str], etalon_peak_parameters_paths: list[str],
            thar_peak_parameters_path: str, output_paths: list[str]):
        """
        Derive the wavelength solution from the ThAr lines and write the wavelengths of each extracted spectrum.

        Input:
            one_dim_optimal_extracted_paths: list of paths to the FITS files containing the 1D optimally extracted orders,
                                             the same files which served as input to fit the etalon peaks in fiber 1.
            etalon_peak_parameters_paths:    list of paths of the FITS files containing the fitted etalon peak parameters.
                                             Not used yet.
            thar_peak_parameters_path:       path to the FITS file containing the fitted ThAr peak parameters
            output_paths:                    list of paths of the FITS files to which the wavelengths will be written,
                                             one for each file in one_dim_optimal_extracted_paths.

        Output:
            For each extracted spectrum file, a FITS file with
              - for each HDU of the input file, an HDU with the same index and name, with columns 'x_pixel' and
                'wavelength' [nm];
              - an HDU 'WAVELENGTH_SOLUTION' with the ThAr lines, their residuals with respect to the solution and
                whether they were used, and a header with the normalisations and statistics of the fit;
              - an HDU 'COEFFICIENTS' with the Chebyshev coefficients of the solution.
        """

        thar_lines = self.read_thar_lines(thar_peak_parameters_path)
        solution = self.fit_wavelength_solution(thar_lines)

        solution_hdus = self.solution_hdus(thar_lines, solution)

        for one_dim_optimal_extracted_path, output_path in zip(one_dim_optimal_extracted_paths, output_paths):

            output_hdu_list = fits.HDUList([fits.PrimaryHDU()])

            with fits.open(one_dim_optimal_extracted_path) as input_hdu_list:
                for input_hdu in input_hdu_list[1:]:

                    table_name = input_hdu.header['EXTNAME']
                    match = re.match(r'order: (\d+), fiber: (\d+)', table_name)
                    if match is None:
                        raise ValueError(f"Unexpected HDU name '{table_name}' in {one_dim_optimal_extracted_path}")
                    order = int(match.group(1))

                    pixel_coordinates = np.array(input_hdu.data['x_pixel'], dtype=float)
                    wavelengths = self.evaluate(solution["coefficients"], pixel_coordinates,
                                                np.full_like(pixel_coordinates, order))

                    table_header = fits.Header()
                    table_header['EXTNAME'] = table_name                  # Set directly, 'name=' would upper-case it
                    columns = fits.ColDefs([fits.Column(name='x_pixel', format='D', array=pixel_coordinates),
                                            fits.Column(name='wavelength', format='D', array=wavelengths)])
                    output_hdu_list.append(fits.BinTableHDU.from_columns(columns=columns, header=table_header))

            output_hdu_list.extend([hdu.copy() for hdu in solution_hdus])
            output_hdu_list.writeto(output_path, overwrite=True)



    def read_thar_lines(self, thar_peak_parameters_path):
        """
        Read the fitted ThAr lines, and keep those with sufficiently precise positions and widths.

        Input:
            thar_peak_parameters_path: path to the FITS file containing the fitted ThAr peak parameters

        Output:
            dictionary with arrays 'order', 'center' [pix], 'error_center' [pix] and 'wavelength' [nm] (the literature
            wavelength) of the selected lines
        """

        with fits.open(thar_peak_parameters_path) as hdu_list:
            table = hdu_list[THAR_TABLE_NAME].data
            is_precise = (table['err_center'] < self.max_error_center) & (table['err_sigma'] < self.max_error_sigma)
            return {"order": np.array(table['order'][is_precise], dtype=int),
                    "center": np.array(table['center'][is_precise], dtype=float),
                    "error_center": np.array(table['err_center'][is_precise], dtype=float),
                    "wavelength": np.array(table['lambda_literature'][is_precise], dtype=float)}



    def normalised_coordinates(self, pixel_coordinates, orders):
        """
        Map the pixel coordinates and order numbers onto [-1, 1], the domain of the Chebyshev polynomials.

        Input:
            pixel_coordinates: along-order pixel coordinates
            orders:            echelle order numbers

        Output:
            normalised_pixel:  2 * pixel / (num_rows - 1) - 1
            normalised_order:  2 * (order - lowest_order) / (highest_order - lowest_order) - 1
        """

        normalised_pixel = 2.0 * np.asarray(pixel_coordinates, dtype=float) / (self.num_rows - 1) - 1.0
        normalised_order = (2.0 * (np.asarray(orders, dtype=float) - self.lowest_order)
                            / (self.highest_order - self.lowest_order) - 1.0)
        return normalised_pixel, normalised_order



    def polynomial_terms(self):
        """
        List the terms of the 2D polynomial: all combinations of degrees with pixel degree + order degree <= the
        maximum total degree.

        Output:
            list of (pixel_degree, order_degree) tuples
        """

        return [(pixel_degree, total_degree - pixel_degree)
                for total_degree in range(self.polynomial_degree + 1)
                for pixel_degree in range(total_degree, -1, -1)]



    def design_matrix(self, pixel_coordinates, orders):
        """
        Design matrix of the 2D Chebyshev polynomial: one column T_i(normalised pixel) * T_j(normalised order) for each
        term (i, j) of polynomial_terms().

        Input:
            pixel_coordinates: along-order pixel coordinates
            orders:            echelle order numbers

        Output:
            design matrix of shape (number of points, number of terms)
        """

        normalised_pixel, normalised_order = self.normalised_coordinates(pixel_coordinates, orders)
        pixel_polynomials = chebyshev.chebvander(normalised_pixel, self.polynomial_degree)
        order_polynomials = chebyshev.chebvander(normalised_order, self.polynomial_degree)
        return np.column_stack([pixel_polynomials[:, pixel_degree] * order_polynomials[:, order_degree]
                                for pixel_degree, order_degree in self.polynomial_terms()])



    def evaluate(self, coefficients, pixel_coordinates, orders):
        """
        Evaluate the wavelength solution.

        Input:
            coefficients:      Chebyshev coefficients of order * wavelength, see fit_wavelength_solution()
            pixel_coordinates: along-order pixel coordinates
            orders:            echelle order number of each pixel coordinate

        Output:
            wavelengths [nm]
        """

        return self.design_matrix(pixel_coordinates, orders) @ coefficients / np.asarray(orders, dtype=float)



    def fit_wavelength_solution(self, thar_lines):
        """
        Least-squares fit of order * wavelength as a 2D Chebyshev polynomial of pixel coordinate and order, iteratively
        rejecting lines that deviate more than clip_sigma times the robust scatter of the residuals. The residuals are
        expressed as velocities (relative residual in wavelength times c), the natural unit for radial velocities.

        Input:
            thar_lines: dictionary with arrays 'order', 'center' and 'wavelength', see read_thar_lines()

        Output:
            dictionary with:
                coefficients:         Chebyshev coefficients, in the order of polynomial_terms() [nm]
                residual_velocities:  (solution - literature) / literature * c for each line [m/s]
                is_used:              boolean array, True for the lines used in the final fit
                robust_scatter:       robust standard deviation of the residuals of the used lines [m/s]
                rms:                  root mean square of the residuals of the used lines [m/s]
                num_iterations:       number of rejection iterations
        """

        design_matrix = self.design_matrix(thar_lines["center"], thar_lines["order"])
        order_times_wavelength = thar_lines["order"] * thar_lines["wavelength"]
        is_used = np.ones(len(order_times_wavelength), dtype=bool)

        for iteration in range(1, self.max_iterations + 1):
            coefficients = np.linalg.lstsq(design_matrix[is_used], order_times_wavelength[is_used], rcond=None)[0]
            residual_velocities = (design_matrix @ coefficients / order_times_wavelength - 1.0) * SPEED_OF_LIGHT
            robust_scatter = robust_standard_deviation(residual_velocities[is_used])
            new_is_used = np.abs(residual_velocities) < self.clip_sigma * robust_scatter
            if np.array_equal(new_is_used, is_used):
                break
            is_used = new_is_used

        return {"coefficients": coefficients, "residual_velocities": residual_velocities, "is_used": is_used,
                "robust_scatter": robust_scatter, "rms": np.sqrt(np.mean(residual_velocities[is_used] ** 2)),
                "num_iterations": iteration}



    def solution_hdus(self, thar_lines, solution):
        """
        Create the FITS HDUs that document the wavelength solution.

        Input:
            thar_lines: dictionary with the ThAr lines, see read_thar_lines()
            solution:   dictionary with the fit results, see fit_wavelength_solution()

        Output:
            list with two BinTableHDUs: 'WAVELENGTH_SOLUTION' (the ThAr lines and their residuals) and
            'COEFFICIENTS' (the Chebyshev coefficients)
        """

        lines_table = fits.BinTableHDU.from_columns([
            fits.Column(name='order', format='J', array=thar_lines["order"]),
            fits.Column(name='center', format='D', array=thar_lines["center"]),
            fits.Column(name='err_center', format='D', array=thar_lines["error_center"]),
            fits.Column(name='lambda_literature', format='D', array=thar_lines["wavelength"]),
            fits.Column(name='residual_velocity', format='D', array=solution["residual_velocities"]),
            fits.Column(name='used', format='L', array=solution["is_used"])])
        header = lines_table.header
        header['EXTNAME'] = "WAVELENGTH_SOLUTION"
        # A comment fits on the 80-character card only if it has at most 47 characters (astropy truncates longer
        # ones with a warning). The formulas therefore go into COMMENT cards, each at most 72 characters.
        header['DEGREE'] = (self.polynomial_degree, "Max. total degree of the 2D Chebyshev polynom.")
        header['NUMROWS'] = (self.num_rows, "Number of rows, for t (see COMMENT)")
        header['ORDERMIN'] = (self.lowest_order, "Lowest order, for u (see COMMENT)")
        header['ORDERMAX'] = (self.highest_order, "Highest order, for u (see COMMENT)")
        header['NLINES'] = (len(solution["is_used"]), "Number of ThAr lines passing the precision cuts")
        header['NUSED'] = (int(solution["is_used"].sum()), "Number of ThAr lines used in the final fit")
        header['CLIPSIG'] = (self.clip_sigma, "Rejection threshold [robust sigma]")
        header['NITER'] = (solution["num_iterations"], "Number of rejection iterations")
        header['RMS'] = (solution["rms"], "RMS of the residuals of the used lines [m/s]")
        header['ROBSTD'] = (solution["robust_scatter"], "Robust stdev of the used lines' residuals [m/s]")
        header.add_comment("order * wavelength [nm] = sum_k coefficient_k T_i(t) T_j(u),")
        header.add_comment("with the coefficients and degrees (i, j) in the COEFFICIENTS HDU,")
        header.add_comment("t = 2 x / (NUMROWS - 1) - 1 for pixel row x, and")
        header.add_comment("u = 2 (m - ORDERMIN) / (ORDERMAX - ORDERMIN) - 1 for order m.")

        terms = np.array(self.polynomial_terms())
        coefficients_table = fits.BinTableHDU.from_columns([
            fits.Column(name='pixel_degree', format='J', array=terms[:, 0]),
            fits.Column(name='order_degree', format='J', array=terms[:, 1]),
            fits.Column(name='coefficient', format='D', array=solution["coefficients"])])
        coefficients_table.header['EXTNAME'] = "COEFFICIENTS"

        return [lines_table, coefficients_table]





def robust_standard_deviation(values):
    """
    Standard deviation estimated from the median absolute deviation, insensitive to outliers.

    Input:
        values: 1D array

    Output:
        1.4826 * median(|values - median(values)|)
    """

    return 1.4826 * np.median(np.abs(values - np.median(values)))
