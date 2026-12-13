"""
Etalon drift measurement

Measures the instrumental drift of each exposure from the etalon spectrum recorded simultaneously in the
calibration fiber (fiber 1), relative to reference etalon exposures taken together with the ThAr exposures that
define the wavelength solution.

Model
-----
If the spectrograph moves (temperature, pressure), the etalon peaks move on the detector together with the stellar
lines. For each etalon peak k of order m the drift is the pixel shift

    delta_x_k = x_k(frame) - x_k(reference)

which is modelled with one smooth function for the whole detector:

    delta_x(x, m) = sum_ij c_ij T_i(t) T_j(u)  +  sum_b sum_j d_bj H(x - x_b) T_j(u)

- T are Chebyshev polynomials, t the along-order pixel coordinate and u the order number, both scaled to [-1, 1].
  Read per order, the first sum is a polynomial in pixel whose coefficients vary smoothly (as a polynomial) with the
  order number. The default (degree 1 in pixel and in order) describes a shift, a stretch along the orders, a change
  from order to order, and their cross term. The degrees can also be chosen automatically (see below).
- The optional second sum adds a jump at given rows x_b (H is the step function), e.g. at the boundary between the
  two detector halves, which are read out by different amplifiers. A jump can vary with the order number (degree
  jump_order_degree, default 0: the same jump for all orders).

The drift in velocity of a peak is

    delta_v = c * delta_x * (d lambda / dx) / lambda

Spectrograph drifts are close to uniform in pixels (Cersullo et al. 2019), and since the pixel scale
(d lambda / dx) / lambda of an echelle spectrograph varies only slowly, a uniform pixel shift is nearly a uniform
velocity shift (about 675 m/s per pixel for MARVEL).

Algorithm
---------
0. Reference, built from the reference etalon exposures in the spirit of the template construction of
   Zechmeister et al. (2018):
   a. start with the reference exposure with the most peaks as the reference;
   b. measure the drift of every reference exposure relative to the current reference (steps 1-3 below), subtract
      the fitted drift model from its peak centers, and average the aligned centers of the peaks found in all
      exposures; this is the new reference;
   c. repeat b (default 2 iterations);
   d. fix the zero point: shift the reference by the mean drift model of the reference exposures ("mean", default),
      or by the drift model of one chosen exposure (e.g. the one closest in time to the ThAr exposures).
   Without alignment (0 iterations) a drift during the calibration sequence would move the zero point and leave the
   reference with the mean stretch of the exposures.
1. Matching, per order: each peak of the frame is paired with the nearest reference peak, after removing the median
   offset of the order. A pair is accepted only if the remaining distance is below a fraction (default 0.25) of the
   local peak spacing, and each reference peak may be used only once. This works for drifts up to half a peak
   spacing (at least about 6 pixels, i.e. 4 km/s), far more than a stabilised spectrograph drifts.
2. Noise: the formal center errors of the Gaussian peak fits ('err_center') are dominated by the mismatch between a
   Gaussian and the true line shape, which is the same in every frame and cancels in the difference; they
   overestimate the noise of a shift by an order of magnitude. Instead, the noise of each order is estimated from the
   differences between the shifts of neighbouring peaks: sigma = robust std(shift_{k+1} - shift_k) / sqrt(2). Any
   smooth drift, whether described by the model or not, cancels in these differences, so the noise estimate does not
   depend on the model, and the reduced chi^2 of the fit is a real test of the model. Every peak of an order gets the
   weight 1/sigma^2.
3. Fit: weighted linear least squares, iterated with kappa-sigma clipping of the normalised residuals. The
   coefficient errors follow from the weights, multiplied by sqrt(reduced chi^2) if that exceeds 1.
   With automatic degrees, every combination of pixel and order degree up to max_auto_degree is fitted on the peaks
   kept by the most flexible model, and the combination with the lowest Bayesian information criterion
   BIC = chi^2 / s + k ln N is chosen, with k the number of parameters, N the number of peaks and s the reduced chi^2
   of the most flexible model (which makes the criterion insensitive to a common misestimate of the noise).
4. Summary: the drift of each order (mean of its peaks, in pixels and in m/s) and the global drift in m/s (weighted
   mean of the velocity drift of all used peaks), with errors.

Notes
-----
- The method assumes that the science fibers drift in the same way as the calibration fiber.
- The drift is relative to the etalon itself. A drift of the etalon (e.g. a slow change of its gap, possibly
  chromatic) is indistinguishable from an instrumental drift, so the reference should be close in time, e.g. from
  the calibration sequence of the same night.
- Peak centers are stored as float32 in the peak tables, i.e. with a resolution of about 0.001 pixel (0.7 m/s) at
  pixel 10000. This rounding is random and averages out over the tens of thousands of peaks.

Output FITS file, one per frame
-------------------------------
Primary header: DRIFT [m/s], DRIFTERR [m/s], DRIFTPIX [pix], NMATCHED, NUSED, REDCHI2, DEGPIX, DEGORD, AUTODEG,
JUMPDEG, JUMPROWn, REFITER, REFZERO, REFSTART, the names of the reference files (REFFILnn) and the drift of each
reference exposure relative to the final reference (REFDRnn [m/s]).
Extension 'ORDERS':        order, n_matched, n_used, shift_pixel, err_shift_pixel, shift_velocity, err_shift_velocity,
                           noise_pixel (from neighbouring peaks), scatter_pixel (robust scatter of the residuals)
Extension 'COEFFICIENTS':  term ('chebyshev' or 'jump'), pixel_degree (-1 for a jump), order_degree, boundary (row of
                           a jump, NaN otherwise), coefficient, error, plus the header keywords XMIN, XMAX, ORDMIN,
                           ORDMAX needed to scale the coordinates; read_drift_model() reads it back
Extension 'PEAKS':         order, center_reference, center, shift_pixel, velocity_per_pixel, used
"""

import os
import numpy as np
from astropy.io import fits
from numpy.polynomial import chebyshev


SPEED_OF_LIGHT = 299792458.0                       # [m/s]
CALIBRATION_FIBER = 1



class EtalonDriftMeasurement:

    def __init__(self, pixel_degree=1, order_degree=1, max_auto_degree=4, jump_rows=(), jump_order_degree=0,
                 reference_iterations=2, reference_zero_point="mean", max_match_fraction=0.25, clip_kappa=5.0,
                 max_clip_iterations=10):
        """
        Input:
            pixel_degree:         degree of the Chebyshev polynomial of the drift in the along-order pixel coordinate,
                                  or "auto" to choose it with the BIC (see the module docstring)
            order_degree:         degree of the Chebyshev polynomial of the drift in the order number, or "auto"
            max_auto_degree:      highest degree tried for a degree set to "auto"
            jump_rows:            along-order pixel coordinates (rows) at which the drift may jump, e.g. [5280] for the
                                  boundary between the two detector halves; empty for no jumps
            jump_order_degree:    degree of the Chebyshev polynomial in the order number of each jump (0: the same
                                  jump for all orders)
            reference_iterations: number of align-and-average iterations to build the reference (0: plain average)
            reference_zero_point: "mean" to put the zero point at the mean drift of the reference exposures, or the
                                  index (in the list of reference exposures) of the exposure that defines it
            max_match_fraction:   a frame peak and a reference peak are paired only if their distance, after removing
                                  the median offset of the order, is below this fraction of the local peak spacing
            clip_kappa:           peaks whose normalised residual exceeds clip_kappa are rejected from the fit
            max_clip_iterations:  maximum number of fit-and-clip iterations
        """
        self.pixel_degree = pixel_degree
        self.order_degree = order_degree
        self.max_auto_degree = max_auto_degree
        self.jump_rows = [float(row) for row in jump_rows]
        self.jump_order_degree = jump_order_degree
        self.reference_iterations = reference_iterations
        self.reference_zero_point = reference_zero_point
        self.max_match_fraction = max_match_fraction
        self.clip_kappa = clip_kappa
        self.max_clip_iterations = max_clip_iterations



    def run(self, reference_peak_paths, reference_wavelength_path, peak_paths, output_paths):
        """
        Measure the drift of each frame relative to the reference etalon exposures and write it to FITS.

        Input:
            reference_peak_paths:      paths to the etalon peak fit parameters (output of EtalonPeakFitting) of the
                                       reference etalon exposures, taken with the ThAr exposures of the wavelength
                                       solution
            reference_wavelength_path: path to a FITS file with the wavelengths of the extracted orders (output of the
                                       wavelength calibration); only the tables of the calibration fiber are used,
                                       to convert pixel shifts into velocities
            peak_paths:                paths to the etalon peak fit parameters of the frames to be measured
            output_paths:              paths of the output FITS files, one per frame

        Output:
            list with, for each frame, the dictionary returned by measure_drift()
        """

        velocity_scale = read_velocity_per_pixel(reference_wavelength_path)
        reference_frames = [read_peak_centers(path) for path in reference_peak_paths]
        reference, reference_info = self.build_reference(reference_frames, velocity_scale)

        results = []
        for peak_path, output_path in zip(peak_paths, output_paths):
            drift = self.measure_drift(read_peak_centers(peak_path), reference, velocity_scale)
            self.persist(drift, output_path, reference_peak_paths, reference_info)
            results.append(drift)

        return results



    def build_reference(self, reference_frames, velocity_scale):
        """
        Build the reference peak centers from several reference exposures by iterative alignment and averaging, and
        fix its zero point (step 0 of the module docstring).

        Input:
            reference_frames: list of dictionaries {order: sorted array of peak centers}, see read_peak_centers()
            velocity_scale:   dictionary {order: (x_pixel, velocity per pixel)}, see read_velocity_per_pixel()

        Output:
            reference:      dictionary {order: sorted array of reference peak centers [pix]}
            reference_info: dictionary with 'start' (index of the starting exposure) and 'drifts' (drift in m/s of each
                            reference exposure relative to the final reference)
        """

        # a. Start with the exposure with the most peaks. Without iterations: plain average.

        start = int(np.argmax([sum(len(centers) for centers in frame.values()) for frame in reference_frames]))
        if self.reference_iterations > 0:
            reference = reference_frames[start]
        else:
            reference = combine_reference_peaks(reference_frames, self.max_match_fraction)

        # b, c. Align every exposure to the current reference and average, repeatedly

        for _ in range(self.reference_iterations):
            aligned = [shift_peaks(frame, self.measure_drift(frame, reference, velocity_scale), -1.0)
                       for frame in reference_frames]
            reference = combine_reference_peaks(aligned, self.max_match_fraction)

        # d. Zero point: move the reference to the mean drift state of the exposures, or to that of one exposure

        drifts = [self.measure_drift(frame, reference, velocity_scale) for frame in reference_frames]
        if self.reference_zero_point == "mean":
            reference = {order: np.sort(centers + np.mean([drift_at(drift, centers, order) for drift in drifts], axis=0))
                         for order, centers in reference.items()}
        else:
            chosen = drifts[int(self.reference_zero_point)]
            reference = {order: np.sort(centers + drift_at(chosen, centers, order))
                         for order, centers in reference.items()}

        drifts = [self.measure_drift(frame, reference, velocity_scale)["drift"] for frame in reference_frames]
        return reference, {"start": start, "drifts": drifts}



    def measure_drift(self, frame, reference, velocity_scale):
        """
        Measure the drift of one frame relative to the reference (steps 1-4 of the module docstring).

        Input:
            frame:          dictionary {order: array of peak centers [pix]} of the frame
            reference:      dictionary {order: array of peak centers [pix]} of the reference
            velocity_scale: dictionary {order: (x_pixel, velocity per pixel [m/s/pix])}, see read_velocity_per_pixel()

        Output:
            dictionary with
                'orders', 'center_reference', 'center', 'shift_pixel', 'velocity_per_pixel', 'noise_pixel', 'used':
                        per matched peak
                'model', 'coefficients', 'coefficient_errors', 'coefficient_covariance':
                        the drift model, see evaluate_drift()
                'order_table':  per-order summary, see summarise_orders()
                'drift', 'drift_error' [m/s], 'drift_pixel' [pix], 'reduced_chisquare', 'n_matched', 'n_used'
        """

        # Step 1: pair the peaks of the frame with those of the reference, order by order

        orders, center_reference, center = [], [], []
        for order in sorted(set(frame) & set(reference)):
            i_frame, i_reference = match_peaks(frame[order], reference[order], self.max_match_fraction)
            orders.append(np.full(len(i_frame), order))
            center_reference.append(reference[order][i_reference])
            center.append(frame[order][i_frame])
        orders = np.concatenate(orders)
        center_reference = np.concatenate(center_reference)
        center = np.concatenate(center)
        shift = center - center_reference

        # Velocity per pixel at each peak, from the reference wavelength solution of the calibration fiber

        velocity_per_pixel = np.full(len(shift), np.nan)
        for order in np.unique(orders):
            if order in velocity_scale:
                x_pixel, scale = velocity_scale[order]
                in_order = orders == order
                velocity_per_pixel[in_order] = np.interp(center_reference[in_order], x_pixel, scale)

        # Step 2: noise of each order from the differences between neighbouring peaks, independent of the model

        usable = np.isfinite(shift) & np.isfinite(velocity_per_pixel)
        noise = neighbour_noise(orders, center_reference, shift, usable)
        weights = 1.0 / noise**2

        # Step 3: choose the model (fixed or automatic degrees) and fit it with clipping

        bounds = {"xmin": center_reference[usable].min(), "xmax": center_reference[usable].max(),
                  "order_min": int(orders[usable].min()), "order_max": int(orders[usable].max())}
        jumps = [(row, j) for row in self.jump_rows for j in range(self.jump_order_degree + 1)]
        pixel_degree, order_degree = self.choose_degrees(center_reference, orders, shift, weights, noise, usable,
                                                         bounds, jumps)
        model = dict(bounds, terms=[(i, j) for i in range(pixel_degree + 1) for j in range(order_degree + 1)],
                     jumps=jumps, pixel_degree=pixel_degree, order_degree=order_degree)
        design = design_matrix(center_reference, orders, model)
        coefficients, used = self.fit_with_clipping(design, shift, weights, noise, usable)

        residual = shift - design @ coefficients
        n_used = int(used.sum())
        num_parameters = design.shape[1]
        reduced_chisquare = np.sum(weights[used] * residual[used]**2) / max(n_used - num_parameters, 1)
        covariance = np.linalg.inv((design[used].T * weights[used]) @ design[used]) * max(reduced_chisquare, 1.0)

        # Step 4: global drift in velocity, the weighted mean of the velocity drift of the used peaks

        velocity_weights = weights / velocity_per_pixel**2                       # 1 / variance of the velocity drift
        drift = np.sum(velocity_weights[used] * shift[used] * velocity_per_pixel[used]) / np.sum(velocity_weights[used])
        drift_error = np.sqrt(max(reduced_chisquare, 1.0) / np.sum(velocity_weights[used]))
        drift_pixel = np.sum(weights[used] * shift[used]) / np.sum(weights[used])

        return {"orders": orders, "center_reference": center_reference, "center": center, "shift_pixel": shift,
                "velocity_per_pixel": velocity_per_pixel, "noise_pixel": noise, "used": used,
                "model": model, "coefficients": coefficients, "coefficient_errors": np.sqrt(np.diag(covariance)),
                "coefficient_covariance": covariance,
                "order_table": summarise_orders(orders, shift, residual, velocity_per_pixel, noise, used),
                "drift": drift, "drift_error": drift_error, "drift_pixel": drift_pixel,
                "reduced_chisquare": reduced_chisquare, "n_matched": len(shift), "n_used": n_used}



    def choose_degrees(self, x_pixel, orders, shift, weights, noise, usable, bounds, jumps):
        """
        Return the (pixel degree, order degree) of the drift model: the fixed degrees, or for a degree set to "auto",
        the combination with the lowest BIC (see the module docstring).

        Input:
            x_pixel, orders, shift, weights, noise, usable: per matched peak, see measure_drift()
            bounds:                                         coordinate ranges of the model, see design_matrix()
            jumps:                                          list of (row, order degree) of the jump terms

        Output:
            pixel_degree, order_degree
        """
        auto_pixel, auto_order = self.pixel_degree == "auto", self.order_degree == "auto"
        if not (auto_pixel or auto_order):
            return int(self.pixel_degree), int(self.order_degree)

        pixel_degrees = range(self.max_auto_degree + 1) if auto_pixel else [int(self.pixel_degree)]
        order_degrees = range(self.max_auto_degree + 1) if auto_order else [int(self.order_degree)]

        def model_for(i_max, j_max):
            return dict(bounds, terms=[(i, j) for i in range(i_max + 1) for j in range(j_max + 1)], jumps=jumps)

        # The peaks kept by the most flexible model are used for all candidates, so that their chi^2 are comparable

        largest = model_for(max(pixel_degrees), max(order_degrees))
        design = design_matrix(x_pixel, orders, largest)
        coefficients, used = self.fit_with_clipping(design, shift, weights, noise, usable)
        n_used = int(used.sum())
        chisquare_largest = np.sum(weights[used] * (shift[used] - design[used] @ coefficients)**2)
        noise_scale = max(chisquare_largest / max(n_used - design.shape[1], 1), 1e-12)

        best, best_bic = None, np.inf
        for i_max in pixel_degrees:
            for j_max in order_degrees:
                design = design_matrix(x_pixel[used], orders[used], model_for(i_max, j_max))
                coefficients = weighted_least_squares(design, shift[used], weights[used])
                chisquare = np.sum(weights[used] * (shift[used] - design @ coefficients)**2)
                bic = chisquare / noise_scale + design.shape[1] * np.log(n_used)
                if bic < best_bic:
                    best, best_bic = (i_max, j_max), bic
        return best



    def fit_with_clipping(self, design, shift, weights, noise, usable):
        """
        Weighted least-squares fit, iterated with rejection of the peaks whose residual exceeds clip_kappa times their
        noise.

        Input:
            design:  design matrix, see design_matrix()
            shift, weights, noise, usable: per matched peak, see measure_drift()

        Output:
            coefficients, used (boolean mask of the peaks kept)
        """
        used = usable.copy()
        for _ in range(self.max_clip_iterations):
            coefficients = weighted_least_squares(design[used], shift[used], weights[used])
            new_used = usable & (np.abs(shift - design @ coefficients) <= self.clip_kappa * noise)
            if np.array_equal(new_used, used):
                break
            used = new_used
        return weighted_least_squares(design[used], shift[used], weights[used]), used



    def persist(self, drift, output_path, reference_peak_paths, reference_info):
        """
        Write the result of measure_drift() to a FITS file (layout: see the module docstring).

        Input:
            drift:                dictionary returned by measure_drift()
            output_path:          path of the output FITS file
            reference_peak_paths: paths of the reference peak files, recorded in the header
            reference_info:       dictionary returned by build_reference()
        """

        model = drift["model"]
        primary = fits.PrimaryHDU()
        header = primary.header
        header["DRIFT"] = (drift["drift"], "Global drift [m/s]")
        header["DRIFTERR"] = (drift["drift_error"], "Error of the global drift [m/s]")
        header["DRIFTPIX"] = (drift["drift_pixel"], "Weighted mean pixel shift [pix]")
        header["NMATCHED"] = (drift["n_matched"], "Number of matched etalon peaks")
        header["NUSED"] = (drift["n_used"], "Number of peaks used in the fit")
        header["REDCHI2"] = (drift["reduced_chisquare"], "Reduced chi-square of the drift model")
        header["DEGPIX"] = (model["pixel_degree"], "Degree of the drift model in pixel")
        header["DEGORD"] = (model["order_degree"], "Degree of the drift model in order")
        header["AUTODEG"] = ("auto" in (self.pixel_degree, self.order_degree), "Degrees chosen with the BIC")
        header["JUMPDEG"] = (self.jump_order_degree, "Degree in order of the jump terms")
        for n, row in enumerate(self.jump_rows):
            header[f"JUMPROW{n}"] = (row, "Row at which the drift may jump [pix]")
        header["MATCHFRC"] = (self.max_match_fraction, "Max. match distance / local peak spacing")
        header["CLIPKAPP"] = (self.clip_kappa, "Kappa of the sigma clipping")
        header["REFITER"] = (self.reference_iterations, "Align-and-average iterations of the reference")
        header["REFZERO"] = (str(self.reference_zero_point), "Zero point of the reference")
        header["REFSTART"] = (reference_info["start"], "Starting reference exposure")
        for n, (path, reference_drift) in enumerate(zip(reference_peak_paths, reference_info["drifts"])):
            header[f"REFFIL{n:02d}"] = os.path.basename(path)
            header[f"REFDR{n:02d}"] = (reference_drift, "Drift of this reference exposure [m/s]")

        table = drift["order_table"]
        orders_hdu = fits.BinTableHDU.from_columns(fits.ColDefs([
            fits.Column(name=name, format="J" if name in ("order", "n_matched", "n_used") else "D", array=table[name])
            for name in table]))
        orders_hdu.header["EXTNAME"] = "ORDERS"

        num_chebyshev = len(model["terms"])
        coefficients_hdu = fits.BinTableHDU.from_columns(fits.ColDefs([
            fits.Column(name="term", format="9A", array=["chebyshev"] * num_chebyshev + ["jump"] * len(model["jumps"])),
            fits.Column(name="pixel_degree", format="J", array=[i for i, _ in model["terms"]] + [-1] * len(model["jumps"])),
            fits.Column(name="order_degree", format="J", array=[j for _, j in model["terms"]] + [j for _, j in model["jumps"]]),
            fits.Column(name="boundary", format="D", array=[np.nan] * num_chebyshev + [row for row, _ in model["jumps"]]),
            fits.Column(name="coefficient", format="D", array=drift["coefficients"]),
            fits.Column(name="error", format="D", array=drift["coefficient_errors"])]))
        coefficients_hdu.header["EXTNAME"] = "COEFFICIENTS"
        coefficients_hdu.header["XMIN"] = model["xmin"]
        coefficients_hdu.header["XMAX"] = model["xmax"]
        coefficients_hdu.header["ORDMIN"] = model["order_min"]
        coefficients_hdu.header["ORDMAX"] = model["order_max"]
        coefficients_hdu.header["COMMENT"] = "shift [pix] = sum_k coefficient_k * term_k, see evaluate_drift()"

        peaks_hdu = fits.BinTableHDU.from_columns(fits.ColDefs([
            fits.Column(name="order", format="J", array=drift["orders"]),
            fits.Column(name="center_reference", format="D", array=drift["center_reference"]),
            fits.Column(name="center", format="D", array=drift["center"]),
            fits.Column(name="shift_pixel", format="D", array=drift["shift_pixel"]),
            fits.Column(name="velocity_per_pixel", format="D", array=drift["velocity_per_pixel"]),
            fits.Column(name="used", format="L", array=drift["used"])]))
        peaks_hdu.header["EXTNAME"] = "PEAKS"

        os.makedirs(os.path.dirname(output_path) or ".", exist_ok=True)
        fits.HDUList([primary, orders_hdu, coefficients_hdu, peaks_hdu]).writeto(output_path, overwrite=True)



def read_peak_centers(peak_path):
    """
    Read the fitted etalon peak centers of one frame.

    Input:
        peak_path: path to a FITS file written by EtalonPeakFitting, one table per order with EXTNAME 'order: N'

    Output:
        dictionary {order number: sorted array of peak centers [pix]}
    """
    centers = {}
    with fits.open(peak_path) as hdul:
        for hdu in hdul[1:]:
            order = int(hdu.header["EXTNAME"].split(":")[1])
            center = np.asarray(hdu.data["center"], dtype=np.float64)
            centers[order] = np.sort(center[np.isfinite(center)])
    return centers



def read_velocity_per_pixel(wavelength_path, fiber=CALIBRATION_FIBER):
    """
    Read the velocity per pixel, c * (d lambda / dx) / lambda, along each order of the calibration fiber.

    Input:
        wavelength_path: FITS file with tables 'order: N, fiber: F' containing the columns 'x_pixel' and 'wavelength'
        fiber:           fiber whose tables are used

    Output:
        dictionary {order number: (x_pixel sorted increasingly, velocity per pixel [m/s/pix])}
    """
    scale = {}
    with fits.open(wavelength_path) as hdul:
        for hdu in hdul[1:]:
            name = hdu.header.get("EXTNAME", "")
            if not name.startswith("order") or "fiber" not in name:
                continue
            order_part, fiber_part = name.split(",")
            if int(fiber_part.split(":")[1]) != fiber:
                continue
            x_pixel = np.asarray(hdu.data["x_pixel"], dtype=np.float64)
            wavelength = np.asarray(hdu.data["wavelength"], dtype=np.float64)
            sort = np.argsort(x_pixel)
            x_pixel, wavelength = x_pixel[sort], wavelength[sort]
            scale[int(order_part.split(":")[1])] = (x_pixel, SPEED_OF_LIGHT * np.gradient(wavelength, x_pixel) / wavelength)
    return scale



def read_drift_model(drift_path):
    """
    Read the drift model from a FITS file written by EtalonDriftMeasurement.

    Input:
        drift_path: path to the output FITS file of one frame

    Output:
        model, coefficients: to be passed to evaluate_drift()
    """
    with fits.open(drift_path) as hdul:
        table, header = hdul["COEFFICIENTS"].data, hdul["COEFFICIENTS"].header
        is_jump = np.char.strip(table["term"]) == "jump"
        model = {"xmin": header["XMIN"], "xmax": header["XMAX"], "order_min": header["ORDMIN"], "order_max": header["ORDMAX"],
                 "terms": [(int(i), int(j)) for i, j in zip(table["pixel_degree"][~is_jump], table["order_degree"][~is_jump])],
                 "jumps": [(float(b), int(j)) for b, j in zip(table["boundary"][is_jump], table["order_degree"][is_jump])],
                 "pixel_degree": hdul[0].header["DEGPIX"], "order_degree": hdul[0].header["DEGORD"]}
        coefficients = np.concatenate([table["coefficient"][~is_jump], table["coefficient"][is_jump]])
    return model, coefficients



def match_peaks(frame_centers, reference_centers, max_match_fraction):
    """
    Pair the etalon peaks of one order of a frame with those of the reference.

    Each frame peak is paired with the nearest reference peak after removing the median offset between the two
    (computed from the nearest-neighbour distances, twice, so that a shift of up to half a peak spacing is found).
    A pair is accepted if the remaining distance is below max_match_fraction times the local spacing of the reference
    peaks. A reference peak paired with more than one frame peak is discarded altogether.

    Input:
        frame_centers:      sorted array of the peak centers of the frame [pix]
        reference_centers:  sorted array of the peak centers of the reference [pix]
        max_match_fraction: maximum distance as a fraction of the local peak spacing

    Output:
        i_frame, i_reference: index arrays of the paired peaks in frame_centers and reference_centers
    """
    empty = np.array([], dtype=int)
    if len(frame_centers) == 0 or len(reference_centers) < 2:
        return empty, empty

    def nearest(positions):
        right = np.clip(np.searchsorted(reference_centers, positions), 1, len(reference_centers) - 1)
        left = right - 1
        return np.where(np.abs(reference_centers[right] - positions) < np.abs(reference_centers[left] - positions),
                        right, left)

    offset = 0.0
    for _ in range(2):
        i_reference = nearest(frame_centers - offset)
        offset = np.median(frame_centers - reference_centers[i_reference])

    i_reference = nearest(frame_centers - offset)
    spacing = np.gradient(reference_centers)[i_reference]
    distance = frame_centers - offset - reference_centers[i_reference]
    accepted = np.abs(distance) < max_match_fraction * np.abs(spacing)

    # Discard reference peaks claimed by more than one frame peak

    counts = np.bincount(i_reference[accepted], minlength=len(reference_centers))
    accepted &= counts[i_reference] == 1

    return np.flatnonzero(accepted), i_reference[accepted]



def combine_reference_peaks(reference_frames, max_match_fraction):
    """
    Average the peak centers of several exposures: each exposure is matched to the first one, and the centers of the
    peaks found in all exposures are averaged.

    Input:
        reference_frames:   list of dictionaries {order: sorted array of peak centers}, see read_peak_centers()
        max_match_fraction: see match_peaks()

    Output:
        dictionary {order: sorted array of averaged peak centers [pix]}
    """
    first = reference_frames[0]
    combined = {}
    for order, base in first.items():
        sums = base.copy()
        counts = np.ones(len(base), dtype=int)
        for other in reference_frames[1:]:
            if order not in other:
                continue
            i_other, i_base = match_peaks(other[order], base, max_match_fraction)
            sums[i_base] += other[order][i_other]
            counts[i_base] += 1
        in_all = counts == len(reference_frames)
        combined[order] = np.sort(sums[in_all] / counts[in_all])
    return combined



def drift_at(drift, centers, order):
    """
    Evaluate the drift model of a measure_drift() result at the given peak centers of one order.

    Input:
        drift:   dictionary returned by measure_drift()
        centers: peak centers [pix]
        order:   order number

    Output:
        pixel shift [pix] at the centers
    """
    return evaluate_drift(drift["model"], drift["coefficients"], centers, np.full(len(centers), order))



def shift_peaks(frame, drift, sign):
    """
    Move the peak centers of a frame by sign times its fitted drift model, e.g. sign = -1 to align the frame with the
    reference it was measured against.

    Input:
        frame: dictionary {order: sorted array of peak centers}
        drift: dictionary returned by measure_drift() for this frame
        sign:  +1 or -1

    Output:
        dictionary {order: sorted array of moved peak centers}
    """
    return {order: np.sort(centers + sign * drift_at(drift, centers, order)) for order, centers in frame.items()}



def scaled(values, minimum, maximum):
    """Scale values linearly from [minimum, maximum] to [-1, 1]."""
    if maximum == minimum:
        return np.zeros_like(np.asarray(values, dtype=float))
    return 2.0 * (np.asarray(values, dtype=float) - minimum) / (maximum - minimum) - 1.0



def chebyshev_basis(values, degree):
    """Chebyshev polynomial T_degree evaluated at values in [-1, 1]."""
    coefficients = np.zeros(degree + 1)
    coefficients[degree] = 1.0
    return chebyshev.chebval(values, coefficients)



def design_matrix(x_pixel, orders, model):
    """
    Design matrix of the drift model.

    Input:
        x_pixel: along-order pixel coordinates
        orders:  order numbers
        model:   dictionary with 'terms' (list of (pixel degree, order degree) of the Chebyshev terms), 'jumps' (list of
                 (row, order degree) of the jump terms), and 'xmin', 'xmax', 'order_min', 'order_max' (the ranges
                 mapped onto [-1, 1])

    Output:
        array of shape (len(x_pixel), len(terms) + len(jumps))
    """
    t = scaled(x_pixel, model["xmin"], model["xmax"])
    u = scaled(orders, model["order_min"], model["order_max"])
    columns = [chebyshev_basis(t, i) * chebyshev_basis(u, j) for i, j in model["terms"]]
    columns += [(np.asarray(x_pixel) > row) * chebyshev_basis(u, j) for row, j in model["jumps"]]
    return np.column_stack(columns)



def evaluate_drift(model, coefficients, x_pixel, orders):
    """
    Evaluate the drift model: the pixel shift of the frame relative to the reference at the given positions.

    To transfer the reference wavelength solution lambda_ref(x) to the frame, use
    lambda_frame(x) = lambda_ref(x - evaluate_drift(model, coefficients, x, order)).

    Input:
        model, coefficients: as in the output of measure_drift(), or as returned by read_drift_model()
        x_pixel, orders:     positions at which to evaluate

    Output:
        pixel shift [pix]
    """
    return design_matrix(x_pixel, orders, model) @ np.asarray(coefficients)



def weighted_least_squares(design, values, weights):
    """Solve the weighted linear least-squares problem min sum w (values - design @ c)^2 for c."""
    sqrt_weights = np.sqrt(weights)
    return np.linalg.lstsq(design * sqrt_weights[:, None], values * sqrt_weights, rcond=None)[0]



def robust_standard_deviation(values):
    """Standard deviation estimated from the median absolute deviation, insensitive to outliers."""
    values = np.asarray(values)
    return 1.4826 * np.median(np.abs(values - np.median(values)))



def neighbour_noise(orders, x_pixel, shift, usable, minimum_peaks=5):
    """
    Noise of the shifts of each order, from the differences between neighbouring peaks: robust std of
    (shift_{k+1} - shift_k) / sqrt(2). A smooth drift cancels in these differences, so the estimate does not depend on
    the drift model. Orders with too few peaks, or with a zero estimate, get the median noise of all orders.

    Input:
        orders, x_pixel, shift, usable: per matched peak

    Output:
        noise [pix] per matched peak (the value of its order)
    """
    noise = np.full(len(shift), np.nan)
    for order in np.unique(orders):
        selection = np.flatnonzero((orders == order) & usable)
        if len(selection) >= minimum_peaks:
            ordered = selection[np.argsort(x_pixel[selection])]
            noise[orders == order] = robust_standard_deviation(np.diff(shift[ordered])) / np.sqrt(2.0)
    valid = np.isfinite(noise) & (noise > 0)
    noise[~valid] = np.median(noise[valid]) if valid.any() else 1.0
    return noise



def summarise_orders(orders, shift, residual, velocity_per_pixel, noise, used):
    """
    Per-order summary of the drift: the mean shift of the used peaks of each order, in pixels and in m/s.

    Input:
        orders, shift, residual, velocity_per_pixel, noise, used: per matched peak, see measure_drift()

    Output:
        dictionary of arrays with keys order, n_matched, n_used, shift_pixel, err_shift_pixel, shift_velocity,
        err_shift_velocity, noise_pixel, scatter_pixel (robust scatter of the residuals around the model; compare with
        noise_pixel to see whether the model describes the order)
    """
    table = {name: [] for name in ("order", "n_matched", "n_used", "shift_pixel", "err_shift_pixel", "shift_velocity",
                                   "err_shift_velocity", "noise_pixel", "scatter_pixel")}
    for order in np.unique(orders):
        in_order = orders == order
        selection = in_order & used
        n_used = int(selection.sum())
        order_noise = noise[in_order][0]
        if n_used > 0:
            mean_shift = np.mean(shift[selection])
            err_shift = order_noise / np.sqrt(n_used)
            mean_scale = np.mean(velocity_per_pixel[selection])
            scatter = robust_standard_deviation(residual[selection])
        else:
            mean_shift = err_shift = mean_scale = scatter = np.nan
        table["order"].append(int(order))
        table["n_matched"].append(int(in_order.sum()))
        table["n_used"].append(n_used)
        table["shift_pixel"].append(mean_shift)
        table["err_shift_pixel"].append(err_shift)
        table["shift_velocity"].append(mean_shift * mean_scale)
        table["err_shift_velocity"].append(err_shift * np.abs(mean_scale))
        table["noise_pixel"].append(order_noise)
        table["scatter_pixel"].append(scatter)
    return {name: np.array(values) for name, values in table.items()}
