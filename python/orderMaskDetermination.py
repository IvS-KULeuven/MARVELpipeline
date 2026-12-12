"""
2D order mask determination

Locates each order/fiber ("trace") on the master flat and determines, for each CCD row, the column of the centre
of the trace and the left and right column boundaries of the trace. This is done in four steps:

  1. Follow the ridge (column of maximum flux) of each trace on the smoothed master flat, starting from the
     middle row, as long as the ridge stays above a flux threshold. This gives an integer column per row.
  2. Measure the sub-pixel centre of the trace in each of those rows: the flux-weighted centroid of the
     cross-dispersion profile in the unsmoothed master flat, together with its (relative) photon-noise uncertainty.
  3. Fit the centres of each trace with a Chebyshev polynomial (degree 4 by default) in the row coordinate,
     weighting each row with its uncertainty, and iteratively rejecting rows that deviate more than a number of
     times their own uncertainty. The highest-degree coefficients (c3 and c4 by default) are softly constrained
     to the smooth trend of these coefficients over neighbouring orders of the same fiber. This hardly changes
     well-sampled traces, but stabilises traces that are only partly visible, and prevents the polynomial from
     oscillating when the trace is extended beyond the measured rows.
  4. Determine the rows of each trace (the traced rows, extended while the flat is bright enough at the
     fitted centre) and the order boundaries in each of those rows: the nearest pixels left and right of the
     fitted centre where the smoothed flat drops below a threshold.

Output FITS file (the first three images keep the layout that the other pipeline steps expect):
    HDU 0 (primary):        ridge column of each trace in each row = fitted centre rounded to an integer
    HDU 1 'EXTNAME':        lower column boundary
    HDU 2 'EXTNAME2':       upper column boundary
    HDU 3 'TRACE_CENTRE':   fitted sub-pixel centre column (float), NaN in rows without trace
    HDU 4 'TRACE_FIT':      table with the Chebyshev coefficients of each trace
All images have shape (number of traces, number of CCD rows). In rows without trace all three integer images are 0.
"""

import os
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from numpy.polynomial import chebyshev
from numpy.polynomial import polynomial
from astropy.io import fits
from scipy.ndimage import gaussian_filter



class OrderMaskDetermination:
    """
    Determines the position and the boundaries of each order/fiber on the CCD from the master flat.
    """

    def __init__(self, polynomial_degree=4, num_fibers=5, num_constrained_coefficients=2, num_neighbouring_orders=8,
                 centroid_half_width=4, clip_sigma=4.0, ridge_threshold_in_dark_sigma=10.0,
                 edge_threshold_in_dark_sigma=5.0, extension_threshold_in_dark_sigma=5.0):
        """
        Input:
            polynomial_degree:                  degree of the Chebyshev polynomial describing the centre of a trace
            num_fibers:                         number of fibers per echelle order. Consecutive traces on the CCD
                                                cycle through the fibers, so trace i has fiber index i % num_fibers
                                                and order index i // num_fibers.
            num_constrained_coefficients:       number of highest-degree coefficients that are softly constrained
                                                to the trend over neighbouring orders (0 = no constraint)
            num_neighbouring_orders:            number of nearest orders (same fiber) used to determine that trend
            centroid_half_width:                half width [pix] of the window in which the centroid is computed
            clip_sigma:                         rows deviating more than this many sigma from the fit are rejected
            ridge_threshold_in_dark_sigma:      a trace is followed as long as its ridge is brighter than this
                                                many times the standard deviation of the master dark
            edge_threshold_in_dark_sigma:       the order boundaries are where the smoothed flat drops to this level
            extension_threshold_in_dark_sigma:  beyond the traced rows, the fitted trace is extended as long as the
                                                smoothed flat at the fitted centre is at least this level.
                                                The default equals the edge threshold, so an order covers all rows
                                                in which its fitted centre is brighter than its boundaries. This adds
                                                about 1.4% of rows, mostly at the faint ends of the orders, where the
                                                ridge (which needs the ridge threshold) is no longer followed.
                                                Set it equal to the ridge threshold to keep only the traced rows.
        """

        self.polynomial_degree = polynomial_degree
        self.num_fibers = num_fibers
        self.num_constrained_coefficients = num_constrained_coefficients
        self.num_neighbouring_orders = num_neighbouring_orders
        self.centroid_half_width = centroid_half_width
        self.clip_sigma = clip_sigma
        self.ridge_threshold_in_dark_sigma = ridge_threshold_in_dark_sigma
        self.edge_threshold_in_dark_sigma = edge_threshold_in_dark_sigma
        self.extension_threshold_in_dark_sigma = extension_threshold_in_dark_sigma



    def run(self, master_flat_path, mask_output_path, smoothed_master_flat_output_path):
        """
        Determine the order mask and write it to a FITS file (see the module documentation for its layout).

        Input:
            master_flat_path:                  path to the master flat FITS file
            mask_output_path:                  path of the output FITS file with the order mask
            smoothed_master_flat_output_path:  path of the output FITS file with the smoothed master flat

        Output:
            None
        """

        master_flat, dark_sigma = read_master_flat(master_flat_path)
        num_rows, num_columns = master_flat.shape
        ridge_threshold = self.ridge_threshold_in_dark_sigma * dark_sigma
        edge_threshold = self.edge_threshold_in_dark_sigma * dark_sigma
        extension_threshold = self.extension_threshold_in_dark_sigma * dark_sigma

        # Smooth the master flat with a Gaussian kernel. Following the original implementation, the flat is first
        # truncated to integer values and the result is truncated to non-negative integers.

        smoothed_flat = smooth_in_blocks(np.trunc(master_flat), sigma=0.7, truncate=3)
        np.clip(smoothed_flat, 0, 2**32 - 1, out=smoothed_flat)
        smoothed_flat = np.trunc(smoothed_flat)
        write_images(smoothed_master_flat_output_path, [smoothed_flat.astype(np.uint16)], [None])

        # Step 1: follow the ridge of each trace

        start_columns = find_traces_in_row(smoothed_flat[num_rows // 2], ridge_threshold)
        ridge_columns = follow_ridges(smoothed_flat, start_columns, ridge_threshold)
        num_traces = len(start_columns)
        if num_traces % self.num_fibers != 0:
            raise ValueError(f"Found {num_traces} traces on the master flat, which is not a multiple of "
                             f"{self.num_fibers} fibers per order.")

        # Step 2: sub-pixel centres

        measured_centres, relative_uncertainties = measure_trace_centres(master_flat, ridge_columns,
                                                                         self.centroid_half_width, ridge_threshold)

        # Step 3: fit each trace, first freely, then with the highest coefficients constrained to their trend
        # over neighbouring orders.

        row_coordinate = normalised_row_coordinate(np.arange(num_rows), num_rows)
        trace_fits = [fit_chebyshev_with_clipping(row_coordinate, measured_centres[trace],
                                                  relative_uncertainties[trace], self.polynomial_degree, self.clip_sigma)
                      for trace in range(num_traces)]

        if self.num_constrained_coefficients > 0:
            coefficients = np.array([fit["coefficients"] for fit in trace_fits])
            uncertainties = np.array([fit["uncertainties"] for fit in trace_fits])
            constrained = np.arange(self.polynomial_degree + 1 - self.num_constrained_coefficients,
                                    self.polynomial_degree + 1)
            trend_values, trend_scatter = coefficient_trends(coefficients[:, constrained], uncertainties[:, constrained],
                                                             ridge_columns >= 0, self.num_fibers,
                                                             self.num_neighbouring_orders)
            trace_fits = [fit_chebyshev_with_clipping(row_coordinate, measured_centres[trace],
                                                      relative_uncertainties[trace], self.polynomial_degree,
                                                      self.clip_sigma, constrained_indices=constrained,
                                                      prior_means=trend_values[trace], prior_widths=trend_scatter,
                                                      noise_scale=trace_fits[trace]["noise_scale"])
                          for trace in range(num_traces)]

        coefficients = np.array([fit["coefficients"] for fit in trace_fits])
        fitted_centres = chebyshev.chebval(row_coordinate, coefficients.T)          # (num_traces, num_rows)

        # Step 4: rows of each trace, and the order boundaries in those rows

        has_trace = rows_with_trace(ridge_columns >= 0, fitted_centres, smoothed_flat, extension_threshold)
        # Some orders run off the side of the CCD. Rows where the centre lies just outside the CCD still contain
        # part of the fiber profile and are kept (as in the ridge following); their centre column is clipped
        # to the CCD edge.

        margin = self.centroid_half_width
        has_trace &= (fitted_centres >= -margin) & (fitted_centres <= num_columns - 1 + margin)
        centre_columns = np.where(has_trace, np.clip(np.rint(fitted_centres), 0, num_columns - 1), 0).astype(np.int64)
        lower_boundaries, upper_boundaries = find_order_boundaries(smoothed_flat, centre_columns, has_trace,
                                                                   edge_threshold)

        write_order_mask(mask_output_path, centre_columns, lower_boundaries, upper_boundaries,
                         np.where(has_trace, fitted_centres, np.nan), trace_fits, has_trace, num_rows)





def read_master_flat(master_flat_path):
    """
    Read the master flat image and the noise level of the dark current.

    Input:
        master_flat_path: path to the master flat FITS file. Its header must contain STD_DARK.

    Output:
        master_flat:  2D image as float64 array [ADU]
        dark_sigma:   standard deviation of the master dark, truncated to an integer [ADU]
    """

    with fits.open(master_flat_path) as fits_file:
        master_flat = fits_file[0].data.astype(np.float64)
        dark_sigma = float(int(fits_file[0].header["STD_DARK"]))
    return master_flat, dark_sigma





def smooth_in_blocks(image, sigma, truncate, num_threads=4):
    """
    Gaussian smoothing with reflective borders, identical to scipy.ndimage.gaussian_filter(image, sigma,
    mode="reflect", truncate=truncate), but computed in blocks of rows in parallel threads (scipy releases the GIL).
    Each block gets a margin of 'radius' rows on both sides so that its rows see exactly the same neighbours.

    Input:
        image:        2D array
        sigma:        standard deviation of the Gaussian kernel [pix]
        truncate:     the kernel is cut off at this many sigma
        num_threads:  number of parallel threads

    Output:
        smoothed:     smoothed image, same shape as the input
    """

    radius = int(truncate * sigma + 0.5)
    num_rows = image.shape[0]
    block_edges = np.linspace(0, num_rows, 2 * num_threads + 1).astype(int)
    smoothed = np.empty_like(image)

    def smooth_block(block_index):
        """Smooth one block of rows (including its margins) and store the block without margins in 'smoothed'."""
        first_row, end_row = block_edges[block_index], block_edges[block_index + 1]
        margin_start, margin_end = max(first_row - radius, 0), min(end_row + radius, num_rows)
        block = gaussian_filter(image[margin_start:margin_end], sigma=sigma, order=0, mode="reflect", truncate=truncate)
        smoothed[first_row:end_row] = block[first_row - margin_start:end_row - margin_start]

    with ThreadPoolExecutor(max_workers=num_threads) as pool:
        list(pool.map(smooth_block, range(len(block_edges) - 1)))

    return smoothed





def find_traces_in_row(row_flux, ridge_threshold):
    """
    Find the columns where a trace crosses a CCD row: local maxima above the threshold.

    Input:
        row_flux:         1D array with the (smoothed) flat flux along one CCD row
        ridge_threshold:  minimum flux of a trace maximum

    Output:
        columns:          sorted array with the column of each local maximum
    """

    columns = np.arange(1, len(row_flux) - 1)
    is_maximum = ((row_flux[columns] > ridge_threshold) & (row_flux[columns] >= row_flux[columns - 1])
                  & (row_flux[columns] > row_flux[columns + 1]))
    return columns[is_maximum]





def follow_ridges(smoothed_flat, start_columns, ridge_threshold):
    """
    Follow the ridge (maximum flux) of each trace from the middle row towards both ends of the CCD.
    All traces are followed simultaneously, one row at a time. In each next row the ridge moves to the brightest
    of the columns c-2, c-1, c, c+1 around the current ridge column c (it stays at c in case of a tie).
    A trace is no longer followed in a direction once its ridge drops below the threshold.

    Input:
        smoothed_flat:    2D smoothed master flat
        start_columns:    column of each trace in the middle row
        ridge_threshold:  minimum flux of the ridge

    Output:
        ridge_columns:    integer array (number of traces, number of rows) with the ridge column,
                          -1 in rows where the trace was not followed
    """

    num_rows, num_columns = smoothed_flat.shape
    middle_row = num_rows // 2
    num_traces = len(start_columns)
    ridge_columns = np.full((num_traces, num_rows), -1, dtype=np.int64)
    window_offsets = np.arange(-2, 2)                      # columns c-2, c-1, c, c+1
    current_offset_index = 2                               # position of c in window_offsets

    for rows in (range(middle_row, -1, -1), range(middle_row + 1, num_rows)):
        current_columns = start_columns.copy()
        active_traces = np.arange(num_traces)

        for row in rows:
            row_flux = smoothed_flat[row]

            if row != middle_row:
                window_columns = current_columns[:, None] + window_offsets
                inside_ccd = (window_columns >= 0) & (window_columns < num_columns)
                window_flux = np.where(inside_ccd, row_flux[np.clip(window_columns, 0, num_columns - 1)], -1.0)
                brightest = window_flux.argmax(axis=1)
                is_brighter = window_flux[np.arange(len(brightest)), brightest] > window_flux[:, current_offset_index]
                current_columns = np.where(is_brighter, current_columns + window_offsets[brightest], current_columns)

            still_bright = row_flux[current_columns] >= ridge_threshold
            active_traces = active_traces[still_bright]
            current_columns = current_columns[still_bright]
            if len(active_traces) == 0:
                break
            ridge_columns[active_traces, row] = current_columns

    return ridge_columns





def measure_trace_centres(master_flat, ridge_columns, half_width, minimum_peak_flux):
    """
    Measure the sub-pixel centre of each trace in each row where it was followed: the flux-weighted centroid of the
    cross-dispersion profile in a window around the peak, after subtracting a local background. The flux-weighted
    centroid is used rather than e.g. a Gaussian peak interpolation, because the fiber profile is flat-topped.

    Input:
        master_flat:        2D master flat (unsmoothed)
        ridge_columns:      integer array (number of traces, number of rows), -1 where there is no trace
        half_width:         the centroid is computed over the peak column +/- half_width
        minimum_peak_flux:  rows where the peak is fainter than this are not measured

    Output:
        centres:                 float array (number of traces, number of rows) with the centroid column,
                                 NaN where no reliable centre could be measured
        relative_uncertainties:  photon-noise uncertainty of each centroid up to a constant factor (the gain and the
                                 number of averaged flats are unknown here): sqrt(sum((x - centroid)^2 * flux)) / sum(flux)
    """

    num_rows, num_columns = master_flat.shape
    rows = np.broadcast_to(np.arange(num_rows), ridge_columns.shape)
    is_traced = ridge_columns >= 0

    # The ridge was found on the smoothed flat. Move to the brightest unsmoothed pixel within +/- 1 column.

    neighbour_offsets = np.arange(-1, 2)
    neighbour_columns = np.clip(ridge_columns[:, :, None] + neighbour_offsets, 0, num_columns - 1)
    peak_columns = ridge_columns + master_flat[rows[:, :, None], neighbour_columns].argmax(axis=2) - 1

    # Profile in the window around the peak, minus a background equal to the fainter of the two window ends

    window_offsets = np.arange(-half_width, half_width + 1)
    window_columns = peak_columns[:, :, None] + window_offsets
    window_inside_ccd = (window_columns[:, :, 0] >= 0) & (window_columns[:, :, -1] < num_columns)
    profile = master_flat[rows[:, :, None], np.clip(window_columns, 0, num_columns - 1)]
    background = np.minimum(profile[:, :, 0], profile[:, :, -1])
    profile = np.clip(profile - background[:, :, None], 0, None)
    total_flux = profile.sum(axis=2)

    is_valid = is_traced & window_inside_ccd & (profile[:, :, half_width] + background > minimum_peak_flux) & (total_flux > 0)
    with np.errstate(invalid="ignore", divide="ignore"):
        centroid_offsets = (profile * window_offsets).sum(axis=2) / total_flux
        centres = peak_columns + centroid_offsets

        # Photon noise: the variance of each pixel is proportional to its total count (profile + background)

        pixel_counts = np.clip(profile + background[:, :, None], 0, None)
        distance_squared = (window_offsets - centroid_offsets[:, :, None]) ** 2
        relative_uncertainties = np.sqrt((distance_squared * pixel_counts).sum(axis=2)) / total_flux

    is_valid &= np.isfinite(relative_uncertainties) & (relative_uncertainties > 0)
    return np.where(is_valid, centres, np.nan), np.where(is_valid, relative_uncertainties, np.nan)





def normalised_row_coordinate(rows, num_rows):
    """
    Map CCD row numbers onto [-1, 1], the domain of the Chebyshev polynomials. The same mapping is used for all
    traces, so that their coefficients can be compared.

    Input:
        rows:      row numbers
        num_rows:  number of rows of the CCD

    Output:
        coordinate: 2 * row / (num_rows - 1) - 1
    """

    return 2.0 * np.asarray(rows) / (num_rows - 1) - 1.0





def robust_standard_deviation(values):
    """
    Standard deviation estimated from the median absolute deviation, insensitive to outliers.

    Input:
        values: 1D array

    Output:
        1.4826 * median(|values - median(values)|)
    """

    return 1.4826 * np.median(np.abs(values - np.median(values)))





def fit_chebyshev_with_clipping(row_coordinate, centres, relative_uncertainties, degree, clip_sigma,
                                constrained_indices=None, prior_means=None, prior_widths=None, noise_scale=None,
                                max_iterations=10):
    """
    Weighted least-squares fit of a Chebyshev polynomial to the measured centres of one trace, iteratively rejecting
    rows whose residual exceeds clip_sigma times their own uncertainty. The uncertainty of row i is
    noise_scale * relative_uncertainties[i], where noise_scale is estimated from the robust scatter of the normalised
    residuals. Weighting and clipping per row matter because faint rows (e.g. at the ends of an order) are much noisier
    than bright ones: with a single threshold for all rows, valid faint rows would be rejected.

    Optionally, some coefficients are softly constrained to prior values: each constraint acts as an extra
    'measurement' coefficient = prior_mean +/- prior_width. The fit solves the normal equations directly, which is
    numerically safe because Chebyshev polynomials on [-1, 1] are well-conditioned, and much faster than an SVD.

    Input:
        row_coordinate:          normalised row coordinate of all CCD rows, see normalised_row_coordinate()
        centres:                 measured centre in each row, NaN where there is no measurement
        relative_uncertainties:  uncertainty of each centre up to a constant factor (see measure_trace_centres)
        degree:                  degree of the Chebyshev polynomial
        clip_sigma:              rejection threshold in units of the uncertainty of each row
        constrained_indices:     indices of the coefficients with a prior (None = no prior)
        prior_means:             prior value of each of those coefficients
        prior_widths:            prior standard deviation of each of those coefficients
        noise_scale:             fixed value for the noise scale, used to weigh the measurements against the priors.
                                 If None, it is estimated from the residuals.
        max_iterations:          maximum number of clipping iterations

    Output:
        dictionary with:
            coefficients:        Chebyshev coefficients c0 ... c_degree [pix]
            uncertainties:       standard error of each coefficient [pix]
            noise_scale:         robust scatter of the normalised residuals of the accepted rows
            rms_residual:        robust scatter of the (unweighted) residuals of the accepted rows [pix]
            num_rows_used:       number of rows used in the final fit
    """

    measured_rows = np.flatnonzero(np.isfinite(centres))
    design_matrix = chebyshev.chebvander(row_coordinate[measured_rows], degree)
    measured = centres[measured_rows]
    weights = 1.0 / relative_uncertainties[measured_rows] ** 2
    is_accepted = np.ones(len(measured_rows), dtype=bool)
    has_prior = constrained_indices is not None

    def solve(is_accepted, scale):
        """Solve the weighted (and prior-augmented) normal equations; return the coefficients and the normal matrix."""
        accepted_design = design_matrix[is_accepted]
        accepted_weights = weights[is_accepted] / scale**2
        normal_matrix = accepted_design.T @ (accepted_design * accepted_weights[:, None])
        right_hand_side = accepted_design.T @ (measured[is_accepted] * accepted_weights)
        if has_prior:
            normal_matrix[constrained_indices, constrained_indices] += 1.0 / prior_widths**2
            right_hand_side[constrained_indices] += prior_means / prior_widths**2
        return np.linalg.solve(normal_matrix, right_hand_side), normal_matrix

    def normalised_scatter(coefficients, is_accepted):
        """Robust scatter of the residuals divided by their relative uncertainties, over the accepted rows."""
        normalised = (measured - design_matrix @ coefficients) * np.sqrt(weights)
        return max(robust_standard_deviation(normalised[is_accepted]), 1e-12), normalised

    scale = noise_scale if noise_scale is not None else 1.0
    for iteration in range(max_iterations):
        coefficients, normal_matrix = solve(is_accepted, scale)
        scatter, normalised_residuals = normalised_scatter(coefficients, is_accepted)
        if noise_scale is None:
            scale = scatter
        new_is_accepted = np.abs(normalised_residuals) < clip_sigma * scatter
        if np.array_equal(new_is_accepted, is_accepted):
            break
        is_accepted = new_is_accepted

    # Final solution with the final set of accepted rows, and the standard errors of the coefficients

    coefficients, normal_matrix = solve(is_accepted, scale)
    scatter, normalised_residuals = normalised_scatter(coefficients, is_accepted)
    uncertainties = np.sqrt(np.diag(np.linalg.inv(normal_matrix)))
    rms_residual = robust_standard_deviation((measured - design_matrix @ coefficients)[is_accepted])

    return {"coefficients": coefficients, "uncertainties": uncertainties, "noise_scale": scatter,
            "rms_residual": rms_residual, "num_rows_used": int(is_accepted.sum())}





def coefficient_trends(coefficients, uncertainties, is_traced, num_fibers, num_neighbouring_orders, edge_margin=50):
    """
    For each trace, predict its polynomial coefficients from the traces of the same fiber in the neighbouring
    orders: a weighted quadratic fit of each coefficient versus order index, evaluated at the order of the trace
    (the trace itself is left out). Also estimate how much the coefficients of well-sampled traces scatter around
    this trend; that scatter serves as the width of the prior.

    Input:
        coefficients:             array (number of traces, number of coefficients) from the free fits
        uncertainties:            standard errors of those coefficients
        is_traced:                boolean array (number of traces, number of rows), True where the trace was followed
        num_fibers:               number of fibers per order (trace i has fiber i % num_fibers, order i // num_fibers)
        num_neighbouring_orders:  number of nearest orders used for the trend
        edge_margin:              a trace is "complete" if it was followed to within this many rows of both CCD ends

    Output:
        trend_values:             array (number of traces, number of coefficients) with the predicted coefficients
        trend_scatter:            array (number of coefficients,): robust scatter of the complete traces around the trend
    """

    num_traces, num_rows = is_traced.shape
    trace_indices = np.arange(num_traces)
    fiber_index = trace_indices % num_fibers
    order_index = trace_indices // num_fibers
    trend_values = np.zeros_like(coefficients)

    for trace in trace_indices:
        same_fiber = trace_indices[(fiber_index == fiber_index[trace]) & (trace_indices != trace)]
        neighbours = same_fiber[np.argsort(np.abs(order_index[same_fiber] - order_index[trace]), kind="stable")]
        neighbours = neighbours[:num_neighbouring_orders]
        for coefficient in range(coefficients.shape[1]):
            trend = polynomial.polyfit(order_index[neighbours], coefficients[neighbours, coefficient], 2,
                                       w=1.0 / uncertainties[neighbours, coefficient])
            trend_values[trace, coefficient] = polynomial.polyval(order_index[trace], trend)

    is_complete = is_traced[:, :edge_margin].any(axis=1) & is_traced[:, -edge_margin:].any(axis=1)
    reference = is_complete if is_complete.sum() >= 10 else np.ones(num_traces, dtype=bool)
    deviations = coefficients[reference] - trend_values[reference]
    trend_scatter = np.array([robust_standard_deviation(deviations[:, k]) for k in range(coefficients.shape[1])])

    return trend_values, trend_scatter





def rows_with_trace(is_traced, fitted_centres, smoothed_flat, extension_threshold):
    """
    Determine in which rows each trace is present: the rows where its ridge was followed, extended at both ends
    for as long as the smoothed flat at the fitted centre stays above the extension threshold.

    Input:
        is_traced:            boolean array (number of traces, number of rows), True where the ridge was followed
        fitted_centres:       fitted centre column of each trace in every row
        smoothed_flat:        2D smoothed master flat
        extension_threshold:  minimum flux at the fitted centre for a row to be added

    Output:
        has_trace:            boolean array (number of traces, number of rows)
    """

    num_rows, num_columns = smoothed_flat.shape
    rows = np.broadcast_to(np.arange(num_rows), fitted_centres.shape)
    columns = np.clip(np.rint(fitted_centres), 0, num_columns - 1).astype(np.int64)
    is_bright = smoothed_flat[rows, columns] >= extension_threshold
    has_trace = is_traced.copy()

    for trace in range(len(is_traced)):
        traced_rows = np.flatnonzero(is_traced[trace])
        first_row, last_row = traced_rows[0], traced_rows[-1]

        # Count the consecutive bright rows just before the first and just after the last traced row

        bright_before = is_bright[trace, :first_row][::-1]
        num_before = len(bright_before) if bright_before.all() else int(np.argmin(bright_before))
        bright_after = is_bright[trace, last_row + 1:]
        num_after = len(bright_after) if bright_after.all() else int(np.argmin(bright_after))
        has_trace[trace, first_row - num_before:last_row + 1 + num_after] = True

    return has_trace





def find_order_boundaries(smoothed_flat, centre_columns, has_trace, edge_threshold):
    """
    In each row with a trace, the order boundaries are the nearest pixels left and right of the centre column where
    the smoothed flat is at or below the edge threshold (or the CCD edge if there is no such pixel).

    Input:
        smoothed_flat:     2D smoothed master flat
        centre_columns:    integer centre column of each trace in each row
        has_trace:         boolean array (number of traces, number of rows)
        edge_threshold:    flux level that defines the order boundaries

    Output:
        lower_boundaries:  integer array (number of traces, number of rows), 0 in rows without trace
        upper_boundaries:  integer array (number of traces, number of rows), 0 in rows without trace
    """

    num_rows, num_columns = smoothed_flat.shape
    lower_boundaries = np.zeros_like(centre_columns)
    upper_boundaries = np.zeros_like(centre_columns)

    for row in range(num_rows):
        traces = np.flatnonzero(has_trace[:, row])
        if len(traces) == 0:
            continue
        centres = centre_columns[traces, row]
        faint_columns = np.flatnonzero(smoothed_flat[row] <= edge_threshold)
        if len(faint_columns) == 0:
            lower, upper = np.zeros_like(centres), np.full_like(centres, num_columns - 1)
        else:
            index_left = np.searchsorted(faint_columns, centres, side="right") - 1
            index_right = np.searchsorted(faint_columns, centres, side="left")
            lower = np.where(index_left >= 0, faint_columns[np.maximum(index_left, 0)], 0)
            upper = np.where(index_right < len(faint_columns),
                             faint_columns[np.minimum(index_right, len(faint_columns) - 1)], num_columns - 1)
        lower_boundaries[traces, row] = lower
        upper_boundaries[traces, row] = upper

    return lower_boundaries, upper_boundaries





def write_order_mask(path, centre_columns, lower_boundaries, upper_boundaries, fitted_centres, trace_fits,
                     has_trace, num_rows):
    """
    Write the order mask FITS file (see the module documentation for its layout).

    Input:
        path:              output path
        centre_columns:    integer centre column of each trace in each row
        lower_boundaries:  lower column boundary of each trace in each row
        upper_boundaries:  upper column boundary of each trace in each row
        fitted_centres:    sub-pixel centre column, NaN in rows without trace
        trace_fits:        list with the fit result of each trace (see fit_chebyshev_with_clipping)
        has_trace:         boolean array (number of traces, number of rows)
        num_rows:          number of CCD rows, needed to evaluate the Chebyshev polynomials

    Output:
        None
    """

    no_trace = ~has_trace
    images = [np.where(no_trace, 0, image).astype(np.uint16) for image in (centre_columns, lower_boundaries,
                                                                           upper_boundaries)]
    first_rows = np.array([np.flatnonzero(rows)[0] for rows in has_trace])
    last_rows = np.array([np.flatnonzero(rows)[-1] for rows in has_trace])
    num_coefficients = len(trace_fits[0]["coefficients"])

    table = fits.BinTableHDU.from_columns([
        fits.Column(name="trace", format="J", array=np.arange(len(trace_fits))),
        fits.Column(name="first_row", format="J", array=first_rows),
        fits.Column(name="last_row", format="J", array=last_rows),
        fits.Column(name="coefficients", format=f"{num_coefficients}D",
                    array=np.array([fit["coefficients"] for fit in trace_fits])),
        fits.Column(name="uncertainties", format=f"{num_coefficients}D",
                    array=np.array([fit["uncertainties"] for fit in trace_fits])),
        fits.Column(name="rms_residual", format="D", array=np.array([fit["rms_residual"] for fit in trace_fits])),
        fits.Column(name="noise_scale", format="D", array=np.array([fit["noise_scale"] for fit in trace_fits])),
        fits.Column(name="num_rows_used", format="J", array=np.array([fit["num_rows_used"] for fit in trace_fits]))])
    table.header["EXTNAME"] = "TRACE_FIT"
    table.header["NUMROWS"] = (num_rows, "Number of CCD rows")
    table.header["COMMENT"] = "centre column = chebval(t, coefficients), with t = 2 * row / (NUMROWS - 1) - 1"

    os.makedirs(os.path.dirname(path), exist_ok=True)
    hdus = [fits.PrimaryHDU(images[0]),
            fits.ImageHDU(images[1], name="EXTNAME"),
            fits.ImageHDU(images[2], name="EXTNAME2"),
            fits.ImageHDU(fitted_centres.astype(np.float32), name="TRACE_CENTRE"),
            table]
    fits.HDUList(hdus).writeto(path, overwrite=True)





def write_images(path, images, names):
    """
    Write one or more images to a FITS file, the first one in the primary HDU.

    Input:
        path:    output path (the directory is created if needed)
        images:  list of 2D arrays
        names:   list of extension names (the first one, for the primary HDU, is ignored)

    Output:
        None
    """

    os.makedirs(os.path.dirname(path), exist_ok=True)
    hdus = [fits.PrimaryHDU(images[0])]
    for image, name in zip(images[1:], names[1:]):
        hdus.append(fits.ImageHDU(image, name=name))
    fits.HDUList(hdus).writeto(path, overwrite=True)
