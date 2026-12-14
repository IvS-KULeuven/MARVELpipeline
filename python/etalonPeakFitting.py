"""
Etalon peak fitting

Locates the etalon emission lines in the calibration fiber (fiber 1) of each order and fits each line with

    flux(x) = background + amplitude * exp(-0.5 * (x - center)^2 / sigma^2)

using the 11 pixels centred on the peak. The two linear parameters
(background, amplitude) are eliminated with variable projection, and the two nonlinear parameters (center, sigma^2)
are fitted with Levenberg-Marquardt. Speed comes from fitting all peaks of a FITS file simultaneously.

Note: the column 'err_sigma' contains the standard error of sigma^2, not of sigma.
"""

import os
import re
import bisect
import numpy as np
from astropy.io import fits



# Image type of a frame with an etalon in the calibration fiber (fiber 1), e.g. ESSSS or ETTTT, in the file name
ETALON_FRAME = re.compile(r"_E[A-Z]{4}_")

COLUMNS = ["background", "center", "sigma", "amplitude", "err_background", "err_center",
           "err_sigma", "err_amplitude", "reduced_chisquare", "sigma_noise"]



class EtalonPeakFitting:

    def __init__(self, half_window=5, max_iterations=200):
        self.half_window = half_window                       # A peak is fitted using 2*half_window+1 points
        self.max_iterations = max_iterations



    def run(self, input_paths, output_paths):
        """
        Input:
            input_paths:   paths to the FITS files with the 1D extracted orders
            output_paths:  paths of the output FITS files with the fit parameters of the etalon peaks
        """

        for input_path, output_path in zip(input_paths, output_paths):

            if not ETALON_FRAME.search(os.path.basename(input_path)):   # Only frames with an etalon in the
                continue                                                 # calibration fiber (ESSSS, ETTTT, ...)

            # Collect the fit windows of all peaks of all orders in this file

            order_names = []
            x_windows, flux_windows, num_peaks = [], [], []
            offsets = np.arange(-self.half_window, self.half_window + 1)

            with fits.open(input_path) as hdul:
                for hdu in hdul[1:]:
                    order_name, fiber_name = hdu.header["EXTNAME"].split(",")
                    if fiber_name != " fiber: 1":
                        continue
                    xpixel = hdu.data["x_pixel"].astype(np.float64)
                    flux = hdu.data["spectrum"].astype(np.float64)
                    ipeaks = find_peaks(flux)
                    window = ipeaks[:, None] + offsets
                    order_names.append(order_name)
                    x_windows.append(xpixel[window])
                    flux_windows.append(flux[window])
                    num_peaks.append(len(ipeaks))

            x = np.concatenate(x_windows)
            y = np.concatenate(flux_windows)
            initial_center = x[:, self.half_window]

            results, accepted = self.fit_gaussians(x, y, initial_center)

            # Write the fit parameters, one table per order

            hdus = [fits.PrimaryHDU()]
            bounds = np.concatenate([[0], np.cumsum(num_peaks)])
            for iorder, order_name in enumerate(order_names):
                lo, hi = bounds[iorder], bounds[iorder + 1]
                keep = accepted[lo:hi]
                data = np.empty(keep.sum(), dtype=[(name, ">f4") for name in COLUMNS])
                for name in COLUMNS:
                    data[name] = results[name][lo:hi][keep]
                hdu = fits.BinTableHDU(data)
                hdu.header["EXTNAME"] = order_name             # Not via name=, which converts to upper case
                hdus.append(hdu)

            os.makedirs(os.path.dirname(output_path), exist_ok=True)
            fits.HDUList(hdus).writeto(output_path, overwrite=True)



    def fit_gaussians(self, x, y, initial_center):
        """
        Fit background + amplitude * exp(-0.5*(x-center)^2/sigmasq) to each row of x and y.

        Input:
            x, y:            arrays of shape (num_peaks, num_points)
            initial_center:  array of shape (num_peaks,)

        Output:
            results:   dict with for each output column an array of shape (num_peaks,)
            accepted:  boolean array, True for the fits that converged and pass the sanity checks
        """

        num_peaks, num_points = x.shape
        alpha = np.column_stack([initial_center, np.ones(num_peaks)])  # Nonlinear parameters: center, sigma^2
        damping = np.full(num_peaks, 1.0e-3)
        converged = np.zeros(num_peaks, dtype=bool)
        failed = ~np.isfinite(y).all(axis=1)
        active = np.flatnonzero(~failed)

        cost = np.full(num_peaks, np.inf)
        cost[active] = projected_fit(x[active], y[active], alpha[active])[0]

        for iteration in range(self.max_iterations):
            if len(active) == 0:
                break

            xa, ya, aa = x[active], y[active], alpha[active]
            current_cost, residual, jac = projected_fit(xa, ya, aa, with_jacobian=True)

            # Levenberg-Marquardt step with Marquardt's scaling: (J^T J + lambda diag(J^T J)) delta = J^T r

            JtJ = np.einsum("nki,nkj->nij", jac, jac)
            Jtr = np.einsum("nki,nk->ni", jac, residual)
            lam = damping[active]
            A = JtJ.copy()
            A[:, 0, 0] *= 1.0 + lam
            A[:, 1, 1] *= 1.0 + lam
            det = A[:, 0, 0] * A[:, 1, 1] - A[:, 0, 1] * A[:, 1, 0]
            with np.errstate(invalid="ignore", divide="ignore"):
                delta = np.column_stack([( A[:, 1, 1] * Jtr[:, 0] - A[:, 0, 1] * Jtr[:, 1]) / det,
                                         (-A[:, 1, 0] * Jtr[:, 0] + A[:, 0, 0] * Jtr[:, 1]) / det])
            trial = aa + delta

            valid = np.isfinite(trial).all(axis=1) & (trial[:, 1] > 0)
            trial_cost = np.full(len(active), np.inf)
            if valid.any():
                trial_cost[valid] = projected_fit(xa[valid], ya[valid], trial[valid])[0]

            better = trial_cost < current_cost
            alpha[active[better]] = trial[better]
            cost[active[better]] = trial_cost[better]
            damping[active] = np.where(better, lam * 0.1, lam * 10.0)

            # Convergence: the relative change in cost or in the parameters reached the limits of double precision,
            # or the gradient vanished. A fit whose damping exploded can no longer make progress.

            eps = 30 * np.finfo(np.float64).eps
            small_cost_change = np.abs(current_cost - np.where(better, trial_cost, current_cost)) <= eps * current_cost
            small_step = (np.abs(delta) <= eps * (np.abs(aa) + eps)).all(axis=1)
            zero_gradient = (np.abs(Jtr) <= eps * np.sqrt(np.einsum("nii->ni", JtJ) * current_cost[:, None])).all(axis=1)
            done = (better & (small_cost_change | small_step)) | zero_gradient | (current_cost == 0)
            stuck = (~better) & (lam > 1e16)
            converged[active[done | stuck]] = True
            failed[active[~np.isfinite(current_cost)]] = True
            active = active[~(done | stuck) & np.isfinite(current_cost)]

        failed[active] = True                                # Reached the maximum number of iterations

        # Statistics at the solution: covariance = reduced_chi2 * (H^T H)^-1, with H the Jacobian
        # of the model with respect to (background, amplitude, center, sigma^2).

        background, amplitude, gauss, residual = linear_solution(x, y, alpha)
        d = x - alpha[:, :1]
        sigmasq = alpha[:, 1:]
        H = np.stack([np.ones_like(x), gauss,
                      amplitude[:, None] * d / sigmasq * gauss,
                      amplitude[:, None] * 0.5 * d**2 / sigmasq**2 * gauss], axis=2)
        HtH = np.einsum("nki,nkj->nij", H, H)
        ok = np.isfinite(HtH).all(axis=(1, 2)) & ~failed
        covariance = np.full_like(HtH, np.nan)
        covariance[ok] = invert(HtH[ok])

        dof = num_points - 4
        reduced_chi2 = np.sum(residual**2, axis=1) / dof
        with np.errstate(invalid="ignore"):
            variance = np.einsum("nii->ni", covariance) * reduced_chi2[:, None]
            errors = np.sqrt(variance)
            results = {"background":        background,
                       "center":            alpha[:, 0],
                       "sigma":             np.sqrt(alpha[:, 1]),
                       "amplitude":         amplitude,
                       "err_background":    errors[:, 0],
                       "err_center":        errors[:, 2],
                       "err_sigma":         errors[:, 3],
                       "err_amplitude":     errors[:, 1],
                       "reduced_chisquare": reduced_chi2,
                       "sigma_noise":       np.sqrt(reduced_chi2)}

        accepted = converged & ~failed & np.isfinite(covariance).all(axis=(1, 2))
        accepted &= (amplitude > 0) & (results["err_center"] != 0) & (results["err_sigma"] != 0)

        return results, accepted





def linear_solution(x, y, alpha):
    """
    For given nonlinear parameters alpha = (center, sigma^2), solve the linear least-squares problem
    y = background + amplitude * gauss. Returns background, amplitude, gauss and the residuals.
    """

    d = x - alpha[:, :1]
    gauss = np.exp(-0.5 * d**2 / alpha[:, 1:])
    gauss_mean = gauss.mean(axis=1, keepdims=True)
    y_mean = y.mean(axis=1, keepdims=True)
    gauss_centered = gauss - gauss_mean
    with np.errstate(invalid="ignore", divide="ignore"):
        amplitude = np.sum(gauss_centered * (y - y_mean), axis=1) / np.sum(gauss_centered**2, axis=1)
    background = y_mean[:, 0] - amplitude * gauss_mean[:, 0]
    residual = y - background[:, None] - amplitude[:, None] * gauss
    return background, amplitude, gauss, residual





def projected_fit(x, y, alpha, with_jacobian=False):
    """
    Variable projection functional: the sum of squared residuals after eliminating the linear parameters.
    Optionally also returns the residuals and the Kaufman approximation of the Jacobian with respect to
    (center, sigma^2), projected onto the orthogonal complement of the span of the basis functions (1, gauss).
    """

    background, amplitude, gauss, residual = linear_solution(x, y, alpha)
    cost = np.sum(residual**2, axis=1)
    cost[~np.isfinite(cost)] = np.inf
    if not with_jacobian:
        return cost, None, None

    d = x - alpha[:, :1]
    sigmasq = alpha[:, 1:]
    jac = np.stack([amplitude[:, None] * d / sigmasq * gauss,
                    amplitude[:, None] * 0.5 * d**2 / sigmasq**2 * gauss], axis=2)

    # Project out the components along the basis functions 1 and gauss

    gauss_centered = gauss - gauss.mean(axis=1, keepdims=True)
    jac = jac - jac.mean(axis=1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        coefficient = np.einsum("nk,nkj->nj", gauss_centered, jac) / np.sum(gauss_centered**2, axis=1)[:, None]
    jac = jac - gauss_centered[:, :, None] * coefficient[:, None, :]

    return cost, residual, jac





def invert(matrices):
    """Invert a stack of matrices, giving NaN for the singular ones."""

    try:
        return np.linalg.inv(matrices)
    except np.linalg.LinAlgError:
        result = np.full_like(matrices, np.nan)
        for i, matrix in enumerate(matrices):
            try:
                result[i] = np.linalg.inv(matrix)
            except np.linalg.LinAlgError:
                pass
        return result





def find_peaks(flux):
    """
    Indices of the etalon peaks: a local maximum that is strictly higher than its
    two left neighbours, at least as high as its two right neighbours (so a plateau gives its leftmost point),
    and higher than half the 95% quantile of flux[1:2001]. The first and last 6 points are skipped.
    """

    n = np.arange(6, len(flux) - 6)
    f = flux[n]
    is_local_max = (flux[n - 2] < f) & (flux[n - 1] < f) & (f >= flux[n + 1]) & (f >= flux[n + 2])
    candidates = n[is_local_max]
    peak_flux = flux[candidates]

    # The threshold uses the approximate CKMS quantile, which is within a few ranks of the exact one.
    # Only when a candidate peak lies close to the threshold does the exact CKMS result matter, so only
    # then is it computed (it is slow in pure Python).

    sample = flux[1:2001]
    if np.isfinite(sample).all():
        sorted_sample = np.sort(sample)
        nphi = int(0.95 * len(sample))
        lowest = sorted_sample[max(nphi - 100, 0)]
        highest = sorted_sample[min(nphi + 100, len(sample) - 1)]
        ambiguous = (peak_flux > 0.5 * lowest) & (peak_flux <= 0.5 * highest)
        if not ambiguous.any():
            return candidates[peak_flux > 0.5 * highest]

    return candidates[peak_flux > 0.5 * ckms_quantile(sample.tolist(), 0.95, 0.01)]





def ckms_quantile(values, q, error):
    """
    CKMS approximate quantile (Cormode, Korn, Muthukrishnan & Srivastava 2005), for fewer than 2048 values
    (then the sample store consists of a single sorted list).
    """

    def invariant(r):
        return max(int(np.floor(2.0 * error * r)), 1)

    insert_threshold = max(int(1.0 / (2.0 * error)), 1)
    v, g, delta = [], [], []
    inserts = 0
    has_nan = any(value != value for value in values)

    for value in values:
        if not v or v[0] >= value:
            v.insert(0, value); g.insert(0, 1); delta.insert(0, 0)
        elif v[-1] < value:
            v.append(value); g.append(1); delta.append(0)
        else:
            # Position of the first stored value that is not smaller. With NaNs the list is not sorted,
            # so then do a linear scan.
            if has_nan:
                r = next((i for i, w in enumerate(v) if not w < value), len(v))
            else:
                r = bisect.bisect_left(v, value)
            v.insert(r, value); g.insert(r, 1); delta.insert(r, invariant(r) - 1)

        inserts = (inserts + 1) % insert_threshold
        if inserts == 0 and len(v) >= 3:                     # Compress
            cur, nxt, r = 0, 1, 1
            while nxt < len(v):
                if g[cur] + g[nxt] + delta[nxt] <= invariant(r):
                    v[cur] = v[nxt]; g[cur] += g[nxt]; delta[cur] = delta[nxt]
                    del v[nxt], g[nxt], delta[nxt]
                else:
                    cur = nxt
                    nxt += 1
                r += 1

    if not v:
        return 0.2
    nphi = q * len(values)
    rhs = nphi + invariant(nphi) / 2.0
    r = 0
    for i in range(1, len(v)):
        r += g[i - 1]
        if r + g[i] + delta[i] > rhs:
            return v[i - 1]
    return v[-1]
