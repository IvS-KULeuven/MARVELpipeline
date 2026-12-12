"""
2D order mask determination

Traces each order/fiber on the smoothed master flat and determines, for each CCD row, the column of the
order ridge (maximum flux) and the left and right column boundaries of the order. Speed comes from processing
all orders/fibers simultaneously, one CCD row at a time.
"""

import os
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter



class OrderMaskDetermination:

    def __init__(self):
        pass



    def run(self, master_flat_path, mask_output_path, smoothed_master_flat_output_path):
        """
        Input:
            master_flat_path:                  path to the master flat FITS file
            mask_output_path:                  path of the output FITS file with 3 images (num_spectra x num_rows):
                                               the ridge column, the lower and the upper column boundary of each order
            smoothed_master_flat_output_path:  path of the output FITS file with the smoothed master flat
        """

        # Read the master flat and truncate its float64 values to integers.

        with fits.open(master_flat_path) as hdul:
            header = hdul[0].header
            master_flat = np.trunc(hdul[0].data).astype(np.float64)

        stdev_dark = np.uint32(int(header["STD_DARK"]))
        num_rows_ccd = int(header["ROWS"])
        num_cols_ccd = int(header["COLS"])

        # Smooth the master flat with a Gaussian kernel (radius = int(3*0.7+0.5) = 2 pixels, reflective borders).
        # Casting to unsigned int truncates, and negative values are set to 0.

        smoothed = smooth_in_blocks(master_flat, sigma=0.7, truncate=3)
        del master_flat
        np.clip(smoothed, 0, 2**32 - 1, out=smoothed)
        smoothed = smoothed.astype(np.uint32)

        self._write_images(smoothed_master_flat_output_path, [smoothed.astype(np.uint16)], [None])

        # Find the maxima of all orders in all fibers along the middle row

        threshold_ridge = np.int64(10 * stdev_dark)
        threshold_edge = np.int64(5 * stdev_dark)

        middle = num_rows_ccd // 2
        row = smoothed[middle].astype(np.int64)
        icol = np.arange(1, num_cols_ccd - 1)
        is_max = (row[icol] > threshold_ridge) & (row[icol] >= row[icol - 1]) & (row[icol] > row[icol + 1])
        icol_maxima = icol[is_max]
        num_spectra = len(icol_maxima)

        # Pixels at or below the order-edge threshold. The order boundaries are the first such pixels
        # left and right of the ridge.

        below_edge = smoothed <= threshold_edge

        max_ridge = np.zeros((num_spectra, num_rows_ccd), dtype=np.uint32)
        lower_boundaries = np.zeros((num_spectra, num_rows_ccd), dtype=np.uint32)
        upper_boundaries = np.zeros((num_spectra, num_rows_ccd), dtype=np.uint32)

        # Trace all orders simultaneously: first from the middle row downwards, then from the row
        # just above the middle upwards. An order stops being traced as soon as its ridge falls below threshold.

        offsets = np.arange(-2, 2)                      # The ridge search looks at columns c-2, c-1, c, c+1

        for rows in (range(middle, -1, -1), range(middle + 1, num_rows_ccd)):
            icol_max = icol_maxima.copy()
            active = np.arange(num_spectra)

            for irow in rows:
                if len(active) == 0:
                    break
                row = smoothed[irow]

                if irow != middle:
                    # Move the ridge to the brightest pixel in a small window. Ties keep the current column,
                    # otherwise the leftmost of the maximum values wins.
                    window = icol_max[:, None] + offsets
                    valid = (window >= 0) & (window < num_cols_ccd)
                    values = np.where(valid, row[np.clip(window, 0, num_cols_ccd - 1)].astype(np.int64), -1)
                    imax = values.argmax(axis=1)
                    better = values[np.arange(len(imax)), imax] > values[:, 2]
                    icol_max = np.where(better, icol_max + offsets[imax], icol_max)

                # Stop tracing the orders whose ridge is too faint

                still_bright = row[icol_max] >= threshold_ridge
                if not still_bright.all():
                    active = active[still_bright]
                    icol_max = icol_max[still_bright]
                    if len(active) == 0:
                        break

                # Search the order boundaries: the nearest below-threshold pixel on each side,
                # or the CCD edge if there is none.

                edges = np.flatnonzero(below_edge[irow])
                if len(edges) == 0:
                    left = np.zeros_like(icol_max)
                    right = np.full_like(icol_max, num_cols_ccd - 1)
                else:
                    ileft = np.searchsorted(edges, icol_max, side="right") - 1
                    iright = np.searchsorted(edges, icol_max, side="left")
                    left = np.where(ileft >= 0, edges[np.maximum(ileft, 0)], 0)
                    right = np.where(iright < len(edges), edges[np.minimum(iright, len(edges) - 1)], num_cols_ccd - 1)

                max_ridge[active, irow] = icol_max
                lower_boundaries[active, irow] = left
                upper_boundaries[active, irow] = right

        # Save the order mask info to a FITS file: one image each for the ridge, the lower and the upper boundaries

        self._write_images(mask_output_path,
                           [max_ridge.astype(np.uint16), lower_boundaries.astype(np.uint16), upper_boundaries.astype(np.uint16)],
                           [None, "EXTNAME", "EXTNAME2"])



    @staticmethod
    def _write_images(path, images, names):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        hdus = [fits.PrimaryHDU(images[0])]
        for image, name in zip(images[1:], names[1:]):
            hdus.append(fits.ImageHDU(image, name=name))
        fits.HDUList(hdus).writeto(path, overwrite=True)





def smooth_in_blocks(image, sigma, truncate, num_threads=4):
    """
    Gaussian smoothing with reflective borders, identical to scipy.ndimage.gaussian_filter(image, sigma,
    mode="reflect", truncate=truncate), but computed in blocks of rows in parallel threads (scipy releases the GIL).
    Each block gets a margin of 'radius' rows on both sides so that its rows see exactly the same neighbours.
    """

    radius = int(truncate * sigma + 0.5)
    num_rows = image.shape[0]
    edges = np.linspace(0, num_rows, 2 * num_threads + 1).astype(int)
    smoothed = np.empty_like(image)

    def smooth_block(iblock):
        first, last = edges[iblock], edges[iblock + 1]
        lo, hi = max(first - radius, 0), min(last + radius, num_rows)
        block = gaussian_filter(image[lo:hi], sigma=sigma, order=0, mode="reflect", truncate=truncate)
        smoothed[first:last] = block[first - lo:last - lo]

    with ThreadPoolExecutor(max_workers=num_threads) as pool:
        list(pool.map(smooth_block, range(len(edges) - 1)))

    return smoothed
