"""
Flat-relative optimal extraction of the 1D spectra

Flat-relative optimal extraction (Zechmeister et al. 2014) of all orders/fibers of a set of 2D science images.
For each order/fiber and each CCD row:

    spectrum = sum(S * F * w) / sum(F * F * w)     with weights w = 1 / (readout_noise^2 + S)

where S is the science image and F the master flat, summed over the cross-order pixels given by the 2D order mask.
For the science fibers (2-5) pixels with S <= std(dark) get weight 0. Fiber 1 (calibration) is not thresholded.

The order mask is the same for all science images, so the pixels to be summed are determined once. For each image
the computation is then a single gather of those pixels followed by segmented sums.
"""

import os
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.io import fits



class FlatRelativeOptimalExtraction:

    def __init__(self, readout_noise=5.0, gain=3.0):
        self.readout_noise = readout_noise / gain                    # [ADU/pix]



    def run(self, master_dark_path, master_flat_path, order_mask_path, science_paths, output_paths):
        """
        Input:
            master_dark_path:  path to the master dark FITS file (only the STD_DARK keyword is used)
            master_flat_path:  path to the master flat FITS file
            order_mask_path:   path to the FITS file with the 2D order mask (ridge, lower and upper boundaries)
            science_paths:     list of paths to the bias and dark subtracted science images
            output_paths:      list of paths of the output FITS files with the extracted 1D spectra
        """

        stdev_dark = float(int(fits.getheader(master_dark_path)["STD_DARK"]))

        with fits.open(order_mask_path) as hdul:
            lower = hdul[1].data.astype(np.int64)
            upper = hdul[2].data.astype(np.int64)
        num_spectra, num_rows = lower.shape

        flat = fits.getdata(master_flat_path).astype(np.float64)
        num_cols = flat.shape[1]

        # Rows where an order/fiber is present. A row is skipped only if both boundaries are 0.

        ispectrum, irow = np.nonzero((lower != 0) | (upper != 0))       # row-major: grouped per spectrum, increasing row
        begin = irow * num_cols + lower[ispectrum, irow]                 # flat index of the first pixel of each segment
        length = upper[ispectrum, irow] - lower[ispectrum, irow] + 1
        num_segments = len(begin)

        # Flat indices of all pixels in all segments, and the start of each segment in that list

        seg_start = np.zeros(num_segments, dtype=np.int64)
        np.cumsum(length[:-1], out=seg_start[1:])
        pixel_index = np.repeat(begin - seg_start, length) + np.arange(seg_start[-1] + length[-1])

        fiber = 5 - ispectrum % 5                                        # Fiber 1 is the calibration fiber
        is_calibration_pixel = np.repeat(fiber == 1, length)

        flat_pixels = flat.ravel()[pixel_index]
        flat_flat = flat_pixels * flat_pixels
        del flat

        # Where each spectrum starts and stops in the list of segments

        spectrum_bounds = np.searchsorted(ispectrum, np.arange(num_spectra + 1))
        xpixel = irow.astype(np.int32)

        rn2 = self.readout_noise * self.readout_noise

        # Read the images in a background thread, so that reading the next image overlaps with processing
        # the current one. Reading the whole image at once (no memmap) is much faster than gathering from a memmap.

        with ThreadPoolExecutor(max_workers=1) as reader:
            next_image = reader.submit(fits.getdata, science_paths[0], memmap=False) if len(science_paths) > 0 else None

            for i, output_path in enumerate(output_paths[:len(science_paths)]):
                science = next_image.result()
                if i + 1 < len(science_paths):
                    next_image = reader.submit(fits.getdata, science_paths[i + 1], memmap=False)
                self._extract_one_image(science, output_path, pixel_index, seg_start, is_calibration_pixel,
                                        flat_pixels, flat_flat, spectrum_bounds, xpixel, stdev_dark, rn2, num_spectra)



    @staticmethod
    def _extract_one_image(science, output_path, pixel_index, seg_start, is_calibration_pixel,
                           flat_pixels, flat_flat, spectrum_bounds, xpixel, stdev_dark, rn2, num_spectra):

        science_pixels = science.ravel()[pixel_index].astype(np.float64)
        if science.dtype.kind == "f":
            science_pixels = np.trunc(science_pixels)                # Images are processed as integer counts
        del science

        weights = 1.0 / (rn2 + science_pixels)
        weights[~is_calibration_pixel & (science_pixels <= stdev_dark)] = 0.0

        numerator = np.add.reduceat(science_pixels * flat_pixels * weights, seg_start)
        denominator = np.add.reduceat(flat_flat * weights, seg_start)
        with np.errstate(invalid="ignore", divide="ignore"):
            spectrum = (numerator / denominator).astype(np.float32)

        # Write one binary table per order/fiber

        hdus = [fits.PrimaryHDU()]
        for ispec in range(num_spectra):
            fib = 5 - ispec % 5
            order = 98 - ispec // 5                                  # 98 (blue) down to 33 (red)
            lo, hi = spectrum_bounds[ispec], spectrum_bounds[ispec + 1]
            data = np.empty(hi - lo, dtype=[("x_pixel", ">i4"), ("spectrum", ">f4")])
            data["x_pixel"] = xpixel[lo:hi]
            data["spectrum"] = spectrum[lo:hi]
            hdu = fits.BinTableHDU(data)
            hdu.header["EXTNAME"] = f"order: {order}, fiber: {fib}"  # Not via name=, which converts to upper case
            hdus.append(hdu)

        os.makedirs(os.path.dirname(output_path), exist_ok=True)
        fits.HDUList(hdus).writeto(output_path, overwrite=True)
