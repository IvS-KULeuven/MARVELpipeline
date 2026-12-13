"""
Flat-relative optimal extraction of the 1D spectra

Flat-relative optimal extraction (Zechmeister et al. 2014) of all orders/fibers of a set of 2D science images.
For each order/fiber and each CCD row:

    spectrum = sum(S * F * w) / sum(F * F * w)     with weights w = 1 / variance(S)

where S is the science image and F the master flat, summed over the cross-order pixels given by the 2D order mask.
For the science fibers (2-5) pixels with S <= std(dark) get weight 0. Fiber 1 (calibration) is not thresholded.

The images are in ADU. The variance of a pixel, in ADU^2, is the readout noise plus the photon noise:

    variance(S) = (readout_noise / gain)^2 + max(S, 0) / gain

with the readout noise in electrons and the gain in e-/ADU. Both can be a single number for the whole CCD, or a map
(a FITS image of the same size as the CCD images), e.g. when the CCD is read out through several amplifiers with
different properties.

Because w is the inverse variance of each pixel, the variance of the extracted spectrum is (Zechmeister et al. 2014)

    variance(spectrum) = 1 / sum(F * F * w)

Its square root is written as the column "spectrum_error", next to "x_pixel" and "spectrum".
Note: this assumes S is a single exposure. For a combined frame (e.g. a master ThAr made from several exposures)
the true variance is different, so its spectrum_error is only approximate.

The order mask is the same for all science images, so the pixels to be summed are determined once. For each image
the computation is then a single gather of those pixels followed by segmented sums.
"""

import os
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.io import fits



class FlatRelativeOptimalExtraction:

    def __init__(self, readout_noise=5.0, gain=0.58):
        """
        Input:
            readout_noise: readout noise [e-]. Either a number, valid for every pixel, or a map: a 2D array or the
                           path of a FITS file whose primary HDU is an image of the same size as the CCD images.
            gain:          gain [e-/ADU]. A number or a map, as for readout_noise.
        """

        self.readout_noise = readout_noise
        self.gain = gain



    @staticmethod
    def detector_values_at_pixels(value, name, image_shape, pixel_index):
        """
        Values of a detector property (gain or readout noise) at the pixels that are extracted.

        Input:
            value:          a number, a 2D array, or the path of a FITS file with a 2D image
            name:           name of the property, used in error messages
            image_shape:    shape of the CCD images
            pixel_index:    flat indices of the extracted pixels

        Output:
            a float if value is a number, otherwise a float32 array with the value at each extracted pixel
        """

        if isinstance(value, (str, os.PathLike)):
            value = fits.getdata(value)
        value = np.asarray(value, dtype=np.float64)

        if value.ndim == 0:
            values = float(value)
        elif value.shape != image_shape:
            raise ValueError(f"The {name} map has shape {value.shape}, but the CCD images have shape {image_shape}.")
        else:
            values = value.ravel()[pixel_index].astype(np.float32)   # float32: these arrays are as large as the
                                                                       # number of extracted pixels
        # Both must be positive: a zero readout noise would give an infinite weight to pixels with zero flux
        if not np.all(np.isfinite(values) & (values > 0.0)):
            raise ValueError(f"The {name} must be finite and positive at all extracted pixels.")
        return values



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
        image_shape = flat.shape
        num_cols = image_shape[1]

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

        # Gain and squared readout noise in ADU, either one number or one value per extracted pixel

        gain = self.detector_values_at_pixels(self.gain, "gain", image_shape, pixel_index)
        readout_noise = self.detector_values_at_pixels(self.readout_noise, "readout noise", image_shape, pixel_index)
        rn2 = (readout_noise / gain)**2                                  # [ADU^2]

        # Read the images in a background thread, so that reading the next image overlaps with processing
        # the current one. Reading the whole image at once (no memmap) is much faster than gathering from a memmap.

        with ThreadPoolExecutor(max_workers=1) as reader:
            next_image = reader.submit(fits.getdata, science_paths[0], memmap=False) if len(science_paths) > 0 else None

            for i, output_path in enumerate(output_paths[:len(science_paths)]):
                science = next_image.result()
                if i + 1 < len(science_paths):
                    next_image = reader.submit(fits.getdata, science_paths[i + 1], memmap=False)
                self._extract_one_image(science, output_path, pixel_index, seg_start, is_calibration_pixel,
                                        flat_pixels, flat_flat, spectrum_bounds, xpixel, stdev_dark, rn2, gain,
                                        num_spectra)



    @staticmethod
    def _extract_one_image(science, output_path, pixel_index, seg_start, is_calibration_pixel,
                           flat_pixels, flat_flat, spectrum_bounds, xpixel, stdev_dark, rn2, gain, num_spectra):

        science_pixels = science.ravel()[pixel_index].astype(np.float64)
        if science.dtype.kind == "f":
            science_pixels = np.trunc(science_pixels)                # Images are processed as integer counts
        del science

        # Inverse variance of each pixel [1/ADU^2]: readout noise plus photon noise. Negative values (noise around
        # zero flux) have no photon noise; without the max() they could even give negative weights.

        weights = 1.0 / (rn2 + np.maximum(science_pixels, 0.0) / gain)
        weights[~is_calibration_pixel & (science_pixels <= stdev_dark)] = 0.0

        numerator = np.add.reduceat(science_pixels * flat_pixels * weights, seg_start)
        denominator = np.add.reduceat(flat_flat * weights, seg_start)
        with np.errstate(invalid="ignore", divide="ignore"):
            spectrum = (numerator / denominator).astype(np.float32)

            # Uncertainty of the extracted flux: variance = 1 / sum(F^2 w). Rows where all pixels have weight 0 have
            # no flux estimate, so their error is NaN as well.
            spectrum_error = np.where(denominator > 0, np.sqrt(1.0 / denominator), np.nan).astype(np.float32)

        # Write one binary table per order/fiber

        hdus = [fits.PrimaryHDU()]
        for ispec in range(num_spectra):
            fib = 5 - ispec % 5
            order = 98 - ispec // 5                                  # 98 (blue) down to 33 (red)
            lo, hi = spectrum_bounds[ispec], spectrum_bounds[ispec + 1]
            data = np.empty(hi - lo, dtype=[("x_pixel", ">i4"), ("spectrum", ">f4"), ("spectrum_error", ">f4")])
            data["x_pixel"] = xpixel[lo:hi]
            data["spectrum"] = spectrum[lo:hi]
            data["spectrum_error"] = spectrum_error[lo:hi]
            hdu = fits.BinTableHDU(data)
            hdu.header["EXTNAME"] = f"order: {order}, fiber: {fib}"  # Not via name=, which converts to upper case
            hdus.append(hdu)

        os.makedirs(os.path.dirname(output_path), exist_ok=True)
        fits.HDUList(hdus).writeto(output_path, overwrite=True)
