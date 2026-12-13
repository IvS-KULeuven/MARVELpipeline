import os
import yaml
import tools
import time
from pathlib import Path
import numpy as np
from astropy.io import fits






class BiasAndDarkCorrectedScienceFrames:
    """
    Class that subtracts the electronic offset (bias) and the dark current from the science image.
    """

    def __init__(self):
        pass



    def run(self, rawScienceImagePaths, masterBiasPath, masterDarkPath, outputPaths=None):
        """
        Create the bias and dark subtracted science image

        Input:
            rawSciencePaths: list of strings, full paths to the 2D raw science fits file
            masterBiasPath:  string containing the full path to the 2D master bias fits file
            masterDarkPath:  string containing the full path to the 2D master dark fits file
            outputPaths:     If None, nothing is saved. Otherwise, a list of the same size
                             as rawScienceImagePath, containing the output filenames, incl
                             the extension ".fits".

        Output:
            biasAndDarkSubtractedScienceImages: list of 2D numpy arrays: bias and dark corrected science images [ADU]
        """

        # Get all the relevant bias and dark images

        masterBias = tools.getImage(masterBiasPath)
        masterDark = tools.getImage(masterDarkPath)

        # Number of raw frames combined into each master frame. They determine the noise of the master frames, which
        # the subtraction adds to every science frame; the optimal extraction needs them for its pixel variances.
        # Master frames made before these keywords existed give None, and then no master-frame noise is assumed.

        numBiasFrames = fits.getheader(masterBiasPath).get("NFRAMES")
        numDarkFrames = fits.getheader(masterDarkPath).get("NFRAMES")

        # Extract the exposure time for which the dark current image was measured.

        darkFileStem = Path(masterDarkPath).stem
        darkExposureTime = float(darkFileStem[-4:])

        # Verify if the output file list has the same size as the input file list

        if outputPaths is not None:
            if len(rawScienceImagePaths) != len(outputPaths):
                print("Error: BiasAndDarkCorrectedScienceFrames: list of input paths has not the same size as list of output paths")
                return None

        # Process each of the raw 2D science images

        biasAndDarkSubtractedScienceImages = []

        for n in range(len(rawScienceImagePaths)):
            scienceImage = tools.getImage(rawScienceImagePaths[n])
            scienceFileStem = Path(rawScienceImagePaths[n]).stem
            scienceExposureTime = float(scienceFileStem[-4:])

            # Subtract the master bias and the master dark, scaled to the exposure time, pixel by pixel. This removes
            # the bias structure (e.g. different levels per readout amplifier) and the hot pixels. The price is that
            # the noise of the master frames is added to every science frame (see the algorithm description).

            scienceImage = scienceImage - masterBias - masterDark / darkExposureTime * scienceExposureTime

            # Zero all negative values

            scienceImage[scienceImage < 0] = 0

            # Convert float64 values in science images to int32. Round rather than truncate: the scaled dark is not
            # an integer, and truncation would lower every pixel by 0.5 ADU on average.

            biasAndDarkSubtractedScienceImages.append(np.rint(scienceImage).astype(np.int32))

            if outputPaths is not None:

                # Make sure that the output directories exist, if not create them

                outputDirectory = Path(outputPaths[n]).parent.absolute()
                if not os.path.exists(outputDirectory):
                    os.makedirs(outputDirectory)

                # Save the shape of the image in a header 

                num_row, num_col = scienceImage.shape
                hdr = fits.Header()
                hdr["rows"] = num_row
                hdr["cols"] = num_col

                # What the optimal extraction needs to compute the noise added by the master frames:
                # S = S_raw - B - DARKSCAL * D, with B a median of NBIAS frames and D a median of NDARK frames minus B

                if numBiasFrames is not None and numDarkFrames is not None:
                    hdr["NBIAS"] = (int(numBiasFrames), "Number of raw frames in the master bias")
                    hdr["NDARK"] = (int(numDarkFrames), "Number of raw frames in the master dark")
                    hdr["DARKSCAL"] = (scienceExposureTime / darkExposureTime, "Scale factor of the subtracted master dark")

                # Save the the image to the FITS file

                hdu = fits.PrimaryHDU(biasAndDarkSubtractedScienceImages[-1], header=hdr)
                hdu.writeto(outputPaths[n], overwrite=True)


        # That's it!

        return biasAndDarkSubtractedScienceImages



