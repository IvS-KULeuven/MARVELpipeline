import os
from pathlib import Path
import hashlib
import numpy as np
from astropy.io import fits
import tools






class MasterBias:
    """
    Class that creates the master bias image. Such an image is obtained by taking the median of multiple
    raw bias images.
    """

    def __init__(self, BiasImages, debug=0):
        """
        Input:
            BiasImages: list of paths to the raw bias FITS files
            debug:      if >= 1, print progress information
        """

        self.debug = debug
        self.rawBiasPaths = BiasImages if isinstance(BiasImages, list) else [BiasImages]

        # Check that all the raw bias images exist

        missingPaths = [path for path in self.rawBiasPaths if not os.path.isfile(path)]
        if len(missingPaths) == 1:
            raise Exception(f"The path: {missingPaths[0]} is not found")
        elif len(missingPaths) > 1:
            raise Exception(f"The paths: {str(missingPaths)[1:-1]} are not found")






    def run(self, outputFileName=None):
        """
        We run through the alghoritm to create the master bias images.

        Input:
            outputFileName: If None, nothing is saved. Otherwise, a string with the name of the outputfile,
                            incl. the extension ".fits".

        Output:
            masterBias:     master bias image [ADU]
        """

        # Get all the fits files corresponding to the input
        biases = tools.getImages(self.rawBiasPaths)

        # Use the image in the fits files, and use mean_combining to obtain the the master image
        masterBias = np.median(biases, axis=0)
        stdBias = np.mean([np.std(b) for b in biases])

        if outputFileName is not None:
            self.saveImage(masterBias, outputFileName, stdBias)
            if (self.debug >= 1):
                print("Master bias image saved to fits file")

        # That's it!

        return masterBias



    def saveImage(self, masterBias, outputFileName, stdBias):
        """
        Save the master bias image to a FITS file

        Input:
            masterBias:     master bias image [ADU]
            outputFileName: path of the output FITS file
            stdBias:        mean standard deviation of the raw bias images [ADU]
        """

        num_row, num_col = masterBias.shape
        hdr = fits.Header()
        hdr["hash"] = self.getHashOfOutputfile()
        hdr["path"] = outputFileName
        hdr["rows"] = num_row
        hdr["cols"] = num_col
        hdr["std_bias"] = stdBias
        hdr["nframes"] = (len(self.rawBiasPaths), "Number of raw bias frames combined")

        outputParentPath = Path(outputFileName).parent.absolute()
        if not os.path.exists(outputParentPath):
            os.makedirs(outputParentPath)
        hdu = fits.PrimaryHDU(masterBias, header=hdr)
        hdu.writeto(outputFileName, overwrite=True)



    def getHashOfOutputfile(self):
        """
        This function returns the hash id for the output file.
        This hash is made from the paths of the raw bias images that are used as input.

        Ouput:
            hash. string containing the output hash
        """
        hash = hashlib.sha256(bytes("".join(self.rawBiasPaths), 'utf-8')).hexdigest()
        return hash


