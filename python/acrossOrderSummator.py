import numpy as np
from astropy.io import fits
import tools



class AcrossOrderSummator:
    """
    Class that extracts the along-order 1D spectra, for each order/fiber. Can be used for science spectra
    as well as for calibration spectra.
    """

    def __init__(self):
        pass



    def run(self, path_2d_image, path_2d_mask, output_path):
        """
        Extract the one-dimensional flatfield curve for each order and each fiber
        This flatfield curve still contains the blaze function.

        Input:
            path_2d_image: path to the 2D master flatfield FITS file
            path_2d_mask: path to the FITS file containing the mask boundaries of each order/fiber,
                          as derived from the master flat.
            output_path: path to save the result to. 

        Output:
            One dimensional curve for each order and each fiber written to a FITS file
        """

        # Get the master flat

        image = tools.getImage(path_2d_image)

        # Get the "ridge" of maximum flatfield values for each order/fiber

        mask_fits_file = fits.open(path_2d_mask)
        ridges = mask_fits_file[0].data                  # Column values of the ridge of a particular order
        lower_edges = mask_fits_file[1].data             # Lower column values of the edge of each order
        upper_edges = mask_fits_file[2].data             # Upper column vlaues of the edge of each order
        has_trace = self.rows_with_trace(mask_fits_file) # True in the rows where an order/fiber is present

        # Loop over all masks (one per order / fiber) and save the 1D flatfield profiles in a FITS file

        hdu_list = fits.HDUList([fits.PrimaryHDU()])       # Compulsory but empty primary HDU

        for imask in range(len(ridges)):

            fiber = 5 - imask % 5                          # Fiber 1 is the calibration fiber, 2,3,4,5 are the science fibers
            order = 98 -  int(np.floor(imask / 5.0))       # Ranging from 98 (blue) down to 33 (red). 

            current_ridge = ridges[imask]                  # Column value of the maximum of the cross-section of current order
            current_lower_edge = lower_edges[imask]        # Lower column values of the cross-section of current order
            current_upper_edge = upper_edges[imask]        # Upper column values of the cross-section of current order
            xpixel = []                                    # Along order pixel coordinate
            max_values = []                                # Max value of the order cross section at each row (the order ridge)
            sum_values = []                                # Mean value of the order cross section at each row 
            for irow in range(len(current_ridge)):
                if has_trace[imask, irow]:
                    xpixel.append(irow)
                    max_values.append(image[irow, current_ridge[irow]])
                    sum = image[irow, current_lower_edge[irow]:(current_upper_edge[irow]+1)].sum()
                    sum_values.append(sum)

            xpixel = np.array(xpixel)
            max_values = np.array(max_values)
            sum_values = np.array(sum_values)

            coldefs = fits.ColDefs([fits.Column(name='x_pixel',    format='D', array=xpixel),             \
                                    fits.Column(name='ridge',      format='D', array=max_values),         \
                                    fits.Column(name='integrated', format='D', array=sum_values) ])

            header = fits.Header()
            header['EXTNAME'] = f"order: {order}, fiber: {fiber}"
            new_table_hdu = fits.BinTableHDU.from_columns(columns=coldefs, header=header)
            hdu_list.append(new_table_hdu)

        hdu_list.writeto(output_path, overwrite=True)

        # That's it!

        return



    @staticmethod
    def rows_with_trace(mask_fits_file):
        """
        Determine in which CCD rows each order/fiber is present.

        A ridge column of 0 cannot be used to mark rows without trace, because some orders run off the left edge
        of the CCD, where 0 is a valid column. Instead, the fitted trace centre (HDU 'TRACE_CENTRE', NaN in rows
        without trace) is used. Masks made before that HDU existed fall back to the order boundaries, which are
        both 0 in rows without trace, just as in the optimal extraction.

        Input:
            mask_fits_file: opened FITS file with the 2D order mask (see orderMaskDetermination.py)

        Output:
            has_trace:      boolean array (number of orders/fibers, number of rows), True where the order/fiber is present
        """

        if "TRACE_CENTRE" in mask_fits_file:
            return np.isfinite(mask_fits_file["TRACE_CENTRE"].data)
        else:
            return (mask_fits_file[1].data != 0) | (mask_fits_file[2].data != 0)




