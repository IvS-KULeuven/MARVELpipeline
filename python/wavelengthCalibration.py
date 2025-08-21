import re
import numpy as np
import pandas as pd
import statsmodels.api as sm
from astropy.io import fits





class WavelengthCalibration:
    """
    Class that performs a wavelength calibration: wavelength as a function of the along-order pixel coordinate.

    """

    def __init__(self):
        pass



    def run(self, etalon_peak_parameters_paths, thar_peak_parameters_path, one_dim_optimal_extracted_paths):
        """

        Input:
            etalon_peak_parameters_paths:    list of paths of the FITS files containing the fitted etalon peak parameters
            thar_peak_parameters_path:       path to the FITS file containing the fitted ThAr peak parameters
            one_dim_optimal_extracted_paths: list of paths to the FITS files containing the 1D optimally extracted orders, 
                                             the same files which served as input to fit the etalon peaks in fiber 1.

        Output:
            The files specified in 'one_dim_optimal_extracted_paths' will be modified: for each order and fiber an array
            with the wavelengths will be added.
        """

        # Read the ThAr fitted peak parameters

        hdu_list = fits.open(thar_peak_parameters_path)
        hdu = hdu_list[-1]
        orders     = np.array(hdu.data['order'], dtype=int)
        center     = np.array(hdu.data['center'], dtype=float)                         # [pix]
        err_center = np.array(hdu.data['err_center'], dtype=float)                     # [pix]
        sigma      = np.array(hdu.data['sigma'], dtype=float)                          # [pix]
        err_sigma  = np.array(hdu.data['err_sigma'], dtype=float)                      # [pix]
        lamda      = np.array(hdu.data['lambda_literature'], dtype=float)              # [nm]
        hdu_list.close()

        # Only retain the ThAr peaks with an sufficiently small uncertainty on the position and width 

        goodPeaks = (err_center < 0.05) & (err_sigma < 0.2)

        # Store in a pandas dataframe which allows for cleaner code

        thar = pd.DataFrame.from_dict({'order': orders[goodPeaks], 'center': center[goodPeaks], "err_center": err_center[goodPeaks], 
                                       'sigma': sigma[goodPeaks], 'err_sigma': err_sigma[goodPeaks], 
                                       'literature_wavelength': lamda[goodPeaks],
                                       'orderwave': orders[goodPeaks] * lamda[goodPeaks] })


        # Use statsmodels to do the fitting with a 2D polynomial model
        # Rather than fitting the wavelength as a function of pixel coordinates and orders, we fit
        # wavelength * order ('orderwave') as a function of pixel coordinates and orders. Cf Bauer et al. (2015).
        # The rescaling of the 'orderwave' is for numerical stability.

        z = thar['orderwave'].values / 10000
        X = self.create_design_matrix(thar['center'].values, thar['order'].values) 
        olsFit = sm.OLS(z, X).fit()
        coefficients = olsFit.params


        # Add the wavelengths to each file with the 1D optimal extracted orders of the given science spectra

        for one_dim_optimal_extracted_path in one_dim_optimal_extracted_paths:
            hdu_list = fits.open(one_dim_optimal_extracted_path, mode='update')
            for ihdu in range(1, len(hdu_list)):

                # Get the pixel coordinates of the spectrum points

                pixelcoord = np.array(hdu_list[ihdu].data['x_pixel'], dtype=float)

                # Figure out the order number of this piece of spectrum 

                table_name = hdu_list[ihdu].header['EXTNAME']
                match = re.match(r'order: (\d+),*', table_name)
                if match is None:
                    continue
                else:
                    order = int(match.group(1))

                orders = order * np.ones_like(pixelcoord)

                # Given the wavelength solution derived before, calculate the wavelength corresponding
                # to each along-order pixel coordinate

                X = self.create_design_matrix(pixelcoord, orders)                          # Design matrix
                orderwave = X @ coefficients                                               # wavelength * orders
                wavelength = orderwave * 10000 / orders                                    # [nm]

                # If there was already a wavelength column in the binary table, replace it. Otherwise, add it.

                if 'wavelength' in hdu_list[ihdu].columns.names:
                    hdu_list[ihdu].data['wavelength'] = wavelength
                else:
                    new_column = fits.Column(name='wavelength', format='D', array=wavelength) 
                    hdu_list[ihdu].columns.add_col(new_column)
                    
    
            # Save everything back to the FITS file

            hdu_list.flush()







    def create_design_matrix(self, pixcoords, orders):
        """
        Create a design matrix for a 2D polynomial wavelength model

        Input:
            pixcoords: an array with pixel positions for which the wavelength is known
            orders: an array with the corresponding orders

        Output:
            X: design matrix 
        """

        # Rescale the regressors for numerical stability

        x = pixcoords / 10000
        y = orders / 100

        # Create the design matrix, including the interactions

        X = np.column_stack([np.ones_like(x), 
                             x, y, 
                             x**2, y**2, x*y, 
                             x**3, y**3, x * y**2, y * x**2, 
                             x**2 * y**2, x * y**3, y * x**3, x**4, y**4,
                             y**2 * x**3, x**2 * y**3, x * y**4, y * x**4, x**5, y**5,
                             y**3 * x**3, x**2 * y**4, y**2 * x**4, x * y**5, y * x**5, x**6, y**6
                            ])

        return X



