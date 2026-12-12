
import re
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.special import erf
import lmfit


def gaussianConvolvedWithTopHat(x, c, center, sigma, amplitude, width):
    r"""
    Evaluate the function that is obtained by a constant + the convolution a gaussian 

        g(x-mu, sigma) = A exp(-(x-mu)^2/(2*sigma^2))

    and a top hat function 

        h(x) = 1    if x in ]-D/2, +D/2[
               0    elsewhere

    into

        f(x) = c + \int g(y-center, sigma) h(x-y) dy

    Input:
        x:         pixel coordinate
        c:         constant background offset
        center:    the mean position mu of the gaussian
        sigma:     the standard deviation sigma of the gaussian 
        amplitude: the amplitude A of the gaussian
        width:     the width D of the top-hat function
    """

    a = (x-width/2.-center)/sigma/np.sqrt(2.)
    b = (x+width/2.-center)/sigma/np.sqrt(2.)
    return c + amplitude * sigma * np.sqrt(np.pi/2.) * (erf(b) - erf(a))
  






class ThArPeakFitting:
    """
    Class that fits the Th and Ar lines in the wavelength calibration fiber

    TODO: - allow for gaussian (x) tophat line profile fit function
          - CTI may skew the ThAr line profile. Mitigate.
    """

    def __init__(self, calibration_fiber=1):
        """
        Input:
            calibration_fiber: number of the fiber in which the ThAr lines are fitted. The pixel positions in the vetted
                               line list refer to this fiber. The other fibers are shifted along the order by up to
                               ~2 pixels, so their lines must not be mixed with those of the calibration fiber.
        """

        self.calibration_fiber = calibration_fiber



    def run(self, master_thar_1dorders_path, thar_peak_fitting_outputpath, thar_vetted_line_list_path, model="gaussian"):
        """
        Input:
            master_thar_1dorders_path:    path to the FITS file with the 1D extracted master ThAr spectrum
                                          of each order and fiber
            thar_peak_fitting_outputpath: path of the output FITS file with the fitted line parameters. The last HDU,
                                          named "ThAr lines fitting results", contains a table with one row per line.
            thar_vetted_line_list_path: absolute path to the csv file containing the ThAr vetted line list
                                        Col 1: 'order'
                                        Col 2: 'xpixel' coordinate of expected center of the line
                                        Col 3: 'lambda' literature wavelength of the ThAr line
            model: Currently only "gaussian" is available
        """

        # Load the list with ThAr lines that were vetted to be suitable for the wavelength calibration

        vetted_thar = pd.read_csv(thar_vetted_line_list_path)

        # Open the FITS file containing the 1D ThAr spectra for each order and each fiber. 

        input_hdu_list = fits.open(master_thar_1dorders_path)

        # Create a FITS HDU list to which we will write the fitting results
        # It always needs to start with a primary HDU, which we will not use however.

        output_hdu_list = fits.HDUList([fits.PrimaryHDU()])

        # The following information about the fits will be stored and saved to FITS

        line_id = []                            # Sequential number to identify the line. Not fixed in time!
        orders = []                             # The order in which the line appears. Same line may occur in 2 orders.
        fibers = []                             # The fiber in which the line was fitted (the calibration fiber)
        center = []                             # The mean of the fitted gaussian profile             [pix]
        err_center = []                         # Uncertainty on center                               [pix]
        sigma = []                              # The stdev of the fitted gaussian profile            [pix]
        err_sigma = []                          # Uncertainty on sigma                                [pix]
        amplitude = []                          # Amplitude of the fitted gaussian profile            []
        err_amplitude = []                      # Uncertainty on ampl                                 []
        background = []                         # Level of the fitted constant background             []
        err_background = []                     # Uncertainty on background                           []
        initial_center = []                     # Initial estimate of the center of the gaussian      [pix]
        literature_lambda = []                  # Literature wavelength of the ThAr line              [nm]
        chisquare = []                          # Chi-square of the fit 
        sigma_noise = []                        # Stdev of the noise on the data points               []

        # Loop over all orders / fibers and fit each of the lines that occur in the vetted line list
        # Skip the primary HDU, we're only interested in the tables in the other HDUs.

        thar_line_seq_nr = 0

        for n in range(1, len(input_hdu_list)):

            # Get the ThAr spectrum for a particular order and fiber

            input_hdu = input_hdu_list[n]
            xpixel     = input_hdu.data["x_pixel"]
            spectrum   = input_hdu.data["spectrum"]
            table_name = input_hdu.header['EXTNAME']

            # Find out the order and fiber of the spectrum from the table name. Only fit the calibration fiber.

            match = re.match(r'order: (\d+), fiber: (\d+)', table_name)

            if match is None:
                continue
            else:
                order = int(match.group(1))
                fiber = int(match.group(2))

            if fiber != self.calibration_fiber:
                continue

            # Get the vetted ThAr lines for this particular order

            one_order = vetted_thar['order'] == order 

            # Loop over all vetted ThAr lines and fit them with a Gaussian + a constant term

            for iline in range(len(vetted_thar[one_order])):

                initial_guess_center = vetted_thar[one_order].iloc[iline]['xpixel']             # [pix]
                true_lambda = vetted_thar.loc[one_order].iloc[iline]['lambda']                  # [nm]

                # Select a small piece of spectrum around the relevant ThAr line

                current_line = (xpixel >= initial_guess_center-4) & (xpixel <= initial_guess_center+4)
                xpix_current_line = xpixel[current_line] 
                spec_current_line = spectrum[current_line]

                if (len(xpix_current_line) == 0) or np.isnan(spec_current_line).any(): 
                    continue

                # Set up the model, and provide initial guesses for the fitting routine
                # We don't set a minimum=0 for the background, as this sometimes leads to an error when computing the uncertainties

                gaussian = lmfit.models.GaussianModel()
                constant = lmfit.models.ConstantModel()
                myModel = constant + gaussian 
                myModel.set_param_hint('c', value=spec_current_line.min())
                myModel.set_param_hint('center', value=initial_guess_center, min=xpix_current_line[1], max=xpix_current_line[-2])
                myModel.set_param_hint('sigma', value=2, min=1.0, max=3.5)
                myModel.set_param_hint('amplitude', value=spec_current_line.max()-spec_current_line.min(), min=0.0)


                # Fit the model to the data

                myFit = myModel.fit(spec_current_line, x=xpix_current_line)

                # Only save the successful fits the FITS file. Sometimes the success flag is set
                # while the covariance matrix is not available, so we need to check both.

                if myFit.success and myFit.covar is not None:

                    line_id.append(thar_line_seq_nr)
                    orders.append(order)
                    fibers.append(fiber)
                    initial_center.append(initial_guess_center)
                    literature_lambda.append(true_lambda)
                    chisquare.append(myFit.chisqr)
                    sigma_noise.append(np.sqrt(myFit.redchi))

                    center.append(myFit.best_values['center'])
                    sigma.append(myFit.best_values['sigma'])
                    amplitude.append(myFit.best_values['amplitude'])
                    background.append(myFit.best_values['c'])

                    uncertainties = np.sqrt(myFit.covar.diagonal())
                    err_background.append(uncertainties[0])
                    err_center.append(uncertainties[1])
                    err_sigma.append(uncertainties[2])
                    err_amplitude.append(uncertainties[3])

                    table_header = fits.Header()
                    table_header['EXTNAME'] = f"line_id: {thar_line_seq_nr}"

                    coldefs = fits.ColDefs([fits.Column(name='x_pixel',  format='D', array=xpix_current_line),   \
                                            fits.Column(name='residual', format='D', array=myFit.residual)])

                    new_table_hdu = fits.BinTableHDU.from_columns(columns=coldefs, header=table_header)
                    output_hdu_list.append(new_table_hdu)

                    thar_line_seq_nr += 1


        # The very last table in the FITS file is the one with the fitting results

        table_header = fits.Header()
        table_header['EXTNAME'] = "ThAr lines fitting results"

        coldefs = fits.ColDefs([fits.Column(name='line_id',           format ='I', array=np.array(line_id, dtype=int)),   \
                                fits.Column(name='order',             format ='I', array=np.array(orders, dtype=int)),    \
                                fits.Column(name='fiber',             format ='I', array=np.array(fibers, dtype=int)),    \
                                fits.Column(name='center',            format ='D', array=np.array(center)),               \
                                fits.Column(name='err_center',        format ='D', array=np.array(err_center)),           \
                                fits.Column(name='sigma',             format ='D', array=np.array(sigma)),                \
                                fits.Column(name='err_sigma',         format ='D', array=np.array(err_sigma)),            \
                                fits.Column(name='amplitude',         format ='D', array=np.array(amplitude)),            \
                                fits.Column(name='err_amplitude',     format ='D', array=np.array(err_amplitude)),        \
                                fits.Column(name='background',        format ='D', array=np.array(background)),           \
                                fits.Column(name='err_background',    format ='D', array=np.array(err_background)),       \
                                fits.Column(name='chisquare',         format ='D', array=np.array(chisquare)),            \
                                fits.Column(name='sigma_noise',       format ='D', array=np.array(sigma_noise)),          \
                                fits.Column(name='initial_center',    format ='D', array=np.array(initial_center)),       \
                                fits.Column(name='lambda_literature', format ='D', array=np.array(literature_lambda)) ])

        new_table_hdu = fits.BinTableHDU.from_columns(columns=coldefs, header=table_header)
        output_hdu_list.append(new_table_hdu)

        # Flush the FITS file to disk

        output_hdu_list.writeto(thar_peak_fitting_outputpath, overwrite=True)
        
        # That's it!

        return






