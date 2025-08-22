import re
import numpy as np
from scipy.interpolate import UnivariateSpline, BSpline
from astropy.io import fits





class BSplineFitter:
    """
    Class that computes the empirical template that will be used to compute the Doppler shift
    of every observed spectrum of a star.
    """

    def __init__(self, spline_degree=3, smoothing=0.3):
        self.spline_degree = spline_degree
        self.smoothing = smoothing



    def run(self, spectrum_input_path, template_output_path):
        """
        Compute the BSpline coefficients and knots for the given input science spectrum, and write them to FITS

        INPUT:
            spectrum_input_path: string containing the path to the science spectrum FITS file that should be 
                                 modelled with a BSpline. 
            template_output_path: string containing the path to the ouput FITS file that will contain the knots and 
                                  coefficients of the BSpline approximation of the input spectrum

        OUTPUT: the knots and coefficients of the BSpline model of the input spectrum will be written to a FITS file

        TODO: find a way to keep track of the orders/fibers for which the BSpline model failed
        """

        
        output_hdu_list = fits.HDUList([fits.PrimaryHDU()])
        input_hdu_list = fits.open(spectrum_input_path)

        orders = []
        fibers = []
        spline_modelling_successful = []

        for ihdu in range(1, len(input_hdu_list)):

            # Get the fiber ID of the HDU to ensure we're dealing with a science fiber

            input_table_name = input_hdu_list[ihdu].header['EXTNAME']                          # E.g. "order: 55, fiber: 3"
            match = re.match(r'order: (\d+), fiber: (\d+)', input_table_name)
            if match is None:
                continue
            else:
                order = int(match.group(1))
                fiber = int(match.group(2))

            # Skip this HDU if it concerns a calibration fiber (fiber==1)

            if fiber == 1:
                continue
            else:
                orders.append(order)
                fibers.append(fiber)

            # Extract the spectrum order and remove the NaN values, because the scipy spline regression can't handle them.

            wave = np.array(input_hdu_list[ihdu].data['wavelength'], dtype=float)
            spec = np.array(input_hdu_list[ihdu].data['spectrum'], dtype=float)

            good = ~np.isnan(spec)
            wave = wave[good]
            spec = spec[good]

            # Fit a BSpline to the spectrum, and extract the knots and BSpline coefficients.
            # This sometimes fails for various reasons (e.g. outliers), if so, just skip this
            # particular order/fiber.

            try:
                spline = UnivariateSpline(wave, spec, k=self.spline_degree, s=self.smoothing)
            except:
                spline_modelling_successful.append(False)
                continue

            spline_modelling_successful.append(True)

            # get_knots() _almost_ produces what it promisses, but not quite...

            coefficients = spline.get_coeffs()
            knots = spline.get_knots()                                                                               # Incomplete
            knots = np.array(self.spline_degree * [knots[0]] + list(knots) + self.spline_degree * [knots[-1]])       # Complete
            
            # Save the knots, coefficients, order, and fiber to a FITS file
            # Also save the smoothing factor, and the spline degree.

            table_header = fits.Header()
            table_header['EXTNAME'] = "coefficients, " + input_table_name + f", spline degree: {self.spline_degree}, smoothing: {self.smoothing}"
            coldefs = fits.ColDefs([fits.Column(name='coefficients',  format='D', array=coefficients)])
            new_table_hdu = fits.BinTableHDU.from_columns(columns=coldefs, header=table_header)
            output_hdu_list.append(new_table_hdu)


            table_header = fits.Header()
            table_header['EXTNAME'] = "knots, " + input_table_name + f", spline degree: {self.spline_degree}, smoothing: {self.smoothing}"
            coldefs = fits.ColDefs([fits.Column(name='knots',  format='D', array=knots)])
            new_table_hdu = fits.BinTableHDU.from_columns(columns=coldefs, header=table_header)
            output_hdu_list.append(new_table_hdu)


        # Add a final table that contains for which order and which fiber the BSpline modelling succeeded

        table_header = fits.Header()
        table_header['EXTNAME'] = "BSpline successful"
        coldefs = fits.ColDefs([fits.Column(name='order', format='I', array=np.array(orders)),         \
                                fits.Column(name='fiber', format='I', array=np.array(fibers)),
                                fits.Column(name='success', format='L', array=np.array(spline_modelling_successful))])
        new_table_hdu = fits.BinTableHDU.from_columns(columns=coldefs, header=table_header)
        output_hdu_list.append(new_table_hdu)
        

        # Flush the ouput HDU list to a FITS file

        output_hdu_list.writeto(template_output_path, overwrite=True)










class TemplateSpectrum:
    """
    
    """

    def __init__(self, spectrum_bspline_paths, vrads):
        """ 

        INPUT:
            - spectrum_bspline_paths: list of strings containing the absolute paths to the spectrum bspline models FITS files
            - vrads: list or array with the relative radial velocity of each corresponding spectrum [m/s]

        OUTPUT:
            - The object will contain:
                self.bsplines: a dictionary so that self.bsplines[order] contains a list of B-splines corresponding to
                               'order' originating from different spectra and fibers.

                self.vrads: a dictionary so that self.vrads[order] contains a list with the radial velocities of the 
                            spectrum/fibers that are in self.bsplines[order].
        """

        # Read in the knots and coefficients 

        self.vrads = {}
        self.bsplines = {}

        for ispectrum, inputpath in enumerate(spectrum_bspline_paths):
            hdu_list = fits.open(inputpath)

            # Loop over all orders and fibers. For each order/fiber, the tables come in pairs:
            # one for the B-spline coefficients, one for the B-spline knots. The spline degree 
            # can be found in the table header.

            for ihdu in range(1, len(hdu_list)-1, 2):

                # Figure out which order and fiber we are dealing with 

                coefficients_table_name = hdu_list[ihdu].header['EXTNAME']
                match = re.match(r'coefficients, order: (\d+), fiber: (\d+), spline degree: (\d+), \w+', coefficients_table_name)
                if match is None:
                    print("Fatal error: unexpected FITS table EXTNAME")
                    return
                else:
                    order = int(match.group(1))
                    fiber = int(match.group(2))
                    spline_degree = int(match.group(3))

                # Do a sanity check that the order and the fiber of the knots table are indeed the same.

                knots_table_name = hdu_list[ihdu+1].header['EXTNAME']    
                match = re.match(r'knots, order: (\d+), fiber: (\d+), \w+', knots_table_name)
                if match is None:
                    print("Fatal error: unexpected FITS table EXTNAME")
                    return
                else:
                    if int(match.group(1)) != order or int(match.group(2)) != fiber:
                        print("Fatal error: unexpected FITS table EXTNAME")
                        return
    
                # Get the coefficients and the knots, and construct the B-spline

                coefficients = hdu_list[ihdu].data
                knots = hdu_list[ihdu+1].data
                bspline = BSpline(knots, coefficients, spline_degree)

                # Store the B-spline. No need to keep from which fiber or spectrum it actually comes,
                # we won't be using that info, only the order is needed.

                if order not in self.bsplines:
                    self.bsplines[order] = [bspline]
                    self.vrads[order] = [vrads[ispectrum]]
                else:
                    self.bsplines[order].append(bspline)
                    self.vrads[order].append(vrads[ispectrum])





    def __call__(self, order, wavelengths):
        """ 
        Evaluate the spectrum B-spline model at the given wavelengths in the given spectrum order.
        This is done by averaging over different spectra and fibers.

        INPUT: wavelengths: numpy array [nm]

        OUTPUT: flux: numpy array, same size as wavelength
        """

        lightspeed = 299792458.0
        flux = np.zeros_like(wavelengths)
        for ispline in range(len(self.bsplines[order])):
            
            # Each spline needs to be evaluated in a slightly different set of wavelengths due to
            # the Doppler shift. If vrad is the radial velocity of a spectrum, we use -vrad to correct
            # for it.

            flux += self.bsplines[order][ispline](wavelengths * (1-self.vrads[order][ispline]/lightspeed))

        flux /= len(self.bsplines[order])

        return flux



