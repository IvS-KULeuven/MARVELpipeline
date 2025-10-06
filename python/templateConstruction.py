import re
import numpy as np
from numpy.polynomial.chebyshev import Chebyshev
from scipy.interpolate import UnivariateSpline, BSpline
from astropy.io import fits
from dopplerVelocityEstimation import best_velocity_from_cross_correlation, estimate_doppler_velocity

lightspeed = 299792458.0

# WARNING: the current code assumes that all fibers contain the same object.




class TemplateSpectrum:
    """
    Class to get a smooth template spectrum, generated using the co-adding of different observed spectra.
    Reference: Zechmeister et al. (2017)
    """


    @classmethod
    def create_template(cls, spectrum_input_paths: list, index_reference_spectrum=0, spline_degree=3, smoothing=0.3) -> 'TemplateSpectrum':
        """
        Create a B-spline smooth template given a list of observed spectra. This template can then be used as a reference to
        compute radial velocities.
    
        INPUT:
            - spectrum_input_paths: list of absolute paths to the FITS files containing the optimally extracted 1D spectra,
                                    all orders and fibers. All these spectra will be used to create a template spectrum.
            - index_reference_spectrum: index in the previous list of the spectrum that should be used as the reference spectrum.
                                        This should be the spectrum with the highest S/N. All template-contributing spectra will be
                                        Doppler-shifted and flux-normalized to this reference spectrum.
            - spline_degree: the degree of the spline to be used to model each order/fiber.
            - smoothing: smoothing value for the spline. Should be high enough to not model each noise fluctuation,
                         and should be low enough to not smooth away the small absorption lines.

        OUTPUT:
            - A initialized template object.

        EXAMPLE:
            >>> template_input_paths = ["20230507T074625_ESSSS_H_0300_1d_orders.fits", "20230507T075024_ESSSS_H_0300_1d_orders.fits"] 
            >>> template = TemplateSpectrum.create_template(template_input_paths, 0, spline_degree=3, smoothing=0.3)
        """
        
        #-----------------------------------------------------
        # Part 1: Model the reference spectrum with a B-spline
        #-----------------------------------------------------

        # Get the list of FITS hdu's of the reference spectrum

        hdu_list = fits.open(spectrum_input_paths[index_reference_spectrum])

        # Loop over all HDUs of the reference spectrum covering all orders and fibers, to model each piece of
        # spectrum with a B-spline. The first HDU [0] is the empty primary HDU, so skip.

        # reference_spectrum is a dictionary so that 
        #        reference_spectrum[70][3]['knots'] and reference_spectrum[70][3]['coefficients'] 
        # will contain the B-spline knots and coefficients of order 70, fiber 3.

        reference_spectrum = {}

        for ihdu in range(1, len(hdu_list)):

            # Get the fiber ID of the HDU to ensure we're dealing with a science fiber

            table_name = hdu_list[ihdu].header['EXTNAME']                          # E.g. "order: 55, fiber: 3"
            match = re.match(r'order: (\d+), fiber: (\d+)', table_name)
            if match is None:
                continue
            else:
                order = int(match.group(1))
                fiber = int(match.group(2))

            # Skip this HDU if it concerns a calibration fiber (fiber==1)

            if fiber == 1:
                continue

            # Extract the spectrum order and remove the NaN values, because the scipy spline regression can't handle them.

            wave = np.array(hdu_list[ihdu].data['wavelength'], dtype=float)
            spec = np.array(hdu_list[ihdu].data['spectrum'], dtype=float)

            good = ~np.isnan(spec)
            wave = wave[good]
            spec = spec[good]

            # Fit a BSpline to the spectrum, and extract the knots and BSpline coefficients.
            # This sometimes fails for various reasons (e.g. outliers), if so, just skip this
            # particular order/fiber, but keep track of which ones failed.

            try:
                spline = UnivariateSpline(wave, spec, k=spline_degree, s=smoothing)
            except:
                print(f"Bspline modeling error in the reference spectrum (order, fiber) = ({order}, {fiber})")
                return

            # get_knots() _almost_ produces what we want, but not quite...

            knots = spline.get_knots()                                                                     # Incomplete
            knots = np.array(spline_degree * [knots[0]] + list(knots) + spline_degree * [knots[-1]])       # Complete
            
            if order in reference_spectrum.keys():
                reference_spectrum[order][fiber] = {'knots': knots, 'coefficients': spline.get_coeffs()}
            else:
                reference_spectrum[order] = {fiber: {'knots': knots, 'coefficients': spline.get_coeffs()}}
                    

        #--------------------------------------------------------------------------------------------------
        # Part 2: Compute the Doppler shift and the continuum of each spectrum w.r.t. to reference spectrum 
        #--------------------------------------------------------------------------------------------------

        # Loop over all other (i.e. not the reference one) spectra, and compute the vrad w.r.t. the reference spectrum.
        # The variable continuum_coefficients is a list so that
        #    continuum_coefficients[3][70][2]
        # contains the Chebyshev coefficients to rescale the fluxes of order 70 fiber 2 of spectrum #3 to the one of the 
        # reference spectrum. If P(lambda) is the resulting Chebyshev polynomial, then 
        #               spectrum(lambda) * P(lambda) \approx reference_spectrum(lambda)

        num_spectrum_input_paths = len(spectrum_input_paths)
        continuum_coefficients = [{} for path in spectrum_input_paths]
        global_vrad = np.zeros(num_spectrum_input_paths)

        for ispectrum, inputpath in enumerate(spectrum_input_paths):

            if ispectrum == index_reference_spectrum:
                continue

            # Open the FITS file

            hdu_list = fits.open(inputpath)

            # Loop over all HDUs covering all orders and fibers to compute an initial estimate of the vrad using cross-correlation,
            # averaging over all orders and fibers. The first HDU [0] is the empty primary HDU, so skip.

            initial_guess_vrad = []

            for ihdu in range(1, len(hdu_list)):

                # Get the fiber ID of the HDU to ensure we're dealing with a science fiber

                table_name = hdu_list[ihdu].header['EXTNAME']                          # E.g. "order: 55, fiber: 3"
                match = re.match(r'order: (\d+), fiber: (\d+)', table_name)
                if match is None:
                    continue
                else:
                    order = int(match.group(1))
                    fiber = int(match.group(2))

                # Skip this HDU if it concerns a calibration fiber (fiber==1)

                if fiber == 1:
                    continue

                # Extract the spectrum order and remove the NaN values
                # TODO removing NAN values should be done in the 1D optimally extracted spectrum module

                wavelengths = np.array(hdu_list[ihdu].data['wavelength'], dtype=float)
                spectrum = np.array(hdu_list[ihdu].data['spectrum'], dtype=float)

                good = ~np.isnan(spectrum)
                wavelengths = wavelengths[good]
                spectrum = spectrum[good]

                # Initialize the B-spline of the corresponding order/fiber of the reference spectrum 

                knots        = reference_spectrum[order][fiber]['knots']
                coefficients = reference_spectrum[order][fiber]['coefficients']
                bspline = BSpline(knots, coefficients, spline_degree)

                # Compute a first rough estimate of the Doppler shift between the reference spectrum and this one,
                # using cross-correlation.

                template = bspline(wavelengths)
                initial_guess_vrad.append(best_velocity_from_cross_correlation(wavelengths, spectrum, template))


            initial_guess_vrad = np.median(initial_guess_vrad)


            # Loop again over all HDUs covering all orders and fibers to compute the vrad, but now with a more accurate least-squares 
            # method that takes the cross-correlation value as initial guess.
            # The first HDU [0] is the empty primary HDU, so skip.

            numerator = 0.0               # To construct global_vrad
            denominator = 0.0             # To construct global_vrad

            for ihdu in range(1, len(hdu_list)):

                # Get the fiber ID of the HDU to ensure we're dealing with a science fiber

                table_name = hdu_list[ihdu].header['EXTNAME']                          # E.g. "order: 55, fiber: 3"
                match = re.match(r'order: (\d+), fiber: (\d+)', table_name)
                if match is None:
                    continue
                else:
                    order = int(match.group(1))
                    fiber = int(match.group(2))

                # Skip this HDU if it concerns a calibration fiber (fiber==1)

                if fiber == 1:
                    continue

                # Extract the spectrum order and remove the NaN values

                wavelengths = np.array(hdu_list[ihdu].data['wavelength'], dtype=float)
                spectrum = np.array(hdu_list[ihdu].data['spectrum'], dtype=float)

                good = ~np.isnan(spectrum)
                wavelengths = wavelengths[good]
                spectrum = spectrum[good]

                # Initialize the B-spline of the reference spectrum for this particular order/fiber

                knots        = reference_spectrum[order][fiber]['knots']
                coefficients = reference_spectrum[order][fiber]['coefficients']
                bspline = BSpline(knots, coefficients, spline_degree)

                # Zoom in a range around this intial guess to find a better estimate

                spectrum_weights = np.ones_like(spectrum)
                best_vrad, best_vrad_var, chisquare, continuum_coef =    \
                        estimate_doppler_velocity(wavelengths, spectrum, spectrum_weights, bspline, initial_guess_vrad, delta_vrad=50.0)

                numerator += best_vrad / best_vrad_var 
                denominator += 1.0/best_vrad_var

                # Store the continuum_coefficients
                
                if order not in continuum_coefficients[ispectrum].keys():
                    continuum_coefficients[ispectrum][order] = {fiber: continuum_coef}
                else:
                    continuum_coefficients[ispectrum][order][fiber] = continuum_coef

            # Store the global radial velocity estimate for this spectrum weighted over all order and fibers

            global_vrad[ispectrum] = numerator / denominator


        #-----------------------------------------------------------------------------------------------
        # Part 3: Correct each spectrum for its Doppler shift and rescale its continuum to align it with 
        #         the reference spectrum and fit a B-spline.
        #-----------------------------------------------------------------------------------------------

        bspline_info = [{} for n in range(num_spectrum_input_paths)]

        for ispectrum, inputpath in enumerate(spectrum_input_paths):

            # If we happen to do deal with the reference spectrum itself, there is no need to redo all the B-spline modelling
            # as we already did it. Simply copy our previous results.

            if ispectrum == index_reference_spectrum:
                bspline_info[ispectrum] = reference_spectrum
                continue


            # Open the FITS files and read all the HDUs corresponding to all orders and fibers
            # The first HDU [0] is the empty primary HDU, so skip.

            hdu_list = fits.open(inputpath)
    
            for ihdu in range(1, len(hdu_list)):

                # Get the fiber ID of the HDU to ensure we're dealing with a science fiber

                table_name = hdu_list[ihdu].header['EXTNAME']                          # E.g. "order: 55, fiber: 3"
                match = re.match(r'order: (\d+), fiber: (\d+)', table_name)
                if match is None:
                    continue
                else:
                    order = int(match.group(1))
                    fiber = int(match.group(2))

                # Skip this HDU if it concerns a calibration fiber (fiber==1)

                if fiber == 1:
                    continue

                # Extract the spectrum order and remove the NaN values

                wavelengths = np.array(hdu_list[ihdu].data['wavelength'], dtype=float)
                spectrum = np.array(hdu_list[ihdu].data['spectrum'], dtype=float)

                good = ~np.isnan(spectrum)
                wavelengths = wavelengths[good]
                spectrum = spectrum[good]

                # Correct for the continuum deviation from the one of the reference spectrum 

                continuum = Chebyshev(continuum_coefficients[ispectrum][order][fiber]) 
                spectrum *= continuum(wavelengths)

                # Undo the Doppler shift of the spectrum so that it aligns with the reference spectrum.

                doppler_unshifted_wavelengths = wavelengths / (1.0 - global_vrad[ispectrum] / lightspeed)

                # Fit a B-spline model and save the knots and the coefficients
                
                try:
                    spline = UnivariateSpline(doppler_unshifted_wavelengths, spectrum, k=spline_degree, s=smoothing)
                except:
                    continue

                # get_knots() _almost_ produces what we want, but not quite...

                knots = spline.get_knots()                                                                     # Incomplete
                knots = np.array(spline_degree * [knots[0]] + list(knots) + spline_degree * [knots[-1]])       # Complete

                # Add the B-spline info to the dictionary of the current spectrum 

                if order in bspline_info[ispectrum].keys(): 
                    bspline_info[ispectrum][order][fiber]= {'knots': knots, 'coefficients': spline.get_coeffs()}
                else:
                    bspline_info[ispectrum][order] = {fiber: {'knots': knots, 'coefficients': spline.get_coeffs()}}

                    
        # That's it! Finally we are ready to initialize the template spectrum.

        return cls(spectrum_input_paths, bspline_info, spline_degree, smoothing)








    def __init__(self, spectrum_paths: list, bspline_knots_and_coefficients: list, spline_degree: int, smoothing: float):
        """ 

        INPUT:
            - spectrum_paths: list of absolute paths of the FITS files that were used to generate the b-splines for the template
            - bspline_knots_and_coefficients: list of dictionaries with the b-spline knots and coefficients:
                                                  bspline_knots_and_coefficients[ispectrum][order][fiber]['knots']
                                                  bspline_knots_and_coefficients[ispectrum][order][fiber]['coefficients']
                                              where the ispectrum index is the same as the one that runs over spectrum_paths 
        OUTPUT:
        """

        self.spectrum_paths = spectrum_paths 
        self.bspline_knots_and_coefficients = bspline_knots_and_coefficients
        self.spline_degree = spline_degree
        self.smoothing = smoothing
        self.bspline_models = [{} for path in spectrum_paths]
        self.num_template_spectra = len(bspline_knots_and_coefficients)       # nr of spectra to construct the template from

        # Given the B-spline knots and coefficients for each order/fiber, initialize the bspline interpolating objects

        for ispectrum in range(self.num_template_spectra):
            for order in bspline_knots_and_coefficients[ispectrum].keys():
                for fiber in bspline_knots_and_coefficients[ispectrum][order].keys():
                    knots = bspline_knots_and_coefficients[ispectrum][order][fiber]['knots']
                    coefficients = bspline_knots_and_coefficients[ispectrum][order][fiber]['coefficients']
                    bspline = BSpline(knots, coefficients, spline_degree)
                    if order in self.bspline_models[ispectrum].keys():
                        self.bspline_models[ispectrum][order][fiber] = bspline
                    else:
                        self.bspline_models[ispectrum][order] = {fiber: bspline}

        # That's it!

        return






    def __call__(self, order: int, wavelengths):
        """ 
        Evaluate the spectrum B-spline model at the given wavelengths in the given spectrum order.
        This is done by averaging over different spectra and fibers.

        INPUT: 
            - order: the order for which the fluxes should be computed
            - wavelengths: ndarray [nm]

        OUTPUT: flux: numpy array, same size as wavelengths
        """

        flux = np.zeros_like(wavelengths)
        num_contributing_splines = 0
        for ispectrum in range(self.num_template_spectra):
            for fiber in self.bspline_models[ispectrum][order].keys():
                flux += self.bspline_models[ispectrum][order][fiber](wavelengths)
                num_contributing_splines += 1

        flux /= num_contributing_splines
        return flux








    def persist(self, output_fits_path: str):
        """
        Save the knots and the coefficients of all B-splines to a FITS file

        INPUT:
            - output_fits_path: absolute path of the FITS file that will be written. This file will contain all the information
                                needed to later on reconstruct the B-splines.

        OUTPUT:
            - None
        """
    
        output_hdu_list = fits.HDUList([fits.PrimaryHDU()])

        for ispectrum in range(self.num_template_spectra):
            for order in self.bspline_knots_and_coefficients[ispectrum]:
                for fiber in self.bspline_knots_and_coefficients[ispectrum][order]:
                    knots = self.bspline_knots_and_coefficients[ispectrum][order][fiber]['knots']
                    coefficients = self.bspline_knots_and_coefficients[ispectrum][order][fiber]['coefficients']
                    
                    # Save the spline coefficients
                    # Note: FITS headers should be limited to maximum 80 characters.

                    table_header = fits.Header()
                    table_header['EXTNAME'] = f"coeff, order: {order}, fiber: {fiber}, spectrum: {ispectrum}, spline degree: {self.spline_degree}, smoothing: {self.smoothing}"
                    coldefs = fits.ColDefs([fits.Column(name='coefficients',  format='d', array=coefficients)])
                    new_table_hdu = fits.BinTableHDU.from_columns(columns=coldefs, header=table_header)
                    output_hdu_list.append(new_table_hdu)

                    # Save the spline knots

                    table_header = fits.Header()
                    table_header['EXTNAME'] = f"knots, order: {order}, fiber: {fiber}, spectrum: {ispectrum}, spline degree: {self.spline_degree}, smoothing: {self.smoothing}"
                    coldefs = fits.ColDefs([fits.Column(name='knots',  format='d', array=knots)])
                    new_table_hdu = fits.BinTableHDU.from_columns(columns=coldefs, header=table_header)
                    output_hdu_list.append(new_table_hdu)


        # Add a final table that contains for which order and which fiber the bspline modelling succeeded

        max_path_length = max([len(path) for path in self.spectrum_paths])
        table_header = fits.Header()
        table_header['EXTNAME'] = "template spectra paths"
        coldefs = fits.ColDefs([fits.Column(name='id', format=f'{max_path_length}A', array=np.array(self.spectrum_paths)) ])
        new_table_hdu = fits.BinTableHDU.from_columns(columns=coldefs, header=table_header)
        output_hdu_list.append(new_table_hdu)
        
        # Flush the ouput hdu list to a fits file

        output_hdu_list.writeto(output_fits_path, overwrite=True)

        # That's it!

        return






    @classmethod
    def from_saved_template(cls, template_input_path: str) -> 'TemplateSpectrum':
        """
        Read a previously computed and persisted template from a FITS file, and initialize a TemplateSpectrum object.

        INPUT:
            - template_input_path: absolute path to the previously computed and persisted template spectrum

        OUTPUT:
            - a TemplateSpectrum object

        EXAMPLE:
            >>> template = TemplateSpectrum.from_saved_template("mytemplate.fits")
        """

        hdu_list = fits.open(template_input_path)
        
        # The last HDU contains a list of the paths of the spectra that were used to construct the template 

        spectrum_input_paths = hdu_list[-1].data
        
        # Loop over all other HDUs, which implies running over all spectra, orders and fibers. 
        # For each order/fiber, the tables come in pairs: one for the B-spline coefficients, one for the B-spline knots. 
        # The spline degree can be found in the table header.

        bspline_knots_and_coefficients = [{} for n in range(len(spectrum_input_paths))]

        for ihdu in range(1, len(hdu_list)-1, 2):

            # Figure out which order and fiber we are dealing with 

            coefficients_table_name = hdu_list[ihdu].header['EXTNAME']
            table_name_regexp= r"coeff, order: (\d+), fiber: (\d+), spectrum: (\d+), spline degree: (\d), smoothing: ([0-9]*\.[0-9]+|[0-9]+)"
            match = re.match(table_name_regexp, coefficients_table_name)
            if match is None:
                print("Fatal error: unexpected FITS table: " + coefficients_table_name)
                return
            else:
                order = int(match.group(1))
                fiber = int(match.group(2))
                ispectrum = int(match.group(3))
                spline_degree = int(match.group(4))
                smoothing = float(match.group(5))

            # Do a sanity check that the order and the fiber of the knots table are indeed the same as for the coefficients.

            knots_table_name = hdu_list[ihdu+1].header['EXTNAME']    
            if not knots_table_name.startswith(f"knots, order: {order}, fiber: {fiber}, spectrum: {ispectrum}"):
                print("Fatal error: unexpected FITS table: " + knots_table_name)
                return

            # Get the coefficients and the knots, so that we can add them to the bspline info. 

            coefficients = hdu_list[ihdu].data
            knots = hdu_list[ihdu+1].data

            # Note that bspline_knots_and_coefficients is a list of dictionaries, one for every spectrum.

            if order in bspline_knots_and_coefficients[ispectrum].keys():
                bspline_knots_and_coefficients[ispectrum][order][fiber] = {'knots': knots, 'coefficients': coefficients}
            else:
                bspline_knots_and_coefficients[ispectrum][order] = {fiber: {'knots': knots, 'coefficients': coefficients}}
            
        # That's it, instantiate and return the TemplateSpectrum object


        return cls(spectrum_input_paths, bspline_knots_and_coefficients, spline_degree, smoothing)




