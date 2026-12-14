
import os
import sys
import inspect
import time
from datetime import datetime
import yaml
import argparse as ap
import textwrap
from masterBias import MasterBias 
from masterDark import MasterDark
from masterFlat import MasterFlat
from masterThAr import MasterThAr
from biasAndDarkCorrection import BiasAndDarkCorrectedScienceFrames
from mask_fits_image import MaskImageCreator
from orderMaskDetermination import OrderMaskDetermination
from acrossOrderSummator import AcrossOrderSummator
from optimalOrderExtraction import FlatRelativeOptimalExtraction
from etalonPeakFitting import EtalonPeakFitting
from thArPeakFitting import ThArPeakFitting
from wavelengthCalibration import WavelengthCalibration
from templateConstruction import TemplateSpectrum 
from radialVelocity import RadialVelocityExtractor
from etalonDriftMeasurement import EtalonDriftMeasurement
from dopplerVelocityEstimation import doppler_velocity_from_lstsq_for_one_trace,      \
                                      doppler_velocity_from_lstsq_using_all_traces,   \
                                      doppler_velocity_from_ccf_for_one_trace,        \
                                      doppler_velocity_from_ccf_using_all_traces



def timestampsImplyNoNeedToRecomputeOutput(executables, inputPaths, outputPaths):
    """
    Verify if a pipeline step needs to be redone or not. This is the case when either
    the executable(s) or the input paths have a modification date more recent than one 
    of the output files, or, if the outputfiles don't exist yet.

    INPUT: 
        - executables: list of strings containing paths to executables, or list of Python objects 
        - inputPaths:  list of strings containing paths to inputfiles 
        - outputPaths: list of strings containing paths to outputfiles

    OUTPUT:
        True if the outputPaths don't need to be recomputed, False otherwise
    """

    timestampsImplyNoNeedToRecompute = True
    needToRecompute = False

    # Check if the outputfiles exist. If not then we need to compute them in the first place

    for path in outputPaths:
        if not os.path.exists(path):
            return needToRecompute
    
    # Check if an inputfile has a more recent date than any of the outputfiles.
    # If so, we need to recompute the output files.

    for inputPath in inputPaths:
        lastModificationTimeInputPath = os.path.getmtime(inputPath)
        for outputPath in outputPaths:
            lastModificationTimeOutputPath = os.path.getmtime(outputPath)
            if lastModificationTimeInputPath > lastModificationTimeOutputPath:
                return needToRecompute

    # The Check if any of the files containing the executables has a more recent date than any of the outputfiles
    # If so, we need to recompute the output files.

    for executable in executables:
        if isinstance(executable, str):
            # We're dealing with a path to an executable file. Check its modification date.
            lastModificationTimeExecutable = os.path.getmtime(executable)
        else:
            # We're dealing with Python executables or classes. Find out in which Python file 
            # they are defined, and check the modification date of that file.
            modulePath = inspect.getfile(executable)
            lastModificationTimeExecutable = os.path.getmtime(modulePath)

        # Compare the modification date of the executable to the one of each of the outputfiles 

        for outputPath in outputPaths:
            lastModificationTimeOutputPath = os.path.getmtime(outputPath)
            if lastModificationTimeExecutable > lastModificationTimeOutputPath:
                return needToRecompute

    # If we arrive here, there is no need to recompute the output files

    return timestampsImplyNoNeedToRecompute









def masterBias(config, enforceRecomputation=False):

    rootFolderRawData  = config["Configuration"]["rootFolderRawData"]
    rootFolderProcessedData = config["Configuration"]["rootFolderProcessedData"]
    relativeBiasImagePaths = config["MasterBiasImage"]["inputPath"]
    absoluteBiasImagePaths = [ rootFolderRawData + path for path in relativeBiasImagePaths]
    absoluteMasterBiasImagePath = rootFolderProcessedData + config["MasterBiasImage"]["outputPath"]

    executables   = [MasterBias]
    inputPaths  = absoluteBiasImagePaths
    outputPaths = [absoluteMasterBiasImagePath]
    if not enforceRecomputation and timestampsImplyNoNeedToRecomputeOutput(executables, inputPaths, outputPaths):
        return
    else:
        masterB = MasterBias(BiasImages=absoluteBiasImagePaths)
        masterB.run(absoluteMasterBiasImagePath)






def masterDark(config, enforceRecomputation=False):

    rootFolderRawData  = config["Configuration"]["rootFolderRawData"]
    rootFolderProcessedData = config["Configuration"]["rootFolderProcessedData"]
    master_dark_params = config["MasterDarkImage"]
    master_bias_params = config["MasterBiasImage"]
    raw_dark_paths = [ rootFolderRawData + path for path in master_dark_params["inputPath"] ]
    master_bias_path = rootFolderProcessedData + master_bias_params["outputPath"]
    master_dark_path = rootFolderProcessedData + master_dark_params["outputPath"]
    
    executables = [MasterDark]
    inputPaths = raw_dark_paths + [master_bias_path]
    outputPaths = [master_dark_path]
    if not enforceRecomputation and timestampsImplyNoNeedToRecomputeOutput(executables, inputPaths, outputPaths):
        return
    else:
        masterDark = MasterDark()
        masterDark.run(raw_dark_paths, master_bias_path, master_dark_path)






def masterFlat(config, enforceRecomputation=False):

    rootFolderRawData  = config["Configuration"]["rootFolderRawData"]
    rootFolderProcessedData = config["Configuration"]["rootFolderProcessedData"]
    flat_params = config["MasterFlatImage"]
    bias_params = config["MasterBiasImage"]
    dark_params = config["MasterDarkImage"]
    raw_flat_paths = [ rootFolderRawData + path for path in flat_params["inputPath"] ]
    master_bias_path = rootFolderProcessedData + bias_params["outputPath"]
    master_dark_path = rootFolderProcessedData + dark_params["outputPath"]
    master_flat_path = rootFolderProcessedData + flat_params["outputPath"] 

    executables = [MasterFlat]
    inputPaths = raw_flat_paths + [master_bias_path, master_dark_path]
    outputPaths = [master_flat_path]
    if not enforceRecomputation and timestampsImplyNoNeedToRecomputeOutput(executables, inputPaths, outputPaths):
        return
    else:
        masterFlat = MasterFlat()
        masterFlat.run(raw_flat_paths, master_bias_path, master_dark_path, outputFilePath=master_flat_path)






def masterThAr(config, enforceRecomputation=False):

    rootFolderRawData  = config["Configuration"]["rootFolderRawData"]
    rootFolderProcessedData = config["Configuration"]["rootFolderProcessedData"]
    masterThAr_params = config["MasterThArImage"]
    masterbias_params = config["MasterBiasImage"]
    masterdark_params = config["MasterDarkImage"]
    raw_ThAr_paths = [ rootFolderRawData + path for path in masterThAr_params["inputPath"] ]
    master_bias_path = rootFolderProcessedData + masterbias_params["outputPath"]
    master_dark_path = rootFolderProcessedData + masterdark_params["outputPath"]
    master_thar_path = rootFolderProcessedData + masterThAr_params["outputPath"]

    executables = [MasterThAr]
    inputPaths = raw_ThAr_paths + [master_bias_path, master_dark_path]
    outputPaths = [master_thar_path]
    if not enforceRecomputation and timestampsImplyNoNeedToRecomputeOutput(executables, inputPaths, outputPaths):
        return
    else:
        masterThAr = MasterThAr()
        masterThAr.run(raw_ThAr_paths, master_bias_path, master_dark_path, master_thar_path)






def biasAndDarkCorrection(config, enforceRecomputation=False):

    rootFolderRawData  = config["Configuration"]["rootFolderRawData"]
    rootFolderProcessedData = config["Configuration"]["rootFolderProcessedData"]
    science_params = config["BiasAndDarkSubtractedScienceImage"]
    bias_params = config["MasterBiasImage"]
    dark_params = config["MasterDarkImage"]
    raw_science_paths = [rootFolderRawData + path for path in science_params["inputPath"]]
    master_bias_path = rootFolderProcessedData + bias_params["outputPath"]
    master_dark_path = rootFolderProcessedData + dark_params["outputPath"]
    output_science_paths = [rootFolderProcessedData + path for path in science_params["outputPath"]]

    executables = [BiasAndDarkCorrectedScienceFrames]
    inputPaths = raw_science_paths + [master_bias_path, master_dark_path]
    outputPaths = output_science_paths
    if not enforceRecomputation and timestampsImplyNoNeedToRecomputeOutput(executables, inputPaths, outputPaths):
        return
    else:
        subtractor = BiasAndDarkCorrectedScienceFrames()
        subtractor.run(raw_science_paths, master_bias_path, master_dark_path, outputPaths=output_science_paths)







def maskDetermination(config, enforceRecomputation=False):
    rootFolderProcessedData = config["Configuration"]["rootFolderProcessedData"]
    master_flat_path = rootFolderProcessedData + config['TwoDimensionalOrderMaskTracing']['inputPath']
    mask_path = rootFolderProcessedData + config['TwoDimensionalOrderMaskTracing']['outputPath']
    smoothed_master_flat_path = rootFolderProcessedData + config['TwoDimensionalOrderMaskTracing']['outputPathSmoothedMasterFlat']

    executables = [OrderMaskDetermination]
    if enforceRecomputation or not timestampsImplyNoNeedToRecomputeOutput(executables, [master_flat_path], [mask_path, smoothed_master_flat_path]):
        orderMaskDetermination = OrderMaskDetermination()
        orderMaskDetermination.run(master_flat_path, mask_path, smoothed_master_flat_path)

    # The following serves to past the masks into a fits image that can be visualized for quality control

    rootFolderProcessedData = config["Configuration"]["rootFolderProcessedData"]
    mask_visualization_params = config["TwoDimensionalOrderMaskVisualisation"]
    inputPath = rootFolderProcessedData + mask_visualization_params["inputPath"]
    outputPath = rootFolderProcessedData + mask_visualization_params["outputPath"]

    if not enforceRecomputation and timestampsImplyNoNeedToRecomputeOutput([MaskImageCreator], [inputPath], [outputPath]):
        return
    else:
        maskImageCreator = MaskImageCreator()
        maskImageCreator.run(inputPath, outputPath)






def oneDimFlatExtraction(config, enforceRecomputation=False):

    rootFolderProcessedData = config["Configuration"]["rootFolderProcessedData"]
    master_flat_path = rootFolderProcessedData + config["OneDimensionalOrderExtractedMasterFlat"]["inputPathMasterFlat"]
    twodim_mask_path = rootFolderProcessedData + config["TwoDimensionalOrderMaskTracing"]["outputPath"]
    onedim_flat_outputpath = rootFolderProcessedData + config["OneDimensionalOrderExtractedMasterFlat"]["outputPath"]

    executables = [AcrossOrderSummator]
    inputPaths = [master_flat_path, twodim_mask_path]
    outputPaths = [onedim_flat_outputpath]
    if not enforceRecomputation and timestampsImplyNoNeedToRecomputeOutput(executables, inputPaths, outputPaths):
        return
    else:
        acrossOrderSummator = AcrossOrderSummator()
        acrossOrderSummator.run(master_flat_path, twodim_mask_path, onedim_flat_outputpath)






def oneDimOrderExtraction(config, enforceRecomputation=False):

    rootFolderProcessedData = config["Configuration"]["rootFolderProcessedData"]
    master_dark_path = rootFolderProcessedData + config["MasterDarkImage"]["outputPath"]
    master_flat_path = rootFolderProcessedData + config["MasterFlatImage"]["outputPath"]
    twodim_mask_path = rootFolderProcessedData + config["TwoDimensionalOrderMaskTracing"]["outputPath"]
    bias_subtracted_science_paths = [rootFolderProcessedData + path for path in config["OptimalOrderExtraction"]["inputPath"]]
    onedim_order_extracted_outputpaths = [rootFolderProcessedData + path for path in config["OptimalOrderExtraction"]["outputPath"]]

    # Gain [e-/ADU] and readout noise [e-] from the instrument configuration: either a number, or the absolute path
    # of a FITS file with a map (see loadInstrumentConfiguration()). A map counts as an input file of this step.

    detector_values = {key: config["Instrument"]["CCD"][key] for key in ("gain", "readoutNoise")}
    detector_maps = [value for value in detector_values.values() if isinstance(value, str)]

    executables = [FlatRelativeOptimalExtraction]
    inputPaths = [master_dark_path, master_flat_path, twodim_mask_path] + bias_subtracted_science_paths + detector_maps
    outputPaths = onedim_order_extracted_outputpaths

    if not enforceRecomputation and timestampsImplyNoNeedToRecomputeOutput(executables, inputPaths, outputPaths):
        return
    else:
        extractor = FlatRelativeOptimalExtraction(readout_noise=detector_values["readoutNoise"],
                                                  gain=detector_values["gain"])
        extractor.run(master_dark_path, master_flat_path, twodim_mask_path, bias_subtracted_science_paths, onedim_order_extracted_outputpaths)






def etalonPeakFitting(config, enforceRecomputation=False):

    rootFolderProcessedData = config["Configuration"]["rootFolderProcessedData"]

    executables = [EtalonPeakFitting]
    inputPaths = [rootFolderProcessedData + path for path in config["EtalonPeakFitting"]["inputPath"]]
    outputPaths = [rootFolderProcessedData + path for path in config["EtalonPeakFitting"]["outputPath"]]

    if not enforceRecomputation and timestampsImplyNoNeedToRecomputeOutput(executables, inputPaths, outputPaths):
        return
    else:
        etalonPeakFitting = EtalonPeakFitting()
        etalonPeakFitting.run(inputPaths, outputPaths)







def thArPeakFitting(config, enforceRecomputation=False):
    rootFolderProcessedData = config["Configuration"]["rootFolderProcessedData"]
    rootFolderRawData = config["Configuration"]["rootFolderRawData"]
    master_thar_1dorders_path = rootFolderProcessedData + config["ThArPeakFitting"]["inputPath"]
    thar_peak_fitting_outputpath = rootFolderProcessedData + config["ThArPeakFitting"]["outputPath"]
    thar_vetted_line_list_path = rootFolderRawData + config["ThArPeakFitting"]["vettedThArLineListPath"]
   
    executables = [ThArPeakFitting]
    inputPaths = [master_thar_1dorders_path, thar_vetted_line_list_path]
    outputPaths = [thar_peak_fitting_outputpath]

    if not enforceRecomputation and timestampsImplyNoNeedToRecomputeOutput(executables, inputPaths, outputPaths):
        return
    else:
        thArPeakFitter = ThArPeakFitting()
        thArPeakFitter.run(master_thar_1dorders_path, thar_peak_fitting_outputpath, thar_vetted_line_list_path)








def wavelengthCalibration(config, enforceRecomputation=False):
    rootFolderProcessedData = config["Configuration"]["rootFolderProcessedData"]
    spectrum_paths = [rootFolderProcessedData + path for path in config["WavelengthCalibration"]["inputPathScienceSpectra"]]
    etalon_peak_parameters_paths = [rootFolderProcessedData + path for path in                              \
                                    config["WavelengthCalibration"]["inputPathEtalonPeakParameters"]]
    thar_peak_parameters_path = rootFolderProcessedData + config["WavelengthCalibration"]["inputPathThArPeakParameters"]

    executables = [WavelengthCalibration]
    input_paths = spectrum_paths + etalon_peak_parameters_paths + [thar_peak_parameters_path] 
    output_paths = [rootFolderProcessedData + path for path in config["WavelengthCalibration"]["outputPath"]]

    if not enforceRecomputation and timestampsImplyNoNeedToRecomputeOutput(executables, input_paths, output_paths):
        return
    else:
        wavelengthCalibrator = WavelengthCalibration()
        wavelengthCalibrator.run(spectrum_paths, etalon_peak_parameters_paths, thar_peak_parameters_path, output_paths)







def templateSpectrumConstruction(config, enforceRecomputation=False):

    rootFolderProcessedData = config["Configuration"]["rootFolderProcessedData"]

    executables = [doppler_velocity_from_lstsq_for_one_trace, doppler_velocity_from_lstsq_using_all_traces,   \
                   doppler_velocity_from_ccf_for_one_trace, doppler_velocity_from_ccf_using_all_traces,       \
                   TemplateSpectrum]
    spectrumPaths = [rootFolderProcessedData + "/" + path for path in config["TemplateConstruction"]["inputPathScienceSpectra"]]
    wavelengthPaths = [rootFolderProcessedData + "/" + path for path in config["TemplateConstruction"]["inputPathWavelengths"]] 
    inputPaths = spectrumPaths + wavelengthPaths
    outputPaths = [rootFolderProcessedData + "/" + config["TemplateConstruction"]["outputPath"]]
    index_best_spectrum_for_template = int(config["TemplateConstruction"]["indexOfBestSpectrumForTemplate"])

    if not enforceRecomputation and timestampsImplyNoNeedToRecomputeOutput(executables, inputPaths, outputPaths):
        return
    else:
        template = TemplateSpectrum.create_template(spectrumPaths, wavelengthPaths, index_best_spectrum_for_template)
        template.persist(outputPaths[0])







def radialVelocityExtraction(config, enforceRecomputation=False):

    rootFolderProcessedData = config["Configuration"]["rootFolderProcessedData"]

    executables = [doppler_velocity_from_lstsq_for_one_trace, doppler_velocity_from_lstsq_using_all_traces,   \
                   doppler_velocity_from_ccf_for_one_trace, doppler_velocity_from_ccf_using_all_traces,       \
                   RadialVelocityExtractor]
    scienceSpectraPaths = [rootFolderProcessedData + "/" + path for path in config["RadialVelocityExtraction"]["inputPathScienceSpectra"]]
    wavelengthsPaths = [rootFolderProcessedData + "/" + path for path in config["RadialVelocityExtraction"]["inputPathWavelengths"]]
    templateSpectrumPath = rootFolderProcessedData + "/" + config["RadialVelocityExtraction"]["inputPathTemplate"]
    inputPaths = scienceSpectraPaths + wavelengthsPaths + [templateSpectrumPath]
    outputPathVradTimeSeries = rootFolderProcessedData + "/" + config["RadialVelocityExtraction"]["outputPathVradTimeSeries"]
    outputPathsVradPerOrder = [rootFolderProcessedData + "/" + path for path in                          \
                               config["RadialVelocityExtraction"]["outputPathVradPerOrder"]]
    outputPaths = outputPathsVradPerOrder + [outputPathVradTimeSeries]

    if not enforceRecomputation and timestampsImplyNoNeedToRecomputeOutput(executables, inputPaths, outputPaths):
        return
    else:
        radialVelocityExtractor = RadialVelocityExtractor()
        radialVelocityExtractor.run(scienceSpectraPaths, wavelengthsPaths, templateSpectrumPath, outputPathsVradPerOrder, \
                                    outputPathVradTimeSeries)








def etalonDriftMeasurement(config, enforceRecomputation=False):

    rootFolderProcessedData = config["Configuration"]["rootFolderProcessedData"]
    if "EtalonDriftMeasurement" not in config:
        sys.exit("\nError: the configuration file has no section EtalonDriftMeasurement. It was probably made before "
                 "this step existed: regenerate it with configure.py.")
    settings = config["EtalonDriftMeasurement"]

    referencePeakPaths = [rootFolderProcessedData + path for path in settings["inputPathReferencePeakParameters"]]
    wavelengthPath = rootFolderProcessedData + settings["inputPathWavelengths"]
    peakPaths = [rootFolderProcessedData + path for path in settings["inputPathPeakParameters"]]
    outputPaths = [rootFolderProcessedData + path for path in settings["outputPath"]]

    if len(referencePeakPaths) == 0:
        print("no reference etalon frames (rawEtalonReferenceImages) given, skipped", end=' ')
        return

    executables = [EtalonDriftMeasurement]
    inputPaths = referencePeakPaths + [wavelengthPath] + peakPaths

    if not enforceRecomputation and timestampsImplyNoNeedToRecomputeOutput(executables, inputPaths, outputPaths):
        return
    else:
        EtalonDriftMeasurement().run(referencePeakPaths, wavelengthPath, peakPaths, outputPaths)







# To get help, run with:
#    $ python marvelpipe -h

def loadInstrumentConfiguration(instrument_path):
    """
    Read the instrument configuration file (instrument.yaml).

    Relative paths of detector maps are converted to absolute paths, relative to the folder of the instrument file.

    INPUT:
        instrument_path: path of the instrument YAML file

    OUTPUT:
        dictionary with the instrument configuration
    """

    with open(instrument_path) as stream:
        instrument = yaml.safe_load(stream)

    instrument_folder = os.path.dirname(os.path.abspath(instrument_path))
    for key in ("gain", "readoutNoise"):
        value = instrument["CCD"][key]
        if isinstance(value, str):
            instrument["CCD"][key] = os.path.join(instrument_folder, os.path.expanduser(value))
        elif not isinstance(value, (int, float)):
            sys.exit(f"Error: CCD {key} in {instrument_path} must be a number or the path of a FITS file")

    instrument["origin"] = instrument_path
    return instrument






if __name__ == "__main__":

    # These are the different steps of the MARVEL data reduction pipeline 

    pipeline_steps = {   1: [masterBias,                    'Master bias image'],
                         2: [masterDark,                    'Master dark image'],
                         3: [masterFlat,                    'Master flat image'],
                         4: [masterThAr,                    'Master ThAr image'],
                         5: [biasAndDarkCorrection,         'Bias and dark correction of CCD images'],
                         6: [maskDetermination,             '2D mask determination of each order'],
                         7: [oneDimOrderExtraction,         'Optimal 1D order extraction of all orders/fibers'],
                         8: [oneDimFlatExtraction,          '1D flatfield profile extraction from master flat'],
                         9: [etalonPeakFitting,             'Etalon peak fitting'],
                        10: [thArPeakFitting,               'ThAr peak fitting'],
                        11: [wavelengthCalibration,         'Wavelength calibration'],
                        12: [templateSpectrumConstruction,  'Template spectrum construction'],
                        13: [radialVelocityExtraction,      'Radial velocity extraction'],
                        14: [etalonDriftMeasurement,        'Etalon drift measurement']}


    # Create some help text when the --help or -h option was specified

    description = "MARVEL Data Reduction Pipeline Steps: \n\n"
    for istep in range(1, len(pipeline_steps)+1):
        description += f" {istep}) {pipeline_steps[istep][1]}\n"

    epilog = textwrap.dedent("""
    Examples:
       $ python marvelpipe.py config.yaml              - Run all pipeline steps on the files specified in config.yaml
       $ python marvelpipe.py -f 3 config.yaml         - Run pipeline steps 3, 4, ... until the end
       $ python marvelpipe.py -f 3 -l 6 config.yaml    - Run pipeline steps 3, 4, 5, and 6
    """)


    # The following class is a hacky way to use multiple formatters in argparse

    class CustomFormatter(ap.ArgumentDefaultsHelpFormatter, ap.RawDescriptionHelpFormatter):
        pass


    # Set up the command line argument parser

    parser = ap.ArgumentParser(prog='marvelpipe.py', formatter_class=CustomFormatter, description=description, epilog=epilog)
    parser.add_argument('configfile', help='YAML configuration file')  
    parser.add_argument('-i', '--instrument', required=False, help='YAML instrument configuration file',
                        default=os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'instrument.yaml')))
    parser.add_argument('-f', '--first', default=1, type=int, required=False, help='First pipeline step to execute')
    parser.add_argument('-l', '--last', default=len(pipeline_steps), type=int, required=False, help='Last pipeline step to execute')
    parser.add_argument('-r', '--recompute', action='store_true', help="Enforce recomputation of all pipeline output")

    
    args = parser.parse_args()
    if args.first < 0:
        args.first = 0
    if args.last > len(pipeline_steps):
        args.last = len(pipeline_steps)

    # Check if the all pipeline output should be recomputed, even if the file timestamps normally suggest we can avoid it

    enforceRecomputation = args.recompute

    # Load the yaml file with the pipeline configuration into a dictionary

    config = yaml.safe_load(open(args.configfile))
    config['origin'] = args.configfile

    # Load the instrument properties (independent of the data set) and keep them with the configuration

    config['Instrument'] = loadInstrumentConfiguration(args.instrument)


    # Report the number of raw files found

    num_raw_bias = len(config['MasterBiasImage']['inputPath'])
    num_raw_dark = len(config['MasterDarkImage']['inputPath'])
    num_raw_flat = len(config['MasterFlatImage']['inputPath'])
    num_raw_thar = len(config['MasterThArImage']['inputPath'])
    num_raw_science = len(config['BiasAndDarkSubtractedScienceImage']['inputPath'])
   
   
    # Run the different pipeline steps

    print("MARVEL Data Reduction Pipeline - {0}".format(datetime.now()))
    print(f"\n{args.configfile} contains the paths to: ")
    print(f" - {num_raw_bias} raw bias images")
    print(f" - {num_raw_dark} raw dark images")
    print(f" - {num_raw_flat} raw flat images")
    print(f" - {num_raw_thar} raw ThAr images")
    print(f" - {num_raw_science} raw science images")
    print("\nRunning pipeline:")

    tbegin = time.time()
    for istep in range(args.first, args.last+1):
        pipeline_step, description = pipeline_steps[istep]

        print("Step {0:2d}: {1}".format(istep, description).ljust(70, ' '), end=' ', flush=True)
        t1 = time.time()
        pipeline_step(config, enforceRecomputation)
        t2 = time.time()
        print("[{:.1f} s]".format(t2-t1))

    tend = time.time()

    # That's it!

    print("Ready.".ljust(70, ' '), end=' ')
    print("[{:.1f} s]".format(tend - tbegin))




