import yaml
import sys
from pathlib import Path







def createCalibrationOutputPath(inputPaths):
    """
    Function that generates one output path given a list of calibration files. 
    These can be either Bias, Flatfield, Dark, or ThAr image files.

    Parameters:
        inputPaths: List of paths that correspond to raw bias/flat images

    Output:
        string: output path for a master calibration image. 
                Each type of calibration file (Bias, Flat, Dark, ThAr) has a unique output path. 
    """

    # Combine the sorted list in one string to generate a unique hash
    
    inputPaths.sort()

    # We use the date of the earliest file

    fileStem = Path(inputPaths[0]).stem
    parts = fileStem.split("_")
    dateTime = parts[0]
    imageType = parts[1]
    fiberType = parts[2]
    exposureTime = parts[3]
    date = dateTime.split("T")[0]
    
    # Specify the type of file

    if imageType == "BBBBB":
        outputType = "MasterBias"
    elif imageType == "FFFFF":
        outputType = "MasterFlat"
    elif imageType == "DDDDD":
        outputType = "MasterDark"
    elif imageType.startswith("T"):
        outputType = "MasterThAr"

    # Create the output path
    
    outputPath = "/ProcessedData/" + outputType + "/" + date + "_" + outputType 
    if outputType == "MasterThAr":
        outputPath += "_" + fiberType 
    elif outputType == "MasterDark":
        outputPath += "_" + exposureTime 

    outputPath += ".fits"

    return outputPath







def createBiasAndDarkSubtractedScienceOutputPath(inputPaths):
    """
    Function that generates one output path given a list of science images.

    Parameters:
        inputPaths: List of paths that correspond to raw science images.

    Output:
        list of paths to be used to save bias subtracted science images
    """

    root = "/ProcessedData/BiasAndDarkSubtractedScience/"
    output_paths = []

    for path in inputPaths:
        fileStem = Path(path).stem
        output_paths.append(root + fileStem + "_biasdark_subtracted.fits")

    return output_paths








def createMaskOutputPathPrefix(masterFlatPath):
    """
    Create the first part of the path for the mask and the smooth master flat images

    Parameters:
        masterFlatPath: path of the master flat file.

    """

    # Root of the file

    root = "/ProcessedData/OrderMask/"

    # Get date of the files

    fileStem = Path(masterFlatPath).stem
    dateTime = fileStem.split("_")[0]
    output_path = root + dateTime

    return output_path

    








def createScience2DordersOutputPath(scienceImagePaths):
    """
    Create a list with the paths to the science mask.

    Parameters:
        scienceImagePaths: List with (absolute or relative) paths to bias subtracted science images.
    """
    output_paths = []
    root = "/ProcessedData/ExtractedOrders/Science/"
    for path in scienceImagePaths:
        fileStem = Path(path).stem.replace("_biasdark_subtracted", "_2d_orders")
        output_paths.append(root + fileStem + ".fits")

    return output_paths
    













def createScienceOptimalOrderExtractionOutputPath(bias_subtracted_paths):
    """
    Create the path for optimal order extraction output.

    Parameters:
        bias_subtracted_paths: List of paths to the fits files with the two dimensional orders

    Output:
        list of strings: paths to fits files with the extracted 1D orders
    """

    output_paths = [] 
    root = "/ProcessedData/OptimalExtraction/"
    for path in bias_subtracted_paths:
        fileStem = Path(path).stem.replace("_biasdark_subtracted", "_1d_orders")
        output_paths.append(root + fileStem + ".fits")

    return output_paths
    
    
    




def createOneDimOrderExtractedMasterFlatPath(master_flat_path):
    """
    Create the path for the 1D order-extracted master flat field.

    Parameters:
        master_flat_path: (relative) path to the 2D master field image

    Output:
        path the FITS file containing the 1D order-extracted master flat field
    """

    root = "/ProcessedData/MasterFlat/"
    output_path = Path(master_flat_path).stem.replace("MasterFlat", "1d_order_MasterFlat")
    output_path = root + output_path + ".fits"
    return output_path






def createThArOptimalOrderExtractionOutputPath(thar_master_path):
    """
    Create the path for optimal order extraction output.

    Parameters:
        twoDimOrdersPaths: List of paths to the fits files with the two dimensional orders

    Output:
        string: path to fits files with the extracted 1D orders of the ThAr master file
    """

    root = "/ProcessedData/OptimalExtraction/"
    output_path = root + Path(thar_master_path).stem + "_1d_orders.fits"
    return output_path
    





def createEtalonPeakFittingOutputPath(optimalExtracted1DspectrumPaths):
    """
    Create the path of the FITS files containing the etalon peak fitting results.

    Input:
        - optimalExtracted1DspectrumPaths: List of paths to the FITS files containing the optimally extracted 1D spectra 
    """

    output_paths = []
    root = "/ProcessedData/WaveCalibration/"

    for path in optimalExtracted1DspectrumPaths:
        fileStem = Path(path).stem.replace("_1d_orders", "_etalon_peak_fitparameters")
        output_paths.append(root + fileStem + ".fits")

    return output_paths









def createThArPeakFittingOutputPath(oneDimThArOrdersPath):
    """
    Create the path of the FITS file containing the ThAr peak fitting results.

    Input:
        - oneDimThArOrdersPath: [string] path to FITS file containing the one-dimensional extracted orders 
                                of the master ThAr image.
    """

    root = "/ProcessedData/WaveCalibration/"
    output_path = root + Path(oneDimThArOrdersPath).stem.replace("_1d_orders", "_peak_fitparameters.fits")
    return output_path







def createWavelengthsPaths(oneDimScienceOrdersPaths: [str]):
    """
    Create the path of the FITS files containing the wavelengths for each order & fiber, 
    corresponding to a 1D-optimally extracted science spectrum.

    Input:
        oneDimScienceOrdersPaths: list of paths the FITS files of the 1D optimally extracted science spectra 

    Output:
        list of relative paths to the FITS files of the corresponding wavelengths 
    """

    root = "/ProcessedData/WaveCalibration/"
    output_paths = [root + Path(path).stem.replace("_1d_orders", "_wavelengths") + ".fits" for path in oneDimScienceOrdersPaths]
    return output_paths








def createTemplateInputPaths(rawScienceImagesForTemplate: [str]):
    """
    Create the paths of the 1D optimally extracted science spectra that will be used to create the template spectrum.

    Input:
        rawScienceImagesForTemplate: list of file names to the 2D raw science images that will be used to create the template.
    
    Output:
        oneDimScienceOrdersPaths: list of the corresponding absolute paths to the 1D optimally extracted science spectra
                                  that will be used to create the template
    """

    biasAndDarkSubtractedSciencePaths = createBiasAndDarkSubtractedScienceOutputPath(rawScienceImagesForTemplate)
    oneDimScienceOrdersPaths          = createScienceOptimalOrderExtractionOutputPath(biasAndDarkSubtractedSciencePaths)
    return oneDimScienceOrdersPaths








def createTemplateOutputPath(scienceSpectraForTemplateInputPaths):
    """
    Create the paths that contains the B-spline coefficients and knots for each input science spectrum.

    Input:
        scienceSpectraForTemplateInputPaths: list of relative paths to the FITS files of the 1D optimally extracted science spectra that
                                            will be used to create the template.

    Output: 
        absolute path of the FITS file that will contain the template information
    """

    # A timestamp could be e.g. 20230614T194204 

    timestamps = [Path(path).stem[:15] for path in scienceSpectraForTemplateInputPaths]
    timestamps.sort()
    timestamp_range = timestamps[0] + "_" + timestamps[-1]
    outputPath = "/ProcessedData/Templates/" + timestamp_range + "_template.fits" 
    return outputPath








def createRadialVelocityTimeSeriesOutputPath(oneDimScienceOrdersPaths):
    """
    Create the path of the csv file containing the radial velocities of each given spectrum

    Input:
        - oneDimScienceOrdersPaths: list of strings containing the paths of the FITS files with 
                                    the one-dimensional optimally extracted orders. 
        
    Output:
        - string to path of the file containing the radial velocities
    """

    root = "/ProcessedData/RadialVelocity/"

    # Path example: 20230614T194204_ESSSS_H_0600_1d_orders.fits

    timestamps = [Path(path).stem[:15] for path in oneDimScienceOrdersPaths]
    timestamps.sort()
    outputPath = root + timestamps[0] + "_" + timestamps[-1] + "_vrad.csv"
    return outputPath








def createRadialVelocitiesPerOrderOutputPath(oneDimScienceOrdersPaths):
    """
    Create the path of the csv file containing the radial velocities of each given spectrum

    Input:
        - oneDimScienceOrdersPaths: list of strings containing the paths of the FITS files with 
                                    the one-dimensional optimally extracted orders. 
        
    Output:
        - list of paths to the file containing the radial vel
    """

    root = "/ProcessedData/RadialVelocity/"

    # Filename example: 20230614T194204_ESSSS_H_0600_1d_orders.fits

    outputPaths = [root + Path(path).stem.replace("1d_orders", "vrad_per_order") + ".fits" for path in oneDimScienceOrdersPaths] 
    return outputPaths







def createEtalonDriftOutputPath(etalonPeakFitParametersPaths: [str]):
    """
    Create the paths of the FITS files containing the measured etalon drift of each frame.

    Input:
        etalonPeakFitParametersPaths: list of paths to the FITS files with the etalon peak fit parameters

    Output:
        list of relative paths to the FITS files with the etalon drift
    """

    root = "/ProcessedData/EtalonDrift/"
    return [root + Path(path).stem.replace("_etalon_peak_fitparameters", "_etalon_drift") + ".fits"
            for path in etalonPeakFitParametersPaths]







def create_yaml_configfile(yaml_input, rootFolderRawData, rootFolderProcessedData, outputfile="config.yaml"):
    """
    Create the dvc input file that can be used to run dvc.

    Parameters:
        yaml_input:              Dict with the paths to the raw calibration images and the science images.
        rootFolderRawData:       Full path to the base folder of the raw images. 
        rootFolderProcessedData: Full path to the base folder of the outputfiles. 
        outputfile:              Name of the path to the pipeline config file. If none is give it uses the default "config.yaml" name.

    Example:
        create_dvc_inputfile("inputfile.yaml", outputfile="config.yaml")
        -> This will create a "config.yaml" file.
    """

    masterBiasPath = createCalibrationOutputPath(yaml_input["rawBiasImages"])
    masterDarkPath = createCalibrationOutputPath(yaml_input["rawDarkImages"])
    masterFlatPath = createCalibrationOutputPath(yaml_input["rawFlatImages"])
    masterThArPath = createCalibrationOutputPath(yaml_input["rawThArImages"])

    rawScienceImagesForTemplate = yaml_input["rawScienceImagesForVradTemplate"]
    indexOfBestSpectrumForTemplate = yaml_input["indexOfBestRawScienceImageForVradTemplate"]
    if indexOfBestSpectrumForTemplate >= len(rawScienceImagesForTemplate):
        sys.exit("Error: index of best spectrum for template larger than length of raw science images for Vrad template")

    rawEtalonReferenceImages = yaml_input.get("rawEtalonReferenceImages", [])

    biasAndDarkSubtractedSciencePaths  = createBiasAndDarkSubtractedScienceOutputPath(yaml_input["rawScienceImages"])
    biasAndDarkSubtractedEtalonPaths   = createBiasAndDarkSubtractedScienceOutputPath(rawEtalonReferenceImages)
    smoothMasterPath                   = createMaskOutputPathPrefix(masterFlatPath) + "_smoothed_master_flat.fits"
    maskBoundariesPath                 = createMaskOutputPathPrefix(masterFlatPath) + "_2d_mask_boundaries.fits"
    maskVisualisationImagePath         = createMaskOutputPathPrefix(masterFlatPath) + "_2d_mask_image.fits"
    oneDimScienceOrdersPaths           = createScienceOptimalOrderExtractionOutputPath(biasAndDarkSubtractedSciencePaths)
    oneDimEtalonOrdersPaths            = createScienceOptimalOrderExtractionOutputPath(biasAndDarkSubtractedEtalonPaths)
    oneDimOrderExtractedMasterFlatPath = createOneDimOrderExtractedMasterFlatPath(masterFlatPath)
    oneDimThArOrdersPath               = createThArOptimalOrderExtractionOutputPath(masterThArPath)
    etalonPeakFitParametersPath        = createEtalonPeakFittingOutputPath(oneDimScienceOrdersPaths)
    referenceEtalonPeakFitParametersPath = createEtalonPeakFittingOutputPath(oneDimEtalonOrdersPaths)
    etalonDriftOutputPath              = createEtalonDriftOutputPath(etalonPeakFitParametersPath)
    tharPeakFitParametersPath          = createThArPeakFittingOutputPath(oneDimThArOrdersPath)
    wavelengthsPaths                   = createWavelengthsPaths(oneDimScienceOrdersPaths)
    templateSpectrumInputPaths         = createTemplateInputPaths(rawScienceImagesForTemplate)
    templateWavelengthsInputPaths      = createWavelengthsPaths(templateSpectrumInputPaths)
    templateSpectrumOutputPath         = createTemplateOutputPath(templateSpectrumInputPaths)
    vradTimeSeriesOutputPath           = createRadialVelocityTimeSeriesOutputPath(oneDimScienceOrdersPaths)
    vradPerOrderOutputPath             = createRadialVelocitiesPerOrderOutputPath(oneDimScienceOrdersPaths)
    

    config_yaml = {"Configuration":
                  { 
                    "rootFolderRawData": rootFolderRawData,
                    "rootFolderProcessedData": rootFolderProcessedData,
                  },

                  "MasterBiasImage":
                  { 
                    "inputPath": yaml_input["rawBiasImages"],
                    "outputPath": masterBiasPath
                  },

                  "MasterDarkImage":
                  { 
                    "inputPath": yaml_input["rawDarkImages"],
                    "outputPath": masterDarkPath
                  },

                  "MasterFlatImage":
                  { 
                    "inputPath": yaml_input["rawFlatImages"],
                    "outputPath": masterFlatPath
                  },

                  "MasterThArImage":
                  { 
                    "inputPath": yaml_input["rawThArImages"],
                    "outputPath" : masterThArPath
                  }, 

                  "BiasAndDarkSubtractedScienceImage":
                  {
                    "inputPath" : yaml_input["rawScienceImages"] + rawEtalonReferenceImages,
                    "outputPath" : biasAndDarkSubtractedSciencePaths + biasAndDarkSubtractedEtalonPaths
                  },

                  "TwoDimensionalOrderMaskTracing":
                  { 
                    "inputPath": masterFlatPath,
                    "outputPath": maskBoundariesPath,
                    "outputPathSmoothedMasterFlat": smoothMasterPath
                  },

                  "TwoDimensionalOrderMaskVisualisation":
                  {
                      "inputPath": maskBoundariesPath,
                      "outputPath": maskVisualisationImagePath,
                  },

                  "OptimalOrderExtraction":
                  { 
                    "inputPath": biasAndDarkSubtractedSciencePaths + biasAndDarkSubtractedEtalonPaths + [masterThArPath],
                    "outputPath": oneDimScienceOrdersPaths + oneDimEtalonOrdersPaths + [oneDimThArOrdersPath]
                  },

                  "OneDimensionalOrderExtractedMasterFlat":
                  {
                    "inputPathMasterFlat": masterFlatPath,
                    "inputPathMask": maskBoundariesPath,
                    "outputPath": oneDimOrderExtractedMasterFlatPath,
                  },

                  "EtalonPeakFitting":
                  { 
                    "inputPath": oneDimScienceOrdersPaths + oneDimEtalonOrdersPaths,
                    "outputPath": etalonPeakFitParametersPath + referenceEtalonPeakFitParametersPath
                  },

                  "ThArPeakFitting":
                  {
                    "inputPath": oneDimThArOrdersPath,
                    "outputPath": tharPeakFitParametersPath, 
                    "vettedThArLineListPath": "/RawData/vetted_thar_linelist.csv"
                  },

                  "WavelengthCalibration":
                  {
                    "inputPathScienceSpectra": oneDimScienceOrdersPaths,
                    "inputPathEtalonPeakParameters": etalonPeakFitParametersPath,
                    "inputPathThArPeakParameters": tharPeakFitParametersPath,
                    "outputPath": wavelengthsPaths
                  },

                  "TemplateConstruction":
                  {
                    "inputPathScienceSpectra": templateSpectrumInputPaths, 
                    "inputPathWavelengths": templateWavelengthsInputPaths,
                    "indexOfBestSpectrumForTemplate": indexOfBestSpectrumForTemplate,
                    "outputPath": templateSpectrumOutputPath
                  },

                  "RadialVelocityExtraction":
                  {
                    "inputPathScienceSpectra": oneDimScienceOrdersPaths,
                    "inputPathWavelengths": wavelengthsPaths,
                    "inputPathTemplate": templateSpectrumOutputPath,
                    "outputPathVradTimeSeries": vradTimeSeriesOutputPath,
                    "outputPathVradPerOrder": vradPerOrderOutputPath
                  },

                  "EtalonDriftMeasurement":
                  {
                    "inputPathReferencePeakParameters": referenceEtalonPeakFitParametersPath,
                    "inputPathWavelengths": wavelengthsPaths[0],
                    "inputPathPeakParameters": etalonPeakFitParametersPath,
                    "outputPath": etalonDriftOutputPath
                  }

                 }


    file=open(outputfile, "w")
    yaml.dump(config_yaml,file, sort_keys=False)
    file.close()







"""
Example usage:

    $ python configure.py inputfile.yaml config.yaml /Users/joris/MARVELpipeline/Data/  /Users/joris/MARVELpipeline/Data/

The raw data will then be looked for in /Users/joris/MARVELpipeline/Data/RawData  and the output files of the 
pipeline will be written in /Users/joris/MARVELpipeline/Data/ProcessedData. The paths in inputfile.yaml and
config.yaml are relative to these root paths. 
"""
if __name__ == "__main__":

    if len(sys.argv) != 5:
        print("Usage: python configure.py <inputfile.yaml> <outputfile.yaml> <root folder raw images> <root folder output files>")
        exit(0)
    else:
        rootFolderRawData = sys.argv[3]
        rootFolderProcessedData = sys.argv[4]

        with open(sys.argv[1], 'r') as stream:
            try:
                yamlInput = yaml.safe_load(stream)
            except yaml.YAMLError as exception:
                print(exception)

        yamlOutputFile = sys.argv[2]

    create_yaml_configfile(yamlInput, rootFolderRawData, rootFolderProcessedData, outputfile=yamlOutputFile)




