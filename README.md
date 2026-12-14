# MARVEL pipeline
Data processing and radial velocity estimation pipeline of the MARVEL spectrograph


## Running the different components of the pipeline

The pipeline is made out of different components that can run one after the other. Every time a component finishes it will create a FITS file with the intermediate results saved into it. This file can then serve as input for another component. An example of how these components rely on the results of previous components is illustrated in the following graph:

![Components needed to create an "Optimal Science Extraction" image and how these are in turn dependent on other components.](./Docs/Images/my_output_file.png "Optimal Extraction")


## Dependencies

The pipeline is written entirely in [Python](https://www.python.org/).

### Python dependencies

To manage the Python environment and its packages we use [uv](https://docs.astral.sh/uv/). Install it following
[the official installation guide](https://docs.astral.sh/uv/getting-started/installation/). uv takes care of
everything: it fetches a suitable Python version (>= 3.11) if needed, creates a virtual environment (`.venv`)
in the repository folder, and installs all dependencies in a reproducible way. From the home folder of the
repository, run:

```
uv sync
```

This command reads the `pyproject.toml` and `uv.lock` files and installs exactly the package versions recorded
in the lock file. There is no need to activate the environment: prefix commands with `uv run` to execute them
inside it, e.g. `uv run python marvelpipe.py -h`. Alternatively, you can activate the environment with
`source .venv/bin/activate` and use `python` directly.


## Configuration files

#### The `inputfile.yaml` file

In `inputfile.yaml` you can specify which CCD image FITS files (raw bias images, raw dark images, raw flat images, and raw science images) should be processed. The paths specified are relative to a root path that is given later.


#### The `config.yaml` file

`config.yaml` is the inputfile that the pipeline will use to process the MARVEL images. It contains both the paths to the input FITS files as
well as the paths to the ouput file names. `config.yaml` can be auto-generated from `inputfile.yaml` using the
`configure.py` script:

```
uv run python configure.py inputfile.yaml config.yaml <root folder to raw data> <root folder to processed data>
```

For example:
```
uv run python configure.py inputfile.yaml config.yaml /home/marvel/rawdata/  /home/marvel/processeddata/

```

All folder locations of raw MARVEL data files mentioned in the config.yaml file are relative to the specified root folder of raw data.
Similarly, all folder locations of a pipeline product mentioned in the config.yaml file are relative to the specified root folder of
processed data.



#### The `instrument.yaml` file

`instrument.yaml` contains the properties of the instrument itself, independent of the data set being processed. For now these are
the CCD gain (`gain`, in e-/ADU) and readout noise (`readoutNoise`, in e-), used by the optimal extraction. Each is either a single
number for the whole CCD, or the path of a FITS file with an image of the same size as the CCD images, giving one value per pixel.
A relative path is relative to the folder of `instrument.yaml`. `marvelpipe.py` uses the `instrument.yaml` in the root folder
of this repository, unless another file is given with the `-i` option.


## Running the pipeline

The pipeline can be run on the command line using `marvelpipe.py`. It has a convenient help function:

```
uv run python marvelpipe.py -h
```

listing the different pipeline steps and the options:

```
usage: marvelpipe.py [-h] [-i INSTRUMENT] [-f FIRST] [-l LAST] [-r] configfile

MARVEL Data Reduction Pipeline Steps:

 1) Master bias image
 2) Master dark image
 3) Master flat image
 4) Master ThAr image
 5) Bias and dark correction of CCD images
 6) 2D mask determination of each order
 7) Optimal 1D order extraction of all orders/fibers
 8) 1D flatfield profile extraction from master flat
 9) Etalon peak fitting
 10) ThAr peak fitting
 11) Wavelength calibration
 12) Template spectrum construction
 13) Radial velocity extraction
 14) Etalon drift measurement

positional arguments:
  configfile            YAML configuration file

options:
  -h, --help            show this help message and exit
  -i INSTRUMENT, --instrument INSTRUMENT
                        YAML instrument configuration file (default: instrument.yaml in the repository root)
  -f FIRST, --first FIRST
                        First pipeline step to execute (default: 1)
  -l LAST, --last LAST  Last pipeline step to execute (default: 14)
  -r, --recompute       Enforce recomputation of all pipeline output (default: False)

Examples:
   $ python marvelpipe.py config.yaml              - Run all pipeline steps on the files specified in config.yaml
   $ python marvelpipe.py -f 3 config.yaml         - Run pipeline steps 3, 4, ... until the end
   $ python marvelpipe.py -f 3 -l 6 config.yaml    - Run pipeline steps 3, 4, 5, and 6
```

If you want to run the entire pipeline, simply run:

```
uv run python marvelpipe.py config.yaml
```

If some of the pipeline steps were computed before, and you don't want to recompute them, you can specify
the first and/or the last pipeline step you want to execute. For example:

```
uv run python marvelpipe.py -f 3 config.yaml
```
skips the first two steps and starts with the 3rd step, while:
```
uv run python marvelpipe.py -f 3 -l 6 config.yaml

```
only executes steps 3, 4, 5, and 6.


## The pipeline output folders

The results of the pipeline are stored in the `ProcessedData/` directory inside the root folder you specified. It contains the following subdirectories:

- `MasterBias/`: contains the master bias FITS file: a median of several raw bias images.
- `MasterFlat/`: contains the master flat FITS file: a median of several raw flat images, bias subtracted.
- `BiasSubtractedScience/`: contains 2D science image FITS files, of which the master bias was subtracted.
- `ExtractedOrders/`:  this contains 2 subdirectories
	- `Mask/`:
		- `*_2d_mask.fits`: contains for each row of the CCD image the column where the order begins, the column where the order ends, and the column where the order has the maximum flux. This file is used to extract the 1d orders of each science frame.
		- `*_smoothed_master_flat.fits`: a smoothed version of the master flatfield image. This is the image that is used to determine the position of the orders.
	- `Science/`: for each bias subtracted science frame, the `*_2d_orders.fits` file contains a CCD image where all pixels outside the orders are set to zero. This file is only used for debugging and visualization purposes, and is not further used by the pipeline.
- `OptimalExtraction/`: for each bias subtracted science frame, the `*_1d_orders.fits` file contains the 1D flat-relative extracted orders. These 1D orders are the ratio of the stellar spectrum divided by the flatfield lamp spectrum. As both the stellar spectrum and the flatfield spectrum experience the same blaze function, the ratio should be free of the blaze function. For each order a flat-normalized flux as a function of pixel coordinate is stored. The orders are not merged.
- `WaveCalibration/`: TBD
 

## The pipeline output files

TBW


