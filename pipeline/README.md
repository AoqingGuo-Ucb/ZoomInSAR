# ZoomInSAR complete pipeline

This directory contains the complete processing chain:

```text
KML Cropper -> Filtering -> Unwrapping -> Detrending -> Timeseries
```

## Setup

```powershell
.\setup_insar_pipeline.cmd
```

## Run one dataset

The dataset argument may be either the KML stem or its `Dataset_` name:

```powershell
.\run_insar_pipeline.cmd --dataset BigRockBeach
```

By default the workflow uses filtered interferograms, creates a preliminary
velocity-derived deformation exclusion mask before detrending, allows necessary
low-quality connectivity bridges at low weight, and marks those risky intervals
in red on time-series figures.

Use `python run_insar_pipeline.py --help` for all parameters.

## Choose an output folder

By default, generated files are written under this `pipeline` directory. Use
`--output-root` to place all converted inputs and processing results elsewhere:

```bash
python3 run_insar_pipeline.py --output-root /path/to/Chiquita_ZoomInSAR_Results ...
```

That folder will contain `Data`, `InSAR_Filtering`, `InSAR_Unwrapping`,
`InSAR_Detrending`, and `InSAR_Timeseries`. Use the same `--output-root` when
restarting a run so every stage uses the same saved inputs and outputs.

## Run from SWEETS GeoTIFF outputs

SWEETS products can be passed directly to the same post-processing chain. The
workflow recursively finds wrapped-phase/interferogram GeoTIFFs and matching
coherence GeoTIFFs, derives the longitude/latitude grids from GeoTIFF metadata,
and then uses the existing filtering, unwrapping, detrending, and time-series
stages. The source GeoTIFFs are never modified.

To process the full SWEETS extent (no ROI crop):

```powershell
.\run_insar_pipeline.cmd --source sweets --sweets-dir D:\SWEETS\Prima\work\dolphin --dataset Prima
```

On macOS/Linux, run the same options with `python3 run_insar_pipeline.py` from
the `pipeline` directory. The setup script now recognizes both Windows and
macOS/Linux virtual-environment layouts.

`--no-crop` is an explicit equivalent if you prefer to state that choice.

To crop only when you want an ROI, add a KML:

```powershell
.\run_insar_pipeline.cmd --source sweets --sweets-dir D:\SWEETS\Prima\work\dolphin --dataset Prima --crop-kml D:\ROI\landfill.kml
```

By default, the importer uses the common SWEETS pair `*.int.tif` for wrapped
phase and `*.int.cor.tif` for pairwise coherence. If a SWEETS version uses
another convention, override the defaults with `--sweets-phase-pattern` and
`--sweets-coherence-pattern`. It uses `dem.tif` in the supplied SWEETS
directory, its parent, or its work-directory parent when present; use
`--sweets-dem` to supply another DEM.

The imported dataset saves its SWEETS source location in `crop_metadata.json`.
Later restarts (for example, with `--skip-cropper --skip-filtering`) therefore
automatically reuse the SWEETS work-directory `dem.tif`; you only need
`--sweets-dem` when selecting a different DEM.

If the paths vary between projects or you prefer not to type them, add
`--choose-sweets-paths`. The pipeline prompts for an existing interferogram
directory and DEM GeoTIFF, showing any saved/detected path as the default.
For example:

```bash
python3 run_insar_pipeline.py --source sweets --dataset Prima --no-crop --choose-sweets-paths
```

SWEETS auxiliary rasters such as `temporal_coherence_*`, `similarity_*`,
`shp_counts_*`, and `*.int.mask.tif` are ignored automatically; they are
quality or mask layers, not individual wrapped interferograms or pairwise
coherence inputs.

Some SWEETS networks contain long-baseline `*.int.tif` files without an
associated `*.int.cor.tif` coherence product. The default stops and lists these
pairs, because unwrapping requires coherence. If you intentionally want to
process only the complete pairs, add `--sweets-skip-unpaired`; excluded pairs
are written to `crop_metadata.json` for traceability.

## Compare a survey GPS time series with ZoomInSAR LOS

`scripts/plot_gps_insar_comparison.py` compares one surveyed GPS monument with
the nearest valid ZoomInSAR pixel. It reads the Portuguese Bend movement-posting
workbook directly, including its repeated report-page layout, and writes the
following files under `ZoomInSAR_Results/GPS_InSAR_Comparison` by default:

- a figure with GPS east/north/up displacement and the GPS-versus-InSAR LOS
  time series;
- a CSV of the GPS ENU and projected LOS values; and
- a JSON summary recording the selected InSAR pixel, common time span, and LOS
  geometry.

GPS and InSAR cannot be compared by plotting GPS vertical displacement against
LOS displacement. The script therefore projects the GPS east, north, and up
displacements onto the satellite line of sight. By default, it searches the
project's GSLC/static geometry layers for local LOS-vector data and records the
source in each JSON summary. Positive LOS is defined as motion **toward the
satellite**, which is the ZoomInSAR convention.

The normal automatic run needs no manually typed geometry parameters:

```bash
python3 scripts/plot_gps_insar_comparison.py \
  --gps-xlsx "/path/to/PB MOVEMENT DATA POSTING.xlsx" \
  --station AB50 \
  --project-root /path/to/PBLC_NISAR_stack \
  --dataset PBLC_NISAR_stack
```

If your source product does not retain usable LOS geometry layers, provide the
**actual local ground-to-satellite** vector from its metadata. You can provide
the vector directly, or provide local incidence angle and ground-to-satellite
look azimuth (clockwise from north):

```bash
  --incidence-deg YOUR_LOCAL_INCIDENCE_DEGREES \
  --look-azimuth-deg YOUR_GROUND_TO_SATELLITE_AZIMUTH_DEGREES
```

To process every usable monument in the posting, replace `--station AB50` with
`--all-stations`. The script creates one GPS–InSAR figure, CSV, and JSON
summary per station, and also creates:

```text
GPS_InSAR_Comparison/gps_stations_on_mean_los_velocity.png
```

This map shows the ZoomInSAR mean LOS velocity with every successfully compared
GPS station plotted as a labelled red marker. Stations without a temporal
overlap or a usable nearest InSAR series are listed as skipped in
`all_stations_summary.json`; processing continues for the other stations.

Alternatively, use the three vector components:

```bash
  --look-east EAST_COMPONENT --look-north NORTH_COMPONENT --look-up UP_COMPONENT
```

The supplied Portuguese Bend workbook declares `NAD83 California State Plane
Zone 5 (US feet)`, so the default `--gps-crs EPSG:2229` is appropriate. Change
it only if a future survey workbook declares a different coordinate reference
system. The plotted series are re-referenced to the first instant shared by
GPS and InSAR. The script does not extrapolate either data set; it uses linear
interpolation only to establish that common reference and to calculate the
optional same-date residual statistic recorded in the JSON summary.

## Plot an interferogram network coloured by coherence

`scripts/plot_interferogram_network_coherence.py` creates an acquisition
network in which every interferogram link is coloured by the mean value in its
matching `*.int.cor.tif` coherence raster. It also writes a CSV table of the
computed pair coherences. To search a project automatically:

```bash
python3 scripts/plot_interferogram_network_coherence.py \
  --project-root /path/to/project/processing
```

Without perpendicular-baseline metadata, the vertical axis is explicitly
labelled *Acquisition order*; it is not a physical baseline. For a true
perpendicular-baseline plot, provide a CSV with `date` and
`perpendicular_baseline_m` columns:

```bash
python3 scripts/plot_interferogram_network_coherence.py \
  --project-root /path/to/project/processing \
  --baseline-csv /path/to/perpendicular_baselines.csv
```

## Compare ASF/OPERA and ZoomInSAR products

`scripts/plot_asf_zoomin_comparison.py` makes three PyGMT figures: ASF/OPERA
LOS velocity, ZoomInSAR LOS velocity, and their common representative-point
time-series. Separating the panels prevents titles, colourbars, legends, and map
labels from overlapping. The two velocity figures use the same colour range and
the script selects a ZoomInSAR representative point only when that same point
also has at least two valid ASF observations.

Install the plotting and ASF download dependencies once:

```bash
conda install -n insar -c conda-forge pygmt gmt rasterio xarray netcdf4 scipy asf-search
```

### Set the ASF/Earthdata account once

On the host that runs the script, create a private Earthdata credential file:

```bash
nano ~/.netrc
```

Add your own NASA Earthdata Login (do not use placeholder text literally):

```text
machine urs.earthdata.nasa.gov
login YOUR_EARTHDATA_USERNAME
password YOUR_EARTHDATA_PASSWORD
```

Save the file and make it readable only by you:

```bash
chmod 600 ~/.netrc
```

Do not upload, email, or share `.netrc`. The downloader reads it automatically;
your Earthdata account does not appear in the plotting command.

### Run the automatic comparison

Use `--auto-asf` to search the OPERA DISP catalogue over the map footprint,
select a compatible orbit/direction/**frame** group with the best date coverage,
and fit ASF velocity from the selected stack's own acquisitions. Because OPERA periodically changes
the displacement reference acquisition, the script first connects its
reference-date groups into one relative time series; it does not regress raw
layers with different reference dates together. It saves
`asf_overlap_manifest.json` beside the downloads for traceability.

```bash
python3 scripts/plot_asf_zoomin_comparison.py \
  --auto-asf \
  --project-root /path/to/project \
  --asf-flight-direction descending
```

With `--project-root`, the script automatically uses `work/dem.tif`,
`ZoomInSAR_Results/InSAR_Timeseries/OUTPUT/Dataset_<dataset>`, and
`ZoomInSAR_Results/Data/ROI/Dataset_<dataset>`. It also puts downloads in
`ASF_overlap_downloads` by default, so no repeated long folder paths are needed.
If you already know the correct ASF track, optionally add
`--asf-reference-granule GRANULE_NAME`; otherwise do not use this option.
Set `--asf-flight-direction` to the same ascending/descending direction as the
ZoomInSAR input. The ZoomInSAR map uses the existing full-span
`mean_los_velocity_mm_per_year.tif`. Each map title reports its own date range
when available. The existing `--auto-asf-overlap` flag is an alias for
`--auto-asf`. Panel (c) compares point observations during overlapping coverage
when available. When a direction is specified, downloads are placed in its own
folder, for example `ASF_overlap_downloads/descending`, so older ascending
files are not reused.

In automatic ASF mode, click the ZoomInSAR map to preview both products at
the same location, then press Enter to confirm. Click a second point and
press Enter again to add the ZoomInSAR low-motion comparison series. The shared point is
marked on both output maps and must have at least two valid observations
per product within the shared date window. For batch runs, supply both
`--point-lon` and `--point-lat` in decimal degrees.

The default figures are saved outside the dataset folder, directly in:

```text
ZoomInSAR_Results/asf_vs_zoomin_asf_velocity.png
ZoomInSAR_Results/asf_vs_zoomin_zoomin_velocity.png
ZoomInSAR_Results/asf_vs_zoomin_timeseries.png
```

The maps use one consistent Helvetica font family and a common-point star
marker. The script calculates the map width and automatically selects a familiar
scale-bar length (for example 0.25, 0.5, or 1 km) that stays below half of the
map width. Use `--output /your/path/name.png` only when you want a different
output location or base filename.

If an ASF connection drops during a large NetCDF download, rerun the same
command. The script reuses readable completed files, removes only the incomplete
ASF file, and retries each failed download three times automatically.

## Locate a flood or other event and create a smaller ROI

For an event such as the August 2026 flood, first complete the ZoomInSAR time
series with acquisitions both before and after the event. Then run:

```bash
python3 scripts/locate_event_displacement.py \
  --project-root /path/to/project \
  --dataset DATASET_NAME \
  --event-date YYYY-MM-DD
```

The script compares the median cumulative LOS displacement in the 45 days
before the date against the following 60 days. It writes an event-change map,
candidate centre coordinates, and `suggested_roi.kml` / `suggested_roi.wkt` to
`ZoomInSAR_Results/event_YYYYMMDD/`. The KML is a screening ROI with 50-pixel
padding; inspect it against event imagery and adjust it before rerunning the
full pipeline. The command stops clearly if there are no post-event SAR
acquisitions.

### NISAR SWEETS LOS conversion

For `--source sweets`, this pipeline is configured for the NISAR L-band GSLC
workflow: it uses a wavelength of `0.238 m` and `--timeseries-phase-sign -1`
by default. These settings are passed to both the preliminary and final
time-series inversions and recorded in `timeseries_summary.json`.

The legacy GAMMA/Sentinel-1 workflow remains at `0.056 m` and phase sign `+1`.
For a non-NISAR SWEETS input, explicitly override both values after validating
its product convention. ASF/OPERA defines positive LOS displacement as motion
**toward** the satellite; SWEETS wrapped phase can use the opposite convention.
To test another sign without repeating crop, filtering, unwrapping, or
detrending, rerun only the time-series stage:

```bash
python3 run_insar_pipeline.py \
  --dataset DATASET_NAME \
  --output-root /path/to/ZoomInSAR_Results \
  --skip-cropper --skip-filtering --skip-unwrapping --skip-detrending \
  --timeseries-wavelength 0.238 \
  --timeseries-phase-sign -1
```

This replaces the time-series results in that output folder. Keep a copy first
if needed, then rerun the automatic comparison. Select the sign using the
matched-track, matched-period point series—not by merely reversing a colourbar.

### SWEETS DEM discovery

When `--sweets-dem` is omitted, ZoomInSAR automatically uses either the legacy
`work/dem.tif` layout or a downloaded raster anywhere inside the current SWEETS
project layout, `<project>/dem/` (for example, `dem/<name>/dem.tif`). The
selected file is printed as `Using DEM: ...` at
startup. Supply `--sweets-dem /path/to/file.tif` only when a project contains
several DEM mosaics and you need to choose one explicitly.

### Optional SLC/GSLC pixel-offset tracking

Pixel-offset tracking (POT) is an optional, amplitude-based branch for large or
rapid deformation where phase coherence or unwrapping is unreliable. It uses
original NISAR GSLC `.h5` products or SWEETS Sentinel complex SLC/CSLC files
(`*.slc.tif` or dated Sentinel `*.h5` files), not SWEETS `*.int.tif` files.
The SLC/GSLC directory is entered
interactively in the terminal; all POT outputs are stored
under `InSAR_PixelOffset/OUTPUT/Dataset_NAME/` beside the usual results.

Create the package environment once:

```bash
cd InSAR_PixelOffset
python3 -m venv .venv
.venv/bin/pip install -e .
cd ..
```

Run POT only, without repeating phase-InSAR stages:

```bash
python3 run_insar_pipeline.py \
  --pixel-offset-only \
  --projects-root ~/Bhaltos/AoqingShare/CA_Landfill \
  --dataset 29Palms
```

For a standard project at `CA_Landfill/29Palms`, this automatically finds the
single usable SLC stack below `work/gslcs/scratch/` and saves results to
`CA_Landfill/29Palms/ZoomInSAR_Results/`. `--projects-root` may be any folder
that contains project folders. If a project has several valid tracks/stacks,
automatic mode selects the stack with the most dated scenes (then sorts by name
to break a tie) and prints its decision. Override this with `--gslc-dir`; use
`--project-root /path/to/project` for one exact project folder.
The default tracker uses Frequency A, HH polarization, a 64-pixel matching
window, a 12-pixel search radius, and a 32-pixel output stride. It writes
map-grid x/y offsets and peak normalized cross-correlation. Inspect correlation
quality before interpreting offsets as deformation.

NISAR often has 12-day acquisitions, but POT pairs do not need to be limited to
12 days. For example, process only 24–48 day pairs with
`--pot-min-baseline-days 24 --pot-max-baseline-days 48`. Longer intervals give
larger measurable offsets but may reduce correlation and create more pairs.

To create map panels (a) and (b) from only one named ASF product, use the
single-granule mode below. A single `*.unw.nc` is **not** a multi-year velocity
or time-series comparison:

```bash
python3 scripts/plot_asf_zoomin_comparison.py \
  --download-asf-granule 20221107_20221213.unw.nc \
  --asf-download-dir ./ASF_downloads \
  --zoom-velocity ./zoominsar/mean_los_velocity_mm_per_year.tif \
  --dem ./dem/dem.tif \
  --no-timeseries \
  --output ./asf_vs_zoomin_maps.png
```

Use `--list-asf-subdatasets` with `--asf-nc` to inspect an existing NetCDF when
its velocity layer is unknown. ASF velocity is assumed to be metres/year and is
converted to mm/year; use `--asf-velocity-scale 1` if its selected layer is
already in mm/year.

The automatic mode makes panel (c) as well when `--zoom-timeseries-dir` and
`--zoom-data-dir` are supplied. The script references both series to their first
valid value because ASF and ZoomInSAR may use different absolute phase
references. In manual mode, provide a dated local ASF stack through
`--asf-timeseries-nc`.

## Input data

See `Data/README.md`. Large research data and generated outputs are deliberately
not part of this repository.

## Browse all local ZoomInSAR projects in a web dashboard

`scripts/local_dashboard_server.py` starts a private dashboard on the host
where the results are stored. It scans every complete
`ZoomInSAR_Results/InSAR_Timeseries/OUTPUT/Dataset_*` result below the selected
data root. Select a project, choose a start/end date to calculate mean LOS
velocity for that period, and click the map to plot the nearest radar pixel's
cumulative displacement time series. The full displacement stacks remain on the
host; the browser receives only a downsampled velocity map and the selected
point series. The dashboard opens at a California-wide satellite-image overview
with the full-time-span velocity layers from all discoverable projects. Select a
project, or click its red overview marker, to open a synchronized two-panel
view: ZoomInSAR LOS velocity and the unmodified optical background. The selected
project is zoomed automatically; use the map controls or **Zoom to selected
project** to adjust the view.
The satellite basemap is provided by Esri World Imagery and requires browser
access to its tile service.

Start the service from the `pipeline` directory after activating the ZoomInSAR
environment:

```bash
conda activate insar
python scripts/local_dashboard_server.py \
  --data-root /path/to/results-parent \
  --port 8765
```

`--data-root` should contain project folders directly, each with a
`ZoomInSAR_Results` directory. This targeted layout keeps discovery fast because
the server does not inspect every interferogram or intermediate raster. For a
non-standard nested layout, add `--recursive`; use it only when necessary.

The service listens only on the loopback interface and is therefore private to
the host. Open the following address in a browser running on that host:

```text
http://127.0.0.1:8765
```

To access the dashboard from a different computer, create an SSH local port
forwarding connection appropriate to your environment:

```bash
ssh -N -L 8765:127.0.0.1:8765 USER@HOST
```

Then open `http://127.0.0.1:8765` in the local browser. Stop the service with
`Ctrl+C`. The dashboard is not exposed to the network by default.

### Add reviewed landfill profiles

The dashboard can display reviewable facility metadata from CalRecycle's public
SWIS records. Generate coordinate-based preliminary matches while the dashboard
is running:

```bash
python scripts/build_calrecycle_profiles.py \
  --projects-url http://127.0.0.1:8765/api/projects \
  --output-dir /path/to/CA_Landfill/landfill_profiles
```

This writes `index.json` and one JSON file per project in the selected profile
directory. Entries within 1 km of an official SWIS coordinate are labelled
`high`; entries farther than 2 km, or outside California, are labelled
`review_required` or `outside_california`. Review those entries before using
their facility identity or status in a report. Restart the dashboard after
generating profiles so it loads the new metadata.

The source templates and environmental-product catalogue are in
`landfill_profiles/` in the code repository. The generated site profiles remain
with the data, keeping facility claims, source URLs, access dates, and
deformation notes separate from both code and InSAR processing results.

## Compact PBLC demo

`Data/ROI/Dataset_PBLC_Demo` contains a 96 x 96 pixel PBLC excerpt with three
interferograms forming a closed three-date network. A matching small DEM is also
included. It starts from the already cropped stage so the repository remains
small. Run it with:

```powershell
.\run_insar_pipeline.cmd --dataset PBLC_Demo --skip-cropper
```

See `Data/ROI/Dataset_PBLC_Demo/README.md` for the contents and limitations.
