# regcmor

RegCM output written with `ifcordex = .true.` to CORDEX archive files,
with CMOR and the official CMOR tables of the project. Meant to replace
pycordexer.

    python -m regcmor run.yaml [--workers N] [--variables tas,pr]
                               [--set key.sub=value] [--dry-run] [--check-cv]

`--dry-run` lists the jobs and how each variable is made; `-v` also lists
the variables that cannot be made and why.

## Design

* **Tables**: the CMOR tables of the project, as published
  (`cordex-cmip6-cmor-tables/Tables`). Nothing about variables, units,
  cell methods or coordinates is kept here: the table entry of a variable
  decides its time processing (cell_methods), masking ("where land/sea"),
  vertical coordinate and `positive` direction. CMOR converts the units
  of the model output to the units of the table.
* **Vocabulary**: the enumerated sections of the CMOR CV file (domains,
  institutions, models, driving models and experiments, activities,
  frequencies) are generated from **esgvoc** at every run, so the
  vocabulary is the one the ESGF publication and the WCRP compliance
  checker use. The CMOR-syntax sections (required attributes, DRS
  templates, regular expressions) come from the CV file of the tables.
  Entries only in the tables are kept (and logged). `--check-cv` lists the
  differences and checks the dataset entries of the configuration.
  Only the variables esgvoc lists as known branded variables of the
  project at a frequency are written (`output.allow_unbranded: true` to
  write all the table entries).
* **Configuration**: one YAML file per simulation (see `examples/`);
  `--set` overrides single entries. `variables: {all: [day, mon]}` asks
  for everything the model output can give.
* **Grid**: read from the `crs` variable RegCM writes, for every RegCM
  projection: ROTLLR (rotated_latitude_longitude), ROTMER
  (oblique_mercator), LAMCON (lambert_conformal_conic), POLSTR
  (polar_stereographic), NORMER (mercator). Earth radius, `crs_wkt` and
  axis bounds are written. Vectors are rotated to the geographical
  directions with the local grid angle from the cell centres (any
  projection).
* **Sources** (`recipes.py`): a CORDEX variable with the name of a RegCM
  variable needs no recipe. The run is catalogued from the first file of
  every stream, and for each variable and frequency the best source is
  chosen: an exact statistic first (the STS daily statistics for day and
  mon, hourly means for hourly and 6-hourly means), then instantaneous
  records (at least 3 per period). Recipes are needed only for renamed
  variables (`ALIASES`), vector pairs, pressure levels and fixed fields.
* **Time processing**: "time: point" samples; "time: mean/maximum/
  minimum/sum" aggregates the records of complete periods;
  "X within days|hours time: Y over days|hours" in two stages. Means of
  instantaneous records are trapezoidal (half weight to the records at
  the two ends of the period). The files of a chunk are read as one
  series, so periods across two files (the 00:00 record of the first
  day of a month is in the file of the previous month) are complete.
* **Pressure levels**: linear in log(p) from the full model pressure
  (MOLOCH Exner function `pai`); missing above the model top; below the
  surface ta extrapolated with the standard lapse rate, zg hydrostatically
  (model level heights z = a + b * orography), the others the lowest
  level value. All the levels of a variable are one job.
* **Fixed fields**: orog, areacella, sftlf (land mask: land 100, water
  and lake 0), and, from the CLM4.5 surface data (`input.clm_surface`),
  sftlaf (PCT_LAKE), sfturf (PCT_URBAN, all density classes) and sftgif
  (PCT_GLACIER), placed on the output grid by matching coordinates.
* **Files**: one CMOR job (own process) per group, frequency and archive
  chunk (sub-daily one year, day five years from years ending in 1 or 6,
  mon ten years from years ending in 1); with `input.years` only the
  selected years are written, each file holding its part of the chunk
  (year by year processing of a running simulation). After CMOR the files get the
  CF-1.11 units_metadata attributes and are repacked with h5repack as
  cmip7repack does (consolidated metadata, single chunk time).

To move to another project (e.g. cordex-cmip7-aft) change `project` and
`tables` in the configuration.

## Precision

With `output.quantize` (the default) the variables keep only their
significant decimal digits: the netCDF library (BitGroom, through
`cmor.set_quantize`) clears the other bits, and the files compress
better. The digits of each variable are in `regcmor/digits.py`, 3 to 6,
with 4 for the variables not listed. The files record them in the
`quantization_nsd` attribute and the algorithm in the `quantization_info`
variable. `quantize: false` keeps all the digits. A CMOR version without
`set_quantize` writes all the digits, with a warning.

Files already written with all their digits can be quantized later:

    python -m regcmor.shave [--workers N] [--dry-run] path [path ...]

rewrites the files (or all those in the directories) in place, with the
same digits, chunks and compression. Each new file is checked against the
original before replacing it; files already quantized are skipped. The
removed digits cannot be recovered, and the `tracking_id` is kept: do not
use it on published files.

## Status

From the SRF, STS, ATM and RAD streams of MED-12 (ROTLLR) 517 variable /
frequency files, all passing `compliance-checker --test wcrp_cordex_cmip6
--test cf:1.11` with no required failure (the only remaining
recommendation is whole-chunk time coverage, which needs a full year of
input). Fixed fields also tested on a ROTMER domain with its CLM4.5
surface data.

Known checker issue: compliance-checker 6.1.0 asks `azimuth` for the
oblique_mercator grid mapping, CF names it `azimuth_of_central_line`.

Not made, as RegCM does not write them: snc, snd, mrfso, mrfsos, mrsfl,
rootd, mrsofc, siconc, rsdsdir, the clear-sky and aerosol-free radiation,
the 200-300 m winds. Not yet made: aerosol and chemistry variables of the
OPT and CHE streams (od550aer from aod is in, untested).
