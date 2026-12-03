# cms-raw-csv: Run 1 (2012)

Writes the raw readout of CMS events recorded in 2012 as plain CSV files: one directory per event, one file per
subsystem. Every row is one channel that was read out, with its address, its raw values (every time sample) and its
position in cm. The subsystems are pixel, strip, ECAL, preshower, HCAL, DT, CSC and RPC, plus the size of every FED's
data block.

This is the `run1` branch. It builds with CMSSW_5_3_32, the release of the 2012 CMS Open Data. For Run 3 data
(2022 onwards), use the [`main` branch](https://github.com/sgnoohc/cms-raw-csv).

The input is the RAW data tier. The standard CMSSW `RawToDigi` sequence unpacks it, and the EDAnalyzer
`EventCsvDumper` (`plugins/EventCsvDumper.cc`) writes the files.

[`csv_map.html`](https://sgnoohc.github.io/cms-raw-csv/csv_map.html#year=2012) shows in 3D which file covers which part
of the 2012 detector.

## Run it from scratch

All you need is `/cvmfs/cms.cern.ch`, apptainer or singularity, network access to GitHub and to the conditions (see
[Conditions](#conditions)) and about 2 GB of memory. CMSSW_5_3_32 only runs on Scientific Linux 6, so everything
runs in an SLC6 container. Tested on 2012 DoubleMuParked data.

```bash
# 0. An SLC6 container. It sees your home and the top-level directory you start it from; add -B /some/dir for
#    anything else, e.g. where RAW.root is.
/cvmfs/cms.cern.ch/common/cmssw-el6

# 1. A CMSSW release area, and this package (the run1 branch). Clone before cmsenv: CMSSW_5_3's own SSL libraries
#    are too old for GitHub.
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=slc6_amd64_gcc472
cmsrel CMSSW_5_3_32
cd CMSSW_5_3_32/src
git clone -b run1 https://github.com/sgnoohc/cms-raw-csv.git RawViz/EventCsv

# 2. Build (a minute or two)
cmsenv
scram b -j 4

# 3. Dump the first event of RAW.root, from the directory RAW.root is in
cd /path/to/directory/with/RAW.root
cmsRun $CMSSW_BASE/src/RawViz/EventCsv/test/dump_csv_cfg.py inputFiles=file:RAW.root
ls event_csv/
```

This writes `event_csv/run<run>_evt<event>/`. A run takes about two minutes, most of it spent loading conditions and
geometry.

No RAW.root yet? Copy a few events from CMS Open Data. The 2012 RAW files are about 4 GB each, so this reads only
the events it copies:

```bash
cmsRun $CMSSW_BASE/src/RawViz/EventCsv/test/copy_raw_cfg.py maxEvents=10 \
  inputFiles=root://eospublic.cern.ch//eos/opendata/cms/Run2012B/DoubleMuParked/RAW/v1/000/194/210/1A57ABB8-A89E-E111-BA74-003048F117B4.root
```

The 2012 RAW datasets in CMS Open Data are SingleMu, DoubleMuParked, SingleElectron, DoubleElectron, JetHT and
MinimumBias, all from Run2012B ([opendata.cern.ch](https://opendata.cern.ch/search?q=Run2012B%20RAW&f=experiment%3ACMS)).
Each record lists its files.

Later, in a new shell, set up and go straight to step 3:

```bash
/cvmfs/cms.cern.ch/common/cmssw-el6
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /path/to/CMSSW_5_3_32/src && cmsenv
```

## Choosing events

```bash
edmFileUtil -e RAW.root | head -30                                  # list the run, lumi section and event numbers
cmsRun $CMSSW_BASE/src/RawViz/EventCsv/test/dump_csv_cfg.py inputFiles=file:RAW.root maxEvents=5             # the first 5
cmsRun $CMSSW_BASE/src/RawViz/EventCsv/test/dump_csv_cfg.py inputFiles=file:RAW.root events=194210:76181003  # chosen ones
```

| Option | Default | Meaning |
|---|---|---|
| `inputFiles` | `file:RAW.root` | RAW files, comma-separated. `file:` marks a local path; `root://...` works too. |
| `maxEvents` | `1` | Dump the first this many events (`-1` = all). Ignored when `events` is given. |
| `events` | | Dump these events, `run:event`, comma-separated. |
| `outputDir` | `event_csv` | Each event goes into `<outputDir>/run<run>_evt<event>/`. |
| `globalTag` | `FT53_V21A_AN6` | The CMS Open Data conditions for 2012. |
| `conditions` | `auto` | Where the conditions come from; see below. |

## Conditions

The unpackers need cabling maps, and the dumper needs the detector geometry.

- **CMS Open Data's SQLite copy of the global tag.** This is used when `/cvmfs/cms-opendata-conddb.cern.ch` is
  mounted, as it is in CMS Open Data's own containers and virtual machines. It needs no database connection. On
  other cvmfs clients, `ls /cvmfs/cms-opendata-conddb.cern.ch` mounts the repository if the client allows it;
  otherwise your administrator can add it to `CVMFS_REPOSITORIES`.
- **The CMS Frontier database**, through the squid proxies of your site. This is used otherwise, and works at CMS
  sites and on lxplus. The [main branch's README](https://github.com/sgnoohc/cms-raw-csv#conditions) explains
  `SITECONFIG_PATH` for other machines.

`conditions=opendata` or `conditions=frontier` picks one; the default, `auto`, uses the SQLite copy when it is there.

## What you get

The files and layout are the same as on the main branch (see its README), with what the 2012 detector and readout
had:

```
event_csv/run194210_evt76181003/
  pixel.csv strip.csv ecal_barrel.csv ecal_endcap.csv ecal_preshower.csv hcal_hbhe.csv hcal_hf.csv hcal_ho.csv
  dt.csv csc_strips.csv csc_wires.csv csc_comparators.csv rpc.csv fed.csv
  extent/      the outline of every channel, row for row with the CSV of the same name
  inventory/   every readout element of the detector, read out or not
```

- Each CSV opens with `#` comment lines: what the file holds, then one line per column. Read a file with
  `pandas.read_csv(path, comment='#')`.
- Every file except `fed.csv` ends in `x_cm, y_cm, z_cm`: the channel's position in global CMS coordinates, in cm.
- All values are raw codes as stored, before calibration.
- Times are in ns relative to the triggered collision, so 0 is the collision.
  - Files with time samples have a `timeN_ns` column for each `adcN`: (N − N₀) × 25 ns, or × 50 ns for CSC strips.
    N₀ is the sample where pulses from the collision peak: 5 for ECAL, 1 for the preshower, 4 for CSC strips, and
    `soi` for HCAL. These were measured in the 2012 and 2024 data.
  - CSC wires and comparators have `times_ns` beside `timebins_on`: (bin − 8) × 25 and (bin − 7) × 25 ns.
  - RPC has `time_ns` = bx × 25 ns.
  - DT's `time_ns` is counted from the start of the readout window instead; in-time hits sit at about 300–700 ns.

How 2012 differs from Run 3:

- **Pixel:** three barrel layers (r = 4.4, 7.3 and 10.2 cm) and two disks on each side. The pixel FEDs are 0–39.
- **HCAL:** QIE8 electronics. Every sample is a 7-bit nonlinear code with no arrival time. HB, HE and HO have 10
  samples, HF has 6. HB has depths 1–2, HE 1–3 and HF 1–2. HF was zero-suppressed like the rest.
- **CSC:** the 48 strips of ME1/1a were read out as 16 channels, each joining strips k, k+16 and k+32. Their strips
  come as ring 4, channels 1–16, and their comparators as ring 1, strips 65–80. ME4/2 had only a few prototype
  chambers on the +z side, although the inventory lists the full ring from the geometry.
- **RPC:** endcap stations RE1–RE3 only.
- **No GEM chambers**, so there is no `gem.csv`.

| File | Columns | Values |
|---|---|---|
| `pixel.csv` | part (BPix/FPix), layer (BPix layer 1–3, FPix disk 1–2), detid, row, col, adc | adc: 8-bit, 0–255. One number per pixel. |
| `strip.csv` | part (TIB/TID/TOB/TEC), layer, stereo (0/1), detid, strip, adc | adc: 0–253 is linear; 254 means 254–1022; 255 means saturated. |
| `ecal_barrel.csv` | ieta, iphi, adc0–adc9, gain0–gain9, time0_ns–time9_ns | 10 samples, 25 ns apart, 12-bit ADC. The gain is written as the factor 12, 6 or 1. The collision peaks at adc5. |
| `ecal_endcap.csv` | zside, ix, iy, adc0–adc9, gain0–gain9, time0_ns–time9_ns | Same as the barrel. |
| `ecal_preshower.csv` | zside, plane, six, siy, strip, adc0–adc2, time0_ns–time2_ns | 3 samples. Pedestal-subtracted, so values can be negative. The collision peaks at adc1. |
| `hcal_hbhe.csv` | part (HB/HE), ieta, iphi, depth, soi, adc0–adc9, time0_ns–time9_ns | soi is the index of the sample from the triggered crossing. 7-bit QIE8 codes. |
| `hcal_hf.csv` | ieta, iphi, depth (1–2), soi, adc0–adc5, time0_ns–time5_ns | 7-bit QIE8 codes. |
| `hcal_ho.csv` | ieta, iphi, depth (4), soi, adc0–adc9, time0_ns–time9_ns | 7-bit QIE8 codes. |
| `dt.csv` | wheel, station, sector, superlayer, layer, wire, hit, tdc_counts, time_ns | No amplitude. time_ns = tdc_counts × 25/32 ns from the start of the readout window; in-time hits sit at about 300–700 ns. |
| `csc_strips.csv` | zside, station, ring, chamber, layer, strip, adc0–adc7, time0_ns–time7_ns | 8 samples, 50 ns apart, 12-bit. The collision peaks at adc4. |
| `csc_wires.csv` | zside, station, ring, chamber, layer, wiregroup, timebins_on, times_ns | The 25 ns bins (0–15) that fired, space-separated; in time from bin 8. |
| `csc_comparators.csv` | zside, station, ring, chamber, layer, strip, half, timebins_on, times_ns | Which half-strip a muon crossed, and when; in time from bin 7. |
| `rpc.csv` | region, ring, station, sector, layer, subsector, roll, strip, bx, time_ns | Hit or not, plus the bunch crossing. |
| `fed.csv` | fed_id, subsystem, bytes | The size of each FED's raw data block. |

The number of samples in each file comes from the data, and the comment lines at the top of each file say what every
column holds.
