# Unpack CMS Run 1 RAW data (2012, CMSSW_5_3_X) with RawToDigi and write events as CSV files, one directory per event
# with one file per subsystem.
#   cmsRun dump_csv_cfg.py inputFiles=file:RAW.root                            # the first event in the file
#   cmsRun dump_csv_cfg.py inputFiles=file:RAW.root maxEvents=5                # the first 5 events
#   cmsRun dump_csv_cfg.py inputFiles=file:RAW.root events=194210:75890901     # chosen events (run:event, comma-separated)
# More options: outputDir (default event_csv), globalTag (FT53_V21A_AN6, the CMS Open Data tag for 2012) and
# conditions: opendata = the tag's SQLite file on /cvmfs/cms-opendata-conddb.cern.ch, frontier = the CMS conditions
# database through the site's proxies, auto (default) = opendata when that file is there, frontier otherwise.
import os
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

options = VarParsing('analysis')
options.register('events', '', VarParsing.multiplicity.list, VarParsing.varType.string,
                 'events to dump as run:event, comma-separated (default: the first maxEvents events)')
options.register('outputDir', 'event_csv', VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 'directory that gets one run<run>_evt<event>/ directory per event')
options.register('globalTag', 'FT53_V21A_AN6', VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 'conditions: cabling maps and geometry')
options.register('conditions', 'auto', VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 'opendata, frontier or auto')
options.setDefault('inputFiles', 'file:RAW.root')
options.setDefault('maxEvents', 1)
options.parseArguments()

process = cms.Process('CSV')
process.load('Configuration.StandardSequences.Services_cff')
process.load('FWCore.MessageService.MessageLogger_cfi')
process.load('Configuration.StandardSequences.GeometryRecoDB_cff')
process.load('Configuration.StandardSequences.RawToDigi_Data_cff')
process.load('Configuration.StandardSequences.FrontierConditions_GlobalTag_cff')
db = '/cvmfs/cms-opendata-conddb.cern.ch/%s_FULL.db' % options.globalTag
if options.conditions == 'opendata' or (options.conditions == 'auto' and os.path.exists(db)):
    process.GlobalTag.connect = cms.string('sqlite_file:' + db)
process.GlobalTag.globaltag = options.globalTag + '::All'
process.MessageLogger.cerr.FwkReport.reportEvery = 1

process.source = cms.Source('PoolSource', fileNames=cms.untracked.vstring(
    [f if ':' in f else 'file:' + f for f in options.inputFiles]))  # a bare path is a local file
if options.events:
    process.source.eventsToProcess = cms.untracked.VEventRange(options.events)
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(-1 if options.events else options.maxEvents))

process.csv = cms.EDAnalyzer('EventCsvDumper', dir=cms.string(options.outputDir), raw=cms.InputTag('rawDataCollector'))
process.p = cms.Path(process.RawToDigi * process.csv)
