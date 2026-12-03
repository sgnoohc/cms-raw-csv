# Copy events of a RAW file into a small local file, e.g. a few events of a 2012 CMS Open Data file (about 4 GB each):
#   cmsRun copy_raw_cfg.py inputFiles=root://eospublic.cern.ch//eos/opendata/cms/Run2012B/DoubleMuParked/RAW/v1/000/194/210/1A57ABB8-A89E-E111-BA74-003048F117B4.root
# Options: maxEvents (default 10), output (default RAW.root).
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

options = VarParsing('analysis')
options.register('output', 'RAW.root', VarParsing.multiplicity.singleton, VarParsing.varType.string, 'the copy')
options.setDefault('maxEvents', 10)
options.parseArguments()

process = cms.Process('COPY')
process.source = cms.Source('PoolSource', fileNames=cms.untracked.vstring(options.inputFiles))
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(options.maxEvents))
process.out = cms.OutputModule('PoolOutputModule', fileName=cms.untracked.string(options.output))
process.e = cms.EndPath(process.out)
