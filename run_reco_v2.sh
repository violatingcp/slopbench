#!/bin/bash

id1=$1
nevent=$2
config=VBFHZZ_13TeV_pythia8_cff.py
#config=GGToHZZ_13TeV_pythia8_cff.py
#config=VHZZ_13TeV_pythia8_cff.py

#id1=`echo $id1" + 6000 " | bc`
echo $id1

export SCRAM_ARCH='slc7_amd64_gcc700'
echo $SCRAM_ARCH
source /cvmfs/cms.cern.ch/common/../cmsset_default.sh

#tar xzvf /eos/cms/store/user/pharris/eec/reco_higgs.tgz  > /dev/null
cmsrel CMSSW_10_6_30
cd CMSSW_10_6_30/src/
eval `scramv1 runtime -sh`
mkdir -p  Configuration/GenProduction/python/
cp -p /eos/cms/store/user/pharris/gen/$config Configuration/GenProduction/python/$config
cp -p /eos/cms/store/user/pharris/gen/myPUfiles.txt .
cp -p /eos/cms/store/user/pharris/gen/h4l_ntuplize.py   .
scramv1 b
cmsDriver.py Configuration/GenProduction/$config --python_filename genhiggs.py --eventcontent RAWSIM --customise Configuration/DataProcessing/Utils.addMonitoring --datatier GEN-SIM --fileout file:gen_higgs.root --conditions 106X_mc2017_realistic_v9 --beamspot Realistic25ns13TeVEarly2018Collision --step GEN,SIM --geometry DB:Extended --era Run2_2017  --mc -n $nevent --customise_commands "process.RandomNumberGeneratorService.generator.initialSeed = ${id1}"
cmsDriver.py  --filein file:gen_higgs.root  --python_filename genhiggs_mix.py --eventcontent PREMIXRAW --customise Configuration/DataProcessing/Utils.addMonitoring --datatier GEN-SIM-DIGI --fileout file:gen_higgs_mix.root --pileup_input filelist:myPUfiles.txt --conditions 106X_mc2017_realistic_v9 --step DIGI,DATAMIX,L1,DIGI2RAW --procModifiers premix_stage2 --datamix PreMix --geometry DB:Extended --era Run2_2017 --mc --runUnscheduled -n -1 > /dev/null

cd ../../
cmsrel CMSSW_9_4_14_UL_patch1
cd CMSSW_9_4_14_UL_patch1/src/
eval `scramv1 runtime -sh`
mv ../../CMSSW_10_6_30/src/gen_higgs_mix.root .
cmsDriver.py --python_filename genhiggs_hlt.py --eventcontent RAWSIM --customise Configuration/DataProcessing/Utils.addMonitoring --datatier GEN-SIM-RAW --fileout file:gen_higgs_mix_hlt.root --conditions 94X_mc2017_realistic_v15 --customise_commands "process.source.bypassVersionCheck = cms.untracked.bool(True)" --step HLT:2e34v40 --geometry DB:Extended --filein file:gen_higgs_mix.root --era Run2_2017 --mc -n -1
mv gen_higgs_mix_hlt.root ../../CMSSW_10_6_30/src/

cd ../../CMSSW_10_6_30/src
eval `scramv1 runtime -sh`

cmsDriver.py --python_filename genhiggs_aod.py --eventcontent AODSIM --customise Configuration/DataProcessing/Utils.addMonitoring --datatier AODSIM --fileout file:gen_higgs_aod.root --conditions 106X_mc2017_realistic_v6 --step RAW2DIGI,L1Reco,RECO,RECOSIM --geometry DB:Extended --filein file:gen_higgs_mix_hlt.root --era Run2_2017 --runUnscheduled  --mc -n -1

cmsDriver.py  --python_filename genhiggs_miniaod.py --eventcontent MINIAODSIM --customise Configuration/DataProcessing/Utils.addMonitoring --datatier MINIAODSIM --fileout file:gen_higgs_miniaod.root --conditions 106X_mc2017_realistic_v9 --step PAT --procModifiers run2_miniAOD_UL --geometry DB:Extended --filein file:gen_higgs_aod.root --era Run2_2017 --runUnscheduled  --mc -n -1   

cmsDriver.py --python_filename genhiggs_nanoaod.py --eventcontent NANOAODSIM --customise Configuration/DataProcessing/Utils.addMonitoring --datatier NANOAODSIM --fileout file:gen_higgs_nanoaod.root --conditions 106X_mc2017_realistic_v9 --step NANO --filein file:gen_higgs_miniaod.root --era Run2_2017,run2_nanoAOD_106Xv2  --mc -n -1

cp gen_higgs_nanoaod.root /eos/cms/store/cmst3/group/exovv/precision/vbfh4l_nano_v2/vbfh4l_nano_${id1}.root
