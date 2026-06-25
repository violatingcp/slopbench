#!/bin/bash

#./bsub_condor.sh run_reco.sh 100 100
#./bsub_condor.sh run_reco_v2.sh 100 100
./bsub_condor_file.sh run_ntuple_sys.sh  34  /eos/opendata/cms/mc/RunIISummer20UL17NanoAODv9/ZZTo4L_5f_TuneCP5_13TeV-madgraphMLM-pythia8/NANOAODSIM/106X_mc2017_realistic_v9-v1/ zz4l_mg
./bsub_condor_file.sh run_ntuple_sys.sh  17  /eos/opendata/cms/mc/RunIISummer20UL17NanoAODv9/DYJetsToLL_M-50_TuneCH3_13TeV-madgraphMLM-herwig7/NANOAODSIM/106X_mc2017_realistic_v9-v1/ zjets_herwig
./bsub_condor_file.sh run_ntuple_sys.sh  312  /eos/opendata/cms/mc/RunIISummer20UL17NanoAODv9/TT_TuneCH3_13TeV-powheg-herwig7/NANOAODSIM/106X_mc2017_realistic_v9-v1/  ttbar_powheg_herwig
./bsub_condor_file.sh run_ntuple_sys.sh  26  /eos/opendata/cms/mc/RunIISummer20UL17NanoAODv9/GluGluToContinToZZTo4e_TuneCP5_13TeV-mcfm701-pythia8/NANOAODSIM/106X_mc2017_realistic_v9-v2/ ggzz4e_mcfm
./bsub_condor_file.sh run_ntuple_sys.sh  31  /eos/opendata/cms/mc/RunIISummer20UL17NanoAODv9/GluGluToContinToZZTo4mu_TuneCP5_13TeV-mcfm701-pythia8/NANOAODSIM/106X_mc2017_realistic_v9-v2/ ggzz4mu_mcfm
./bsub_condor_file.sh run_ntuple_sys.sh  22  /eos/opendata/cms/mc/RunIISummer20UL17NanoAODv9/GluGluToContinToZZTo2e2mu_TuneCP5_13TeV-mcfm701-pythia8/NANOAODSIM/106X_mc2017_realistic_v9-v2/ ggzz2e2mu_mcfm
./bsub_condor_file.sh run_ntuple_sys.sh  109 /eos/opendata/cms/mc/RunIISummer20UL17NanoAODv9/ZZTo4L_TuneCP5_13TeV_powheg_pythia8/NANOAODSIM/106X_mc2017_realistic_v9-v2/ zz4l_powheg
./bsub_condor_file.sh run_ntuple_sys.sh  75  /eos/opendata/cms/mc/RunIISummer20UL17NanoAODv9/DYJetsToLL_M-50_TuneCP5_13TeV-madgraphMLM-pythia8/NANOAODSIM/106X_mc2017_realistic_v9-v1/ zjets_mg
./bsub_condor_file.sh run_ntuple_sys.sh  75  /eos/opendata/cms/mc/RunIISummer20UL17NanoAODv9/DYJetsToLL_M-50_TuneCP5_13TeV-madgraphMLM-pythia8/NANOAODSIM/106X_mc2017_realistic_v9_ext1-v1/ zjets_mg_ext
./bsub_condor_file.sh run_ntuple_sys.sh  66  /eos/opendata/cms/mc/RunIISummer20UL17NanoAODv9/TTJets_DiLept_TuneCP5_13TeV-madgraphMLM-pythia8/NANOAODSIM/106X_mc2017_realistic_v9-v1/ ttbar2l_mg
./bsub_condor_file.sh run_ntuple_sys.sh  24  /eos/opendata/cms/mc/RunIISummer20UL17NanoAODv9/GluGluHToZZTo4L_M125_TuneCP5_13TeV_powheg2_minloHJJ_JHUGenV7011_pythia8/NANOAODSIM/106X_mc2017_realistic_v9-v2/ ggh2j_minlo
./bsub_condor_file.sh run_ntuple_sys.sh  14  /eos/opendata/cms/mc/RunIISummer20UL17NanoAODv9/VBF_HToZZTo4L_M125_TuneCP5_13TeV_powheg2_JHUGenV7011_pythia8/NANOAODSIM/106X_mc2017_realistic_v9-v2/ vbfh_powheg
./bsub_condor_file.sh run_ntuple_sys.sh   2  /eos/opendata/cms/mc/RunIISummer20UL17NanoAODv9/ZH_HToZZ_4LFilter_M125_TuneCP5_13TeV_powheg2-minlo-HZJ_JHUGenV7011_pythia8/NANOAODSIM/106X_mc2017_realistic_v9-v2/ zh4l_minlo
./bsub_condor_file.sh run_ntuple_sys.sh  14  /eos/opendata/cms/mc/RunIISummer20UL17NanoAODv9/WplusH_HToZZTo4L_M125_TuneCP5_13TeV_powheg2-minlo-HWJ_JHUGenV7011_pythia8/NANOAODSIM/106X_mc2017_realistic_v9-v2/ wph4l_minlo
./bsub_condor_file.sh run_ntuple_sys.sh  17  /eos/opendata/cms/mc/RunIISummer20UL17NanoAODv9/WminusH_HToZZTo4L_M125_TuneCP5_13TeV_powheg2-minlo-HWJ_JHUGenV7011_pythia8/NANOAODSIM/106X_mc2017_realistic_v9-v2/ wmh4l_minlo
#./bsub_condor_file.sh run_ntuple.sh  29 /eos/opendata/cms/Run2017C/DoubleMuon/NANOAOD/UL2017_MiniAODv2_NanoAODv9-v1/  dmu_2017c
#./bsub_condor_file.sh run_ntuple.sh  34 /eos/opendata/cms/Run2017E/DoubleMuon/NANOAOD/UL2017_MiniAODv2_NanoAODv9-v1/  dmu_2017e




