#!/bin/bash

N=$2
exe=$1
args=`echo "${@:3}"`

home=`pwd`

echo  "submitting "$N" jobs using "$exe" with args:"$args
echo "executable              = "$exe > tmp.sub
echo "arguments               = \$(ProcId) "$args >> tmp.sub
echo "output                  = output/welcome.\$(ClusterId).out" >> tmp.sub
echo "error                   = error/welcome.\$(ClusterId).err"  >> tmp.sub
echo "log                     = log/welcome.\$(ClusterId).log"                >> tmp.sub
echo "+JobFlavour = \"tomorrow\"  " >> tmp.sub
#echo "+ apptainer -s exec /cvmfs/unpacked.cern.ch/registry.hub.docker.com/cmssw/el7:x86_64 sh -c \'[ \"el9_amd64\" != \"$(/cvmfs/cms.cern.ch/common/cmsos)\" ] && export SCRAM_ARCH= ; source /cvmfs/cms.cern.ch/common/../cmsset_default.sh; /bin/bash '" >> tmp.sub
echo "+ApptainerImage = \"/cvmfs/unpacked.cern.ch/registry.hub.docker.com/cmssw/el7:x86_64\" " >> tmp.sub
#echo "requirements = (OpSysAndVer =?= \"CentOS7\") " >> tmp.sub
echo "queue "$N >> tmp.sub
condor_submit tmp.sub
