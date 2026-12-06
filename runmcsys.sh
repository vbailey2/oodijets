#! /bin/bash
# response-matrix JES/JER systematic: final MC pass (as runmcrwprior.sh) with the reco jet pT varied
# usage: runmcsys.sh <jes_shift> <jer_smear> <tag>
#   e.g. runmcsys.sh  0.03 0    posJES      runmcsys.sh 0  0.05 posJER
#        runmcsys.sh -0.03 0    negJES      runmcsys.sh 0 -0.05 negJER
# negative JER needs h_jet_response in hists/histMC.root (first pass, runmc.sh)

export USER="$(id -u -n)"
export LOGNAME=${USER}
export HOME=/phenix/u/${LOGNAME}

source /opt/sphenix/core/bin/sphenix_setup.sh -n
export MYINSTALL=~/install
source /opt/sphenix/core/bin/setup_local.sh $MYINSTALL

jes=$1
jer=$2
tag=$3
inname="/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/SkimmedTrees/outree_skimjet_MC_inclusive_merged.root"
outname="/sphenix/user/vbailey/ooanalysis/hists/histMC_reweight_${tag}.root"
cd /sphenix/user/vbailey/ooanalysis
root -b -q getDijets.C\(\"$inname\",\"$outname\",1,1,5,1,50,$jes,$jer\)
