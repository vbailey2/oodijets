#! /bin/bash
# random half-closure split: final MC pass (as runmcrwprior.sh: reweighting + gating + prior) with the
# A/B halves assigned at random per entry with the given seed
# usage: runmcsplit.sh <seed>    -> hists/histMC_reweight_split<seed>.root

export USER="$(id -u -n)"
export LOGNAME=${USER}
export HOME=/phenix/u/${LOGNAME}

source /opt/sphenix/core/bin/sphenix_setup.sh -n
export MYINSTALL=~/install
source /opt/sphenix/core/bin/setup_local.sh $MYINSTALL

seed=$1
inname="/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/SkimmedTrees/outree_skimjet_MC_inclusive_merged.root"
outname="/sphenix/user/vbailey/ooanalysis/hists/histMC_reweight_split${seed}.root"
cd /sphenix/user/vbailey/ooanalysis
root -b -q getDijets.C\(\"$inname\",\"$outname\",1,1,5,1,50,0,0,$seed\)
