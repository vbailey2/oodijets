#! /bin/bash
# half closure for each random split (from runmcsplitall.sh): unfold half B with the response from half A,
# then project to xJ
# usage: runsplitclosure.sh <iteration> [nsplit=10]
# then:  root -b -q drawSplitClosure.C\(<iteration>,<nsplit>\)

iter=$1
nsplit=${2:-10}
for ((s = 0; s < nsplit; s++))
do
	root -b -q unfoldClosure.C\($iter,\"hists/histMC_reweight_split$s.root\",\"hists/hist-unfoldedMC_split${s}_iter$iter.root\"\)
	root -b -q projectUnfoldClosure.C\(1,\"hists/projections_unfoldMC_Half_split${s}_iter$iter.root\",\"hists/hist-unfoldedMC_split${s}_iter$iter.root\"\)
done
