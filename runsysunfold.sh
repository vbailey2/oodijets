#! /bin/bash
# unfold the data with each JES/JER-varied response (from runmcsys.sh) and project to xJ, plus the
# prior variation: the response without the pT1-pT2 prior reweighting (the primer pass from runmcrw.sh)
# and the half-closure systematic: half of the MC unfolded with a response from the other half (unfoldClosure.C)
# usage: runsysunfold.sh <iteration>    (the nominal iteration chosen with optimizeUnfolding.C)
# then: root -b -q drawSys.C\(<iteration>\)       (per-variation comparisons)
#       root -b -q drawFinalXJ.C\(<iteration>\)   (final plots)

iter=$1
for tag in posJES negJES posJER negJER
do
	root -b -q unfoldData.C\($iter,0,\"hists/histMC_reweight_${tag}.root\",\"hists/hist-unfoldedData_${tag}_iter$iter.root\"\)
	root -b -q projectDijets.C\(\"hists/hist-unfoldedData_${tag}_iter$iter.root\",\"hists/projections_unfold_${tag}_iter$iter.root\"\)
done

root -b -q unfoldData.C\($iter,0,\"hists/histMC_reweight_primer.root\",\"hists/hist-unfoldedData_noPrior_iter$iter.root\"\)
root -b -q projectDijets.C\(\"hists/hist-unfoldedData_noPrior_iter$iter.root\",\"hists/projections_unfold_noPrior_iter$iter.root\"\)

root -b -q unfoldClosure.C\($iter\)
root -b -q projectUnfoldClosure.C\(1,\"hists/projections_unfoldMC_Half_iter$iter.root\"\)
