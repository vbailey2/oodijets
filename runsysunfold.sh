#! /bin/bash
# unfold the data with each JES/JER-varied response (from runmcsys.sh) and project to xJ
# usage: runsysunfold.sh <iteration>    (the nominal iteration chosen with optimizeUnfolding.C)
# then: root -b -q drawSysJESJER.C\(<iteration>\)

iter=$1
for tag in posJES negJES posJER negJER
do
	root -b -q unfoldData.C\($iter,0,\"hists/histMC_reweight_${tag}.root\",\"hists/hist-unfoldedData_${tag}_iter$iter.root\"\)
	root -b -q projectDijets.C\(\"hists/hist-unfoldedData_${tag}_iter$iter.root\",\"hists/projections_unfold_${tag}_iter$iter.root\"\)
done
