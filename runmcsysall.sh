#! /bin/bash
# all four JES/JER response-matrix variations in one place: set the sizes here
# (fractions of the matched truth-jet pT; see getDijets.C for the definitions)
JES=0.03   # +-3% jet energy scale shift
JER=0.05   # +-5% jet energy resolution (up: extra Gaussian smear; down: narrowed in quadrature)

# usage: runmcsysall.sh           run the four passes one after another
#        runmcsysall.sh condor    submit them as four parallel condor jobs (condormcsys.job)

dir=/sphenix/user/vbailey/ooanalysis
cat > $dir/sysvariations.txt <<VARS
 $JES 0 posJES
-$JES 0 negJES
0  $JER posJER
0 -$JER negJER
VARS

if [ "$1" == "condor" ]; then
	cd $dir && condor_submit condormcsys.job
else
	while read jes jer tag; do
		bash $dir/runmcsys.sh $jes $jer $tag
	done < $dir/sysvariations.txt
fi
