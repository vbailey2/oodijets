#! /bin/bash
# all random half-closure splits in one place: set the number of splits here
NSPLIT=10

# usage: runmcsplitall.sh           run the passes one after another
#        runmcsplitall.sh condor    submit them as parallel condor jobs (condormcsplit.job)

dir=/sphenix/user/vbailey/ooanalysis
seq 0 $((NSPLIT - 1)) > $dir/splitseeds.txt

if [ "$1" == "condor" ]; then
	cd $dir && condor_submit condormcsplit.job
else
	while read seed; do
		bash $dir/runmcsplit.sh $seed
	done < $dir/splitseeds.txt
fi
