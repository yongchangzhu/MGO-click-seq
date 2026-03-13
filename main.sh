#!/bin/bash
# pre_run snakefile

snakefile=$1
mainpath=$(pwd)


if [[ -e ${mainpath}/${snakefile} ]] && [[ -n ${snakefile} ]]
then
	echo "$(date "+%Y-%m-%d %H:%M:%S")  Start run"
	echo "generating sample list"
	echo "dry-run"
	
    ls ./fastq > ./conf/sm.list

    snakemake --unlock --use-conda -np -s $snakefile
	printf "\n\n\n\n\n\n\n\n\n\n\n"
	# output pipeline svg
	snakemake --use-conda -s $snakefile --dag|dot -Tsvg > ${snakefile}.svg
	# run
	snakemake --use-conda -s $snakefile --cores 24 --latency-wait 30
	echo "$(date "+%Y-%m-%d %H:%M:%S")  Snake Done."

#	if [ -e ${mainpath}/trim ];then
#		rm -r ./trim
#	fi

#	if [ -e ${mainpath}/temp ];then
#		rm -r ./temp
#	fi

elif [ ! -e ${mainpath}/${snakefile} ]
then
	echo "Input snakefile is not exist."
else
	echo "Usage: bash main.sh <snakefile> <cores> ."
fi
