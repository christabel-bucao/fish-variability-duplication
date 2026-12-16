# This script only works with my base environment
# conda deactivate

cd ../bin/GO-Figure 

InputDir=${1} 

mkdir -p ${1}/go-figure
OutputDir=${1}/go-figure

for GOTerms in ${InputDir}/*.txt
do
	FileName=${GOTerms##*/}
	echo "${FileName%.txt}"
	./gofigure-mac --input ${GOTerms} --input_type standard \
		--output ${OutputDir} --outfile_appendix "${FileName%.txt}" \
		--size members --max_label 20 --ontology all 
done

# To run:
#./run_go_figure_standard.sh ../../results/10_Features_OhnoPairs/no_combat/full_qc