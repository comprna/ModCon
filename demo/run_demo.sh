FASTA=chr21.fa
INPUT_BAMS=""

for dorado in "dorado_2.0" "dorado_1.4" "dorado_1.0" "dorado_0.8" "dorado_0.7"; do
	samtools sort -N $dorado.chr21.bam > $dorado.chr21.name-sorted.bam ;
	INPUT_BAMS="$INPUT_BAMS $dorado.chr21.name-sorted.bam" ;
done

OUTPUT=ModCon.median.chr21

time ../bin/ModCon $INPUT_BAMS -o $OUTPUT -m pseU -f $FASTA -t both --min-models 1 --method median
