# ModCon
Read-level consensus of RNA modification callers

## Sort input BAM files
BAM files should contain modification calls in MM and ML tags
Input BAMs must be sorted by read name in lexicographic order:
```
samtools sort -N reads.bam > reads.name-sorted.bam
```


## Integrate modification calls from different callers
Aggregation and consensus of modification calls from multiple mod.BAM files aligned to the same reference positions.
Consensus approaches supported: majority voting / stacking. 
```
Usage: ModCon [options] -o PREFIX -m MOD -f REF.fa in1.bam in2.bam [...]

Required:
  -o, --output PREFIX        Prefix for the output(s)
  -m, --modification MOD     m6A | pseU | m5C
  -f, --fasta FILE           Reference fasta (canonical base lookup; .fai is created if missing)
Optional:
  -t, --output-type T        bam | tsv | both [both]
      --min-models N         Minimum number of models measuring a position [1]
      --method M             stack | median | mean | max | min [stack]
      --calibrate FILE       Calibration TSV (col1 = ML byte 0-255, then one column per BAM)
      --model_dir DIR        Directory with trained stacker models
      --model_path FILE      Explicit path to a trained stacker model (.json/.ubj)
  -@, --threads N            htslib (de)compression threads [1]
      --include-secondary    Do not skip secondary/supplementary alignments
      --model-selftest FILE  Check model predictions against convert_model.py output and exit
  -h, --help                 Show help

```
