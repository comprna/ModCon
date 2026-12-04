import pysam
import csv
import sys
import time
import os
import joblib
import argparse
import numpy as np
import pandas
from contextlib import ExitStack
from collections import Counter, defaultdict


parser = argparse.ArgumentParser(description="Aggregate modification probabilities from multiple modbam files aligned to same reference positions\n")
parser.add_argument("modbams", nargs="+", help="Positional args, paths to input modbam files")
parser.add_argument("-o", "--output", required=True, help="\nPrefix for the output(s)\n")
parser.add_argument("-m", "--modification", required=True, choices=["m6A","pseU","m5C"], help="\nModification type to parse <m6A / pseU / m5C>\n")
parser.add_argument("-f", "--fasta", required=True, help="\nReference fasta to lookup canonical bases, only reference positions matching canonical base will be parsed\n")
parser.add_argument("-t", "--output-type", required=False, default="both", choices=["bam","tsv","both"], help="\nOutput file in bam, tsv, or both formats\n")
parser.add_argument("--min-models", required=False, default=1, type=int, help="\nMinimum number of models which measured modification to output a position in modbam tags\n")
parser.add_argument("--method", required=False, default="stack", choices=["stack","median","mean","max", "min"], help="\nMethod for handling probability aggregation, default is stack\n")
parser.add_argument("--calibrate", required=False, default=None, help="\nCalibrate read-level probabilities.Provide a path to calibrated.tsv where columns are ordered in same order as provided model outputs.\n")
parser.add_argument("--model_dir", required=False, default=None, help="\nOverwrite path to dir with trained ensemble models. default is models/ in script dir\n")
parser.add_argument("--model_path", required=False, default=None, help="\nOverwrite path to the trained ensemble model. Default is selected from model_dir and modification\n")

args = parser.parse_args()

class EnsembleModel:
    MODEL_TYPE = "XGBoost"
    MODEL_DATA = "IVT-M3"

    def __init__(self, modification, model_dir = None, model_path = None):
        self.modification = modification
        self.model_dir = model_dir
        self.model_path = model_path

        if self.model_dir is None:
            self.script_dir = os.path.dirname(os.path.abspath(__file__))
            self.model_dir = os.path.join(self.script_dir, "models")

        if self.model_path is None:
            self.model_name = f"{self.MODEL_TYPE}_model.{self.MODEL_DATA}.{self.modification}.joblib"
            self.model_path = os.path.join(self.model_dir, self.model_name)

        self.model = joblib.load(self.model_path)

    def get_features(self,probabilities):
        return np.array(probabilities)

    def __call__(self, features):
        predictions = self.model.predict_proba(self.get_features(features))[:,1]
        return predictions


class MultiWriter:
    def __init__(self, writers):
        self.writers = writers

    def __enter__(self):
        self.stack = ExitStack()
        self.active = [self.stack.enter_context(w) for w in self.writers]
        return self

    def write_rows(self, data):
        for w in self.active:
            if hasattr(w, "write_rows"):
                w.write_rows(data)

    def write_read(self, read):
        for w in self.active:
            if hasattr(w, "write_read"):
                w.write_read(read)

    def __exit__(self, exc_type, exc, tb):
        self.stack.__exit__(exc_type, exc, tb)

class TSVWriter:
    def __init__(self, path):
        self.path = path

    def __enter__(self):
        self.f = open(self.path, "w+", newline="")
        self.writer = csv.writer(
            self.f,
            delimiter="\t"
        )
        self.writer.writerow(["read_id", "contig", "position", "probabilities"]) # write header
        return self

    def write_rows(self, data):
        dct_pos, dct_cons, chr, read_ID = data
        for pos,prob_lst in dct_pos.items():
            if pos in dct_cons:
                con_p = f"{dct_cons[pos]:.3g}"
            else:
                con_p = "None"
            self.writer.writerow([read_ID, chr, pos, ",".join([f"{x:.3g}" if x is not None else "None" for x in prob_lst]),con_p])

    def __exit__(self, exc_type, exc, tb):
        self.f.close()

class BAMWriter:
    def __init__(self, path, template_bam_path):
        self.path = path
        self.template_bam_path = template_bam_path

    def __enter__(self):
        self.stack = ExitStack()

        # Open template BAM from path
        self.template_bam = self.stack.enter_context(
            pysam.AlignmentFile(self.template_bam_path, "rb")
        )

        # Create output BAM using template header
        self.bam = self.stack.enter_context(
            pysam.AlignmentFile(self.path, "wb", header=self.template_bam.header)
        )

        return self

    def write_read(self, read):
        self.bam.write(read)

    def __exit__(self, exc_type, exc, tb):
        return self.stack.__exit__(exc_type, exc, tb)


def build_writer(mode, prefix_path, template_bam):
    writers = []

    if mode in ("tsv", "both"):
        writers.append(TSVWriter(prefix_path + ".tsv"))

    if mode in ("bam", "both"):
        writers.append(BAMWriter(prefix_path + ".bam", template_bam))

    return MultiWriter(writers)

def next_record(it):
    try:
        return next(it)
    except StopIteration:
        return None


def extract_mod_calls(read, target_mod_key, reference):
    """
    Extract explicit modified-base calls from a read.

    Returns dict with reference positions and corresponding mod probabilities.
    """

    out_dct = {}
    mods = read.modified_bases
    if not mods:
        return out_dct

    ref_positions = read.get_reference_positions(full_length=True)
    chrom = read.reference_name
    read_seq = read.query_sequence

    if not read.is_forward:
        read_seq = "".join([COMPLEMENT_DCT[base] if base in COMPLEMENT_DCT else "N" for base in read_seq])

    target_base_positions = [i for i,base in enumerate(read_seq) if base == target_mod_key[0]]
    out_dct = {ref_positions[i]+1: None for i in target_base_positions if ref_positions[i] is not None}

    for mod_key, calls in mods.items():
        # mod_key usually looks like ('T', 0, '17802')
        canon_base, _, mod_code = mod_key
        if canon_base != target_mod_key[0] or str(mod_code) != target_mod_key[2]: # if not target mod
            continue

        for query_pos, prob_byte in calls:
            if query_pos >= len(ref_positions):
                continue

            ref_pos = ref_positions[query_pos]
            # unmapped / soft-clipped / inserted bases may map to None
            if ref_pos is None:
                continue
            ref_pos+=1
            out_dct[ref_pos] = prob_byte / 255
    
    out_dct = {pos: (prob if prob is not None else 0) for pos,prob in out_dct.items()}
    if reference: # only output probabilities where both read and reference base are canonical target base
        ref_out_dct = {}
        for ref_pos,prob in out_dct.items():
            ref_base = reference.fetch(region = f"{chrom}:{ref_pos}-{ref_pos}")
            if read.is_reverse:
                ref_base = COMPLEMENT_DCT[ref_base] if ref_base in COMPLEMENT_DCT else "N"
            if ref_base != target_mod_key[0]: # skip reference mismatches
                    continue
            ref_out_dct[ref_pos] = prob
        return ref_out_dct
    else:
        return out_dct

def get_matched_mod_data(mod_dct_contig_list):
    """
    input: mod_dct_contig_list: [[{},chr],...]
    output: dict of positions and probabilities per model.
    Only considers reads aligned to the most common chromosome.
    """
    chr_counter = Counter([x[1] for x in mod_dct_contig_list])
    most_common_chr = chr_counter.most_common(1)[0][0]
    mod_dct_contig_list = [[dct,chr] if chr == most_common_chr else [{},chr] for dct,chr in mod_dct_contig_list ]
    out_dct = defaultdict(list)
    uniq_positions = {pos for dct,chr in mod_dct_contig_list for pos in dct}
    for pos in uniq_positions:
        for dct,chr in mod_dct_contig_list:
            if pos in dct:
                out_dct[pos].append(dct[pos])
            else:
                out_dct[pos].append(None)
    
    return out_dct,most_common_chr


def mean(lst):
    return sum(lst)/len(lst)

def median(lst):
    lst.sort()
    n = len(lst)
    mid = n // 2
    if n % 2:
        return lst[mid]
    else:
        return (lst[mid - 1] + lst[mid]) / 2

def calibrate_probs(probs, dct_calibrated):
    return [dct_calibrated[x][i] if x is not None and not np.isnan(x) else np.nan for i,x in enumerate(probs)]


def process_matched_mod_data(prob_dct, agg_function, dct_calibrated, min_models = 1):
    out_dct = {}
    if type(agg_function) != EnsembleModel:
        for pos,prob_lst in prob_dct.items():
            if len(dct_calibrated) != 0:
                prob_lst = calibrate_probs(prob_lst, dct_calibrated)

            prob_lst = [x for x in prob_lst if x is not None and not np.isnan(x)]
            if len(prob_lst) < min_models:
                continue
            agg_prob = agg_function(prob_lst)
            #print(prob_lst,agg_prob, type(agg_function))
            out_dct[pos] = agg_prob
    else:
        positions,input_probs_lst = [],[]
        for pos,prob_lst in prob_dct.items():
            if len([x for x in prob_lst if x is not None and not np.isnan(x)]) < args.min_models:
                continue
            #if pos == 103311810:
            #    print(prob_lst, agg_function([prob_lst]))
            input_probs_lst.append(prob_lst)
            positions.append(pos)
        
        if len(input_probs_lst) == 0:
            #print("nothing to output")
            return out_dct

        predicitons = agg_function(input_probs_lst)

        for pos,p in zip(positions,predicitons):
            out_dct[pos] = p
    return out_dct


def adjust_mod_tags(read, agg_mod_data, target_mod_key):
    canon_base, _, mod_code = target_mod_key
    ref_positions = read.get_reference_positions(full_length=True)
    read_seq = read.query_sequence
    if not read.is_forward:
        ref_positions = ref_positions[::-1]
        read_seq = "".join([COMPLEMENT_DCT[base] if base in COMPLEMENT_DCT else "N" for base in read_seq[::-1]])

    MM_pointer = 0
    MM_tag_lst, ML_tag_lst = [],[]
    for index,(base,ref_pos) in enumerate(zip(read_seq,ref_positions)):
        ref_pos = ref_pos+1 if ref_pos is not None else None
        if base == canon_base:
            if ref_pos is not None and ref_pos in agg_mod_data:
                prob = agg_mod_data[ref_pos]
                if prob is not None:
                    ML_tag_lst.append(round(prob * 255))
                    MM_tag_lst.append(str(MM_pointer))
                    MM_pointer = 0 # reset MM pointer if mod data is present
                else:
                    MM_pointer += 1
            else:
                MM_pointer += 1

    MM_tag = f"{canon_base}+{mod_code}?," + ",".join(MM_tag_lst) + ";"
    if len(ML_tag_lst) > 0:
        read.set_tag("MM", MM_tag, value_type="Z")
        read.set_tag("ML", ML_tag_lst)
        return read

    return None



COMPLEMENT_DCT = {"A":"T","T":"A","C":"G","G":"C","N":"N"}

def main():
    start_time = time.time()
    mod_codes = {
        "m6A": ("A",0,"a"),
        "pseU": ("T",0,"17802"),
        "m5C": ("C",0,"m")
    }
    target_mod_key = mod_codes[args.modification]

    agg_functions = {
        "mean": mean,
        "median": median,
        "max": max,
        "min": min,
    }

    models_per_mod_dorado = {
        "m6A": 5,
        "pseU": 5,
        "m5C": 4
    }
    
    if args.modification == "pseU":
        representative_index = 2
    else: 
        representative_index = 0

    if args.method == "stack":
        agg_functions["stack"] = EnsembleModel(args.modification, model_dir=args.model_dir, model_path=args.model_path)
    agg_function = agg_functions[args.method]

    bam_paths = args.modbams
    bam_names = []

    for i,bam in enumerate(bam_paths):
        if not bam.endswith(".bam"):
            raise "Positional args must be paths to .bam files. Exiting."
        name = os.path.basename(bam)
        bam_names.append(f"{i}_{name}")

    if len(bam_paths) < 2:
        raise "Must provide at least two modbam files as positional args. Exiting."

    if args.fasta:
        fasta = pysam.FastaFile(args.fasta)
    else:
        fasta = None

    if args.method == "stack" and len(bam_paths) != models_per_mod_dorado[args.modification]:
        raise ('Stack mode (default) must provide bams for all models for that modification.\n'
               'Expected numer of bams: {m6A:5, pseU:5, m5C:4}. Exiting.')

    dct_calibrated = {}
    if args.calibrate:
        with open(args.calibrate) as f:
            header = f.readline().strip().split("\t")
            if len(header) -1 != len(bam_names):
                raise ("Calibration file must have exactly the same number of columns as number of input bams. Make sure that order of columns matches bam order. Exiting.")
            for line in f:
                probs_lst = [round(float(x)) for x in line.strip().split("\t")]
                dct_calibrated[probs_lst[0]] = probs_lst[1:]

    bam_files = {name: pysam.AlignmentFile(path, "rb") for name, path in zip(bam_names,bam_paths)}
    bam_iters = {name: iter(bam) for name, bam in bam_files.items()}
    current = {name: next_record(it) for name, it in bam_iters.items()}

    matched_reads = 0
    processed_rows = 0

    with build_writer(args.output_type, args.output, template_bam = bam_paths[0]) as writer:

        while all(rec is not None for rec in current.values()):
            names = {name: rec.query_name for name, rec in current.items()}

            unique_names = set(names.values())

            if len(unique_names) == 1:
                # All BAMs are at the same read_id
                read_id = next(iter(unique_names))
                matched_reads += 1
                if matched_reads % 1000 == 0:
                    print("Processed matched reads:",matched_reads,"in",(time.time()-start_time)/60 ,"minutes.")

                mod_dct_contig_list = []
                for model_name in bam_names:
                    rec = current[model_name]
                    reference_mod_dct = extract_mod_calls(rec, target_mod_key, fasta)
                    mod_dct_contig_list.append([reference_mod_dct,rec.reference_name])

                multiway_prob_dct, common_chr = get_matched_mod_data(mod_dct_contig_list)

                unique_contigs = len({chr for dct,chr in mod_dct_contig_list})
                n_common_chr = len([chr for dct,chr in mod_dct_contig_list if chr == common_chr])
                if unique_contigs > 1:
                    pass

                if args.output_type in ["bam","both"] and n_common_chr >= args.min_models:
                    # write bam entry for the representative read with adjusted mod tags
                    agg_mod_data = process_matched_mod_data(multiway_prob_dct, agg_function, dct_calibrated, min_models=args.min_models)
                    representative_read = current[bam_names[representative_index]]
                    adjusted_read = adjust_mod_tags(representative_read, agg_mod_data, target_mod_key)
                    if adjusted_read is not None:
                        writer.write_read(adjusted_read)
                if args.output_type in ["tsv","both"]:
                    writer.write_rows((multiway_prob_dct,agg_mod_data, common_chr, read_id)) # write tsv if format specified

                # Advance all BAMs
                for name in current:
                    current[name] = next_record(bam_iters[name])

            else:
                # Advance any BAM(s) whose read_id is lexicographically smallest (bams must be sorted with samtools sort -N)
                min_name = min(unique_names)
                for name, rec in current.items():
                    if rec.query_name == min_name:
                        current[name] = next_record(bam_iters[name])

    for bam in bam_files.values():
        bam.close()

    print("Done in ",(time.time()-start_time)/60 ,"minutes.", f"Matched reads across all BAMs: {matched_reads}")


if __name__ == "__main__":
    main()
