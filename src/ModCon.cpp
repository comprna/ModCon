// ModCon.cpp
//
// C++ port of the modbam probability aggregation script.
// - k-way merge over name-sorted (samtools sort -N) modBAMs from different dorado models
// - extracts target-modification probabilities at aligned reference positions
// - aggregates per read/position: stack (XGBoost), mean, median, max, min
// - writes TSV and/or BAM (representative read with rewritten MM/ML tags)
//
// MM/ML tags are parsed by an independent, spec-conformant parser (parse_mm_ml) instead of
// htslib's bam_next_basemod(), which rejects valid forward-strand records containing empty
// MM entries (e.g. "C+m.;" followed by another entry) as written by dorado.
//
// Build: see CMakeLists.txt / instructions. Define WITH_XGBOOST to enable --method stack.

#include <htslib/faidx.h>
#include <htslib/hts.h>
#include <htslib/sam.h>
#include <htslib/thread_pool.h>

#ifdef WITH_XGBOOST
#include <xgboost/c_api.h>
#endif

#include <getopt.h>

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace fs = std::filesystem;
static const double NaN = std::numeric_limits<double>::quiet_NaN();

// --------------------------------------------------------------------------
// Options
// --------------------------------------------------------------------------
struct Options {
    std::vector<std::string> bams;
    std::string output;
    std::string modification;
    std::string fasta;
    std::string output_type = "both";
    std::string method = "stack";
    std::string calibrate;
    std::string model_dir;
    std::string model_path;
    std::string model_selftest;
    int min_models = 1;
    int threads = 1;
    int rep_index = -1;  // -1 == not set by user -> default (pseU: 1, otherwise 0)
    bool include_secondary = false;
};

static void usage(FILE* fp) {
    std::fprintf(fp,
        "Aggregate modification probabilities from multiple modbam files aligned to the same reference positions\n\n"
        "Usage: ModCon [options] -o PREFIX -m MOD -f REF.fa in1.bam in2.bam [...]\n\n"
        "Required:\n"
        "  -o, --output PREFIX        Prefix for the output(s)\n"
        "  -m, --modification MOD     m6A | pseU | m5C\n"
        "  -f, --fasta FILE           Reference fasta (canonical base lookup; .fai is created if missing)\n"
        "Optional:\n"
        "  -t, --output-type T        bam | tsv | both [both]\n"
        "      --min-models N         Minimum number of models measuring a position [1]\n"
        "      --method M             stack | median | mean | max | min [stack]\n"
        "  -r, --rep-index N          0-based index of the input BAM whose read records are written\n"
        "                             to the output BAM (order of positional args)\n"
        "                             [default: 1 for pseU, 0 otherwise]\n"
        "      --calibrate FILE       Calibration TSV (col1 = ML byte 0-255, then one column per BAM)\n"
        "      --model_dir DIR        Directory with converted models [<exe dir>/models]\n"
        "      --model_path FILE      Explicit converted model (.json/.ubj)\n"
        "  -@, --threads N            htslib (de)compression threads [1]\n"
        "      --include-secondary    Do not skip secondary/supplementary alignments\n"
        "      --model-selftest FILE  Check model predictions against convert_model.py output and exit\n"
        "  -h, --help                 This help\n\n"
        "Input BAMs must be sorted by read name in lexicographic order: samtools sort -N\n");
}

static Options parse_args(int argc, char** argv) {
    Options o;
    enum { OPT_MINMODELS = 1000, OPT_METHOD, OPT_CALIB, OPT_MODELDIR, OPT_MODELPATH,
           OPT_SECONDARY, OPT_SELFTEST };
    static struct option long_opts[] = {
        {"output", required_argument, nullptr, 'o'},
        {"modification", required_argument, nullptr, 'm'},
        {"fasta", required_argument, nullptr, 'f'},
        {"output-type", required_argument, nullptr, 't'},
        {"threads", required_argument, nullptr, '@'},
        {"rep-index", required_argument, nullptr, 'r'},
        {"representative-index", required_argument, nullptr, 'r'},
        {"min-models", required_argument, nullptr, OPT_MINMODELS},
        {"method", required_argument, nullptr, OPT_METHOD},
        {"calibrate", required_argument, nullptr, OPT_CALIB},
        {"model_dir", required_argument, nullptr, OPT_MODELDIR},
        {"model-dir", required_argument, nullptr, OPT_MODELDIR},
        {"model_path", required_argument, nullptr, OPT_MODELPATH},
        {"model-path", required_argument, nullptr, OPT_MODELPATH},
        {"include-secondary", no_argument, nullptr, OPT_SECONDARY},
        {"model-selftest", required_argument, nullptr, OPT_SELFTEST},
        {"help", no_argument, nullptr, 'h'},
        {nullptr, 0, nullptr, 0}};

    int c;
    while ((c = getopt_long(argc, argv, "o:m:f:t:@:r:h", long_opts, nullptr)) != -1) {
        switch (c) {
            case 'o': o.output = optarg; break;
            case 'm': o.modification = optarg; break;
            case 'f': o.fasta = optarg; break;
            case 't': o.output_type = optarg; break;
            case '@': o.threads = std::max(1, std::atoi(optarg)); break;
            case 'r': {
                char* end = nullptr;
                const long v = std::strtol(optarg, &end, 10);
                if (end == optarg || *end != '\0' || v < 0 || v > std::numeric_limits<int>::max())
                    throw std::runtime_error(std::string("--rep-index must be a non-negative integer "
                                                         "(0-based BAM index), got '") + optarg + "'");
                o.rep_index = static_cast<int>(v);
                break;
            }
            case OPT_MINMODELS: o.min_models = std::atoi(optarg); break;
            case OPT_METHOD: o.method = optarg; break;
            case OPT_CALIB: o.calibrate = optarg; break;
            case OPT_MODELDIR: o.model_dir = optarg; break;
            case OPT_MODELPATH: o.model_path = optarg; break;
            case OPT_SECONDARY: o.include_secondary = true; break;
            case OPT_SELFTEST: o.model_selftest = optarg; break;
            case 'h': usage(stdout); std::exit(0);
            default: usage(stderr); std::exit(1);
        }
    }
    for (int i = optind; i < argc; ++i) o.bams.emplace_back(argv[i]);

    auto in = [](const std::string& v, std::initializer_list<const char*> choices) {
        for (auto* ch : choices) if (v == ch) return true;
        return false;
    };

    if (!o.model_selftest.empty()) {
        if (o.modification.empty()) o.modification = "m6A";  // only needed for default model path
        return o;
    }
    if (o.output.empty() || o.modification.empty() || o.fasta.empty()) {
        usage(stderr);
        throw std::runtime_error("-o, -m and -f are required");
    }
    if (!in(o.modification, {"m6A", "pseU", "m5C"}))
        throw std::runtime_error("--modification must be one of m6A, pseU, m5C");
    if (!in(o.output_type, {"bam", "tsv", "both"}))
        throw std::runtime_error("--output-type must be one of bam, tsv, both");
    if (!in(o.method, {"stack", "median", "mean", "max", "min"}))
        throw std::runtime_error("--method must be one of stack, median, mean, max, min");
    return o;
}

// --------------------------------------------------------------------------
// Modification key
// --------------------------------------------------------------------------
struct ModKey {
    char canon;            // canonical base as written in MM (read orientation)
    std::string code_str;  // MM code as text ("a", "17802", "m")
    int code_val;          // htslib-style code (char, or -ChEBI); kept for reference
};

static ModKey get_mod_key(const std::string& m) {
    if (m == "m6A") return {'A', "a", 'a'};
    if (m == "pseU") return {'T', "17802", -17802};
    if (m == "m5C") return {'C', "m", 'm'};
    throw std::runtime_error("unknown modification " + m);
}

static inline char complement(char b) {
    // Mirrors COMPLEMENT_DCT: anything not in {A,C,G,T,N} becomes N
    switch (b) {
        case 'A': return 'T';
        case 'T': return 'A';
        case 'C': return 'G';
        case 'G': return 'C';
        default: return 'N';
    }
}

// --------------------------------------------------------------------------
// BAM record helpers
// --------------------------------------------------------------------------

// Equivalent of pysam get_reference_positions(full_length=True); -1 == None (0-based ref pos)
static void query_ref_positions(const bam1_t* b, std::vector<int64_t>& out) {
    const int32_t lq = b->core.l_qseq;
    out.assign(lq, -1);
    if ((b->core.flag & BAM_FUNMAP) || b->core.tid < 0) return;
    const uint32_t* cig = bam_get_cigar(b);
    int64_t rpos = b->core.pos;
    int64_t q = 0;
    for (uint32_t i = 0; i < b->core.n_cigar; ++i) {
        const int op = bam_cigar_op(cig[i]);
        const int64_t len = bam_cigar_oplen(cig[i]);
        const int t = bam_cigar_type(op);  // bit 1: consumes query, bit 2: consumes reference
        if ((t & 1) && (t & 2)) {
            for (int64_t k = 0; k < len; ++k, ++q, ++rpos)
                if (q < lq) out[q] = rpos;
        } else if (t & 1) {
            q += len;
        } else if (t & 2) {
            rpos += len;
        }
    }
}

static std::string query_seq(const bam1_t* b) {
    const int32_t lq = b->core.l_qseq;
    std::string s(lq, 'N');
    const uint8_t* q = bam_get_seq(b);
    for (int32_t i = 0; i < lq; ++i) s[i] = seq_nt16_str[bam_seqi(q, i)];
    return s;
}

static std::string contig_name(const sam_hdr_t* h, const bam1_t* b) {
    if (b->core.tid < 0) return "*";
    const char* n = sam_hdr_tid2name(h, b->core.tid);
    return n ? std::string(n) : std::string("*");
}

using PosProb = std::map<int64_t, double>;  // 1-based ref pos -> probability

// --------------------------------------------------------------------------
// Independent MM/ML parser (SAMtags spec)
// - handles empty entries ("C+m.;"), multi-code entries ("C+mh?"), ChEBI codes ("T+17802?")
// - validates skip counts against SEQ and the ML length (both strands)
// Fills `calls` with (SEQ-coordinate query position, ML byte) for the target modification.
// `any_calls` = read has at least one call of any modification (mirrors pysam/htslib).
// Returns false (with `err`) if the tags are malformed or inconsistent with SEQ.
// --------------------------------------------------------------------------
struct ModStats {
    long long parsed = 0;  // records whose MM/ML were parsed successfully
    long long bad = 0;     // records with malformed/inconsistent MM/ML (treated as unmeasured)
};

static bool parse_mm_ml(const bam1_t* b, const std::string& seq, const ModKey& key,
                        std::vector<std::pair<int, int>>& calls, bool& any_calls, std::string& err) {
    calls.clear();
    any_calls = false;

    const uint8_t* mmp = bam_aux_get(b, "MM");
    if (!mmp) mmp = bam_aux_get(b, "Mm");
    const uint8_t* mlp = bam_aux_get(b, "ML");
    if (!mlp) mlp = bam_aux_get(b, "Ml");
    if (!mmp) return true;  // no modification tags -> no calls

    const char* p = bam_aux2Z(mmp);
    if (!p) { err = "MM is not of type Z"; return false; }

    uint32_t ml_len = 0;
    if (mlp) {
        if (mlp[0] != 'B' || mlp[1] != 'C') { err = "ML is not of type B:C"; return false; }
        ml_len = bam_auxB_len(mlp);
    }

    const int32_t lq = static_cast<int32_t>(seq.size());
    const bool rev = bam_is_rev(b);

    // Positions (SEQ coordinates) of a base, listed in ORIGINAL read orientation, i.e. the
    // order in which MM skip counts walk the read. Built lazily once per base.
    std::unordered_map<char, std::vector<int32_t>> occ_cache;
    auto occurrences = [&](char want) -> const std::vector<int32_t>& {
        auto it = occ_cache.find(want);
        if (it != occ_cache.end()) return it->second;
        std::vector<int32_t> v;
        for (int32_t k = 0; k < lq; ++k) {
            const int32_t i = rev ? lq - 1 - k : k;
            const char ob = rev ? complement(seq[i]) : seq[i];
            if (want == 'N' || ob == want) v.push_back(i);
        }
        return occ_cache.emplace(want, std::move(v)).first->second;
    };

    uint32_t ml_off = 0;                        // first ML index of the current entry
    std::vector<std::pair<int, uint32_t>> tgt;  // (query pos, ML index) of target calls

    while (*p) {
        // ---- entry header: <base><strand><codes>[?.] ----
        const char canon = *p++;
        if (*p != '+' && *p != '-') { err = "bad strand character in MM"; return false; }
        const char strand = *p++;

        std::vector<std::string> codes;
        if (std::isdigit(static_cast<unsigned char>(*p))) {  // ChEBI id: exactly one per entry
            const char* s = p;
            while (std::isdigit(static_cast<unsigned char>(*p))) ++p;
            codes.emplace_back(s, p);
        } else {                                              // one or more single-letter codes
            while (std::isalpha(static_cast<unsigned char>(*p))) codes.emplace_back(1, *p++);
        }
        if (codes.empty()) { err = "missing modification code in MM"; return false; }
        if (*p == '?' || *p == '.') ++p;  // optional mode flag

        int code_idx = -1;
        for (size_t c = 0; c < codes.size(); ++c)
            if (codes[c] == key.code_str) code_idx = static_cast<int>(c);
        const bool is_target = (strand == '+' && canon == key.canon && code_idx >= 0);

        // ---- skip counts (may be absent -> entry with zero calls, e.g. "C+m.;") ----
        const char want = (canon == 'N') ? 'N' : (strand == '+' ? canon : complement(canon));
        const std::vector<int32_t>& occ = occurrences(want);

        size_t idx = 0;
        uint32_t ncalls = 0;
        while (*p == ',') {
            ++p;
            char* end = nullptr;
            const long d = std::strtol(p, &end, 10);
            if (end == p || d < 0) { err = "bad skip count in MM"; return false; }
            p = end;
            // first call: skip d bases; later calls: skip d bases after the previous call
            idx += static_cast<size_t>(d) + (ncalls ? 1 : 0);
            if (idx >= occ.size()) {
                err = "MM entry " + std::string(1, canon) + strand + codes[0] + " refers to base " +
                      std::to_string(idx + 1) + " but read has only " + std::to_string(occ.size()) +
                      " '" + std::string(1, want) + "'";
                return false;
            }
            if (is_target)
                tgt.emplace_back(occ[idx], ml_off + ncalls * static_cast<uint32_t>(codes.size()) +
                                               static_cast<uint32_t>(code_idx));
            ++ncalls;
        }

        if (*p == ';') ++p;
        else if (*p) { err = "MM entry not terminated by ';'"; return false; }

        if (ncalls) any_calls = true;
        ml_off += ncalls * static_cast<uint32_t>(codes.size());  // ML values interleaved per call
    }

    if (ml_off > ml_len) {
        err = "ML has " + std::to_string(ml_len) + " values but MM needs " + std::to_string(ml_off);
        return false;
    }
    calls.reserve(tgt.size());
    for (const auto& t : tgt)
        calls.emplace_back(t.first, static_cast<int>(bam_auxB2i(mlp, t.second)));
    return true;
}

// --------------------------------------------------------------------------
// extract_mod_calls
// --------------------------------------------------------------------------
static PosProb extract_mod_calls(const bam1_t* b, const sam_hdr_t* hdr, const ModKey& key,
                                 faidx_t* fai, const std::string& label, ModStats& stats) {
    PosProb out;
    if (b->core.l_qseq <= 0) return out;  // no SEQ stored (e.g. secondary)

    const std::string seq = query_seq(b);
    std::vector<std::pair<int, int>> calls;  // (query pos, ML byte)
    bool any_mods = false;
    std::string err;
    if (!parse_mm_ml(b, seq, key, calls, any_mods, err)) {
        if (++stats.bad <= 20)  // don't flood stderr
            std::fprintf(stderr, "BADMOD\t%s\t%s\tflag=%d\tlen=%d\t%s\n", label.c_str(),
                         bam_get_qname(b), b->core.flag, b->core.l_qseq, err.c_str());
        return out;
    }
    ++stats.parsed;
    if (!any_mods) return out;  // Python: "if not mods: return {}"

    std::vector<int64_t> rp;
    query_ref_positions(b, rp);
    const bool rev = bam_is_rev(b);

    // Every target-base position starts at 0 (Python: None -> 0 afterwards)
    for (size_t i = 0; i < seq.size(); ++i) {
        const char base = rev ? complement(seq[i]) : seq[i];
        if (base == key.canon && rp[i] >= 0) out[rp[i] + 1] = 0.0;
    }
    for (const auto& c : calls) {
        if (c.first < 0 || static_cast<size_t>(c.first) >= rp.size()) continue;
        const int64_t r = rp[c.first];
        if (r < 0) continue;  // soft clip / insertion
        out[r + 1] = c.second / 255.0;
    }

    if (!fai || out.empty()) return out;

    // Keep only positions whose reference base (complemented for reverse reads) == canonical base.
    // One fetch over the aligned span instead of one fetch per position.
    const std::string chrom = contig_name(hdr, b);
    const int64_t beg0 = out.begin()->first - 1;
    const int64_t end0 = out.rbegin()->first - 1;
    hts_pos_t len = 0;
    char* ref = faidx_fetch_seq64(fai, chrom.c_str(), beg0, end0, &len);
    if (!ref) throw std::runtime_error("failed to fetch " + chrom + " from reference fasta");

    PosProb filtered;
    for (const auto& kv : out) {
        const int64_t idx = kv.first - 1 - beg0;
        if (idx < 0 || idx >= len) continue;
        char rb = ref[idx];  // case preserved, like pysam fetch (lowercase never matches)
        if (rev) rb = complement(rb);
        if (rb != key.canon) continue;
        filtered.emplace(kv.first, kv.second);
    }
    std::free(ref);
    return filtered;
}

// --------------------------------------------------------------------------
// get_matched_mod_data
// --------------------------------------------------------------------------
struct Matched {
    std::map<int64_t, std::vector<double>> probs;  // pos -> per-model prob (NaN == None)
    std::string chr;
    int n_common = 0;
};

static Matched get_matched_mod_data(const std::vector<PosProb>& per,
                                    const std::vector<std::string>& chrs) {
    Matched m;
    // Counter.most_common(1): highest count, ties -> first encountered
    std::vector<std::pair<std::string, int>> counts;
    for (const auto& c : chrs) {
        auto it = std::find_if(counts.begin(), counts.end(),
                               [&](const std::pair<std::string, int>& p) { return p.first == c; });
        if (it == counts.end()) counts.emplace_back(c, 1);
        else ++it->second;
    }
    int best = -1;
    for (const auto& p : counts)
        if (p.second > best) { best = p.second; m.chr = p.first; }
    m.n_common = best;

    const size_t n = per.size();
    for (size_t i = 0; i < n; ++i) {
        if (chrs[i] != m.chr) continue;
        for (const auto& kv : per[i]) {
            auto& v = m.probs[kv.first];
            if (v.empty()) v.assign(n, NaN);
            v[i] = kv.second;
        }
    }
    return m;
}

// --------------------------------------------------------------------------
// XGBoost ensemble model
// --------------------------------------------------------------------------
#ifdef WITH_XGBOOST
#define XGB_CHECK(call)                                                                   \
    do {                                                                                  \
        if ((call) != 0)                                                                  \
            throw std::runtime_error(std::string("XGBoost error: ") + XGBGetLastError()); \
    } while (0)

class EnsembleModel {
public:
    explicit EnsembleModel(const std::string& path) {
        XGB_CHECK(XGBoosterCreate(nullptr, 0, &h_));
        if (XGBoosterLoadModel(h_, path.c_str()) != 0) {
            std::string err = XGBGetLastError();
            XGBoosterFree(h_);
            h_ = nullptr;
            throw std::runtime_error("Cannot load XGBoost model '" + path + "': " + err +
                                     "\n(Joblib/pickle files cannot be read from C++; convert with convert_model.py)");
        }
        // Batches are tiny (one read), so OpenMP threads only add overhead
        XGB_CHECK(XGBoosterSetParam(h_, "nthread", "1"));
        bst_ulong nf = 0;
        XGB_CHECK(XGBoosterGetNumFeature(h_, &nf));
        nfeat_ = static_cast<size_t>(nf);
    }
    ~EnsembleModel() { if (h_) XGBoosterFree(h_); }
    EnsembleModel(const EnsembleModel&) = delete;
    EnsembleModel& operator=(const EnsembleModel&) = delete;

    size_t num_features() const { return nfeat_; }

    // X: row-major nrow x nfeat, NaN = missing. Returns P(class 1) == predict_proba[:,1]
    std::vector<double> predict(const std::vector<float>& X, size_t nrow) {
        std::vector<double> res;
        if (nrow == 0) return res;
        DMatrixHandle dm = nullptr;
        XGB_CHECK(XGDMatrixCreateFromMat(X.data(), nrow, nfeat_,
                                         std::numeric_limits<float>::quiet_NaN(), &dm));
        const char* cfg =
            "{\"type\": 0, \"training\": false, \"iteration_begin\": 0, "
            "\"iteration_end\": 0, \"strict_shape\": false}";
        const bst_ulong* shape = nullptr;
        bst_ulong dim = 0;
        const float* out = nullptr;
        if (XGBoosterPredictFromDMatrix(h_, dm, cfg, &shape, &dim, &out) != 0) {
            std::string err = XGBGetLastError();
            XGDMatrixFree(dm);
            throw std::runtime_error("XGBoost predict error: " + err);
        }
        res.resize(nrow);
        if (dim == 2 && shape[1] >= 2) {  // multi:softprob with 2 classes -> column 1
            const size_t ncls = shape[1];
            for (size_t i = 0; i < nrow; ++i) res[i] = out[i * ncls + 1];
        } else {                          // binary:logistic -> probability of class 1
            for (size_t i = 0; i < nrow; ++i) res[i] = out[i];
        }
        XGDMatrixFree(dm);
        return res;
    }

private:
    BoosterHandle h_ = nullptr;
    size_t nfeat_ = 0;
};
#else
class EnsembleModel {
public:
    explicit EnsembleModel(const std::string&) {
        throw std::runtime_error("This binary was built without XGBoost (-DWITH_XGBOOST); "
                                 "--method stack is unavailable.");
    }
    size_t num_features() const { return 0; }
    std::vector<double> predict(const std::vector<float>&, size_t) { return {}; }
};
#endif

static std::string exe_dir(const char* argv0) {
    std::error_code ec;
    fs::path p = fs::read_symlink("/proc/self/exe", ec);  // Linux
    if (ec) p = fs::absolute(argv0, ec);
    return p.parent_path().string();
}

static std::string resolve_model_path(const Options& o, const char* argv0) {
    auto check_not_joblib = [](const std::string& p) {
        if (fs::path(p).extension() == ".joblib")
            throw std::runtime_error(
                "'" + p + "' is a joblib pickle, which C++ cannot read.\n"
                "Convert it first:  python convert_model.py " + p +
                "\nand pass the resulting .json via --model_path");
    };
    if (!o.model_path.empty()) {
        check_not_joblib(o.model_path);
        return o.model_path;
    }
    const std::string dir = o.model_dir.empty() ? (fs::path(exe_dir(argv0)) / "models").string()
                                                : o.model_dir;
    const std::string stem = "XGBoost_model." + o.modification;
    for (const char* ext : {".json", ".ubj"}) {
        fs::path p = fs::path(dir) / (stem + ext);
        if (fs::exists(p)) return p.string();
    }
    fs::path jl = fs::path(dir) / (stem + ".joblib");
    if (fs::exists(jl)) check_not_joblib(jl.string());
    throw std::runtime_error("No model found: expected " + (fs::path(dir) / (stem + ".json")).string());
}

// --------------------------------------------------------------------------
// Aggregation
// --------------------------------------------------------------------------
enum class Method { STACK, MEAN, MEDIAN, MAX, MIN };

static Method parse_method(const std::string& m) {
    if (m == "stack") return Method::STACK;
    if (m == "mean") return Method::MEAN;
    if (m == "median") return Method::MEDIAN;
    if (m == "max") return Method::MAX;
    return Method::MIN;
}

using Calibration = std::unordered_map<int, std::vector<double>>;  // ML byte -> per-model value

static double agg_values(Method m, std::vector<double>& v) {
    switch (m) {
        case Method::MEAN: {
            double s = 0;
            for (double x : v) s += x;
            return s / v.size();
        }
        case Method::MEDIAN: {
            std::sort(v.begin(), v.end());
            const size_t n = v.size(), mid = n / 2;
            return (n % 2) ? v[mid] : (v[mid - 1] + v[mid]) / 2.0;
        }
        case Method::MAX: return *std::max_element(v.begin(), v.end());
        case Method::MIN: return *std::min_element(v.begin(), v.end());
        default: return NaN;
    }
}

static std::vector<double> calibrate_probs(const std::vector<double>& probs, const Calibration& cal) {
    std::vector<double> out(probs.size(), NaN);
    for (size_t i = 0; i < probs.size(); ++i) {
        if (std::isnan(probs[i])) continue;
        const int key = static_cast<int>(std::nearbyint(probs[i] * 255.0));
        auto it = cal.find(key);
        if (it == cal.end())
            throw std::runtime_error("calibration table has no row for ML value " + std::to_string(key));
        out[i] = it->second[i];
    }
    return out;
}

static std::map<int64_t, double> process_matched_mod_data(const Matched& m, Method method,
                                                          const Calibration& cal, int min_models,
                                                          EnsembleModel* ens) {
    std::map<int64_t, double> out;
    if (method != Method::STACK) {
        std::vector<double> lst;
        for (const auto& kv : m.probs) {
            std::vector<double> probs = cal.empty() ? kv.second : calibrate_probs(kv.second, cal);
            lst.clear();
            for (double x : probs) if (!std::isnan(x)) lst.push_back(x);
            if (static_cast<int>(lst.size()) < min_models || lst.empty()) continue;
            out[kv.first] = agg_values(method, lst);
        }
        return out;
    }
    // stack: one batched XGBoost call per read (calibration is not applied, as in the original)
    std::vector<int64_t> positions;
    std::vector<float> X;
    for (const auto& kv : m.probs) {
        int nvalid = 0;
        for (double x : kv.second) if (!std::isnan(x)) ++nvalid;
        if (nvalid < min_models) continue;
        positions.push_back(kv.first);
        for (double x : kv.second) X.push_back(static_cast<float>(x));
    }
    if (positions.empty()) return out;
    const std::vector<double> pred = ens->predict(X, positions.size());
    for (size_t i = 0; i < positions.size(); ++i) out[positions[i]] = pred[i];
    return out;
}

// --------------------------------------------------------------------------
// adjust_mod_tags: rewrite MM/ML of representative read with aggregated probs
// --------------------------------------------------------------------------
static bool adjust_mod_tags(bam1_t* b, const std::map<int64_t, double>& agg, const ModKey& key) {
    std::vector<int64_t> rp;
    query_ref_positions(b, rp);
    const std::string seq = query_seq(b);
    const bool rev = bam_is_rev(b);
    const int32_t lq = static_cast<int32_t>(seq.size());

    std::string mm;
    mm += key.canon;
    mm += '+';
    mm += key.code_str;
    mm += '?';
    std::vector<uint8_t> ml;
    long skip = 0;

    // iterate in original read orientation (MM/ML convention)
    for (int32_t k = 0; k < lq; ++k) {
        const int32_t i = rev ? lq - 1 - k : k;
        const char base = rev ? complement(seq[i]) : seq[i];
        if (base != key.canon) continue;
        const int64_t r = rp[i];
        if (r >= 0) {
            auto it = agg.find(r + 1);
            if (it != agg.end() && !std::isnan(it->second)) {
                double v = std::nearbyint(it->second * 255.0);  // round-half-even, like Python round()
                v = std::min(255.0, std::max(0.0, v));
                ml.push_back(static_cast<uint8_t>(v));
                mm += ',';
                mm += std::to_string(skip);
                skip = 0;
                continue;
            }
        }
        ++skip;
    }
    mm += ';';
    if (ml.empty()) return false;

    for (const char* tag : {"MM", "ML", "Mm", "Ml"}) {
        uint8_t* p = bam_aux_get(b, tag);
        if (p) bam_aux_del(b, p);
    }
    if (bam_aux_append(b, "MM", 'Z', static_cast<int>(mm.size() + 1),
                       reinterpret_cast<const uint8_t*>(mm.c_str())) < 0)
        throw std::runtime_error("failed to set MM tag");
    if (bam_aux_update_array(b, "ML", 'C', static_cast<uint32_t>(ml.size()), ml.data()) < 0)
        throw std::runtime_error("failed to set ML tag");
    // keep an existing MN tag (sequence length MM refers to) consistent with the new MM
    if (bam_aux_get(b, "MN") && bam_aux_update_int(b, "MN", b->core.l_qseq) < 0)
        throw std::runtime_error("failed to set MN tag");
    return true;
}

// --------------------------------------------------------------------------
// Writers
// --------------------------------------------------------------------------
class TSVWriter {
public:
    explicit TSVWriter(const std::string& path) {
        f_ = std::fopen(path.c_str(), "w");
        if (!f_) throw std::runtime_error("cannot open " + path);
        std::setvbuf(f_, nullptr, _IOFBF, 1 << 20);
        std::fputs("read_id\tcontig\tposition\tprobabilities\tconsensus\n", f_);
    }
    ~TSVWriter() { if (f_) std::fclose(f_); }

    void write_rows(const Matched& m, const std::map<int64_t, double>& cons, const std::string& read_id) {
        for (const auto& kv : m.probs) {
            std::fprintf(f_, "%s\t%s\t%lld\t", read_id.c_str(), m.chr.c_str(),
                         static_cast<long long>(kv.first));
            for (size_t j = 0; j < kv.second.size(); ++j) {
                if (j) std::fputc(',', f_);
                if (std::isnan(kv.second[j])) std::fputs("None", f_);
                else std::fprintf(f_, "%.3g", kv.second[j]);
            }
            auto it = cons.find(kv.first);
            if (it != cons.end()) std::fprintf(f_, "\t%.3g\n", it->second);
            else std::fputs("\tNone\n", f_);
        }
    }

private:
    FILE* f_ = nullptr;
};

class BAMWriter {
public:
    BAMWriter(const std::string& path, const sam_hdr_t* tmpl, const std::string& cmdline,
              htsThreadPool* tp) {
        hdr_ = sam_hdr_dup(tmpl);
        if (!hdr_) throw std::runtime_error("cannot duplicate BAM header");
        sam_hdr_add_pg(hdr_, "ModCon", "VN", "1.0", "CL", cmdline.c_str(), nullptr);
        fp_ = sam_open(path.c_str(), "wb");
        if (!fp_) throw std::runtime_error("cannot open " + path);
        if (tp && tp->pool) hts_set_opt(fp_, HTS_OPT_THREAD_POOL, tp);
        if (sam_hdr_write(fp_, hdr_) < 0) throw std::runtime_error("cannot write header to " + path);
    }
    ~BAMWriter() {
        if (fp_) sam_close(fp_);
        if (hdr_) sam_hdr_destroy(hdr_);
    }
    const sam_hdr_t* header() const { return hdr_; }
    void write_read(const bam1_t* b) {
        if (sam_write1(fp_, hdr_, b) < 0) throw std::runtime_error("failed writing BAM record");
    }

private:
    samFile* fp_ = nullptr;
    sam_hdr_t* hdr_ = nullptr;
};

// --------------------------------------------------------------------------
// Misc
// --------------------------------------------------------------------------
static std::vector<std::string> split_tab(const std::string& s) {
    std::vector<std::string> out;
    std::string cur;
    std::istringstream ss(s);
    while (std::getline(ss, cur, '\t')) out.push_back(cur);
    return out;
}

static Calibration load_calibration(const std::string& path, size_t nbams) {
    Calibration cal;
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open calibration file " + path);
    std::string line;
    if (!std::getline(in, line)) throw std::runtime_error("empty calibration file");
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (split_tab(line).size() - 1 != nbams)
        throw std::runtime_error("Calibration file must have exactly one column per input bam "
                                 "(plus the key column), in the same order as the bams.");
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        auto f = split_tab(line);
        if (f.size() != nbams + 1) throw std::runtime_error("bad calibration line: " + line);
        const int key = static_cast<int>(std::nearbyint(std::stod(f[0])));
        std::vector<double> vals;
        for (size_t i = 1; i < f.size(); ++i) vals.push_back(std::stod(f[i]));
        cal[key] = std::move(vals);
    }
    return cal;
}

static double minutes_since(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() / 60.0;
}

static int run_model_selftest(const Options& o, const char* argv0) {
    EnsembleModel model(resolve_model_path(o, argv0));
    std::ifstream in(o.model_selftest);
    if (!in) throw std::runtime_error("cannot open " + o.model_selftest);
    std::vector<float> X;
    std::vector<double> expected;
    std::string line;
    const size_t nf = model.num_features();
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        auto f = split_tab(line);
        if (f.size() != nf + 1) throw std::runtime_error("selftest row has wrong number of columns");
        for (size_t i = 0; i < nf; ++i)
            X.push_back(f[i] == "nan" ? std::numeric_limits<float>::quiet_NaN() : std::stof(f[i]));
        expected.push_back(std::stod(f[nf]));
    }
    auto pred = model.predict(X, expected.size());
    double maxd = 0;
    for (size_t i = 0; i < pred.size(); ++i) maxd = std::max(maxd, std::fabs(pred[i] - expected[i]));
    std::printf("selftest: %zu rows, max |C++ - Python| = %.3g -> %s\n", pred.size(), maxd,
                maxd < 1e-5 ? "PASS" : "FAIL");
    return maxd < 1e-5 ? 0 : 2;
}

// --------------------------------------------------------------------------
// main
// --------------------------------------------------------------------------
int main(int argc, char** argv) {
    try {
        const auto t0 = std::chrono::steady_clock::now();
        std::string cmdline;
        for (int i = 0; i < argc; ++i) { if (i) cmdline += ' '; cmdline += argv[i]; }

        Options opt = parse_args(argc, argv);
        if (!opt.model_selftest.empty()) return run_model_selftest(opt, argv[0]);

        const ModKey key = get_mod_key(opt.modification);
        const Method method = parse_method(opt.method);
        const bool write_tsv = opt.output_type == "tsv" || opt.output_type == "both";
        const bool write_bam = opt.output_type == "bam" || opt.output_type == "both";

        // ---- input validation ----
        const size_t n = opt.bams.size();
        if (n < 2) throw std::runtime_error("Must provide at least two modbam files as positional args.");
        for (const auto& b : opt.bams)
            if (b.size() < 4 || b.compare(b.size() - 4, 4, ".bam") != 0)
                throw std::runtime_error("Positional args must be paths to .bam files: " + b);

        // ---- representative BAM (source of the read records written to the output BAM) ----
        size_t rep_idx;
        if (opt.rep_index >= 0) {
            // explicitly requested by the user -> must be valid, no silent fallback
            rep_idx = static_cast<size_t>(opt.rep_index);
            if (rep_idx >= n)
                throw std::runtime_error("--rep-index " + std::to_string(rep_idx) + " is out of range: " +
                                         std::to_string(n) + " BAMs given (valid: 0.." +
                                         std::to_string(n - 1) + ")");
        } else {
            // default behaviour: pseU -> 1, everything else -> 0
            rep_idx = (opt.modification == "pseU") ? 1 : 0;
            if (rep_idx >= n) {
                std::fprintf(stderr, "WARNING: representative index %zu >= number of bams; using 0\n", rep_idx);
                rep_idx = 0;
            }
        }
        if (write_bam)
            std::printf("Representative reads for BAM output taken from input #%zu: %s\n",
                        rep_idx, opt.bams[rep_idx].c_str());

        // ---- model ----
        std::unique_ptr<EnsembleModel> model;
        if (method == Method::STACK) {
            const std::string mp = resolve_model_path(opt, argv[0]);
            model = std::make_unique<EnsembleModel>(mp);
            std::printf("Loaded model %s (%zu features)\n", mp.c_str(), model->num_features());
            if (model->num_features() != n)
                throw std::runtime_error(
                    "Stack mode must provide bams for all models for that modification: model expects " +
                    std::to_string(model->num_features()) + " bams, got " + std::to_string(n) + ".");
        }

        // ---- calibration ----
        Calibration cal;
        if (!opt.calibrate.empty()) {
            cal = load_calibration(opt.calibrate, n);
            if (method == Method::STACK)
                std::fprintf(stderr, "NOTE: --calibrate is ignored with --method stack (as in the original).\n");
        }

        // ---- reference ----
        faidx_t* fai = fai_load(opt.fasta.c_str());
        if (!fai) throw std::runtime_error("cannot load/index fasta " + opt.fasta);

        // ---- threads ----
        htsThreadPool tp = {nullptr, 0};
        if (opt.threads > 1) {
            tp.pool = hts_tpool_init(opt.threads);
            if (!tp.pool) throw std::runtime_error("cannot create thread pool");
        }

        // ---- open inputs ----
        std::vector<samFile*> in(n, nullptr);
        std::vector<sam_hdr_t*> hdrs(n, nullptr);
        std::vector<bam1_t*> cur(n, nullptr);
        std::vector<std::string> last_name(n);
        std::vector<bool> alive(n, false);
        std::vector<ModStats> modstats(n);
        for (size_t i = 0; i < n; ++i) {
            in[i] = sam_open(opt.bams[i].c_str(), "r");
            if (!in[i]) throw std::runtime_error("cannot open " + opt.bams[i]);
            if (tp.pool) hts_set_opt(in[i], HTS_OPT_THREAD_POOL, &tp);
            hdrs[i] = sam_hdr_read(in[i]);
            if (!hdrs[i]) throw std::runtime_error("cannot read header of " + opt.bams[i]);
            cur[i] = bam_init1();
            if (!cur[i]) throw std::runtime_error("out of memory");
        }

        // ---- outputs ----
        std::unique_ptr<TSVWriter> tsv;
        std::unique_ptr<BAMWriter> bamw;
        if (write_tsv) tsv = std::make_unique<TSVWriter>(opt.output + ".tsv");
        if (write_bam) bamw = std::make_unique<BAMWriter>(opt.output + ".bam", hdrs[0], cmdline, &tp);

        auto advance = [&](size_t i) -> bool {
            while (true) {
                const int r = sam_read1(in[i], hdrs[i], cur[i]);
                if (r == -1) return false;
                if (r < -1) throw std::runtime_error("error reading " + opt.bams[i]);
                if (!opt.include_secondary && (cur[i]->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)))
                    continue;
                const char* q = bam_get_qname(cur[i]);
                if (!last_name[i].empty() && std::strcmp(q, last_name[i].c_str()) < 0)
                    throw std::runtime_error(opt.bams[i] + " is not sorted lexicographically by read name ('" +
                                             std::string(q) + "' after '" + last_name[i] +
                                             "'). Sort with: samtools sort -N");
                last_name[i] = q;
                return true;
            }
        };

        for (size_t i = 0; i < n; ++i) alive[i] = advance(i);
        auto all_alive = [&] { return std::all_of(alive.begin(), alive.end(), [](bool b) { return b; }); };

        long long matched_reads = 0, written_reads = 0;
        std::vector<PosProb> per(n);
        std::vector<std::string> chrs(n);

        // ---- k-way merge ----
        while (all_alive()) {
            std::string min_name = bam_get_qname(cur[0]);
            bool same = true;
            for (size_t i = 1; i < n; ++i) {
                const char* q = bam_get_qname(cur[i]);
                const int c = std::strcmp(q, min_name.c_str());
                if (c != 0) same = false;
                if (c < 0) min_name = q;
            }

            if (!same) {
                // advance BAM(s) sitting on the lexicographically smallest read id
                for (size_t i = 0; i < n; ++i)
                    if (min_name == bam_get_qname(cur[i])) alive[i] = advance(i);
                continue;
            }

            // all BAMs at the same read id
            const std::string& read_id = min_name;
            ++matched_reads;
            if (matched_reads % 1000 == 0)
                std::printf("Processed matched reads: %lld in %.3f minutes.\n", matched_reads, minutes_since(t0));

            for (size_t i = 0; i < n; ++i) {
                per[i] = extract_mod_calls(cur[i], hdrs[i], key, fai, opt.bams[i], modstats[i]);
                chrs[i] = contig_name(hdrs[i], cur[i]);
            }
            Matched m = get_matched_mod_data(per, chrs);

            if (m.n_common >= opt.min_models) {
                auto agg = process_matched_mod_data(m, method, cal, opt.min_models, model.get());

                if (write_bam) {
                    bam1_t* rep = cur[rep_idx];
                    if (adjust_mod_tags(rep, agg, key)) {
                        if (rep_idx != 0) {  // remap tids to the output (bam #0) header
                            auto remap = [&](int32_t t) -> int32_t {
                                if (t < 0) return t;
                                const char* nm = sam_hdr_tid2name(hdrs[rep_idx], t);
                                const int nt = sam_hdr_name2tid(const_cast<sam_hdr_t*>(bamw->header()), nm);
                                if (nt < 0) throw std::runtime_error(std::string("contig ") + nm +
                                                                     " missing from output header");
                                return nt;
                            };
                            rep->core.tid = remap(rep->core.tid);
                            rep->core.mtid = remap(rep->core.mtid);
                        }
                        bamw->write_read(rep);
                        ++written_reads;
                    }
                }
                if (write_tsv) tsv->write_rows(m, agg, read_id);
            }

            for (size_t i = 0; i < n; ++i) alive[i] = advance(i);
        }

        // ---- MM/ML parsing summary ----
        for (size_t i = 0; i < n; ++i)
            std::fprintf(stderr, "MM/ML parsing %s: %lld ok, %lld malformed (treated as unmeasured)\n",
                         opt.bams[i].c_str(), modstats[i].parsed, modstats[i].bad);

        // ---- cleanup ----
        tsv.reset();
        bamw.reset();
        for (size_t i = 0; i < n; ++i) {
            bam_destroy1(cur[i]);
            sam_hdr_destroy(hdrs[i]);
            sam_close(in[i]);
        }
        fai_destroy(fai);
        if (tp.pool) hts_tpool_destroy(tp.pool);

        std::printf("Done in %.3f minutes. Matched reads across all BAMs: %lld. BAM records written: %lld\n",
                    minutes_since(t0), matched_reads, written_reads);
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "ERROR: %s\n", e.what());
        return 1;
    }
}
