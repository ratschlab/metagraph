#ifndef __QUERY_GRAPH_HPP__
#define __QUERY_GRAPH_HPP__

#include <atomic>
#include <cstdlib>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include <utility>
#include <variant>
#include <optional>

#include <json/json.h>
#include <sdsl/int_vector.hpp>

#include "common/vector.hpp"
#include "graph/alignment/alignment.hpp"
#include "graph/annotated_dbg.hpp"

namespace mtg {

namespace seq_io {
    class FastaParser;
}

namespace graph {
    class AnnotatedDBG;
    namespace align {
        struct DBGAlignerConfig;
    }
}


namespace cli {

class Config;

using StringGenerator = std::function<void(std::function<void(const std::string &)>)>;


/**
 * Given a vector of kmer label matched coordinates, collapse continuous ranges of coordinates
 * to start-end tuples.
 *
 * @param coords    the vector of tuples as stored in a SeqSearchResult
 *                  originally returned from AnnotatedDBG::get_kmer_coordinates
 * @return vector of 'begin-end' range string representations
 */
std::vector<std::string>
collapse_coord_ranges(const std::vector<SmallVector<uint64_t>> &tuples);

// The same ranges for the coordinates per query position that |coords| stands for
std::vector<std::string>
collapse_coord_ranges(const graph::PositionCoords &coords);

/**
 * Format the runs of one nonzero k-mer count as '<i>=<v>' for a run of one position
 * and '<i>-<j>=<v>' otherwise, in order of position (runs of zeros are left out).
 */
std::vector<std::string> count_run_strings(const graph::CountRuns &counts);


// Simple struct to wrap a query sequence
struct QuerySequence {
    size_t id;            // Sequence ID
    std::string name;     // Sequence name
    std::string sequence; // Sequence string representation
};

// Simple struct to wrap alignment results for a query sequence
struct Alignment {
    graph::align::DBGAlignerConfig::score_t score;
    graph::align::DBGAlignerConfig::score_t max_score;
    std::string cigar;
    bool orientation;
};


/**
 * Search result for an individual sequence. Stores the search result in one of several possible
 * vector types (kmer counts, label counts, quantiles, coordinates, signatures) represented
 * as a typesafe union std::variant.
 *
 * Note that this is an intermediate storage class and does not (1) store the actual sequence
 * nor (2) perform any of the search itself.
 */
class SeqSearchResult {
  public:
    typedef std::string Label;
    typedef std::vector<Label> LabelVec;
    typedef std::vector<std::pair<Label, size_t>> LabelCountVec;
    typedef std::vector<std::tuple<Label, size_t, graph::PresenceRuns>> LabelSigVec;
    typedef std::vector<std::tuple<Label, size_t, graph::CountRuns>> LabelCountAbundancesVec;
    // (label, num_kmer_matches, kmer_coordinates, num_kmers_in_target). The last
    // element is 0 when no CoordToHeader mapping is loaded (the label refers to
    // a whole annotation column rather than a single indexed sequence).
    typedef std::vector<std::tuple<Label, size_t, graph::PositionCoords, size_t>> LabelCountCoordsVec;

    typedef std::variant<LabelVec,
                         LabelCountVec,
                         LabelSigVec,
                         LabelCountAbundancesVec,
                         LabelCountCoordsVec> result_type;

    // JSON Field Keys
    static constexpr auto SEQ_DESCRIPTION_JSON_FIELD = "seq_description";
    static constexpr auto LABEL_SAMPLE_FIELD = "sample";
    static constexpr auto KMER_COUNT_FIELD = "kmer_count";
    static constexpr auto KMER_COORDINATE_FIELD = "kmer_coords";
    static constexpr auto KMERS_IN_TARGET_FIELD = "kmers_in_target";
    static constexpr auto SIGNATURE_FIELD = "signature";
    static constexpr auto KMER_ABUNDANCE_FIELD = "kmer_abundances";
    static constexpr auto SCORE_JSON_FIELD = "score";
    static constexpr auto MAX_SCORE_JSON_FIELD = "max_score";
    static constexpr auto SEQUENCE_JSON_FIELD = "sequence";
    static constexpr auto ALIGNMENT_JSON_FIELD = "alignments";
    static constexpr auto CIGAR_JSON_FIELD = "cigar";
    static constexpr auto ORIENTATION_JSON_FIELD = "orientation";

    /**
     * Construct an instance of SeqSearchResult by providing QuerySequence instance describing
     * sequence and result from that query on an annotated DBG. Will move both into this instance.
     *
     * @param sequence rvalue reference to QuerySequence
     * @param result rvalue reference to result_type
     * @param alignment alignment to graph (how the query was transformed)
     */
    SeqSearchResult(QuerySequence&& sequence,
                    result_type&& result,
                    std::optional<Alignment>&& alignment = {},
                    std::optional<graph::SearchCut> cut = {})
          : sequence_(std::move(sequence)),
            alignment_(std::move(alignment)),
            cut_(cut), result_(std::move(result)) {}

    /** Const reference getters */
    const QuerySequence& get_sequence() const { return sequence_; }
    const std::optional<Alignment>& get_alignment() const { return alignment_; }
    std::optional<Alignment>& get_alignment() { return alignment_; }
    const result_type& get_result() const { return result_; }

    /**
     * Returns a Json object representing the individual query result for the
     * represented sequence.
     *
     * @param verbose_output    do not collapse continuous ranges of coords (or counts)
     * @param k                 k-mer length for kmer presence mask scoring
     * @return  Json::Value instance representing sequence result
     */
    Json::Value to_json(bool verbose_output, size_t k) const;

    /**
     * Returns a string representing the individual query result for the represented sequence.
     * Follows the format '<seq_name>\t<label>:<info>\t<label>:<info>\t ...'
     *
     * Done this way to allow for some output related config (as opposed to ostream override)
     *
     * @param delimiter             the delimiter between labels for that sequence
     * @param suppress_unlabeled    do not print seq_name if sequence is unlabeled
     * @param verbose_output        do not collapse continuous ranges of coords or counts
     * @param k                     k-mer length for kmer presence mask scoring
     */
    std::string to_string(std::string delimiter,
                          bool suppress_unlabeled,
                          bool verbose_output,
                          size_t k) const;

  private:
    QuerySequence sequence_;             // query sequence this result represents
    std::optional<Alignment> alignment_; // optional wrapper for alignment struct
    std::optional<graph::SearchCut> cut_;
    result_type result_;                 // result vector of labels and additional info
};


/**
 * The stop of a /search: its client gone (the server's predicate, which answers the reason the
 * work stops, or null while it goes on; with the result cache, never). Asked before each record's
 * work starts (query_fasta's tasks), before each batch is read, each of its alignments, its query
 * graph and each of its records (batched_query_fasta) and before each pair's search (the
 * server's fan-out). Once the predicate answered a reason it answers true without asking again:
 * no further record, batch or pair starts. A record already running finishes; a batch or pair
 * running skips the records it has not started, and a batch still aligning skips its
 * alignments left and its query graph. Thread-safe. It keeps the first reason, and how far the
 * request got, for the log: the most records any one pair started, and the pairs whose search
 * began (one of their records started).
 */
class SearchStop {
  public:
    explicit SearchStop(std::function<const char *()> predicate)
          : predicate_(std::move(predicate)) {}
    SearchStop(const SearchStop &) = delete;
    SearchStop& operator=(const SearchStop &) = delete;

    // whether the work stops now: asks the predicate until it answered a reason once
    bool operator()() {
        if (stopped())
            return true;
        const char *reason = predicate_ ? predicate_() : nullptr;
        if (!reason)
            return stopped();  // another thread may have stopped it meanwhile
        // the first reason answered (two threads may ask at once)
        const char *none = nullptr;
        reason_.compare_exchange_strong(none, reason, std::memory_order_acq_rel);
        return true;
    }
    // whether it answered true (no call of the predicate)
    bool stopped() const { return reason_.load(std::memory_order_acquire) != nullptr; }
    // the reason the predicate answered first (null while not stopped)
    const char* reason() const { return reason_.load(std::memory_order_acquire); }

    // a pair's search started |records| of its records (the most of any pair is kept)
    void note_records_started(size_t records) {
        size_t most = records_started_.load(std::memory_order_relaxed);
        while (records > most && !records_started_.compare_exchange_weak(
                    most, records, std::memory_order_relaxed)) {}
    }
    size_t records_started() const { return records_started_.load(std::memory_order_relaxed); }
    // a pair's search began: one of its records started (query_fasta notes it, once its
    // records are done)
    void note_pair_started() { pairs_started_.fetch_add(1, std::memory_order_relaxed); }
    size_t pairs_started() const { return pairs_started_.load(std::memory_order_relaxed); }

  private:
    std::function<const char *()> predicate_;
    std::atomic<const char *> reason_ { nullptr };
    std::atomic<size_t> records_started_ { 0 };
    std::atomic<size_t> pairs_started_ { 0 };
};

// A /search stopped by its SearchStop: thrown once the records already running have finished,
// whatever else they raised; the server writes nothing (its client is gone)
class SearchStopped : public std::runtime_error {
  public:
    SearchStopped() : std::runtime_error("the /search stopped: its client is gone") {}
};

// The records of the FASTA text |fasta| as query_fasta reads them (with |forward_and_reverse|
// each record and its reverse complement): a stopped /search's log line states them
size_t count_query_records(const std::string &fasta, bool forward_and_reverse);


enum QueryMode {
    LABELS = 0,
    MATCHES,
    COUNTS_SUM,
    COUNTS,
    COORDS,
    SIGNATURE
};

/**
 * Query sequences from a FASTA file.
 *
 * Provide a callback which receives a reference to a SeqSearchResult instance which the
 * callback function should use as desired (typically generate a string/JSON output).
 *
 * @param file_path     path to FASTA file
 * @param callback      callback function
 * @param config        config object
 * @param anno_graph    annotated de Bruijn graph
 * @param aligner_config alignment config
 * @param stop          a /search's stop (null: none, the CLI's): asked before each record's
 *                      work starts (and, on the batched path, before each batch, each
 *                      alignment and each query graph); once it answered true no further record
 *                      starts, the records running finish, the records this call started are
 *                      noted in it (on the batched path, those whose query on their batch's
 *                      query graph began) and, if any did, the pair's search as begun, and
 *                      SearchStopped is thrown, whatever else the records raised
 *
 * @return the number of base pairs (characters) in query file
 */
size_t query_fasta(const std::string &file_path,
                   const std::function<void(const SeqSearchResult &)> &callback,
                   const Config &config,
                   const graph::AnnotatedDBG &anno_graph,
                   const graph::align::DBGAlignerConfig *aligner_config,
                   SearchStop *stop = nullptr);

int query_graph(Config *config);

} // namespace cli
} // namespace mtg

#endif // __QUERY_GRAPH_HPP__
