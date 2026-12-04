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
 * Workers check before each graph pair, batch, batch alignment, query graph, and record.
 * Once a check observes cancellation, the worker skips that work. Records already running finish.
 * The first cancellation reason is shared and must stay valid for the lifetime of this object.
 * Progress counts pairs that started a record and the most records started by any pair.
 */
class SearchStop {
  public:
    explicit SearchStop(std::function<const char *()> predicate)
          : predicate_(std::move(predicate)) {}
    SearchStop(const SearchStop &) = delete;
    SearchStop& operator=(const SearchStop &) = delete;

    // Return whether to stop, polling the predicate at most once per call.
    bool operator()() {
        if (stopped())
            return true;
        const char *reason = predicate_ ? predicate_() : nullptr;
        if (!reason)
            return stopped();  // another thread may have stopped it meanwhile
        const char *none = nullptr;
        reason_.compare_exchange_strong(none, reason, std::memory_order_acq_rel);
        return true;
    }
    // Read the recorded decision without polling.
    bool stopped() const { return reason_.load(std::memory_order_acquire) != nullptr; }
    const char* reason() const { return reason_.load(std::memory_order_acquire); }

    void note_records_started(size_t records) {
        size_t most = records_started_.load(std::memory_order_relaxed);
        while (records > most && !records_started_.compare_exchange_weak(
                    most, records, std::memory_order_relaxed)) {}
    }
    size_t records_started() const { return records_started_.load(std::memory_order_relaxed); }
    void note_pair_started() { pairs_started_.fetch_add(1, std::memory_order_relaxed); }
    size_t pairs_started() const { return pairs_started_.load(std::memory_order_relaxed); }

  private:
    std::function<const char *()> predicate_;
    std::atomic<const char *> reason_ { nullptr };
    std::atomic<size_t> records_started_ { 0 };
    std::atomic<size_t> pairs_started_ { 0 };
};

// Raised after the query workers finish so the server can discard partial results.
class SearchStopped : public std::runtime_error {
  public:
    SearchStopped() : std::runtime_error("the /search stopped: its client is gone") {}
};

// Count input records, including reverse complements when requested.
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
 * @param stop          optional cancellation state shared by the request workers
 * @throws SearchStopped if cancellation was observed, even if a worker also failed.
 *                       Progress is recorded before throwing.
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
