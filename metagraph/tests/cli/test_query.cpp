#include <atomic>
#include <fstream>
#include <iterator>
#include <map>
#include <memory>
#include <mutex>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include <unordered_set>

#include <json/json.h>
#include <omp.h>
#include <sdsl/int_vector.hpp>
#include "gtest/gtest.h"

#include "../annotation/coordinate_test_graph.hpp"

#include "cli/align.hpp"
#include "cli/config/config.hpp"
#include "cli/query.hpp"
#include "graph/alignment/dbg_aligner.hpp"
#include "graph/annotated_dbg.hpp"
#include "common/threads/threading.hpp"
#include "common/vector.hpp"
#include "common/utils/file_utils.hpp"
#include "common/utils/template_utils.hpp"


namespace mtg::cli {
void split_contigs_for_rebalancing(size_t k,
                                   size_t kmers_per_seq,
                                   std::vector<std::pair<std::string, std::vector<uint64_t>>> *contigs);
} // namespace mtg::cli

namespace {

using namespace mtg;

TEST(collapse_coord_ranges, empty) {
    std::vector<SmallVector<uint64_t>> tuples = {};

    EXPECT_EQ(std::vector<std::string>(),
              cli::collapse_coord_ranges(tuples));
}

TEST(collapse_coord_ranges, single) {
    std::vector<SmallVector<uint64_t>> tuples = { { 1, 3, 5 } };

    EXPECT_EQ(std::vector<std::string>({ "0-1", "0-3", "0-5" }),
              cli::collapse_coord_ranges(tuples));
}

TEST(collapse_coord_ranges, standard) {
    std::vector<SmallVector<uint64_t>> tuples = { { 1, 2, 3 },
                                                  { 2, 3, 4 } };

    EXPECT_EQ(std::vector<std::string>({ "0-1-2", "0-2-3", "0-3-4" }),
              cli::collapse_coord_ranges(tuples));

    // test longer
    std::vector<SmallVector<uint64_t>> longer = { { 1, 2, 3 },
                                                  { 2, 3, 4 },
                                                  { 3, 4, 5 },
                                                  { 4, 5, 6 } };

    EXPECT_EQ(std::vector<std::string>({ "0-1-4", "0-2-5", "0-3-6" }),
              cli::collapse_coord_ranges(longer));
}

TEST(collapse_coord_ranges, staggered) {
    std::vector<SmallVector<uint64_t>> tuples = { { 1, 2, 3 },
                                                  { 3, 4, 5 } };

    EXPECT_EQ(std::vector<std::string>({ "0-1", "0-2-3", "0-3-4", "1-5" }),
              cli::collapse_coord_ranges(tuples));
}

TEST(collapse_coord_ranges, disjoint) {
    std::vector<SmallVector<uint64_t>> tuples = { { 1, 2, 3 },
                                                  { 5, 6, 7 } };

    EXPECT_EQ(std::vector<std::string>({ "0-1", "0-2", "0-3", "1-5", "1-6", "1-7" }),
              cli::collapse_coord_ranges(tuples));

    std::vector<SmallVector<uint64_t>> longer = { { 1, 2, 3 },
                                                  { 5, 6, 7 },
                                                  { 6, 7, 8 },
                                                  { 7, 8, 9 } };

    EXPECT_EQ(std::vector<std::string>({ "0-1", "0-2", "0-3", "1-5-7", "1-6-8", "1-7-9" }),
              cli::collapse_coord_ranges(longer));
}


void expect_contig_string_set_eq(
        const std::vector<std::pair<std::string, std::vector<uint64_t>>> &contigs,
        std::initializer_list<std::string> expected) {
    auto contig_strings = utils::get_firsts<std::vector<std::string>>(contigs);
    EXPECT_EQ(std::unordered_set<std::string>(expected.begin(), expected.end()),
              std::unordered_set<std::string>(contig_strings.begin(), contig_strings.end()));
    for (const auto &[_, path] : contigs) {
        EXPECT_TRUE(path.empty());
    }
}

TEST(split_contigs_for_rebalancing, no_split_when_path_fits) {
    std::vector<std::pair<std::string, std::vector<uint64_t>>> contigs = {
        { "abcdefgh", {} } // for k=4, path size is 5
    };

    cli::split_contigs_for_rebalancing(4, 5, &contigs);

    ASSERT_EQ(1u, contigs.size());
    expect_contig_string_set_eq(contigs, { "abcdefgh" });
}

TEST(split_contigs_for_rebalancing, splits_and_appends_extra_segments) {
    std::vector<std::pair<std::string, std::vector<uint64_t>>> contigs = {
        { "abcdefghijklmnop", {} },
        { "qrstuvwxyz", {} }
    };

    cli::split_contigs_for_rebalancing(4, 5, &contigs);

    ASSERT_EQ(5u, contigs.size());
    expect_contig_string_set_eq(contigs, { "abcdefgh", "qrstuvwx", "fghijklm", "klmnop", "vwxyz" });
}

TEST(split_contigs_for_rebalancing, split_when_exceeds_by_one_node) {
    std::vector<std::pair<std::string, std::vector<uint64_t>>> contigs = {
        { "abcdefghi", {} } // k=4, path size = 6 (> max_path_size=5 by one)
    };

    cli::split_contigs_for_rebalancing(4, 5, &contigs);

    ASSERT_EQ(2u, contigs.size());
    expect_contig_string_set_eq(contigs, { "abcdefgh", "fghi" });
}

TEST(split_contigs_for_rebalancing, k_equals_one_has_no_overlap) {
    std::vector<std::pair<std::string, std::vector<uint64_t>>> contigs = {
        { "abcdefghijk", {} }
    };

    cli::split_contigs_for_rebalancing(1, 4, &contigs);

    ASSERT_EQ(3u, contigs.size());
    expect_contig_string_set_eq(contigs, { "abcd", "efgh", "ijk" });
}

TEST(split_contigs_for_rebalancing, exact_multiple_of_chunk_steps) {
    std::vector<std::pair<std::string, std::vector<uint64_t>>> contigs = {
        { "abcdefghijklmnopq", {} } // k=3, path size=15, max_path_size=5
    };

    cli::split_contigs_for_rebalancing(3, 5, &contigs);

    ASSERT_EQ(3u, contigs.size());
    expect_contig_string_set_eq(contigs, { "abcdefg", "fghijkl", "klmnopq" });
}


sdsl::bit_vector make_bv(std::initializer_list<uint8_t> bits) {
    sdsl::bit_vector bv(bits.size());
    size_t i = 0;
    for (uint8_t b : bits) bv[i++] = b;
    return bv;
}

TEST(encode_presence_mask, all_zeros) {
    EXPECT_EQ("o8", graph::encode_presence_mask(make_bv({0,0,0,0,0,0,0,0})));
}

TEST(encode_presence_mask, all_ones) {
    EXPECT_EQ("x8", graph::encode_presence_mask(make_bv({1,1,1,1,1,1,1,1})));
}

TEST(encode_presence_mask, leading_run) {
    EXPECT_EQ("x3o2x2o1", graph::encode_presence_mask(make_bv({1,1,1,0,0,1,1,0})));
}

TEST(encode_presence_mask, leading_gap) {
    EXPECT_EQ("o3x5", graph::encode_presence_mask(make_bv({0,0,0,1,1,1,1,1})));
}

TEST(encode_presence_mask, single_bits_alternating) {
    EXPECT_EQ("x1o1x1o1x1o1x1o1", graph::encode_presence_mask(make_bv({1,0,1,0,1,0,1,0})));
}

TEST(encode_presence_mask, single_bit_at_each_end) {
    EXPECT_EQ("x1o6x1", graph::encode_presence_mask(make_bv({1,0,0,0,0,0,0,1})));
}

TEST(encode_presence_mask, empty) {
    EXPECT_EQ("", graph::encode_presence_mask(sdsl::bit_vector(0)));
}

// a query config as `metagraph query --query-mode <mode>` parses it (the swap path kept)
std::unique_ptr<cli::Config> query_config(const std::string &mode) {
    const auto swap = utils::get_swap_path();
    std::vector<std::string> args { "metagraph", "query", "-i", "graph.dbg", "-a",
                                    "annotation.annodbg", "--query-mode", mode, "query.fa" };
    std::vector<char*> argv;
    for (std::string &a : args) {
        argv.push_back(a.data());
    }
    argv.push_back(nullptr);
    auto config = std::make_unique<cli::Config>(static_cast<int>(args.size()), argv.data());
    utils::set_swap_path(swap);
    return config;
}

std::string compact_json(const Json::Value &value) {
    Json::StreamWriterBuilder builder;
    builder["indentation"] = "";
    return Json::writeString(builder, value);
}

// A /search whose client is gone: query_fasta with a stop starts no record once the stop
// answered true (asked before each record's work, and on the batched path before each batch
// and each of its records), lets the records running finish, notes how many it started and
// throws SearchStopped. A stop that never fires, or none, answers as before.

// the results of |fasta| by record (the server's callback, keeping each), with |stop| (null:
// none) and |aligner| (null: no alignment); |callbacks| counts the results handed over
std::map<size_t, cli::SeqSearchResult>
search_with_stop(const std::string &fasta, const cli::Config &config,
                 const graph::AnnotatedDBG &index, cli::SearchStop *stop,
                 std::atomic<size_t> *callbacks,
                 const graph::align::DBGAlignerConfig *aligner = nullptr) {
    std::mutex mutex;
    std::map<size_t, cli::SeqSearchResult> results;
    cli::query_fasta(fasta, [&](const cli::SeqSearchResult &result) {
        callbacks->fetch_add(1);
        std::lock_guard<std::mutex> lock(mutex);
        const size_t id = result.get_sequence().id;
        results.emplace(id, result);
    }, config, index, aligner, stop);
    return results;
}

// the threads' count of the process, restored when it leaves the scope (also when an
// ASSERT_* returns early from the test)
struct NumThreadsRestore {
    const unsigned int threads = get_num_threads();
    ~NumThreadsRestore() { set_num_threads(threads); }
};

TEST(SearchStop, NoRecordStartsOnceStopped) {
    std::mt19937 rng(29);
    auto random_sequence = [&](size_t length) {
        std::string s(length, 'A');
        for (char &c : s) {
            c = "ACGT"[rng() % 4];
        }
        return s;
    };
    const size_t k = 7;
    std::vector<test::CoordinateRecord> records;
    for (size_t i = 0; i < 12; ++i) {
        records.push_back({ random_sequence(40 + rng() % 30), "column_" + std::to_string(i % 4),
                            "record_" + std::to_string(i) });
    }
    const size_t num_records = 40;
    utils::TempFile fasta;
    for (size_t q = 0; q < num_records; ++q) {
        fasta.ofstream() << ">q" << q << "\n" << records[q % 12].sequence
                         << records[(q + 5) % 12].sequence << "\n";
    }
    fasta.ofstream().close();
    // the records as the server counts them for its log line
    std::ifstream in(fasta.name());
    const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    ASSERT_EQ(num_records, cli::count_query_records(text, false));
    ASSERT_EQ(2 * num_records, cli::count_query_records(text, true));

    const NumThreadsRestore restore_threads;
    // the sequential path (a record mapping; query_coords) and the batched one (no record
    // mapping, a mode other than coords): one batch, its records queried after its graph
    struct Case {
        bool record_mapping;
        std::string mode;
        unsigned long long batch;
    };
    for (const Case &c : { Case { true, "coords", 0 }, Case { true, "signature", 0 },
                           Case { false, "matches", 100'000'000 },
                           Case { false, "signature", 100'000'000 } }) {
        auto index = test::coordinate_test_graph(k, records, false, false, c.record_mapping);
        auto config = query_config(c.mode);
        config->discovery_fraction = 0;
        config->num_top_labels = 1000;
        config->query_batch_size = c.batch;
        for (unsigned int t : { 1u, 4u }) {
            SCOPED_TRACE(::testing::Message() << c.mode << " record_mapping " << c.record_mapping
                         << " batch " << c.batch << " threads " << t);
            set_num_threads(t);
            std::atomic<size_t> callbacks { 0 };
            const auto base = search_with_stop(fasta.name(), *config, *index, nullptr,
                                               &callbacks);
            ASSERT_EQ(num_records, base.size());
            ASSERT_EQ(num_records, callbacks.load());

            // a stop that never fires: every record, as without one
            std::atomic<size_t> asked { 0 };
            cli::SearchStop never([&]() -> const char * {
                asked.fetch_add(1);
                return nullptr;
            });
            callbacks = 0;
            const auto all = search_with_stop(fasta.name(), *config, *index, &never,
                                              &callbacks);
            ASSERT_EQ(num_records, all.size());
            EXPECT_EQ(num_records, callbacks.load());
            for (const auto &[id, result] : base) {
                EXPECT_EQ(compact_json(result.to_json(false, k)),
                          compact_json(all.at(id).to_json(false, k))) << id;
            }
            EXPECT_FALSE(never.stopped());
            EXPECT_EQ(num_records, never.records_started());
            // the pair's search began (one call of query_fasta is one pair's search)
            EXPECT_EQ(1u, never.pairs_started());
            // asked once per record (and on the batched path once per batch read and started)
            EXPECT_EQ(num_records + (c.batch ? 2 : 0), asked.load());

            // a stop that fires at its |n|-th question, from the first to past the last
            for (size_t n : { size_t(1), size_t(2), size_t(6), size_t(num_records) }) {
                SCOPED_TRACE(::testing::Message() << "stop at question " << n);
                std::atomic<size_t> questions { 0 };
                cli::SearchStop stop([&]() -> const char * {
                    return questions.fetch_add(1) + 1 >= n ? "the test's" : nullptr;
                });
                callbacks = 0;
                std::map<size_t, cli::SeqSearchResult> got;
                EXPECT_THROW(got = search_with_stop(fasta.name(), *config, *index, &stop,
                                                    &callbacks),
                             cli::SearchStopped);
                EXPECT_TRUE(stop.stopped());
                EXPECT_STREQ("the test's", stop.reason());
                // the predicate is not asked again once it answered true
                const size_t asked_then = questions.load();
                EXPECT_TRUE(stop());
                EXPECT_EQ(asked_then, questions.load());
                // no record started after the stop: those started (each handed over) are fewer
                // than all, and at most the questions answered false
                const size_t started = stop.records_started();
                EXPECT_EQ(started, callbacks.load());
                EXPECT_LT(started, num_records);
                EXPECT_LE(started, n - 1);
                // the pair counts as started once one of its records did, not before
                EXPECT_EQ(started ? 1u : 0u, stop.pairs_started());
                if (t == 1) {
                    // one thread: the records start in order, each after one question (the
                    // batched path asks twice before its batch's records: when it reads the
                    // batch and before its query graph)
                    const size_t before = c.batch ? 2 : 0;
                    EXPECT_EQ(n - 1 > before ? n - 1 - before : 0, started);
                }
            }
        }
    }
}

// a stop that would fire only after every record has started is never asked again by
// query_fasta: the record is answered, nothing thrown (the server's next pair would see it)
TEST(SearchStop, AStopAfterTheLastRecordStopsNothing) {
    const size_t k = 7;
    std::vector<test::CoordinateRecord> records { { "ACGTTGCATTGACCGTAGGCTTAACGGT", "c", "r" } };
    auto index = test::coordinate_test_graph(k, records);
    utils::TempFile fasta;
    fasta.ofstream() << ">q\n" << records[0].sequence << "\n";
    fasta.ofstream().close();
    auto config = query_config("coords");
    config->discovery_fraction = 0;
    std::atomic<size_t> callbacks { 0 };
    std::atomic<size_t> questions { 0 };
    cli::SearchStop stop([&]() -> const char * {
        return questions.fetch_add(1) >= 1 ? "the test's" : nullptr;
    });
    const auto results = search_with_stop(fasta.name(), *config, *index, &stop, &callbacks);
    ASSERT_EQ(1u, results.size());
    EXPECT_EQ(1u, questions.load());
    EXPECT_FALSE(stop.stopped());
    EXPECT_EQ(1u, stop.records_started());
    EXPECT_EQ(1u, stop.pairs_started());
    // a later question (the server's next pair) fires; this call is over
    EXPECT_TRUE(stop());
}

// the batched path with alignments on the full graph and one batch or several: each alignment
// asks the stop first and the batch asks again before its query graph, so a stop during a
// batch's alignments makes neither the alignments left nor its query graph; the batches are
// read one at a time, each asked for. The records started are those whose query on their
// batch's query graph began
TEST(SearchStop, TheBatchedPathStopsInItsAlignmentsAndBetweenBatches) {
    std::mt19937 rng(31);
    auto random_sequence = [&](size_t length) {
        std::string s(length, 'A');
        for (char &c : s) {
            c = "ACGT"[rng() % 4];
        }
        return s;
    };
    const size_t k = 7;
    std::vector<test::CoordinateRecord> records;
    for (size_t i = 0; i < 12; ++i) {
        records.push_back({ random_sequence(40 + rng() % 30), "column_" + std::to_string(i % 4),
                            "record_" + std::to_string(i) });
    }
    const size_t num_records = 24;
    std::vector<size_t> lengths;
    utils::TempFile fasta;
    for (size_t q = 0; q < num_records; ++q) {
        // a substitution, so that the alignment is not the exact match
        std::string sequence = records[q % 12].sequence + records[(q + 5) % 12].sequence;
        sequence[sequence.size() / 2] = sequence[sequence.size() / 2] == 'A' ? 'C' : 'A';
        fasta.ofstream() << ">q" << q << "\n" << sequence << "\n";
        lengths.push_back(sequence.size());
    }
    fasta.ofstream().close();
    // no record mapping and a mode other than coords: the batched path
    auto index = test::coordinate_test_graph(k, records, false, false, false);
    auto config = query_config("signature");
    config->discovery_fraction = 0;
    config->num_top_labels = 1000;
    const auto aligner = std::make_unique<graph::align::DBGAlignerConfig>(
            cli::initialize_aligner_config(*config, index->get_graph()));

    const NumThreadsRestore restore_threads;
    for (unsigned long long batch : { 100'000'000ull, 250ull }) {
        config->query_batch_size = batch;
        // the batches as batched_query_fasta reads them: records while the bytes read are
        // within the batch size
        size_t batches = 0;
        for (size_t q = 0; q < num_records; ++batches) {
            for (size_t bytes = 0; q < num_records && bytes <= batch; ++q) {
                bytes += lengths[q];
            }
        }
        if (batch > 1000) {
            ASSERT_EQ(1u, batches);
        } else {
            // two or three records a batch
            ASSERT_LE(num_records / 3, batches);
            ASSERT_GE(num_records / 2, batches);
        }
        for (unsigned int t : { 1u, 4u }) {
            SCOPED_TRACE(::testing::Message() << "batch " << batch << " threads " << t);
            set_num_threads(t);
            std::atomic<size_t> callbacks { 0 };
            const auto base = search_with_stop(fasta.name(), *config, *index, nullptr,
                                               &callbacks, aligner.get());
            ASSERT_EQ(num_records, base.size());
            for (const auto &[id, result] : base) {
                ASSERT_TRUE(result.get_alignment()) << id;
            }

            // a stop that never fires: every record and its alignment, as without one; asked
            // when each batch is read, before each alignment, before each query graph and
            // before each record's query
            std::atomic<size_t> asked { 0 };
            cli::SearchStop never([&]() -> const char * {
                asked.fetch_add(1);
                return nullptr;
            });
            callbacks = 0;
            const auto all = search_with_stop(fasta.name(), *config, *index, &never,
                                              &callbacks, aligner.get());
            ASSERT_EQ(num_records, all.size());
            for (const auto &[id, result] : base) {
                EXPECT_EQ(compact_json(result.to_json(false, k)),
                          compact_json(all.at(id).to_json(false, k))) << id;
                ASSERT_TRUE(all.at(id).get_alignment()) << id;
                EXPECT_EQ(result.get_alignment()->cigar, all.at(id).get_alignment()->cigar)
                        << id;
                EXPECT_EQ(result.get_alignment()->score, all.at(id).get_alignment()->score)
                        << id;
            }
            EXPECT_FALSE(never.stopped());
            EXPECT_EQ(num_records, never.records_started());
            EXPECT_EQ(1u, never.pairs_started());
            EXPECT_EQ(2 * batches + 2 * num_records, asked.load());

            // a stop that fires at its |n|-th question
            std::vector<size_t> ns { 1, 2, 3, 2 * batches + 2 * num_records };
            if (batches == 1) {
                // one batch: question 1 reads it, 2 to num_records + 1 are its alignments,
                // num_records + 2 its query graph, then its records' queries. A stop anywhere
                // up to its first record starts none
                ns = { 2, 1 + num_records / 2, num_records + 1, num_records + 2,
                       num_records + 3 };
            }
            for (size_t n : ns) {
                SCOPED_TRACE(::testing::Message() << "stop at question " << n);
                std::atomic<size_t> questions { 0 };
                cli::SearchStop stop([&]() -> const char * {
                    return questions.fetch_add(1) + 1 >= n ? "the test's" : nullptr;
                });
                callbacks = 0;
                std::map<size_t, cli::SeqSearchResult> got;
                EXPECT_THROW(got = search_with_stop(fasta.name(), *config, *index, &stop,
                                                    &callbacks, aligner.get()),
                             cli::SearchStopped);
                EXPECT_TRUE(stop.stopped());
                const size_t started = stop.records_started();
                EXPECT_EQ(started, callbacks.load());
                EXPECT_LT(started, num_records);
                EXPECT_LE(started, n - 1);
                // aligned or a query graph built, but no record's query started: not begun
                EXPECT_EQ(started ? 1u : 0u, stop.pairs_started());
                if (batches == 1 || n == 1) {
                    EXPECT_EQ(0u, started);
                }
            }
        }
    }
}

// The batched path: an exception raised by a batch task's own code — here the stop's predicate,
// asked before the batch's query graph — is kept and rethrown once the parallel region has
// ended, and no further batch starts after it: none is read, and a batch's task that begins
// after it does nothing. The predicate throws at its first question from a task's own code: at
// nesting level 1, after the batch's alignments asked at level 2 (a throw inside those nested
// loops would end the process, as before this path kept its tasks' exceptions)
TEST(SearchStop, TheBatchedPathEndsAtATasksError) {
    std::mt19937 rng(37);
    auto random_sequence = [&](size_t length) {
        std::string s(length, 'A');
        for (char &c : s) {
            c = "ACGT"[rng() % 4];
        }
        return s;
    };
    const size_t k = 7;
    std::vector<test::CoordinateRecord> records;
    for (size_t i = 0; i < 12; ++i) {
        records.push_back({ random_sequence(40 + rng() % 30), "column_" + std::to_string(i % 4),
                            "record_" + std::to_string(i) });
    }
    const size_t num_records = 24;
    utils::TempFile fasta;
    for (size_t q = 0; q < num_records; ++q) {
        fasta.ofstream() << ">q" << q << "\n" << records[q % 12].sequence
                         << records[(q + 5) % 12].sequence << "\n";
    }
    fasta.ofstream().close();
    // no record mapping and a mode other than coords: the batched path, two or three records a
    // batch, one batch's task at a time (parallel_each 1)
    auto index = test::coordinate_test_graph(k, records, false, false, false);
    auto config = query_config("signature");
    config->discovery_fraction = 0;
    config->num_top_labels = 1000;
    config->query_batch_size = 250;
    config->parallel_each = 1;
    const auto aligner = std::make_unique<graph::align::DBGAlignerConfig>(
            cli::initialize_aligner_config(*config, index->get_graph()));

    const NumThreadsRestore restore_threads;
    for (unsigned int t : { 1u, 4u }) {
        SCOPED_TRACE(::testing::Message() << "threads " << t);
        set_num_threads(t);
        std::atomic<bool> aligned { false };
        std::atomic<bool> thrown { false };
        std::atomic<size_t> asked_after { 0 };
        cli::SearchStop stop([&]() -> const char * {
            if (thrown.load()) {
                asked_after.fetch_add(1);
                return nullptr;
            }
            if (omp_get_level() > 1) {
                aligned = true;  // a question from the batch's alignments
                return nullptr;
            }
            if (aligned.load()) {
                // the first question of a task's own code: before its query graph
                thrown = true;
                throw std::runtime_error("the test's error");
            }
            return nullptr;  // a batch read
        });
        std::atomic<size_t> callbacks { 0 };
        try {
            search_with_stop(fasta.name(), *config, *index, &stop, &callbacks, aligner.get());
            ADD_FAILURE() << "nothing thrown";
        } catch (const cli::SearchStopped &) {
            ADD_FAILURE() << "SearchStopped thrown, not the task's error";
        } catch (const std::runtime_error &e) {
            EXPECT_STREQ("the test's error", e.what());
        }
        EXPECT_TRUE(thrown.load());
        // no batch's records were queried, and nothing was asked after the error: no further
        // batch was read, aligned or built a query graph
        EXPECT_EQ(0u, callbacks.load());
        EXPECT_EQ(0u, asked_after.load());
        EXPECT_FALSE(stop.stopped());
        EXPECT_EQ(0u, stop.records_started());
        EXPECT_EQ(0u, stop.pairs_started());
    }
}

} // namespace
