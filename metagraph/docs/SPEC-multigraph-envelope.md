# Multi-graph answers: the envelope, the search cuts, deadlines, the request registry and the selectors

Release 10, Phase 1 of the multi-graph plan (ratschlab/metagraph-suite `docs/PLAN-multigraph-implementation.md`,
section 1 is the contract; items E1 to E4, E9, E10, E12, E18, E20). This document states the engine's shapes and
rules. The samples in `metagraph/tests/data/multigraph_contract/` are their reference instances: every sample is
`{route, status, note, request?, body}`, the body as a client receives it. Where this text and a sample differ,
this text wins and the sample is a bug.

A server is in multi-graph mode when it is started with a graph list (csv); a name of the list may hold several
(graph, annotation) PAIRS. A single-graph server answers every route as before this document, except the additive
`/search` cut (section 3), the new request fields (sections 4 and 5) and, with a cap set, the busy refusal (section
1.1, E19).

## 1. The envelope (resolve, traverse, pattern, and the capabilities routes)

On a multi-graph server `/resolve`, `/traverse` and `/pattern` answer HTTP 200 with the envelope, also for a named
graph (one entry). Its members, listed here in reading order (a JSON object: the order of its members, of an entry's
and of `deadline`'s carries no meaning; the server writes every object's members in byte order of their names, as
all its answers, and the samples list them in this reading order):

| Member | Type | Meaning |
| --- | --- | --- |
| `envelope_version` | 1 | this document's version of the envelope |
| `route` | string | `/resolve`, `/traverse`, `/pattern` |
| `pattern_contract_version` | string | `/pattern` only, as before |
| `graphs` | [string] | the selected names, in byte order |
| `answered`, `refused` | int | entries by outcome; `answered + refused` = number of entries = selected pairs |
| `not_reached` | [pair] | the pairs never started (section 4), `{graph, pair_id}` (section 1.2) |
| `unfinished` | [pair] | the pairs started and cut at the work cutoff (section 4) |
| `request_id` | string or null | the client's `request_id` (resolve, pattern) or `attempt_id` (traverse); null if none |
| `server_instance` | string | this server process (the attempt ledger's value) |
| `deadline` | object | `{not_after_ms, finish_by_ms, effective_deadline_at, cutoff_at}`; nulls where not given or not applicable |
| `usage` | object | `/traverse` only, for a ledger-managed request (one with `attempt_id`): the attempt's usage, the object a single-graph traverse states at its top level |
| `answers` | [entry] | one entry per selected pair, in the index's pair order (names in byte order, each name's pairs in list order, a pair listed twice under a name once) |
| `timing`, `work` | object | the request's (`work.memory_bytes`: the answered pairs' accounts summed); `timing.elapsed_ms` is always present, an entry's own `timing` follows its request's `output.timing` |

An entry is either the pair's single-graph answer with the tags merged in, or a refusal:
- answered: `{graph, pair_id, index_fp, outcome: "answered", ...the single-graph answer}`.
  On `/traverse` the single-graph answer's `usage` moves to the envelope (it is the attempt's, and the attempt is
  the request's). The entry's `index_fp` equals the identity inside the answer (`capabilities.index_fp`).
- refused: `{graph, pair_id, index_fp, outcome: "refused", refusal: {http_status, error,
  code?, reason?, usage?, max_memory_mb?}}`: what the pair alone would have been answered, or a `not_reached` /
  `unfinished` outcome (section 4). `code` where the refusal has one: the pair's own (a `/pattern` refusal's, a
  `/resolve` pair's `resolve_answer_too_large`), `not_reached` or `unfinished` (section 4), `index_changed` for a pair
  whose files changed on disk since the server started, refused an `in_ram` load (section 10, sample 44).
  `max_memory_mb` is a `/resolve` pair's 400 `resolve_answer_too_large` (its answer priced past
  `--resolve-max-discover-memory-mb`, `SPEC-labeled-traversal-core.md` §4.6; train 4, T4-L1): that pair is refused,
  the others answered.

The capabilities routes (`GET /traverse/capabilities`, `GET /pattern/capabilities`) answer without a pair
selection with the envelope over every pair (up to `max_graphs_without_selection`): `envelope_version`, `route`,
`graphs`, `answered`, `refused`, `server_instance`, `answers` (each entry the pair's capabilities block, tagged).
With a pair selection (section 6) they answer a one-entry envelope. Beyond the cap a probe without `?graph=` is
refused in section 6's words (train 8's).

### 1.1 `/traverse` (E10)

The envelope wraps HTTP 200 answers only. Every other answer of `/traverse` stays HTTP-level and unwrapped,
exactly as before, because the service's attempt ledger reads those statuses:
- 409: a repeated `attempt_id` that is running, retained, held or tombstoned (`{error, attempt}`; also an
  `attempt_id` equal to a running or retained `request_id`, section 5, `attempt` then being that request's entry with
  `attempt_id` and `state` `running` or `finished`), and an expired `not_after_ms` (`{error, state: "expired", ...}`);
- 503 with `usage` when the attempt reaches its bound;
- 400 with `usage` for a managed request (without `usage` for an unmanaged one);
- 503 `busy` (E19, below), without `usage`.
429 exists only on `POST /traverse/cancel` (an unknown id that could not be tombstoned); that route and
`GET /traverse/attempt/{attempt_id}` are unchanged and never wrapped.

**Busy (E19).** `/traverse`, `/resolve` and `/pattern` each take an optional cap on the requests the server runs at
once (`--traverse-max-concurrent`, `--resolve-max-concurrent`, `--pattern-max-concurrent`; none by default;
`SPEC-labeled-traversal-core.md` §10.3, "Handler capacity", states what a cap counts and the threads it keeps for
the light routes). A request of a route at its cap is answered HTTP 503 with `Retry-After: 1` and the body
`{"error": <message>, "code": "busy", "server_instance": <this process>}`: no `usage`, no envelope, on a
single-graph server too. Its `server_instance` lets a ledger that sent `expect_server_instance` see a restarted
process at once, as its 409 `instance_mismatch` would tell it, rather than once a slot is free. It is refused when
its handler starts, after the 503 of a single index still loading and before its body is parsed: before every 400
and 409 and before its `attempt_id` or `request_id` is registered (section 5), so nothing of it ran, nothing of it
is held, and a re-send (the same id included) after `Retry-After` is admitted as a first copy would be. It says
nothing about other copies of its id: like the loading 503 it is no ground of the release rule; a ledger re-sends,
or releases on that rule's grounds. This is the shape a client already retries for a loading index (503,
`Retry-After`, no `usage`), told apart by its `code`. 429 stays reserved for the cancel (a 429 releases nothing).
During a shutdown a request the cap would refuse is not answered (its connection is closed, as for a client gone).
`/search` has no cap.

A `/traverse` request runs on exactly one pair (until the graph-less traverse of a later release): a name with
several pairs, or several pairs, is refused with the candidates (section 6).

### 1.2 The pair's identity: `pair_id` (train 8)

Every response names a configured pair by `graph` (its name) and `pair_id`, never by a path: the envelope's entries,
`not_reached` and `unfinished`, `/search` rows and cuts (section 3), the request registry (section 5), selection
`candidates` (section 6), `GET /capabilities` (`graph_summary.pairs`, the examples of `headers_unique` and
`labels_disjoint`; sections 8 and 9) and every text a client receives (refusals and errors, a file changed on disk,
a failed load, a `/search` temporary file that cannot be written, section 3). `pair_id` is master's n1 id (`src/common/configured_pair_id.hpp`; `docs/DESIGN-pair-identity.md`
section 3.2): `n1-` and a lowercase UUIDv5 in the namespace `d3565c73-e7e9-5bca-b6a9-64cb5c4c9f93`, its name the
graph list's name, graph path and annotation path as the list spells them, each written as its UTF-8 byte length,
`:` and its bytes (an absent one `-1:`), nothing normalized. For example the line
`refseq,/graphs/a.dbg,/annotations/a.annodbg` has the id `n1-0c8ac32d-6ec3-5dc6-85c0-6993b9c02020`. It is a
configured identity, not a content one (`index_fp` is that): a pair listed under two names has two ids, and a path
spelled another way gives another id. A single-graph server states `pair_id: null` where it tags its pair (a
`/search` cut, `pair_summary`, the registry, the certificates' examples). `GET /capabilities` states
`multigraph.pair_id: "n1"` (section 8), so a client knows the form before it reads an answer. Paths stay valid
selectors, and `pair_id` is one too (section 6); no response echoes a path a request sent. One exception, master's
form: a single-graph server's `GET /stats` keeps `graph.filename` and `annotation.filename`, the basenames of its
two files (no directory).

Log lines keep the paths, for the operator. At start-up a multi-graph server logs each pair's binding once, in the
answers' pair order: `[Server] Pair <name> <pair_id>: graph '<graph path>', annotation '<annotation path>'`. Before
train 8 the tags were the configured paths, `graph_path` and `annotation_path`, which no response states now.

## 2. Labels absent from a pair (E9)

On a multi-graph server a request that names labels a pair does not hold is answered by that pair, not refused:
- `/resolve` `labels`: the absent ones are dropped and listed in the entry's `unknown_labels`;
- `/traverse` seed labels: listed in that seed result's `unknown_labels` and in its `dropped_labels`
  (`{label, reason: "not_in_graph"}`); a seed whose labels are all absent gets no walk, outcome
  `walks: "labels_not_in_graph"`;
- `/traverse` `strategy.labels.extra`: listed in the entry's `unknown_labels`.
A single-graph server keeps the 400 "Label not found in the annotation".

## 3. `/search` (E1)

The answer keeps its upstream shape (a list of `{seq_description, results, ...}`). Added:
- multi-graph server: every row carries `graph` and `pair_id` (section 1.2); the rows of one query sequence
  come in the index's pair order (not in the order the pairs finish);
- every server: each query sequence's object has `cuts`, one entry per pair searched (empty pairs included) in pair
  order: `{graph, pair_id, index_fp, matched, returned, complete, nth_score, tied, tied_returned}`; on a
  single-graph server one entry with null pair tags (`graph` and `pair_id` null). The members master's server
  states (`graph`, `pair_id`, `index_fp`, `matched`, `returned`, `complete`, `nth_score`, `tied`, `tied_returned`)
  are byte-compatible with it; the others are this server's.
  - `matched` (train 8, master's member): the number of labels above the request's thresholds before the
    `top_labels` cut (an integer); `returned` equals it where nothing was cut (`complete` true);
  - `returned`: rows of this pair; `complete`: every match above the request's thresholds was returned (no cut):
    then `nth_score` null and `tied`, `tied_returned` 0; `complete: true` with nothing returned means nothing
    matched, and N = 0 with matches states `returned 0, complete false, nth_score null, tied 0`;
  - otherwise `nth_score` is the score of the N-th returned row, `tied` the number of matching labels with that
    score (returned or not), `tied_returned` how many of them were returned;
  - on COUNTS annotations also `nth_median` and `tied_same_median` (the labels with the N-th score and median).
    The median is read only where the N-th score is shared: a cut with `tied` 1 states `nth_median` null (and
    `tied_same_median` 1).
  - a unit refused alone (the request's `partial_refusal`, the answer budget below) states `refused`, its rows
    absent; an answered entry has no `refused` member.
- `kmers_in_target` (since MetaGraph master #634, 2026-05-17; single-graph and multi-graph servers alike): on the
  rows of a coordinate query (`query_coords`: the rows that carry `kmer_coords`) of a pair that has a `.seqs`
  (CoordToHeader) record mapping, a non-negative integer, the target record's k-mer count (its length − k + 1,
  `CoordToHeader::num_kmers_in_sequence`), so that `kmer_count / kmers_in_target` is the fraction of the target
  the query's k-mers cover. It is omitted where the label is a whole column (a pair without a `.seqs`, or a
  server started with `--no-coord-mapping`: its `kmer_coords` are positions in the column), and never stated on
  signature or counts rows. Sample 25: one pair with a `.seqs` and one without, on one multi-graph server.
- The order before every engine-local cut (C5): score descending; then, on counts annotations only, the median
  abundance descending; then label ascending (byte order). The median is the LOWER median of the label's
  abundances over the query's k-mer positions where the label is present (abundance at least 1, zeros excluded),
  each position once: sorted ascending, the element at index floor((n - 1) / 2); it is read only for the rows
  it orders (those sharing a score). A counts annotation is an integer matrix that is not a coordinate matrix
  (row_diff_int_brwt, int_row_diff_disk, the integer CSC forms). On coordinate and binary annotations ties are
  ordered by label.
- The result cache key includes the selected names (with their pairs), so a pair listed under two names never
  returns rows tagged with the other name.
- **A client gone** (lane T7-P2): once the client has closed, reset or half-closed its connection, or the server
  shuts down, a `/search` starts no further record, batch or pair (each asks before it starts: on the batched path
  also each alignment and each batch's query graph; a record in progress finishes), writes nothing and closes the
  connection, as on `/traverse`, `/resolve` and `/pattern`. A request whose work has all started (every record on
  every pair) is not stopped: it is answered as before (to a gone client, a write that fails). With `--cache-size`
  above 0 a client gone stops nothing: the request computes to its end and offers its answer to the cache, so that a
  retry is a hit while the cache retains it (an identical request already waiting for it shares the answer; an answer
  larger than `--cache-size`, or than the room the entries still being delivered leave, is delivered and not retained,
  logged `BYPASS`, and a retained one can be evicted; an identical request that attaches to one still computing
  logs `[Server] Request <id>: cache WAIT for an identical request still computing` before it waits); only a
  shutdown stops it, and the identical requests waiting for it (written nothing either). The server logs
  `[Server] Request <id>: <client gone|shutdown>, /search stopped: <r> of <n> records started, <p> of <P> pairs
  started; no response written` (the reason the stop answered first; <r>: the most records one pair started, on the
  batched path the records whose query on their batch's query graph began; <n>: the request's records, with
  `--fwd-and-reverse` each record and its reverse complement; <P>: the pairs selected, 1 on a single-graph server;
  <p>: those of which at least one record started, as master counts them since #772). A request that waited for a
  stopped one logs `[Server] Request <id>: shutdown, /search stopped while waiting for request <producer>; no
  response written` instead (<producer>: the stopped request's id, whose line has the counts). No capability states
  it: a client that is there, and has not half-closed, gets the same answer.
- `GET /column_labels` (H3), which tags nothing with a name, lists each distinct pair once, at its first place in
  the answers' order (the names in byte order, each name's pairs in the list's order), its labels in column
  order (section 8).
- The CLI's `metagraph query --query-mode labels` (every label above the thresholds, no counts, no cut) keeps the
  annotation's column order, not the C5 order; `/search` has no such mode, so it is not reachable over HTTP.
- The CLI's `metagraph query --json` (train 8, as master's CLI): each record states its `cuts` as a single-graph
  server's `/search` states them (one entry, `graph`, `pair_id` and `index_fp` null, `matched` included), in every
  mode but labels, which takes no cut and states none.
- `/search` takes `graphs` only (no `pairs`; it has no re-ask): `pairs` is refused 400 `pairs_unsupported` on every
  server, single-graph included, before any cached answer is looked up. On a single-graph server the field used to
  be ignored (a request it refused for `graphs` keeps that refusal). `pair_id` is no `/search` selector either: as
  every field `/search` does not read (master's parser), a top-level `pair_id` is ignored and the request searches
  every pair of its `graphs`. A client tells the pairs apart by each row's and each cut's `pair_id`.
- `/search` writes a request's sequences to a file in the server's temporary directory (`--disk-swap`, else the
  system's) before it searches them. A file that cannot be made or written (the directory missing, full or out of
  inodes) fails the request 400 `{"error": "search: the request's sequences could not be written to the server's
  temporary directory (the server's log names the directory and the reason)"}` on every server, the file's path and
  the reason in the log only (fix round 1 of train 8; before, the 400 stated the file's path, `Error: temp file
  <path> creation failed`, and a write that failed was not noticed).
- On a multi-graph server an empty `graphs` (`[]`) selects no pair: it is refused 400 `pair_not_found` (section 6),
  before any cached answer is looked up and before any pair is searched (train 4; it was answered 200 with the
  body `null`, nothing searched). A `graphs` that is not a list is still read as no field, and an unknown name
  is refused first (`graph_unknown`).
- **The answer budget** (lane T5b-Y4, owner decision 2026-11-13; per unit with `partial_refusal` since lane
  T7-P1, owner decision 2026-11-14, `DESIGN-search-partial-refusal.md`). `--search-max-answer-memory-mb` (4,096
  MiB by default, an integer in [0, 1048576], 0 = no bound; the CLI's `metagraph query` has none) bounds what one
  `POST /search` holds, in every mode (plain, `abundance_sum`, `with_signature`, `query_counts`, `query_coords`,
  with or without `align`). A **unit** is one FASTA record of the body on one pair (on a single-graph server, on
  its one pair). Three kinds of charge, each bounded by the flag, are made BEFORE what they price is built:
  - the values of each unit: its rows' per-position values (signature runs, count runs, coordinates) charged
    before each of their buffers grows (a column-label search's store as the scratch it allocates: from one
    million labels on a hash table, charged at each of its allocations before it is made, a doubling with its
    old buckets beside the new ones and a node of its overflow list included *(GPT final review of trains 5a–7,
    M1: label ids colliding in its hash grew it past its reserve before it was charged, 1.75 MiB held and 2.6 MiB
    at its doubling under a bound of 1 MiB)*; a doubling's old buckets, once freed, are used again by the
    unit's later charges, its values and its rows' handover, so that the unit holds the most it held at once
    *(the Opus review of cf77380a0, MA-1: they stayed charged beside those, and a unit whose table never
    reached the bound was refused, 2,800 rows under a bound of 3 MiB)*; the table its keys are in stays charged
    until the unit ends), and its rows (labels, entries, its name and sequence) as its result is handed over. A
    unit's values are freed once its object is built: no unit's values wait for the pair's other records;
  - the object check of each unit: its own JSON object (its rows, the pair tags, its cut, and the most building
    one of its rows holds beside it) priced alone against the bound, before it is built;
  - the answer of the request: each unit's object (or a refused unit's entry) before it is built, beside them
    the most one object of a pair held while it was built and measured, then the answer's text at its exact
    length, beside it the transport's copy (or gzip's and its state) and, with `--cache-size` above 0, the
    cache's copy, before the text is written. The text is the one written without a budget, byte for byte.

  A model of the deployed build's heap (as `/resolve`'s answer account, `SPEC-labeled-traversal-core.md`
  §4.6), never a measurement, so a request near the bound may be refused where it would have fit. Not charged:
  the rows decoded before the top-N cut, the index (mmap pages or an `in_ram` load) and the body (its own cap).

  `partial_refusal` (a JSON boolean, false when absent; any other value, a number, a string or `null`, is
  refused 400 `{"error":"partial_refusal should be a boolean (true or false)"}` before any work; part of the
  result cache's key) decides how a unit past the bound is reported:
  - **With it**, a unit whose values or own object would pass the bound is **refused alone**. Its rows are
    absent, and its entry in its record's `cuts` states `returned` 0, `complete` false, `nth_score` null, `tied`
    and `tied_returned` 0 (and, where the pair's cut states them, `nth_median` null and `tied_same_median` 0),
    `matched` the count its search computed, and

    ```json
    "refused": {"account": "values", "code": "search_answer_too_large", "max_memory_mb": 4096}
    ```

    `account` is `"values"` (its values passed the bound while it was searched or as its rows were handed over)
    or `"answer"` (its own object was priced past the bound before it was built); with `"answer"` also
    `priced_mb`, that object's price in MiB rounded up (a function of the unit alone; when what measuring that
    price holds, the open coordinate ranges of a `query_coords` row, alone passes the bound, the price is not
    measured and `priced_mb` states that scratch, a lower bound). Every other unit's rows (a contiguous run in
    `results`, in pair order) and entry are the bytes of the answer without a budget, and so are the record's
    other members (`seq_description`, and with `align` the first pair's alignment members, which a refused unit
    keeps). The status is 200, also when every unit is refused. A refused entry never
    means "nothing matched": the caller did not get that unit's rows, and the same request is refused in the
    same units again. Retry the record alone on that pair with fewer `top_labels`, a larger
    `discovery_fraction` or no per-position values.
  - **Without it**, a unit whose values or own object would pass the bound refuses the whole request.
  - In both modes the request's answer passing the bound refuses the whole request.

  The whole request is refused **400**:

  ```json
  {"error":"search: the answer would hold more than --search-max-answer-memory-mb 4096 MiB: nothing partial is sent; ask for fewer top_labels, a larger discovery_fraction, fewer or shorter FASTA records, or no per-position values (with_signature, query_counts, query_coords)","account":"values","code":"search_answer_too_large","max_memory_mb":4096}
  ```

  written `error` first, then `account`, `code` and `max_memory_mb` (the flag's value), as the intake refusals
  (section 8). The text is the same whichever account passed, and no pair or unit is named. `account` is a
  function of the request (the design note's section 4), never of the order its work charged in: with
  `partial_refusal` it is always `"answer"`; without it `"values"` when some unit's values would pass the bound,
  else `"answer"` (a unit's own object, or the request's answer). The work still running stops at its next
  charge once the request is refused on a unit's values (without the field) or on its answer (with it); after a
  refusal on the answer side without the field, the units not yet finished run their searches (their values
  charged, no object built), so that the account named is learned in every order. The refusals that need no
  work come first (the body cap, the body's JSON, the fields, the selection, a cached answer). Without
  `partial_refusal` a request refused by the budget is so refused whatever else its work raised (another pair's
  error, a load refused `index_changed`, a record's own error on the same pair such as a label its answer cannot
  format, `Label formatting error`). The records of a pair after such an error are still charged (no object
  built), so a request that both fails a record and passes the bound is refused `search_answer_too_large` in every
  order; before lane T7-P1 it was answered the record's error when that came before the bound passed. With it a
  refused unit is no error: another pair's error is answered as without a budget (the first failing pair in pair
  order), and only the request's answer passing the bound wins over it: a request whose answer passes the bound
  while its pairs work (the units' objects; its text is priced only once every pair has answered, so a failed
  pair leaves it unpriced) is refused 400 `search_answer_too_large` (`account` `"answer"`) also when another pair
  failed. The same request is refused
  again (the code is final: change the request), and a 400 is not cached; a partly refused 200 is cached as any
  answer. `in_ram` changes nothing: the same charges, the same
  refusals. Below the bound every answer is the one without a budget, byte for byte, in both modes. Since lane
  T7-P1 the values are bounded per unit, not per pair: a request refused before only because a pair's records
  together passed the bound, each record within it, is answered.

  These are model totals, not bounds (the design note's section 5.1 lists what they miss): the values held at
  once are at most `pair_searches_at_once` x `records_at_once` x the bound over every request, the answers
  `handler_threads` x the bound, the bodies `handler_threads` x `--max-request-body-mb`. Stated by GET
  /capabilities as `search` (section 8).

  Reference instances (tests/data/multigraph_contract, real runs at the bound 1 MiB): samples 57-60, the 400
  without the field in each mode (`"answer"` in 57-59, where each unit's own object passes; `"values"` in 60);
  71, a multi-graph answer with one unit refused `"values"`; 72, the same on a single-graph server; 73, every unit
  refused; 74, a unit refused `"answer"` with `priced_mb`; 75, the 400 `"answer"` with the field.

## 4. Deadlines and the work cutoff (E4, E20)

- `not_after_ms` (integer, ms since the epoch) is the latest START time, as in SPEC-labeled-traversal-core
  section 5: `/traverse` as before; `/resolve` and `/pattern` read it too. A request whose `not_after_ms` has
  passed at its admission (section 5) is refused 409 `{error, state: "expired", not_after_ms, server_time_ms}` and
  nothing runs. In a fan-out, a pair not started by then is `not_reached` with reason `not_after_ms`.
- `finish_by_ms` (integer, ms since the epoch) is the completion deadline, on `/traverse`, `/resolve`, `/pattern`.
  Each route's deadline becomes the minimum of its own and `finish_by_ms - clock_skew_allowance_ms`. A `/resolve`
  without `bounds.time_budget_ms` gets the server maximum as its deadline. The in_ram memory wait is not entered
  once `finish_by_ms` has passed and is given up when it passes; a load already started is not interrupted. A wait
  (on every route, `/search`'s included) is asked once more when the memory is granted: one whose deadline passed or
  whose client left since it was last asked gives the memory back and loads nothing (GPT review of train 7, P2:
  such a wait loaded the index, minutes and gigabytes on a large pair, for nobody).
- The EFFECTIVE envelope deadline is min(request arrival + the route's request budget, `finish_by_ms` -
  clock_skew_allowance_ms), the request budget being `/pattern`'s `time_budget_ms`, `/resolve`'s
  `bounds.time_budget_ms` or the server maximum, the attempt's bound for `/traverse`. The WORK CUTOFF is the
  effective deadline less the route's finalisation reserve. On `/traverse` the bound already holds `finish_by_ms`
  and the transport cap, and the reserve is the delivery reserve: `effective_deadline_at` is the request's receipt
  plus `usage.bound_ms`, `cutoff_at` its receipt plus `usage.bound.walk_until_ms`. At the cutoff the fan-out stops
  admitting and waiting:
  - a pair not yet started (queued, waiting for room in the pool's bounded queue, waiting for memory) is
    `not_reached`: refusal `{http_status: 503, code: "not_reached", reason: "cutoff" | "not_after_ms" | "transport",
    error}`; a full queue never holds the handler past the cutoff or past its client's departure (an `in_ram` pair
    whose files changed since start-up and that a worker reaches first is refused 400 `index_changed` instead,
    section 10);
  - a pair started and not finished is `unfinished`: refusal `{http_status: 503, code: "unfinished", reason:
    "cutoff" | "loading", error, usage: {state, started_at, elapsed_ms, cpu_ms, memory_bytes}}`; it is told to stop;
    a load in progress may run past every deadline. Whichever thread decides first decides by this rule: a pooled
    pair whose worker publishes anything but an answer at or after the cutoff, before the handler has decided it,
    is `unfinished` as well, so that its own refusal (a `503 deadline` at its capped budget, below, which falls at
    the cutoff) never races the handler's `unfinished`; an answer published then is kept *(the Opus review of
    d398357a9, N1: once a `/resolve` pair's answer read its deadline every 64 KiB of text, a build past the cutoff
    was its own 503 `deadline` or `unfinished` at random, 4 of 8 runs each way)*;
  - the completed pairs are written beside them. Each pair keeps its own per-pair budget, which starts when it
    starts and, when the pair runs pooled (two or more pairs), is capped at the work cutoff (the owner's decision
    of 2026-11-01): a pair whose budget would end later stops by time before the cutoff and answers what it found,
    so a time-limited answer always survives instead of racing the cutoff. The cap is stated in the pair's answer
    only when it binds, i.e. when the work stopped by time under it: `limits.time_budget_ms` is then the budget it
    ran under (the time left before the cutoff at its start) and `limits.clamped` gains its entry (`/pattern`:
    `{field: "time_budget_ms", requested: <its time_budget_ms or the default>, effective}`; `/resolve`: `{field:
    "bounds.time_budget_ms", requested: <its budget or null>, effective}`), after the `finish_by_ms` entry, which is
    stated whenever it lowers the budget, as on a single-graph server. A pair that finishes before the cutoff
    answers exactly its single-graph answer. A `/resolve` pair without a deadline (no `bounds.time_budget_ms`, no
    `finish_by_ms`) has no budget to cap and runs as its single-graph answer does (a deadline would change its
    work: the direct path's explicit labels' hits fetched in pieces); with no time-limited answer to give, it is
    `unfinished` at the cutoff and told to stop there. Its work ends at its next reading of the request's stop:
    between row batches, and after the work every 4,096 labels, groups, selection steps or answer objects, every
    65,536 runs the candidates' grouping walks and every 64 KiB of the answer's text; a
    piece that reads none (SPEC-labeled-traversal-core.md §4.5 lists them under "Not polled", with their times at
    the caps) delays that to its end (T5a-X1, Fable review 2026-11-12: before, nothing after the row pass read
    the stop, so the selection of a pair without a deadline held its pool thread to its end, minutes at the
    caps). A pair that cannot stop by the cutoff (a load in progress, a step that reads no clock) is `unfinished`
    too.
- A one-pair request (the selection holds one pair) runs inline, as its single-graph route does. The pair's own
  deadline, which starts when its work starts (after an in_ram load), is capped by `finish_by_ms` -
  clock_skew_allowance_ms, never by the work cutoff; a load in progress is not interrupted; once the pair has
  started it is never `not_reached` by the request's cutoff, nor `unfinished` by it but for a `/resolve` pair
  without a deadline (the next bullet): it ends by its own deadline; and its envelope,
  answered or refused, is written as soon as the pair ends (a refused pair's envelope is bound by the transport cap
  only, so it can be written after `finish_by_ms`). Before it starts, an in_ram load is not started once its wait
  limit has passed (`finish_by_ms` - clock_skew_allowance_ms, else the transport cap) or its client has left:
  nothing is loaded and its entry is refused 503 `not_reached` (reason `cutoff`, `transport` or `not_after_ms` as
  above), unless its files changed since start-up: then it is refused 400 `index_changed` (section 10).
  `not_after_ms` refuses it as in a fan-out. The envelope's `deadline` states the request's instants as for
  any request.
- A one-pair `/resolve` without a deadline (no `bounds.time_budget_ms`, no `finish_by_ms`) has no deadline of its
  own and is told to stop at its own work cutoff instead: once the span of the request's work cutoff (the server
  maximum less the finalisation reserve) has passed since its work started, its work ends at its next reading of
  the stop, as a pooled pair's does (above, with the same delays), and if it has not finished by then the pair is
  `unfinished`, reason `cutoff`, with the pooled pair's refusal and text; a pair that finishes by then answers as
  before. With a deadline (either field) the previous bullet holds: the pair ends by its deadline, 503 `deadline`
  past it (T5a-X1, Fable review 2026-11-12: before, nothing ended such a pair's work, which held its HTTP thread
  for minutes at the caps).
- `deadline.effective_deadline_at` and `deadline.cutoff_at` are stated only when the request gives `not_after_ms`
  or `finish_by_ms` (samples 01 and 02 give neither); otherwise they are null, the cutoff applying all the same.
- The 899 s transport cap bounds every answer.

## 5. The request registry (E4)

- `/resolve` and `/pattern` take an optional `request_id`, the same token rule as `attempt_id`
  (`^[A-Za-z0-9._:-]{1,128}$`), checked by the strict parsers before anything is registered. `/traverse`'s
  `attempt_id` is its request handle; no second id.
- `/resolve` and `/pattern` take an optional `expect_server_instance`, as `/traverse` does
  (SPEC-labeled-traversal-core §5): the `server_instance` the request is meant for, a string matching the ids'
  pattern `^[A-Za-z0-9._:-]{1,128}$`, compared as given, **with `request_id` only**. Anything else (null, a
  non-string, `""`, more than 128 characters, another character), or the field without `request_id`, is a 400
  naming the field, one of the request's own 400s (before every 409). A server whose own `server_instance` is
  another refuses the request at its admission, before anything is registered: **409** `{error, state: "instance_mismatch",
  expect_server_instance, server_instance, request_id, not_after_ms?}`. Nothing runs and nothing is registered:
  `GET /requests/{id}` on that server answers 404 (never admitted). It is the first of the admission refusals:
  `instance_mismatch`, then the repeated id, then `expired` (section 4), the order `/traverse` has. On a
  multi-graph server it is request-level: no pair starts and no envelope is written. The CLI, whose instance is
  its own and random, refuses any value it is given (the 409 body on stdout, exit status 1), as for `/traverse`.
- A request's ADMISSION is the point where the server decides to run it: the check of `expect_server_instance`
  (`instance_mismatch`, above), of a repeated id (the 409 below) and of an expired `not_after_ms` (section 4),
  made together in that order, after which a request with an id is
  registered under it. On `/resolve` and `/pattern` it comes after the request's own 400s (below), on `/traverse`
  before its fields are parsed (its body read as JSON, its ids and `finish_by_ms` checked). A request without an
  id is admitted at the same point, without an entry.
- On `/resolve` and `/pattern` the request's own 400s (the body, the selection, the fields; on `/resolve` also what
  the request and k decide of its explicit seeds: a `kmer_interval` empty or out of range, a seed label that is not
  one of `labels`, a seed naming a label twice, which its parser refuses request-level, T6-W4) come before every admission 409 (`instance_mismatch`, the repeated id, `expired`): a malformed request with an expired
  `not_after_ms` gets 400. The seeds are checked in their order, the work's, which checks a seed's labels before
  the next seed: under a discovery the seeds after the first that names labels are checked by the work. An
  HTTP-level 400 never holds a `request_id`: one that only the work can find (a seed not fully present in the graph,
  a seed label a discovery did not find, a fault of a seed after it, a `/pattern` the index cannot answer, a
  `/resolve` answer priced past `--resolve-max-discover-memory-mb`: `resolve_answer_too_large`, contract sample 39)
  frees the id when it is answered, so `GET /requests/{id}` answers 404 and a retry runs. Such a 400 is reached only
  while the deadline has not passed at an earlier reading of the work: past it, the request is 503 `deadline`, which
  retains its id (a retry under the same id is 409 until retention ends), so near its deadline a request at its
  answer bound (or with an explicit seed the work refuses) gets either answer. On a multi-graph server such a 400
  of one pair is a refused entry (`refusal.http_status` 400) of a 200 envelope: the request was answered, its id
  is retained like any answered request's (`GET /requests/{id}` states it ended, that pair `refused`), and a
  corrected request takes a new id. A fan-out is never forgotten because one of its pairs gave 400; only a 400 of
  the whole request frees the id. `/traverse` keeps checking expiry before its fields are parsed.
- *H1 (train 3):* two refusals of the request's intake come before every check of its fields and before
  admission, on every server and alike on a single-graph and a multi-graph one (never in an envelope): a body
  longer than `--max-request-body-mb` is refused **413** `{"error", "code": "body_too_large",
  "max_request_body_mb"}` before it is read (on every route; a `Content-Length` that is no byte count is closed
  without a response, `SPEC-labeled-traversal-core.md` §10.3), and a body of `/resolve`, `/pattern`, `/traverse` or
  `POST /traverse/cancel` with more JSON values than `--max-request-json-values` **400** `{"error", "code":
  "too_many_json_values", "max_request_json_values"}` before it is parsed (members in this order;
  `SPEC-labeled-traversal-core.md` §5 and §10.3); from the Fable review of 2026-11-12 a body of `POST /search`
  too, its values counted as its lenient reader would build them (`SPEC-labeled-traversal-core.md` §10.3).
  Neither holds an id: `GET /requests/{id}` answers 404 (never admitted), and the same id runs once the request
  is sent within the limits.
- A repeated `request_id` that is running, or retained after it finished, starts no work: 409, body = the registry
  entry (below) plus `error`.
- `request_id` and `attempt_id` are one namespace, as `GET /requests/{id}` reads both: a `request_id` equal to a
  running, retained or held `attempt_id` is such a 409 (the entry being the attempt's, as `GET /requests/{id}`
  answers it), and an `attempt_id` equal to a running or retained `request_id` is `/traverse`'s 409 of a repeated
  `attempt_id` (section 1.1). The check of both registries is atomic, so two requests with one id are never both
  admitted, in either order; once its retention ended the id runs on either route. A tombstone holds an
  `attempt_id` only.
- `GET /requests/{request_id}` answers the entry: `{request_id, server_instance, route, state: "running" |
  "ended", received_at, finished_at, reason, response: {status, bytes, written} | null, retained_until, pairs:
  [{graph, pair_id, state: "queued" | "waiting_memory" | "loading" | "running" | "ended" |
  "never_started", outcome, usage}]}`; for `/traverse` also `attempt` (the object of
  `GET /traverse/attempt/{attempt_id}`). An entry is retained for a period and a count set by server flags, then
  the id is unknown. `GET /requests/{id}` answers 404 `{error, request_id, server_instance, server_time_ms}` for an
  id this server instance does not hold, in three cases: NOT ADMITTED YET (the window between the request's receipt
  and its admission), NEVER ADMITTED (refused by an HTTP-level 400 — `too_many_json_values` included — or a 413
  `body_too_large`, also by a 400 only the work finds, which frees the id
  when it is answered, or by the expired 409 or the instance_mismatch 409; or never received here), or ENDED AND DROPPED (past its retention, by
  time or by count). An id that breaks the token rule is 400. `reason`
  on `/resolve` and `/pattern`: `answered` (200 written), `client_gone` (nothing written), `deadline` (503),
  `error` (any other status but 400, which leaves no entry).
- The 404's `server_time_ms` (integer, ms since the epoch) is the server's clock, the one every admission
  compares `not_after_ms` with, read under the request registry's lock in the same critical section as the lookup
  that found no entry. An admission of an id reads that clock under a registry's lock, after its own lookup of the
  id: `/resolve` and `/pattern` under the request registry's, `/traverse` under the attempt registry's, which
  `GET /requests/{id}` asks after the request registry. An admission of the id after that lookup therefore reads
  `server_time_ms` or a later time, and one before it is found (200) unless it ended and was dropped, or a 400
  freed it. Admission refuses a time strictly greater than `not_after_ms` (section 4), so a 404 with
  `server_time_ms` > `not_after_ms` (strictly) proves that no request with that id and that `not_after_ms` will be
  admitted on this `server_instance` after the lookup: a copy that arrives later, or a re-send, is not admitted. The
  proof holds for a `request_id` of `/resolve` and `/pattern` and for an `attempt_id` of `/traverse` alike. It
  covers the `server_instance` that answered: a 404 from another one (a restarted server) proves nothing about the
  instance the request was sent to. A request sent with `expect_server_instance` X runs on X only: every other
  instance refuses it (`instance_mismatch`) whatever its time. A 404 from X with `server_time_ms` > `not_after_ms`
  therefore proves that no copy of that request is admitted anywhere after the lookup: X refuses it `expired`,
  every other instance on its instance. A 404 from another instance proves that this instance holds none and runs
  none; whether X still runs one is for the client to know (after a restart at the same address, X is gone). It assumes that the server's wall clock does not step back to `not_after_ms`
  or earlier between the lookup and a later admission: the proof survives a backward clock step SMALLER than
  `server_time_ms − not_after_ms` (a step of exactly that brings the clock to `not_after_ms`, which admission
  accepts; a client may require the difference to exceed `clock_skew_allowance_ms`). It says nothing about
  earlier runs: an id that ran and was dropped, or that a 400 freed, also answers 404. With `server_time_ms` <=
  `not_after_ms` the 404 proves nothing; the request may still be admitted. The field's presence is the marker: it
  is absent in a 404 from an engine without this guarantee, and a client then has no proof from that 404 (its own
  clock rule applies). The expired 409's `server_time_ms` (section 4, since release 10) is unchanged: the clock
  that admission read.
- A client gone, or a connection lost, stops the work as before; the entry records the end (`reason:
  "client_gone"`, with usage): on `/resolve` and `/pattern` the pairs whose work it stopped state what that work
  held and used, `usage.cpu_ms` its CPU time on its thread and `usage.memory_bytes` its modelled memory so far (on
  `/resolve` the work's peak as `work.memory_bytes` counts it, with the profile and the selection once they are
  made, and, for a stop from the row pass's first reading until the candidates are grouped (the reading before
  the first row, the passes, and the loops over the labels and a discovery's sorts after them), the next occurrence
  of every present k-mer (8 bytes a k-mer, counted at the first reading before it is made) and what the passes'
  budget held at its most so far, as it charged it (the rows decoded and kept, the accumulators, the decode's
  buffers: possibly more than a complete answer's `work.memory_bytes` states); on `/pattern` its account's peak, 0 while the work has charged nothing to it, as with `output.labels`
  `"none"`), on a single-graph server's one pair (outcome `refused`, null tags) as on
  a multi-graph server's pairs *(lane T8-RL: before, a single-graph pair stated `cpu_ms` null and `memory_bytes` 0,
  and a multi-graph pair stopped by the client `memory_bytes` 0)*; a pair stopped before its work began holds
  nothing (`memory_bytes` 0). That holds for an error too: on `/resolve` and `/pattern` nothing is written to a
  client that left once the request has its entry, and the entry records `client_gone`; a delivered error stays
  `error`. An answer written but lost on the way is recorded `ended` with its status and bytes; results are not
  retained.

## 6. Selectors (E12)

| Route | `graphs` | `pairs` | Note |
| --- | --- | --- | --- |
| `/search` | yes | refused (`pairs_unsupported`) | also on a single-graph server; a `pair_id` is ignored (section 3) |
| `/resolve`, `/pattern` | yes | yes | any number of pairs |
| `/traverse` | `graph`, or `graphs` resolving to ONE pair | exactly one pair | several pairs: `traverse_single_pair` |
| `GET /traverse/capabilities`, `GET /pattern/capabilities` | `?graph=` | `?graph=&pair_id=`, or `?graph=&graph_path=&annotation_path=` | one pair per probe |

`pairs: [{graph, pair_id?, graph_path?, annotation_path?}]`: each object names exactly one pair of that name, by its
`pair_id` (section 1.2, train 8) or by its paths, not both. By its paths, `graph_path` may be omitted when the name
has one graph, and `annotation_path` is required when the name's pairs share a graph. An id that no pair of the name
has is refused `pair_not_found` with the name's pairs as the candidates. A probe takes the same forms as query
parameters. A `graph_path` beside one name (`graph` or `graphs: [name]` on `/resolve` and `/traverse`, `?graph=` on
a probe) keeps the name's pairs on that graph, and one that no pair of the name has is refused `pair_not_found` with
the name's pairs as the candidates, on a name of one pair too (train 8, the owner's decision of 2026-11-20: before,
a name of one pair answered on that pair and the path was ignored). A path given, in an object of `pairs` as beside
a name, is compared byte for byte with the path as the graph list spells it, with no normalisation (no trailing
slash, `./` or symbolic link is resolved). `graphs` and `pairs` together are refused. Every selector refusal is a
400 before any pair starts,
`{error, code, candidates?}`, with `code` one of `selection_conflict`, `pair_not_found`, `pair_ambiguous`,
`traverse_single_pair`, `graph_unknown`, `pairs_unsupported`; `candidates` lists the pairs to choose from where a
choice exists, each `{graph, pair_id}`. The codes are for selection outcomes only: a malformed selector (`pairs` not
a non-empty array of objects, an unknown member, a missing `graph`, a path or an id that is no string, `graph_path`
without `graph`, `pair_id` beside `graph_path` or `annotation_path` in one object or one probe) is a plain 400
without a section 6 code (on `/pattern` the route's own `invalid_request`, as every `/pattern` 400). So is a
`pair_id` or an `annotation_path` at the top level of a `/resolve` or `/traverse` request (they go in an object of
`pairs`): refused before the selection, whatever the request names, in one text, `request: unknown field
'<field>': name the pair in an object of pairs, {graph, pair_id} or {graph, graph_path?, annotation_path?} (GET
/capabilities lists the pairs)` (fix round 1 of train 8). The refusal comes before every selection refusal, so
such a request is no longer refused `graph_unknown`, `selection_conflict` or `traverse_single_pair`. Before, the
selection ran first: an unknown name was `graph_unknown`, `graph` beside `graphs` `selection_conflict`, a
`/traverse` naming several graphs or a name of several pairs `traverse_single_pair` with its candidates. A request
that passed the selection got the parser's text, a malformed field's own text or `request: unknown field
'<field>'`, as `/pattern` and a single-graph server still give. Without a selection a request runs on every pair,
up to `max_graphs_without_selection` names (that refusal stays).

The multi-graph 400 texts are those of before release 10 (8fa32e553), byte for byte, apart from those that named a
configured path, reworded in train 8 (below): a request that server refused is refused in the same words, a section
6 code being only an added member (a client matches these texts whole; any later change is announced first). The
names cap's three texts, `{N}` the cap and `{M}` the names listed:
- `/search`: `Bad request: requests without names (no "graphs" field) are only supported for small indexes
  (<={N} names)`;
- `/pattern`, and `/resolve` (which reads the cap since release 10) in the same words: `request.graphs: required on
  this server, which hosts {M} graph names (more than {N}; GET /capabilities lists them)`;
- a capabilities probe without `?graph=` (also one with `pair_id`, `graph_path` or `annotation_path` but no
  `graph`, `pair_id` beside a path included: the name is read first, as an object of `pairs` reads its `graph`
  first): `Bad request: in multi-graph mode GET <route> needs ?graph=<name> (and pair_id=<id> when the name holds
  several pairs); GET /capabilities lists them` (train 8; before: `... needs ?graph=<name> (and graph_path=<path>
  when the name spans several graphs); GET /capabilities lists the graphs`).

A probe's unknown parameter is refused `Bad request: unknown parameter '<key>' of GET <route> (graph, pair_id,
graph_path, annotation_path)`, its list the parameters a probe takes (fix round 1 of train 8; before, the release-9
words `... (graph, graph_path)`, the two that server took). A single-graph server's probes refuse `graph` and
`graph_path` (`Bad request: this server hosts a single graph; remove the 'graph' / 'graph_path' parameter`) and
ignore every other parameter, `pair_id` and `annotation_path` included, as before train 8: it hosts one pair, and a
client sends a `pair_id` only where `multigraph.pair_id` is stated (a single-graph server states no `multigraph`
block).
The other texts kept: an unknown name on `/resolve`, `/traverse` and a probe `Bad request: unknown graph '<name>'`
(on `/search` `Request with an uninitialized graph <name>`, on `/pattern` `request.graphs: unknown graph '<name>'
(GET /capabilities lists the graphs)`), each now with `graph_unknown`; on `/search` an empty `graphs`, which the
release-9 server answered 200 with the body `null`, is refused with `pair_not_found` in its own words since train 4:
`request.graphs: the list is empty: it selects no pair (name at least one graph; GET /capabilities lists them)`
(on `/resolve` and `/traverse` an empty `graphs` keeps the release-9 text `... expected [name]` without a code, on
`/pattern` `invalid_request`: there it is a malformed selector); on `/resolve`, `/traverse` and the probes
without `pairs`, `pair_id` or `annotation_path` the release-9 selection texts that name no path (`'graphs' names the
one graph a traversal reads: expected [name]`, `'graph' (index name) is required in multi-graph mode`, `give the
graph as 'graph' or as 'graphs', not both`), coded `traverse_single_pair`, `pair_ambiguous`, `pair_not_found` or
`selection_conflict` where section 6 has a code.

The texts that named configured paths (train 8; the codes unchanged, the candidates `{graph, pair_id}`, `<ids>` the
pairs' `pair_id`s in the list's order, joined by `, `):

| Case | Text |
| --- | --- |
| a name with pairs on several graphs, or with one graph and several annotations | `Bad request: index '<name>' holds several pairs (<ids>); name one by its pair_id (GET /capabilities lists them)` (before: `... spans several graphs (<graph paths>); pass 'graph_path' to pick one`, and `... lists one graph (<path>) with several annotations (<paths>): a traversal reads one annotation, which graph_path cannot choose; list each annotation under a name of its own`) |
| a `graph_path` on several pairs of the name | `Bad request: the graph_path given names several pairs of index '<name>' (<ids>); name one by its pair_id` |
| a `graph_path` not in the name (a name of one pair too, train 8) | `Bad request: the graph_path given is not part of index '<name>'` |
| a `pairs` object (`request.pairs[<i>]: `) or a probe with `pair_id` or `annotation_path` matching no pair | `<where>no pair of <subject> has the graph_path given` (likewise `the annotation_path given`, `the graph_path and annotation_path given`, `the pair_id given`) |
| one matching several pairs on one graph | `<where><subject> has <n> pairs on the graph_path given: add annotation_path, or name the pair by pair_id` (no `graph_path` given: `on one graph`) |
| one matching pairs on several graphs | `<where><subject> has <n> pairs[ with the annotation_path given] on <m> graphs: add graph_path[ and annotation_path], or name the pair by pair_id` |

`<where>` is `request.pairs[<i>]: ` for a `pairs` object and empty for a probe, `<subject>` `'<name>'` for a `pairs`
object and `graph '<name>'` for a probe. No text echoes a path the request sent. On a single-graph server
`pairs` is an unknown field, as before (`request: unknown field 'pairs'`).
A body that is one JSON text but no object (an array, a string, a number, a boolean, `null`) is refused on
`/resolve` and `/traverse` before any selector is read, 400 `{"error": "request: expected an object"}` without a code,
the single-graph server's refusal byte for byte (train 7: before, a multi-graph server read such a body as a request
without selectors and refused it with a selection's text or jsoncpp's). `/pattern` refuses it as before
(`invalid_request`, the same text), `/search` and `POST /traverse/cancel` as a single-graph server does; the probes
read no body.

## 7. Resolve discovery ties (E18)

Discovery ranks labels by k-mers supported (descending), ties by label name (byte order), then truncates at
`discover_max_labels`. `labels_truncated` gains `tied_at_boundary` (the labels with the last kept label's
support, kept or dropped) and `tied_kept` (how many of them were kept). The k-mers supported are the number the
answer states as `kmers_supported`: under `support: "trace"` the traced k-mers, otherwise the k-mers present;
the ranking, the cut and every count of `labels_truncated` (`min_kept_kmers`, `max_dropped_kmers`,
`dropped_full_length`, `tied_at_boundary`, `tied_kept`) are on that scale. Every `/traverse` capabilities block
(`GET /traverse/capabilities`, each entry of its envelope, the `capabilities` of a `/resolve` or `/traverse`
answer, single-graph servers included) states `discovery_trace_scale: "traced"`; absent, a discovery under trace
ranked by k-mers present (before release 10's post-merge fix).

Each pair's discovery is bounded by the server per pair (`SPEC-labeled-traversal-core.md` §4.6: the labels it
tracks, a cut stated as the entry's `labels_capped`, and the memory of its pass, a `stop` with reason `memory`), and
a client merging the pairs' discoveries reads each entry's statements by this rule: **a pair entry with
`labels_capped` and `ranking_exact: false` makes a ranking merged over pairs a lower bound at best, never exact; with
`ranking_exact: true` that pair's top list is exact, and a label it did not track supports at most
`untracked_max_kmers` k-mers in that pair. A pair entry whose `stop` has reason `memory` or `time` is the exact answer
for its first `resolved_kmers` k-mers only; the rest of the sequence starts at `remainder_from_bp`.**

## 8. Capabilities (E3)

`GET /capabilities` on a multi-graph server adds `composite_fp` (sha256 over the pairs' `index_fp` sorted as bytes,
joined by `\n`, no trailing newline; null when any pair has none; each loaded (graph_path, annotation_path) pair
counted once, so a pair listed under two names counts once), `composite_rule` (that sentence), and a
`multigraph` block advertising `envelope_version`, `pair_id` (`"n1"`, train 8: answers name a pair by `graph` and
its n1 `pair_id`, section 1.2), the envelope routes, the selectors per route (a probe's `graph`, `graph_path`,
`annotation_path` and `pair_id`; `routes.traverse_capabilities` and `routes.pattern_capabilities` give the probe's
template `GET <route>?graph={name}[&pair_id={id}]`, fix round 1 of train 8, before `[&graph_path={path}]`),
`traverse_pairs_per_request`, the routes reading `not_after_ms`, `finish_by_ms` and `request_id`,
`expect_server_instance` (F3b: `["/traverse", "/resolve", "/pattern"]`, the routes that take the field, section 5),
the registry route,
`unknown_labels`, `search_cuts`, `resolve_boundary_ties`, `discovery_trace_scale` (`"traced"`, section 7) and
`max_request_memory_mb` (E5b: the request-wide memory bound of `/traverse`, `--traverse-max-request-memory-mb`, an
integer in MiB, 0 when off; `SPEC-labeled-traversal-core.md` §5, request budgets), which every `/traverse`
capabilities probe (each entry of its envelope) states too, beside `max_memory_mb`: a graph-less probe sees it
without reading a pair. A seed the bound leaves unstarted is a result of the pair's entry (a failed result with
`resource_stop.scope: "request"`, phase `not_started`, its `unknown_labels` stated as every result of the pair
states them); the envelope is the one-entry envelope of a named `/traverse` as with any other result.
Its `graph_summary` states `headers_unique` (section 9) and `labels_disjoint` (section 9.1).
From H2 (train 3) the block also states `resolve_discovery`: `{"max_tracked_labels": n, "max_memory_mb": n,
"max_answer_labels": n}`, the bounds of a `/resolve` discovery per pair (`--resolve-max-discover-labels`,
`--resolve-max-discover-memory-mb`, `--resolve-max-discover-answer-labels`;
integers, 0 for none; `SPEC-labeled-traversal-core.md` §4.6; from train 4, T4-L1, `max_memory_mb` is also the
bound of the explicit labels' pass on the row paths and of each pair's answer account), as the `resolve` block's
`discovery` states them, and
`resolve_max_explicit_labels` (an integer, 0 = unlimited): the cap on a `/resolve`'s explicit label lists
(`--resolve-max-explicit-labels`, `SPEC-labeled-traversal-core.md` §4.1), as the `resolve` block's
`max_explicit_labels`; above it the whole request is refused 400, before any pair. And `resolve_max_explicit_seeds`
(GPT review 7, finding 1; an integer, 1024 by default, 0 = unlimited): the cap on a `/resolve`'s explicit seeds
(`--resolve-max-explicit-seeds`, `SPEC-labeled-traversal-core.md` §4.1), as the `resolve` block's
`max_explicit_seeds`; above it the whole request is refused 400 `too_many_explicit_seeds`, before any pair, and a
larger `select.max_seeds` is lowered to it in each pair's answer (`limits.clamped`, §4.3 there). And
`resolve_seed_order` (`"rank"`, as the `resolve` block's `seed_order`; `SPEC-labeled-traversal-core.md` §4.3): the
order of a `/resolve` selection's seeds, the same on every pair (one engine). Its absence states nothing: builds
before 01c05323b order
by position, 01c05323b and later builds without it already rank, so a client without it takes the order from the
build (rank if and only if 01c05323b is an ancestor).
From E19 the block also states `max_concurrent`: `{"/pattern": n, "/resolve": n, "/traverse": n}`, the caps on
the requests of each route the server runs at once (`--pattern-max-concurrent`, `--resolve-max-concurrent`,
`--traverse-max-concurrent`), integers, 0 for a route without one; above a cap the request is refused 503 `busy`
(section 1.1). Every `/traverse` capabilities probe (each entry of its envelope, and a single-graph server's probe)
states the same object beside its maxima.
From H1 (train 3) the block also states `request_intake`: what the server reads of a request, the same object a
single-graph server states at the top level of `GET /capabilities`:

```json
"request_intake": {
  "max_request_body_mb": 256,
  "body_too_large": {"status": 413, "code": "body_too_large", "members": ["code", "error", "max_request_body_mb"]},
  "max_request_json_values": 262144,
  "json_values_routes": ["/pattern", "/resolve", "/search", "/traverse", "/traverse/cancel"],
  "too_many_json_values": {"status": 400, "code": "too_many_json_values", "members": ["code", "error", "max_request_json_values"]},
  "max_connections": null
}
```

`max_request_body_mb` is `--max-request-body-mb` in MiB (`null` when unlimited; the top-level member of that
name, which stays in both modes, states the same), `max_request_json_values` is `--max-request-json-values`
(`null` when unlimited), `json_values_routes` the routes whose body is counted (sorted; `/search` from the Fable
review of 2026-11-12, its body counted as its lenient reader builds it). `members` lists each refusal's
body members as a set (sorted); the body itself writes them `error` first, then `code`, then the cap (section 5;
`SPEC-labeled-traversal-core.md` §5 and §10.3). The 413 answers a body over `max_request_body_mb` on every route,
before it is read; the 400 a body of a listed route with more values, before it is parsed. Its presence is the
marker: an engine without it closes the connection on an over-limit body and counts no values.
From H3 (train 3) `request_intake` also states `max_connections`: `--max-connections`, the most TCP connections the
server holds open at once (`null` without a cap, the default and staging's, as in the example; an integer when
the operator sets one; at it a further connection waits in the listen queue until one closes, never refused;
`SPEC-labeled-traversal-core.md` §10.3, Connections). Its presence is the
marker: an engine without it never stops accepting. The block also states `column_labels`, what `GET
/column_labels` answers, the same object a single-graph server states at the top level of `GET /capabilities`:

```json
"column_labels": {
  "max_column_labels_bytes": 16777216,
  "paging": ["limit", "offset"],
  "too_large": {"status": 400, "code": "column_labels_too_large", "members": ["code", "error", "max_column_labels_bytes", "total"]},
  "total": 651
}
```

`max_column_labels_bytes` is `--max-column-labels-bytes` (`null` when unlimited): the most bytes of the labels' JSON
strings one answer holds (a page holds at least one label, so a label whose JSON string is longer is answered
alone); the unpaged list above it is refused 400 `column_labels_too_large` (`members` as for
`request_intake`'s refusals; the body writes `error` first). `paging` names the query parameters of a page
(`?offset=&limit=`, which answers `{"labels", "next_offset", "offset", "total"}`), `total` the length of the list
(`null` while a single index loads). On a multi-graph server the list holds each distinct (graph, annotation) pair
once, at its first place in the answers' order (section 3). Its presence is the marker: an engine without it
ignores the parameters and answers the whole array (`SPEC-labeled-traversal-core.md` §10.3, `GET /column_labels`).
From lane T5b-Y4 the block also states `search`, the `/search` answer budget (section 3), the same object a
single-graph server states at the top level of `GET /capabilities` (lane T7-P1 added `unit_refused`, the 400's
`account` and the concurrency members):

```json
"search": {
  "handler_threads": 2,
  "max_memory_mb": 4096,
  "pair_searches_at_once": 2,
  "records_at_once": 2,
  "rule": "SPEC-multigraph-envelope.md section 3, the /search answer budget",
  "too_large": {"status": 400, "code": "search_answer_too_large", "accounts": ["answer", "values"], "members": ["account", "code", "error", "max_memory_mb"]},
  "unit_refused": {"field": "partial_refusal", "code": "search_answer_too_large", "accounts": ["answer", "values"], "members": ["account", "code", "max_memory_mb", "priced_mb"]}
}
```

`max_memory_mb` is `--search-max-answer-memory-mb` (`null` when 0, no bound), `too_large` the whole-request
refusal's status, code, accounts and body members (sets, sorted; the body writes `error` first), `rule` this
section's reference. `unit_refused` states the request field that refuses a unit alone and its entry's
`refused`: its code, accounts and members (`priced_mb` only with `account` `"answer"`); its presence is the
marker that the engine reads the field (an engine without it ignores the field and refuses the whole request);
it is stated with or without a bound (with `max_memory_mb` `null` the field is read and changes nothing).
The concurrency the model totals of section 3 depend on: `pair_searches_at_once`, the pair searches the server
runs at once over every request (a multi-graph server's graphs' pool, `-p`, which the fan-outs of `/resolve`
and `/pattern` share; a single-graph server runs /search on its handler thread: `handler_threads`);
`records_at_once`, the records one pair search runs at once (`--threads-each`); `handler_threads`, the HTTP
handler threads (`--http-threads`, else `-p`), the most requests the server handles at once (/search has no cap
of its own). They are stated with or without a bound. The block's presence is the marker: an engine without it
has no budget. Not part of any fingerprint.
A single-graph server, which states its request registry as `routes.requests`, states `expect_server_instance`
(the same list) at the top level of `GET /capabilities`, beside `routes.requests` (the pattern of `headers_unique`:
one reader serves both modes), and `request_intake` there too. An engine without the key refuses the field 400 (unknown field), so clients send it
only where the key lists the route.
Clients switch on these, never on dates.

### 8.1 The capability profile of a pair (E17)

Each `graph_summary.pairs[]` entry (`SPEC-pattern-search.md` §24.4) states, besides the pair, its identity, k,
the pattern fields and `traversal`, the pair's capability profile, computed once at start-up before the server
listens:

| Member | Type | Meaning |
| --- | --- | --- |
| `index_meta_fp` | string | the pair's meta fingerprint, the value its `/traverse` and `/resolve` capabilities state (`SPEC-labeled-traversal-core.md` §10.3): one pass over the pair's column names, the pairs in parallel, logged with its time (`index_meta_fp of the N pairs (C columns) computed in S s`). A negative check only, never identity: equal means "index shape unchanged", never "file unchanged" |
| `alphabet` | string | the graph's alphabet as `/traverse` capabilities state it (a DNA build's succinct graph `$ACGT`, its hash graphs `ACGT`; a Protein build's succinct graph `$ABCDEFGHIJKLMNOPQRSTUVWYZX`) |
| `graph_representation` | string | the graph's type as `--graph` names it: `succinct`, `hash` (an ordered hash graph, packed or not: one file extension), `hashstr`, `hashfast`, `sshash` or `bitmap`; of a PRIMARY graph (wrapped in `CanonicalDBG`) the wrapped graph's |
| `annotation_form` | string | the annotation's type as `--anno-type` names it: the class the loader constructed from the file's extension, e.g. `row_diff_brwt_coord` (RefSeq r237, AllTheBacteria, UniParc), `row_diff_int_brwt` (Logan's `*_RNA` chunks), `row_diff_disk`, `column` |
| `decode_charged` | bool | whether a traversal under a memory budget charges the pair's annotation reads before they are held (`SPEC-labeled-traversal-core.md` §6.8): the traversal oracle's own predicate on the matrix. True on the row-diff forms over an index matrix with a single-row read (`row_diff`, `row_diff_coord`, `row_diff_brwt`, `row_diff_brwt_coord`, `row_diff_disk`, `row_diff_sparse`, `row_diff_flat`, `row_diff_int_brwt`) and on plain `brwt` and `column`; false on `column_coord`, `brwt_coord`, `int_brwt`, `row_diff_int_disk`, `row_diff_disk_coord`, `flat`, `row_sparse`, `row`, `bin_rel_wt`, `rbfish` and `rb_brwt`. Plain `brwt` and `column` stay `annotation: "unbudgeted"` on `/pattern` (budgeted there is a row-diff form only): the two fields together state that nuance |
| `seqs_order` | string or null | what the load verified of the order of the pair's record mapping (`.seqs`) columns (H4, sections 9.1 and 10): `"verified"`, its stated column labels equalled the annotation's, in order (the column order: the records rest on the build's provenance, section 9.1); `"count_only"`, it states none (written before H4): its column count was checked and its order not certified (on `column_coord` and `brwt_coord` its columns' coordinates were also bounded, section 10, which certifies no order); null, no `.seqs` loaded (`traversal.has_coord_to_header` false) |
| `traversal.counts` | string or null | `"presence_only"` on a count annotation (`row_diff_int_brwt`, `int_brwt`, `row_diff_int_disk`: walks read presence, `SPEC-labeled-traversal-core.md` §10.3), null on the others, so that a client without a graph sees it per pair |
| `support_fp` | string | FNV-1a-64, 16 lowercase hex digits, over the pair's capability fields (below) |

`support_fp` fingerprints what the routes can do on the pair, not its content. Two pairs with equal values agree on
the graph representation, k, regime, alphabet, annotation form, coordinates, record mapping (`.seqs`) and what its
load verified of its column order (`seqs_order`), trace, charged reads, counts and the pattern fields (`graph_mode`,
`available`, `unavailable_reason`, `mask`, `counting`), so that a service probes the routes once per distinct
`support_fp` (the chunks of one Logan build share it) and keeps outcomes that depend on the data (a seed or a label
absent from one pair) per request. `graph_representation` stays in `support_fp` although no answer of `/traverse`,
`/resolve` or `/pattern` depends on it beyond what `alphabet` and `available` already state: pairs that run
different code are probed apart (a wrong split costs one probe, a wrong merge carries one pair's outcome to
another). The identity (`graph`, `pair_id`, `index_ns`, `index_fp`, `index_meta_fp`) and the
size (`traversal.num_labels`) are left out; the pattern block's `dummy_fraction` (sampled from the graph's data) is
not a member of the entry. The hashed text is a version line, then one line per field in this order (byte order of
the names; a member of `traversal` named `traversal.<member>`), each line ending with `\n`:

```
mgt-support 2
alphabet=<value>
annotation_form=<value>
available=<value>
counting=<value>
decode_charged=<value>
graph_mode=<value>
graph_representation=<value>
k=<value>
mask=<value>
seqs_order=<value>
traversal.counts=<value>
traversal.has_coord_to_header=<value>
traversal.has_coordinates=<value>
traversal.regime=<value>
traversal.supports_trace=<value>
unavailable_reason=<value>
```

`<value>` is the entry's member as compact JSON, as Python's `json.dumps` writes it: a string in double quotes
with JSON's escapes (non-ASCII as `\uXXXX`; every value is ASCII today), `true` or `false`, `null`, an integer in
decimal. A client recomputes `support_fp` from the entry alone: `'%016x' % fnv1a_64(text.encode())`, FNV-1a-64
with offset basis 14695981039346656037 and prime 1099511628211 (as `index_meta_fp`). The first line is the rule's
version: a capability field added to the profile later changes the version and the list, and with them every
pair's `support_fp`, so that values of servers of different versions differ even for one profile, while equal
values (up to FNV-1a-64 collisions) always mean one profile of one rule. A client compares `support_fp` within
one server's document or between servers of one version, and never keeps it as the identity of an index.
Version 2 (H4) added `seqs_order`: it changes what a header answer on the pair certifies, so pairs that differ in it
are profiled apart (as `traversal.has_coord_to_header` already parted pairs with and without a `.seqs`).

A single-graph server states its pair's profile at the top level of `GET /capabilities` as `pair_summary`: the
same entry, with `graph` and `pair_id` null (as its `headers_unique` tags its pair) and
`index_ns`, `index_fp` from `--index-name` and `--index-manifest`; null while the index loads (`ready: false`). A
multi-graph server has no top-level `pair_summary`. The server logs the number of distinct profiles at start-up
(multi-graph: `N capability profile(s) (support_fp)`; single-graph: `Capability profile: <representation>
<form> annotation, support_fp <fp>, index_meta_fp <fp>`).

Reference instance: sample 12, whose pairs' profile members are recorded on eleven fixture pairs of r237's
profile (succinct, k 31, basic, `row_diff_brwt_coord` with its `.seqs`, no mask) served under r237's names, their
tags those of r237's pairs (each `pair_id` computed from r237's graph list): `support_fp` is r237's (a client
recomputes it from each entry),
`index_meta_fp` the fixture pairs' (r237's own are read from staging's `GET /capabilities` after the deploy).

## 9. headers_unique (E22)

Whether every sequence header of a server names one record: no header repeats in a pair or across pairs. A header
label (a `.seqs` record name) selects one sequence of one pair only when `labels_disjoint` (section 9.1) holds too:
this certificate compares headers with headers, never with column names. Computed once at start-up from the pairs'
header indexes (a merge of their sorted hash arrays; equal hashes are confirmed on the header text, so a hash
collision is never counted).

- Multi-graph server: `GET /capabilities` `graph_summary.headers_unique`, over every pair as listed, each once: a
  (graph_path, annotation_path) as the graph list spells it, as `composite_fp` (section 8) and
  `graph_summary.columns_disjoint` count pairs. A pair listed under several names counts once and is tagged with the
  first name in pair order; two spellings of one pair's paths are two pairs, whose headers then all repeat. There is
  no top-level member.
- Single-graph server: `GET /capabilities` `headers_unique` at the top level, over its one pair, with null pair
  tags (as its `/search` cut); null while the index loads (`ready: false`).

`{"value": true | false | null, "collisions": n, "examples": [{"header", "occurrences", "pairs": [{graph,
pair_id, column}...]}...]}`:

| Member | Type | Meaning |
| --- | --- | --- |
| `value` | bool or null | true: no header occurs twice; false: one does; null: a pair has no `.seqs` loaded (none beside its annotation, or the server runs with `--no-coord-mapping`): its labels are columns only, so the server cannot certify header labels |
| `collisions` | int | the number of distinct headers that occur more than once: in two pairs, in two columns of one pair, or twice in one column. With `value` null it counts over the pairs that have a `.seqs` (a repeat among them is still reported) |
| `examples` | [object] | up to 10 repeated headers, the byte-smallest ones (independent of the hash) |
| `examples[].header` | string | the header |
| `examples[].occurrences` | int | its number of records over the pairs |
| `examples[].pairs` | [object] | its first 10 occurrences in pair order, then column order, then record order: `{graph, pair_id, column}`, `column` the column's label, as given to annotate; a header twice in one column lists that column twice |

A header that occurs more than once is answered by its first occurrence: within a pair, the first in column order
(`find_header`); a fan-out over pairs answers each pair's own first occurrence. `value: false` tells a client that a
header label alone may not name the record it means. The server logs the certificate at start-up (`headers_unique:
true | false | null`), a repeat as a warning naming one header. The certificate is all that E22 serves: `/search`
rows keep their shape (no (pair, column, record) per row); such a fallback is later work, built only if a deployed
index's certificate comes out false.

**Record selection needs both certificates.** A header label selects one record of one pair only when
`headers_unique.value` and `labels_disjoint.value` (section 9.1) are both true. `headers_unique` says that no
header names two records; it compares headers with headers only. A label is resolved as a column name first
(`LabelOracle::find_label`), so a header equal to a column name of a pair selects that column there, never the
record, and across pairs one name selects a record in one pair and a column in another: `labels_disjoint` states
whether any header equals any column name. A client that merges header-label answers over pairs as one record's
requires both; with either false or null it treats a header label as possibly naming another thing. Which record a
header names in a pair rests on the pair's record mapping, whose column order the load verifies when the `.seqs`
states its column labels: each pair's `seqs_order` (section 9.1).

Reference instances: sample 12 (illustrative: `false` on a multi-graph server, one header in two pairs) and the
pattern fixtures (`api/python/tests/data/traverse/pattern/`, `SPEC-pattern-search.md` §11) `capabilities`
(single-graph, `true`), `capabilities_repeated_headers` (single-graph, `false`: one header in both files of the pair,
its occurrences with null pair tags), `capabilities_representation_unsupported` (`null`: the pair has no `.seqs`) and
`capabilities_multi_graph` (`true`, in `graph_summary`).

### 9.1 labels_disjoint (H4)

Whether no sequence header of a server equals a column name of any of its pairs: the second certificate a header
label's record selection needs (section 9). Computed once at start-up, beside `headers_unique`: each distinct column
name of every pair is looked up in the header index of every pair that has a `.seqs` (`find_header`: a binary
search in the 16-byte hash array the load built, then a comparison of the text), on the server's threads; a server
none of whose pairs has a `.seqs` looks up nothing. r237: 651 names in 11 pairs, 7,161 lookups; memory: a view per
column name (24 bytes: the view and its pair) and the examples.

Placed as `headers_unique`:
- Multi-graph server: `GET /capabilities` `graph_summary.labels_disjoint`, over every pair as listed, each once (a
  pair listed under several names counts once and is tagged with the first name in pair order). There is no
  top-level member.
- Single-graph server: `GET /capabilities` `labels_disjoint` at the top level, over its one pair, with null pair
  tags; null while the index loads (`ready: false`).

`{"value": true | false | null, "collisions": n, "examples": [{"header", "records": [{graph, pair_id,
column}...], "columns": [{graph, pair_id}...]}...]}`:

| Member | Type | Meaning |
| --- | --- | --- |
| `value` | bool or null | true: no sequence header of any pair equals a column name of any pair; false: one does; null: a pair has no `.seqs` loaded, as `headers_unique`'s (header labels are not certified) |
| `collisions` | int | the number of distinct names that are a sequence header of a pair and a column name of a pair (the same pair or another). With `value` null it counts every pair's column names against the headers of the pairs that have a `.seqs` |
| `examples` | [object] | up to 10 such names, the byte-smallest |
| `examples[].header` | string | the name |
| `examples[].records` | [object] | the pairs whose `.seqs` has a record with this header, in pair order (at most 10): `{graph, pair_id, column}`, `column` the column (by label) of the header's first record in the pair, the record a header label would select there were no column so named |
| `examples[].columns` | [object] | the pairs with a column of this name, in pair order (at most 10): `{graph, pair_id}`; in each of them a label with this name selects the column |

The server logs the certificate at start-up (`labels_disjoint: true | false | null`), a clash as a warning naming
one header (`labels_disjoint: false, N headers are also column names (one of them: '<name>'); a label with such a
name selects the column where one has it`).

**`seqs_order`.** Each pair's capability profile (section 8.1: `graph_summary.pairs[]`, a single-graph server's
`pair_summary`) states what the load verified of the order of the pair's `.seqs` columns (section 10):

| Value | Guarantee |
| --- | --- |
| `"verified"` | the `.seqs` states its column labels (written by `annotate --index-header-coords` since H4) and they equal the annotation's column labels, in order. Written without `-a`, the labels are the files' names as passed: the files were passed in the annotation's column order under the names it gave them. Written with `-a`, the labels are the annotation's own, copied once each file passed the spot check of section 10: its column holds the coordinates of the file's probed k-mers (its first and last k-mers that the graph has), and a file with no k-mer of the graph (none at all, as an empty file, or none the graph has) is refused. Neither establishes that the records are those the columns were made from: that rests on the build's provenance (the files passed are those the annotation was made from). A file of the same sequences under other headers passes either way, and with `-a` so does one whose records between its probes differ, and so does a copy cut short: the tail probe bounds the file's k-mers from below only, so a copy that ends after it passes. `column_coord` and `brwt_coord` refuse it at load only when the cut removes more k-mers than the file has k-mers with an N (the column's coordinates count the graph's k-mers, the copy's stated count every position): a cut of a file without gaps is refused there, one no longer than the file's gaps of Ns passes (section 10). A pair served with such a copy, on any form, answers 400 for any k-mer of its column past the cut. An existing `.seqs` is certified against its old bytes instead (section 10) |
| `"count_only"` | the `.seqs` states no labels (written before H4): its number of columns equalled the annotation's, its order was not verified. On `column_coord` and `brwt_coord` each column's coordinates were also checked against its k-mers, which refuses some permutations but certifies none. A header-label answer on such a pair rests on a column order the load did not check: a `.seqs` written for the files in another order maps coordinates to other records |
| null | no `.seqs` loaded: the pair's labels are columns only |

A client that merges header-label answers requires `"verified"` on every pair it merges, beside `headers_unique` and
`labels_disjoint` true: the column order is then checked, and the records rest on the build's provenance, which no
value of the load certifies. Every r237 pair states `"count_only"` until its `.seqs` is rebuilt and certified
(section 10).

Reference instances: sample 12 (`graph_summary.labels_disjoint` true beside `headers_unique` false: the certificates
are independent; each pair `seqs_order: "count_only"`, r237's), sample 37 (a real run: `labels_disjoint` false, a
header equal to a column of the other pair and one equal to a column of its own pair, `headers_unique` true; its
pairs `"verified"`), and the pattern fixtures' `capabilities*` bodies (`labels_disjoint` beside `headers_unique` at
the top level or in `graph_summary`; `pair_summary.seqs_order`).

## 10. The record mapping at load (H4)

A record mapping (`.seqs`) is the mapping of one annotation: per column, the headers of its records and their k-mer
coordinate offsets, in the annotation's column order. Wherever one is loaded beside a coordinate annotation (a
server's pairs at start-up, `query`, `align`, `traverse`, `pattern`; none with `--no-coord-mapping`), it is checked
before the index is built:

1. its number of columns must equal the annotation's labels;
2. when it states its column labels, each must equal the annotation's label of that column (byte equality);
3. on `column_coord` and `brwt_coord`, which state their coordinates per column without decoding, no column may hold
   more coordinates than the k-mers the mapping states for it (the coordinates of a column are distinct values
   below that, so more of them is another file's column). The row-diff forms (`row_diff_coord`,
   `row_diff_brwt_coord`, `row_diff_disk_coord`) store differences along paths and have no such count: there a
   `.seqs` without labels is checked by its count only.

A failed check is a start-up failure, never a request's: `server_query` logs one error line and exits with status 1
before it is ready (a single-graph server before `ready` turns true, a multi-graph server before `Ready to serve
queries`), and a CLI command exits 1 at its load. The index loader ends the process at once after its line is
written, as the server's shutdown does, on every failure it meets at start-up: a single-graph server's graph, an
annotation that cannot be loaded or whose format is unknown, a `row_diff` annotation's anchors and fork successors,
a `.seqs` that cannot be loaded or is refused, `--pattern-build-mask`; a multi-graph server's graphs, loaded before
its annotations and before it listens, exit as before. A server's per-request load into RAM (`in_ram`: `/traverse`,
`/resolve`, `/pattern` and, since the review of H4, `/search`) is built with the resident pair's mapping, checked at
start-up, so that it reads no `.seqs` again, and only while every file of the pair is the one the server started on
(since train 4, GPT review 7 finding 4): the graph, the annotation, a `row_diff` annotation's anchors and fork
successors, the `.seqs` the pair loaded, and the graph's dummy-edge mask and Bloom filter (one that appears counts
as a change). Each is stamped at start-up, before any file of any pair is read, with its device, inode, size,
modification time and status change time, and the stamps are compared when the request reaches the pair (before its
memory wait), before the copy's load and after it; the copy's labels must be the resident's too, and an annotation
of another column count than the mapping's is refused by the copy's load itself, its `.seqs` never read in its place
(before T4's review R3 that load read the new `.seqs`, and the stamps then refused the copy). The status change
time (ctime) is set by the kernel to the current time on every write, truncation, utime, chmod, chown, link and
rename of the file, and by no call to a chosen value: a file rewritten in place with its size and modification time
restored differs (GPT review 6 #7's residual), and so does a file swapped in and back within one load (that takes a
rename or a link, which sets it). A metadata-only change refuses too, the conservative side, until a restart: a
chmod, a chown, a hard link, an extended attribute written or removed, and a utime, also one that restores only the
access time with the modification time given as it was (a backup or scanner agent that restores the times it read),
and on Linux one that omits the modification time (`touch -a`, `tar --atime-preserve=replace`; APFS leaves the
status change time then; T4's review R3, S4, measured on both). A plain read does not refuse: the kernel's own
access time update leaves the status change time alone. The residual: a directory on the path renamed away and
back, a symlink on the path retargeted and back, or a
mount over a file and its unmount, within one copy's load (each keeps every stamped file's inode and status change
time; closing it needs an fstat of the descriptors the loaders open), a change within the file system clock's
granularity (a few ms on Linux) of the file's previous change, a write through a shared writable mapping of the file
to a page already dirty when it was stamped (Linux sets the status change time at the first write fault after the
page's writeback, not at every store), and a network file system whose attribute cache answers the stat with the
times it held before the change (T4's review R3, N2). Each takes a writer of the index files while the server runs
on them, or an index on a network file system.

A changed pair is refused, never answered from the new files under the start-up identity (`index_fp`,
`index_meta_fp`, `server_instance`), certificates (`headers_unique`, `labels_disjoint`, `seqs_order`,
`composite_fp`) and record mapping. Before train 4 a replaced annotation was answered from its own records while
`headers_unique` stated the start-up value (a header the rebuild shared with another pair went unstated), and a
replaced graph answered 200 with wrong coordinates. The refusal has the route's failed-load status and the code
`index_changed` (the owner's decision of 2026-11-11, asked by the async service; before, it had no code): `/search`
400 `{"error": "<text>", "code": "index_changed"}` (sample 43), `/traverse` 400 the same (`usage` beside them on a
managed attempt), both written in this order (error first, as the intake refusals), `/resolve` and `/pattern` the
pair's entry `refused` with `refusal: {"http_status": 400, "error": "<text>", "code": "index_changed"}`, the other
pairs answered and the envelope 200 (sample 44). The text (train 8: no path, section 1.2; the log line names the
file and the pair's paths): `The <role> file of the pair (<name>, <pair_id>) changed on disk since the server
started (<how>): a request does not load it into RAM, since the answer would carry the start-up identity and
certificates; restart onto the new files, or send the request without in_ram`, `<role>` one of `graph`,
`annotation`, `row_diff_anchors`, `row_diff_fork_succ`, `coord_to_header`, `graph_mask`, `graph_bloom`, `<how>` one
of `it is another file`, `its size`, `its modification time`, `its status change time`, `it is gone or cannot be
read`, `it appeared`. A copy whose labels differ from the resident's is
refused the same way, with the code (a check behind the stamps, which no copy of the stamped files fails): `The
annotation of the pair (<name>, <pair_id>) loaded into RAM for the request has other column labels than the one the
server started with: restart onto the new files, or send the request without in_ram`. Nothing is reserved for a
pair refused before its memory wait. A load into RAM that fails otherwise (the loader cannot read a file of the
pair, whose stamps are unchanged) is refused with the route's failed-load status, without a code: `<route>: pair
(<name>, <pair_id>) could not be loaded: the load into RAM for the request failed (the server's log names the file
and the reason); send the request without in_ram`, the loader's own text, which names the file, in the log.

The order of the refusals (T4's review R3, S3): a changed pair is refused when the request reaches it, before its
memory wait's own refusals. A `/traverse` whose `finish_by_ms` (less the clock skew allowance) has passed is answered
400 `index_changed` (with `usage.reason` `error` on a managed attempt), not 503 (`usage.reason` `deadline`), and a
`/resolve` or `/pattern` pair reached after the request's stop, its `not_after_ms` or its wait limit is refused 400
`index_changed`, not `not_reached`. In a pooled fan-out the outcome at the cutoff depends on timing: a changed pair
that the request marks `not_reached` before a worker reaches it stays `not_reached` (503, section 4), one that a
worker reaches first is `refused` 400 `index_changed`; an unchanged pair past its limits is always `not_reached`. A
changed pair is never answered before a restart, so the 400 is the more useful of the two.

Requests without `in_ram`, and pairs
served from the resident index (above `--mem-cap-gb`, or on a server that loaded its graphs into RAM), answer from
the files mapped at start-up as before. A server on `--mem-cap-gb 0` (staging) loads no copy, and one answer changes
there: every `in_ram` request on a server on `--mmap` sizes its pair's graph and annotation before the cap decides
the plan, and one of them that can no longer be stat'ed (gone, or its directory unreadable) refuses the pair with the
changed-file text (`it is gone or cannot be read`) and the code, where before train 4 the request failed with the
route's 400 `filesystem error: in file_size: ...` and no code (T4's review R3, S2;
`TestRecordMappingAtLoad.test_a_gone_file_is_refused_on_a_server_without_a_cap`). The search cache
needs no generation in its key: no answer is computed on other files. A load that fails
otherwise (a file that cannot be read: an I/O error) throws, and that request alone fails with the route's 400, the
loader's message as `error`, while the server runs on with its resident indexes. A mapping that passed the load but
places a coordinate past the end of its column (an old `.seqs`
of a `count_only` pair written for the files in another order, or a corrupt one) fails the query that meets it:
`/search` answers 400 `{"error": "Coordinate <c> for column <j> out of range (CoordToHeader has <n> coordinates for
that column)"}` and the server runs on (before H4's verification the query's thread pool ended the process), and
`metagraph query` exits 1 (`Cannot query '<file>': <message>`); a coordinate within the column maps to another
record, undetected. The Python bindings (`pymetagraph.AnnotatedGraph`) raise the load's message as a `RuntimeError`.
The refusal's line: `The record mapping '<anno-base>.seqs' does not belong to the annotation '<annotation>':
<reason>. Rebuild it against this annotation with every input file in column order (metagraph stats
--print-col-names lists them): metagraph annotate --anno-filename --index-header-coords -i <graph> -a <annotation>
-o <anno-base> <files>; or load the annotation without it (--no-coord-mapping)`, the reason one of `it has <n>
columns, the annotation <m> labels`, `its column <i> is '<label>', the annotation's column <i> '<label>' (the files
were passed in another order or under other names)` and `column <i> ('<label>') of the annotation holds <c>
coordinates, more than the <n> k-mers the mapping states for it (the files were passed in another order)`. An index
is never built with a mapping of another column count, so no query checks it (before H4 a query exited the process
on it).

A column that holds coordinates while the mapping has no records for it (the mapping was written while that file held
only records shorter than k) loads on the row-diff forms, which state no coordinates per column, and is refused at
load on column_coord and brwt_coord (the third reason above: it holds more coordinates than the 0 k-mers the mapping
states). Such a column has no header labels. Since train 7 (Q-M4, as master's #764 and b02de7e81 of the traversal-v1
stack for master), the queries by record skip its coordinates: `/search` in every mode, `metagraph query`, a header
discovery of `/resolve`, and the header labels of `/traverse` (a seed's derived labels, the labels of a walk in
annotate mode). Its column label is answered as before. Until train 7 each of these answered the 400 named above
(`Coordinate <c> for column <j> out of range (CoordToHeader has 0 coordinates for that column)`); `metagraph query`
exited 1. `/pattern` still answers that 400 wherever it maps the column's coordinates to records: occurrences placed
in records (`output.occurrences: true`), and `long_search: "supported_paths"` whatever its output (its support is
checked within records). There the column is the label, and the mapping has no record to place it in. A file has
k-mers only in its records of k or more bases, which the mapping states, so such a column holding k-mers means the
mapping was written for other files; the queries do not say so, and since train 7 the mapping's load logs, once per
column without records (a server at start-up, where a request with `in_ram` reuses the loaded mapping; `metagraph
query` and the other commands that load it): `[warning] The record mapping '<anno-base>.seqs' has no sequence records
for column <j> ('<label>'): the queries by record skip its k-mers. If the annotation holds k-mers in that column, the
mapping was written for other files: rebuild it with every input file in column order (metagraph annotate
--anno-filename --index-header-coords)`. None of the indexes served in November 2026 (refseq33m, the 11 graphs of
r237) has such a column.

**The stated labels.** `annotate --index-header-coords` writes, after the columns, the number `0x6d74672d636f6c73`
(the bytes `mtg-cols`, 8 bytes big-endian as every number of the file), then the column labels (their number, equal
to the columns', then each label, as the file's string vectors are written): for its i-th input file the label
`--anno-filename` gives that file, its name exactly as passed. The check passes when the files are passed under the
names the annotation's columns carry, in that order; a file passed under another spelling of its path is refused.
With `-a <annotation>` the command spot-checks each file against that annotation instead. The file's head probe is
its first stretch of 1000 characters holding a k-mer the graph has, its tail probe the last such stretch in the last
65536 characters of its last record (stretches without one, an assembly's gap of Ns, are passed over); the file's
column must hold the coordinates of the first and last k-mer of each probe that the graph has, at their nodes, else
it exits 1 naming the file, the column and the coordinate (`The file '<file>' is not column <i> ('<label>') of the
annotation '<annotation>': the column lacks the file's k-mer at coordinate <c>. ...`), and writes nothing. A file
without a k-mer of the graph is refused the same way, nothing written. One with k-mers none of which the graph has:
`The file '<file>' has no k-mer of the graph: it cannot be checked against column <i> ('<label>') of the annotation
'<annotation>'. Pass the files the annotation was made from, in its column order (metagraph stats --print-col-names
lists the columns)` (before GPT review 6 it passed, nothing checked). One without k-mers, empty (an interrupted copy)
or with each record shorter than k: `The file '<file>' has no k-mers (it is empty, or each of its records is shorter
than k = <k>): no annotation column is made from such a file, so it cannot be column <i> ('<label>') of the
annotation '<annotation>'. Pass the files ...` (before the train-3 review it passed, nothing checked, and was served
`"verified"`: on `row_diff_brwt_coord` each query meeting its column then answered 400 and its column's records left
the header namespace). No legitimate file is refused so: `annotate` makes no column from a file without k-mers (it
labels k-mers only, merged or `--separately`), so each column holds a k-mer of its file. A file whose last record has
no k-mer of the graph in those 65536 characters is checked by its head probe alone, with a warning (`The last record
of '<file>' has no k-mer of the graph in its last 65536 characters: the file is checked by its first k-mers alone`).
The command then states the annotation's labels. That is how a mapping is written for an annotation whose columns
were renamed, or whose files have moved. It is a spot check: it refuses files passed in another order and files of
another file set whose probed k-mers the graph or the column lacks, but a file of the same sequences under other
headers passes, and so does one whose records between its probes differ. The tail probe bounds the file's k-mers from
below only, so a copy cut short after it passes too. `column_coord` and `brwt_coord` refuse its `.seqs` at load only
when the cut removes more k-mers than the file has k-mers with an N: the load compares the column's coordinates,
which count the graph's k-mers, with the k-mers the copy states, which count every position. A cut of a file without
gaps is refused there; a cut no longer than the file's gaps of Ns passes (measured: a 2,000-N gap and a 300-bp cut
pass both forms). A pair served with such a copy, on any form, answers 400 for any k-mer of its column past the
cut. What records a column's labels select rests on the build's
provenance: the files passed are those the annotation was made from (section 9.1, `seqs_order`); an existing `.seqs`
is certified against its old bytes (below).
Binaries before H4 read the columns and stop, so a `.seqs` with labels serves on them unchanged; an H4 binary reads a
file that ends after its columns as one without labels, and fails the load of one with any other data after them.
`metagraph stats <base>.seqs` states which it is (`column labels: stated` or `column labels: none`).

**Certifying an existing `.seqs`.** The bytes before the labels are those an older binary writes for the same
inputs. Rebuild the mapping with an H4 binary from the files (with `-a`, the spot-checked way, wherever they are now:
the files the annotation was made from, since the certificate below shows that the old file is the mapping of the
files passed, in that order, and no more). The
old file is the mapping of those files in that order when it is exactly the new one's columns: the new file starts with
the old file's bytes AND the labels' marker `mtg-cols` starts exactly where the old file ends (a prefix alone is not
enough: a truncated old file is a prefix too; since H4's review its load fails, see above). Portable (POSIX `wc`,
`head`, `tail` and `cmp`; GNU and macOS alike):

```
n=$(wc -c < old.seqs)
head -c "$n" new.seqs | cmp -s - old.seqs \
  && [ "$(tail -c +$((n + 1)) new.seqs | head -c 8)" = mtg-cols ] && echo certified
```

The new file then replaces it (renamed over it: a running server keeps its own; its manifest and `index_fp` change)
and the pair states `seqs_order: "verified"`. `annotate -a` loads the graph and the whole annotation: on the shared
host (mex) rebuild one pair at a time, with `--mmap`.

A `.seqs` cut inside its columns or its trailer fails its load (a column whose coordinate offsets do not read whole,
or whose record ends are not one per record, is refused, and data after the columns must be the labels' trailer
whole), and so does an empty one, with `--mmap` too, naming the file. A labelled file cut exactly at the end of its
columns, its whole trailer gone, cannot be told from one written before the trailer: it loads as such
(`count_only`, the same answers).

A `.seqs` whose layout is corrupt fails its load the same way (`Cannot load CoordToHeader from '<file>': ...
(caught: <reason>)`; a server exits 1 before it is ready, a CLI command exits 1; a per-request copy reads no `.seqs`,
above). Since train 4 (GPT review 7, finding 9) the load validates the whole layout before anything is
allocated for it or sdsl reads it:
- the number of columns, against the bytes left in the file, before anything is allocated for it;
- each column's number of headers, against the bytes left; the headers are then added as they are read, never
  constructed from the stated count (it built that many empty strings first, 24 to 32 bytes each, 41 times the file);
- each header's and label's length, against the bytes left at its column's (or the labels') start;
- a column's coordinate offsets (an sdsl sd_vector of m positions in a length of n): the data of their low part, of
  their high part and of each inner vector of their two select supports against the bytes left, then the layout
  sdsl's builder makes and nothing else: the low bits per position wl = logn - logm as the builder derives them from n
  and m, the low part's width wl, the high part's m + 2^logm bits, so that it has a zero (a zero-less high part
  under a length of 0 segfaulted the load), a length within what the high part encodes (`the coordinate offsets of
  column <j> state a length of <n>, more than their encoding holds (<b> buckets of <w>)`), and wl at most 57 (sdsl's
  select over the zeros strides 64 x 2^wl positions: from 58 on it divides by zero, a trap on x86-64);
- the high part's bits: exactly m set bits, none past its end;
- each select support: over exactly the high part's set (or unset) bits, its superblocks and its blocks of a width in
  1..64 and of the number of entries their mini-or-long flags make them (a superblock per 4096 arguments; a long
  block 4096 entries, a short one 64), the flags none or one per superblock, and every value its select reads equal
  to the position it stands for, checked against one pass over the high part (a short superblock's own value and its
  block's entries, every entry of a long block). One width byte changed there segfaulted the load of a real r237 copy
  (plain loads, which a per-request copy used), or the file loaded and answered wrong records;
- the inversion flag, 0 or 1;
- once loaded, a column with records must end at its last record's end, and a column without records must state no
  length (`column <j>: no records, and its coordinate offsets state <n> k-mers`: any length loaded before, and a
  coordinate lookup in the column then divided by its zero records and read a record of none, a segfault);
- once loaded, the positions each column's offsets store (its record ends, or, when stored inverted, its other
  coordinates), decoded as sdsl decodes them: strictly increasing, the last below the length (`the coordinate offsets
  of column <j> decode their position <i> as <p>, not above the previous <q> (their low part is corrupt)`, or `...
  decode their last position as <p>, past their length of <n>`). Within a bucket of the high part only the low part's
  values order the positions, and none of the checks above reads them. Since train 6 (the review of 9726cb420): a
  column of 12 records stored inverted, its four low values zeroed, loaded and passed every check above. Its rank
  underflowed (coordinate 1 in record 2^64 - 3), /search answered other records, and a /traverse in annotate mode
  looped on record ranges that ended before their coordinates, allocating until the process was killed. The lookups
  refuse such a mapping as well, which only a mapping loaded without the check can reach (a test's): a coordinate
  that ranks as no record of its column, or outside its record's range, and a record that ends before its
  predecessor, throw `The record mapping (.seqs) is corrupt: ...` instead of answering.

Before the train-3 verification a stated length of 2^20 or more ended the process with a segfault (any of `stats`,
`query`, `server_query`, and a per-request copy), a select support over 2^36 bits took 805 MiB and a header's or
label's length of 2^30 took 1 GiB before the refusal; before train 4 the zero-less high part, the empty column's
length and the select supports' inner layout and values (the train-3 verification's V3-S1 to V3-S3) still crashed a
load or a lookup. Every file of that verification's fuzz corpus (76,618 runs) that crashed is now refused, plain and
mapped, and every valid `.seqs` loads as before (the 11 r237 copies among them, the same output).

The check's memory (T4's review R3, S5): it reads one column at a time onto the heap, the column's high part and the
inner vectors of its two select supports, also on `--mmap`, where sdsl's own load of them maps the file and
allocates nothing, and frees them before the next column. That is about 3 bits per record of the column plus its
select samples, held while the column is checked: measured +0.2 to 4 MiB peak on the r237 copies' loads (the most
on the largest, bact_pseudomonadota, plain and `--mmap`), and about 250 to 300 MB for a single-column `.seqs` of
6 x 10^8 records (UniParc's size), small beside that column's header strings (24 to 32 bytes each). Its time is
linear in the file: each word of the high part read once, each stored select value checked once (+0 to 10 % CPU
on the r237 copies' loads). The positions' check (train 6) reads the offsets sdsl loaded in place, copying nothing
(on `--mmap` it reads the mapped file): one more pass over each column's high part and its low values.

A load checks the low part's values (the low bits of each position) only for the order of the positions they make,
and does not check a header's text. A corrupt low value that keeps the positions increasing maps a coordinate to
another record of its column, or states a wrong k-mer count for a record, without reading outside the column. One
header's or label's stated length can be allocated up to the bytes left in the file before its read fails. A client
cannot reach any of this: it takes a corrupt `.seqs` on the server's disk.
