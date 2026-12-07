.. _quick_start:

Quick start
===========

MetaGraph constructs indexes with two main components: a **de Bruijn graph** and an **annotation matrix**.

**De Bruijn Graph**

The de Bruijn graph serves as a k-mer index and stores all k-mers from the input sequences.
This index serves as a dictionary mapping k-mers to their unique positive identifiers.


The default representation uses the `BOSS table <https://doi.org/10.1007/978-3-642-33122-0_18>`_,
which stores the graph in 2-4 bits per k-mer for the DNA alphabet. It supports k-mer lookups,
graph traversal, and sub-k-mer and k-mer range queries for alignment.

**Annotation Matrix**

The annotation matrix encodes relations between k-mers and their metadata.
Even the simplest binary representation can encode:

* k-mer ``i`` is present in file/sample ``j``
* k-mer ``i`` is present in sequence/genome ``j``
* k-mer ``i`` is present in a *collection* of sequences/files marked by ``j``
* k-mer ``i`` is *highly* expressed in sample ``j`` (a property)

The annotation matrix can also be supplemented with additional attributes to represent such quantities as:

* **Counts (abundances):** k-mer ``i`` occurs :math:`c_i` times in sample ``j``
* **Coordinates (positions):** k-mer ``i`` at positions :math:`p_1,\dots,p_{c_i}` in genome ``j``


**Workflow**

1. Construct a graph from the input sequences.
2. Annotate the graph with labels, counts, or coordinates.
3. Query the index locally or host it for clients.

The examples below cover each step. For automated graph construction and annotation, see :doc:`workflows`.

Supported alphabets
-------------------

MetaGraph supports multiple sequence alphabets, each optimized for different types of biological sequences:

**DNA alphabet (default)**
    - Standard 4-letter DNA alphabet: A, C, G, T
    - Default executable: ``metagraph_DNA`` (with ``metagraph`` symlink)
    - Best for: Genomic DNA, RNA sequences, metagenomic data

**DNA5 alphabet**
    - DNA alphabet with N for unknown bases: A, C, G, T, N
    - Executable: ``metagraph_DNA5``
    - Best for: Sequences with ambiguous bases or low-quality regions

**DNA case-sensitive alphabet**
    - Case-sensitive DNA alphabet: A, C, G, T, N, a, c, g, t
    - Executable: ``metagraph_DNA_CASE_SENSITIVE``
    - Best for: Sequences where case information is meaningful

**Protein alphabet**
    - Standard amino acids and extra letters: A,B,C,D,E,F,G,H,I,J,K,L,M,N,O,P,Q,R,S,T,U,V,W,Y,Z,X
    - Executable: ``metagraph_Protein``
    - Best for: Protein sequences, amino acid analysis

.. note::
    The alphabet is determined at compile time. For custom alphabets or to use different alphabets, compile MetaGraph from source with the appropriate ``-DCMAKE_DBG_ALPHABET`` flag.

.. _construct graph:

Construct graph
---------------

The following workflow can be executed from the ``metagraph/tests/data`` subdirectory (relative to the repository root directory). If `metagraph` is not in your `$PATH` environment variable, replace `metagraph` in the following instructions with the path of the `metagraph` executable.

Basics
^^^^^^

De Bruijn graphs are constructed with ``metagraph build``::

    metagraph build --verbose --parallel 4 -k 31 --outfile-base graph transcripts_1000.fa

where ``transcripts_1000.fa`` is a fasta/fastq file (may be gzipped) with input sequences. The same
command can be shortened to::

    metagraph build -v -p 4 -k 31 -o graph transcripts_1000.fa

It is possible to pass multiple input files::

    metagraph build -v -p 4 -k 31 -o graph file_1.fa file_2.fa ...

or pipe a list of files::

    find . -name "*.fa" | metagraph build -v -p 4 -k 31 -o graph

These commands construct a single de Bruijn graph (a k-mer index) from all k-mers extracted from the input sequences.

To see the list of all available flags, type ``metagraph build``.

.. note::
    There are various graph representations available in MetaGraph, which can be chosen via the flag ``--graph``.
    However, the default ``succinct`` representation is usually the best choice because of its great scalability (requires only 2-4 bits per k-mer) and the ability to search sub-k-mers/k-mer ranges, which is important for sequence alignment.

To check the statistics for a constructed graph, type::

    metagraph stats graph.dbg

or with :ref:`memory mapping <memory_mapping>` for faster loading and lower RAM usage::

    metagraph stats --mmap graph.dbg

Construct with disk swap
""""""""""""""""""""""""

For very large inputs, graphs can be constructed with disk swap to limit the RAM usage (currently, available only for ``succinct`` graph representations).
For example, the size of the buffer kept in memory can be set to 4 GiB as follows::

    metagraph build -v -k 31 -o graph -p 36 --disk-swap /tmp --mem-cap-gb 4 file.fa ...

Using larger buffers usually speeds up the construction. However, using a 50-80 GiB buffer is always sufficient, even when constructing graphs containing trillions of k-mers.


.. _construct_from_KMC:

Construct from KMC counters
^^^^^^^^^^^^^^^^^^^^^^^^^^^

Apart from the standard FASTA/FASTQ/VCF input formats (uncompressed or gzipped), a graph can be
constructed from k-mer counters generated by `KMC <https://github.com/refresh-bio/KMC>`_.

KMC is an extremely efficient tool for counting k-mers, which can be used to quickly pre-process the
input and deduplicate/count/filter the input k-mers.
Configure MetaGraph with ``cmake .. -DBUILD_KMC=ON`` from ``metagraph/build``
to build the standalone KMC executable used below. If using another build
directory, adjust the executable path in the example. Reading existing KMC
files is always supported.

For example, the following commands can be used to construct a graph only from k-mers
occurring at least 5 times in the input::

    # download the input reads
    wget -nc ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR403/SRR403017/SRR403017.fastq.gz

    K=31
    # count k-mers with KMC
    mkdir -p kmc_tmp
    ../../build/KMC/kmc -ci5 -t4 -k$K -m5 -fq SRR403017.fastq.gz SRR403017.cutoff_5 kmc_tmp
    # build graph with MetaGraph
    metagraph build -v -p 4 -k $K -o graph SRR403017.cutoff_5.kmc_pre

.. note::
    In the above example, we use ``kmc_tmp`` as the directory where KMC will store its
    intermediate caches. Depending on your input data, this directory should be at a location
    with a sufficient amount of free intermediate storage space.

.. _construct_weighted_graph:

Construct weighted graph
""""""""""""""""""""""""
Since KMC does compute the exact counts of all k-mers from the input, this information can be taken into account when transforming into a de Bruijn graph.
Specifically, a node weight (k-mer count) can be associated with every k-mer from the graph.
All node weights supplement the graph in the form of an integer vector ``graph.dbg.weights``,
which can be constructed by simply adding the flag ``--count-kmers`` to the graph construction command::

    metagraph build -v -p 4 -k 31 --count-kmers -o graph SRR403017.cutoff_5.kmc_pre

which will construct a de Bruijn graph ``graph.dbg`` and an array of counts ``graph.dbg.weights`` associated with its k-mers.
This supplementing vector of counts can then be used for graph cleaning (see :ref:`graph_cleaning`) or indexing k-mer counts
with pre-counting (see :ref:`annotate_with_precounting`).

.. note::
    A weighted graph can also be constructed directly from raw input sequences, without pre-counting with KMC, e.g.,::

        metagraph build -v -p 4 -k 31 --count-kmers -o graph SRR403017.fastq.gz

    This should be used when pre-processing with KMC is complicated or impossible, e.g., when indexing protein sequences.

Transform to other representations
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

To transform a ``succinct`` graph into a more compressed and smaller representation, run::

    metagraph transform -v --state small -p 4 -o graph_small graph.dbg


.. _to_sequences:

Transform to sequences
^^^^^^^^^^^^^^^^^^^^^^

To transform a graph back to sequences, it can be traversed to extract all its contigs::

    metagraph transform -v --to-fasta -o contigs -p 4 graph.dbg

These sequences contain all k-mers indexed in the graph exactly once and can be used as their non-redundant (deduplicated) representation.

The assembled contigs are written to a compressed FASTA file, which can be inspected with::

    zless contigs.fasta.gz

To extract all unitigs (linear paths in the graph) instead of contigs, add flag ``--unitigs`` to the same ``metagraph transform`` command.

.. note::
    If the source de Bruijn graph is *weighted* (see section :ref:`construct_weighted_graph`), the contigs (written to file ``*.fasta.gz``)
    will be extracted along with the counts of their constituting k-mers, written to file ``*.kmer_counts.gz``.


Construct canonical graph
^^^^^^^^^^^^^^^^^^^^^^^^^

When the input sequences are raw reads of unknown directionality (strandedness), it is natural to index along with each sequence its reverse complement.

MetaGraph has a special graph mode where each k-mer indexed in the graph automatically adds its reverse complement k-mer to the index. To build a canonical graph from a set of reads/sequences, add ``--mode canonical`` to the build command::

    find . -name "*.fa" | metagraph build -v -p 4 -k 31 -o graph --mode canonical

.. important::
    Canonical graphs should not be used in combination with delta-coded annotations of type ``RowDiff<*>``.
    For canonical graphs, only half of the k-mers are annotated, which creates a huge number of "gaps" in
    the annotation, diminishing the effectiveness of the coding. Instead, *canonical* graphs should always
    be transformed to *primary* (see section :ref:`construct_primary_graph` below) before annotating them.


.. _construct_primary_graph:

Construct primary graph
^^^^^^^^^^^^^^^^^^^^^^^

Canonical graphs contain each k-mer in both of its forms (forward and reverse complement), but the same data structure can be modeled by storing only one of them, implicitly modeling the other.
Often, different tools achieve this by only storing the lexicographically smallest of the two
k-mers. However, it is not possible to efficiently implement this with the ``succinct`` graph representation.
Hence, we relax this constraint and pick *any* of the two forms of each k-mer.
In a nutshell, this representation is constructed by fully traversing the canonical graph and marking a k-mer as *primary* if it was reached before its reverse complement in the traversal.
The graph containing only primary k-mers is called a *primary* graph.

The algorithm for primarization of a canonical graph is as follows:

1. First, extract a set of primary contigs (stretches of primary k-mers) from the canonical graph::

    metagraph transform -v --to-fasta --primary-kmers -o primary_contigs -p 4 graph.dbg

2. Then, construct a new graph from the primary contigs and mark this graph as *primary* by adding ``--mode primary`` to the build command::

    metagraph build -v -p 4 -k 31 -o graph_primary --mode primary primary_contigs.fasta.gz

Now, this new graph ``graph_primary.dbg`` emulates the original canonical graph (e.g., when querying
or annotating). It represents the same information as the original canonical graph, while taking only
half of the space.


.. _graph_cleaning:

Graph cleaning
^^^^^^^^^^^^^^

For removing sequencing errors, MetaGraph provides routines for graph cleaning and k-mer
filtering. These are based on the assumption that
k-mers with relatively low abundance (low k-mer counts) in the input data were likely generated due to sequencing errors, and
hence should be dropped. Moreover, to make the cleaning procedure more robust, the decision about filtering out a k-mer can be
based on the median abundance of the unitig to which this k-mer belongs. That is, k-mers with low abundance are preserved if
they are situated in a unitig with sufficiently many highly abundant k-mers.

::

    K=31
    metagraph build -v -p 4 -k $K --count-kmers -o graph SRR403017.fastq.gz

    metagraph clean -v -p 4 --to-fasta --prune-tips $((2*$K)) --prune-unitigs 0 --fallback 2 \
                    -o SRR403017_clean_contigs graph.dbg

    zless SRR403017_clean_contigs.fasta.gz

.. note::
    The default parameters in ``metagraph clean`` correspond to no cleaning. That is, an equivalent of ``metagraph transform --to-fasta``, which extracts from the input de Bruijn graph all contigs, without removing any k-mers.

For cleaning graphs constructed from high-throughput Illumina reads, the recommended parameters are
``--prune-tips <2k> --prune-unitigs 0 --fallback 2``, which implements the cleaning procedure proposed in `McCortex <https://github.com/mcveanlab/mccortex>`_ (Turner et al., 2018) and includes the following steps:

1. Prune all tips shorter than *2k*, where *k* is the k-mer length.
2. Compute a threshold for the minimum k-mer abundance as follows. Assume the number of k-mers with sequencing errors (erroneous k-mers) follows a Poisson distribution with a Gamma distributed mean. Also, assume that all k-mers with an abundance of 3 or less are generated due to sequencing errors. Based on these numbers, fit a Poisson distribution and pick a threshold such that k-mers predicted to be erroneous make up at most 0.1% of the total k-mer coverage at that abundance level. If the chosen threshold keeps less than 20% of the total coverage, deem the automatic estimation procedure unsuccessful and use the fallback value of 2 instead (set by flag ``--fallback``).
3. Traverse the graph (where all short tips have already been removed in step 1) and fetch all unitigs with a median k-mer abundance greater or equal to the threshold defined in step 2.

Once all clean contigs (or unitigs) are extracted from a de Bruijn graph, construct a clean de Bruijn graph from them.

.. tip:: When indexing multiple read sets, the recommended workflow is to build a *sample de Bruijn graph* from each read set separately and clean these sample graphs independently (that is, extract clean contigs from each of them). Next, build a joint de Bruijn graph from all these clean contigs and finally annotate it using the generated clean contig sets instead of the original raw read sets.


Annotate graph
--------------

Once a graph is constructed, there are multiple ways to construct the corresponding annotation to
encode its metadata.

Annotate sequence headers
^^^^^^^^^^^^^^^^^^^^^^^^^

For annotating each sequence with its header in the fasta/fastq file, run ::

    metagraph annotate -v -i graph.dbg --anno-header -o annotation transcripts_1000.fa

This is a common annotation scenario when indexing reference sequences or assembled genomes.

To check the statistics for the constructed annotation, type::

    metagraph stats -a annotation.column.annodbg

All annotation labels (column names) for an annotation matrix can be printed with::

    metagraph stats --print-col-names -a annotation.column.annodbg

Annotate source filenames
^^^^^^^^^^^^^^^^^^^^^^^^^

To label all k-mers from the same file with a common label (for instance for the experiment discovery problem), the command is::

    metagraph annotate -v -i graph.dbg --anno-filename -o annotation file_1.fa file_2.fa ...

which will annotate k-mers from the first file by label ``file_1.fa``, k-mers from the second file by label ``file_2.fa``, etc.

Annotate with disk swap
"""""""""""""""""""""""
When the input files and the output annotation are very large, disk swap space can be used
by setting flags ``--disk-swap`` and ``--mem-cap-gb``, to limit the size of internal buffers
and reduce RAM usage during annotation construction::

    metagraph annotate -v -i graph.dbg --anno-filename --disk-swap /tmp --mem-cap-gb 1 \
                          -o annotation file_1.fa file_2.fa ...

Annotate files independently
""""""""""""""""""""""""""""
It is recommended to independently construct a single annotation column per each input file.
To do this in parallel and avoid loading the same graph multiple times, run one annotation
command with the flag ``--separately`` added::

    metagraph annotate -v -i graph.dbg --anno-filename --separately -p 4 --threads-each 9 \
                          -o annotation file_1.fa file_2.fa ...

This will create a new directory ``annotation/`` with individual annotation columns::

    file_1.fa.column.annodbg    file_2.fa.column.annodbg    ...

Note, in the command above we passed ``-p 4 --threads-each 9`` to annotate 4 files at a time,
in parallel, where each uses 9 threads. Thus, this uses 36 threads in total.

.. tip:: It is recommended to run annotation from a set of long (primary) contigs/unitigs,
    where all k-mers have already been deduplicated, especially when annotating a (primary) graph
    in the ``succinct`` representation. In contrast, annotating a ``succinct`` graph from
    separate k-mers (especially not deduplicated) will take orders of magnitude longer.
    The contigs serve as an equivalent non-redundant representation of the k-mer sets and, thus,
    result in the same graph annotation.
    **Thus, in practice,** for large inputs, it is recommended to construct
    individual (canonical) de Bruijn graphs from all read sets, called sample graphs, and
    transform them to contigs. These contig sets are then used instead of the original read
    sets to construct and annotate the joint (primary) graph.

.. _annotate_from_KMC:

Annotate from KMC counters
""""""""""""""""""""""""""
This might depend on the particular graph representation used to store the joint graph.
However, with the ``succinct`` graph representation, it is never efficient to annotate a graph directly
from KMC counters because in their format k-mers are not ordered, which leads to many random k-mer
lookups in the BOSS table.

There is, however, an extra pre-processing step, which makes this task efficiently solvable.
First, one can assemble a graph from the KMC counter (see :ref:`construct_from_KMC`) and extract contigs from it (see :ref:`to_sequences` or :ref:`graph_cleaning`).
Next, annotate the graph using these assembled contigs as a normal FASTA file instead of the original KMC counter.

.. tip::
    Together, :ref:`construct_from_KMC` and :ref:`annotate_from_KMC` provide an efficient algorithm for constructing
    an annotated graph from many input files with sequences (e.g., indexing SRA experiments).
    Namely, this algorithm includes the following steps.

    #. Deduplicate all k-mers in all files with KMC (construct KMC counters, possibly with filtering by abundance)
    #. :ref:`Construct sample graphs from all KMC counters <construct_from_KMC>`
    #. :ref:`Extract contigs <to_sequences>` from each sample graph (possibly *primary* contigs, can also be combined with :ref:`graph cleaning <graph_cleaning>`)
    #. Build a large joint graph from all extracted contigs (possibly, :ref:`in the primary mode <construct_primary_graph>`)

    #. Annotate this joint graph using the same files with contigs


Annotate using custom labels
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

To add a custom annotation label for all k-mers from an input file, add ``--anno-label <LABEL_NAME>`` when annotating the graph.


.. _indexing counts:

Index k-mer counts
^^^^^^^^^^^^^^^^^^
MetaGraph supports indexing k-mer counts (k-mer abundances), e.g., to represent gene expression in RNA-seq data.

The counts can supplement graphs in any representation.
To index with k-mer counts (Counting de Bruijn graph), add ``--count-kmers`` to the annotation command, e.g.::

    metagraph annotate -v -i graph.dbg --anno-filename --count-kmers -p 4 \
                          -o annotation transcripts_1000.fa

If the input sequences are drawn from a KMC output file, the k-mer counts will be drawn from that file. Otherwise, a count of 1 will be added for each k-mer occurrence in the input. This step can be done more efficiently by pre-computing k-mer counts using MetaGraph (see :ref:`annotate_with_precounting` below).

Along with the normal (binary) graph annotation ``annotation.column.annodbg``, this command will also create an
array of corresponding k-mer counts ``annotation.column.annodbg.counts``.
These counts represent how many times each k-mer indexed in ``graph.dbg`` occurs in the input file ``transcripts_1000.fa``.

.. note::
    By default, each count is stored in an 8-bit integer, and all counts greater than 255 are clipped.
    This value, however, can be changed with the flag ``--count-width``, to represent counts greater than 255 or, the other way around,
    clip all large counts when only lowly abundant k-mers are of interest.

All other flags (e.g., ``--separately`` and ``--disk-swap``) described above are also supported similarly as for binary annotations.

The histogram for indexed k-mer counts can be viewed with::

    metagraph stats -a annotation.column.annodbg --print-counts-hist

It is also possible to compute and print quantiles of all indexed counts.
For instance, type the following command to compute the *minimum* non-zero count, as well as the *median* and the *maximum* count::

    metagraph stats -a annotation.column.annodbg --count-quantiles '0 0.5 1'

.. _annotate_with_precounting:

Annotate with pre-counted counts
""""""""""""""""""""""""""""""""
Similarly to the case of simple binary annotations considered above, it is recommended to pre-count k-mers for each annotation
label (typically, sequencing sample) before annotating it. This technique consists in first constructing a *weighted* de Bruijn graph
(see :ref:`construct_weighted_graph` and note that it can be constructed from raw input sequences as well as from pre-computed KMC counters)
and transforming it to contigs with counts associated with their constituting k-mers::

    metagraph transform -v -p 4 --to-fasta -o contigs sample_graph.dbg

Then, the contigs written to ``contigs.fasta.gz`` and the counts associated with their k-mers written to ``contigs.kmer_counts.gz``
can be used when constructing a count-aware graph annotation::

    metagraph annotate -v -i graph.dbg --anno-filename --count-kmers -p 4 \
                          -o annotation contigs.fasta.gz

.. warning::
    If ``contigs.kmer_counts.gz`` is missing, ``metagraph annotate`` warns and tries to read
    counts from the sequence headers. If the first header has no count, it warns again and
    treats each sequence as having count 1. Check that the counts file accompanies the contigs
    before using this workflow to preserve abundances.


Query k-mer presence masks
""""""""""""""""""""""""""

To retrieve a per-k-mer presence/absence mask for each matching label, use::

    metagraph query --query-mode signature ...

Each label in the result is followed by the number of matching k-mers and a run-length
encoded (RLE) bitmask indicating which k-mer positions in the query are present in the
graph under that label.

**RLE format:** ``x<N>o<N>...`` where ``x`` denotes a run of *N* present k-mers and
``o`` denotes a run of *N* absent k-mers. Trailing absent-runs are included so the total
k-mer count equals the sum of all run lengths. For example, for an 8-k-mer query::

    11100110  →  x3o2x2o1   (3 present, 2 absent, 2 present, 1 absent)
    11111111  →  x8         (all 8 k-mers present)
    00000000  →  o8         (no k-mers present)

To get the full binary string instead of RLE, pass ``--verbose-output``::

    metagraph query --query-mode signature --verbose-output ...


Query k-mer counts
""""""""""""""""""

For querying k-mer counts (abundances), for example, to see how highly a gene is expressed in the indexed RNA-seq samples,
the annotation should be transformed to a representation that combines both the binary annotation matrix
(from ``*.column.annodbg``) and the count values (from ``*.column.annodbg.counts``).
For more details, see section :ref:`transform_count_annotations`.

Once the annotation is transformed, k-mer abundances can be queried with::

    metagraph query --query-mode counts ...

Note that if flag ``--query-mode counts`` is not passed, the index will be queried in the default k-mer presence/absence regime.


.. _indexing coordinates:

Index k-mer coordinates
^^^^^^^^^^^^^^^^^^^^^^^
Besides indexing k-mer counts, MetaGraph supports indexing k-mer coordinates, that is, their positions in the source input.
These may represent positions in a genome, positions of a k-mer in a raw SRA experiment (say, each read has 70 k-mers in it;
then the second k-mer of the third read has coordinate 211). Depending on the target application and the final goal, it is
both possible to consider each sequence of the input as a separate label and index the coordinates of its k-mers separately
or, for the other extreme, put everything into a single label and use the annotated coordinates of the k-mers to find the borders
of each indexed sequence in post-processing query results. In all cases, it is possible to reconstruct the original input
from indexes of this kind, which makes this indexing method fully lossless (see more details in paper `<https://pmc.ncbi.nlm.nih.gov/articles/PMC9528980>`_).

.. TODO: mention trace-consistent alignment

To construct a MetaGraph index with k-mer coordinates (represented as a Counting de Bruijn graph), construct a de Bruijn graph
as usual (see :ref:`construct graph`) and then add ``--coordinates`` to the annotation command, e.g.::

    metagraph annotate -v -i graph.dbg --anno-filename --coordinates -p 4 \
                          -o annotation transcripts_1000.fa

Along with the normal (binary) graph annotation ``annotation.column.annodbg``, this command will create an array of corresponding
k-mer coordinates ``annotation.column.annodbg.coords``. Annotation in the ``--anno-header`` mode is also supported. In that case,
a new annotation label will be created for every sequence in the input, and the first coordinate for every starting k-mer
will be re-set to 0 for every sequence. Note, however, that this assumes that all sequence headers in the FASTA file are unique
and do not repeat. If this condition is not met, an error will be returned.

.. _index_header_coords:

Map file coordinates to sequence headers
""""""""""""""""""""""""""""""""""""""""
When indexing coordinates with ``--anno-filename``, one can additionally build a mapping from file-level coordinates
to original sequence headers using ``--index-header-coords``. **This step is what lets callers compute the
fraction of each target sequence covered by a hit**: it produces a ``.seqs`` sidecar file
alongside the annotation so that both ``metagraph query --query-mode coords``
(see :ref:`query_kmer_coordinates`) and ``metagraph align`` (see :ref:`align_nt_coordinates`)
can report per-sequence positions and the per-target sequence length. Without it, both fall back
to file-level coordinates and omit the per-target length.

This is a second ``metagraph annotate`` run: the first run creates the annotation (``*.annodbg`` + ``*.coords``),
and the second run creates only the coordinate-to-header (``CoordToHeader``) mapping (``*.seqs``)::

    # 1) build coordinate-aware annotation (possibly in multiple chunks or with --separately)
    metagraph annotate -v -i graph.dbg --anno-filename --coordinates -p 4 \
                       -o annotation transcripts_1000.fa

    # ... optionally transform annotation to the final query representation
    #     (e.g., row_diff_brwt_coord)

    # 2) build the CoordToHeader mapping ONCE, against the final annotation,
    #    with the FULL set of input FASTAs (in the order matching the final column layout)
    metagraph annotate -v -i graph.dbg --anno-filename --index-header-coords -p 4 \
                       -o annotation transcripts_1000.fa

The second run requires the original sequence input files (FASTA/FASTQ) used for building the annotation.
Pass these files in an order that is consistent with the final transformed annotation used for querying
(for example, ``row_diff_brwt_coord``), so file labels and coordinate offsets stay aligned.
During query, MetaGraph loads ``annotation.seqs`` automatically. Its name is the annotation path without
the ``.<type>.annodbg`` extension. MetaGraph then reports sequence-based hits (header + local coordinate) instead of file-based coordinates.

Each record is named by its whole header, so every header must be non-empty, valid UTF-8 and distinct within
its file; the same header may appear in different files. A file that breaks this is refused, and no ``.seqs``
file is written. ``--header-delimiter`` cannot be combined with ``--index-header-coords``.
Earlier versions accepted repeated headers and merged consecutive records with the same header into one entry.

The ``--index-header-coords`` step is a one-shot run against the final merged annotation. If the annotation
was built in multiple chunks (multiple ``metagraph annotate`` invocations with disjoint FASTA subsets) or
with ``--separately``, run ``--index-header-coords`` once after all annotation/transform steps are complete,
passing every input FASTA in column order. ``metagraph stats --print-col-names`` will show the column order.

The ``.seqs`` file states the label of each of its columns: the name of the file it was made from, exactly as
passed (the label ``--anno-filename`` gives that file). When MetaGraph loads a ``.seqs``, it checks it against the
annotation and refuses to load the index (``query``, ``align`` and ``server_query`` exit with an error naming both
files) when the number of columns differs, when a stated label differs from the annotation's label of that column
(the files were passed in another order, or under another spelling of their paths: pass them as
``metagraph stats --print-col-names`` prints them), or, on ``column_coord`` and ``brwt_coord`` annotations, when a
column holds more coordinates than the ``.seqs`` states k-mers for it. Pass the annotation with ``-a`` to
spot-check the files against it while the mapping is built: each file's column must hold the coordinates of the
file's first and last k-mers that the graph has (gaps of ``N`` are passed over, and a file with no k-mer of the
graph is refused, an empty file included), and the annotation's labels are stated, so that files at another path or
renamed columns pass the check at load. The spot check refuses files passed in another order or from another file
set. A file of the same sequences under other headers passes, and so does a copy cut short after its last probed
k-mer, since that probe bounds the file's k-mers from below only. That the records are those the annotation was made
from rests on passing the files it was built from::

    metagraph annotate --anno-filename --index-header-coords -i graph.dbg \
                       -a annotation.row_diff_brwt_coord.annodbg -o annotation <files in column order>

A ``.seqs`` written by an earlier version states no labels: its number of columns is checked, and its column order
only by the coordinate check on ``column_coord`` and ``brwt_coord``. A ``.seqs`` cut short inside its columns or its
labels is refused. To certify an earlier file, build the mapping again with the current version (with ``-a``) and
check that the new file starts with the old file's bytes and that the labels' marker ``mtg-cols`` follows exactly
where the old file ends (the commands work with GNU and macOS tools)::

    n=$(wc -c < old.seqs)
    head -c "$n" new.seqs | cmp -s - old.seqs \
      && [ "$(tail -c +$((n + 1)) new.seqs | head -c 8)" = mtg-cols ] && echo certified

Then use the new file. ``annotate -a`` loads the graph and the whole annotation; on a shared host, build one
mapping at a time with ``--mmap``. Earlier versions read a ``.seqs`` with labels as before.

All other flags (e.g., ``--separately`` and ``--disk-swap``) described above are also supported similarly as for binary annotations.

.. _query_kmer_coordinates:

Query k-mer coordinates
"""""""""""""""""""""""
Once a coordinate-aware annotation is constructed, it can be transformed into a more memory-efficient representation supporting
querying (see :ref:`transform_coord_annotations` below) and then queried with::

    metagraph query --query-mode coords ...

As the coordinate-aware annotations also contain the information about k-mer abundance, they can be queried to retrieve k-mer counts (simply pass ``--query-mode counts`` instead of ``--query-mode coords``).
Note that if neither ``--query-mode coords`` nor ``--query-mode counts`` is passed, the index will be queried in the default k-mer presence/absence regime.

.. note::
    If a ``.seqs`` coordinate-to-header (``CoordToHeader``) mapping exists next to the loaded annotation, it is used
    automatically by ``metagraph query`` and ``metagraph server_query``. To explicitly disable this
    behavior and keep file-level coordinates in outputs, pass::

        metagraph query --query-mode coords --no-coord-mapping ...

.. note::
    When the ``.seqs`` mapping is in use (see :ref:`index_header_coords`), each hit is annotated
    with the k-mer count of the target sequence it was found in, so callers can compute the
    fraction of the target covered. The count appears after the ``>`` of the bracketed header,
    separated by ``/``::

        0    query1    <seq1>/6:0-1-5    <seq3>/24:1-4:1-0-3

    Here ``seq1`` has 6 k-mers total and was hit at target k-mer coords ``1..5`` starting at
    query k-mer position ``0`` (positions are k-mer-indexed and 0-based; each ``pos-first-last``
    triplet describes one matched run).

    In JSON output the same number is exposed as the ``kmers_in_target`` field next to
    ``kmer_coords``. The target sequence's nucleotide length is ``kmers_in_target + k - 1``.

    Targets hit at multiple positions produce multiple ``pos-first-last`` triplets. For an
    actual fraction-of-target-covered figure, take the **union** of the k-mer positions
    those triplets cover (merging any overlaps) and divide by ``kmers_in_target``.

.. _align_nt_coordinates:

Align nucleotide coordinates
""""""""""""""""""""""""""""
``metagraph align`` also reports per-target-sequence coordinates when the index is
coordinate-aware and a ``.seqs`` mapping is present (same setup as for query, see
:ref:`index_header_coords`). Unlike the query-side output, align coordinates are
**1-based inclusive nucleotide positions on the target** (not k-mer indices), to match
the alignment length given by the CIGAR.

The last TSV column of each alignment is a semicolon-separated list of
``<header>/<nt_length>:<start>-<end>`` entries. Multiple ``:<start>-<end>`` ranges after the
same header correspond to multiple alignment positions for the same target::

    q1    GCTAGCTA    +    GCTAGCTA    26    8    8=    0    seq2/16:1-8:5-12:9-16

Here ``seq2`` is 16 nt long and the 8 nt query matched it at three different starting positions.

In JSON output (``--json``) the same information appears as ``annotation.labels[]``::

    "annotation": {
      "cigar": "8=",
      "labels": [{"sample": "seq2", "nt_length": 16, "nt_coords": "1-8:5-12:9-16"}],
      "ref_sequence": "GCTAGCTA"
    }

The fraction of the target covered by a given alignment range is ``(end - start + 1) / nt_length``.
When a target carries multiple ranges, take the **union** of their nt positions (overlapping ranges
should be merged) — not the sum of individual spans — before dividing by ``nt_length``.

.. note::
    By default the JSON output omits the bulky VG-style ``path.mapping[]`` object
    (one entry per visited graph node, duplicating the edit script already in
    ``cigar``). Pass ``--align-output-path`` to include it for VG/Cactus interop.

.. _transform annotation:

Transform annotation
^^^^^^^^^^^^^^^^^^^^

To enhance the query performance and reduce the memory footprint, annotations can be converted to other representations.

There are several different annotation representations available in MetaGraph (see the possible values for flag ``--anno-type`` in ``metagraph transform_anno``).
For instance, ``Rainbowfish`` can be used to achieve a very fast query speed, but it can
be applied only to relatively small problem instances (about 100 GB) because of the limited
compression performance and the complexity of the construction algorithm.
In contrast, ``RowDiff<Multi-BRWT>`` typically achieves
the best compression while still providing a good query performance, and thus, it is
recommended for very large problem instances.
Finally, ``RowDiff<RowSparse>`` provides a good trade-off between the query speed and compression performance.

Convert annotation to Rainbowfish
"""""""""""""""""""""""""""""""""

The conversion to Rainbowfish consists of two steps.

1. First, convert the column-compressed annotation to the row-major representation::

    find . -name "*.column.annodbg" | metagraph transform_anno -v \
                                                 --anno-type row \
                                                 -o annotation

2. Then, transform the row-major annotation to the compressed Rainbowfish representation::

    metagraph transform_anno -v --anno-type rbfish \
                                -o annotation \
                                annotation.row.annodbg


.. _to_multi_brwt:

Convert annotation to Multi-BRWT
""""""""""""""""""""""""""""""""
The conversion to ``Multi-BRWT`` can be done either

*   with a single command, e.g.::

        find . -name "*.column.annodbg" | metagraph transform_anno -v -p 18 --anno-type brwt \
                                                        --greedy -o anno

*   or with pre-computing a column clustering with::

        find . -name "*.column.annodbg" | metagraph transform_anno -v -p 18 --anno-type brwt \
                                                        --linkage --greedy -o linkage.txt

    and next converting the annotation to Multi-BRWT according to the pre-computed clustering (linkage)::

        find . -name "*.column.annodbg" | metagraph transform_anno -v -p 18 --anno-type brwt \
                                                        --linkage-file linkage.txt -o anno

.. note::
    If the clustering is too slow, it probably means it uses too many subsampled rows. In this case, consider
    changing the value passed with flag ``--subsample <INT>``. The 1M rows subsampled by default are usually enough
    even for very large annotations. Increasing this value usually does not lead to any significantly better compression.

.. note::
    Rough RAM requirements of the two stages above:

    *   computing the column clustering (linkage) needs about ``8*N*R + 6*N^2`` bytes by default,
        where ``N`` is the number of columns (labels) and ``R`` the number of sampled set bits per
        column (flag ``--subsample``, 1M by default). Each sampled position takes 8 bytes. With
        ``--subsample-rows``, each column keeps a bit vector of ``R`` rows instead, so this term is
        about ``N*R/8`` bytes;
    *   constructing the Multi-BRWT needs about ``M*V/8 + Size(BRWT)`` bytes, where ``M`` is the
        number of rows in the annotation and ``V`` the number of nodes processed in parallel
        (flag ``--parallel-nodes``).

Finally, the internal structure of the BRWT tree can be relaxed (which is always recommended to do) to increase
the arity of its internal nodes and enhance the compression::

    metagraph relax_brwt -v -p 18 -o anno_relaxed anno.brwt.annodbg

.. note::
    By default, ``metagraph transform_anno --anno-type brwt`` uses disk swap for temporary files created for each annotation
    column (label), which might be inappropriate when the number of columns is too large (around a million or more).
    In such cases, pass an additional flag ``--disk-swap ""`` to compute everything in-memory without creating temp files.

.. _to_row_diff_brwt:

Convert annotation to RowDiff<Multi-BRWT>
"""""""""""""""""""""""""""""""""""""""""
The conversion to ``RowDiff<Multi-BRWT>`` is done in two steps.

1.  Transform annotation columns ``*.column.annodbg`` to ``row_diff`` in three stages::

        mkdir ./rd_columns

        find . -name "*.column.annodbg" | metagraph transform_anno -v -p 36 \
                                            --anno-type row_diff --row-diff-stage 0 \
                                            -i graph.dbg --mem-cap-gb 300 -o ./rd_columns/out

        find . -name "*.column.annodbg" | metagraph transform_anno -v -p 36 \
                                            --anno-type row_diff --row-diff-stage 1 \
                                            -i graph.dbg --mem-cap-gb 300 -o ./rd_columns/out

        find . -name "*.column.annodbg" | metagraph transform_anno -v -p 36 \
                                            --anno-type row_diff --row-diff-stage 2 \
                                            -i graph.dbg --mem-cap-gb 300 -o ./rd_columns/out

    Note that this requires to pass the graph ``graph.dbg`` as well in order to derive the topology for the diff-transform.

    The value for flag ``-o`` should contain a file name in a directory where the transformed columns
    need to be written to. E.g., for ``./rd_columns/out`` as here, the outputs will be written to ``./rd_columns/``.
    However, the exact filenames will be derived from the file names of the input columns.

    .. tip::
        We strongly recommend writing outputs to a new directory (e.g., ``./rd_columns``) to avoid mistakes.

2.  Transform the diff-transformed columns ``*.row_diff.annodbg`` to ``Multi-BRWT``::

        find . -name "*.row_diff.annodbg" | metagraph transform_anno -v -p 18 \
                                                        -i graph.dbg \
                                                        --anno-type row_diff_brwt \
                                                        --greedy -o annotation
        metagraph relax_brwt -v -p 18 \
                             --relax-arity 32 \
                             -o annotation_relaxed \
                             annotation.row_diff_brwt.annodbg

    Also see the above paragraph :ref:`to_multi_brwt` for other options.


.. _to_row_diff_sparse:

Convert annotation to RowDiff<RowSparse>
"""""""""""""""""""""""""""""""""""""""""
The conversion to ``RowDiff<RowSparse>`` is similar to :ref:`to_row_diff_brwt`. The first step is the same.
In the second step, the diff-transformed columns ``*.row_diff.annodbg`` are converted to ``RowSparse``::

        find . -name "*.row_diff.annodbg" | metagraph transform_anno -v -p 18 \
                                                        -i graph.dbg \
                                                        --anno-type row_diff_sparse -o annotation


.. _transform_count_annotations:

Convert count-aware annotations
"""""""""""""""""""""""""""""""

Converting a graph annotation supplemented with k-mer counts (``*.column.annodbg`` + ``*.column.annodbg.counts``)
to Int-Multi-BRWT (``int_brwt``) is done exactly the same way as converting a binary annotation to Multi-BRWT (see :ref:`to_multi_brwt`),
with simply replacing ``--anno-type brwt`` with ``--anno-type int_brwt``::

    metagraph transform_anno --anno-type int_brwt --greedy ...

.. warning::
    Write the row-diff output to a new directory. Count and coordinate transforms reuse the
    input filenames and can overwrite the original columns if the directories are the same.

For converting to RowDiff<Int-Multi-BRWT> (``row_diff_int_brwt``), perform the same steps as when
:ref:`converting to RowDiff\<Multi-BRWT\> <to_row_diff_brwt>` with the following exceptions.
First, an additional flag ``--count-kmers`` has to be passed on step 1 (the row-diff transform).
Second, on step 2, delta-transformed columns have file extension ``.column.annodbg`` and not ``.row_diff.annodbg``.
These columns should be passed to the ``metagraph transform_anno --anno-type row_diff_int_brwt`` command.
The corresponding transformed delta counts will be loaded automatically::

    metagraph annotate --count-kmers -o annotation ...

    mkdir ./rd_columns

    find . -name "*.column.annodbg" | metagraph transform_anno -v -p 36 \
                                        --anno-type row_diff --row-diff-stage 0 \
                                        -i graph.dbg --mem-cap-gb 300 -o ./rd_columns/out \
                                        --count-kmers

    find . -name "*.column.annodbg" | metagraph transform_anno -v -p 36 \
                                        --anno-type row_diff --row-diff-stage 1 \
                                        -i graph.dbg --mem-cap-gb 300 -o ./rd_columns/out \
                                        --count-kmers

    find . -name "*.column.annodbg" | metagraph transform_anno -v -p 36 \
                                        --anno-type row_diff --row-diff-stage 2 \
                                        -i graph.dbg --mem-cap-gb 300 -o ./rd_columns/out \
                                        --count-kmers

    find ./rd_columns/ -name "*.column.annodbg" | metagraph transform_anno -v -p 36 \
                                        --anno-type row_diff_int_brwt \
                                        -i graph.dbg --mem-cap-gb 300 -o ./transformed

For further examples on real data, see `<https://github.com/ratschlab/counting_dbg/blob/master/scripts.md#index-with-k-mer-counts>`_.

.. _transform_coord_annotations:

Convert coordinate-aware annotations
""""""""""""""""""""""""""""""""""""
Conversion to ``column_coord`` is straightforward.

Conversion to ``brwt_coord`` is analogous to ``brwt`` and ``int_brwt``.

.. warning::
    Write the row-diff output to a new directory. Count and coordinate transforms reuse the
    input filenames and can overwrite the original columns if the directories are the same.

Conversion to RowDiff<Tuple-Multi-BRWT> (``row_diff_brwt_coord``) is analogous to ``row_diff_brwt``, where an additional flag ``--coordinates`` has to be passed to the ``transform_anno`` stages. Also, on step 2, delta-transformed columns have file extension ``.column.annodbg`` and not ``.row_diff.annodbg``.
These columns should be passed to the ``metagraph transform_anno --anno-type row_diff_brwt_coord`` command.
The corresponding transformed coordinates will be loaded automatically::

    metagraph annotate --coordinates -o annotation ...

    mkdir ./rd_columns

    find . -name "*.column.annodbg" | metagraph transform_anno -v -p 36 \
                                        --anno-type row_diff --row-diff-stage 0 \
                                        -i graph.dbg --mem-cap-gb 300 -o ./rd_columns/out \
                                        --coordinates

    find . -name "*.column.annodbg" | metagraph transform_anno -v -p 36 \
                                        --anno-type row_diff --row-diff-stage 1 \
                                        -i graph.dbg --mem-cap-gb 300 -o ./rd_columns/out \
                                        --coordinates

    find . -name "*.column.annodbg" | metagraph transform_anno -v -p 36 \
                                        --anno-type row_diff --row-diff-stage 2 \
                                        -i graph.dbg --mem-cap-gb 300 -o ./rd_columns/out \
                                        --coordinates

    find ./rd_columns/ -name "*.column.annodbg" | metagraph transform_anno -v -p 36 \
                                        --anno-type row_diff_brwt_coord \
                                        -i graph.dbg --mem-cap-gb 300 -o ./transformed

Additionally, one can convert the delta-transformed columns with coordinates (after step ``--anno-type row_diff --coordinates``)
directly to the ColumnCompressed format (``row_diff_coord``), equivalent to ``row_diff_brwt_coord`` with the arity set to infinity,
that is, all leaves (original labels) directly connected to the root of the BRWT tree.

For further examples on real data, see `<https://github.com/ratschlab/counting_dbg/blob/master/scripts.md#index-with-k-mer-counts>`_.

Move an annotation to another graph with the same k-mers
""""""""""""""""""""""""""""""""""""""""""""""""""""""""
A ``brwt`` or ``row_diff_brwt`` annotation can be moved to another graph with the same k-mers, such as an SSHash graph built from the unitigs of a succinct graph.
This avoids annotating the new graph again from the input sequences.
Both graphs must be in ``basic`` mode, or the old graph in ``primary`` mode and the new one an SSHash graph built with ``--mode primary``.
In the second case, build the SSHash graph from the contigs of the old graph (``transform --to-fasta``), so that both store every k-mer in the same orientation.
Pass the graph that the annotation was built for with ``--remap-graph`` and the new graph with ``-i``::

    metagraph transform_anno -v -p 36 --remap-graph graph.dbg -i graph.sshashdbg \
                             -o moved annotation.row_diff_brwt.annodbg

The result keeps the labels and the relations of every k-mer, and without conversion also the BRWT tree.
Rows without a k-mer, such as the dummy nodes of a succinct graph, are dropped.
The command stops with an error if the graphs differ in any k-mer.
For ``row_diff_brwt``, it also stops if a row that is not an anchor would lose its successor.

A ``row_diff_brwt`` annotation can be converted to ``row_diff_flat`` or ``row_diff_disk`` in the same run with ``--anno-type``.
This skips writing and loading the intermediate ``row_diff_brwt`` file::

    metagraph transform_anno -v -p 36 --remap-graph graph.dbg -i graph.sshashdbg \
                             --anno-type row_diff_disk -o moved annotation.row_diff_brwt.annodbg

The command saves the matching of rows as ``moved.rowmap``.
A repeated run with the same output name reuses this file and skips matching the rows again.
Before reusing it, the command checks a sample of rows against both graphs and stops if they no longer match.
Delete the file after changing either graph.
The row map is built in ``moved.rowmap`` and read from it without loading it whole into memory.
Building it needs temporary files of about twice its size, in the output directory or in the directory passed with ``--disk-swap``.
Pass ``--disk-swap ""`` to build and keep the row map in memory instead, which avoids the temporary files.

If the new graph is not built yet, convert the old graph with ``transform --graph sshash``.
It writes the SSHash graph and the row map, so the remap skips matching the rows::

    metagraph transform -v -p 36 --graph sshash -o moved graph.dbg
    metagraph transform_anno -v -p 36 --remap-graph graph.dbg -i moved.sshashdbg \
                             -o moved annotation.row_diff_brwt.annodbg

The first command writes ``moved.sshashdbg`` and ``moved.rowmap``.
It keeps the mode of the old graph, which must be ``basic`` or ``primary``.
The contigs go to a temporary file in the output directory or in the directory passed with ``--disk-swap``.

To build the SSHash graph in a separate step, for example on another machine, write the row map together with the contigs::

    metagraph transform -v -p 36 --to-fasta --row-map -o moved graph.dbg
    metagraph build -v -p 36 --graph sshash -k 31 -o moved moved.fasta.gz

Pass the ``-k`` of the old graph.
This row map is valid only for an SSHash graph built from exactly ``moved.fasta.gz``.
For a graph in ``primary`` mode, build the SSHash graph with ``--mode primary``.

.. _query_index:

Query index
-----------

Using Command Line Interface
^^^^^^^^^^^^^^^^^^^^^^^^^^^^
To query a MetaGraph index (graph + annotation) using the command line interface (CLI), run ``metagraph query``, e.g.::

    metagraph query -i graph.dbg \
                    -a annotation.column.annodbg \
                    --min-kmers-fraction-label 0.1 \
                    transcripts_1000.fa

For alignment, see ``metagraph align``. When the index is coordinate-aware and a ``.seqs`` mapping is loaded,
alignments include per-target-sequence positions and lengths so the fraction of each target covered
can be derived directly from the output — see :ref:`align_nt_coordinates`.

To load up a MetaGraph index in server mode for querying it with the Python API or via HTTP requests, run::

    metagraph server_query -i graph.dbg \
                           -a annotation.column.annodbg \
                           --port <PORT> \
                           --parallel <NUM_THREADS>

With the ``/search`` result cache off (``--cache-size 0``), a ``/search`` whose client is gone
stops starting work. The client counts as gone once its close, reset or half-close of the
connection has reached the server, or once the server's own 15-minute content timeout has
closed the connection. From then on, the request starts no further query sequence, batch or
graph pair. A query sequence already running finishes; a batch or graph pair already running
skips the sequences it has not started, and a batch still aligning skips its remaining
alignments and its query graph. The server writes nothing, closes the connection and logs one
line (``<p>`` counts the graph pairs of which at least one query sequence started)::

    [Server] Request <id>: client gone, /search stopped: <r> of <n> records started, <p> of <P> pairs started; no response written

A client that keeps its connection open in both directions until the answer has arrived sees
no change. A client or TCP-level forwarder that shuts down its sending side once the request is
sent (for example ``nc -N``, ``socat`` or ``ssh -L``) counts as gone, so a server with
``--cache-size 0`` sends it no response, unless all of the request's work had already started
when the half-close arrived. nginx's HTTP proxying does not half-close its upstream
connections.

The content timeout runs on the HTTP server's threads: while all of them are busy with long
requests, it fires late, or only once one of them is free. A client that vanishes without its
close or reset reaching the server (a network drop, an expired NAT entry) is not seen as gone
until then.

With the cache on (the default), a gone client stops nothing: the search runs to its end and
stores its answer if it fits in the cache, so a retry of the same request is answered from the
cache while the cache retains it.

.. _configured_pair_id:

Pair identifiers in server responses
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Response records that identify a configured graph/annotation pair carry its ``graph`` name
and ``pair_id``. The ID distinguishes pairs that share a name. For example:

.. code-block:: json

    {"graph": "refseq", "pair_id": "n1-0c8ac32d-6ec3-5dc6-85c0-6993b9c02020"}

``pair_id`` is ``n1-`` followed by a lowercase UUIDv5. It identifies the exact graph name,
configured graph path and configured annotation path. The encoding preserves every UTF-8
byte, including case and path spelling. It applies no Unicode or path normalization and
resolves no symlinks. Renaming a configured pair changes its ID. Replacing file contents
without changing those names leaves its ID unchanged. Content verification needs a separate
fingerprint.

The ID is deterministic public metadata. Treat it as an identifier, never as a credential.
A request can also name a pair by it: a ``pairs`` object or a capabilities probe
(``?pair_id=``) takes ``pair_id`` in place of the pair's paths, never beside them.
``POST /search`` selects by ``graphs`` only: it ignores a ``pair_id`` and searches every pair of
the names, so read each row's ``pair_id``. No response states a configured path, apart from
master's ``graph.filename`` and ``annotation.filename`` in a single-graph server's ``GET /stats``,
the two files' basenames. The server's start-up log names each pair's ID with its two paths.

.. _search_cut_statements:

Search result limits and pair identity
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For each query sequence, ``POST /search`` returns ``results`` and a ``cuts`` array in every mode:
match count, abundance sum, presence signature, k-mer counts and coordinates. ``metagraph query
--json`` states the same ``cuts`` for each record, except in the labels mode, which applies no
label limit. Each cut describes one configured pair, including a pair with no matching labels.

.. code-block:: json

    {"cuts": [{
      "graph": "shared", "pair_id": "n1-4018747a-c7fb-5096-8c3f-67a85618f56d",
      "index_fp": null, "matched": 3, "returned": 1, "complete": false,
      "nth_score": 9, "tied": 3, "tied_returned": 1
    }]}

.. list-table::
   :header-rows: 1

   * - Field
     - Meaning
   * - ``matched``
     - Labels passing the query filters before the ``top_labels`` limit.
   * - ``returned``
     - Labels kept by that limit for this pair.
   * - ``complete``
     - Whether ``returned`` equals ``matched``.
   * - ``nth_score``
     - The last kept label's matching k-mer count when the limit drops labels and keeps at least one. Otherwise ``null``.
   * - ``tied``
     - Labels with that matching k-mer count before the limit, or zero when ``nth_score`` is ``null``.
   * - ``tied_returned``
     - Labels with that count kept by the limit, or zero when ``nth_score`` is ``null``.

On an annotation with k-mer counts, labels with the same matching k-mer count are ordered by
their median abundance, and the cut also states ``nth_median`` and ``tied_same_median``. A record
that the answer's memory bound refuses on one pair (the request's ``partial_refusal``) returns no
rows there, and its cut states ``refused`` beside ``matched``. ``complete`` refers to this pair's
label limit only.

On a server with a list of graphs, each result row and cut also carries ``graph`` and ``pair_id``.
Use both fields to associate rows with their cut. The :ref:`opaque pair ID <configured_pair_id>`
distinguishes pairs sharing a graph name. On a single-index server, rows omit these pair tags,
and cuts carry ``null`` for them.

Using Python API
^^^^^^^^^^^^^^^^
See :ref:`api`


Column operations
-----------------
MetaGraph supports operations aggregating multiple annotation columns to compute statistics
for the k-mers and their counts, e.g.::

    metagraph transform_anno --aggregate-columns -o out \
                                --min-count 2 --max-count 2 \
                                A.column.annodbg \
                                B.column.annodbg

to construct a new annotation column ``out.column.annodbg`` which computes AND between columns A and B.

Despite the simplistic appearance of this command, it can also compute many other complex operations.
Below we provide a few common examples of such aggregating operations.

Examples
^^^^^^^^
1. Select all "unique" k-mers, that is, appearing only in a single annotation column among columns in annotation ``annotation.column.annodbg``::

    metagraph transform_anno --aggregate-columns -o out \
                             --max-count 1 annotation.column.annodbg

2. Select all "common" k-mers, that is, appearing in at least 95% of annotation columns::

    metagraph transform_anno --aggregate-columns -o out \
                             --min-fraction 0.95 annotation.column.annodbg

.. note::
    This command (``metagraph transform_anno --aggregate-columns ...``) only supports annotations
    in the ColumnCompressed format, that is, constructed by the ``metagraph annotate`` command.
    If the input columns have associated counts (e.g., constructed with ``metagraph annotate --count-kmers ...``),
    they can be loaded and used by the aggregator as well.

Aggregating function
^^^^^^^^^^^^^^^^^^^^
In general, the following formula is used for aggregation:

.. math::

    \text{min-count} <= \sum_i 1\{\text{min-value} <= c_i <= \text{max-value}\} <= \text{max-count},

where :math:`c_i` is the count for the current k-mer (see :ref:`indexing counts`).
If no counts are associated with the column, :math:`c_i = 1` for every set bit and :math:`0` otherwise.
If this sum falls within specified :math:`\text{min-count}` and :math:`\text{max-count}`, the bit in the aggregated column
for this k-mer is set to 1, and the value of the sum is written as the count associated with that bit.

In other words, the output aggregated column is always supplemented with a count vector, which can be
interpreted as normal k-mer counts.
For instance, consider the following example.

1. Suppose, first we want to compute in how many columns each k-mer occurs::

    metagraph transform_anno --aggregate-columns -o out annotation.column.annodbg

2. Then we can inspect the histogram of k-mer frequencies to, say, find an appropriate threshold for maximum frequency::

    metagraph stats -a out.column.annodbg --print-counts-hist

3. Finally, after inspecting the histogram and selecting a reasonable threshold (suppose, we decided to filter out all k-mers that occur in more than 10 columns), we can apply it to the aggregated column as to a normal original column with counts::

    metagraph transform_anno --aggregate-columns -o rare_kmers \
                             --max-value 10 out.column.annodbg

which generates the final column ``rare_kmers.column.annodbg`` with the mask indicating all k-mers occurring in 10 or fewer input columns in the original file ``annotation.column.annodbg``.

.. _memory_mapping:

Memory mapping
--------------

When dealing with large graphs and annotations, they can be loaded with memory mapping -- just
add the ``--mmap`` flag to any ``metagraph`` command, e.g.::

    metagraph stats --mmap graph.dbg

    metagraph transform_anno --mmap \
                --rename-cols rename_rules.txt \
                -o renamed \
                annotation.row_diff_brwt.annodbg

    metagraph query --mmap \
                -i graph.dbg \
                -a annotation.column.annodbg \
                --min-kmers-fraction-label 0.1 \
                transcripts_1000.fa

Most graph and annotation representations support memory mapping, which lets the OS load pages as they are accessed. Resident memory
and query latency depend on the working set and the filesystem cache.

.. attention:: For the efficient use of memory mapping, the data needs to be stored on a fast SSD or
    NVME disk. Spinning disks are not recommended (unless ``--mmap`` is used for simple stats checks).
