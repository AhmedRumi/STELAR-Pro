#pragma once
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <functional>
#include <istream>
#include <limits>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>
namespace stelar {
struct CudaMemoryError : std::runtime_error {
    using std::runtime_error::runtime_error;
};
using Id = uint32_t;
constexpr Id none = std::numeric_limits<Id>::max();
using Bits = std::vector<uint64_t>;
using Score = unsigned __int128;
enum class Intersection { I1, I2 };
void trim(Bits &);
Bits singleton(Id);
Bits full_set(size_t);
Bits set_union(const Bits &, const Bits &);
Bits set_difference(const Bits &, const Bits &);
Bits set_intersection(const Bits &, const Bits &);
bool contains(const Bits &, Id);
bool subset(const Bits &, const Bits &);
uint32_t cardinality(const Bits &);
uint32_t intersection_size(const Bits &, const Bits &);
std::vector<Id> members(const Bits &);
std::string score_string(Score);
struct Registry {
    std::vector<std::string> names;
    std::unordered_map<std::string, Id> ids;
    Id add(const std::string &);
    Id find(const std::string &) const;
    size_t size() const {
        return names.size();
    }
};
enum Event : uint8_t { LEAF = 0, SPECIATION = 1, DUPLICATION = 2 };
struct Node {
    Id parent = none, child = none, next = none, taxon = none;
    uint32_t lo = 0, hi = 0;
    Event event = LEAF;
};
struct Tree {
    std::vector<Node> nodes;
    Id root = none;
    std::vector<Id> leaves;
    Bits missing;
    bool scoped = false;
    Id add_leaf(Id);
    Id add_internal(const std::vector<Id> &, Event = SPECIATION);
    std::vector<Id> children(Id) const;
    std::vector<Id> postorder() const;
    void index();
    void compact();
    bool binary() const;
    Bits taxa() const;
};
Tree parse_newick(const std::string &, Registry &, bool register_names = true,
                  bool strip_copy_suffix = true);
std::vector<Tree> read_trees(const std::string &, Registry &, bool register_names = true,
                             bool strip_copy_suffix = true);
// A stream read in large blocks, for scanners that look at every character
// but copy the ordinary ones in runs.
class CharBlocks {
    std::istream &in_;
    std::vector<char> data_;
    size_t at_ = 0, size_ = 0;

  public:
    explicit CharBlocks(std::istream &in, size_t bytes = size_t(1) << 22)
        : in_(in), data_(std::max<size_t>(1, bytes)) {}
    // Characters are available at data()[at()] up to data()[size()];
    // false at the end of the stream.
    bool fill() {
        if (at_ < size_)
            return true;
        in_.read(data_.data(), std::streamsize(data_.size()));
        size_ = size_t(in_.gcount());
        at_ = 0;
        return size_ > 0;
    }
    const char *data() const { return data_.data(); }
    size_t at() const { return at_; }
    size_t size() const { return size_; }
    void skip(size_t count) { at_ += count; }
    // istream::peek: the next character, or -1 at the end.
    int peek() {
        return fill() ? static_cast<unsigned char>(data_[at_]) : -1;
    }
};
// Splits a stream into tree texts exactly as read_trees_each does: a text runs
// to a ';' outside quotes and comments, inclusive. next() is false at the end
// of the stream, leaving any unterminated remainder in `text`.
class TreeTexts {
    CharBlocks blocks_;

  public:
    explicit TreeTexts(std::istream &in, size_t bytes = size_t(1) << 22) : blocks_(in, bytes) {}
    bool next(std::string &text) {
        text.clear();
        bool quoted = false;
        int comment = 0;
        while (blocks_.fill()) {
            const char *begin = blocks_.data() + blocks_.at(), *end = blocks_.data() + blocks_.size();
            const char *p = begin;
            while (p < end && *p != '\'' && *p != '[' && *p != ']' && *p != ';')
                ++p;
            text.append(begin, p);
            blocks_.skip(size_t(p - begin));
            if (p == end)
                continue;
            const char c = *p;
            blocks_.skip(1);
            text += c;
            if (c == '\'' && !comment) {
                if (quoted && blocks_.peek() == '\'') {
                    text += '\'';
                    blocks_.skip(1);
                    continue;
                }
                quoted = !quoted;
            }
            if (!quoted) {
                if (c == '[')
                    ++comment;
                else if (c == ']')
                    --comment;
                if (c == ';' && !comment)
                    return true;
            }
        }
        return false;
    }
};
// The trees of a file one at a time, in read_trees' order, until `each`
// returns false.
void read_trees_each(const std::string &, Registry &, const std::function<bool(Tree &&)> &each,
                     bool register_names = true, bool strip_copy_suffix = true);
// read_trees_each with windows of trees parsed in parallel: the same trees, in
// the same order, and the same species identifiers.
void read_trees_each_parallel(const std::string &, Registry &, int threads,
                              const std::function<bool(Tree &&)> &each);
std::vector<Tree> read_trees_parallel(const std::string &, Registry &, int threads);
std::string newick(const Tree &, const Registry &, bool event_tags = false);
Tree restrict_tree(const Tree &, const std::vector<int> &);
std::vector<Tree> restrict_genes(const std::vector<Tree> &, const std::vector<Id> &, size_t,
                               int threads = 1);
// Gene trees by family index, either held as Tree objects or rebuilt one at a
// time from a compact form, so that a caller that walks the families one by
// one never needs all of them at once.
class GeneTrees {
  public:
    virtual ~GeneTrees() = default;
    virtual size_t size() const = 0;
    virtual size_t node_count(size_t) const = 0;
    // Tree t: the held tree, or one rebuilt into scratch.
    virtual const Tree &get(size_t, Tree &scratch) const = 0;
};
class HeldGeneTrees final : public GeneTrees {
    const std::vector<Tree> &genes_;

  public:
    explicit HeldGeneTrees(const std::vector<Tree> &genes) : genes_(genes) {}
    size_t size() const override {
        return genes_.size();
    }
    size_t node_count(size_t t) const override {
        return genes_[t].nodes.size();
    }
    const Tree &get(size_t t, Tree &) const override {
        return genes_[t];
    }
};
struct Config {
    Intersection intersection = Intersection::I2;
    int mode = 1, threads = 1, seeds = 2, rounds = 4;
    int64_t seed = 0xDEADBEEFCAFE;
    enum Compute { AUTO, CPU, GPU } compute = AUTO;
    bool gpu_strict = false, exhaustive = false, cross_tree = false, prune = true,
         score_only = false, quiet = false;
    int verbosity = 1;
    std::string score_type = "auto";
    std::string input, output, log_file, taxa_file, gene_map, astral_executable, score_tree;
    std::string dump_clusters, dump_completed, completion_method = "similarity";
    bool keep_polytomy = false, autocomplete = false, no_gpu_batch = false;
    int gpu_batch_size = 0, gpu_batches = 0, gpu_tile = 512, gpu_sim_cap_mb = 0,
        gpu_treewalk_cap_mb = 0; // No fixed similarity/placement cap; budget from free VRAM.
    double gpu_occupancy = .75, gpu_control = 0, gpu_progress = 0;
    int gpu_dp_cap = 10000000, gpu_dp_steps = 8;
    double gpu_dp_progress = 0;
    std::unordered_map<std::string, std::string> options;
    bool option(const std::string &s) const {
        return options.count(s);
    }
};
void log(const Config &, const std::string &);
void parallel_for(size_t, int, const std::function<void(size_t)> &);
// Bytes of RAM this process can still take now: MemAvailable, lowered to the
// room left under a cgroup memory limit (a container sees the host's
// /proc/meminfo). 0 when neither can be read.
size_t available_memory_bytes();
struct JavaRandom {
    uint64_t state;
    explicit JavaRandom(int64_t s) : state((uint64_t(s) ^ 0x5DEECE66DULL) & ((1ULL << 48) - 1)) {}
    uint32_t next(int);
    int next_int(int);
    int64_t next_long();
    void shuffle(std::vector<Id> &);
};
// Shared immutable occurrence indexes. Rows exist only for observed species,
// not for every taxon in the global registry. No node graph is retained.
struct IndexedTree {
    std::vector<Id> leaves, taxa, offsets, positions, previous;
    explicit IndexedTree(std::vector<Id>);
    bool contains(Id, uint32_t, uint32_t, bool complement = false) const;
};
struct RangeSpan { uint32_t lo, hi; };
struct IndexedRange {
    Id tree;
    uint32_t lo, hi, count, range_offset = 0, range_count = 0, complement = 0;
};
struct SetFingerprint {
    std::array<uint64_t, 2> sums{{0, 0}}, xors{{0, 0}};
    uint32_t count = 0;
};
SetFingerprint indexed_fingerprint(const std::vector<Id> &);
class SetPool {
  public:
    explicit SetPool(Intersection mode = Intersection::I1) : mode_(mode) {}
    bool indexed() const { return mode_ == Intersection::I2; }
    struct Record {
        uint64_t offset;
        uint32_t words, count;
    };
    Id intern(const Bits &);
    Id find(const Bits &) const;
    Bits bits(Id) const;
    Id intern_range(const std::shared_ptr<const IndexedTree> &, uint32_t, uint32_t,
                    bool, const SetFingerprint &);
    Id intern_ranges(const std::shared_ptr<const IndexedTree> &,
                     const std::vector<RangeSpan> &, bool, const SetFingerprint &);
    // The interned set equal to a range of a source tree, or none. Read-only,
    // so lookups may run concurrently while nothing is interned.
    Id find_range(const IndexedTree &, uint32_t, uint32_t, const SetFingerprint &) const;
    // The set with this fingerprint when it is the only one in the pool that
    // has it, else none (no such set, or several to tell apart by members).
    Id only_with(const SetFingerprint &) const;
    Id find_difference(Id parent, Id child) const;
    std::vector<Id> member_ids(Id) const;
    // Calls visit(taxon) once for each species of the set without allocating.
    // Bitset sets are visited in increasing order, I2 sets in source-leaf
    // order (member_ids sorts them).
    template <class Visit> void visit_members(Id, Visit &&) const;
    bool contains(Id, Id taxon) const;
    uint64_t first_hash(Id) const;
    // End canonical construction and release hashing-only tables. Membership
    // indexes remain alive for weights and tree reconstruction.
    void freeze();
    bool frozen() const { return frozen_; }
    std::vector<std::shared_ptr<const IndexedTree>> indexed_trees;
    std::vector<IndexedRange> range_records;
    std::vector<RangeSpan> ranges;
    std::vector<SetFingerprint> fingerprints;
    uint32_t count(Id i) const {
        return records.at(i).count;
    }
    uint32_t intersect(Id, const SetPool &, Id) const;
    const uint64_t *data(Id i) const {
        if (indexed())
            throw std::logic_error("I2 sets use indexed ranges, not bitset storage");
        return arena.data() + records[i].offset;
    }
    std::vector<Record> records;
    std::vector<uint64_t> arena;

  private:
    Intersection mode_;
    bool frozen_ = false;
    std::unordered_map<const IndexedTree *, Id> indexed_tree_ids;
    void indexed_rehash(size_t);
    Id find_indexed_members(const std::vector<Id> &) const;
    Id intern_indexed(const std::shared_ptr<const IndexedTree> &,
                      const RangeSpan *, size_t, bool, const SetFingerprint &);
    bool equal_indexed(Id, const IndexedTree &, const RangeSpan *, size_t, bool) const;
    friend struct CandidateSpace;
    std::vector<Id> slots;
    void rehash(size_t);
};
template <class Visit> void SetPool::visit_members(Id id, Visit &&visit) const {
    if (!indexed()) {
        const Record &record = records[id];
        const uint64_t *words = arena.data() + record.offset;
        for (uint32_t w = 0; w < record.words; ++w)
            for (uint64_t word = words[w]; word; word &= word - 1)
                visit(static_cast<Id>(64 * w + __builtin_ctzll(word)));
        return;
    }
    const IndexedRange &range = range_records[id];
    const IndexedTree &tree = *indexed_trees[range.tree];
    if (!range.range_count && !range.complement) {
        // A species counts at its first copy in the range (as in member_ids).
        for (uint32_t position = range.lo; position < range.hi; ++position) {
            const Id previous = tree.previous[position];
            if (previous == none || previous < range.lo)
                visit(tree.leaves[position]);
        }
    } else {
        for (Id taxon : tree.taxa)
            if (contains(id, taxon))
                visit(taxon);
    }
}
struct Split {
    Id parent, left, right;
};
struct CandidateSpace {
    explicit CandidateSpace(size_t, Intersection = Intersection::I1);
    SetPool sets;
    Id root;
    size_t taxa;
    std::vector<uint8_t> eligible;
    std::vector<Split> splits;
    std::vector<uint64_t> offsets;
    std::vector<Id> transitions;
    Id add_cluster(const Bits &, bool candidate = true);
    void add_split(Id, Id, Id);
    // True when add_split(parent, left, right) would change nothing: the
    // sides do not divide the parent, or the split is already there.
    bool has_split(Id parent, Id left, Id right) const;
    // True when a split of these two sides is there. Every split is added
    // with the union of its sides as its parent (tree nodes, and cross-tree
    // splits after all trees), so that union is then in the pool.
    bool has_split_sides(Id left, Id right) const;
    void add_tree(const Tree &, bool original = false);
    void add_trees(const std::vector<Tree> &, bool original, int threads = 1,
                   size_t begin = 0, size_t end = std::numeric_limits<size_t>::max());
    void add_cross(const Config &);
    void finalize();
    void freeze();
    std::vector<Id> reachable(bool) const;

  private:
    std::vector<uint64_t> split_keys;
    size_t split_key_count = 0;
};
struct Observation {
    uint64_t offset;
    uint32_t children, frequency;
};
struct Observations {
    explicit Observations(Intersection mode = Intersection::I1) : sets(mode) {}
    SetPool sets;
    std::vector<Id> child_sets;
    std::vector<Observation> partitions;
};
Observations build_observations(const std::vector<Tree> &, Intersection = Intersection::I1,
                                int threads = 1);
Observations build_observations(const GeneTrees &, Intersection, int threads);
void indexed_add_tree(CandidateSpace &, const Tree &, bool);
void indexed_add_trees(CandidateSpace &, const std::vector<Tree> &, bool, int,
                       size_t begin = 0, size_t end = std::numeric_limits<size_t>::max());
Observations build_indexed_observations(const std::vector<Tree> &, int threads = 1);
Observations build_indexed_observations(const GeneTrees &, int threads);
uint32_t indexed_intersection(const SetPool &, Id, const SetPool &, Id);
Score split_weight(const SetPool &, Id, Id, const Observations &);
struct InferenceResult {
    Tree tree;
    Score score = 0;
    size_t clusters = 0, splits = 0, scored = 0;
};
InferenceResult infer(CandidateSpace &, const Observations &, const Registry &, const Config &);
enum class Scope { GLOBAL, LINEAGE, DUPLICATION };
struct DiscoResult {
    std::vector<Tree> trees;
    size_t cuts = 0, discarded = 0;
};
DiscoResult decompose(const std::vector<Tree> &, size_t, Scope, const Config &);
struct Matrix {
    size_t n = 0;
    std::vector<double> values;
    explicit Matrix(size_t s = 0) : n(s), values(s * (s ? s - 1 : 0) / 2, 0.0) {}
    double get(size_t, size_t) const;
    void set(size_t, size_t, double);
};
Matrix triplet_matrix(const std::vector<Tree> &, size_t, const Config &, bool allow_gpu = true);
std::vector<Id> sorted_rows(const Matrix &, const Config &);
void complete_tree(Tree &, const std::vector<Id> &, size_t, bool);
Tree upgma(Matrix, const Config &);
// S2's similarity matrix holds only the packed upper triangle of doubles; no
// second table of denominators, rank rows or per-tree index lives beside it.
// Its cells are 0.0 until written: a large table is taken from the system as
// untouched zero pages (huge pages where the system allows, since UPGMA and
// the completion read columns), so no pass writes the zeros and a page becomes
// resident in the thread that first writes it. The size is fixed.
class ZeroedDoubles {
  public:
    ZeroedDoubles() = default;
    explicit ZeroedDoubles(size_t count);
    ZeroedDoubles(const ZeroedDoubles &);
    ZeroedDoubles(ZeroedDoubles &&other) noexcept { swap(other); }
    ZeroedDoubles &operator=(ZeroedDoubles other) noexcept {
        swap(other);
        return *this;
    }
    ~ZeroedDoubles();
    void swap(ZeroedDoubles &other) noexcept {
        std::swap(cells_, other.cells_);
        std::swap(count_, other.count_);
        std::swap(mapped_, other.mapped_);
    }
    size_t size() const { return count_; }
    bool empty() const { return !count_; }
    double *data() { return cells_; }
    const double *data() const { return cells_; }
    double &operator[](size_t i) { return cells_[i]; }
    const double &operator[](size_t i) const { return cells_[i]; }
    double *begin() { return cells_; }
    double *end() { return cells_ + count_; }
    const double *begin() const { return cells_; }
    const double *end() const { return cells_ + count_; }
    // Makes the pages of a large table resident from `threads` threads, first
    // page first, without changing a cell; another thread may write cells
    // meanwhile. Returns false where the system cannot (the writer then takes
    // the faults) and for a small table.
    bool populate(int threads);

  private:
    double *cells_ = nullptr;
    size_t count_ = 0, mapped_ = 0; // mapped_: bytes of the mapping, 0 for a small table
};
struct SimilarityMatrix {
    size_t n = 0;
    ZeroedDoubles values; // same packed upper triangle as Matrix
    explicit SimilarityMatrix(size_t s = 0);
    double get(size_t, size_t) const;
};
// The trees of the triplet similarity as flat arrays, largest tree first: the
// species of every leaf in leaf order and, for the gap between the leaves at
// positions p and p + 1, the leaf count of their LCA (the LCA of two leaves is
// the largest gap value between them). 8 bytes per leaf, plus 8 bytes per
// leaf for the occurrences of every species (by tree, largest first).
struct SimOccurrence {
    uint32_t tree, leaf; // index into offsets, leaf position inside the tree
};
struct SimForest {
    size_t taxa = 0;
    std::vector<uint64_t> offsets;          // leaf offset of tree t; size trees + 1
    std::vector<Id> species;                // species of each leaf position
    std::vector<uint32_t> gaps;             // last slot of a tree unused
    std::vector<uint64_t> rows;             // occurrences of species a: [rows[a], rows[a + 1])
    std::vector<SimOccurrence> occurrences;
    // Skip tables of the scans: for every full block of `block` leaf
    // positions of a tree, the largest species and the largest gap value in
    // it. A scan from a leaf of species a adds only to larger species, so it
    // steps over a block whose species are all <= a.
    static constexpr uint32_t block = 32;
    std::vector<uint64_t> block_offsets; // first block of tree t; size trees + 1
    std::vector<Id> block_species;
    std::vector<uint32_t> block_gaps;
    uint64_t bound = 0; // no denominator (hence no numerator) exceeds this
    uint64_t pairs = 0; // leaf pairs over all trees
    // Sums are exact in doubles below 2^53; beyond that (not reachable with
    // trees held in memory) the reference accumulation decides the rounding.
    bool exact() const { return bound < (uint64_t(1) << 53); }
    // One 64-bit cell per species pair holds both sums when they fit 32 bits.
    bool packed() const { return bound <= UINT32_MAX; }
    size_t trees() const { return offsets.empty() ? 0 : offsets.size() - 1; }
    size_t bytes() const {
        return offsets.capacity() * 8 + species.capacity() * 4 + gaps.capacity() * 4 +
               rows.capacity() * 8 + occurrences.capacity() * sizeof(SimOccurrence) +
               block_offsets.capacity() * 8 + block_species.capacity() * 4 +
               block_gaps.capacity() * 4;
    }
};
SimForest build_sim_forest(const std::vector<Tree> &, size_t, int threads = 1);
// S2's triplet similarity: the doubles of triplet_matrix, computed from a
// SimForest on CUDA when allowed, else by CPU row blocks.
SimilarityMatrix similarity_matrix(const std::vector<Tree> &, size_t, const Config &,
                                   bool allow_gpu = true);
// The specification, accumulated pair by pair (also the path for sums beyond
// 2^53, which accumulates the numerators in doubles as triplet_matrix does).
SimilarityMatrix similarity_matrix_reference(const std::vector<Tree> &, size_t, const Config &);
// CPU: every worker owns a few rows of the upper triangle at a time.
SimilarityMatrix sim_forest_matrix(const SimForest &, const Config &);
// How the last similarity matrix of this thread was computed (for the log).
struct SimStats {
    bool cuda = false, packed = true;
    uint64_t trees = 0, leaves = 0, pairs = 0, tiles = 0, tile_rows = 0, batches = 0,
             launches = 0, device_bytes = 0, host_bytes = 0;
    uint64_t parts = 0; // CUDA: most segments a tree was cut into for one launch
    double build_seconds = 0, kernel_seconds = 0, transfer_seconds = 0, prepare_seconds = 0,
           populate_seconds = 0, finish_seconds = 0, seconds = 0;
    bool populated = false;
    uint64_t huge_bytes = 0; // bytes of the process in huge pages after the page pass
    std::string summary() const;
};
extern thread_local SimStats sim_stats;
// Test hooks of the similarity: device budget in bytes instead of
// --gpu-sim-vram-cap-mb, bytes of the sums of one device tile and of one CPU
// worker's row buffers (0: defaults), and separate 64-bit sums where 32 bits
// would do.
struct SimHooks {
    uint64_t gpu_budget_bytes = 0, gpu_tile_bytes = 0, cpu_buffer_bytes = 0;
    bool wide = false;
};
extern SimHooks sim_hooks;
// Completion without the n x n rank table of sorted_rows. Every species keeps
// only its `width` nearest species, in the order of sorted_rows; the anchor of
// a missing species is the first of them present in the tree and, when none
// is, the nearest present species by the same order, found over the tree's
// own species. completion_anchors gives, per tree, the anchor species of its
// missing species in increasing id (what complete_tree would choose);
// complete_tree_anchored performs the joins.
struct CompletionStats {
    uint64_t trees = 0, insertions = 0, list_width = 0, list_hits = 0, searches = 0,
             search_reads = 0;
};
std::vector<std::vector<Id>> completion_anchors(const std::vector<Tree> &,
                                                const SimilarityMatrix &, bool scoped,
                                                const Config &, CompletionStats * = nullptr,
                                                size_t width = 64);
void complete_tree_anchored(Tree &, const std::vector<Id> &anchors, size_t, bool scoped);
// The parts of completion_anchors for callers that choose anchors outside a
// tree (S2's top-down scope experiment): the `width` nearest species of every
// species, in the order of sorted_rows, and the nearest species of x among
// the present ones (present[a] != 0; `held` lists them), which is the first
// present entry of x's list or else found by a search over `held`. none when
// nothing is present.
struct NearestLists {
    size_t n = 0, width = 0;
    std::vector<Id> ids; // n * width
};
NearestLists nearest_lists(const SimilarityMatrix &, const Config &, size_t width = 64);
Id nearest_present(const NearestLists &, const SimilarityMatrix &, Id x, const uint8_t *present,
                   const std::vector<Id> &held, bool *searched = nullptr,
                   uint64_t *reads = nullptr);
std::vector<std::vector<Id>> completion_anchors(const std::vector<Tree> &,
                                                const SimilarityMatrix &, const NearestLists &,
                                                bool scoped, const Config &,
                                                CompletionStats * = nullptr);
// The list width of S2's completion (STELAR_COMPLETION_LIST_WIDTH, default 64).
size_t completion_list_width();
// The merges of upgma(Matrix) on S2's matrix, with the rows walked in
// increasing species id and the passes over long rows shared by a team.
Tree upgma(SimilarityMatrix, const Config &);
// UPGMA rows with at least this many active species are scanned and updated
// in blocks of a quarter of it on several workers (test hook; default 1024).
extern size_t upgma_split_rows;
void add_s4_candidates(CandidateSpace &, const std::vector<Tree> &, const Registry &,
                       const Config &, Scope = Scope::LINEAGE);
// The same, releasing the gene trees once the DISCO components are built.
void add_s4_candidates(CandidateSpace &, std::vector<Tree> &&, const Registry &, const Config &,
                       Scope = Scope::LINEAGE);
std::vector<Tree> generate_s6(const std::vector<Tree> &, const Registry &, const Config &,
                             Observations *shared_observations = nullptr);
// The same, releasing the gene trees after the rounds' setup when all are binary.
std::vector<Tree> generate_s6(std::vector<Tree> &&, const Registry &, const Config &,
                             Observations *shared_observations = nullptr);
// S3 from gene trees parsed straight into compact form (read_compact_genes).
struct CompactGenes;
std::vector<Tree> generate_s6(CompactGenes &&, const Registry &, const Config &,
                              Observations *shared_observations = nullptr);
bool cuda_available(std::string *reason = nullptr);
std::vector<Split> cuda_cross_candidates(const CandidateSpace &, const Config &);
std::vector<Score> cuda_weights(const CandidateSpace &, const Observations &,
                                const std::vector<Id> &, const Config &);
bool cuda_triplet_matrix(const std::vector<Tree> &, size_t, const Config &, Matrix &);
// S2's matrix of a prepared forest, which it uses up: the occurrences are
// reordered and the trees released once they are on the device.
bool cuda_sim_matrix(SimForest &, const Config &, SimilarityMatrix &);
struct Focus {
    size_t n = 0;
    std::vector<Id> selected;
    std::vector<uint64_t> pair, sister;
    uint64_t support(Id, Id, Id, Id focus) const;
};
class CudaFocus {
  public:
    virtual ~CudaFocus() = default;
    virtual Focus focus(Id, const std::vector<Id> &) = 0;
    virtual std::vector<Focus> focus_batch(const std::vector<Id> &queries,
                                          const std::vector<Id> &selected) {
        std::vector<Focus> result;
        result.reserve(queries.size());
        for (Id taxon : queries)
            result.push_back(focus(taxon, selected));
        return result;
    }
};
std::unique_ptr<CudaFocus> make_cuda_focus(const Observations &, size_t, const Config &);
Focus cpu_focus(const Observations &, size_t, Id, const std::vector<Id> &);
// A fixed rooted backbone needs only three aggregate triplet counts per
// internal node. Leaf entries have empty child intervals and zero scores.
using PlacementNodeTotals = std::array<Score, 3>;
struct PlacementBranch {
    uint32_t left_lo = 0, left_hi = 0, right_lo = 0, right_hi = 0;
};
struct PlacementIndexView {
    size_t taxa;
    const std::vector<Id> &parts, &part_of_child, &memberships;
    const std::vector<uint64_t> &offsets;
    const std::vector<uint32_t> &frequency;
};
class CudaPlacement {
  public:
    virtual ~CudaPlacement() = default;
    virtual std::vector<std::vector<PlacementNodeTotals>> evaluate(
        const std::vector<Id> &queries) = 0;
    // The same totals, in storage owned by the scorer and overwritten by the
    // next call. A scorer may keep its rows between calls: fresh rows of
    // 48-byte totals for every backbone node cost more than the sums
    // themselves once the backbone has thousands of vertices.
    virtual const std::vector<std::vector<PlacementNodeTotals>> &evaluate_reused(
        const std::vector<Id> &queries) {
        reused_ = evaluate(queries);
        return reused_;
    }

  protected:
    std::vector<std::vector<PlacementNodeTotals>> reused_;
};
std::unique_ptr<CudaPlacement> make_cuda_placement(
    const PlacementIndexView &, const std::vector<Id> &backbone_leaves,
    const std::vector<PlacementBranch> &, const Config &);
} // namespace stelar
