#pragma once
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <functional>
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
std::string newick(const Tree &, const Registry &, bool event_tags = false);
Tree restrict_tree(const Tree &, const std::vector<int> &);
std::vector<Tree> restrict_genes(const std::vector<Tree> &, const std::vector<Id> &, size_t,
                               int threads = 1);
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
    Id find_difference(Id parent, Id child) const;
    std::vector<Id> member_ids(Id) const;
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
void indexed_add_tree(CandidateSpace &, const Tree &, bool);
void indexed_add_trees(CandidateSpace &, const std::vector<Tree> &, bool, int,
                       size_t begin = 0, size_t end = std::numeric_limits<size_t>::max());
Observations build_indexed_observations(const std::vector<Tree> &, int threads = 1);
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
void add_s4_candidates(CandidateSpace &, const std::vector<Tree> &, const Registry &,
                       const Config &, Scope = Scope::LINEAGE);
std::vector<Tree> generate_s6(const std::vector<Tree> &, const Registry &, const Config &,
                             Observations *shared_observations = nullptr);
bool cuda_available(std::string *reason = nullptr);
std::vector<Split> cuda_cross_candidates(const CandidateSpace &, const Config &);
std::vector<Score> cuda_weights(const CandidateSpace &, const Observations &,
                                const std::vector<Id> &, const Config &);
bool cuda_triplet_matrix(const std::vector<Tree> &, size_t, const Config &, Matrix &);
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
};
std::unique_ptr<CudaPlacement> make_cuda_placement(
    const PlacementIndexView &, const std::vector<Id> &backbone_leaves,
    const std::vector<PlacementBranch> &, const Config &);
} // namespace stelar
