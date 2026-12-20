#pragma once
#include "core.hpp"
#include <cctype>
#include <cstdlib>
#include <deque>
#include <fstream>
#include <numeric>
#include <sstream>
#if defined(__GLIBC__)
#include <malloc.h>
#endif

// The resolver preserves scripts/arb_resolve_polytomies.py's FIFO binary fold.
// The root/tag dynamic program and candidate-root order follow the local
// ASTER-Linux/src/astral-pro.cpp GenetreeAnnotator (see ASTER-Linux/LICENSE,
// GNU AGPL v3, for the upstream license). Only independent family
// work is parallel: libc random draws and output remain in input order.
namespace stelar::preprocessing {
struct Item {
    size_t left = SIZE_MAX, right = SIZE_MAX, begin = 0, end = 0;
    bool inserted = false;
};
struct Family {
    std::string text;
    std::vector<Item> items;
    size_t root = SIZE_MAX, leaves = 0;
    explicit Family(std::string source) : text(std::move(source)) {
        size_t at = 0;
        while ((at = text.find("[&R]", at)) != std::string::npos)
            text.erase(at, 4);
        while (!text.empty() && std::isspace(static_cast<unsigned char>(text.back())))
            text.pop_back();
        if (!text.empty() && text.back() == ';')
            text.pop_back();
        struct Frame {
            std::deque<size_t> children;
            size_t start = 0, pending = SIZE_MAX, end = 0;
            bool seen = false;
            int opaque = 0;
        };
        std::vector<Frame> frames(1);
        auto finish = [&](Frame &frame, size_t end) {
            while (end > frame.start && std::isspace(static_cast<unsigned char>(text[end - 1])))
                --end;
            if (frame.pending != SIZE_MAX) {
                auto &node = items[frame.pending];
                node.begin = frame.end;
                node.end = end;
                frame.children.push_back(frame.pending);
            } else {
                size_t begin = frame.start;
                while (begin < end && std::isspace(static_cast<unsigned char>(text[begin])))
                    ++begin;
                if (begin < end) {
                    frame.children.push_back(items.size());
                    items.push_back({SIZE_MAX, SIZE_MAX, begin, end, false});
                    ++leaves;
                }
            }
            frame.pending = SIZE_MAX;
            frame.seen = false;
            frame.opaque = 0;
        };
        for (size_t i = 0; i < text.size(); ++i) {
            char c = text[i];
            if (std::isspace(static_cast<unsigned char>(c)))
                continue;
            Frame &f = frames.back();
            if (c == '\'' || c == '[') {
                f.seen = true;
                if (c == '\'') {
                    bool closed = false;
                    while (++i < text.size())
                        if (text[i] == '\'') {
                            if (i + 1 < text.size() && text[i + 1] == '\'')
                                ++i;
                            else {
                                closed = true;
                                break;
                            }
                        }
                    if (!closed)
                        throw std::invalid_argument("Unbalanced quoted Newick label");
                } else {
                    int depth = 1;
                    while (++i < text.size() && depth) {
                        if (text[i] == '[') ++depth;
                        if (text[i] == ']') --depth;
                    }
                    if (depth)
                        throw std::invalid_argument("Unbalanced Newick comment");
                    --i;
                }
            } else if (c == '(') {
                if (f.seen)
                    ++f.opaque;
                else {
                    f.seen = true;
                    frames.emplace_back();
                    frames.back().start = i + 1;
                }
            } else if (c == ')') {
                if (f.opaque) {
                    --f.opaque;
                    continue;
                }
                if (frames.size() == 1)
                    throw std::invalid_argument("Unbalanced ')' in Newick");
                finish(f, i);
                if (f.children.size() < 2)
                    throw std::invalid_argument("An internal Newick node has fewer than two children");
                while (f.children.size() > 2) {
                    size_t a = f.children.front(); f.children.pop_front();
                    size_t b = f.children.front(); f.children.pop_front();
                    f.children.push_back(items.size());
                    items.push_back({a, b, 0, 0, true});
                }
                size_t a = f.children[0], b = f.children[1];
                frames.pop_back();
                Frame &parent = frames.back();
                parent.pending = items.size();
                parent.end = i + 1;
                parent.seen = true;
                items.push_back({a, b, 0, 0, false});
                if (frames.size() == 1)
                    break;
            } else if (c == ',' && !f.opaque) {
                finish(f, i);
                f.start = i + 1;
            } else
                f.seen = true;
        }
        if (frames.size() != 1)
            throw std::invalid_argument("Unbalanced Newick input");
        finish(frames[0], text.size());
        if (frames[0].children.size() != 1)
            throw std::invalid_argument("Malformed Newick family");
        root = frames[0].children[0];
    }
    std::string suffix(const Item &node) const {
        return node.inserted ? ":0.0" : text.substr(node.begin, node.end - node.begin);
    }
    std::string resolved() const {
        std::string out;
        struct Task { size_t node; int stage; };
        std::vector<Task> stack{{root, 0}};
        while (!stack.empty()) {
            auto [id, stage] = stack.back(); stack.pop_back();
            const auto &node = items[id];
            if (node.left == SIZE_MAX) out += suffix(node);
            else if (!stage) {
                out += '(';
                stack.push_back({id, 1});
                stack.push_back({node.left, 0});
            } else if (stage == 1) {
                out += ',';
                stack.push_back({id, 2});
                stack.push_back({node.right, 0});
            } else {
                out += ')';
                out += suffix(node);
            }
        }
        return out + ";\n";
    }
};

// Streaming reader: quotes, nested comments and multi-line families are kept
// intact. Memory depends on the bounded batch, not the number of families.
inline bool next_family(std::istream &in, std::string &text) {
    text.clear();
    bool quoted = false;
    int comments = 0, depth = 0;
    char c;
    while (in.get(c)) {
        text += c;
        if (quoted) {
            if (c == '\'') {
                if (in.peek() == '\'') text += char(in.get());
                else quoted = false;
            }
        } else if (comments) {
            if (c == '[') ++comments;
            if (c == ']') --comments;
        } else if (c == '\'') quoted = true;
        else if (c == '[') comments = 1;
        else if (c == '(') ++depth;
        else if (c == ')') {
            if (--depth < 0) throw std::invalid_argument("Unbalanced ')' in Newick input");
        } else if (c == ';' && !depth) return true;
    }
    if (quoted || comments || depth)
        throw std::invalid_argument("Unbalanced Newick input");
    return text.find_first_not_of(" \r\n\t") != std::string::npos;
}

// next_family over large blocks: the same texts and errors, with ordinary
// characters copied in runs rather than one istream::get each.
class FamilyTexts {
    CharBlocks blocks_;

  public:
    explicit FamilyTexts(std::istream &in, size_t bytes = size_t(1) << 22) : blocks_(in, bytes) {}
    bool next(std::string &text) {
        text.clear();
        bool quoted = false;
        int comments = 0, depth = 0;
        while (blocks_.fill()) {
            const char *begin = blocks_.data() + blocks_.at(), *end = blocks_.data() + blocks_.size();
            const char *p = begin;
            while (p < end && *p != '\'' && *p != '[' && *p != ']' && *p != '(' && *p != ')' &&
                   *p != ';')
                ++p;
            text.append(begin, p);
            blocks_.skip(size_t(p - begin));
            if (p == end)
                continue;
            const char c = *p;
            blocks_.skip(1);
            text += c;
            if (quoted) {
                if (c == '\'') {
                    if (blocks_.peek() == '\'') {
                        text += '\'';
                        blocks_.skip(1);
                    } else
                        quoted = false;
                }
            } else if (comments) {
                if (c == '[') ++comments;
                if (c == ']') --comments;
            } else if (c == '\'') quoted = true;
            else if (c == '[') comments = 1;
            else if (c == '(') ++depth;
            else if (c == ')') {
                if (--depth < 0) throw std::invalid_argument("Unbalanced ')' in Newick input");
            } else if (c == ';' && !depth) return true;
        }
        if (quoted || comments || depth)
            throw std::invalid_argument("Unbalanced Newick input");
        return text.find_first_not_of(" \r\n\t") != std::string::npos;
    }
};

struct RootTagFamily {
    struct Node {
        Id left = none, right = none, label = none;
        int score = -1;
        double length = 0;
        bool duplication = false;
    };
    // The three directed nodes of an input node: below it and outside each child.
    struct Three { Id a = none, b = none, c = none; };
    // STELAR_PRO_BITSET_TAGGER=1 scores every direction with species sets
    // (O(leaves^2 / 64) per tree); STELAR_PRO_VERIFY_TAGGER=1 runs both and
    // compares every score and duplication flag.
    enum class Scorer { COUNTS, BITSETS, VERIFY };
    static Scorer scorer() {
        static const Scorer chosen = [] {
            auto on = [](const char *name) {
                const char *v = std::getenv(name);
                return v && *v && std::string(v) != "0";
            };
            return on("STELAR_PRO_VERIFY_TAGGER") ? Scorer::VERIFY
                 : on("STELAR_PRO_BITSET_TAGGER") ? Scorer::BITSETS : Scorer::COUNTS;
        }();
        return chosen;
    }
    std::vector<Node> nodes;
    std::vector<Id> roots;
    std::vector<std::string> labels;
    size_t parse_draws = 0;
    explicit RootTagFamily(Family family, Scorer how = scorer()) {
        if (family.items[family.root].left == SIZE_MAX)
            throw std::invalid_argument("Root/tag requires an internal gene-tree root");
        Registry reg;
        std::vector<Three> map(family.items.size());
        auto length = [](const std::string &suffix) {
            size_t colon = suffix.find(':');
            return colon == std::string::npos ? 0.0 : double(std::stold(suffix.substr(colon + 1)));
        };
        // Use the resolved topology's left-to-right postorder, not creation
        // order: FIFO folding a polytomy can reorder its original children.
        std::vector<size_t> order, traversal{family.root};
        while (!traversal.empty()) {
            size_t i = traversal.back(); traversal.pop_back();
            order.push_back(i);
            const auto &item = family.items[i];
            if (item.left != SIZE_MAX) {
                traversal.push_back(item.left);
                traversal.push_back(item.right);
            }
        }
        std::reverse(order.begin(), order.end());
        for (size_t i : order) {
            const auto &item = family.items[i];
            std::string suffix = family.suffix(item);
            if (item.left == SIZE_MAX) {
                std::string label = suffix.substr(0, suffix.find(':'));
                label.erase(std::remove_if(label.begin(), label.end(), [](char c) {
                    return c == '\'' || c == '"';
                }), label.end());
                Id id = nodes.size(), taxon = reg.add(label);
                nodes.emplace_back();
                nodes.back().label = taxon;
                nodes.back().score = 0;
                nodes.back().length = length(suffix);
                map[i].a = id;
            } else {
                ++parse_draws; // ASTER's rand()%1 while parsing each binary node.
                if (i == family.root) continue;
                Three a = map[item.left], b = map[item.right];
                Id u = nodes.size();
                nodes.resize(nodes.size() + 5);
                nodes[u].left = nodes[u + 1].left = nodes[u + 3].left = a.a;
                nodes[u].right = nodes[u + 2].left = nodes[u + 4].left = b.a;
                nodes[u].length = length(suffix);
                nodes[u + 1].length = nodes[b.a].length;
                nodes[u + 2].length = nodes[a.a].length;
                for (Id x : {a.b, a.c}) if (x != none) nodes[x].right = u + 2;
                for (Id x : {b.b, b.c}) if (x != none) nodes[x].right = u + 1;
                nodes[u + 3].right = u + 2;
                nodes[u + 4].right = u + 1;
                roots.push_back(u + 3);
                roots.push_back(u + 4);
                map[i] = {u, u + 1, u + 2};
            }
        }
        auto a = map[family.items[family.root].left], b = map[family.items[family.root].right];
        double joined = nodes[a.a].length + nodes[b.a].length;
        nodes[a.a].length = nodes[b.a].length = joined;
        for (Id x : {a.b, a.c}) if (x != none) nodes[x].right = b.a;
        for (Id x : {b.b, b.c}) if (x != none) nodes[x].right = a.a;
        Id root = nodes.size();
        nodes.emplace_back();
        nodes[root].left = a.a;
        nodes[root].right = b.a;
        roots.push_back(root);
        labels = std::move(reg.names);
        if (how == Scorer::BITSETS) {
            score_with_bitsets();
            return;
        }
        score_with_counts(family, order, map);
        if (how == Scorer::VERIFY) {
            std::vector<std::pair<int, bool>> counted(nodes.size());
            for (size_t i = 0; i < nodes.size(); ++i)
                counted[i] = {nodes[i].score, nodes[i].duplication};
            score_with_bitsets();
            for (size_t i = 0; i < nodes.size(); ++i)
                if (counted[i] != std::make_pair(nodes[i].score, nodes[i].duplication))
                    throw std::logic_error("Root/tag: distinct-species scores differ from species sets");
        }
    }
    // Every directed node is a clade whose children are two disjoint clades
    // with d0 and d1 distinct species and d in their union: it is a
    // duplication iff d0 + d1 > d and then scores 1 + [d > d0] + [d > d1]
    // more than its children together.
    static int own_score(int d0, int d1, int d) {
        return d0 + d1 > d ? 1 + (d > d0) + (d > d1) : 0;
    }
    // Scores from distinct-species counts, O(leaves) per tree. On the rooted
    // input tree, in left-to-right postorder:
    //   dist(x) distinct species under x: its leaves minus one at the LCA of
    //           every two consecutive copies of a species in leaf order;
    //   full(x) species with every copy under x: one at the LCA of the first
    //           and last copy of each species,
    // so S - full(x) species lie outside x (S the tree's species). The score
    // of the clade below x (down) is summed up the tree, the clade outside x
    // (up) down the tree, and the rooting on the edge above x combines both.
    void score_with_counts(const Family &family, const std::vector<size_t> &order,
                           const std::vector<Three> &map) {
        constexpr uint32_t no = UINT32_MAX;
        const uint32_t m = uint32_t(order.size()), top = m - 1;
        std::vector<uint32_t> at(family.items.size()), parent(m, no), left(m, no), right(m, no);
        for (uint32_t k = 0; k < m; ++k)
            at[order[k]] = k;
        for (uint32_t k = 0; k < m; ++k) {
            const auto &item = family.items[order[k]];
            if (item.left == SIZE_MAX)
                continue;
            left[k] = at[item.left], right[k] = at[item.right];
            parent[left[k]] = parent[right[k]] = k;
        }
        const uint32_t S = uint32_t(labels.size());
        std::vector<uint32_t> seen(S, no), first(S, no), last(S, no), dsu(m), label(m);
        std::vector<int> dist(m, 0), full(m, 0), down(m, 0), up(m, 0);
        auto taxon = [&](uint32_t k) { return nodes[map[order[k]].a].label; };
        for (uint32_t k = 0; k < m; ++k) {
            dsu[k] = label[k] = k;
            if (left[k] == no) {
                const Id s = taxon(k);
                if (first[s] == no)
                    first[s] = k;
                last[s] = k;
            }
        }
        auto find = [&](uint32_t x) {
            while (dsu[x] != x)
                x = dsu[x] = dsu[dsu[x]];
            return x;
        };
        // Offline LCAs: a finished node joins its parent's set, so the set of
        // an earlier leaf is labelled with its lowest unfinished ancestor.
        for (uint32_t k = 0; k < m; ++k) {
            if (left[k] == no) {
                const Id s = taxon(k);
                ++dist[k];
                if (seen[s] != no)
                    --dist[label[find(seen[s])]];
                seen[s] = k;
                if (last[s] == k)
                    ++full[first[s] == k ? k : label[find(first[s])]];
            } else {
                const uint32_t l = left[k], r = right[k];
                dist[k] += dist[l] + dist[r];
                full[k] += full[l] + full[r];
                down[k] = down[l] + down[r] + own_score(dist[l], dist[r], dist[k]);
            }
            if (k != top) {
                const uint32_t a = find(k), b = find(parent[k]);
                dsu[a] = b;
                label[b] = parent[k];
            }
        }
        const int all = int(S);
        const uint32_t A = left[top], B = right[top];
        up[A] = down[B], up[B] = down[A];
        for (uint32_t k = top; k-- > 0;) {
            if (left[k] == no)
                continue;
            const uint32_t l = left[k], r = right[k];
            const int uk = all - full[k], ul = all - full[l], ur = all - full[r];
            up[r] = down[l] + up[k] + own_score(dist[l], uk, ur);
            up[l] = down[r] + up[k] + own_score(dist[r], uk, ul);
        }
        auto set = [&](Id id, int score, bool duplication) {
            nodes[id].score = score;
            nodes[id].duplication = duplication;
        };
        // The rooting on the edge above x: the clades below and outside x.
        auto rooting = [&](Id id, uint32_t x) {
            const int out = all - full[x];
            set(id, down[x] + up[x] + own_score(dist[x], out, all), dist[x] + out > all);
        };
        for (uint32_t k = 0; k < top; ++k) {
            if (left[k] == no)
                continue;
            const uint32_t l = left[k], r = right[k];
            const Id u = map[order[k]].a;
            const int uk = all - full[k];
            set(u, down[k], dist[l] + dist[r] > dist[k]);         // below k
            set(u + 1, up[r], dist[l] + uk > all - full[r]);       // outside r
            set(u + 2, up[l], dist[r] + uk > all - full[l]);       // outside l
            rooting(u + 3, l);
            rooting(u + 4, r);
        }
        set(nodes.size() - 1, down[A] + down[B] + own_score(dist[A], dist[B], all),
            dist[A] + dist[B] > all);
    }
    // The species-set scorer: every directed node's species as a bitset.
    void score_with_bitsets() {
        std::vector<Bits> species(nodes.size());
        for (size_t i = 0; i < nodes.size(); ++i)
            if (nodes[i].left == none) {
                nodes[i].score = 0;
                nodes[i].duplication = false;
                species[i] = singleton(nodes[i].label);
            } else
                nodes[i].score = -1;
        for (Id candidate : roots) {
            std::vector<Id> stack{candidate};
            while (!stack.empty()) {
                Id id = stack.back();
                Node &node = nodes[id];
                if (node.score != -1) { stack.pop_back(); continue; }
                if (nodes[node.left].score == -1) { stack.push_back(node.left); continue; }
                if (nodes[node.right].score == -1) { stack.push_back(node.right); continue; }
                const auto &left = nodes[node.left], &right = nodes[node.right];
                const Bits &ls = species[node.left], &rs = species[node.right];
                species[id] = set_union(ls, rs);
                node.score = left.score + right.score;
                node.duplication = intersection_size(ls, rs) != 0;
                if (node.duplication) {
                    ++node.score;
                    if (species[id] != ls) ++node.score;
                    if (species[id] != rs) ++node.score;
                }
                stack.pop_back();
            }
        }
    }
    // The draws of one family, in input order: one per binary node while
    // parsing, then one per tie with the best rooting so far.
    template<class Random> Id select(Random &random) const {
        for (size_t i = 0; i < parse_draws; ++i) random();
        int best = 999999, ties = 0;
        Id selected = none;
        for (Id id : roots) {
            int score = nodes[id].score;
            if (score == best) {
                ++ties;
                if (random() % ties == 0) selected = id;
            }
            if (score < best) { best = score; selected = id; ties = 1; }
        }
        if (selected == none) throw std::runtime_error("No valid rooting");
        return selected;
    }
    template<class Random> std::string tagged(Random &random) const {
        return text(select(random));
    }
    std::string text(Id selected) const {
        struct Task { Id id; unsigned depth; int stage; };
        std::vector<Task> stack{{selected, 0, 0}};
        std::string result;
        while (!stack.empty()) {
            auto [id, depth, stage] = stack.back(); stack.pop_back();
            const auto &node = nodes[id];
            if (node.label != none) result += labels[node.label];
            else if (stage == 0) {
                result += '(';
                stack.push_back({id, depth, 1});
                stack.push_back({node.left, depth + 1, 0});
                continue;
            } else if (stage == 1) {
                result += ',';
                stack.push_back({id, depth, 2});
                stack.push_back({node.right, depth + 1, 0});
                continue;
            } else {
                result += ')';
                if (node.duplication) result += 'D';
            }
            if (!depth) result += ';';
            else result += ':' + std::to_string(depth == 1 ? node.length / 2 : node.length);
        }
        return result + '\n';
    }
};

inline int worker_limit(int requested) {
    return std::max(1, std::min(32, requested));
}

inline constexpr size_t family_work_admission_bytes = 256ULL << 20;
// With distinct-species counts a family's work memory is linear in its size
// (about 0.5 KB per leaf), so a batch admits many large families at once.
inline constexpr size_t counted_family_work_admission_bytes = 2ULL << 30;
// That fixed budget held a 1M-species run to five families at a time on 30
// workers. The counted budget grows to a quarter of the memory available when
// preprocessing starts (nothing else is resident yet; the batch never holds
// more than 32 families), at most 64 GiB, since a container may report a limit
// well above what it was rented with. Admission only paces the workers: the
// families are tagged with the same draws in input order, so the output does
// not change.
inline size_t counted_family_work_admission() {
    return std::clamp(available_memory_bytes() / 4, counted_family_work_admission_bytes,
                      size_t(64) << 30);
}

inline void run(const std::string &input, const std::string &output, const Config &cfg) {
    auto start = std::chrono::steady_clock::now();
    std::ifstream in(input);
    std::ofstream out(output);
    if (!in || !out) throw std::runtime_error("Cannot open preprocessing input/output");
    // ASTRAL-Pro's default seed is 233. random_r uses the same glibc sequence
    // as rand(), but has private state and cannot perturb other search RNGs.
    struct random_data state{};
    std::array<char, 128> seed{};
    if (initstate_r(233, seed.data(), seed.size(), &state))
        throw std::runtime_error("Cannot initialize root/tag RNG");
    auto random = [&]() { int32_t value; random_r(&state, &value); return value; };
    const bool bitsets = RootTagFamily::scorer() != RootTagFamily::Scorer::COUNTS;
    const size_t quota = bitsets ? family_work_admission_bytes : counted_family_work_admission();
    const int workers = worker_limit(cfg.threads);
    std::string pending;
    FamilyTexts texts_in(in);
    size_t families = 0, peak_estimate = 0, peak_parallel_families = 0;
    bool ended = false;
    while (!ended || !pending.empty()) {
        std::vector<std::string> batch;
        size_t estimate = 0;
        // Keep the previous maximum batch size even when the worker ceiling
        // rises. More workers must not multiply buffered family topologies.
        while (batch.size() < std::min<size_t>(32, size_t(workers) * 4)) {
            if (pending.empty() && !texts_in.next(pending)) {
                pending.clear(); ended = true; break;
            }
            size_t leaves = 1 + std::count(pending.begin(), pending.end(), ',');
            long double bound = bitsets
                ? 2.L * pending.size() +
                      6.L * leaves * (sizeof(RootTagFamily::Node) + 8.L * ((leaves + 63) / 64) + 64)
                : 3.L * pending.size() + 512.L * leaves;
            size_t bytes = bound >= SIZE_MAX ? SIZE_MAX : size_t(bound);
            if (!batch.empty() && bytes > quota - std::min(estimate, quota)) break;
            batch.push_back(std::move(pending)); pending.clear();
            estimate = bytes > SIZE_MAX - estimate ? SIZE_MAX : estimate + bytes;
            if (estimate >= quota) break; // Oversized individual families run alone.
        }
        if (batch.empty()) break;
        peak_estimate = std::max(peak_estimate, estimate);
        peak_parallel_families = std::max(peak_parallel_families,
                                         std::min(batch.size(), size_t(workers)));
        std::vector<std::unique_ptr<RootTagFamily>> tagged(batch.size());
        parallel_for(batch.size(), workers, [&](size_t i) {
            tagged[i] = std::make_unique<RootTagFamily>(Family(std::move(batch[i])));
        });
        // The draws run through the whole input in order. Printing a chosen
        // rooting draws nothing, so the families are printed in parallel.
        std::vector<Id> selected(tagged.size());
        for (size_t i = 0; i < tagged.size(); ++i)
            selected[i] = tagged[i]->select(random);
        std::vector<std::string> text(tagged.size());
        parallel_for(tagged.size(), workers, [&](size_t i) {
            text[i] = tagged[i]->text(selected[i]);
            tagged[i].reset();
        });
        for (auto &t : text) {
            out << t;
            std::string().swap(t);
            ++families;
        }
    }
    if (!families || !out) throw std::runtime_error("Empty input or failed preprocessing output");
#if defined(__GLIBC__)
    // Return freed worker-arena pages before the scoring forest is parsed.
    // In particular, increasing the worker limit must not retain 32 workers'
    // discarded rooting scratch into subsequent inference phases.
    malloc_trim(0);
#endif
    double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    log(cfg, "S" + std::to_string(cfg.mode) + " bounded preprocessing: " +
        std::to_string(families) + " families, up to " +
        std::to_string(workers) + " workers; " + std::to_string(quota >> 20) +
        " MiB family-work admission budget "
        "(oversized families alone); peak admitted estimate " + std::to_string(peak_estimate) +
        " bytes; peak admitted parallel families " + std::to_string(peak_parallel_families) +
        "; rooting scores from " +
        (RootTagFamily::scorer() == RootTagFamily::Scorer::COUNTS ? "distinct-species counts"
         : RootTagFamily::scorer() == RootTagFamily::Scorer::BITSETS ? "species sets"
         : "distinct-species counts, verified against species sets"));
    log(cfg, "Gene preprocessing (resolution + rooting/tagging): " + std::to_string(seconds) + " s");
}
} // namespace stelar::preprocessing
