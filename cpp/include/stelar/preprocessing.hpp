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

struct RootTagFamily {
    struct Node {
        Id left = none, right = none, label = none;
        int score = -1;
        double length = 0;
        bool duplication = false;
        Bits species;
    };
    std::vector<Node> nodes;
    std::vector<Id> roots;
    std::vector<std::string> labels;
    size_t parse_draws = 0;
    explicit RootTagFamily(Family family) {
        if (family.items[family.root].left == SIZE_MAX)
            throw std::invalid_argument("Root/tag requires an internal gene-tree root");
        Registry reg;
        struct Three { Id a = none, b = none, c = none; };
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
                nodes.back().species = singleton(taxon);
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
        for (Id candidate : roots) {
            std::vector<Id> stack{candidate};
            while (!stack.empty()) {
                Id id = stack.back();
                Node &node = nodes[id];
                if (node.score != -1) { stack.pop_back(); continue; }
                if (nodes[node.left].score == -1) { stack.push_back(node.left); continue; }
                if (nodes[node.right].score == -1) { stack.push_back(node.right); continue; }
                const auto &left = nodes[node.left], &right = nodes[node.right];
                node.species = set_union(left.species, right.species);
                node.score = left.score + right.score;
                node.duplication = intersection_size(left.species, right.species) != 0;
                if (node.duplication) {
                    ++node.score;
                    if (node.species != left.species) ++node.score;
                    if (node.species != right.species) ++node.score;
                }
                stack.pop_back();
            }
        }
        // Only scalar scores/events and the topology are needed by ordered
        // tie selection / serialization; discard all per-direction species sets.
        for (auto &node : nodes) Bits().swap(node.species);
    }
    template<class Random> std::string tagged(Random &random) const {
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
    constexpr size_t quota = family_work_admission_bytes;
    const int workers = worker_limit(cfg.threads);
    std::string pending;
    size_t families = 0, peak_estimate = 0, peak_parallel_families = 0;
    bool ended = false;
    while (!ended || !pending.empty()) {
        std::vector<std::string> batch;
        size_t estimate = 0;
        // Keep the previous maximum batch size even when the worker ceiling
        // rises. More workers must not multiply buffered family topologies.
        while (batch.size() < std::min<size_t>(32, size_t(workers) * 4)) {
            if (pending.empty() && !next_family(in, pending)) {
                pending.clear(); ended = true; break;
            }
            size_t leaves = 1 + std::count(pending.begin(), pending.end(), ',');
            long double bound = 2.L * pending.size() +
                6.L * leaves * (sizeof(RootTagFamily::Node) + 8.L * ((leaves + 63) / 64) + 64);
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
        for (auto &family : tagged) {
            out << family->tagged(random);
            family.reset();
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
        " bytes; peak admitted parallel families " + std::to_string(peak_parallel_families));
    log(cfg, "Gene preprocessing (resolution + rooting/tagging): " + std::to_string(seconds) + " s");
}
} // namespace stelar::preprocessing
