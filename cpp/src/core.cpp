#include "stelar/core.hpp"
#include <cctype>
#include <condition_variable>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>

namespace stelar {
void trim(Bits &a) {
    while (!a.empty() && !a.back())
        a.pop_back();
}
Bits singleton(Id x) {
    Bits a(x / 64 + 1);
    a[x / 64] = 1ULL << (x % 64);
    return a;
}
Bits full_set(size_t n) {
    Bits a((n + 63) / 64, ~0ULL);
    if (n % 64)
        a.back() = (1ULL << (n % 64)) - 1;
    return a;
}
Bits set_union(const Bits &a, const Bits &b) {
    Bits c(std::max(a.size(), b.size()));
    for (size_t i = 0; i < c.size(); ++i)
        c[i] = (i < a.size() ? a[i] : 0) | (i < b.size() ? b[i] : 0);
    return c;
}
Bits set_difference(const Bits &a, const Bits &b) {
    Bits c = a;
    for (size_t i = 0; i < std::min(c.size(), b.size()); ++i)
        c[i] &= ~b[i];
    trim(c);
    return c;
}
Bits set_intersection(const Bits &a, const Bits &b) {
    Bits c(std::min(a.size(), b.size()));
    for (size_t i = 0; i < c.size(); ++i)
        c[i] = a[i] & b[i];
    trim(c);
    return c;
}
bool contains(const Bits &a, Id x) {
    return x / 64 < a.size() && ((a[x / 64] >> (x % 64)) & 1);
}
bool subset(const Bits &a, const Bits &b) {
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i] & ~(i < b.size() ? b[i] : 0))
            return false;
    return true;
}
uint32_t cardinality(const Bits &a) {
    uint32_t c = 0;
    for (auto w : a)
        c += __builtin_popcountll(w);
    return c;
}
uint32_t intersection_size(const Bits &a, const Bits &b) {
    uint32_t c = 0;
    for (size_t i = 0; i < std::min(a.size(), b.size()); ++i)
        c += __builtin_popcountll(a[i] & b[i]);
    return c;
}
std::vector<Id> members(const Bits &a) {
    std::vector<Id> out;
    out.reserve(cardinality(a));
    for (size_t i = 0; i < a.size(); ++i) {
        uint64_t w = a[i];
        while (w) {
            out.push_back(Id(i * 64 + __builtin_ctzll(w)));
            w &= w - 1;
        }
    }
    return out;
}
std::string score_string(Score a) {
    if (!a)
        return "0";
    std::string s;
    while (a) {
        s.push_back('0' + a % 10);
        a /= 10;
    }
    std::reverse(s.begin(), s.end());
    return s;
}
Id Registry::add(const std::string &s) {
    auto it = ids.find(s);
    if (it != ids.end())
        return it->second;
    if (names.size() >= none)
        throw std::length_error("Too many species");
    Id id = names.size();
    names.push_back(s);
    ids.emplace(s, id);
    return id;
}
Id Registry::find(const std::string &s) const {
    auto it = ids.find(s);
    return it == ids.end() ? none : it->second;
}
Id Tree::add_leaf(Id t) {
    if (nodes.size() >= none)
        throw std::length_error("Too many nodes");
    Node a;
    a.taxon = t;
    nodes.push_back(a);
    return nodes.size() - 1;
}
Id Tree::add_internal(const std::vector<Id> &c, Event e) {
    if (c.empty())
        throw std::invalid_argument("Internal node without children");
    if (nodes.size() >= none)
        throw std::length_error("Too many nodes");
    Node a;
    a.child = c.front();
    a.event = e;
    Id id = nodes.size();
    nodes.push_back(a);
    for (size_t i = 0; i < c.size(); ++i) {
        nodes[c[i]].parent = id;
        nodes[c[i]].next = i + 1 < c.size() ? c[i + 1] : none;
    }
    return id;
}
std::vector<Id> Tree::children(Id i) const {
    std::vector<Id> c;
    for (Id j = nodes.at(i).child; j != none; j = nodes[j].next)
        c.push_back(j);
    return c;
}
std::vector<Id> Tree::postorder() const {
    if (root == none)
        return {};
    std::vector<Id> a;
    std::vector<std::pair<Id, bool>> s{{root, false}};
    while (!s.empty()) {
        auto [i, done] = s.back();
        s.pop_back();
        if (done) {
            a.push_back(i);
            continue;
        }
        s.push_back({i, true});
        auto ch = children(i);
        for (auto j = ch.rbegin(); j != ch.rend(); ++j)
            s.push_back({*j, false});
    }
    return a;
}
void Tree::index() {
    leaves.clear();
    if (root == none)
        return;
    std::vector<std::pair<Id, bool>> s{{root, false}};
    while (!s.empty()) {
        auto [i, done] = s.back();
        s.pop_back();
        if (!done) {
            nodes[i].lo = leaves.size();
            if (nodes[i].child == none) {
                leaves.push_back(nodes[i].taxon);
                nodes[i].hi = leaves.size();
            } else {
                s.push_back({i, true});
                auto c = children(i);
                for (auto j = c.rbegin(); j != c.rend(); ++j)
                    s.push_back({*j, false});
            }
        } else
            nodes[i].hi = leaves.size();
    }
}
void Tree::compact() {
    if (root == none) {
        nodes.clear();
        leaves.clear();
        return;
    }
    Tree t;
    std::vector<Id> map(nodes.size(), none);
    for (Id i : postorder()) {
        if (nodes[i].child == none)
            map[i] = t.add_leaf(nodes[i].taxon);
        else {
            std::vector<Id> c;
            for (Id j : children(i))
                c.push_back(map[j]);
            map[i] = t.add_internal(c, nodes[i].event);
        }
    }
    t.root = map[root];
    t.missing = std::move(missing);
    t.scoped = scoped;
    t.index();
    *this = std::move(t);
}
bool Tree::binary() const {
    for (Id i : postorder())
        if (nodes[i].child != none && children(i).size() != 2)
            return false;
    return true;
}
Bits Tree::taxa() const {
    Bits b;
    for (Id x : leaves) {
        if (b.size() <= x / 64)
            b.resize(x / 64 + 1);
        b[x / 64] |= 1ULL << (x % 64);
    }
    return b;
}

namespace {
struct Parser {
    const std::string &s;
    Registry &r;
    bool reg;
    size_t p = 0;
    Tree tree;
    void ws() {
        while (p < s.size()) {
            if (std::isspace(static_cast<unsigned char>(s[p]))) {
                ++p;
                continue;
            }
            if (s[p] == '[') {
                int d = 1;
                ++p;
                while (p < s.size() && d) {
                    if (s[p] == '[')
                        ++d;
                    if (s[p] == ']')
                        --d;
                    ++p;
                }
                if (d)
                    throw std::invalid_argument("Unclosed Newick comment");
                continue;
            }
            break;
        }
    }
    std::string label() {
        ws();
        std::string a;
        if (p < s.size() && s[p] == '\'') {
            ++p;
            while (p < s.size()) {
                char c = s[p++];
                if (c == '\'') {
                    if (p < s.size() && s[p] == '\'') {
                        a += '\'';
                        ++p;
                    } else
                        return a;
                } else
                    a += c;
            }
            throw std::invalid_argument("Unclosed Newick quote");
        }
        while (p < s.size() && s[p] != '(' && s[p] != ')' && s[p] != ',' && s[p] != ':' &&
               s[p] != ';' && s[p] != '[') {
            a += s[p++];
        }
        while (!a.empty() && std::isspace(static_cast<unsigned char>(a.back())))
            a.pop_back();
        return a;
    }
    void length() {
        ws();
        if (p < s.size() && s[p] == ':') {
            ++p;
            while (p < s.size() && s[p] != ',' && s[p] != ')' && s[p] != ';' && s[p] != '[')
                ++p;
            ws();
        }
    }
    Tree parse() {
        std::vector<std::vector<Id>> frames;
        Id completed = none;
        bool expect = true;
        while (true) {
            ws();
            if (p >= s.size())
                break;
            char c = s[p];
            if (expect) {
                if (c == '(') {
                    ++p;
                    frames.emplace_back();
                    continue;
                }
                auto a = label();
                if (a.empty())
                    throw std::invalid_argument("Empty Newick leaf");
                Id tax = reg ? r.add(a) : r.find(a);
                if (tax == none)
                    throw std::invalid_argument("Unknown species: " + a);
                completed = tree.add_leaf(tax);
                length();
                expect = false;
            } else if (c == ',') {
                if (frames.empty())
                    throw std::invalid_argument("Unexpected Newick comma");
                frames.back().push_back(completed);
                completed = none;
                ++p;
                expect = true;
            } else if (c == ')') {
                if (frames.empty())
                    throw std::invalid_argument("Unexpected Newick close");
                frames.back().push_back(completed);
                auto children = std::move(frames.back());
                frames.pop_back();
                ++p;
                auto tag = label();
                completed =
                    children.size() == 1
                        ? children[0]
                        : tree.add_internal(children, tag == "D" ? DUPLICATION : SPECIATION);
                length();
            } else if (c == ';') {
                ++p;
                break;
            } else
                throw std::invalid_argument("Unexpected Newick input at character " +
                                            std::to_string(p));
        }
        if (expect || !frames.empty() || completed == none)
            throw std::invalid_argument("Incomplete Newick tree");
        ws();
        if (p != s.size())
            throw std::invalid_argument("Trailing content after Newick tree");
        tree.root = completed;
        tree.nodes[completed].parent = none;
        tree.index();
        return std::move(tree);
    }
};
uint64_t mix(uint64_t x) {
    x ^= x >> 30;
    x *= 0xBF58476D1CE4E5B9ULL;
    x ^= x >> 27;
    x *= 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}
uint64_t words_hash(const uint64_t *b, size_t n) {
    uint64_t h = mix(n);
    for (size_t i = 0; i < n; ++i)
        h = mix(h ^ mix(b[i]));
    return h;
}
uint64_t first_hash(const SetPool &s, Id i) {
    return s.first_hash(i);
}
std::string quote(const std::string &s) {
    if (s.find_first_of(" ()[],;:'\t\r\n") == std::string::npos)
        return s;
    std::string a = "'";
    for (char c : s) {
        a += c;
        if (c == '\'')
            a += '\'';
    }
    return a + "'";
}
} // namespace
Tree parse_newick(const std::string &s, Registry &r, bool reg, bool) {
    return Parser{s, r, reg, 0, Tree{}}.parse();
}
std::vector<Tree> read_trees(const std::string &path, Registry &r, bool reg, bool strip) {
    std::vector<Tree> out;
    read_trees_each(path, r, [&](Tree &&tree) {
        out.push_back(std::move(tree));
        return true;
    }, reg, strip);
    return out;
}
void read_trees_each(const std::string &path, Registry &r, const std::function<bool(Tree &&)> &each,
                     bool reg, bool strip) {
    std::ifstream f(path, std::ios::binary);
    if (!f)
        throw std::runtime_error("Cannot open tree file: " + path);
    size_t count = 0;
    TreeTexts texts(f);
    std::string s;
    while (texts.next(s)) {
        ++count;
        if (!each(parse_newick(s, r, reg, strip)))
            return;
    }
    if (s.find_first_not_of(" \r\n\t") != std::string::npos) {
        ++count;
        each(parse_newick(s, r, reg, strip));
    }
    if (!count)
        throw std::invalid_argument("Empty gene tree file");
}
// Each tree of a window is parsed into a registry of its own (local
// identifiers in order of first appearance in the tree), and its names are
// looked up in the shared registry as it stood before the window. The names
// not there yet are then added in tree order and, within a tree, in local
// order: exactly the order in which parsing the trees one after another adds
// them, so every species identifier is the serial one. A parse uses a name
// only for its leaf's taxon, which is then mapped to the shared identifier,
// so each tree equals its serial parse node for node.
void read_trees_each_parallel(const std::string &path, Registry &registry, int threads,
                              const std::function<bool(Tree &&)> &each) {
    std::ifstream f(path, std::ios::binary);
    if (!f)
        throw std::runtime_error("Cannot open tree file: " + path);
    TreeTexts texts(f);
    // At most `threads` trees (64) and about 1 GiB of text are held at once.
    const size_t window = size_t(std::max(1, std::min(threads, 64)));
    constexpr size_t window_bytes = size_t(1) << 30;
    size_t count = 0;
    bool more = true;
    while (more) {
        std::vector<std::string> batch;
        size_t bytes = 0;
        while (batch.size() < window && bytes < window_bytes) {
            std::string text;
            if (!texts.next(text)) {
                more = false;
                if (text.find_first_not_of(" \r\n\t") != std::string::npos)
                    batch.push_back(std::move(text));
                break;
            }
            bytes += text.size();
            batch.push_back(std::move(text));
        }
        count += batch.size();
        std::vector<Tree> trees(batch.size());
        std::vector<std::vector<std::string>> names(batch.size());
        std::vector<std::vector<Id>> global(batch.size());
        // A tree that fails to parse fails when its turn comes, after the
        // trees before it, as when they are parsed one after another.
        std::vector<std::exception_ptr> failed(batch.size());
        parallel_for(batch.size(), threads, [&](size_t i) {
            try {
                Registry local;
                trees[i] = parse_newick(batch[i], local, true, true);
                names[i] = std::move(local.names);
            } catch (...) {
                failed[i] = std::current_exception();
            }
            std::string().swap(batch[i]);
            global[i].resize(names[i].size());
            for (size_t k = 0; k < names[i].size(); ++k)
                global[i][k] = registry.find(names[i][k]);
        });
        for (size_t i = 0; i < trees.size(); ++i) {
            if (failed[i])
                std::rethrow_exception(failed[i]);
            for (size_t k = 0; k < names[i].size(); ++k)
                if (global[i][k] == none)
                    global[i][k] = registry.add(names[i][k]);
            std::vector<std::string>().swap(names[i]);
            Tree &tree = trees[i];
            for (Node &node : tree.nodes)
                if (node.child == none && node.taxon != none)
                    node.taxon = global[i][node.taxon];
            for (Id &leaf : tree.leaves)
                leaf = global[i][leaf];
            const bool go_on = each(std::move(tree));
            tree = Tree{};
            if (!go_on)
                return;
        }
    }
    if (!count)
        throw std::invalid_argument("Empty gene tree file");
}
std::vector<Tree> read_trees_parallel(const std::string &path, Registry &r, int threads) {
    std::vector<Tree> out;
    read_trees_each_parallel(path, r, threads, [&](Tree &&tree) {
        out.push_back(std::move(tree));
        return true;
    });
    return out;
}
std::string newick(const Tree &t, const Registry &r, bool tags) {
    if (t.root == none)
        return ";";
    struct Item {
        Id id;
        char text;
    };
    std::vector<Item> s{{t.root, 0}};
    std::string out;
    while (!s.empty()) {
        auto a = s.back();
        s.pop_back();
        if (a.text) {
            out += a.text;
            continue;
        }
        auto &node = t.nodes[a.id];
        if (node.child == none) {
            out += quote(r.names.at(node.taxon));
            continue;
        }
        if (tags && node.event == DUPLICATION)
            s.push_back({none, 'D'});
        s.push_back({none, ')'});
        auto ch = t.children(a.id);
        for (size_t i = ch.size(); i--;) {
            s.push_back({ch[i], 0});
            if (i)
                s.push_back({none, ','});
        }
        s.push_back({none, '('});
    }
    return out + ";";
}
Tree restrict_tree(const Tree &t, const std::vector<int> &map) {
    Tree o;
    std::vector<Id> m(t.nodes.size(), none);
    for (Id i : t.postorder()) {
        auto &v = t.nodes[i];
        if (v.child == none) {
            if (v.taxon < map.size() && map[v.taxon] >= 0)
                m[i] = o.add_leaf(map[v.taxon]);
        } else {
            std::vector<Id> c;
            for (Id j : t.children(i))
                if (m[j] != none)
                    c.push_back(m[j]);
            if (c.size() == 1)
                m[i] = c[0];
            else if (!c.empty())
                m[i] = o.add_internal(c, v.event);
        }
    }
    if (t.root != none)
        o.root = m[t.root];
    if (o.root != none) {
        o.nodes[o.root].parent = none;
        o.nodes[o.root].next = none;
    }
    o.scoped = t.scoped;
    for (Id x : members(t.missing))
        if (x < map.size() && map[x] >= 0)
            o.missing = set_union(o.missing, singleton(map[x]));
    o.index();
    o.compact();
    return o;
}
std::vector<Tree> restrict_genes(const std::vector<Tree> &g, const std::vector<Id> &sel, size_t n,
                                 int threads) {
    std::vector<int> map(n, -1);
    for (size_t i = 0; i < sel.size(); ++i)
        map.at(sel[i]) = i;
    std::vector<Tree> o;
    o.reserve(g.size());
    // Only a worker-sized window owns traversal scratch and temporary results.
    // Append in input order so filtering empty restrictions cannot reorder genes.
    const size_t window = size_t(std::max(1, std::min(threads, 64)));
    for (size_t begin = 0; begin < g.size(); begin += window) {
        const size_t count = std::min(window, g.size() - begin);
        std::vector<Tree> prepared(count);
        parallel_for(count, threads, [&](size_t i) {
            prepared[i] = restrict_tree(g[begin + i], map);
        });
        for (auto &tree : prepared)
            if (tree.root != none)
                o.push_back(std::move(tree));
    }
    return o;
}
void log(const Config &c, const std::string &s) {
    if (c.quiet || c.verbosity <= 0)
        return;
    // STELAR_LOG_RSS=1: every line also shows the current and peak resident
    // memory (VmRSS, VmHWM), to see which stage holds the memory.
    static const bool rss = [] {
        const char *v = std::getenv("STELAR_LOG_RSS");
        return v && *v && std::string(v) != "0";
    }();
    if (!rss) {
        std::cerr << s << '\n';
        return;
    }
    std::ifstream status("/proc/self/status");
    std::string line, now = "?", peak = "?", swapped;
    while (std::getline(status, line)) {
        if (line.rfind("VmRSS:", 0) == 0)
            now = std::to_string(std::stoull(line.substr(6)) >> 10);
        else if (line.rfind("VmHWM:", 0) == 0)
            peak = std::to_string(std::stoull(line.substr(6)) >> 10);
        else if (line.rfind("VmSwap:", 0) == 0 && (std::stoull(line.substr(7)) >> 10) > 0)
            swapped = ", " + std::to_string(std::stoull(line.substr(7)) >> 10) + " MiB in swap";
    }
    std::cerr << s << " [RSS " << now << " MiB, peak " << peak << " MiB" << swapped << "]\n";
}
namespace {
thread_local bool in_pool_job = false;
class WorkerPool {
    std::mutex invocation, state;
    std::condition_variable ready, finished;
    std::vector<std::thread> workers;
    std::function<void(size_t)> function;
    std::atomic<size_t> next{0};
    std::atomic<bool> cancelled{false};
    std::exception_ptr error;
    size_t count = 0, pending = 0, generation = 0;
    bool stopping = false;
    void consume() {
        bool previous = in_pool_job;
        in_pool_job = true;
        try {
            while (!cancelled) {
                size_t i = next.fetch_add(1, std::memory_order_relaxed);
                if (i >= count)
                    break;
                function(i);
            }
        } catch (...) {
            cancelled = true;
            std::lock_guard<std::mutex> lock(state);
            if (!error)
                error = std::current_exception();
        }
        in_pool_job = previous;
    }
    void stop() {
        {
            std::lock_guard<std::mutex> lock(state);
            stopping = true;
        }
        ready.notify_all();
        for (auto &thread : workers)
            thread.join();
        workers.clear();
    }

  public:
    ~WorkerPool() {
        stop();
    }
    void run(size_t n, int threads, const std::function<void(size_t)> &fn) {
        std::unique_lock<std::mutex> one_invocation(invocation);
        if (workers.size() != size_t(threads - 1)) {
            stop();
            stopping = false;
            generation = 0;
            for (int i = 1; i < threads; ++i)
                workers.emplace_back([this] {
                    size_t seen = 0;
                    while (true) {
                        {
                            std::unique_lock<std::mutex> lock(state);
                            ready.wait(lock, [&] { return stopping || generation != seen; });
                            if (stopping)
                                return;
                            seen = generation;
                        }
                        consume();
                        {
                            std::lock_guard<std::mutex> lock(state);
                            if (!--pending)
                                finished.notify_one();
                        }
                    }
                });
        }
        {
            std::lock_guard<std::mutex> lock(state);
            function = fn;
            count = n;
            next = 0;
            cancelled = false;
            error = nullptr;
            pending = workers.size();
            ++generation;
        }
        ready.notify_all();
        consume();
        {
            std::unique_lock<std::mutex> lock(state);
            finished.wait(lock, [&] { return pending == 0; });
            function = {};
            if (error)
                std::rethrow_exception(error);
        }
    }
};
} // namespace
size_t available_memory_bytes() {
    bool known = false;
    size_t available = SIZE_MAX;
    {
        std::ifstream meminfo("/proc/meminfo");
        std::string key, unit;
        unsigned long long kib = 0;
        while (meminfo >> key >> kib && std::getline(meminfo, unit))
            if (key == "MemAvailable:") {
                available = size_t(kib) << 10;
                known = true;
                break;
            }
    }
    auto number = [](const std::string &path, unsigned long long &value) {
        std::ifstream in(path);
        std::string text;
        if (!(in >> text) || text.empty() || text.find_first_not_of("0123456789") != text.npos)
            return false; // missing, or "max" (no limit)
        value = std::strtoull(text.c_str(), nullptr, 10);
        return true;
    };
    // Page cache charged to a cgroup is reclaimable; leave out its inactive
    // part as `docker stats` does, or reading a large input would look like use.
    auto stat_value = [](const std::string &path, const std::string &name) {
        std::ifstream in(path);
        std::string key;
        unsigned long long value = 0;
        while (in >> key >> value)
            if (key == name)
                return value;
        return 0ULL;
    };
    // This process's memory cgroup, from /proc/self/cgroup ("0::path" in v2,
    // "id:...memory...:path" in v1). A container mounts its own cgroup at the
    // root of the hierarchy, while a host process sits below it (a systemd
    // slice), so the root and every existing ancestor of the path are read,
    // and each level with a limit bounds the room.
    std::string v2_path, v1_path;
    {
        std::ifstream groups("/proc/self/cgroup");
        std::string line;
        while (std::getline(groups, line)) {
            const auto first = line.find(':'), second = line.find(':', first + 1);
            if (first == line.npos || second == line.npos)
                continue;
            const std::string controllers = "," + line.substr(first + 1, second - first - 1) + ",";
            const std::string path = line.substr(second + 1);
            if (line.compare(0, first, "0") == 0 && controllers == ",,")
                v2_path = path;
            else if (controllers.find(",memory,") != controllers.npos)
                v1_path = path;
        }
    }
    auto bound = [&](const std::string &root, std::string path, const char *limit_file,
                     const char *usage_file, const char *cache_key) {
        std::vector<std::string> dirs{root};
        while (path.size() > 1) {
            dirs.push_back(root + path);
            path.erase(path.rfind('/'));
        }
        for (const auto &dir : dirs) {
            unsigned long long limit = 0, usage = 0;
            if (!number(dir + "/" + limit_file, limit) || !number(dir + "/" + usage_file, usage))
                continue;
            usage -= std::min(usage, stat_value(dir + "/memory.stat", cache_key));
            available = std::min(available, limit > usage ? size_t(limit - usage) : size_t(0));
            known = true;
        }
    };
    bound("/sys/fs/cgroup", v2_path, "memory.max", "memory.current", "inactive_file");
    bound("/sys/fs/cgroup/memory", v1_path, "memory.limit_in_bytes", "memory.usage_in_bytes",
          "total_inactive_file");
    return known ? available : 0;
}
void parallel_for(size_t n, int threads, const std::function<void(size_t)> &fn) {
    if (!n)
        return;
    threads = std::max(1, std::min(threads, int(std::min<size_t>(n, INT32_MAX))));
    if (threads == 1 || in_pool_job) {
        for (size_t i = 0; i < n; ++i)
            fn(i);
        return;
    }
    static WorkerPool pool;
    pool.run(n, threads, fn);
}
uint32_t JavaRandom::next(int b) {
    state = (state * 0x5DEECE66DULL + 0xB) & ((1ULL << 48) - 1);
    return state >> (48 - b);
}
int JavaRandom::next_int(int bound) {
    if (bound <= 0)
        throw std::invalid_argument("Random bound");
    if ((bound & -bound) == bound)
        return int((uint64_t(bound) * next(31)) >> 31);
    uint32_t b, v;
    do {
        b = next(31);
        v = b % bound;
    } while (b - v + uint32_t(bound - 1) >= 0x80000000U);
    return v;
}
int64_t JavaRandom::next_long() {
    int64_t hi = int32_t(next(32)), lo = int32_t(next(32));
    return int64_t((uint64_t(hi) << 32) + uint64_t(lo));
}
void JavaRandom::shuffle(std::vector<Id> &v) {
    for (size_t i = v.size(); i > 1; --i)
        std::swap(v[i - 1], v[next_int(i)]);
}
void SetPool::rehash(size_t capacity) {
    if (indexed()) {
        indexed_rehash(capacity);
        return;
    }
    std::vector<Id> fresh(capacity, none);
    for (Id id = 0; id < records.size(); ++id) {
        auto &r = records[id];
        size_t p = words_hash(arena.data() + r.offset, r.words) & (capacity - 1);
        while (fresh[p] != none)
            p = (p + 1) & (capacity - 1);
        fresh[p] = id;
    }
    slots.swap(fresh);
}
Id SetPool::find(const Bits &raw) const {
    if (frozen_)
        throw std::logic_error("Set lookup table was released by freeze");
    if (indexed())
        return find_indexed_members(members(raw));
    if (slots.empty())
        return none;
    size_t n = raw.size();
    while (n && !raw[n - 1])
        --n;
    size_t p = words_hash(raw.data(), n) & (slots.size() - 1);
    while (slots[p] != none) {
        Id i = slots[p];
        auto &r = records[i];
        if (r.words == n && std::equal(raw.begin(), raw.begin() + n, arena.begin() + r.offset))
            return i;
        p = (p + 1) & (slots.size() - 1);
    }
    return none;
}
Id SetPool::intern(const Bits &raw) {
    if (frozen_)
        throw std::logic_error("Cannot intern species sets after freeze");
    if (indexed()) {
        auto taxa = members(raw);
        Id known = find_indexed_members(taxa);
        if (known != none)
            return known;
        auto tree = std::make_shared<IndexedTree>(taxa);
        return intern_range(tree, 0, static_cast<uint32_t>(taxa.size()), false,
                            indexed_fingerprint(taxa));
    }
    if (slots.empty() || (records.size() + 1) * 10 > slots.size() * 7)
        rehash(slots.empty() ? 16 : slots.size() * 2);
    size_t n = raw.size();
    while (n && !raw[n - 1])
        --n;
    size_t p = words_hash(raw.data(), n) & (slots.size() - 1);
    while (slots[p] != none) {
        Id i = slots[p];
        auto &r = records[i];
        if (r.words == n && std::equal(raw.begin(), raw.begin() + n, arena.begin() + r.offset))
            return i;
        p = (p + 1) & (slots.size() - 1);
    }
    if (records.size() >= none)
        throw std::length_error("Too many unique species sets");
    uint32_t count = 0;
    for (size_t j = 0; j < n; ++j)
        count += __builtin_popcountll(raw[j]);
    Id id = records.size();
    records.push_back({arena.size(), uint32_t(n), count});
    arena.insert(arena.end(), raw.begin(), raw.begin() + n);
    slots[p] = id;
    return id;
}
void SetPool::freeze() {
    if (frozen_)
        return;
    std::vector<Id>().swap(slots);
    std::unordered_map<const IndexedTree *, Id>().swap(indexed_tree_ids);
    std::vector<SetFingerprint>().swap(fingerprints);
    frozen_ = true;
}
Bits SetPool::bits(Id i) const {
    if (indexed()) {
        Bits result;
        for (Id taxon : member_ids(i)) {
            result.resize(std::max(result.size(), size_t(taxon / 64 + 1)));
            result[taxon / 64] |= 1ULL << (taxon % 64);
        }
        return result;
    }
    auto &r = records.at(i);
    return Bits(arena.begin() + r.offset, arena.begin() + r.offset + r.words);
}
uint32_t SetPool::intersect(Id a, const SetPool &b, Id c) const {
    if (indexed() || b.indexed())
        return indexed_intersection(*this, a, b, c);
    auto &r = records[a];
    auto &s = b.records[c];
    uint32_t n = 0;
    for (size_t i = 0; i < std::min(r.words, s.words); ++i)
        n += __builtin_popcountll(arena[r.offset + i] & b.arena[s.offset + i]);
    return n;
}
CandidateSpace::CandidateSpace(size_t n, Intersection mode) : sets(mode), root(none), taxa(n) {
    if (sets.indexed()) {
        if (n >= none)
            throw std::length_error("Too many species for indexed candidates");
        std::vector<Id> all(n);
        std::iota(all.begin(), all.end(), 0);
        auto tree = std::make_shared<IndexedTree>(all);
        root = sets.intern_range(tree, 0, static_cast<uint32_t>(n), false,
                                 indexed_fingerprint(all));
        eligible.resize(sets.records.size(), false);
    } else
        root = add_cluster(full_set(n), false);
}
Id CandidateSpace::add_cluster(const Bits &b, bool candidate) {
    Id id = sets.intern(b);
    eligible.resize(sets.records.size(), false);
    if (candidate && id != root && sets.count(id))
        eligible[id] = true;
    return id;
}
void CandidateSpace::add_split(Id p, Id a, Id b) {
    if (sets.frozen())
        throw std::logic_error("Cannot add candidate splits after freeze");
    if (!sets.count(a) || !sets.count(b) || sets.count(a) + sets.count(b) != sets.count(p))
        return;
    if (a > b)
        std::swap(a, b);
    uint64_t key = (uint64_t(a) << 32) | b;
    if (split_keys.empty() || (split_key_count + 1) * 10 > split_keys.size() * 7) {
        std::vector<uint64_t> fresh(split_keys.empty() ? 16 : split_keys.size() * 2, ~0ULL);
        for (auto k : split_keys)
            if (k != ~0ULL) {
                size_t q = mix(k) & (fresh.size() - 1);
                while (fresh[q] != ~0ULL)
                    q = (q + 1) & (fresh.size() - 1);
                fresh[q] = k;
            }
        split_keys.swap(fresh);
    }
    size_t q = mix(key) & (split_keys.size() - 1);
    while (split_keys[q] != ~0ULL) {
        if (split_keys[q] == key)
            return;
        q = (q + 1) & (split_keys.size() - 1);
    }
    split_keys[q] = key;
    ++split_key_count;
    if (first_hash(sets, b) < first_hash(sets, a))
        std::swap(a, b);
    if (splits.size() >= none)
        throw std::length_error("Too many candidate splits");
    splits.push_back({p, a, b});
    offsets.clear();
    transitions.clear();
}
bool CandidateSpace::has_split(Id p, Id a, Id b) const {
    return !sets.count(a) || !sets.count(b) || sets.count(a) + sets.count(b) != sets.count(p) ||
           has_split_sides(a, b);
}
bool CandidateSpace::has_split_sides(Id a, Id b) const {
    if (sets.frozen())
        throw std::logic_error("Split lookup table was released by freeze");
    if (split_keys.empty())
        return false;
    if (a > b)
        std::swap(a, b);
    const uint64_t key = (uint64_t(a) << 32) | b;
    for (size_t q = mix(key) & (split_keys.size() - 1); split_keys[q] != ~0ULL;
         q = (q + 1) & (split_keys.size() - 1))
        if (split_keys[q] == key)
            return true;
    return false;
}
void CandidateSpace::add_tree(const Tree &t, bool original) {
    if (sets.indexed()) {
        indexed_add_tree(*this, t, original);
        return;
    }
    std::vector<Bits> live(t.nodes.size());
    for (Id i : t.postorder()) {
        const auto &v = t.nodes[i];
        Bits u;
        if (v.child == none)
            u = singleton(v.taxon);
        else
            for (Id j : t.children(i))
                u = set_union(u, live[j]);
        bool admitted = v.child == none || !original || v.event == SPECIATION;
        Id p = none;
        if (admitted)
            p = add_cluster(u, i != t.root || t.leaves.size() < taxa);
        auto ch = t.children(i);
        if (admitted && ch.size() == 2) {
            Id a = add_cluster(live[ch[0]]), b = add_cluster(live[ch[1]]);
            add_split(p, a, b);
        } else if (admitted && ch.size() > 2) {
            for (Id j : ch)
                if (t.nodes[j].child != none && t.nodes[j].event != SPECIATION)
                    add_cluster(live[j]);
        }
        for (Id j : ch)
            Bits().swap(live[j]);
        live[i] = std::move(u);
    }
}
void CandidateSpace::add_trees(const std::vector<Tree> &trees, bool original, int threads,
                                size_t begin, size_t end) {
    if (sets.frozen())
        throw std::logic_error("Cannot add candidate trees after freeze");
    end = std::min(end, trees.size());
    if (begin > end)
        throw std::out_of_range("Candidate tree window is out of bounds");
    if (sets.indexed()) {
        indexed_add_trees(*this, trees, original, threads, begin, end);
        return;
    }
    struct PreparedNode {
        Bits parent;
        std::vector<Bits> children;
        bool candidate, split;
    };
    using PreparedTree = std::vector<PreparedNode>;
    auto prepare = [&](const Tree &tree) {
        PreparedTree result;
        std::vector<Bits> live(tree.nodes.size());
        for (Id id : tree.postorder()) {
            const auto &node = tree.nodes[id];
            auto children = tree.children(id);
            Bits parent;
            if (children.empty())
                parent = singleton(node.taxon);
            else
                for (Id child : children)
                    parent = set_union(parent, live[child]);
            if (children.empty() || !original || node.event == SPECIATION) {
                PreparedNode entry{parent, {}, id != tree.root || tree.leaves.size() < taxa,
                                   children.size() == 2};
                if (entry.split) {
                    entry.children.reserve(2);
                    for (Id child : children)
                        entry.children.push_back(std::move(live[child]));
                } else if (children.size() > 2) {
                    for (Id child : children)
                        if (tree.nodes[child].child != none &&
                            tree.nodes[child].event != SPECIATION)
                            entry.children.push_back(std::move(live[child]));
                }
                result.push_back(std::move(entry));
            }
            for (Id child : children)
                Bits().swap(live[child]);
            live[id] = std::move(parent);
        }
        return result;
    };
    const size_t window = size_t(std::max(1, std::min(threads, 64)));
    for (size_t first = begin; first < end; first += window) {
        const size_t count = std::min(window, end - first);
        std::vector<PreparedTree> prepared(count);
        parallel_for(count, threads, [&](size_t i) { prepared[i] = prepare(trees[first + i]); });
        for (auto &tree : prepared) {
            for (auto &node : tree) {
                Id parent = add_cluster(node.parent, node.candidate);
                if (node.split) {
                    Id left = add_cluster(node.children[0]);
                    Id right = add_cluster(node.children[1]);
                    add_split(parent, left, right);
                } else
                    for (auto &child : node.children)
                        add_cluster(child);
            }
            PreparedTree().swap(tree);
        }
    }
}
void CandidateSpace::add_cross(const Config &cfg) {
    if (sets.frozen())
        throw std::logic_error("Cannot construct cross-tree splits after freeze");
    if (cfg.compute == Config::GPU) {
        try {
            auto additional = cuda_cross_candidates(*this, cfg);
            for (const auto &split : additional)
                add_split(split.parent, split.left, split.right);
            return;
        } catch (const std::exception &error) {
            if (cfg.gpu_strict)
                throw;
            log(cfg, std::string("CUDA cross-tree fallback: ") + error.what());
        }
    }
    std::vector<std::vector<Id>> bins(taxa + 1);
    std::vector<Id> parents;
    for (Id i = 0; i < eligible.size(); ++i)
        if (eligible[i]) {
            bins[sets.count(i)].push_back(i);
            parents.push_back(i);
        }
    parents.push_back(root);
    std::vector<std::vector<std::pair<Id, Id>>> out(parents.size());
    if (sets.indexed()) {
        log(cfg, "I2 cross-tree candidates: CPU sparse range membership (no dense masks)");
        parallel_for(parents.size(), cfg.threads, [&](size_t k) {
            Id parent = parents[k];
            for (size_t size = 1; size <= sets.count(parent) / 2; ++size)
                for (Id child : bins[size]) {
                    Id residual = sets.find_difference(parent, child);
                    if (residual != none && eligible[residual])
                        out[k].emplace_back(child, residual);
                }
        });
        for (size_t k = 0; k < parents.size(); ++k)
            for (auto [left, right] : out[k])
                add_split(parents[k], left, right);
        return;
    }
    parallel_for(parents.size(), cfg.threads, [&](size_t k) {
        Id p = parents[k];
        Bits a = sets.bits(p);
        for (size_t s = 1; s <= sets.count(p) / 2; ++s)
            for (Id b : bins[s]) {
                Bits bb = sets.bits(b);
                if (!subset(bb, a))
                    continue;
                Id r = sets.find(set_difference(a, bb));
                if (r != none && eligible[r])
                    out[k].emplace_back(b, r);
            }
    });
    for (size_t k = 0; k < parents.size(); ++k)
        for (auto [a, b] : out[k])
            add_split(parents[k], a, b);
}
void CandidateSpace::finalize() {
    offsets.assign(sets.records.size() + 1, 0);
    for (auto &s : splits)
        ++offsets[s.parent + 1];
    std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
    transitions.resize(splits.size());
    auto cursor = offsets;
    for (Id i = 0; i < splits.size(); ++i)
        transitions[cursor[splits[i].parent]++] = i;
}
void CandidateSpace::freeze() {
    if (sets.frozen())
        return;
    finalize();
    std::vector<uint64_t>().swap(split_keys);
    sets.freeze();
}
std::vector<Id> CandidateSpace::reachable(bool prune) const {
    std::vector<Id> out;
    if (!prune) {
        out.resize(splits.size());
        std::iota(out.begin(), out.end(), 0);
        return out;
    }
    std::vector<uint8_t> seen(sets.records.size());
    std::vector<Id> todo{root};
    seen[root] = 1;
    while (!todo.empty()) {
        Id p = todo.back();
        todo.pop_back();
        for (size_t k = offsets[p]; k < offsets[p + 1]; ++k) {
            Id si = transitions[k];
            out.push_back(si);
            for (Id c : {splits[si].left, splits[si].right})
                if (!seen[c]) {
                    seen[c] = 1;
                    todo.push_back(c);
                }
        }
    }
    return out;
}
Observations build_observations(const std::vector<Tree> &trees, Intersection mode, int threads) {
    return build_observations(HeldGeneTrees(trees), mode, threads);
}
Observations build_observations(const GeneTrees &trees, Intersection mode, int threads) {
    if (mode == Intersection::I2)
        return build_indexed_observations(trees, threads);
    Observations o;
    std::unordered_map<uint64_t, std::vector<Id>> index;
    struct PreparedFamily {
        std::vector<Bits> child_sets;
        std::vector<uint32_t> degrees;
    };
    auto prepare = [](const Tree &t) {
        PreparedFamily result;
        std::vector<Bits> live(t.nodes.size());
        Bits all = t.taxa();
        for (Id i : t.postorder()) {
            const auto &v = t.nodes[i];
            if (v.child == none) {
                live[i] = singleton(v.taxon);
                continue;
            }
            auto ch = t.children(i);
            Bits u;
            for (Id j : ch)
                u = set_union(u, live[j]);
            if (v.event == SPECIATION && ch.size() >= 2 &&
                !(ch.size() > 2 && set_difference(all, u).empty())) {
                result.degrees.push_back(static_cast<uint32_t>(ch.size()));
                for (Id j : ch)
                    result.child_sets.push_back(std::move(live[j]));
            }
            for (Id j : ch)
                Bits().swap(live[j]);
            live[i] = std::move(u);
        }
        return result;
    };
    // Parallelize subtree preparation, keeping canonical set/partition insertion
    // serial and in precisely the original family/postorder/child order.
    const size_t window = size_t(std::max(1, std::min(threads, 64)));
    for (size_t begin = 0; begin < trees.size(); begin += window) {
        const size_t count = std::min(window, trees.size() - begin);
        std::vector<PreparedFamily> prepared(count);
        parallel_for(count, threads, [&](size_t i) {
            Tree scratch;
            prepared[i] = prepare(trees.get(begin + i, scratch));
        });
        for (auto &family : prepared) {
            size_t offset = 0;
            for (uint32_t degree : family.degrees) {
                std::vector<Id> ids;
                ids.reserve(degree);
                for (uint32_t child = 0; child < degree; ++child)
                    ids.push_back(o.sets.intern(family.child_sets[offset++]));
                std::sort(ids.begin(), ids.end());
                uint64_t h = mix(ids.size());
                for (Id a : ids)
                    h = mix(h ^ a);
                auto &bucket = index[h];
                Id known = none;
                for (Id p : bucket) {
                    auto &r = o.partitions[p];
                    if (r.children == ids.size() &&
                        std::equal(ids.begin(), ids.end(), o.child_sets.begin() + r.offset)) {
                        known = p;
                        break;
                    }
                }
                if (known != none) {
                    if (o.partitions[known].frequency == UINT32_MAX)
                        throw std::overflow_error("Partition frequency exceeds uint32");
                    ++o.partitions[known].frequency;
                } else {
                    if (o.partitions.size() >= none)
                        throw std::length_error("Too many rooted partitions");
                    bucket.push_back(o.partitions.size());
                    o.partitions.push_back({o.child_sets.size(), uint32_t(ids.size()), 1});
                    o.child_sets.insert(o.child_sets.end(), ids.begin(), ids.end());
                }
            }
            // The canonical pool owns only its unique sets. Dispose of this
            // family's proposed child storage before merging the next family.
            family = PreparedFamily{};
        }
    }
    return o;
}
Score split_weight(const SetPool &s, Id a, Id b, const Observations &o) {
    Score two = 0;
    for (auto &p : o.partitions) {
        Score val = 0;
        if (p.children == 2) {
            Id c = o.child_sets[p.offset], d = o.child_sets[p.offset + 1];
            uint64_t ac = s.intersect(a, o.sets, c), ad = s.intersect(a, o.sets, d),
                     bc = s.intersect(b, o.sets, c), bd = s.intersect(b, o.sets, d);
            if (ac && bd)
                val += Score(ac) * bd * (ac + bd - 2);
            if (ad && bc)
                val += Score(ad) * bc * (ad + bc - 2);
        } else {
            uint64_t sa = 0, sb = 0;
            for (size_t j = 0; j < p.children; ++j) {
                Id c = o.child_sets[p.offset + j];
                sa += s.intersect(a, o.sets, c);
                sb += s.intersect(b, o.sets, c);
            }
            for (size_t j = 0; j < p.children; ++j) {
                Id c = o.child_sets[p.offset + j];
                uint64_t ac = s.intersect(a, o.sets, c), bc = s.intersect(b, o.sets, c);
                if (ac >= 2)
                    val += Score(ac) * (ac - 1) * (sb - bc);
                if (bc >= 2)
                    val += Score(bc) * (bc - 1) * (sa - ac);
            }
        }
        two += val * p.frequency;
    }
    return two / 2;
}
InferenceResult infer(CandidateSpace &c, const Observations &o, const Registry &r,
                      const Config &cfg) {
    c.finalize();
    auto ids = c.reachable(cfg.prune);
    auto start = std::chrono::steady_clock::now();
    std::vector<Score> w(c.splits.size());
    bool gpu = cfg.compute == Config::GPU;
    std::vector<Score> weights;
    if (gpu) {
        try {
            weights = cuda_weights(c, o, ids, cfg);
        } catch (const std::exception &e) {
            if (cfg.gpu_strict)
                throw;
            log(cfg, std::string("CUDA weights failed; CPU fallback: ") + e.what());
            gpu = false;
        }
    }
    if (!gpu) {
        weights.resize(ids.size());
        parallel_for(ids.size(), cfg.threads, [&](size_t k) {
            const auto &s = c.splits[ids[k]];
            weights[k] = split_weight(c.sets, s.left, s.right, o);
        });
    }
    for (size_t k = 0; k < ids.size(); ++k)
        w[ids[k]] = weights[k];
    log(cfg,
        "Weight calculation: " + std::to_string(ids.size()) + " scored splits; " +
            (gpu ? "CUDA" : "CPU") + " " +
            std::to_string(
                std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()) +
            " s");
    if (cfg.option("--verify-weights")) {
        std::string path = cfg.output + ".weights.tsv";
        std::ofstream f(path);
        if (!f)
            throw std::runtime_error("Cannot open weight diagnostic: " + path);
        for (Id i : ids) {
            auto &s = c.splits[i];
            f << i << '\t' << score_string(w[i]) << '\t';
            for (Id t : c.sets.member_ids(s.left))
                f << r.names[t] << ',';
            f << '\t';
            for (Id t : c.sets.member_ids(s.right))
                f << r.names[t] << ',';
            f << '\n';
        }
    }
    std::vector<Id> order(c.sets.records.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(),
                     [&](Id a, Id b) { return c.sets.count(a) < c.sets.count(b); });
    std::vector<Score> dp(order.size());
    std::vector<Id> chosen(order.size(), none);
    for (Id p : order) {
        bool found = false;
        for (size_t k = c.offsets[p]; k < c.offsets[p + 1]; ++k) {
            Id i = c.transitions[k];
            auto &s = c.splits[i];
            Score v = w[i] + dp[s.left] + dp[s.right];
            if (!found || v > dp[p]) {
                found = true;
                dp[p] = v;
                chosen[p] = i;
            }
        }
    }
    Tree t;
    std::vector<std::pair<Id, bool>> stack{{c.root, false}};
    std::vector<Id> node(order.size(), none);
    while (!stack.empty()) {
        auto [p, done] = stack.back();
        stack.pop_back();
        Id i = chosen[p];
        if (i == none) {
            std::vector<Id> ch;
            for (Id tax : c.sets.member_ids(p))
                ch.push_back(t.add_leaf(tax));
            node[p] = ch.size() == 1 ? ch[0] : t.add_internal(ch);
            continue;
        }
        auto &s = c.splits[i];
        if (!done) {
            stack.push_back({p, true});
            stack.push_back({s.right, false});
            stack.push_back({s.left, false});
        } else
            node[p] = t.add_internal({node[s.left], node[s.right]});
    }
    t.root = node[c.root];
    t.index();
    size_t n = 0;
    for (auto e : c.eligible)
        n += e;
    return {std::move(t), dp[c.root], n, c.splits.size(), ids.size()};
}
Focus cpu_focus(const Observations &o, size_t n, Id x, const std::vector<Id> &sel) {
    Focus f;
    f.n = n;
    f.selected = sel;
    size_t m = sel.size();
    f.pair.assign(m * m, 0);
    f.sister.assign(m * m, 0);
    std::vector<int> map(n, -1);
    for (size_t i = 0; i < m; ++i)
        map.at(sel[i]) = i;
    for (auto &p : o.partitions)
        for (size_t side = 0; side < p.children; ++side) {
            Id a = o.child_sets[p.offset + side];
            if (!o.sets.contains(a, x))
                continue;
            auto inside = o.sets.member_ids(a);
            for (size_t out = 0; out < p.children; ++out) {
                if (side == out)
                    continue;
                auto outside = o.sets.member_ids(o.child_sets[p.offset + out]);
                for (size_t i = 0; i < outside.size(); ++i) {
                    Id u = outside[i];
                    if (u == x || map[u] < 0)
                        continue;
                    size_t ui = map[u];
                    for (size_t j = i + 1; j < outside.size(); ++j) {
                        Id v = outside[j];
                        if (v != x && map[v] >= 0)
                            f.pair[ui * m + map[v]] += p.frequency;
                    }
                    for (Id v : inside)
                        if (v != x && u != v && map[v] >= 0)
                            f.sister[ui * m + map[v]] += p.frequency;
                }
            }
        }
    return f;
}
uint64_t Focus::support(Id a, Id b, Id c, Id x) const {
    if (a == b || a == c || b == c)
        return 0;
    if (a != x && b != x && c != x)
        throw std::invalid_argument("Triplet excludes focus taxon");
    auto pos = [&](Id t) {
        auto it = std::find(selected.begin(), selected.end(), t);
        if (it == selected.end())
            throw std::out_of_range("Taxon outside focused slice");
        return size_t(it - selected.begin());
    };
    size_t m = selected.size();
    if (c == x) {
        if (a > b)
            std::swap(a, b);
        return pair[pos(a) * m + pos(b)];
    }
    Id other = a == x ? b : a;
    return sister[pos(c) * m + pos(other)];
}
} // namespace stelar
