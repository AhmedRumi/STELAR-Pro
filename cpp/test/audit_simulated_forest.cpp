#include "stelar/core.hpp"
#include <fstream>
#include <iostream>

int main(int argc, char **argv) {
    try {
        using namespace stelar;
        if (argc != 4)
            throw std::invalid_argument("usage: audit INPUT TRUTH OUTPUT.json");
        Registry registry, reference;
        auto genes = read_trees_parallel(argv[1], registry, 28);
        auto truth = read_trees(argv[2], reference);
        auto species = registry.names, expected = reference.names;
        std::sort(species.begin(), species.end());
        std::sort(expected.begin(), expected.end());
        if (genes.size() != 1000 || truth.size() != 1 || species != expected || species.size() != 5001)
            throw std::runtime_error("wrong family count or species universe");
        uint64_t leaves = 0, distinct = 0, multicopy = 0, minimum = UINT64_MAX, maximum = 0;
        std::vector<uint32_t> count(registry.size());
        std::vector<Id> touched;
        for (const auto &tree : genes) {
            if (!tree.binary())
                throw std::runtime_error("nonbinary simulated gene tree");
            minimum = std::min<uint64_t>(minimum, tree.leaves.size());
            maximum = std::max<uint64_t>(maximum, tree.leaves.size());
            leaves += tree.leaves.size();
            touched.clear();
            for (Id taxon : tree.leaves)
                if (!count[taxon]++)
                    touched.push_back(taxon);
            distinct += touched.size();
            for (Id taxon : touched) {
                multicopy += count[taxon] > 1;
                count[taxon] = 0;
            }
        }
        std::ofstream out(argv[3]);
        if (!out)
            throw std::runtime_error("cannot write audit result");
        out << "{\"families\":" << genes.size() << ",\"species\":" << species.size()
            << ",\"total_gene_leaves\":" << leaves << ",\"sum_distinct_species\":" << distinct
            << ",\"sum_multicopy_species\":" << multicopy << ",\"min_gene_leaves\":" << minimum
            << ",\"max_gene_leaves\":" << maximum << ",\"all_binary\":true}\n";
        std::cout << "Independent C++ audit PASS: " << genes.size() << " binary families, "
                  << species.size() << " species, " << leaves << " gene leaves\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
