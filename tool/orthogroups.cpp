#include <algorithm>
#include <atomic>
#include <cctype>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace {

struct Protein {
    std::string id;
    std::string sequence;
    int genome = -1;
    std::vector<uint32_t> km3;
    std::vector<uint32_t> km4;
};

struct Edge {
    int target = -1;
    int target_genome = -1;
    float score = 0.0f;
};

struct TarMember {
    std::string name;
    std::string data;
};

class DisjointSet {
public:
    explicit DisjointSet(size_t n) : parent_(n), size_(n, 1) {
        for (size_t i = 0; i < n; ++i) parent_[i] = static_cast<int>(i);
    }

    int find(int x) {
        int root = x;
        while (parent_[root] != root) root = parent_[root];
        while (parent_[x] != x) {
            int next = parent_[x];
            parent_[x] = root;
            x = next;
        }
        return root;
    }

    void join(int a, int b) {
        a = find(a);
        b = find(b);
        if (a == b) return;
        if (size_[a] < size_[b]) std::swap(a, b);
        parent_[b] = a;
        size_[a] += size_[b];
    }

private:
    std::vector<int> parent_;
    std::vector<int> size_;
};

[[noreturn]] void fail(const std::string &message) {
    throw std::runtime_error(message);
}

uint64_t parse_octal(const char *p, size_t n) {
    uint64_t value = 0;
    for (size_t i = 0; i < n; ++i) {
        if (p[i] >= '0' && p[i] <= '7') {
            value = (value << 3) + static_cast<unsigned>(p[i] - '0');
        }
    }
    return value;
}

std::string tar_field(const char *p, size_t n) {
    size_t end = 0;
    while (end < n && p[end] != '\0') ++end;
    return std::string(p, end);
}

std::vector<TarMember> read_tar(const std::string &path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) fail("cannot open input archive");
    std::vector<TarMember> members;
    char header[512];
    while (true) {
        input.read(header, sizeof(header));
        std::streamsize got = input.gcount();
        if (got == 0) break;
        if (got != static_cast<std::streamsize>(sizeof(header))) fail("truncated tar header");
        bool zero = true;
        for (char c : header) if (c != '\0') { zero = false; break; }
        if (zero) break;
        const unsigned char type = static_cast<unsigned char>(header[156]);
        if (type != 0 && type != '0') fail("archive contains a non-regular member");
        std::string name = tar_field(header, 100);
        uint64_t size = parse_octal(header + 124, 12);
        if (name.empty() || name.find('/') != std::string::npos ||
            name.size() < 4 || name.substr(name.size() - 4) != ".faa") {
            fail("archive member is not a flat .faa file");
        }
        if (size > static_cast<uint64_t>(std::numeric_limits<size_t>::max())) fail("member too large");
        TarMember member;
        member.name = std::move(name);
        member.data.resize(static_cast<size_t>(size));
        if (size != 0) {
            input.read(member.data.data(), static_cast<std::streamsize>(size));
            if (input.gcount() != static_cast<std::streamsize>(size)) fail("truncated tar member");
        }
        members.push_back(std::move(member));
        uint64_t padding = (512 - (size & 511)) & 511;
        if (padding != 0) input.seekg(static_cast<std::streamoff>(padding), std::ios::cur);
        if (!input) fail("truncated tar padding");
    }
    if (members.empty()) fail("archive has no FASTA members");
    return members;
}

void add_fasta(const TarMember &member, int genome, std::vector<Protein> &proteins) {
    const std::string &data = member.data;
    std::string id;
    std::string seq;
    auto finish = [&]() {
        if (id.empty()) fail("FASTA record has an empty identifier");
        Protein p;
        p.id = id;
        p.sequence = std::move(seq);
        p.genome = genome;
        proteins.push_back(std::move(p));
        id.clear();
        seq.clear();
    };
    size_t pos = 0;
    while (pos <= data.size()) {
        size_t end = data.find('\n', pos);
        if (end == std::string::npos) end = data.size();
        size_t begin = pos;
        if (begin < end && data[begin] == '\r') ++begin;
        if (begin < end && data[begin] == '>') {
            if (!id.empty()) finish();
            size_t h = begin + 1;
            while (h < end && std::isspace(static_cast<unsigned char>(data[h]))) ++h;
            size_t e = h;
            while (e < end && !std::isspace(static_cast<unsigned char>(data[e]))) ++e;
            id = data.substr(h, e - h);
        } else if (!id.empty()) {
            for (size_t j = begin; j < end; ++j) {
                unsigned char c = static_cast<unsigned char>(data[j]);
                if (!std::isspace(c)) seq.push_back(static_cast<char>(std::toupper(c)));
            }
        }
        if (end == data.size()) break;
        pos = end + 1;
    }
    if (!id.empty()) finish();
    if (proteins.empty() || proteins.back().genome != genome) fail("FASTA member has no records");
}

int aa_value(char c) {
    if (c >= 'A' && c <= 'Z') return c - 'A' + 1;
    return 0;
}

void make_kmers(std::string const &sequence, unsigned k, std::vector<uint32_t> &out) {
    out.clear();
    if (sequence.size() < k) return;
    uint32_t code = 0;
    unsigned valid = 0;
    uint32_t power = 1;
    for (unsigned i = 1; i < k; ++i) power *= 27;
    for (char c : sequence) {
        int a = aa_value(c);
        if (a == 0) {
            code = 0;
            valid = 0;
            continue;
        }
        code = (code % power) * 27 + static_cast<uint32_t>(a);
        if (++valid >= k) out.push_back(code);
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
}

float score_pair(const Protein &a, const Protein &b) {
    size_t i4 = 0, j4 = 0;
    int shared4 = 0;
    while (i4 < a.km4.size() && j4 < b.km4.size()) {
        if (a.km4[i4] == b.km4[j4]) {
            ++shared4;
            ++i4;
            ++j4;
        } else if (a.km4[i4] < b.km4[j4]) {
            ++i4;
        } else {
            ++j4;
        }
    }
    int denom4 = static_cast<int>(std::max(a.km4.size(), b.km4.size()));
    if (denom4 == 0) return 0.0f;
    size_t i3 = 0, j3 = 0;
    int shared3 = 0;
    while (i3 < a.km3.size() && j3 < b.km3.size()) {
        if (a.km3[i3] == b.km3[j3]) {
            ++shared3;
            ++i3;
            ++j3;
        } else if (a.km3[i3] < b.km3[j3]) {
            ++i3;
        } else {
            ++j3;
        }
    }
    int denom3 = static_cast<int>(a.km3.size() + b.km3.size() - shared3);
    float s3 = denom3 > 0 ? static_cast<float>(shared3) / static_cast<float>(denom3) : 0.0f;
    return static_cast<float>(shared4) / static_cast<float>(denom4) + 0.03f * s3;
}

struct SearchData {
    std::vector<Protein> *proteins = nullptr;
    std::vector<std::vector<int>> post3;
    std::vector<std::vector<int>> post4;
    std::vector<std::vector<Edge>> best;
    int genome_count = 0;
    int protein_count = 0;
};

void search_worker(SearchData &data, std::atomic<int> &next, int thread_id, int thread_count) {
    const int n = data.protein_count;
    const int gcount = data.genome_count;
    const auto &proteins = *data.proteins;
    std::vector<int> mark(static_cast<size_t>(n), -1);
    std::vector<int> count4(static_cast<size_t>(n), 0);
    std::vector<int> count3(static_cast<size_t>(n), 0);
    std::vector<int> touched;
    touched.reserve(4096);
    std::vector<int> touched_genomes;
    std::vector<int> best_target(static_cast<size_t>(gcount), -1);
    std::vector<float> best_score(static_cast<size_t>(gcount), -1.0f);
    const int post4_cap = (n <= 50000) ? std::numeric_limits<int>::max() : 8192;
    const int post3_cap = (n <= 20000) ? std::numeric_limits<int>::max() : 2048;

    while (true) {
        int i = next.fetch_add(1, std::memory_order_relaxed);
        if (i >= n) break;
        int stamp = i + 1;
        touched.clear();
        const Protein &query = proteins[static_cast<size_t>(i)];
        for (uint32_t code : query.km4) {
            const auto &posting = data.post4[code];
            if (static_cast<int>(posting.size()) > post4_cap) continue;
            for (int j : posting) {
                if (proteins[static_cast<size_t>(j)].genome == query.genome) continue;
                if (mark[static_cast<size_t>(j)] != stamp) {
                    mark[static_cast<size_t>(j)] = stamp;
                    count4[static_cast<size_t>(j)] = 1;
                    count3[static_cast<size_t>(j)] = 0;
                    touched.push_back(j);
                } else {
                    ++count4[static_cast<size_t>(j)];
                }
            }
        }
        // The 3-mer index is only a tie-breaker for candidates already
        // supported by a 4-mer. This keeps common amino-acid trigrams from
        // turning the search into a dense comparison.
        for (uint32_t code : query.km3) {
            const auto &posting = data.post3[code];
            if (static_cast<int>(posting.size()) > post3_cap) continue;
            for (int j : posting) {
                if (mark[static_cast<size_t>(j)] == stamp)
                    ++count3[static_cast<size_t>(j)];
            }
        }
        touched_genomes.clear();
        for (int j : touched) {
            const Protein &candidate = proteins[static_cast<size_t>(j)];
            int target_genome = candidate.genome;
            int k4den = std::max(query.km4.size(), candidate.km4.size());
            if (k4den == 0) continue;
            float s4 = static_cast<float>(count4[static_cast<size_t>(j)]) / static_cast<float>(k4den);
            int k3den = static_cast<int>(query.km3.size() + candidate.km3.size() - count3[static_cast<size_t>(j)]);
            float s3 = k3den > 0 ? static_cast<float>(count3[static_cast<size_t>(j)]) / static_cast<float>(k3den) : 0.0f;
            float score = s4 + 0.03f * s3;
            if (best_target[static_cast<size_t>(target_genome)] < 0) {
                best_target[static_cast<size_t>(target_genome)] = j;
                best_score[static_cast<size_t>(target_genome)] = score;
                touched_genomes.push_back(target_genome);
            } else {
                int old = best_target[static_cast<size_t>(target_genome)];
                float old_score = best_score[static_cast<size_t>(target_genome)];
                if (score > old_score || (score == old_score && j < old)) {
                    best_target[static_cast<size_t>(target_genome)] = j;
                    best_score[static_cast<size_t>(target_genome)] = score;
                }
            }
        }
        auto &edges = data.best[static_cast<size_t>(i)];
        edges.clear();
        edges.reserve(touched_genomes.size());
        for (int target_genome : touched_genomes) {
            edges.push_back(Edge{best_target[static_cast<size_t>(target_genome)], target_genome,
                                 best_score[static_cast<size_t>(target_genome)]});
            best_target[static_cast<size_t>(target_genome)] = -1;
            best_score[static_cast<size_t>(target_genome)] = -1.0f;
        }
        std::sort(edges.begin(), edges.end(), [](const Edge &a, const Edge &b) {
            return a.target_genome < b.target_genome;
        });
    }
    (void)thread_id;
    (void)thread_count;
}

const Edge *find_edge(const std::vector<Edge> &edges, int genome) {
    auto it = std::lower_bound(edges.begin(), edges.end(), genome,
                               [](const Edge &e, int g) { return e.target_genome < g; });
    if (it != edges.end() && it->target_genome == genome) return &*it;
    return nullptr;
}

int run(const std::string &archive_path, const std::string &output_path, int requested_threads) {
    auto members = read_tar(archive_path);
    std::vector<Protein> proteins;
    for (size_t genome = 0; genome < members.size(); ++genome) {
        size_t before = proteins.size();
        add_fasta(members[genome], static_cast<int>(genome), proteins);
        if (proteins.size() == before) fail("empty FASTA member");
        members[genome].data.clear();
        members[genome].data.shrink_to_fit();
    }
    // Input IDs are promised to be globally unique by the contract; checking
    // here also prevents malformed input from producing an invalid partition.
    std::sort(proteins.begin(), proteins.end(), [](const Protein &a, const Protein &b) {
        return a.id < b.id;
    });
    if (std::adjacent_find(proteins.begin(), proteins.end(),
                           [](const Protein &a, const Protein &b) { return a.id == b.id; }) != proteins.end())
        fail("duplicate protein ID");
    // Sorting by opaque ID gives stable tie breaking and group labels even if
    // tar member order varies.
    const int n = static_cast<int>(proteins.size());
    if (n == 0) fail("no proteins in archive");
    const int gcount = static_cast<int>(members.size());
    for (Protein &p : proteins) {
        make_kmers(p.sequence, 3, p.km3);
        make_kmers(p.sequence, 4, p.km4);
    }
    SearchData data;
    data.proteins = &proteins;
    data.genome_count = gcount;
    data.protein_count = n;
    data.post3.resize(27 * 27 * 27);
    data.post4.resize(27 * 27 * 27 * 27);
    for (int i = 0; i < n; ++i) {
        for (uint32_t code : proteins[static_cast<size_t>(i)].km3) data.post3[code].push_back(i);
        for (uint32_t code : proteins[static_cast<size_t>(i)].km4) data.post4[code].push_back(i);
    }
    data.best.resize(static_cast<size_t>(n));
    int thread_count = requested_threads > 0 ? requested_threads : 1;
    thread_count = std::min(thread_count, std::max(1, n));
    std::atomic<int> next(0);
    std::vector<std::thread> workers;
    workers.reserve(static_cast<size_t>(thread_count));
    for (int t = 0; t < thread_count; ++t)
        workers.emplace_back(search_worker, std::ref(data), std::ref(next), t, thread_count);
    for (auto &worker : workers) worker.join();

    DisjointSet dsu(static_cast<size_t>(n));
    constexpr float reciprocal_cutoff = 0.020f;
    constexpr float strong_one_way_cutoff = 0.090f;
    for (int i = 0; i < n; ++i) {
        for (const Edge &edge : data.best[static_cast<size_t>(i)]) {
            if (edge.score >= strong_one_way_cutoff) {
                dsu.join(i, edge.target);
                continue;
            }
            if (edge.score < reciprocal_cutoff) continue;
            const Edge *reverse = find_edge(data.best[static_cast<size_t>(edge.target)], proteins[static_cast<size_t>(i)].genome);
            if (reverse != nullptr && reverse->target == i && reverse->score >= reciprocal_cutoff)
                dsu.join(i, edge.target);
        }
    }

    // A recent duplicate can be too divergent to win a reciprocal search,
    // yet still have several weak seeds to a well-supported component. Look
    // only from very small components and accept a component link when its
    // strongest cross-genome pair is clear. This is deliberately conservative:
    // it repairs short post-split duplicate components without making a
    // second dense all-pairs graph.
    std::vector<int> component_size(static_cast<size_t>(n), 0);
    for (int i = 0; i < n; ++i) ++component_size[static_cast<size_t>(dsu.find(i))];
    std::vector<int> root_mark(static_cast<size_t>(n), -1);
    std::vector<float> root_score(static_cast<size_t>(n), -1.0f);
    std::vector<int> root_target(static_cast<size_t>(n), -1);
    std::vector<int> touched_roots;
    std::vector<std::pair<int, int>> component_links;
    const int component_posting_cap = (n <= 50000) ? std::numeric_limits<int>::max() : 8192;
    for (int i = 0; i < n; ++i) {
        int small_root = dsu.find(i);
        if (component_size[static_cast<size_t>(small_root)] > 3) continue;
        touched_roots.clear();
        const Protein &query = proteins[static_cast<size_t>(i)];
        for (uint32_t code : query.km4) {
            const auto &posting = data.post4[code];
            if (static_cast<int>(posting.size()) > component_posting_cap) continue;
            for (int j : posting) {
                if (proteins[static_cast<size_t>(j)].genome == query.genome) continue;
                int target_root = dsu.find(j);
                if (target_root == small_root) continue;
                if (component_size[static_cast<size_t>(target_root)] <=
                    component_size[static_cast<size_t>(small_root)]) continue;
                if (root_mark[static_cast<size_t>(target_root)] != small_root) {
                    root_mark[static_cast<size_t>(target_root)] = small_root;
                    root_score[static_cast<size_t>(target_root)] = -1.0f;
                    root_target[static_cast<size_t>(target_root)] = -1;
                    touched_roots.push_back(target_root);
                }
                float score = score_pair(query, proteins[static_cast<size_t>(j)]);
                if (score > root_score[static_cast<size_t>(target_root)] ||
                    (score == root_score[static_cast<size_t>(target_root)] &&
                     (root_target[static_cast<size_t>(target_root)] < 0 || j < root_target[static_cast<size_t>(target_root)]))) {
                    root_score[static_cast<size_t>(target_root)] = score;
                    root_target[static_cast<size_t>(target_root)] = j;
                }
            }
        }
        for (int target_root : touched_roots) {
            if (root_score[static_cast<size_t>(target_root)] >= 0.030f)
                component_links.emplace_back(small_root, root_target[static_cast<size_t>(target_root)]);
        }
    }
    for (const auto &link : component_links) dsu.join(link.first, link.second);

    std::vector<std::vector<int>> groups(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) groups[static_cast<size_t>(dsu.find(i))].push_back(i);
    std::vector<int> roots;
    for (int i = 0; i < n; ++i) if (!groups[static_cast<size_t>(i)].empty()) roots.push_back(i);
    std::sort(roots.begin(), roots.end(), [&](int a, int b) {
        return groups[static_cast<size_t>(a)][0] < groups[static_cast<size_t>(b)][0];
    });
    std::ofstream output(output_path);
    if (!output) fail("cannot open output path");
    for (size_t group_no = 0; group_no < roots.size(); ++group_no) {
        const auto &group = groups[static_cast<size_t>(roots[group_no])];
        std::string group_id = "OG" + std::to_string(group_no + 1);
        for (int i : group) output << group_id << '\t' << proteins[static_cast<size_t>(i)].id << '\n';
    }
    if (!output) fail("failed while writing output");
    return 0;
}

} // namespace

int main(int argc, char **argv) {
    if (argc != 4) {
        std::cerr << "usage: run.sh <proteomes.tar> <out.tsv> <threads>\n";
        return 2;
    }
    try {
        int threads = std::stoi(argv[3]);
        return run(argv[1], argv[2], threads);
    } catch (const std::exception &error) {
        std::cerr << "KmerRoot: " << error.what() << '\n';
        return 1;
    }
}
