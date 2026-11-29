// Exact rank by simultaneous eigenspaces of disjoint transpositions.
// Compile with c++ -O3 -std=c++17 and run with the number of pairs (at most 8).
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <stdexcept>
#include <unordered_set>
#include <vector>

using Match = std::array<uint8_t, 16>;
using Bytes = std::vector<uint8_t>;

struct Orbit {
    Match representative;
    std::vector<Match> elements;
    std::vector<unsigned> transport;
    std::vector<unsigned> stabilizer;
};

uint64_t pack(const Match &matching, int sites) {
    uint64_t key = 0;
    for (int i = 0; i < sites; ++i) key |= uint64_t(matching[i]) << (4*i);
    return key;
}

struct SignedPermutation {
    Match image;
    unsigned signature;
};

constexpr unsigned exterior_sign = 1u << 20;

void make_orbits(int sites, bool holes, const std::vector<SignedPermutation> &group,
                 Match &matching, unsigned free_sites,
                 std::unordered_set<uint64_t> &seen, std::vector<Orbit> &orbits) {
    if (free_sites) {
        int i = __builtin_ctz(free_sites);
        free_sites ^= 1u << i;
        for (unsigned choices = free_sites; choices; choices &= choices-1) {
            int j = __builtin_ctz(choices);
            matching[i] = j;
            matching[j] = i;
            make_orbits(sites, holes, group, matching, free_sites ^ (1u << j), seen, orbits);
        }
        return;
    }
    auto key = pack(matching, sites);
    if (seen.count(key)) return;
    Orbit orbit{matching, {}, {}, {}};
    std::vector<int> ends;
    if (holes)
        for (int i = 0; i < sites; ++i)
            if (matching[i] == i) ends.push_back(i);
    for (const auto &g : group) {
        unsigned h = g.signature;
        for (size_t i = 0; i < ends.size(); ++i)
            for (size_t j = i+1; j < ends.size(); ++j)
                if (g.image[ends[i]] > g.image[ends[j]]) h ^= exterior_sign;
        Match image{};
        for (int i = 0; i < sites; ++i) image[g.image[i]] = g.image[matching[i]];
        auto other = pack(image, sites);
        if (other == key) orbit.stabilizer.push_back(h);
        if (seen.insert(other).second) {
            orbit.elements.push_back(image);
            orbit.transport.push_back(h);
        }
    }
    orbits.push_back(std::move(orbit));
}

// Conjugation by pair permutations identifies sign characters of equal
// weight. In the optional exterior test the final four sites carry sign(S4).
std::vector<SignedPermutation> group_elements(int ordinary_pairs, int interchanges,
                                               bool exterior) {
    std::vector<SignedPermutation> group;
    std::array<int, 4> perm{0,1,2,3};
    do {
        unsigned inversions = 0;
        for (int i = 0; i < 4; ++i)
            for (int j = i+1; j < 4; ++j) inversions += perm[i] > perm[j];
        for (unsigned h = 0; h < 1u << (ordinary_pairs + interchanges); ++h) {
            SignedPermutation g{};
            for (int i = 0; i < 2*ordinary_pairs; ++i) {
                int flip = (h >> (i/2)) & 1u;
                int exchange = (h >> (ordinary_pairs + i/4)) & 1u;
                g.image[i] = i ^ flip ^ (2*exchange);
            }
            if (exterior)
                for (int i = 0; i < 4; ++i) g.image[2*ordinary_pairs+i] = 2*ordinary_pairs+perm[i];
            g.signature = h | ((inversions%2) ? exterior_sign : 0);
            group.push_back(g);
        }
    } while (exterior && std::next_permutation(perm.begin(), perm.end()));
    return group;
}

bool connected(const Match &a, const Match &b, int pairs) {
    int vertex = 0, steps = 0;
    do {
        vertex = a[b[vertex]];
        ++steps;
    } while (vertex);
    return steps == pairs;
}

int through_sign(const Match &a, const Match &b, int sites) {
    // Follow the alternating path out of each left hole. A sign survives
    // antisymmetrisation only for four through paths and no closed component.
    int ends[4], count = 0, visited = 0, inversions = 0;
    for (int start = 0; start < sites; ++start) {
        if (a[start] != start) continue;
        int pos = start;
        ++visited;
        while (b[pos] != pos) {
            pos = b[pos];
            if (a[pos] == pos) return 0;
            pos = a[pos];
            visited += 2;
        }
        for (int i = 0; i < count; ++i) inversions += ends[i] > pos;
        ends[count++] = pos;
    }
    return visited == sites ? (inversions%2 ? -1 : 1) : 0;
}

long long choose(int n, int k) {
    long long c = 1;
    for (int i = 1; i <= k; ++i) c = c*(n-i+1)/i;
    return c;
}

int rank_mod(const std::vector<std::vector<short>> &matrix, int p) {
    int size = matrix.size();
    std::vector<Bytes> rows(size, Bytes(size));
    for (int i = 0; i < size; ++i)
        for (int j = 0; j < size; ++j) rows[i][j] = (matrix[i][j] % p + p) % p;
    std::vector<Bytes> subtract(p, Bytes(size));
    int rank = 0;
    for (int col = 0; col < size; ++col) {
        int pivot = rank;
        while (pivot < size && rows[pivot][col] == 0) ++pivot;
        if (pivot == size) continue;
        std::swap(rows[pivot], rows[rank]);
        for (int mul = 1; mul < p; ++mul) {
            auto &lookup = subtract[mul*rows[rank][col] % p];
            for (int j = col; j < size; ++j) lookup[j] = mul*rows[rank][j] % p;
        }
        for (int i = rank+1; i < size; ++i) {
            if (!rows[i][col]) continue;
            const auto &lookup = subtract[rows[i][col]];
            for (int j = col; j < size; ++j) {
                int delta = rows[i][j] - lookup[j];
                rows[i][j] = delta < 0 ? delta+p : delta;
            }
        }
        ++rank;
    }
    return rank;
}

struct CharacterBlock {
    unsigned character;
    long long copies;
    std::vector<int> index;
    std::vector<std::vector<uint64_t>> negative;
    std::vector<std::vector<short>> matrix;

    CharacterBlock(unsigned chi, long long multiplicity, const std::vector<Orbit> &orbits)
        : character(chi), copies(multiplicity), index(orbits.size(), -1),
          negative(orbits.size()) {
        auto odd = [chi](unsigned h) { return __builtin_parity(chi & h); };
        int size = 0;
        for (size_t i = 0; i < orbits.size(); ++i) {
            const auto &o = orbits[i];
            if (std::any_of(o.stabilizer.begin(), o.stabilizer.end(), odd)) continue;
            index[i] = size++;
            auto &bits = negative[i];
            bits.resize((o.transport.size()+63)/64);
            for (size_t t = 0; t < o.transport.size(); ++t)
                if (odd(o.transport[t])) bits[t/64] |= uint64_t(1) << (t%64);
        }
        matrix.assign(size, std::vector<short>(size));
    }
};

unsigned low_bits(int count) { return (1u << count)-1; }

int main(int argc, char **argv) {
    if (argc < 2 || argc > 3) throw std::runtime_error("supply pairs and optionally simple, exterior or holes");
    int pairs = std::stoi(argv[1]);
    if (pairs < 1 || pairs > 8) throw std::runtime_error("unsupported size");
    bool simple = argc == 3 && std::string(argv[2]) == "simple";
    bool exterior = argc == 3 && std::string(argv[2]) == "exterior";
    bool holes = argc == 3 && std::string(argv[2]) == "holes";
    if (holes && pairs < 2) throw std::runtime_error("need four ordinary sites");
    if (argc == 3 && !simple && !exterior && !holes) throw std::runtime_error("unknown mode");
    if (exterior && pairs < 4) throw std::runtime_error("need eight sites for exterior mode");
    int ordinary = pairs - (exterior ? 2 : 0);
    std::vector<int> primes = (exterior || holes) ? std::vector<int>{5} : std::vector<int>{3,5,7,11,13};
    std::map<int, long long> total;
    long long dimension = 0, matchings = 1;
    for (int i = 1; i < 2*pairs; i += 2) matchings *= i;

    if (holes) {
        matchings = choose(2*pairs, 4);
        for (int i = 1; i < 2*pairs-4; i += 2) matchings *= i;
    }
    for (int groups = 0; groups <= ordinary/2; ++groups) {
        std::vector<std::pair<unsigned, long long>> characters;
        for (int w = 0; w <= ordinary; ++w) {
            int neg = simple ? 0 : w/2, pos = simple ? 0 : (ordinary-w)/2;
            if (groups != neg+pos) continue;
            // Place the negative paired slots first. Any remaining negative
            // singleton comes after all paired slots.
            unsigned chi = simple ? low_bits(w) : low_bits(2*neg);
            if (!simple && w%2) chi |= 1u << (2*groups);
            for (int i = 0; i <= neg; ++i)
                for (int j = 0; j <= pos; ++j) {
                    unsigned exchanges = low_bits(i) | (low_bits(j) << neg);
                    long long count = choose(ordinary,w)*choose(neg,i)*choose(pos,j);
                    characters.emplace_back(chi | (exchanges << ordinary) | ((exterior || holes) ? exterior_sign : 0), count);
                }
        }
        if (characters.empty()) continue;
        Match matching{};
        std::vector<Orbit> orbits;
        {
            std::unordered_set<uint64_t> seen;
            auto group = group_elements(ordinary, groups, exterior);
            if (holes) {
                for (unsigned mask = 0; mask <= low_bits(2*pairs); ++mask) {
                    if (__builtin_popcount(mask) != 4) continue;
                    for (int i = 0; i < 2*pairs; ++i)
                        if (mask & (1u << i)) matching[i] = i;
                    make_orbits(2*pairs, true, group, matching, low_bits(2*pairs)^mask, seen, orbits);
                }
            } else {
                make_orbits(2*pairs, false, group, matching, low_bits(2*pairs), seen, orbits);
            }
            if (seen.size() != static_cast<size_t>(matchings))
                throw std::runtime_error("orbit enumeration failed");
        }
        std::vector<CharacterBlock> blocks;
        for (auto [chi, count] : characters) blocks.emplace_back(chi, count, orbits);
        std::cout << "pair interchanges " << groups << ", orbits " << orbits.size()
                  << ", character blocks " << blocks.size() << std::endl;
        for (size_t j = 0; j < orbits.size(); ++j) {
            const auto &oj = orbits[j];
            std::vector<uint64_t> hits((oj.elements.size()+63)/64);
            std::vector<uint64_t> negative_hits(hits.size());
            for (size_t i = j; i < orbits.size(); ++i) {
                const auto &oi = orbits[i];
                std::fill(hits.begin(), hits.end(), 0);
                std::fill(negative_hits.begin(), negative_hits.end(), 0);
                int n = 0;
                for (size_t t = 0; t < oj.elements.size(); ++t) {
                    int v = holes ? through_sign(oi.representative, oj.elements[t], 2*pairs)
                                  : connected(oi.representative, oj.elements[t], pairs);
                    if (!v) continue;
                    hits[t/64] |= uint64_t(1) << (t%64);
                    if (v < 0) negative_hits[t/64] |= uint64_t(1) << (t%64);
                    n += v;
                }
                for (auto &block : blocks) {
                    int r = block.index[i], c = block.index[j];
                    if (r < 0 || c < 0) continue;
                    int entry = n;
                    for (size_t k = 0; k < hits.size(); ++k)
                        entry -= 2*__builtin_popcountll(hits[k] & block.negative[j][k]);
                    if (holes)
                        for (size_t k = 0; k < hits.size(); ++k)
                            entry += 4*__builtin_popcountll(negative_hits[k] & block.negative[j][k]);
                    block.matrix[r][c] = entry;
                    int numerator = entry * int(oi.elements.size());
                    int divisor = int(oj.elements.size());
                    if (numerator % divisor) throw std::runtime_error("orbit symmetry failed");
                    block.matrix[c][r] = numerator / divisor;
                }
            }
        }
        for (const auto &block : blocks) {
            int size = block.matrix.size();
            dimension += size*block.copies;
            std::cout << "character " << block.character << " copies " << block.copies
                      << " dimension " << size << " ranks";
            for (int p : primes) {
                int r = rank_mod(block.matrix, p);
                total[p] += r*block.copies;
                std::cout << ' ' << r;
            }
            std::cout << std::endl;
        }
    }
    long long expected = matchings;
    if (exterior) {
        expected = choose(2*ordinary, 4);
        for (int i = 1; i < 2*ordinary-4; i += 2) expected *= i;
    }
    if (dimension != expected) throw std::runtime_error("character dimension mismatch");
    std::cout << "sites " << 2*pairs << " character-space dimension " << dimension << '\n';
    for (int p : primes) std::cout << "rank modulo " << p << " = " << total[p] << '\n';
}
