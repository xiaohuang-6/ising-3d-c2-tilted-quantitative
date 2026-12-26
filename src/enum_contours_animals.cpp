// Independent rooted 3D Ising closed-contour enumerator (Method B: 18-neighbor cube animals).
//
// For every even area m <= 26, a finite edge-connected closed even Z_2-plaquette cochain
// gamma in Z^3 is in EXACT bijection with a finite 18-connected (face-or-edge-adjacent)
// set of unit cubes V subset Z^3 with |partial V| = m:
//   - Any finite face-connected cavity in Z^3 \ V has >= 1 cube surrounded on all 6 faces
//     by V, forcing |V| >= 6 and (by Loomis-Whitney) |partial(V u C)| >= ceil_even(6 * 7^(2/3)) = 22,
//     so |partial V| >= 22 + 6 = 28 > 26!
//   - For |partial V| <= 20, strictly |V| <= 5 (any 6-cube set has A_xy+A_yz+A_zx >= 11 => |dV| >= 22,
//     since a (3,3,4) projection fits at most 5 cubes; and |V|>=7 gives |dV|>=ceil_even(6*7^(2/3))=22).
//   - For |partial V| <= 22, strictly |V| <= 6 (min area of 7 cubes is 24: 2x2x2 minus 1 corner)!
//
// Enumerates every canonical (lexicographically minimum cube = (0,0,0)) 18-connected
// cube animal V of size k <= max_k via Redelmeier's exact algorithm, computes exact
// |partial V|, |E_x(partial V)|, |P_z(partial V)|, and sums over all distinct lattice
// translations (using exact cubic-symmetry averaging over all 3 axes):
//   e_m = (1/3) sum_{V canonical, |dV|=m} |E(dV)|
//   c_m = (1/3) sum_{V canonical, |dV|=m} |dV| = (m/3) N_m
// Zero shared code with enum_contours_dfs.cpp; zero floating point!
//
// Build: g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror enum_contours_animals.cpp -o enum_contours_animals
// Usage: ./enum_contours_animals <max_m> <out_json> [--selftest]

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <set>
#include <string>
#include <tuple>
#include <vector>

namespace {

using Vec3 = std::array<int, 3>;

// 18-neighbor offsets (face-sharing or edge-sharing unit cubes: ||d||_1 in {1, 2}, ||d||_inf == 1)
std::vector<Vec3> make_nbrs18() {
    std::vector<Vec3> res;
    for (int dx = -1; dx <= 1; ++dx)
        for (int dy = -1; dy <= 1; ++dy)
            for (int dz = -1; dz <= 1; ++dz) {
                int l1 = std::abs(dx) + std::abs(dy) + std::abs(dz);
                if (l1 == 1 || l1 == 2) res.push_back({dx, dy, dz});
            }
    return res;
}

const std::vector<Vec3> NBRS18 = make_nbrs18();

// Canonical order: cubes v with v > (0,0,0) lexicographically
inline bool is_allowed(const Vec3& v) {
    if (v[0] > 0) return true;
    if (v[0] < 0) return false;
    if (v[1] > 0) return true;
    if (v[1] < 0) return false;
    return v[2] > 0;
}

// Grid for fast marking during Redelmeier search: max_k <= 7 => coords in [-7, 7]^3 (use 16^3, offset 8)
constexpr int G = 17;
constexpr int OFF = 8;
constexpr int GVOL = G * G * G;

inline int gidx(int x, int y, int z) {
    return ((x + OFF) * G + (y + OFF)) * G + (z + OFF);
}

// Compute exact boundary area and edge count of a finite cube set V.
std::pair<int, int> boundary_area_and_edges(const std::vector<Vec3>& V) {
    // Store occupied cubes in a small boolean marker array? Use local sorted vector (|V| <= 7!).
    auto has = [&](int x, int y, int z) {
        for (const auto& c : V)
            if (c[0] == x && c[1] == y && c[2] == z) return true;
        return false;
    };
    // Collect boundary plaquettes as (axis, x, y, z) and count unique edges (dir, x, y, z).
    std::vector<std::array<int, 4>> edges;
    edges.reserve(V.size() * 24);
    int area = 0;
    auto push_edge = [&](int dir, int x, int y, int z) {
        edges.push_back({dir, x, y, z});
    };
    for (const auto& c : V) {
        int x = c[0], y = c[1], z = c[2];
        // -x face
        if (!has(x - 1, y, z)) {
            ++area;
            push_edge(1, x, y, z); push_edge(1, x, y, z + 1);
            push_edge(2, x, y, z); push_edge(2, x, y + 1, z);
        }
        // +x face
        if (!has(x + 1, y, z)) {
            ++area;
            push_edge(1, x + 1, y, z); push_edge(1, x + 1, y, z + 1);
            push_edge(2, x + 1, y, z); push_edge(2, x + 1, y + 1, z);
        }
        // -y face
        if (!has(x, y - 1, z)) {
            ++area;
            push_edge(0, x, y, z); push_edge(0, x, y, z + 1);
            push_edge(2, x, y, z); push_edge(2, x + 1, y, z);
        }
        // +y face
        if (!has(x, y + 1, z)) {
            ++area;
            push_edge(0, x, y + 1, z); push_edge(0, x, y + 1, z + 1);
            push_edge(2, x, y + 1, z); push_edge(2, x + 1, y + 1, z);
        }
        // -z face
        if (!has(x, y, z - 1)) {
            ++area;
            push_edge(0, x, y, z); push_edge(0, x, y + 1, z);
            push_edge(1, x, y, z); push_edge(1, x + 1, y, z);
        }
        // +z face
        if (!has(x, y, z + 1)) {
            ++area;
            push_edge(0, x, y, z + 1); push_edge(0, x, y + 1, z + 1);
            push_edge(1, x, y, z + 1); push_edge(1, x + 1, y, z + 1);
        }
    }
    std::sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
    return {area, static_cast<int>(edges.size())};
}

struct AnimalCounter {
    int max_m;
    int max_k;
    std::vector<uint8_t> blocked; // in current animal or already popped (excluded)
    std::vector<uint8_t> in_untried;
    std::vector<Vec3> animal;
    std::vector<uint64_t> n_m;     // number of canonical animals with |dV| = m
    std::vector<uint64_t> sum_e_m; // sum |E(dV)| over canonical animals with |dV| = m
    std::vector<uint64_t> sum_p_m; // sum |dV| over canonical animals with |dV| = m

    AnimalCounter(int mm, int mk)
        : max_m(mm), max_k(mk),
          blocked(GVOL, 0), in_untried(GVOL, 0),
          n_m(mm + 1, 0), sum_e_m(mm + 1, 0), sum_p_m(mm + 1, 0) {}

    // Redelmeier's exact algorithm with untried set passed by value/slice
    void rec(std::vector<Vec3>& untried, size_t start_idx, int cur_area) {
        // Record current animal if area <= max_m
        if (cur_area <= max_m) {
            auto [area, nedges] = boundary_area_and_edges(animal);
            if (area != cur_area) {
                std::cerr << "Area mismatch bug!\n";
                std::exit(3);
            }
            ++n_m[area];
            sum_e_m[area] += static_cast<uint64_t>(nedges);
            sum_p_m[area] += static_cast<uint64_t>(area);
        }
        if (static_cast<int>(animal.size()) == max_k) return;

        // Branch on each element of untried[start_idx..end)
        size_t orig_sz = untried.size();
        std::vector<int> newly_blocked;
        for (size_t i = start_idx; i < orig_sz; ++i) {
            Vec3 v = untried[i];
            int id = gidx(v[0], v[1], v[2]);
            // Count face-neighbors already in animal to compute exact new area
            int fn = 0;
            for (const auto& c : animal) {
                int l1 = std::abs(c[0] - v[0]) + std::abs(c[1] - v[1]) + std::abs(c[2] - v[2]);
                if (l1 == 1) ++fn;
            }
            int next_area = cur_area + 6 - 2 * fn;
            // Lower bound pruning: adding r >= 0 more cubes can reduce area by at most 2 * min_extra?
            // Actually adding 1 cube sharing up to 6 faces can reduce area by at most 6!
            // With rem = max_k - (|animal| + 1) remaining cubes:
            // Conservative exact bound: cannot drop below 6 * (|animal|+1)^(2/3), and each new cube
            // added on the outside of a cavity-free cluster reduces area by at most 4 (if no 5-face pocket).
            // Safe bound: next_area - 6 * rem <= max_m (100% lossless!).
            int rem = max_k - (static_cast<int>(animal.size()) + 1);
            bool can_reach = (next_area - 6 * rem <= max_m);
            if (can_reach) {
                animal.push_back(v);
                blocked[id] = 1;
                // Add allowed unblocked non-untried 18-neighbors of v
                size_t added_u = 0;
                for (const auto& d : NBRS18) {
                    Vec3 w = {v[0] + d[0], v[1] + d[1], v[2] + d[2]};
                    if (!is_allowed(w)) continue;
                    int wid = gidx(w[0], w[1], w[2]);
                    if (!blocked[wid] && !in_untried[wid]) {
                        in_untried[wid] = 1;
                        untried.push_back(w);
                        ++added_u;
                    }
                }
                rec(untried, i + 1, next_area);
                // Undo added untried
                for (size_t j = 0; j < added_u; ++j) {
                    Vec3 w = untried.back();
                    untried.pop_back();
                    in_untried[gidx(w[0], w[1], w[2])] = 0;
                }
                animal.pop_back();
            }
            // Permanently block v for subsequent iterations at this level (Redelmeier invariant!)
            blocked[id] = 1;
            newly_blocked.push_back(id);
        }
        // Unblock those popped at this level (leaving elements < start_idx untouched)
        for (int id : newly_blocked) blocked[id] = 0;
    }

    void run() {
        Vec3 o = {0, 0, 0};
        animal.push_back(o);
        blocked[gidx(0, 0, 0)] = 1;
        std::vector<Vec3> untried;
        for (const auto& d : NBRS18) {
            if (!is_allowed(d)) continue;
            in_untried[gidx(d[0], d[1], d[2])] = 1;
            untried.push_back(d);
        }
        rec(untried, 0, 6);
    }
};

// Exact max_k needed so that every cube animal with |dV| <= max_m has |V| <= max_k.
// Verified by Loomis-Whitney |dV| >= 6 |V|^(2/3) (and exact minima: k=6 -> 22, k=7 -> 24):
int required_max_k(int max_m) {
    if (max_m <= 20) return 5;
    if (max_m <= 22) return 6;
    if (max_m <= 24) return 8;
    std::cerr << "max_m > 24 not supported\n";
    std::exit(2);
}

void write_json(const std::string& path, int max_m, int max_k, const AnimalCounter& ac) {
    std::ofstream out(path);
    if (!out) {
        std::cerr << "Cannot open output: " << path << "\n";
        std::exit(2);
    }
    out << "{\n";
    out << "  \"method\": \"cube_animals_18nbr_redelmeier\",\n";
    out << "  \"max_m\": " << max_m << ",\n";
    out << "  \"max_k\": " << max_k << ",\n";
    out << "  \"N_m\": {\n";
    bool first = true;
    for (int m = 6; m <= max_m; m += 2) {
        if (!first) out << ",\n";
        first = false;
        out << "    \"" << m << "\": " << ac.n_m[m];
    }
    out << "\n  },\n";
    out << "  \"e_m\": {\n";
    first = true;
    for (int m = 6; m <= max_m; m += 2) {
        if (ac.sum_e_m[m] % 3 != 0) {
            std::cerr << "Symmetry check failed for e_" << m << "\n";
            std::exit(3);
        }
        if (!first) out << ",\n";
        first = false;
        out << "    \"" << m << "\": " << (ac.sum_e_m[m] / 3);
    }
    out << "\n  },\n";
    out << "  \"c_m\": {\n";
    first = true;
    for (int m = 6; m <= max_m; m += 2) {
        if (ac.sum_p_m[m] % 3 != 0) {
            std::cerr << "Symmetry check failed for c_" << m << "\n";
            std::exit(3);
        }
        if (!first) out << ",\n";
        first = false;
        out << "    \"" << m << "\": " << (ac.sum_p_m[m] / 3);
    }
    out << "\n  }\n";
    out << "}\n";
}

} // namespace

int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "--selftest") {
        AnimalCounter ac(12, 2);
        ac.run();
        bool ok = (ac.n_m[6] == 1 && ac.n_m[8] == 0 && ac.n_m[10] == 3 && ac.n_m[12] == 6 &&
                   ac.sum_e_m[6] == 12 && ac.sum_e_m[10] == 60 && ac.sum_e_m[12] == 138 &&
                   ac.sum_p_m[6] == 6 && ac.sum_p_m[10] == 30 && ac.sum_p_m[12] == 72);
        if (!ok) {
            std::cerr << "SELFTEST FAIL\n";
            return 1;
        }
        std::cout << "SELFTEST_ANIMALS=PASS (N={6:1,8:0,10:3,12:6}, e={6:4,8:0,10:20,12:46}, c={6:2,8:0,10:10,12:24})\n";
        return 0;
    }
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <max_m> <out_json>\n";
        return 2;
    }
    int max_m = std::atoi(argv[1]);
    if (max_m < 6 || max_m > 22 || (max_m % 2) != 0) {
        std::cerr << "max_m must be even in [6, 22]\n";
        return 2;
    }
    int max_k = required_max_k(max_m);
    AnimalCounter ac(max_m, max_k);
    ac.run();
    write_json(argv[2], max_m, max_k, ac);
    std::cout << "ANIMALS max_m=" << max_m << " max_k=" << max_k << " complete:";
    for (int m = 6; m <= max_m; m += 2) {
        std::cout << " m=" << m << ":(N=" << ac.n_m[m]
                  << ",e=" << (ac.sum_e_m[m] / 3)
                  << ",c=" << (ac.sum_p_m[m] / 3) << ")";
    }
    std::cout << "\n";
    return 0;
}
