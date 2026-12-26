// Exact rooted 3D Ising closed-contour enumerator (Method A: edge-parity DFS).
//
// Counts, for each even area m <= M_MAX:
//   - e_m: number of finite edge-connected closed even Z_2-plaquette cochains
//          in Z^3 containing the fixed x-edge e0 = ((0,0,0), (1,0,0)).
//   - c_m: number of finite edge-connected closed even Z_2-plaquette cochains
//          in Z^3 containing the fixed z-plaquette p0 = [0,1]x[0,1]x{0}.
//
// Every edge has degree 0, 2, or 4 in gamma; two plaquettes are adjacent iff
// they share an edge (matching Laslier-Lubetzky 2026 Def. / Prop. ising-one-sheet-contours).
//
// Zero floating point; exact 64-bit integer counts; deterministic single-thread
// or partitioned parallel DFS with exact canonical edge ordering.
//
// Build: g++ -O3 -std=c++17 -fopenmp -Wall -Wextra -Wpedantic -Werror enum_contours_dfs.cpp -o enum_contours_dfs
// Usage: ./enum_contours_dfs <max_m> <out_json> [--selftest]

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

// Coordinate box covering any contour of area <= M_MAX touching origin:
// Every edge-connected contour of area m <= 22 fits inside [-12, 12]^3 with huge margin
// (in fact diam_inf <= (m - 2) / 4 <= 5 for m <= 22!).
// Use shifted coordinates [0, BOX-1]^3 with origin at OFFSET = 12, BOX = 26.
constexpr int BOX = 26;
constexpr int OFFSET = 12;
constexpr int VOL = BOX * BOX * BOX;
constexpr int N_EDGES = 3 * VOL;
constexpr int N_PLAQS = 3 * VOL;

inline int vidx(int x, int y, int z) {
    return (x * BOX + y) * BOX + z;
}

// Edge id: dir in {0:x, 1:y, 2:z}, lower vertex (x,y,z)
inline int eid(int dir, int x, int y, int z) {
    return dir * VOL + vidx(x, y, z);
}

// Plaquette id: norm in {0:yz(normal x), 1:xz(normal y), 2:xy(normal z)}, lower vertex (x,y,z)
inline int pid(int norm, int x, int y, int z) {
    return norm * VOL + vidx(x, y, z);
}

struct PlaqTables {
    std::vector<std::array<int, 4>> p_edges;
    std::vector<std::array<int, 4>> e_plaqs;

    PlaqTables() : p_edges(N_PLAQS), e_plaqs(N_EDGES) {
        for (int x = 1; x < BOX - 2; ++x) {
            for (int y = 1; y < BOX - 2; ++y) {
                for (int z = 1; z < BOX - 2; ++z) {
                    // normal x: yz-square at (x,y,z)
                    p_edges[pid(0, x, y, z)] = {
                        eid(1, x, y, z),
                        eid(1, x, y, z + 1),
                        eid(2, x, y, z),
                        eid(2, x, y + 1, z)
                    };
                    // normal y: xz-square at (x,y,z)
                    p_edges[pid(1, x, y, z)] = {
                        eid(0, x, y, z),
                        eid(0, x, y, z + 1),
                        eid(2, x, y, z),
                        eid(2, x + 1, y, z)
                    };
                    // normal z: xy-square at (x,y,z)
                    p_edges[pid(2, x, y, z)] = {
                        eid(0, x, y, z),
                        eid(0, x, y + 1, z),
                        eid(1, x, y, z),
                        eid(1, x + 1, y, z)
                    };
                    // x-edge (x,y,z)-(x+1,y,z)
                    e_plaqs[eid(0, x, y, z)] = {
                        pid(1, x, y, z),
                        pid(1, x, y, z - 1),
                        pid(2, x, y, z),
                        pid(2, x, y - 1, z)
                    };
                    // y-edge (x,y,z)-(x,y+1,z)
                    e_plaqs[eid(1, x, y, z)] = {
                        pid(0, x, y, z),
                        pid(0, x, y, z - 1),
                        pid(2, x, y, z),
                        pid(2, x - 1, y, z)
                    };
                    // z-edge (x,y,z)-(x,y,z+1)
                    e_plaqs[eid(2, x, y, z)] = {
                        pid(0, x, y, z),
                        pid(0, x, y - 1, z),
                        pid(1, x, y, z),
                        pid(1, x - 1, y, z)
                    };
                }
            }
        }
    }
};

struct SearchState {
    const PlaqTables& tbl;
    int max_m;
    std::vector<uint8_t> p_state; // 0 = undecided, 1 = in A, 2 = forbidden D
    std::vector<uint8_t> e_deg;   // degree in A (0..4)
    std::vector<uint8_t> e_done;  // 1 if already resolved (or queued? no, popped & resolved)
    std::vector<int> odd_list;    // active edges with odd deg (may contain stale entries checked lazily)
    std::vector<int> even_list;   // active edges with deg==2 and not done (lazy)
    std::vector<uint8_t> in_odd;
    std::vector<uint8_t> in_even;
    std::vector<uint64_t> counts;
    int area = 0;
    int odd_count = 0;

    // Undo stacks
    std::vector<int> hist_p;
    std::vector<int> hist_e_deg;
    std::vector<int> hist_e_done;
    std::vector<int> hist_in_odd;
    std::vector<int> hist_in_even;

    SearchState(const PlaqTables& t, int mm)
        : tbl(t), max_m(mm),
          p_state(N_PLAQS, 0), e_deg(N_EDGES, 0), e_done(N_EDGES, 0),
          in_odd(N_EDGES, 0), in_even(N_EDGES, 0),
          counts(mm + 1, 0) {}

    void add_plaq(int p) {
        p_state[p] = 1;
        hist_p.push_back(p);
        ++area;
        for (int e : tbl.p_edges[p]) {
            uint8_t old = e_deg[e];
            hist_e_deg.push_back(e);
            e_deg[e] = old + 1;
            if ((old & 1) == 0) {
                ++odd_count;
                if (!e_done[e] && !in_odd[e]) {
                    in_odd[e] = 1;
                    hist_in_odd.push_back(e);
                    odd_list.push_back(e);
                }
            } else {
                --odd_count;
                if (!e_done[e] && (old + 1) == 2 && !in_even[e]) {
                    in_even[e] = 1;
                    hist_in_even.push_back(e);
                    even_list.push_back(e);
                }
            }
        }
    }

    void forbid_plaq(int p) {
        p_state[p] = 2;
        hist_p.push_back(p);
    }

    void mark_done(int e) {
        e_done[e] = 1;
        hist_e_done.push_back(e);
    }

    struct Mark {
        size_t hp, hd, hdn, ho, he, ol, el;
        int area, odd_count;
    };

    Mark save() const {
        return {hist_p.size(), hist_e_deg.size(), hist_e_done.size(),
                hist_in_odd.size(), hist_in_even.size(),
                odd_list.size(), even_list.size(), area, odd_count};
    }

    void restore(const Mark& mk) {
        while (hist_e_deg.size() > mk.hd) {
            int e = hist_e_deg.back();
            hist_e_deg.pop_back();
            --e_deg[e];
        }
        while (hist_p.size() > mk.hp) {
            int p = hist_p.back();
            hist_p.pop_back();
            p_state[p] = 0;
        }
        while (hist_e_done.size() > mk.hdn) {
            int e = hist_e_done.back();
            hist_e_done.pop_back();
            e_done[e] = 0;
        }
        while (hist_in_odd.size() > mk.ho) {
            int e = hist_in_odd.back();
            hist_in_odd.pop_back();
            in_odd[e] = 0;
        }
        while (hist_in_even.size() > mk.he) {
            int e = hist_in_even.back();
            hist_in_even.pop_back();
            in_even[e] = 0;
        }
        odd_list.resize(mk.ol);
        even_list.resize(mk.el);
        area = mk.area;
        odd_count = mk.odd_count;
    }

    // Collect snapshots at a given recursion depth for parallel fanout.
    // Note: deterministic choice of next unresolved edge (odd edges first: smallest id,
    // wait: linear scan on odd_list gives deterministic order invariant under restore?
    // Even simpler: ALWAYS pick first unresolved odd edge from odd_list, else first
    // unresolved even edge from even_list! Wait: in a DFS tree where EVERY leaf has
    // zero unresolved edges, ANY deterministic rule picking an unresolved edge visits
    // every closed connected contour containing the root EXACTLY ONCE because for each
    // chosen edge e, every undecided plaquette p ni e is partitioned into (p in A) vs (p in D)!)
    void dfs(int min_area) {
        if (area + (odd_count + 3) / 4 > max_m) return;
        // Tighter bound: each odd edge has degree 1 or 3 in A; at least ceil(odd_count / 4) new plaquettes needed.
        // Also for even parity of closed cochains, odd_count <= 4 * (max_m - area) already checked.
        // Find next unresolved odd edge (scan from back or front; scan from front for better pruning via odd_list_idx?
        // Actually scan from back, skipping done/even edges).
        int chosen = -1;
        bool need_odd = false;
        size_t o_idx = odd_list.size();
        while (o_idx > 0) {
            --o_idx;
            int e = odd_list[o_idx];
            if (!e_done[e] && (e_deg[e] & 1)) {
                chosen = e;
                need_odd = true;
                break;
            }
        }
        if (chosen < 0) {
            size_t e_idx = even_list.size();
            while (e_idx > 0) {
                --e_idx;
                int e = even_list[e_idx];
                if (!e_done[e] && e_deg[e] == 2) {
                    // Check if any undecided plaquette remains around e
                    bool has_und = false;
                    for (int p : tbl.e_plaqs[e]) {
                        if (p_state[p] == 0) {
                            has_und = true;
                            break;
                        }
                    }
                    if (has_und) {
                        chosen = e;
                        need_odd = false;
                        break;
                    }
                }
            }
        }
        if (chosen < 0) {
            if (area >= min_area) {
                ++counts[area];
            }
            return;
        }

        // Gather undecided plaquettes around chosen edge
        int und[4];
        int nu = 0;
        for (int p : tbl.e_plaqs[chosen]) {
            if (p_state[p] == 0) und[nu++] = p;
        }

        if (need_odd) {
            // Must choose an odd-sized subset of und[0..nu-1]
            if (nu == 0) return;
            for (int mask = 1; mask < (1 << nu); ++mask) {
                int k = __builtin_popcount(static_cast<unsigned>(mask));
                if ((k & 1) == 0) continue;
                if (area + k > max_m) continue;
                Mark mk = save();
                mark_done(chosen);
                for (int i = 0; i < nu; ++i) {
                    if ((mask >> i) & 1) add_plaq(und[i]);
                    else forbid_plaq(und[i]);
                }
                dfs(min_area);
                restore(mk);
            }
        } else {
            // Must choose an even-sized subset of und[0..nu-1] (0 or 2 since nu <= 2 for deg==2)
            for (int mask = 0; mask < (1 << nu); ++mask) {
                int k = __builtin_popcount(static_cast<unsigned>(mask));
                if ((k & 1) != 0) continue;
                if (area + k > max_m) continue;
                Mark mk = save();
                mark_done(chosen);
                for (int i = 0; i < nu; ++i) {
                    if ((mask >> i) & 1) add_plaq(und[i]);
                    else forbid_plaq(und[i]);
                }
                dfs(min_area);
                restore(mk);
            }
        }
    }

    // Generate tasks at fixed depth (for OpenMP parallelization)
    struct Task {
        std::vector<int> add_p;
        std::vector<int> forb_p;
        std::vector<int> done_e;
    };

    void collect_tasks(int depth, int min_area, std::vector<Task>& tasks,
                       std::vector<int>& cur_add, std::vector<int>& cur_forb, std::vector<int>& cur_done) {
        if (area + (odd_count + 3) / 4 > max_m) return;
        if (depth == 0) {
            tasks.push_back({cur_add, cur_forb, cur_done});
            return;
        }
        int chosen = -1;
        bool need_odd = false;
        size_t o_idx = odd_list.size();
        while (o_idx > 0) {
            --o_idx;
            int e = odd_list[o_idx];
            if (!e_done[e] && (e_deg[e] & 1)) {
                chosen = e;
                need_odd = true;
                break;
            }
        }
        if (chosen < 0) {
            size_t e_idx = even_list.size();
            while (e_idx > 0) {
                --e_idx;
                int e = even_list[e_idx];
                if (!e_done[e] && e_deg[e] == 2) {
                    bool has_und = false;
                    for (int p : tbl.e_plaqs[e]) {
                        if (p_state[p] == 0) { has_und = true; break; }
                    }
                    if (has_und) { chosen = e; need_odd = false; break; }
                }
            }
        }
        if (chosen < 0) {
            if (area >= min_area) ++counts[area];
            return;
        }
        int und[4];
        int nu = 0;
        for (int p : tbl.e_plaqs[chosen]) {
            if (p_state[p] == 0) und[nu++] = p;
        }
        if (need_odd && nu == 0) return;
        int start_mask = need_odd ? 1 : 0;
        for (int mask = start_mask; mask < (1 << nu); ++mask) {
            int k = __builtin_popcount(static_cast<unsigned>(mask));
            if (need_odd && (k & 1) == 0) continue;
            if (!need_odd && (k & 1) != 0) continue;
            if (area + k > max_m) continue;
            Mark mk = save();
            size_t ca = cur_add.size(), cf = cur_forb.size(), cd = cur_done.size();
            mark_done(chosen);
            cur_done.push_back(chosen);
            for (int i = 0; i < nu; ++i) {
                if ((mask >> i) & 1) { add_plaq(und[i]); cur_add.push_back(und[i]); }
                else { forbid_plaq(und[i]); cur_forb.push_back(und[i]); }
            }
            collect_tasks(depth - 1, min_area, tasks, cur_add, cur_forb, cur_done);
            cur_add.resize(ca);
            cur_forb.resize(cf);
            cur_done.resize(cd);
            restore(mk);
        }
    }
};

std::vector<uint64_t> run_edge_root(const PlaqTables& tbl, int max_m, int split_depth) {
    int e0 = eid(0, OFFSET, OFFSET, OFFSET);
    std::vector<uint64_t> total(max_m + 1, 0);
    std::vector<SearchState::Task> tasks;

    const auto& p0s = tbl.e_plaqs[e0];
    for (int mask = 1; mask < 16; ++mask) {
        int k = __builtin_popcount(static_cast<unsigned>(mask));
        if ((k & 1) != 0) continue;
        if (k > max_m) continue;
        SearchState st(tbl, max_m);
        std::vector<int> ca, cf, cd;
        st.mark_done(e0);
        cd.push_back(e0);
        for (int i = 0; i < 4; ++i) {
            if ((mask >> i) & 1) { st.add_plaq(p0s[i]); ca.push_back(p0s[i]); }
            else { st.forbid_plaq(p0s[i]); cf.push_back(p0s[i]); }
        }
        st.collect_tasks(split_depth, 6, tasks, ca, cf, cd);
        for (int m = 0; m <= max_m; ++m) total[m] += st.counts[m];
    }

    #pragma omp parallel
    {
        SearchState st(tbl, max_m);
        std::vector<uint64_t> local(max_m + 1, 0);
        #pragma omp for schedule(dynamic, 1)
        for (size_t ti = 0; ti < tasks.size(); ++ti) {
            const auto& tk = tasks[ti];
            SearchState::Mark mk = st.save();
            for (int e : tk.done_e) st.mark_done(e);
            for (int p : tk.add_p) st.add_plaq(p);
            for (int p : tk.forb_p) st.forbid_plaq(p);
            std::fill(st.counts.begin(), st.counts.end(), 0);
            st.dfs(6);
            for (int m = 0; m <= max_m; ++m) local[m] += st.counts[m];
            st.restore(mk);
        }
        #pragma omp critical
        {
            for (int m = 0; m <= max_m; ++m) total[m] += local[m];
        }
    }
    return total;
}

std::vector<uint64_t> run_plaq_root(const PlaqTables& tbl, int max_m, int split_depth) {
    int p0 = pid(2, OFFSET, OFFSET, OFFSET);
    std::vector<uint64_t> total(max_m + 1, 0);
    std::vector<SearchState::Task> tasks;
    {
        SearchState st(tbl, max_m);
        std::vector<int> ca, cf, cd;
        st.add_plaq(p0);
        ca.push_back(p0);
        st.collect_tasks(split_depth, 6, tasks, ca, cf, cd);
        for (int m = 0; m <= max_m; ++m) total[m] += st.counts[m];
    }

    #pragma omp parallel
    {
        SearchState st(tbl, max_m);
        std::vector<uint64_t> local(max_m + 1, 0);
        #pragma omp for schedule(dynamic, 1)
        for (size_t ti = 0; ti < tasks.size(); ++ti) {
            const auto& tk = tasks[ti];
            SearchState::Mark mk = st.save();
            for (int e : tk.done_e) st.mark_done(e);
            for (int p : tk.add_p) st.add_plaq(p);
            for (int p : tk.forb_p) st.forbid_plaq(p);
            std::fill(st.counts.begin(), st.counts.end(), 0);
            st.dfs(6);
            for (int m = 0; m <= max_m; ++m) local[m] += st.counts[m];
            st.restore(mk);
        }
        #pragma omp critical
        {
            for (int m = 0; m <= max_m; ++m) total[m] += local[m];
        }
    }
    return total;
}

void write_json(const std::string& path, int max_m,
                const std::vector<uint64_t>& em,
                const std::vector<uint64_t>& cm) {
    std::ofstream out(path);
    if (!out) {
        std::cerr << "Cannot open output: " << path << "\n";
        std::exit(2);
    }
    out << "{\n";
    out << "  \"method\": \"edge_parity_dfs\",\n";
    out << "  \"max_m\": " << max_m << ",\n";
    out << "  \"e_m\": {\n";
    bool first = true;
    for (int m = 6; m <= max_m; m += 2) {
        if (!first) out << ",\n";
        first = false;
        out << "    \"" << m << "\": " << em[m];
    }
    out << "\n  },\n";
    out << "  \"c_m\": {\n";
    first = true;
    for (int m = 6; m <= max_m; m += 2) {
        if (!first) out << ",\n";
        first = false;
        out << "    \"" << m << "\": " << cm[m];
    }
    out << "\n  }\n";
    out << "}\n";
}

} // namespace

int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "--selftest") {
        PlaqTables tbl;
        auto em = run_edge_root(tbl, 12, 3);
        auto cm = run_plaq_root(tbl, 12, 3);
        bool ok = (em[6] == 4 && em[8] == 0 && em[10] == 20 && em[12] == 46 &&
                   cm[6] == 2 && cm[8] == 0 && cm[10] == 10 && cm[12] == 24);
        if (!ok) {
            std::cerr << "SELFTEST FAIL: e=" << em[6] << "," << em[8] << "," << em[10] << "," << em[12]
                      << " c=" << cm[6] << "," << cm[8] << "," << cm[10] << "," << cm[12] << "\n";
            return 1;
        }
        std::cout << "SELFTEST_DFS=PASS (e={6:4,8:0,10:20,12:46}, c={6:2,8:0,10:10,12:24})\n";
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
    int split_depth = (max_m >= 16) ? 6 : 4;
    PlaqTables tbl;
    auto em = run_edge_root(tbl, max_m, split_depth);
    auto cm = run_plaq_root(tbl, max_m, split_depth);
    write_json(argv[2], max_m, em, cm);
    std::cout << "DFS max_m=" << max_m << " complete:";
    for (int m = 6; m <= max_m; m += 2) {
        std::cout << " m=" << m << ":(e=" << em[m] << ",c=" << cm[m] << ")";
    }
    std::cout << "\n";
    return 0;
}
