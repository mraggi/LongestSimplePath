// Fast C++20 generator for Go Game Graphs (same rules as data/scripts/gogame.py)
// Supports board specification either as integer GoGameGraphs ID or "grid:R:C".
// Usage: gogame_fast <gid | grid:R:C> <outfile.el | --count-only>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <queue>
#include <string>
#include <utility>
#include <vector>

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <gid|grid:R:C> <outfile|--count-only>\n";
        return 1;
    }
    std::string spec = argv[1];
    std::string outpath = argv[2];
    int nb = 0;
    std::vector<std::vector<int>> adj;

    if (spec.rfind("grid:", 0) == 0) {
        int R = 0, C = 0;
        if (std::sscanf(spec.c_str(), "grid:%d:%d", &R, &C) != 2 || R <= 0 || C <= 0) {
            std::cerr << "Invalid grid spec\n";
            return 1;
        }
        nb = R * C;
        adj.resize(nb);
        for (int r = 0; r < R; ++r) {
            for (int c = 0; c < C; ++c) {
                int u = r * C + c;
                if (r + 1 < R) {
                    int v = (r + 1) * C + c;
                    adj[u].push_back(v);
                    adj[v].push_back(u);
                }
                if (c + 1 < C) {
                    int v = r * C + (c + 1);
                    adj[u].push_back(v);
                    adj[v].push_back(u);
                }
            }
        }
    } else {
        unsigned __int128 gid = 0;
        for (char ch : spec) {
            if (ch >= '0' && ch <= '9') gid = gid * 10 + (ch - '0');
        }
        std::vector<std::pair<int, int>> pairs;
        int j = 1;
        while (pairs.size() < 128) {
            for (int i = 0; i < j; ++i) pairs.emplace_back(i, j);
            ++j;
        }
        int maxv = 0;
        std::vector<std::pair<int, int>> edges;
        for (int b = 0; b < 128; ++b) {
            if ((gid >> b) & 1) {
                edges.push_back(pairs[b]);
                maxv = std::max({maxv, pairs[b].first, pairs[b].second});
            }
        }
        nb = maxv + 1;
        adj.resize(nb);
        for (auto [a, b] : edges) {
            adj[a].push_back(b);
            adj[b].push_back(a);
        }
    }

    if (nb > 16) {
        std::cerr << "Board too large (nb=" << nb << " > 16)\n";
        return 1;
    }

    uint64_t pow3[17];
    pow3[0] = 1;
    for (int i = 1; i <= nb; ++i) pow3[i] = pow3[i - 1] * 3ULL;
    uint64_t total_codes = pow3[nb];

    // Direct-addressed table of size 3^nb (for nb<=15: 3^15 = 14.3M -> 57 MB; nb=16: 3^16 = 43M -> 172 MB!)
    std::vector<int32_t> code_to_id(total_codes, -1);
    std::vector<uint32_t> order;
    order.reserve(1 << 20);

    code_to_id[0] = 0;
    order.push_back(0);

    std::vector<std::pair<uint32_t, uint32_t>> arcs;
    bool count_only = (outpath == "--count-only");
    if (!count_only) arcs.reserve(1 << 22);

    uint8_t s[16], t[16];
    int grp[16], seen_mark[16];
    std::memset(seen_mark, 0, sizeof(seen_mark));
    int stamp = 0;

    auto check_group = [&](uint8_t* board, int start_v, int& gsz) -> bool {
        uint8_t col = board[start_v];
        ++stamp;
        seen_mark[start_v] = stamp;
        grp[0] = start_v;
        gsz = 1;
        bool libs = false;
        int head = 0;
        while (head < gsz) {
            int x = grp[head++];
            for (int y : adj[x]) {
                uint8_t cy = board[y];
                if (cy == 0) {
                    libs = true;
                } else if (cy == col && seen_mark[y] != stamp) {
                    seen_mark[y] = stamp;
                    grp[gsz++] = y;
                }
            }
        }
        return libs;
    };

    uint32_t succ_codes[32];
    size_t qhead = 0;
    uint64_t num_arcs = 0;

    while (qhead < order.size()) {
        uint32_t code = order[qhead];
        uint32_t u = static_cast<uint32_t>(qhead);
        ++qhead;

        uint32_t tmp = code;
        for (int i = 0; i < nb; ++i) {
            s[i] = static_cast<uint8_t>(tmp % 3);
            tmp /= 3;
        }

        int nsucc = 0;
        for (int v = 0; v < nb; ++v) {
            if (s[v] != 0) continue;
            for (uint8_t col = 1; col <= 2; ++col) {
                std::memcpy(t, s, nb);
                t[v] = col;
                uint8_t opp = 3 - col;
                for (int w : adj[v]) {
                    if (t[w] == opp) {
                        int gsz = 0;
                        if (!check_group(t, w, gsz)) {
                            for (int k = 0; k < gsz; ++k) t[grp[k]] = 0;
                        }
                    }
                }
                {
                    int gsz = 0;
                    if (!check_group(t, v, gsz)) {
                        for (int k = 0; k < gsz; ++k) t[grp[k]] = 0;
                    }
                }
                uint32_t c2 = 0;
                for (int i = 0; i < nb; ++i) c2 += t[i] * static_cast<uint32_t>(pow3[i]);
                if (c2 != code) {
                    succ_codes[nsucc++] = c2;
                }
            }
        }
        std::sort(succ_codes, succ_codes + nsucc);
        nsucc = static_cast<int>(std::unique(succ_codes, succ_codes + nsucc) - succ_codes);
        for (int k = 0; k < nsucc; ++k) {
            uint32_t c2 = succ_codes[k];
            int32_t id2 = code_to_id[c2];
            if (id2 < 0) {
                id2 = static_cast<int32_t>(order.size());
                code_to_id[c2] = id2;
                order.push_back(c2);
            }
            ++num_arcs;
            if (!count_only) {
                arcs.emplace_back(u, static_cast<uint32_t>(id2));
            }
        }
    }

    std::cout << spec << " nb=" << nb << " n=" << order.size() << " m=" << num_arcs << "\n";
    if (!count_only) {
        FILE* f = std::fopen(outpath.c_str(), "w");
        if (!f) {
            std::perror("fopen");
            return 1;
        }
        static char buf[1 << 20];
        std::setvbuf(f, buf, _IOFBF, sizeof(buf));
        std::fprintf(f, "# Go game graph (%s, %d board nodes), vertex 0 = empty position\n", spec.c_str(), nb);
        std::fprintf(f, "%zu %llu\n", order.size(), static_cast<unsigned long long>(num_arcs));
        for (auto [u, v] : arcs) {
            std::fprintf(f, "%u %u\n", u, v);
        }
        std::fclose(f);
    }
    return 0;
}
