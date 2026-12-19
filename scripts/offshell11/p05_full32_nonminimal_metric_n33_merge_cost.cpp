// Read-only k-way merge. Counts supported keys and nothing is materialized.
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <queue>
#include <stdexcept>
#include <vector>

using U = uint64_t;
constexpr unsigned P = 65521, Block = 4096;
struct Source {
    FILE *f = nullptr;
    U total = 0, count = 0, last = 0;
    unsigned next = 0, avail = 0;
    unsigned char block[12 * Block];
    ~Source() { if (f) fclose(f); }
    bool read(U &key, unsigned &value) {
        if (next == avail) {
            avail = fread(block, 12, Block, f);
            next = 0;
            if (!avail) {
                if (ferror(f)) throw std::runtime_error("read failure");
                return false;
            }
        }
        const unsigned char *p = block + 12 * next++;
        std::memcpy(&key, p, 8);
        std::memcpy(&value, p + 8, 4);
        if (key <= last || !value || value >= P || key >> 52)
            throw std::runtime_error("noncanonical stream encoding or order");
        last = key;
        ++count;
        return true;
    }
};
struct Node {
    U key;
    unsigned value, source;
    bool operator>(const Node &o) const { return key > o.key; }
};
int main(int argc, char **argv) {
    try {
        if (argc < 2 || argc > 65) return 2;
        std::vector<Source> src(argc - 1);
        std::priority_queue<Node,std::vector<Node>,std::greater<Node>> q;
        auto next = [&](unsigned i) {
            Node a{0, 0, i};
            if (src[i].read(a.key, a.value)) q.push(a);
        };
        for (int i = 1; i < argc; ++i) {
            src[i-1].f = fopen(argv[i], "rb");
            if (!src[i-1].f) throw std::runtime_error("cannot open input");
            if (!(std::cin >> src[i-1].total)) throw std::runtime_error("missing bound count");
            next(i-1);
        }
        // [survived, cancelled, sum of all input multiplicities]
        U hist[5][9][3] = {};
        while (!q.empty()) {
            U key = q.top().key;
            unsigned c = 0, ways = 0;
            do {
                Node a = q.top(); q.pop();
                c += a.value;
                if (c >= P) c -= P;
                ++ways;
                next(a.source);
            } while (!q.empty() && q.top().key == key);
            unsigned b = 0;
            for (unsigned bit : {36, 41, 46, 51}) b += ((key >> bit) & 1) == 0;
            unsigned r = __builtin_popcount(unsigned(key & 0xffff));
            if (r > 8 || __builtin_popcount(unsigned(key)) != 8)
                throw std::runtime_error("bad theta mask");
            ++hist[b][r][c ? 0 : 1];
            hist[b][r][2] += ways;
        }
        U all = 0, seen = 0;
        for (auto &s : src) {
            if (s.count != s.total) throw std::runtime_error("source count mismatch");
            all += s.count;
        }
        for (int b = 0; b < 5; ++b) for (int r = 0; r < 9; ++r) {
            auto &h = hist[b][r];
            seen += h[2];
            if (h[2]) std::cout << b << ' ' << r << ' ' << h[0] << ' ' << h[1] << ' ' << h[2] << '\n';
        }
        if (all != seen) throw std::runtime_error("global multiplicity mismatch");
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
}
