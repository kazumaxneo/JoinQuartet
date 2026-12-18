// JoinQuartet: reference-free junction discovery from short reads
#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <memory>
#include <omp.h>
#include <set>
#include <string>
#include <vector>
#include <zlib.h>
using namespace std;
using U = uint64_t;
constexpr int K = 23;
constexpr U mask = (1ULL << (2 * K)) - 1, keys = (1ULL << 48) - 1;
const string bases = "ACGT";
[[noreturn]] void fail(string s) {
  cerr << "Error: " << s << endl;
  exit(1);
}
int base(char c) {
  switch (c | 32) {
  case 'a':
    return 0;
  case 'c':
    return 1;
  case 'g':
    return 2;
  case 't':
    return 3;
  default:
    return -1;
  }
}
U hash64(U x) {
  x ^= x >> 30;
  x *= 0xbf58476d1ce4e5b9ULL;
  x ^= x >> 27;
  x *= 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}
U encode(const string &s) {
  U v = 0;
  for (char c : s) {
    if (base(c) < 0)
      fail("invalid probe");
    v = v * 4 + base(c);
  }
  return v;
}
string seq(U x, int k = K) {
  string s(k, 'A');
  while (k) {
    s[--k] = bases[x & 3];
    x >>= 2;
  }
  return s;
}
U rc(U x, int k = K) {
  U y = 0;
  while (k--) {
    y = y * 4 + (3 - (x & 3));
    x >>= 2;
  }
  return y;
}
string rev(string s) {
  reverse(s.begin(), s.end());
  for (char &c : s)
    c = bases[3 - base(c)];
  return s;
}
struct Fastq {
  gzFile f;
  string file;
  Fastq(string s) : file(s) {
    f = gzopen(s.c_str(), "rb");
    if (!f)
      fail(s);
    gzbuffer(f, 1 << 20);
  }
  ~Fastq() {
    if (gzclose(f) != Z_OK)
      fail("gzip CRC/truncation " + file);
  }
  bool line(string &s) {
    char b[8192];
    if (!gzgets(f, b, sizeof b)) {
      if (!gzeof(f))
        fail(file);
      return false;
    }
    s = b;
    if (s.empty() || s.back() != '\n')
      fail("expected complete short FASTQ lines " + file);
    s.pop_back();
    if (!s.empty() && s.back() == '\r')
      s.pop_back();
    return true;
  }
  bool read(string &id, string &s) {
    string p, q;
    if (!line(id))
      return false;
    if (id[0] != '@' || !line(s) || !line(p) || p[0] != '+' || !line(q) ||
        q.size() != s.size())
      fail("bad FASTQ " + file);
    auto pos = id.find_first_of(" \t");
    if (pos != string::npos)
      id.resize(pos);
    if (id.size() > 2 && id[id.size() - 2] == '/' &&
        (id.back() == '1' || id.back() == '2'))
      id.resize(id.size() - 2);
    return true;
  }
};
template <class F> void scan(int n, char **files, F process) {
  long long total = 0;
#pragma omp parallel for schedule(dynamic) reduction(+ : total)
  for (int i = 0; i < n; i++) {
    string arg = files[i], id, jd, x, y;
    auto comma = arg.find(',');
    bool inter = arg.substr(0, 2) == "i:";
    if (inter)
      arg.erase(0, 2);
    Fastq a(arg.substr(0, comma));
    unique_ptr<Fastq> b;
    if (!inter && comma != string::npos)
      b.reset(new Fastq(arg.substr(comma + 1)));
    while (a.read(id, x)) {
      if ((inter || b) && (!(inter ? a : *b).read(jd, y) || id != jd))
        fail("pair mismatch " + id + " " + jd);
      process(x, y);
      total++;
    }
    if (b && b->read(jd, y))
      fail("extra mate " + jd);
  }
  if (!total)
    fail("no fragments");
  cerr << "fragments " << total << endl;
}
// One 64-bit slot per canonical 23-mer and eight saturating 2-bit extension
// counts.
struct Graph {
  U size;
  unique_ptr<atomic<U>[]> slots;
  atomic<U> used{0};
  Graph(int bits) : size(1ULL << bits), slots(new atomic<U>[size]()) {}
  void add(U v, int before, int after) {
    U key = v + 1, i = hash64(key) & (size - 1);
    for (U tried = 0;; ++tried, i = (i + 1) & (size - 1)) {
      if (tried >= size)
        fail("full table; increase bits");
      auto &slot = slots[i];
      U old = slot.load(memory_order_relaxed);
      for (;;) {
        if (old && (old & keys) != key)
          break;
        U now = old | key;
        for (int b : {before, after < 0 ? -1 : after + 4})
          if (b >= 0) {
            int shift = 48 + 2 * b;
            if (((now >> shift) & 3) != 3)
              now += 1ULL << shift;
          }
        if (old == now)
          return;
        if (slot.compare_exchange_weak(old, now, memory_order_relaxed)) {
          if (!old) {
            static thread_local unsigned pending = 0;
            unsigned batch = size < (1ULL << 24) ? 1 : 1024;
            if (++pending == batch) {
              pending = 0;
              if ((used += batch) > size * 88 / 100)
                fail("table >88% full; increase bits");
            }
          }
          return;
        }
      }
    }
  }
  void ingest(const string &s) {
    U v = 0, w = 0;
    int len = 0;
    struct Update {
      U key;
      int l, r;
    };
    Update buf[32];
    int j = 0;
    for (int i = 0; i < (int)s.size(); i++) {
      int b = base(s[i]);
      if (b < 0) {
        len = 0;
        v = w = 0;
        continue;
      }
      v = (v * 4 + b) & mask;
      w = (w >> 2) | (U(3 - b) << (2 * K - 2));
      if (++len < K)
        continue;
      int l = len > K ? base(s[i - K]) : -1,
          r = i + 1 < (int)s.size() ? base(s[i + 1]) : -1;
      __builtin_prefetch(&slots[hash64(min(v, w) + 1) & (size - 1)]);
      auto &u = buf[j % 32];
      if (j >= 32)
        add(u.key, u.l, u.r);
      u = v < w ? Update{v, l, r}
                : Update{w, r < 0 ? -1 : 3 - r, l < 0 ? -1 : 3 - l};
      ++j;
    }
    for (int i = 0; i < min(j, 32); i++) {
      auto &u = buf[i];
      add(u.key, u.l, u.r);
    }
  }
  static int nexts(U value, bool reverse) {
    int m = 0;
    for (int b = 0; b < 4; b++)
      if ((value >> (49 + 2 * (reverse ? 3 - b : b + 4))) & 1)
        m |= 1 << b;
    return m;
  }
  int nexts(U v) const {
    U w = rc(v), key = min(v, w) + 1;
    for (U i = hash64(key) & (size - 1);; i = (i + 1) & (size - 1)) {
      U x = slots[i].load(memory_order_relaxed);
      if (!x)
        return 0;
      if ((x & keys) == key)
        return nexts(x, v > w);
    }
  }
  string extend(U x, int b, int limit) const {
    string out;
    while (b >= 0 && (int)out.size() < limit) {
      out += bases[b];
      x = (x * 4 + b) & mask;
      int m = nexts(x);
      b = __builtin_popcount(m) == 1 ? __builtin_ctz(m) : -1;
    }
    return out;
  }
  string flank(U x) const {
    int m = nexts(x);
    return seq(x) +
           extend(x, __builtin_popcount(m) == 1 ? __builtin_ctz(m) : -1, 600);
  }
};
// A 3-edge path in a bipartite graph of flanks predicts the fourth join.
// Store both sides pointing towards the join. h is the shared sequence length.
using Quad = array<U, 5>;
void branches(const Graph &g, U left, int m, vector<Quad> &out) {
  int a = __builtin_ctz(m), b = __builtin_ctz(m ^ (1 << a));
  string p = g.extend(left, a, K), q = g.extend(left, b, K);
  for (int d = K - 16; d <= int(min(p.size(), q.size())); d++) {
    int h = K - d;
    U r = rc(encode(seq(left).substr(d) + p.substr(0, d)));
    U s = rc(encode(seq(left).substr(d) + q.substr(0, d)));
    for (U x : {r, s}) {
      int n = g.nexts(x);
      if (__builtin_popcount(n) != 2)
        continue;
      int same = 3 - ((left >> (2 * h)) & 3);
      if (!(n & (1 << same)))
        continue;
      string alt = g.extend(x, __builtin_ctz(n ^ (1 << same)), d);
      if (int(alt.size()) != d)
        continue;
      U other = rc(encode(seq(x).substr(d) + alt));
      U l1 = min(left, other), l2 = max(left, other), r1 = min(r, s),
        r2 = max(r, s);
      if (l1 == r1 || l1 == r2 || l2 == r1 || l2 == r2)
        continue;
      if (l1 > r1) {
        swap(l1, r1);
        swap(l2, r2);
      }
      out.push_back({l1, l2, r1, r2, U(h)});
    }
  }
}
void discover(Graph &g, int n, char **files) {
  scan(n, files, [&](const string &x, const string &y) {
    g.ingest(x);
    g.ingest(y);
  });
  cerr << "building quartets" << endl;
  vector<Quad> all;
#pragma omp parallel
  {
    vector<Quad> local;
#pragma omp for schedule(dynamic, 65536)
    for (U i = 0; i < g.size; i++) {
      U val = g.slots[i].load(memory_order_relaxed);
      if (!val)
        continue;
      U v = (val & keys) - 1;
      for (bool reverse : {false, true}) {
        int m = g.nexts(val, reverse);
        if (__builtin_popcount(m) == 2)
          branches(g, reverse ? rc(v) : v, m, local);
      }
    }
#pragma omp critical
    all.insert(all.end(), local.begin(), local.end());
  }
  sort(all.begin(), all.end());
  all.erase(unique(all.begin(), all.end()), all.end());
  cerr << "quartets " << all.size() << endl;
  cout << "id\toverlap\tL0\tL1\tR0\tR1\n";
  for (size_t i = 0; i < all.size(); i++) {
    auto z = all[i];
    cout << "Q" << i + 1 << '\t' << z[4];
    for (int j = 0; j < 4; j++) {
      string t = g.flank(rc(z[j]));
      cout << '\t' << (j < 2 ? rev(t) : t);
    }
    cout << '\n';
  }
}
// Count exact 15+15 matches once per input fragment, either strand.
void countProbes(string path, int n, char **files) {
  ifstream in(path);
  vector<U> probes;
  string s;
  while (in >> s) {
    if (s.size() != 30)
      fail("probe length");
    U x = encode(s);
    probes.push_back(min(x, rc(x, 30)));
  }
  if (!in.eof() || probes.empty())
    fail("empty/unreadable probes");
  sort(probes.begin(), probes.end());
  probes.erase(unique(probes.begin(), probes.end()), probes.end());
  U size = 2;
  while (size < 4 * probes.size())
    size *= 2;
  vector<unsigned> index(size);
  vector<atomic<U>> counts(probes.size());
  for (unsigned i = 0; i < probes.size(); i++) {
    U j = hash64(probes[i]) & (size - 1);
    while (index[j])
      j = (j + 1) & (size - 1);
    index[j] = i + 1;
    counts[i] = 0;
  }
  scan(n, files, [&](const string &x, const string &y) {
    vector<unsigned> hits;
    for (auto s : {&x, &y}) {
      U v = 0, w = 0;
      int len = 0;
      for (char c : *s) {
        int b = base(c);
        if (b < 0) {
          len = 0;
          v = w = 0;
          continue;
        }
        v = (v * 4 + b) & ((1ULL << 60) - 1);
        w = (w >> 2) | (U(3 - b) << 58);
        if (++len < 30)
          continue;
        U key = min(v, w);
        for (U j = hash64(key) & (size - 1); index[j]; j = (j + 1) & (size - 1))
          if (probes[index[j] - 1] == key) {
            hits.push_back(index[j] - 1);
            break;
          }
      }
    }
    sort(hits.begin(), hits.end());
    hits.erase(unique(hits.begin(), hits.end()), hits.end());
    for (auto h : hits)
      counts[h].fetch_add(1, memory_order_relaxed);
  });
  for (unsigned i = 0; i < probes.size(); i++)
    cout << seq(probes[i], 30) << '\t' << counts[i] << '\n';
}
int main(int argc, char **argv) {
  if (argc < 4)
    fail("jq4 discover BITS | count probes.txt  INPUT ...");
  string cmd = argv[1];
  if (cmd == "discover") {
    int bits = atoi(argv[2]);
    if (bits < 10 || bits > 36)
      fail("bits 10..36");
    Graph g(bits);
    discover(g, argc - 3, argv + 3);
  } else if (cmd == "count")
    countProbes(argv[2], argc - 3, argv + 3);
  else
    fail("unknown command");
  cout.flush();
  return !cout;
}
