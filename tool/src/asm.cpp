// dbgasm: simple abundance-aware de Bruijn graph assembler for short reads.
// k-mer counting (bloom-filtered, sharded), unitig construction,
// iterative tip / low-relative-coverage branch removal, unitig output.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <string>
#include <vector>
#include <thread>
#include <atomic>
#include <algorithm>
#include <mutex>
using namespace std;

typedef unsigned __int128 u128;
static int K = 31;
static u128 KMASK;
static int NT = 8;

static inline uint64_t mix64(uint64_t x) {
  x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33;
  x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33; return x;
}
static inline uint64_t hkey(u128 k) { return mix64((uint64_t)k ^ mix64((uint64_t)(k >> 64) + 0x9e3779b97f4a7c15ULL)); }

static inline u128 revcomp(u128 x) {
  // complement: A=0,C=1,G=2,T=3 -> 3-x
  x = ~x;
  // reverse 2-bit groups in 128 bits
  uint64_t lo = (uint64_t)x, hi = (uint64_t)(x >> 64);
  auto rev64 = [](uint64_t v) {
    v = ((v >> 2) & 0x3333333333333333ULL) | ((v & 0x3333333333333333ULL) << 2);
    v = ((v >> 4) & 0x0F0F0F0F0F0F0F0FULL) | ((v & 0x0F0F0F0F0F0F0F0FULL) << 4);
    v = __builtin_bswap64(v);
    return v;
  };
  u128 r = ((u128)rev64(lo) << 64) | rev64(hi);
  return (r >> (128 - 2 * K)) & KMASK;
}
static inline u128 canon(u128 x) { u128 r = revcomp(x); return r < x ? r : x; }

static int8_t NT4[256];

// ---------- sharded hash table ----------
struct Entry { u128 key; uint32_t cnt; uint32_t uid; uint8_t adj; };
struct Shard {
  vector<Entry> t; size_t n = 0; size_t mask = 0;
  vector<uint8_t> used;
  vector<uint64_t> bloom; uint64_t bmask = 0;
  void init(size_t cap, size_t bloombits) {
    size_t c = 1; while (c < cap) c <<= 1;
    t.assign(c, Entry()); used.assign(c, 0); mask = c - 1; n = 0;
    size_t b = 64; while (b < bloombits) b <<= 1;
    bloom.assign(b / 64, 0); bmask = b - 1;
  }
  void grow() {
    vector<Entry> ot; ot.swap(t); vector<uint8_t> ou; ou.swap(used);
    size_t c = ot.size() * 2; t.assign(c, Entry()); used.assign(c, 0); mask = c - 1; n = 0;
    for (size_t i = 0; i < ot.size(); i++) if (ou[i]) { Entry *e = insert_raw(ot[i].key); e->cnt = ot[i].cnt; }
  }
  Entry *insert_raw(u128 k) {
    size_t i = (hkey(k) >> 8) & mask;
    while (used[i]) { if (t[i].key == k) return &t[i]; i = (i + 1) & mask; }
    used[i] = 1; t[i].key = k; t[i].cnt = 0; t[i].uid = 0xffffffffu; n++; return &t[i];
  }
  void add(u128 k, uint64_t h) {
    if (bmask) {
      uint64_t h1 = h & bmask, h2 = (h >> 20 ^ h >> 44) & bmask, h3 = mix64(h) & bmask;
      bool present = (bloom[h1 >> 6] >> (h1 & 63) & 1) && (bloom[h2 >> 6] >> (h2 & 63) & 1) && (bloom[h3 >> 6] >> (h3 & 63) & 1);
      if (!present) {
        bloom[h1 >> 6] |= 1ULL << (h1 & 63); bloom[h2 >> 6] |= 1ULL << (h2 & 63); bloom[h3 >> 6] |= 1ULL << (h3 & 63);
        return;
      }
    }
    if (n * 10 > t.size() * 7) grow();
    Entry *e = insert_raw(k); e->cnt++;
  }
  Entry *find(u128 k) const {
    size_t i = (hkey(k) >> 8) & mask;
    while (used[i]) { if (t[i].key == k) return (Entry *)&t[i]; i = (i + 1) & mask; }
    return nullptr;
  }
};
static const int NSH = 1024;
static Shard SH[NSH];
static inline Entry *lookup(u128 c) { uint64_t h = hkey(c); return SH[h & (NSH - 1)].find(c); }

// ---------- reading ----------
struct Reader {
  FILE *f = nullptr; char *buf; size_t cap = 1 << 20;
  Reader(const string &path) {
    string cmd;
    if (path.size() > 3 && path.substr(path.size() - 3) == ".gz")
      cmd = "(pigz -dc '" + path + "' 2>/dev/null || gzip -dc '" + path + "')";
    else cmd = "cat '" + path + "'";
    f = popen(cmd.c_str(), "r"); buf = (char *)malloc(cap);
  }
  bool line(string &s) {
    ssize_t r = getline(&buf, &cap, f); if (r <= 0) return false;
    while (r > 0 && (buf[r - 1] == '\n' || buf[r - 1] == '\r')) r--;
    s.assign(buf, r); return true;
  }
  bool read(string &seq) {
    string h, p, q;
    if (!line(h)) return false;
    if (h.empty()) return read(seq);
    if (h[0] == '>') { // fasta (single line assumed)
      return line(seq);
    }
    if (!line(seq)) return false; line(p); line(q); return true;
  }
  ~Reader() { if (f) pclose(f); free(buf); }
};

// ---------- counting ----------
static void count_batch(vector<string> &reads) {
  // phase 1: each thread extracts kmers from its read slice into per-shard-group buckets
  const int G = NT * 4; // shard groups
  vector<vector<vector<u128>>> buck(NT, vector<vector<u128>>(G));
  vector<thread> th;
  for (int t = 0; t < NT; t++) th.emplace_back([&, t]() {
    for (size_t r = t; r < reads.size(); r += NT) {
      const string &s = reads[r]; u128 f = 0, rc = 0; int l = 0;
      for (size_t i = 0; i < s.size(); i++) {
        int c = NT4[(uint8_t)s[i]];
        if (c < 0) { l = 0; f = rc = 0; continue; }
        f = ((f << 2) | c) & KMASK;
        rc = (rc >> 2) | ((u128)(3 - c) << (2 * (K - 1)));
        if (++l >= K) {
          u128 cn = f < rc ? f : rc; uint64_t h = hkey(cn);
          int sh = h & (NSH - 1);
          buck[t][sh % G].push_back(cn);
        }
      }
    }
  });
  for (auto &x : th) x.join(); th.clear();
  for (int t = 0; t < NT; t++) th.emplace_back([&, t]() {
    for (int g = t; g < G; g += NT)
      for (int s = 0; s < NT; s++) {
        for (u128 cn : buck[s][g]) { uint64_t h = hkey(cn); SH[h & (NSH - 1)].add(cn, h >> 10); }
        vector<u128>().swap(buck[s][g]);
      }
  });
  for (auto &x : th) x.join();
}

// ---------- graph ----------
struct Unitig { vector<u128> km; double cov; bool del = false; };
static vector<Unitig> U;
static vector<u128> ALL; // all solid kmers (canonical)
static vector<uint8_t> ALIVE;

static inline bool alive(Entry *e) { return e && e->cnt != 0; }
// neighbours of oriented kmer x; returns count, fills out[]
static inline int succ_slow(u128 x, u128 *out) {
  int n = 0;
  for (int c = 0; c < 4; c++) { u128 y = ((x << 2) | c) & KMASK; if (alive(lookup(canon(y)))) out[n++] = y; }
  return n;
}
static inline int pred_slow(u128 x, u128 *out) {
  int n = 0;
  for (int c = 0; c < 4; c++) { u128 y = (x >> 2) | ((u128)c << (2 * (K - 1))); if (alive(lookup(canon(y)))) out[n++] = y; }
  return n;
}
// adjacency bits of canonical kmer: low 4 = successor bases, high 4 = predecessor bases
static void compute_adj() {
  vector<thread> th;
  for (int t = 0; t < NT; t++) th.emplace_back([&, t]() {
    u128 nb[4];
    size_t n = ALL.size(), lo = n * t / NT, hi = n * (t + 1) / NT;
    for (size_t i = lo; i < hi; i++) {
      u128 c = ALL[i]; Entry *e = lookup(c); uint8_t a = 0;
      if (alive(e)) {
        int ns = succ_slow(c, nb); for (int j = 0; j < ns; j++) a |= 1 << (int)(nb[j] & 3);
        int np = pred_slow(c, nb); for (int j = 0; j < np; j++) a |= 16 << (int)(nb[j] >> (2 * (K - 1)));
      }
      e->adj = a;
    }
  });
  for (auto &x : th) x.join();
}
static inline uint8_t oriented_adj(u128 x, Entry *&e) {
  u128 r = revcomp(x);
  if (x <= r) { e = lookup(x); return e->adj; }
  e = lookup(r); uint8_t a = e->adj, b = 0;
  // succ of x with base c <-> pred of canon with base 3-c
  for (int c = 0; c < 4; c++) { if (a >> (4 + 3 - c) & 1) b |= 1 << c; if (a >> (3 - c) & 1) b |= 16 << c; }
  return b;
}
static inline int succ(u128 x, u128 *out) {
  Entry *e; uint8_t a = oriented_adj(x, e); int n = 0;
  for (int c = 0; c < 4; c++) if (a >> c & 1) out[n++] = ((x << 2) | c) & KMASK;
  return n;
}
static inline int pred(u128 x, u128 *out) {
  Entry *e; uint8_t a = oriented_adj(x, e); int n = 0;
  for (int c = 0; c < 4; c++) if (a >> (4 + c) & 1) out[n++] = (x >> 2) | ((u128)c << (2 * (K - 1)));
  return n;
}

static void walk(u128 x, vector<u128> &path) {
  // walk forward from oriented kmer x while non-branching
  u128 nb[4], nb2[4];
  path.clear(); path.push_back(x); u128 c0 = canon(x);
  while (true) {
    if (succ(x, nb) != 1) break;
    u128 y = nb[0];
    if (pred(y, nb2) != 1) break;
    if (canon(y) == c0) break; // cycle
    path.push_back(y); x = y;
    if (path.size() > 50000000) break;
  }
}
static bool is_left_end(u128 x) {
  u128 nb[4], nb2[4];
  if (pred(x, nb) != 1) return true;
  if (succ(nb[0], nb2) != 1) return true;
  return false;
}
static void build_unitigs() {
  U.clear(); compute_adj();
  vector<thread> th;
  vector<vector<Unitig>> loc(NT);
  for (int t = 0; t < NT; t++) th.emplace_back([&, t]() {
    vector<u128> path;
    size_t n = ALL.size(), lo = n * t / NT, hi = n * (t + 1) / NT;
    for (size_t i = lo; i < hi; i++) {
      u128 c = ALL[i]; Entry *e = lookup(c); e->uid = 0xffffffffu;
      if (!alive(e)) continue;
      for (int o = 0; o < 2; o++) {
        u128 x = o ? revcomp(c) : c;
        if (!is_left_end(x)) continue;
        walk(x, path);
        u128 endc = canon(path.back());
        bool own;
        if (path.size() == 1) own = (o == 0) || !is_left_end(c); // single kmer: both orientations may be left ends
        else own = c < endc || (c == endc && o == 0);
        if (!own) continue;
        Unitig u; u.km = path; double s = 0; for (u128 y : path) s += lookup(canon(y))->cnt; u.cov = s / path.size();
        loc[t].push_back(std::move(u));
      }
    }
  });
  for (auto &x : th) x.join(); th.clear();
  for (auto &v : loc) { for (auto &u : v) U.push_back(std::move(u)); vector<Unitig>().swap(v); }
  for (int t = 0; t < NT; t++) th.emplace_back([&, t]() {
    for (size_t i = t; i < U.size(); i += NT) for (u128 y : U[i].km) lookup(canon(y))->uid = i;
  });
  for (auto &x : th) x.join();
  // isolated cycles
  vector<u128> path;
  for (u128 c : ALL) {
    Entry *e = lookup(c);
    if (!alive(e) || e->uid != 0xffffffffu) continue;
    walk(c, path);
    uint32_t id = U.size(); Unitig u; u.km = path; double s = 0;
    for (u128 y : path) { Entry *ey = lookup(canon(y)); s += ey->cnt; ey->uid = id; }
    u.cov = s / path.size(); U.push_back(std::move(u));
  }
}

static inline double ucov_of(u128 x) { Entry *e = lookup(canon(x)); return U[e->uid].cov; }

// one round of simplification; returns number of unitigs removed
static size_t simplify(double ratio, size_t tiplen, size_t bublen, double mincov) {
  vector<uint8_t> rm(U.size(), 0);
  vector<thread> th; atomic<size_t> nrm(0);
  for (int t = 0; t < NT; t++) th.emplace_back([&, t]() {
    u128 nb[4], sb[4];
    for (size_t i = t; i < U.size(); i += NT) {
      Unitig &u = U[i]; size_t L = u.km.size();
      u128 first = u.km.front(), last = u.km.back();
      int np = pred(first, nb);
      double maxsib = 0; bool deadp = np == 0;
      for (int j = 0; j < np; j++) {
        int ns = succ(nb[j], sb);
        for (int q = 0; q < ns; q++) if (canon(sb[q]) != canon(first)) maxsib = max(maxsib, ucov_of(sb[q]));
      }
      int nsu = succ(last, nb); bool deads = nsu == 0;
      for (int j = 0; j < nsu; j++) {
        int ns = pred(nb[j], sb);
        for (int q = 0; q < ns; q++) if (canon(sb[q]) != canon(last)) maxsib = max(maxsib, ucov_of(sb[q]));
      }
      bool r = false;
      if ((deadp || deads) && !(deadp && deads) && L < tiplen && maxsib >= 1.5 * u.cov) r = true; // tip
      if ((deadp || deads) && !(deadp && deads) && L < tiplen && u.cov < ratio * 3 * maxsib) r = true;
      if (L < bublen && u.cov < ratio * maxsib) r = true;
      if (deadp && deads && u.cov < mincov) r = true;
      if (r) { rm[i] = 1; nrm++; }
    }
  });
  for (auto &x : th) x.join();
  for (size_t i = 0; i < U.size(); i++) if (rm[i]) for (u128 y : U[i].km) lookup(canon(y))->cnt = 0;
  return nrm;
}

static const char *ACGT = "ACGT";
static string kstr(u128 x) { string s(K, 'A'); for (int i = K - 1; i >= 0; i--) { s[i] = ACGT[x & 3]; x >>= 2; } return s; }

int main(int argc, char **argv) {
  if (argc < 4) { fprintf(stderr, "usage: asm out.fa threads k minlen reads...\n"); return 1; }
  string out = argv[1]; NT = atoi(argv[2]); K = atoi(argv[3]); int minlen = atoi(argv[4]);
  int mincount = atoi(argv[5]);
  vector<string> files; for (int i = 6; i < argc; i++) files.push_back(argv[i]);
  if (K > 63) K = 63; if (K % 2 == 0) K--;
  KMASK = (K == 64) ? ~(u128)0 : (((u128)1 << (2 * K)) - 1);
  memset(NT4, -1, sizeof NT4);
  NT4['A'] = NT4['a'] = 0; NT4['C'] = NT4['c'] = 1; NT4['G'] = NT4['g'] = 2; NT4['T'] = NT4['t'] = 3;
  // estimate input size for bloom sizing
  size_t tot = 0; for (auto &f : files) { FILE *fp = fopen(f.c_str(), "rb"); if (fp) { fseek(fp, 0, SEEK_END); tot += ftell(fp); fclose(fp); } }
  bool gz = files.size() && files[0].size() > 3 && files[0].substr(files[0].size() - 3) == ".gz";
  size_t estbases = gz ? tot * 2 : tot / 2;
  size_t bloombits = max((size_t)1 << 28, estbases) / NSH; // ~1 bit per base
  for (int i = 0; i < NSH; i++) SH[i].init(1 << 12, bloombits);
  fprintf(stderr, "[asm] k=%d bloom bits/shard=%zu\n", K, bloombits);
  // count
  size_t nreads = 0, nbases = 0;
  vector<string> batch; batch.reserve(1 << 20);
  string s; size_t bb = 0;
  for (auto &f : files) {
    Reader rd(f);
    while (rd.read(s)) {
      nreads++; nbases += s.size(); bb += s.size(); batch.push_back(s);
      if (bb > 100000000) { count_batch(batch); batch.clear(); bb = 0; fprintf(stderr, "[asm] %zu reads\n", nreads); }
    }
  }
  if (!batch.empty()) count_batch(batch);
  vector<string>().swap(batch);
  size_t nk = 0; for (int i = 0; i < NSH; i++) { nk += SH[i].n; vector<uint64_t>().swap(SH[i].bloom); }
  fprintf(stderr, "[asm] reads=%zu bases=%zu kmers(>=2)=%zu\n", nreads, nbases, nk);
  // solid filter: stored count = true count - 1 (bloom); keep true count >= mincount
  for (int i = 0; i < NSH; i++) for (size_t j = 0; j < SH[i].t.size(); j++) if (SH[i].used[j]) {
    Entry &e = SH[i].t[j]; e.cnt += 1;
    if ((int)e.cnt < mincount) e.cnt = 0; else ALL.push_back(e.key);
  }
  fprintf(stderr, "[asm] solid kmers=%zu\n", ALL.size());
  // iterative simplification
  double ratios[] = {0.05, 0.1, 0.1, 0.15, 0.2, 0.2};
  for (int it = 0; it < 6; it++) {
    build_unitigs();
    size_t r = simplify(ratios[it], 2 * K + 10, 3 * K, 2.5);
    fprintf(stderr, "[asm] iter %d unitigs=%zu removed=%zu\n", it, U.size(), r);
    if (r == 0) break;
    size_t w = 0; for (u128 c : ALL) { Entry *e = lookup(c); if (e && e->cnt) ALL[w++] = c; } ALL.resize(w);
  }
  build_unitigs();
  FILE *fo = fopen(out.c_str(), "w");
  size_t nout = 0, lout = 0;
  for (size_t i = 0; i < U.size(); i++) {
    Unitig &u = U[i]; size_t L = u.km.size() + K - 1;
    if ((int)L < minlen) continue;
    string seq = kstr(u.km[0]); seq.reserve(L);
    for (size_t j = 1; j < u.km.size(); j++) seq.push_back(ACGT[u.km[j] & 3]);
    // trim half of the (k-1) overlap at junction ends so adjacent unitigs do not duplicate sequence
    { u128 nb[4]; size_t h = (K - 1) / 2, a = 0, b = seq.size();
      if (pred(u.km.front(), nb) > 0) a = h;
      if (succ(u.km.back(), nb) > 0) b -= h;
      seq = seq.substr(a, b - a); L = seq.size(); }
    if ((int)L < minlen) continue;
    fprintf(fo, ">ctg%zu len=%zu cov=%.1f\n", i, L, u.cov);
    for (size_t p = 0; p < seq.size(); p += 100) fprintf(fo, "%.*s\n", (int)min((size_t)100, seq.size() - p), seq.c_str() + p);
    nout++; lout += L;
  }
  fclose(fo);
  fprintf(stderr, "[asm] wrote %zu contigs, %zu bp\n", nout, lout);
  return 0;
}
