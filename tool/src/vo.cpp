// VarOryx - germline small variant caller for short and long reads.
// Reads the uncompressed BAM stream on stdin (see bgzf.py), the reference FASTA
// from disk, and writes a VCF.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <unistd.h>
#include <deque>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

// ---------------------------------------------------------------- utilities
static inline int32_t rd32(const uint8_t *p) {
  int32_t v;
  memcpy(&v, p, 4);
  return v;
}
static inline uint32_t rdu32(const uint8_t *p) {
  uint32_t v;
  memcpy(&v, p, 4);
  return v;
}
static inline uint16_t rdu16(const uint8_t *p) {
  uint16_t v;
  memcpy(&v, p, 2);
  return v;
}

static void die(const char *msg) {
  fprintf(stderr, "varoryx: %s\n", msg);
  fflush(stderr);
  _exit(1);  // other threads may still run; skip static destructors
}

enum Platform { PLAT_ILLUMINA = 0, PLAT_PACBIO = 1, PLAT_ONT = 2 };

struct Cfg {
  int platform = PLAT_ILLUMINA;
  int min_bq = 10;         // base quality floor for counting candidates
  int bq_cap = 40;         // cap on base quality used in the error model
  double snv_frac = 0.10;  // min alt fraction for an SNV candidate
  double ind_frac = 0.06;  // min alt fraction for an indel candidate
  double ind_frac_rep = 0.0;  // added per extra tandem copy at the position
  int min_alt = 1;         // min alt observations for a candidate
  double gap_open = 40;    // phred, affine gap open (per read-hap alignment)
  double gap_ext = 10;
  double gap_min = 24;     // gap open floor inside a long repeat
  double gap_slope = 2.0;  // phred removed per extra repeat copy
  double gex_min = 4;
  double gex_slope = 0.8;
  int flank = 45;          // ref flank added around an active window
  int max_win_reads = 120; // reads realigned per active window
  int max_events = 6;      // candidate events kept per active window
  int max_pile = 400;      // pileup depth cap
  double min_qual_snv = 3.0;
  double min_qual_ind = 3.0;
  double het_prior = -2.5;      // log10
  double hom_prior = -3.1;      // log10
  double event_prior = -1.5;    // log10 per variant position in a window
  double allele_prior = -0.6;   // log10 per extra allele at the same position
  double hom_pen = -0.3;        // log10 for a homozygous event
  double eps_floor = 0.04;      // per-read probability of being out of place
  double eps_hap = 0.005;      // same floor for haplotype likelihoods
  double sb_max = 25.0;          // phred cap on the strand-bias test (0 = off)
  int nc_max = 5;               // candidate-cluster size that filters a SNV
  double nc_af = 0.45;
  double nmd_pen = 0.0;         // QUAL phred removed per excess mismatch
  double nmd_t = 1.5;
  double nmd_max = 0.0;         // max excess mismatches of alt over ref reads
  double nm_rate = 0.012;       // tolerated per-base mismatch rate of a read
  double nm_decay = 2.0;        // excess mismatches that halve a read's weight
  int span = 100000;            // tile size
  int pad = 250;                // read lookahead past the tile end
  int span_core = 0;
  int str_cand = 0;    // add tandem-repeat unit candidates in repeat windows
  int max_win = 220;            // longest active window
};

static Cfg CFG;
static int32_t DBG = -1;  // 0-based ref position to trace (VO_DEBUG)

// --------------------------------------------------------------- reference
static std::string REF;  // uppercase chr20
static std::string REFNAME = "chr20";

static void load_ref(const char *path) {
  FILE *f = fopen(path, "rb");
  if (!f) die("cannot open reference");
  std::string name;
  bool in = false, done = false;
  std::string want = "chr20";
  REF.clear();
  REF.reserve(70u << 20);
  std::vector<char> buf(1 << 20);
  std::string line;
  size_t n;
  std::string first;
  while ((n = fread(buf.data(), 1, buf.size(), f)) > 0) {
    size_t i = 0;
    while (i < n) {
      // split on newlines
      size_t j = i;
      while (j < n && buf[j] != '\n') j++;
      line.append(buf.data() + i, j - i);
      if (j < n) {
        // complete line
        if (!line.empty() && line[0] == '>') {
          std::string nm = line.substr(1);
          size_t sp = nm.find_first_of(" \t\r");
          if (sp != std::string::npos) nm = nm.substr(0, sp);
          if (first.empty()) first = nm;
          if (in) {
            done = true;
          }
          in = (nm == want);
          if (in) REFNAME = nm;
        } else if (in) {
          for (char c : line) {
            if (c == '\r') continue;
            REF.push_back(c >= 'a' ? (char)(c - 32) : c);
          }
        }
        line.clear();
        if (done) break;
        i = j + 1;
      } else {
        i = j;
      }
    }
    if (done) break;
  }
  fclose(f);
  if (REF.empty()) die("reference has no chr20 contig");
}

// ----------------------------------------------------------- stdin stream
struct Stream {
  std::vector<uint8_t> buf;
  size_t beg = 0, end = 0;
  bool eof = false;
  Stream() { buf.resize(1u << 23); }
  // ensure n contiguous bytes available at beg; return pointer or null
  const uint8_t *peek(size_t n) {
    if (end - beg >= n) return buf.data() + beg;
    if (beg > 0) {
      memmove(buf.data(), buf.data() + beg, end - beg);
      end -= beg;
      beg = 0;
    }
    if (n > buf.size()) buf.resize(n * 2);
    while (end - beg < n && !eof) {
      size_t got = fread(buf.data() + end, 1, buf.size() - end, stdin);
      if (got == 0) {
        eof = true;
        break;
      }
      end += got;
    }
    if (end - beg < n) return nullptr;
    return buf.data() + beg;
  }
  void advance(size_t n) { beg += n; }
};

// ------------------------------------------------------------- BAM record
// Effective cigar: handles the CG:B,I long-cigar extension.
struct CigarView {
  const uint8_t *p = nullptr;  // raw bytes, 4 per op, may be unaligned
  int n = 0;
};

static CigarView cigar_of(const uint8_t *rec, int len) {
  uint8_t l_read_name = rec[8];
  int n_cigar = rdu16(rec + 12);
  int32_t l_seq = rd32(rec + 16);
  const uint8_t *cig = rec + 32 + l_read_name;
  CigarView cv{cig, n_cigar};
  if (n_cigar == 2) {
    uint32_t op0 = rdu32(cig), op1 = rdu32(cig + 4);
    if ((op0 & 0xf) == 4 && (int32_t)(op0 >> 4) == l_seq && (op1 & 0xf) == 3) {
      // real cigar lives in the CG tag
      const uint8_t *aux = cig + 4 * n_cigar + (l_seq + 1) / 2 + l_seq;
      const uint8_t *endp = rec + len;
      while (aux + 3 <= endp) {
        char t1 = (char)aux[0], t2 = (char)aux[1], ty = (char)aux[2];
        const uint8_t *v = aux + 3;
        if (ty == 'B') {
          char st = (char)v[0];
          int32_t cnt = rd32(v + 1);
          int esz = (st == 'c' || st == 'C') ? 1 : (st == 's' || st == 'S') ? 2 : 4;
          const uint8_t *data = v + 5;
          if (t1 == 'C' && t2 == 'G') return CigarView{data, cnt};
          aux = data + (size_t)cnt * esz;
        } else if (ty == 'Z' || ty == 'H') {
          const uint8_t *q = v;
          while (q < endp && *q) q++;
          aux = q + 1;
        } else {
          int esz = (ty == 'c' || ty == 'C' || ty == 'A') ? 1
                    : (ty == 's' || ty == 'S')           ? 2
                    : (ty == 'i' || ty == 'I' || ty == 'f') ? 4
                                                            : 0;
          if (esz == 0) break;
          aux = v + esz;
        }
      }
    }
  }
  return cv;
}

static inline int ref_span(CigarView cv) {
  int s = 0;
  for (int i = 0; i < cv.n; i++) {
    uint32_t o = rdu32(cv.p + 4 * i);
    int op = o & 0xf, l = (int)(o >> 4);
    if (op == 0 || op == 2 || op == 3 || op == 7 || op == 8) s += l;
  }
  return s;
}

// -------------------------------------------------------------- batch
struct RawRec {
  uint32_t off, len;
  int32_t pos, end;
};

struct Batch {
  int64_t seq = 0;
  int32_t tstart = 0, tend = 0;
  std::vector<uint8_t> raw;
  std::vector<RawRec> recs;
  std::string out;
};

// decoded read inside a worker
struct Read {
  int32_t pos, end;
  int32_t qoff;  // into arena bases/quals
  int32_t len;
  int32_t coff;  // into arena cigs
  int32_t ncig;
  uint8_t mapq;
  uint16_t flag;
  float w;    // mapping weight
  float wmq;  // weight from mapping quality alone
  float wn;   // weight from the mismatch excess
  int32_t nm, alen;
};

static const uint8_t NIB2B[16] = {4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4};

// ------------------------------------------------- score tables (milli-log10)
static int MATCH_SC[64], MISM_SC[64];
static double PERR[64];

static void init_tables() {
  for (int q = 0; q < 64; q++) {
    int qq = q;
    if (qq > CFG.bq_cap) qq = CFG.bq_cap;
    if (qq < 1) qq = 1;
    double e = pow(10.0, -qq / 10.0);
    PERR[q] = e;
    MATCH_SC[q] = (int)lround(1000.0 * log10(1.0 - e));
    MISM_SC[q] = (int)lround(1000.0 * log10(e / 3.0));
  }
}

static int ARGC = 0;
static char **ARGV = nullptr;

static void apply_overrides() {
  for (int i = 5; i + 1 < ARGC; i += 2) {  // tuning overrides: -key value
    std::string k = ARGV[i];
    double v = atof(ARGV[i + 1]);
    if (k == "-snvfrac") CFG.snv_frac = v;
    else if (k == "-indfrac") CFG.ind_frac = v;
    else if (k == "-indrep") CFG.ind_frac_rep = v;
    else if (k == "-qsnv") CFG.min_qual_snv = v;
    else if (k == "-qind") CFG.min_qual_ind = v;
    else if (k == "-go") CFG.gap_open = v;
    else if (k == "-ge") CFG.gap_ext = v;
    else if (k == "-gomin") CFG.gap_min = v;
    else if (k == "-gosl") CFG.gap_slope = v;
    else if (k == "-gemin") CFG.gex_min = v;
    else if (k == "-gesl") CFG.gex_slope = v;
    else if (k == "-ep") CFG.event_prior = v;
    else if (k == "-ap") CFG.allele_prior = v;
    else if (k == "-hp") CFG.hom_pen = v;
    else if (k == "-nmr") CFG.nm_rate = v;
    else if (k == "-nmdec") CFG.nm_decay = v;
    else if (k == "-bqcap") CFG.bq_cap = (int)v;
    else if (k == "-flank") CFG.flank = (int)v;
    else if (k == "-maxev") CFG.max_events = (int)v;
    else if (k == "-maxwr") CFG.max_win_reads = (int)v;
    else if (k == "-hetp") CFG.het_prior = v;
    else if (k == "-homp") CFG.hom_prior = v;
    else if (k == "-minalt") CFG.min_alt = (int)v;
    else if (k == "-minbq") CFG.min_bq = (int)v;
    else if (k == "-eps") CFG.eps_floor = v;
    else if (k == "-epsh") CFG.eps_hap = v;
    else if (k == "-sb") CFG.sb_max = v;
    else if (k == "-nc") CFG.nc_max = (int)v;
    else if (k == "-ncaf") CFG.nc_af = v;
    else if (k == "-spancore") CFG.span_core = (int)v;
    else if (k == "-strcand") CFG.str_cand = (int)v;
    else if (k == "-nmd") CFG.nmd_max = v;
    else if (k == "-nmdpen") CFG.nmd_pen = v;
    else if (k == "-nmdt") CFG.nmd_t = v;
  }
}

static void set_platform(const std::string &plat) {
  if (plat == "PACBIO") {
    CFG.platform = PLAT_PACBIO;
    CFG.min_bq = 10; CFG.bq_cap = 35;
    CFG.snv_frac = 0.12; CFG.ind_frac = 0.12; CFG.min_alt = 2;
    CFG.gap_open = 32; CFG.gap_ext = 6;
    CFG.gap_min = 16; CFG.gap_slope = 2.2; CFG.gex_min = 3; CFG.gex_slope = 0.4;
    CFG.flank = 30; CFG.max_win_reads = 70;
    CFG.nm_rate = 0.015; CFG.nm_decay = 3.0;
  } else if (plat == "ONT") {
    CFG.platform = PLAT_ONT;
    CFG.min_bq = 8; CFG.bq_cap = 22;
    CFG.snv_frac = 0.15; CFG.ind_frac = 0.30; CFG.min_alt = 1;
    CFG.gap_open = 18; CFG.gap_ext = 4;
    CFG.gap_min = 12; CFG.gap_slope = 2.5; CFG.gex_min = 2.5; CFG.gex_slope = 0.25;
    CFG.flank = 30; CFG.max_win_reads = 70;
    CFG.min_qual_ind = 1.0; CFG.hom_pen = 0.0;
    CFG.nm_rate = 0.06; CFG.nm_decay = 8.0;
  }
  apply_overrides();
  init_tables();
}

// --------------------------------------------------------- banded aligner
struct Aligner {
  std::vector<int> M, Ix, Iy, M2, Ix2, Iy2;
  static constexpr int NEG = -1000000000 / 4;
  // read x[0..m) quals q[], haplotype y[0..n).  The haplotype start/end may be
  // left unaligned for free only when the read does not reach that side.
  int run(const uint8_t *x, const uint8_t *qu, int m, const uint8_t *y, int n,
          int bw, bool free_left, bool free_right, const int *gop,
          const int *gex) {
    if (m <= 0) return 0;
    int delta = n - m;
    int dmin = (delta < 0 ? delta : 0) - bw;
    int dmax = (delta > 0 ? delta : 0) + bw;
    int w = n + 2;
    if ((int)M.size() < w) {
      M.assign(w, NEG); Ix.assign(w, NEG); Iy.assign(w, NEG);
      M2.assign(w, NEG); Ix2.assign(w, NEG); Iy2.assign(w, NEG);
    }

    int *mp = M.data(), *ixp = Ix.data(), *iyp = Iy.data();
    int *mc = M2.data(), *ixc = Ix2.data(), *iyc = Iy2.data();
    // row 0: free leading gap in y
    int jlo0 = 0, jhi0 = std::min(n, dmax);
    for (int j = 0; j <= n + 1; j++) { mp[j] = NEG; ixp[j] = NEG; iyp[j] = NEG; }
    if (free_left) {
      for (int j = jlo0; j <= jhi0; j++) mp[j] = 0;
    } else {
      mp[0] = 0;
      // leading gap in the read (deletion at the window start) still allowed
      int acc = 0;
      for (int j = 1; j <= jhi0; j++) {
        acc = (j == 1) ? -gop[1] : acc - gex[j];
        iyp[j] = acc;
      }
    }
    int plo = jlo0, phi = jhi0;
    for (int i = 1; i <= m; i++) {
      int jlo = i + dmin; if (jlo < 0) jlo = 0;
      int jhi = i + dmax; if (jhi > n) jhi = n;
      if (jlo > jhi) return NEG;
      uint8_t xb = x[i - 1];
      int qv = qu[i - 1]; if (qv > 63) qv = 63;
      int msc = MATCH_SC[qv], xsc = MISM_SC[qv];
      // clear edges
      for (int j = jlo - 1; j <= jhi + 1; j++) {
        if (j >= 0 && j <= n + 1) { mc[j] = NEG; ixc[j] = NEG; iyc[j] = NEG; }
      }
      int ylo = jlo < 1 ? 1 : jlo;
      // handle j = 0 column (read bases hanging before hap start)
      if (jlo == 0) {
        int a = (plo <= 0 && 0 <= phi) ? mp[0] : NEG;
        int b = (plo <= 0 && 0 <= phi) ? ixp[0] : NEG;
        int best = (a > NEG ? a - gop[0] : NEG);
        int bb = (b > NEG ? b - gex[0] : NEG);
        if (bb > best) best = bb;
        ixc[0] = best;
        mc[0] = NEG;
      }
      for (int j = ylo; j <= jhi; j++) {
        uint8_t yb = y[j - 1];
        int sc;
        if (xb == 4 || yb == 4) sc = -100;
        else sc = (xb == yb) ? msc : xsc;
        int d = NEG;
        if (j - 1 >= plo && j - 1 <= phi) {
          d = mp[j - 1];
          if (ixp[j - 1] > d) d = ixp[j - 1];
          if (iyp[j - 1] > d) d = iyp[j - 1];
        }
        mc[j] = (d <= NEG) ? NEG : d + sc;
        int up = NEG;
        if (j >= plo && j <= phi) {
          int a = mp[j] > NEG ? mp[j] - gop[j] : NEG;
          int b = ixp[j] > NEG ? ixp[j] - gex[j] : NEG;
          up = a > b ? a : b;
        }
        ixc[j] = up;
        int lf = NEG;
        {
          int a = mc[j - 1] > NEG ? mc[j - 1] - gop[j] : NEG;
          int b = iyc[j - 1] > NEG ? iyc[j - 1] - gex[j] : NEG;
          lf = a > b ? a : b;
        }
        iyc[j] = lf;
      }
      std::swap(mp, mc); std::swap(ixp, ixc); std::swap(iyp, iyc);
      plo = jlo; phi = jhi;
    }
    int best = NEG;
    if (free_right) {
      for (int j = plo; j <= phi; j++) {
        if (mp[j] > best) best = mp[j];
        if (ixp[j] > best) best = ixp[j];
      }
    } else if (n >= plo && n <= phi) {
      best = mp[n];
      if (ixp[n] > best) best = ixp[n];
      if (iyp[n] > best) best = iyp[n];
    }
    return best;
  }
};

// ------------------------------------------------------------- variants
struct OutRec {
  int32_t pos;  // 1-based VCF POS
  std::string ref;
  std::string alt;  // comma separated
  std::string gt;
  double qual;
  int gq;
  int dp;
  std::string ad;
  const char *filter;
  std::string info;
};

struct Event {   // candidate allele in an active window
  int32_t pos;   // 0-based ref position of first changed/anchor-following base
  int32_t rlen;  // ref bases replaced
  std::string alt;  // replacement bases
  int support;
};

// number of tandem copies of the best 1-4 bp unit covering a reference position
static int rep_copies(int32_t pos) {
  const char *r = REF.data();
  int32_t n = (int32_t)REF.size();
  int best = 1;
  for (int u = 1; u <= 4; u++) {
    if (pos + u > n || pos < u) continue;
    int copies = 1;
    int32_t k = pos;
    while (k - u >= 0 && memcmp(r + k - u, r + k, u) == 0 && copies < 14) {
      copies++; k -= u;
    }
    k = pos;
    while (k + 2 * u <= n && memcmp(r + k, r + k + u, u) == 0 && copies < 14) {
      copies++; k += u;
    }
    if (copies > best) best = copies;
  }
  return best;
}

static inline double lchoose(int n, int k) {
  return lgamma(n + 1.0) - lgamma(k + 1.0) - lgamma(n - k + 1.0);
}

// two-sided Fisher exact test on [[a,b],[c,d]]
static double fisher2x2(int a, int b, int c, int d) {
  int r1 = a + b, r2 = c + d, c1 = a + c, n = r1 + r2;
  if (r1 == 0 || r2 == 0 || c1 == 0 || c1 == n) return 1.0;
  double lden = lchoose(n, c1);
  double pobs = exp(lchoose(r1, a) + lchoose(r2, c) - lden);
  double p = 0;
  int lo = std::max(0, c1 - r2), hi = std::min(r1, c1);
  for (int x = lo; x <= hi; x++) {
    double px = exp(lchoose(r1, x) + lchoose(r2, c1 - x) - lden);
    if (px <= pobs * 1.000001) p += px;
  }
  return p > 1.0 ? 1.0 : p;
}

// genotype likelihood helper: log10(0.5*10^a + 0.5*10^b)
static inline double lse2(double a, double b) {
  double m = a > b ? a : b, n = a > b ? b : a;
  return m + log10(0.5 * (1.0 + pow(10.0, n - m)));
}

struct Obs {
  uint8_t base, qual, mapq, strand;
  float w, wmq, wn;
  float nmx;    // mismatch excess of the read
  int16_t dend; // distance of the base from the nearer read end
};

struct Worker {
  Aligner al;
  std::vector<uint8_t> bases, quals;
  std::vector<uint32_t> cigs;
  std::vector<Read> reads;
  std::vector<int32_t> depth, hqdepth;
  std::vector<uint16_t> cnt;    // 5 per position
  std::vector<uint16_t> acnt;   // 5 per position, all-quality
  std::vector<int32_t> mq0;
  std::unordered_map<std::string, int> ind;  // indel observations
  std::vector<int32_t> candidx;
  std::vector<uint8_t> segbuf, segq, hapbuf;
  std::vector<uint8_t> refrep;
  std::vector<int> gop, gex;

  void process(Batch &b);
  void call_window(int32_t ws, int32_t we, std::vector<Event> &evs,
                   std::vector<OutRec> &out, int32_t tstart, int32_t tend);
  void pileup_snv(int32_t pos, int A, std::vector<OutRec> &out);
  // evidence for simple SNV sites
  std::vector<std::vector<Obs>> ev;
};

// ----------------------------------------------------------------------
void Worker::process(Batch &b) {
  const int32_t reflen = (int32_t)REF.size();
  int32_t A = std::max(0, b.tstart - 120);
  int32_t B = std::min(reflen, b.tend + 160);
  int N = B - A;
  if (N <= 0) return;
  bases.clear(); quals.clear(); cigs.clear(); reads.clear();
  depth.assign(N, 0); hqdepth.assign(N, 0); mq0.assign(N, 0);
  cnt.assign((size_t)N * 5, 0);
  acnt.assign((size_t)N * 5, 0);
  ind.clear();

  // ---- decode reads
  reads.reserve(b.recs.size());
  for (const RawRec &rr : b.recs) {
    const uint8_t *rec = b.raw.data() + rr.off;
    int32_t l_seq = rd32(rec + 16);
    uint8_t l_rn = rec[8];
    CigarView cv = cigar_of(rec, rr.len);
    const uint8_t *seq = rec + 32 + l_rn + 4 * (int)rdu16(rec + 12);
    const uint8_t *qual = seq + (l_seq + 1) / 2;
    Read r;
    r.pos = rr.pos; r.end = rr.end;
    r.mapq = rec[9];
    r.flag = rdu16(rec + 14);
    r.len = l_seq;
    r.qoff = (int32_t)bases.size();
    r.coff = (int32_t)cigs.size();
    r.ncig = cv.n;
    double pm = pow(10.0, -(double)r.mapq / 10.0);
    double w = 1.0 - pm;
    if (w < 0.10) w = 0.10;
    r.w = r.wmq = (float)w;
    r.wn = 1.0f;
    r.nm = r.alen = 0;
    bases.resize(r.qoff + l_seq);
    quals.resize(r.qoff + l_seq);
    uint8_t *bp = bases.data() + r.qoff;
    for (int i = 0; i < l_seq; i++) {
      uint8_t nb = seq[i >> 1];
      bp[i] = NIB2B[(i & 1) ? (nb & 0xf) : (nb >> 4)];
    }
    uint8_t *qp = quals.data() + r.qoff;
    if (l_seq > 0 && qual[0] == 0xff) {
      memset(qp, 25, l_seq);
    } else {
      memcpy(qp, qual, l_seq);
      for (int i = 0; i < l_seq; i++) if (qp[i] > 60) qp[i] = 60;
    }
    cigs.resize(r.coff + cv.n);
    for (int i = 0; i < cv.n; i++) cigs[r.coff + i] = rdu32(cv.p + 4 * i);
    reads.push_back(r);
  }

  // ---- pass A: counts
  std::string key;
  for (size_t ri = 0; ri < reads.size(); ri++) {
    Read &r = reads[ri];
    int nmis = 0, alen = 0;
    const uint8_t *bp = bases.data() + r.qoff;
    const uint8_t *qp = quals.data() + r.qoff;
    int32_t rpos = r.pos;
    int qi = 0;
    for (int ci = 0; ci < r.ncig; ci++) {
      uint32_t o = cigs[r.coff + ci];
      int op = o & 0xf, L = (int)(o >> 4);
      switch (op) {
        case 0: case 7: case 8: {
          for (int k = 0; k < L; k++) {
            int32_t p = rpos + k - A;
            if (p >= 0 && p < N) {
              uint8_t bb = bp[qi + k];
              depth[p]++;
              alen++;
              char rcb = REF[A + p];
              if (bb < 4 && "ACGT"[bb] != rcb && qp[qi + k] >= 15) nmis++;
              if (r.mapq == 0) mq0[p]++;
              if (bb < 4) acnt[(size_t)p * 5 + bb]++;
              if (qp[qi + k] >= CFG.min_bq) {
                hqdepth[p]++;
                if (bb < 4) cnt[(size_t)p * 5 + bb]++;
              }
            }
          }
          rpos += L; qi += L;
          break;
        }
        case 1: {  // insertion
          int32_t p = rpos - A;  // insertion before rpos, anchor rpos-1
          if (p >= 0 && p < N) nmis++;
          if (p >= 1 && p < N && L <= 200 && ind.size() < 400000) {
            key.assign("I");
            key += std::to_string(rpos);
            key += ':';
            for (int k = 0; k < L; k++) key += "ACGTN"[bp[qi + k]];
            ind[key]++;
          }
          qi += L;
          break;
        }
        case 2: {  // deletion
          int32_t p = rpos - A;
          if (p >= 0 && p < N) nmis++;
          if (p >= 1 && p < N && L <= 400 && ind.size() < 400000) {
            key.assign("D");
            key += std::to_string(rpos);
            key += ':';
            key += std::to_string(L);
            ind[key]++;
          }
          rpos += L;
          break;
        }
        case 3: rpos += L; break;
        case 4: qi += L; break;
        case 5: case 6: break;
        default: break;
      }
    }
    r.nm = nmis;
    r.alen = alen;
    double excess = (double)nmis - CFG.nm_rate * (double)alen;
    double wn = 1.0;
    if (excess > 0) wn = pow(0.5, excess / CFG.nm_decay);
    if (wn < 0.02) wn = 0.02;
    r.wn = (float)wn;
    r.w = (float)(r.wmq * wn);
  }

  // ---- pass B: candidates
  std::vector<Event> cands;  // all candidate alleles in the tile
  for (int32_t p = b.tstart; p < b.tend; p++) {
    int i = p - A;
    if (i < 0 || i >= N) continue;
    int dpt = hqdepth[i];
    if (dpt < 2) continue;
    char rc = REF[p];
    int rb = rc == 'A' ? 0 : rc == 'C' ? 1 : rc == 'G' ? 2 : rc == 'T' ? 3 : 4;
    if (rb == 4) continue;
    for (int bb = 0; bb < 4; bb++) {
      if (bb == rb) continue;
      int c = cnt[(size_t)i * 5 + bb];
      if (c < CFG.min_alt) continue;
      if ((double)c < CFG.snv_frac * dpt) continue;
      Event e;
      e.pos = p; e.rlen = 1; e.alt = std::string(1, "ACGT"[bb]); e.support = c;
      cands.push_back(e);
    }
  }
  std::vector<Event> indels;
  for (auto &kv : ind) {
    const std::string &k = kv.first;
    int sup = kv.second;
    size_t c1 = k.find(':');
    int32_t p = atoi(k.c_str() + 1);
    int i = p - A;
    if (i < 1 || i >= N) continue;
    if (p < b.tstart || p >= b.tend) continue;
    int dpt = depth[i] > depth[i - 1] ? depth[i] : depth[i - 1];
    if (dpt < 2) continue;
    if (sup < CFG.min_alt) continue;
    double need = CFG.ind_frac;
    if (CFG.ind_frac_rep > 0)
      need += CFG.ind_frac_rep * (double)(rep_copies(p) - 1);
    if ((double)sup < need * dpt) continue;
    Event e; e.support = sup;
    if (k[0] == 'I') {
      e.pos = p; e.rlen = 0; e.alt = k.substr(c1 + 1);
    } else {
      int L = atoi(k.c_str() + c1 + 1);
      if (p + L > (int32_t)REF.size()) continue;
      e.pos = p; e.rlen = L; e.alt.clear();
    }
    indels.push_back(e);
  }
  std::sort(indels.begin(), indels.end(), [](const Event &a, const Event &c) {
    if (a.pos != c.pos) return a.pos < c.pos;
    return a.rlen < c.rlen;
  });

  std::vector<OutRec> out;

  // ---- active windows around indel candidates
  std::vector<std::pair<int32_t, int32_t>> wins;
  for (const Event &e : indels) {
    int32_t len = (int32_t)e.alt.size() + e.rlen;
    int32_t s = e.pos - 1 - std::max(6, len);
    int32_t t = e.pos + e.rlen + std::max(6, len);
    // extend over tandem repeat / homopolymer context
    {
      int32_t q = e.pos;
      for (int unit = 1; unit <= 6; unit++) {
        int32_t l = q;
        while (l - unit >= 1 && l - unit >= q - 60 &&
               memcmp(REF.data() + l - unit, REF.data() + l, unit) == 0)
          l -= unit;
        int32_t rr = q;
        while (rr + unit < (int32_t)REF.size() && rr + unit <= q + 60 &&
               memcmp(REF.data() + rr, REF.data() + rr - unit, unit) == 0)
          rr += unit;
        if (l < s) s = l - 1;
        if (rr > t) t = rr + 1;
      }
    }
    if (s < A + 2) s = A + 2;
    if (t > B - 2) t = B - 2;
    if (s >= t) continue;
    if (!wins.empty() && s <= wins.back().second + 8 &&
        t - wins.back().first <= CFG.max_win) {
      if (t > wins.back().second) wins.back().second = t;
    } else {
      wins.push_back({s, t});
    }
  }

  // mark positions covered by a window
  std::vector<uint8_t> inwin(N, 0);
  for (auto &w : wins)
    for (int32_t p = w.first; p < w.second; p++)
      if (p - A >= 0 && p - A < N) inwin[p - A] = 1;

  // ---- window calls
  for (auto &w : wins) {
    std::vector<Event> evs;
    for (const Event &e : indels)
      if (e.pos >= w.first && e.pos < w.second) evs.push_back(e);
    for (const Event &e : cands)
      if (e.pos >= w.first && e.pos < w.second) evs.push_back(e);
    if (evs.empty()) continue;
    call_window(w.first, w.second, evs, out, b.tstart, b.tend);
  }

  // ---- simple pileup SNVs outside windows
  candidx.assign(N, -1);
  std::vector<int32_t> sites;
  for (const Event &e : cands) {
    int i = e.pos - A;
    if (inwin[i]) continue;
    if (candidx[i] < 0) {
      candidx[i] = (int32_t)sites.size();
      sites.push_back(e.pos);
    }
  }
  if (!sites.empty()) {
    ev.assign(sites.size(), {});
    for (size_t ri = 0; ri < reads.size(); ri++) {
      const Read &r = reads[ri];
      if (r.end <= A || r.pos >= B) continue;
      const uint8_t *bp = bases.data() + r.qoff;
      const uint8_t *qp = quals.data() + r.qoff;
      int32_t rpos = r.pos;
      int qi = 0;
      float nmx = (float)(r.nm - CFG.nm_rate * r.alen);
      for (int ci = 0; ci < r.ncig; ci++) {
        uint32_t o = cigs[r.coff + ci];
        int op = o & 0xf, L = (int)(o >> 4);
        if (op == 0 || op == 7 || op == 8) {
          int32_t lo = rpos, hi = rpos + L;
          if (hi > A && lo < B) {
            int32_t kk0 = std::max(lo, A), kk1 = std::min(hi, B);
            for (int32_t p = kk0; p < kk1; p++) {
              int idx = candidx[p - A];
              if (idx >= 0) {
                int k = qi + (p - rpos);
                Obs ob;
                ob.base = bp[k];
                ob.qual = qp[k];
                ob.mapq = r.mapq;
                ob.strand = (r.flag & 0x10) ? 1 : 0;
                ob.w = r.w;
                ob.wmq = r.wmq;
                ob.wn = r.wn;
                ob.nmx = nmx;
                ob.dend = (int16_t)std::min(k, r.len - 1 - k);
                if ((int)ev[idx].size() < CFG.max_pile) ev[idx].push_back(ob);
              }
            }
          }
          rpos += L; qi += L;
        } else if (op == 1) {
          qi += L;
        } else if (op == 2 || op == 3) {
          rpos += L;
        } else if (op == 4) {
          qi += L;
        }
      }
    }
    for (size_t si = 0; si < sites.size(); si++) pileup_snv(sites[si], A, out);
  }

  std::sort(out.begin(), out.end(), [](const OutRec &a, const OutRec &c) {
    if (a.pos != c.pos) return a.pos < c.pos;
    return a.ref.size() < c.ref.size();
  });
  // merge records that share a POS into one (multi-allelic) record
  std::vector<OutRec> merged;
  for (size_t i = 0; i < out.size();) {
    size_t j = i;
    while (j < out.size() && out[j].pos == out[i].pos) j++;
    if (j - i == 1) {
      merged.push_back(out[i]);
    } else {
      // pick the longest REF as the common reference
      size_t keep = i;
      for (size_t k = i; k < j; k++)
        if (out[k].ref.size() > out[keep].ref.size()) keep = k;
      OutRec m = out[keep];
      const std::string &cref = out[keep].ref;
      std::vector<std::string> alts;
      bool homseen = false;
      double bq = -1;
      for (size_t k = i; k < j; k++) {
        if (out[k].alt.find(',') != std::string::npos) continue;
        std::string a = out[k].alt + cref.substr(out[k].ref.size());
        bool dup = false;
        for (auto &x : alts) if (x == a) dup = true;
        if (!dup) alts.push_back(a);
        if (out[k].gt == "1/1") homseen = true;
        if (out[k].qual > bq) bq = out[k].qual;
      }
      if (alts.empty()) { merged.push_back(out[keep]); i = j; continue; }
      m.ref = cref;
      m.alt = alts[0];
      for (size_t k = 1; k < alts.size() && k < 3; k++) m.alt += "," + alts[k];
      size_t nalt = std::min<size_t>(alts.size(), 3);
      if (nalt == 1) m.gt = homseen ? "1/1" : "0/1";
      else m.gt = homseen ? "1/1" : "1/2";
      m.qual = bq;
      m.ad = ".";
      merged.push_back(m);
    }
    i = j;
  }
  char line[8192];
  std::string &o = b.out;
  for (const OutRec &r : merged) {
    int q = (int)lround(r.qual);
    if (q > 999) q = 999;
    snprintf(line, sizeof line,
             "%s\t%d\t.\t%s\t%s\t%d\t%s\t%s\tGT:GQ:DP:AD\t%s:%d:%d:%s\n",
             REFNAME.c_str(), r.pos, r.ref.c_str(), r.alt.c_str(), q, r.filter,
             r.info.empty() ? "." : r.info.c_str(), r.gt.c_str(), r.gq, r.dp,
             r.ad.c_str());
    o += line;
  }
}

// --------------------------------------------------- pileup SNV genotyping
void Worker::pileup_snv(int32_t pos, int A, std::vector<OutRec> &out) {
  int idx = candidx[pos - A];
  std::vector<Obs> &e = ev[idx];
  if (e.empty()) return;
  char rc = REF[pos];
  int rb = rc == 'A' ? 0 : rc == 'C' ? 1 : rc == 'G' ? 2 : rc == 'T' ? 3 : 4;
  if (rb == 4) return;
  // allele set: ref + alts passing threshold
  double wsum[5] = {0, 0, 0, 0, 0};
  int ccount[5] = {0, 0, 0, 0, 0};
  int dp = (int)e.size();
  for (const Obs &ob : e) {
    int bb = ob.base;
    if (bb < 4 && ob.qual >= CFG.min_bq) { wsum[bb] += ob.w; ccount[bb]++; }
  }
  double tot = 0;
  for (int i = 0; i < 4; i++) tot += wsum[i];
  if (tot <= 0) return;
  int alleles[4]; int na = 0;
  alleles[na++] = rb;
  // up to 2 alt alleles, strongest first
  int order[4] = {0, 1, 2, 3};
  std::sort(order, order + 4, [&](int a, int c) { return wsum[a] > wsum[c]; });
  for (int k = 0; k < 4 && na < 3; k++) {
    int bb = order[k];
    if (bb == rb) continue;
    if (ccount[bb] < CFG.min_alt) continue;
    if (wsum[bb] < CFG.snv_frac * tot) continue;
    alleles[na++] = bb;
  }
  if (na < 2) return;
  // the per-read mismapping floor scales with depth: a deep pileup can afford
  // to distrust single reads, a shallow one cannot
  double epsd = CFG.eps_floor * (double)dp / 35.0;
  if (epsd < 0.004) epsd = 0.004;
  if (epsd > 0.25) epsd = 0.25;
  // genotype log-likelihoods
  double gl[6][6];
  for (int i = 0; i < na; i++)
    for (int j = i; j < na; j++) gl[i][j] = 0.0;
  for (const Obs &ob : e) {
    int bb = ob.base;
    int q = ob.qual;
    if (q < 1) q = 1;
    if (q > 63) q = 63;
    double pe = PERR[q];
    // probability that this read does not belong here at all (mismapping,
    // paralogue, unmodelled error): its base is then uninformative
    double pmix = 1.0 - ob.wmq;
    if (pmix < epsd) pmix = epsd;
    if (pmix > 0.6) pmix = 0.6;
    double p[6];
    for (int i = 0; i < na; i++) {
      double pb = (bb == alleles[i] && bb < 4) ? (1.0 - pe) : (pe / 3.0);
      p[i] = (1.0 - pmix) * pb + pmix * 0.25;
    }
    for (int i = 0; i < na; i++)
      for (int j = i; j < na; j++) gl[i][j] += ob.wn * log10(0.5 * (p[i] + p[j]));
  }
  // priors
  double best = -1e300, second = -1e300; int bi = 0, bj = 0;
  double post[6][6];
  for (int i = 0; i < na; i++)
    for (int j = i; j < na; j++) {
      double pr = 0;
      int nref = (i == 0) + (j == 0);
      if (nref == 2) pr = 0;
      else if (nref == 1) pr = CFG.het_prior;
      else if (i == j) pr = CFG.hom_prior;
      else pr = CFG.het_prior + CFG.hom_prior;
      if (i > 1 || j > 1) pr += CFG.het_prior;  // second alt allele
      post[i][j] = gl[i][j] + pr;
    }
  for (int i = 0; i < na; i++)
    for (int j = i; j < na; j++) {
      if (post[i][j] > best) { second = best; best = post[i][j]; bi = i; bj = j; }
      else if (post[i][j] > second) second = post[i][j];
    }
  if (bi == 0 && bj == 0) return;
  // normalizing sum and hom-ref posterior
  double sum = 0;
  for (int i = 0; i < na; i++)
    for (int j = i; j < na; j++) sum += pow(10.0, post[i][j] - best);
  double pref = pow(10.0, post[0][0] - best) / sum;
  double qual = pref <= 0 ? 999.0 : -10.0 * log10(pref);
  if (qual > 999) qual = 999;
  int gq = (int)lround(10.0 * (best - second));
  if (gq > 99) gq = 99;
  OutRec r;
  r.pos = pos + 1;
  r.ref = std::string(1, rc);
  r.qual = qual;
  r.gq = gq;
  r.dp = dp;
  r.filter = "PASS";
  // build alt list from alleles used in the genotype
  std::vector<int> alts;
  for (int k = 1; k < na; k++) alts.push_back(alleles[k]);
  // only keep alts that appear in the called genotype
  std::vector<int> keep;
  if (bi > 0) keep.push_back(alleles[bi]);
  if (bj > 0 && bj != bi) keep.push_back(alleles[bj]);
  std::string altstr;
  std::string ad = std::to_string(ccount[rb]);
  int gi = 0, gj = 0;
  for (size_t k = 0; k < keep.size(); k++) {
    if (k) altstr += ",";
    altstr += "ACGT"[keep[k]];
    ad += "," + std::to_string(ccount[keep[k]]);
  }
  if (keep.size() == 1) {
    gi = (bi == 0) ? 0 : 1;
    gj = 1;
  } else {
    gi = 1; gj = 2;
  }
  r.alt = altstr;
  r.gt = std::to_string(gi) + "/" + std::to_string(gj);
  r.ad = ad;
  // annotations of the first called alt allele
  {
    int ncluster = 0;
    for (int d = -30; d <= 30; d++) {
      int32_t q = pos - A + d;
      if (d == 0 || q < 0 || q >= (int32_t)candidx.size()) continue;
      if (candidx[q] >= 0) ncluster++;
    }
    int ab = keep[0];
    double nq = 0, nr = 0, mqa = 0, mqr = 0, nma = 0, nmr = 0, dea = 0, der = 0;
    int af_ = 0, ar_ = 0, rf_ = 0, rr_ = 0;
    for (const Obs &ob : e) {
      if (ob.qual < CFG.min_bq) continue;
      if (ob.base == ab) {
        nq++; mqa += ob.mapq; nma += ob.nmx; dea += ob.dend;
        if (ob.strand) ar_++; else af_++;
      } else if (ob.base == rb) {
        nr++; mqr += ob.mapq; nmr += ob.nmx; der += ob.dend;
        if (ob.strand) rr_++; else rf_++;
      }
    }
    double sbp = fisher2x2(af_, ar_, rf_, rr_);
    double sb = -10.0 * log10(std::max(sbp, 1e-30));
    double nmd = (nq ? nma / nq : 0) - (nr ? nmr / nr : 0);
    char ib[256];
    snprintf(ib, sizeof ib,
             "AF=%.3f;MQA=%.0f;MQR=%.0f;NMD=%.2f;SB=%.1f;ASF=%d;ASR=%d;"
             "DEA=%.0f;DER=%.0f;NC=%d",
             nq / std::max(1.0, nq + nr), nq ? mqa / nq : 0, nr ? mqr / nr : 0,
             nmd, sb, af_, ar_, nq ? dea / nq : 0, nr ? der / nr : 0, ncluster);
    r.info = ib;
    if (CFG.sb_max > 0 && sb > CFG.sb_max) r.filter = "StrandBias";
    if (CFG.nmd_max > 0 && nmd > CFG.nmd_max) r.filter = "Paralog";
    double afv = nq / std::max(1.0, nq + nr);
    if (CFG.nc_max > 0 && ncluster >= CFG.nc_max && afv < CFG.nc_af)
      r.filter = "Cluster";
    // alternate reads that carry extra mismatches look like a paralogue
    if (CFG.nmd_pen > 0 && nmd > CFG.nmd_t)
      r.qual -= CFG.nmd_pen * (nmd - CFG.nmd_t);
    if (r.qual < CFG.min_qual_snv) return;
  }
  out.push_back(r);
}

// --------------------------------------------- active window haplotype call
void Worker::call_window(int32_t ws, int32_t we, std::vector<Event> &evs,
                         std::vector<OutRec> &out, int32_t tstart, int32_t tend) {
  int fl = CFG.flank;
  int32_t hs = std::max(0, ws - fl);
  int32_t he = std::min((int32_t)REF.size(), we + fl);
  if (he - hs < 4) return;
  // dedupe + rank events
  std::sort(evs.begin(), evs.end(), [](const Event &a, const Event &c) {
    return a.support > c.support;
  });
  std::vector<Event> keep;
  for (const Event &e : evs) {
    bool dup = false;
    for (const Event &k : keep)
      if (k.pos == e.pos && k.rlen == e.rlen && k.alt == e.alt) dup = true;
    if (dup) continue;
    if (e.pos < hs + 1 || e.pos + e.rlen > he - 1) continue;
    keep.push_back(e);
    if ((int)keep.size() >= CFG.max_events) break;
  }
  if (keep.empty()) return;
  // In a tandem repeat the aligner may split the evidence over several
  // placements or lengths, so offer the repeat-unit gain and loss as extra
  // candidate alleles even when no read reports exactly them.
  if (CFG.str_cand && (int)keep.size() <= 3) {
    int32_t c0 = (ws + we) / 2;
    int bestu = 0, bestc = 1;
    int32_t rstart = c0;
    for (int u = 1; u <= 6; u++) {
      int32_t l = c0;
      while (l - u >= hs + 1 && memcmp(REF.data() + l - u, REF.data() + l, u) == 0)
        l -= u;
      int32_t rr = c0;
      while (rr + 2 * u <= he - 1 && memcmp(REF.data() + rr, REF.data() + rr + u, u) == 0)
        rr += u;
      int copies = (rr - l) / u + 1;
      if (copies > bestc) { bestc = copies; bestu = u; rstart = l; }
    }
    if (bestu > 0 && bestc >= 3) {
      Event del; del.pos = rstart; del.rlen = bestu; del.support = 0;
      Event ins; ins.pos = rstart; ins.rlen = 0; ins.support = 0;
      ins.alt = REF.substr(rstart, bestu);
      for (const Event &cand : {del, ins}) {
        bool dup = false;
        for (const Event &k2 : keep)
          if (k2.pos == cand.pos && k2.rlen == cand.rlen && k2.alt == cand.alt) dup = true;
        if (dup) continue;
        if (cand.pos < hs + 1 || cand.pos + cand.rlen > he - 1) continue;
        if ((int)keep.size() < CFG.max_events + 2) keep.push_back(cand);
      }
    }
  }
  // Drop events that produce the same haplotype sequence as a better
  // supported one: in a repeat the aligner reports the same indel at several
  // placements, and keeping both would split the evidence and invent 1/2 calls.
  {
    std::vector<std::string> sigs;
    std::vector<Event> uniq;
    for (const Event &e : keep) {
      std::string sg = REF.substr(hs, e.pos - hs) + e.alt +
                       REF.substr(e.pos + e.rlen, he - (e.pos + e.rlen));
      bool dup = false;
      for (const std::string &o : sigs)
        if (o == sg) dup = true;
      if (dup) continue;
      sigs.push_back(sg);
      uniq.push_back(e);
    }
    keep.swap(uniq);
  }
  int E = (int)keep.size();
  // haplotypes: subsets of non-overlapping events
  struct Hap { std::vector<uint8_t> seq; uint32_t mask; std::vector<int32_t> rmap; };
  std::vector<Hap> haps;
  std::string refseg = REF.substr(hs, he - hs);
  auto encode = [&](const std::string &s, std::vector<uint8_t> &o) {
    o.resize(s.size());
    for (size_t i = 0; i < s.size(); i++) {
      char c = s[i];
      o[i] = c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4;
    }
  };
  for (uint32_t mask = 0; mask < (1u << E); mask++) {
    // check non-overlap
    bool ok = true;
    std::vector<int> sel;
    for (int i = 0; i < E; i++) if (mask >> i & 1) sel.push_back(i);
    for (size_t a = 0; a + 1 < sel.size() && ok; a++)
      for (size_t c = a + 1; c < sel.size() && ok; c++) {
        const Event &x = keep[sel[a]], &y = keep[sel[c]];
        int32_t xs = x.pos, xe = x.pos + (x.rlen ? x.rlen : 0);
        int32_t ys = y.pos, ye = y.pos + (y.rlen ? y.rlen : 0);
        if (x.rlen == 0) { xs = x.pos; xe = x.pos; }
        if (y.rlen == 0) { ys = y.pos; ye = y.pos; }
        if (!(xe < ys || ye < xs)) ok = false;
        if (x.pos == y.pos) ok = false;
      }
    if (!ok) continue;
    std::sort(sel.begin(), sel.end(), [&](int a, int c) { return keep[a].pos < keep[c].pos; });
    std::string s;
    std::vector<int32_t> rmap;
    int32_t cur = hs;
    for (int si : sel) {
      const Event &e = keep[si];
      s.append(REF, cur, e.pos - cur);
      for (int32_t q = cur; q < e.pos; q++) rmap.push_back(q - hs);
      s += e.alt;
      for (size_t q = 0; q < e.alt.size(); q++)
        rmap.push_back(e.pos - hs + (int32_t)std::min<size_t>(q, (size_t)std::max(0, e.rlen - 1)));
      cur = e.pos + e.rlen;
    }
    s.append(REF, cur, he - cur);
    for (int32_t q = cur; q < he; q++) rmap.push_back(q - hs);
    Hap h; h.mask = mask; encode(s, h.seq); h.rmap = rmap;
    haps.push_back(h);
    if (haps.size() >= 64) break;
  }
  int H = (int)haps.size();
  if (H < 2) return;
  // repeat context of the reference segment: number of tandem copies of the
  // best 1-4 bp unit covering each position
  int nr = (int)refseg.size();
  refrep.assign(nr, 1);
  const char *rs = refseg.data();
  for (int j = 0; j < nr; j++) {
    int best = 1;
    for (int u = 1; u <= 4; u++) {
      if (j + u > nr) break;
      int copies = 1, k = j;
      while (k - u >= 0 && memcmp(rs + k - u, rs + k, u) == 0 && copies < 14) {
        copies++; k -= u;
      }
      k = j;
      while (k + 2 * u <= nr && memcmp(rs + k, rs + k + u, u) == 0 && copies < 14) {
        copies++; k += u;
      }
      if (copies > best) best = copies;
    }
    refrep[j] = (uint8_t)best;
  }
  // per-haplotype gap penalty tables (milli-log10 units)
  std::vector<std::vector<int>> hgop(H), hgex(H);
  for (int h = 0; h < H; h++) {
    int n = (int)haps[h].seq.size();
    hgop[h].resize(n + 2);
    hgex[h].resize(n + 2);
    for (int j = 0; j <= n + 1; j++) {
      int rj = j - 1;
      if (rj < 0) rj = 0;
      if (rj >= (int)haps[h].rmap.size()) rj = (int)haps[h].rmap.size() - 1;
      int ri = haps[h].rmap.empty() ? 0 : haps[h].rmap[rj];
      if (ri < 0) ri = 0;
      if (ri >= nr) ri = nr - 1;
      int rep = refrep[ri];
      double go = CFG.gap_open - CFG.gap_slope * (rep - 1);
      if (go < CFG.gap_min) go = CFG.gap_min;
      double ge = CFG.gap_ext - CFG.gex_slope * (rep - 1);
      if (ge < CFG.gex_min) ge = CFG.gex_min;
      hgop[h][j] = (int)lround(go * 100.0);
      hgex[h][j] = (int)lround(ge * 100.0);
    }
  }
  int maxdiff = 0;
  for (auto &h : haps) {
    int d = std::abs((int)h.seq.size() - (int)refseg.size());
    if (d > maxdiff) maxdiff = d;
  }
  int bw = 8 + maxdiff;
  if (bw > 80) bw = 80;

  // ---- gather read segments
  struct Seg { int32_t off, len; float w, wmq, wn; bool fl, fr; };
  std::vector<Seg> segs;
  segbuf.clear(); segq.clear();
  for (const Read &r : reads) {
    // the read must overlap the core window; reads that cover only part of it
    // get free haplotype ends on the uncovered side and simply contribute less
    if (CFG.span_core) {
      if (r.pos > ws || r.end < we) continue;
    } else if (r.end <= ws || r.pos >= we) {
      continue;
    }
    int32_t s0 = std::max(hs, r.pos), s1 = std::min(he, r.end);
    if (s1 <= s0) continue;
    int32_t rpos = r.pos;
    int qi = 0;
    int qlo = INT32_MAX, qhi = -1;
    const uint8_t *bp = bases.data() + r.qoff;
    const uint8_t *qp = quals.data() + r.qoff;
    for (int ci = 0; ci < r.ncig; ci++) {
      uint32_t o = cigs[r.coff + ci];
      int op = o & 0xf, L = (int)(o >> 4);
      if (op == 0 || op == 7 || op == 8) {
        if (rpos < s1 && rpos + L > s0) {
          int lo = qi + std::max(0, s0 - rpos);
          int hi = qi + std::min(L, s1 - rpos);
          if (lo < qlo) qlo = lo;
          if (hi > qhi) qhi = hi;
        }
        rpos += L; qi += L;
        if (rpos >= s1) break;
      } else if (op == 1) {
        qi += L;
      } else if (op == 2 || op == 3) {
        rpos += L;
        if (rpos >= s1) break;
      } else if (op == 4) {
        qi += L;
      }
    }
    if (qhi < 0 || qhi <= qlo) continue;
    int len = qhi - qlo;
    if (len < 4 || len > 4000) continue;
    Seg s;
    s.off = (int32_t)segbuf.size();
    s.len = len;
    s.w = r.w;
    s.wmq = r.wmq;
    s.wn = r.wn;
    s.fl = (r.pos > hs);
    s.fr = (r.end < he);
    segbuf.insert(segbuf.end(), bp + qlo, bp + qhi);
    segq.insert(segq.end(), qp + qlo, qp + qhi);
    segs.push_back(s);
    if ((int)segs.size() >= CFG.max_win_reads) break;
  }
  int R = (int)segs.size();
  if (R < 2) return;

  // ---- read x hap log-likelihood matrix (log10)
  std::vector<float> L((size_t)R * H);
  for (int i = 0; i < R; i++) {
    const Seg &s = segs[i];
    float bestv = -1e30f;
    for (int h = 0; h < H; h++) {
      int sc = al.run(segbuf.data() + s.off, segq.data() + s.off, s.len,
                      haps[h].seq.data(), (int)haps[h].seq.size(), bw, s.fl, s.fr,
                      hgop[h].data(), hgex[h].data());
      float v = sc / 1000.0f;
      L[(size_t)i * H + h] = v;
      if (v > bestv) bestv = v;
    }
    // mismapping floor: a read can be wrong about this locus altogether, so
    // its likelihood ratio between haplotypes is capped
    double epsh = CFG.eps_hap * (double)R / 35.0;
    if (epsh < 0.0008) epsh = 0.0008;
    if (epsh > 0.05) epsh = 0.05;
    double pmix = 1.0 - s.wmq;
    if (pmix < epsh) pmix = epsh;
    if (pmix > 0.6) pmix = 0.6;
    if (pmix <= 0) pmix = 1e-300;
    for (int h = 0; h < H; h++) {
      double d = s.wn * (L[(size_t)i * H + h] - bestv);
      L[(size_t)i * H + h] = (float)(bestv + log10(pow(10.0, d) + pmix));
    }
  }

  // ---- best diploid haplotype pair
  int refhap = -1;
  for (int h = 0; h < H; h++) if (haps[h].mask == 0) refhap = h;
  std::vector<double> pl((size_t)H * H, -1e300);
  double best = -1e300; int ba = 0, bb = 0;
  for (int a = 0; a < H; a++)
    for (int c = a; c < H; c++) {
      double s = 0;
      for (int i = 0; i < R; i++)
        s += lse2(L[(size_t)i * H + a], L[(size_t)i * H + c]);
      uint32_t un = haps[a].mask | haps[c].mask;
      int ne = __builtin_popcount(un);
      // one site penalty per distinct position, a smaller one for a second
      // allele at the same position, and a small penalty for homozygosity
      int npos = 0;
      for (int i = 0; i < E; i++) {
        if (!(un >> i & 1)) continue;
        bool seen = false;
        for (int j = 0; j < i; j++)
          if ((un >> j & 1) && keep[j].pos == keep[i].pos) seen = true;
        if (!seen) npos++;
      }
      s += CFG.event_prior * npos + CFG.allele_prior * (ne - npos);
      uint32_t both = haps[a].mask & haps[c].mask;
      s += CFG.hom_pen * __builtin_popcount(both);
      pl[(size_t)a * H + c] = s;
      if (s > best) { best = s; ba = a; bb = c; }
    }
  uint32_t gmask = haps[ba].mask | haps[bb].mask;
  if (DBG >= ws && DBG < we) {
    fprintf(stderr, "[win %d-%d] hs=%d he=%d R=%d H=%d bw=%d best=%.2f (%u,%u)\n",
            ws, we, hs, he, R, H, bw, best, haps[ba].mask, haps[bb].mask);
    for (int i = 0; i < E; i++)
      fprintf(stderr, "   ev%d pos=%d rlen=%d alt=%s sup=%d\n", i, keep[i].pos,
              keep[i].rlen, keep[i].alt.c_str(), keep[i].support);
    for (int a = 0; a < H; a++)
      for (int c = a; c < H; c++)
        if (pl[(size_t)a * H + c] > best - 20)
          fprintf(stderr, "   pair %u/%u  %.2f\n", haps[a].mask, haps[c].mask,
                  pl[(size_t)a * H + c]);
    for (int i = 0; i < R && i < 12; i++) {
      fprintf(stderr, "   read%d len=%d w=%.2f fl=%d fr=%d :", i, segs[i].len,
              segs[i].w, (int)segs[i].fl, (int)segs[i].fr);
      for (int h = 0; h < H; h++) fprintf(stderr, " %.1f", L[(size_t)i * H + h]);
      fprintf(stderr, "\n");
    }
  }
  if (gmask == 0) return;

  // ---- emit each event in the winning genotype
  for (int i = 0; i < E; i++) {
    if (!(gmask >> i & 1)) continue;
    const Event &e = keep[i];
    if (e.pos < tstart || e.pos >= tend) continue;
    int copies = ((haps[ba].mask >> i & 1) ? 1 : 0) + ((haps[bb].mask >> i & 1) ? 1 : 0);
    // quality: best pair with the event vs best pair without it
    double with = -1e300, without = -1e300;
    double homq = -1e300, hetq = -1e300;
    for (int a = 0; a < H; a++)
      for (int c = a; c < H; c++) {
        double s = pl[(size_t)a * H + c];
        if (s < -1e290) continue;
        int cp = ((haps[a].mask >> i & 1) ? 1 : 0) + ((haps[c].mask >> i & 1) ? 1 : 0);
        if (cp > 0) { if (s > with) with = s; }
        else if (s > without) without = s;
        if (cp == 2) { if (s > homq) homq = s; }
        if (cp == 1) { if (s > hetq) hetq = s; }
      }
    double qual = 10.0 * (with - without);
    if (qual < 0) qual = 0;
    if (qual > 999) qual = 999;
    double gqd = 10.0 * std::fabs(homq - hetq);
    int gq = (int)lround(std::min(99.0, gqd));
    bool isind = (e.rlen != 1 || e.alt.size() != 1);
    if (qual < (isind ? CFG.min_qual_ind : CFG.min_qual_snv)) continue;
    OutRec r;
    r.qual = qual; r.gq = gq; r.filter = "PASS";
    r.dp = R;
    r.ad = ".";
    if (e.rlen == 0) {  // insertion, anchor at pos-1
      r.pos = e.pos;
      r.ref = std::string(1, REF[e.pos - 1]);
      r.alt = std::string(1, REF[e.pos - 1]) + e.alt;
    } else if (e.alt.empty()) {  // deletion
      r.pos = e.pos;
      r.ref = REF.substr(e.pos - 1, e.rlen + 1);
      r.alt = std::string(1, REF[e.pos - 1]);
    } else if (e.rlen == 1 && e.alt.size() == 1) {
      r.pos = e.pos + 1;
      r.ref = std::string(1, REF[e.pos]);
      r.alt = e.alt;
    } else {
      r.pos = e.pos + 1;
      r.ref = REF.substr(e.pos, e.rlen);
      r.alt = e.alt;
    }
    if (r.ref.find('N') != std::string::npos) continue;
    r.gt = copies == 2 ? "1/1" : "0/1";
    out.push_back(r);
  }
}

// ----------------------------------------------------------------- pool
struct Pool {
  std::mutex m;
  std::condition_variable cv_in, cv_out;
  std::deque<Batch *> todo;
  std::unordered_map<int64_t, Batch *> done;
  bool finished = false;
  size_t limit = 24;
  int64_t next_out = 0;
};

int main(int argc, char **argv) {
  if (argc < 4) die("usage: vo <ref.fa> <out.vcf> <threads> [platform]");
  const char *refpath = argv[1];
  const char *outpath = argv[2];
  int threads = atoi(argv[3]);
  if (threads < 1) threads = 1;
  std::string plat = argc > 4 ? argv[4] : "ILLUMINA";
  if (const char *d = getenv("VO_DEBUG")) DBG = atoi(d) - 1;
  ARGC = argc; ARGV = argv;

  set_platform(plat);

  std::thread refloader([&] { load_ref(refpath); });

  Stream st;
  // ---- BAM header
  const uint8_t *p = st.peek(12);
  if (!p || memcmp(p, "BAM\1", 4) != 0) die("input is not a BAM stream");
  int32_t l_text = rd32(p + 4);
  p = st.peek(8 + (size_t)l_text + 4);
  if (!p) die("truncated header");
  std::string text((const char *)p + 8, l_text);
  int32_t n_ref = rd32(p + 8 + l_text);
  st.advance(8 + (size_t)l_text + 4);
  int target = -1;
  std::vector<std::string> refnames;
  for (int i = 0; i < n_ref; i++) {
    const uint8_t *q = st.peek(4);
    if (!q) die("truncated refs");
    int32_t ln = rd32(q);
    q = st.peek(4 + (size_t)ln + 4);
    if (!q) die("truncated refs");
    std::string nm((const char *)q + 4, ln > 0 ? ln - 1 : 0);
    if (nm == "chr20") target = i;
    refnames.push_back(nm);
    st.advance(4 + (size_t)ln + 4);
  }
  if (target < 0 && n_ref > 0) target = 0;

  // platform from @RG PL unless given
  {
    size_t pos = 0;
    std::string found;
    while ((pos = text.find("@RG", pos)) != std::string::npos) {
      size_t eol = text.find('\n', pos);
      std::string ln = text.substr(pos, eol == std::string::npos ? std::string::npos : eol - pos);
      size_t pl = ln.find("PL:");
      if (pl != std::string::npos) {
        size_t e = ln.find_first_of("\t\n", pl);
        found = ln.substr(pl + 3, e == std::string::npos ? std::string::npos : e - pl - 3);
        break;
      }
      if (eol == std::string::npos) break;
      pos = eol + 1;
    }
    for (auto &c : found) c = toupper(c);
    if (argc <= 4 && !found.empty()) {
      if (found.find("PACBIO") != std::string::npos || found.find("HIFI") != std::string::npos) {
        plat = "PACBIO";
      } else if (found.find("ONT") != std::string::npos ||
                 found.find("NANOPORE") != std::string::npos) {
        plat = "ONT";
      }
      set_platform(plat);
    }
    fprintf(stderr, "varoryx: platform %s\n", plat.c_str());
  }

  refloader.join();

  FILE *fo = fopen(outpath, "wb");
  if (!fo) die("cannot open output");
  fprintf(fo, "##fileformat=VCFv4.2\n");
  fprintf(fo, "##source=VarOryx\n");
  fprintf(fo, "##contig=<ID=%s,length=%zu>\n", REFNAME.c_str(), REF.size());
  fprintf(fo, "##FILTER=<ID=PASS,Description=\"All filters passed\">\n");
  fprintf(fo, "##FILTER=<ID=StrandBias,Description=\"Alternate allele seen on"
              " one strand only (Fisher exact test)\">\n");
  fprintf(fo, "##FILTER=<ID=Cluster,Description=\"Low-fraction call inside a"
              " cluster of candidate sites\">\n");
  fprintf(fo, "##FILTER=<ID=Paralog,Description=\"Alternate reads carry excess"
              " mismatches\">\n");
  const char *infos[][3] = {
      {"AF", "1", "Alternate allele fraction of the first ALT"},
      {"MQA", "1", "Mean mapping quality of alternate reads"},
      {"MQR", "1", "Mean mapping quality of reference reads"},
      {"NMD", "1", "Excess mismatches of alternate over reference reads"},
      {"SB", "1", "Strand bias, phred of a Fisher exact test"},
      {"ASF", "1", "Alternate reads on the forward strand"},
      {"ASR", "1", "Alternate reads on the reverse strand"},
      {"DEA", "1", "Mean distance of the alternate base from the read end"},
      {"DER", "1", "Mean distance of the reference base from the read end"},
      {"NC", "1", "Candidate sites within 30 bp"},
  };
  for (auto &in : infos)
    fprintf(fo, "##INFO=<ID=%s,Number=%s,Type=Float,Description=\"%s\">\n",
            in[0], in[1], in[2]);
  fprintf(fo, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
  fprintf(fo, "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n");
  fprintf(fo, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n");
  fprintf(fo,
          "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depth\">\n");
  fprintf(fo, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n");

  // ---- worker pool
  Pool pool;
  int nw = std::max(1, threads - 1);
  std::vector<std::thread> workers;
  for (int t = 0; t < nw; t++) {
    workers.emplace_back([&pool] {
      Worker w;
      for (;;) {
        Batch *b = nullptr;
        {
          std::unique_lock<std::mutex> lk(pool.m);
          pool.cv_in.wait(lk, [&] { return !pool.todo.empty() || pool.finished; });
          if (pool.todo.empty()) {
            if (pool.finished) return;
            continue;
          }
          b = pool.todo.front();
          pool.todo.pop_front();
        }
        w.process(*b);
        b->raw.clear();
        b->raw.shrink_to_fit();
        b->recs.clear();
        b->recs.shrink_to_fit();
        {
          std::lock_guard<std::mutex> lk(pool.m);
          pool.done[b->seq] = b;
          pool.cv_out.notify_all();
        }
      }
    });
  }

  std::atomic<bool> reader_done{false};
  std::thread writer([&] {
    for (;;) {
      Batch *b = nullptr;
      {
        std::unique_lock<std::mutex> lk(pool.m);
        pool.cv_out.wait(lk, [&] {
          return pool.done.count(pool.next_out) ||
                 (reader_done.load() && pool.done.empty() && pool.todo.empty());
        });
        auto it = pool.done.find(pool.next_out);
        if (it == pool.done.end()) return;
        b = it->second;
        pool.done.erase(it);
        pool.next_out++;
      }
      fwrite(b->out.data(), 1, b->out.size(), fo);
      delete b;
      pool.cv_in.notify_all();
    }
  });

  // ---- read records, build tiles
  int64_t seqno = 0;
  int32_t tile = -1;
  Batch *cur = nullptr;
  int64_t nrec = 0, nused = 0;
  auto submit = [&](Batch *b) {
    std::unique_lock<std::mutex> lk(pool.m);
    pool.cv_in.wait(lk, [&] { return pool.todo.size() + pool.done.size() < pool.limit; });
    pool.todo.push_back(b);
    pool.cv_in.notify_one();
  };
  for (;;) {
    const uint8_t *q = st.peek(4);
    if (!q) break;
    int32_t bs = rd32(q);
    if (bs < 32) break;
    q = st.peek(4 + (size_t)bs);
    if (!q) break;
    const uint8_t *rec = q + 4;
    nrec++;
    int32_t refid = rd32(rec);
    int32_t pos = rd32(rec + 4);
    uint16_t flag = rdu16(rec + 14);
    int32_t lseq_ = rd32(rec + 16);
    bool skip = (refid != target) || pos < 0 || pos >= (int32_t)REF.size() ||
                (flag & 0x704) || lseq_ <= 0 || lseq_ > 2000000;
    if (!skip) {
      CigarView cv = cigar_of(rec, bs);
      int span = ref_span(cv);
      if (span <= 0) skip = true;
      if (!skip) {
        int32_t rend = pos + span;
        int32_t t = pos / CFG.span;
        if (cur == nullptr) {
          tile = t;
          cur = new Batch();
          cur->seq = seqno++;
          cur->tstart = tile * CFG.span;
          cur->tend = std::min((int32_t)REF.size(), cur->tstart + CFG.span);
        }
        while (pos >= cur->tend + CFG.pad) {
          // close current tile
          int32_t nts = cur->tend;
          Batch *nb = new Batch();
          nb->seq = seqno++;
          nb->tstart = nts;
          nb->tend = std::min((int32_t)REF.size(), nts + CFG.span);
          for (const RawRec &rr : cur->recs) {
            if (rr.end > nts) {
              RawRec n2;
              n2.off = (uint32_t)nb->raw.size();
              n2.len = rr.len;
              n2.pos = rr.pos;
              n2.end = rr.end;
              nb->raw.insert(nb->raw.end(), cur->raw.data() + rr.off,
                             cur->raw.data() + rr.off + rr.len);
              nb->recs.push_back(n2);
            }
          }
          submit(cur);
          cur = nb;
          if (nts >= (int32_t)REF.size()) break;
        }
        if (cur->raw.size() > (size_t)100u << 20) { st.advance(4 + (size_t)bs); continue; }
        RawRec rr;
        rr.off = (uint32_t)cur->raw.size();
        rr.len = (uint32_t)bs;
        rr.pos = pos;
        rr.end = rend;
        cur->raw.insert(cur->raw.end(), rec, rec + bs);
        cur->recs.push_back(rr);
        nused++;
      }
    }
    st.advance(4 + (size_t)bs);
  }
  if (cur) submit(cur);
  {
    std::lock_guard<std::mutex> lk(pool.m);
    pool.finished = true;
  }
  pool.cv_in.notify_all();
  for (auto &t : workers) t.join();
  reader_done.store(true);
  pool.cv_out.notify_all();
  writer.join();
  fclose(fo);
  fprintf(stderr, "varoryx: %lld records, %lld used\n", (long long)nrec,
          (long long)nused);
  return 0;
}
