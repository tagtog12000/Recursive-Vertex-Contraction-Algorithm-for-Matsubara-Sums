// contract_numeric.cpp -- numeric C++ version of the ContractDiagram contraction algorithm
// (same bitmask rules as the Mathematica package / contract_diagram.py).
//
//   mode 'r' : numeric recursion over all contraction paths (literal translation)
//   mode 's' : paths reaching the same set S of contracted vertices are merged (exact)
//
// Precision: 'd' double, 'l' long double, 'q' __float128 (about 33 digits).
// Convention (to be confirmed by the author): fn(x) = -f(x), fp(x) = 1 - f(x),
// f(x) = 1/(exp(beta x)+1).  Result = (1/beta)^(#loops) * sum prod 1/(i w - eps)
//
// Build:  g++ -std=c++17 -O2 contract_numeric.cpp -lquadmath -o contract_numeric
// Input (stdin):  mode prec beta n | L[1..n] | R[1..n] | eps[1..2n] | [auto]
// 'auto': check all denominators d(S); if some vanish, shift eps_e -> eps_e + h*w_e (w generic) before evaluating
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <vector>
#include <array>
#include <unordered_map>
#include <chrono>
#include <cmath>
#include <string>
#include <iostream>
#include <quadmath.h>

constexpr int MAXM = 24;                       // up to n = 12 vertices
typedef std::array<int64_t, MAXM> Key;
struct KeyHash {
  size_t operator()(const Key &k) const {
    uint64_t h = 1469598103934665603ULL;
    for (int j = 0; j < MAXM; j++) { h ^= (uint64_t)k[j]; h *= 1099511628211ULL; }
    return (size_t)h;
  }
};

template <class T> T texp(T x) { return std::exp(x); }
template <> __float128 texp<__float128>(__float128 x) { return expq(x); }
template <class T> T tparse(const char *s) { return (T)strtold(s, nullptr); }
template <> __float128 tparse<__float128>(const char *s) { return strtoflt128(s, nullptr); }
template <class T> std::string tstr(T x) { char b[64]; snprintf(b, 64, "%.17Lg", (long double)x); return b; }
template <> std::string tstr<__float128>(__float128 x) { char b[96]; quadmath_snprintf(b, 96, "%.32Qg", x); return b; }

struct Stats { long long paths = 0, states = 0, rows_total = 0, max_rows = 0, gen = 0, max_layer_rows = 0; };

template <class T> struct Diagram {
  int n, m;
  std::vector<uint32_t> bpos, bitd;
  std::vector<T> d, fn, fp;
};

template <class T>
Diagram<T> setup(int n, const std::vector<int> &L, const std::vector<int> &R,
                 const std::vector<T> &eps, T beta) {
  Diagram<T> D; D.n = n; D.m = 2 * n;
  std::vector<uint32_t> bnig(n + 1, 0);
  D.bpos.assign(n + 1, 0); D.d.assign(n + 1, T(0));
  auto pos = [&](const std::vector<int> &P, int k) { for (int i = 0; i < n; i++) if (P[i] == k) return i + 1; return -1; };
  for (int i = 1; i <= n; i++) {
    int heads[2] = {pos(L, i), pos(R, i)};            // edge i -> PosL[i] (label 2i-1), i -> PosR[i] (label 2i)
    for (int s = 0; s < 2; s++) {
      int label = 2 * i - 1 + s, b = heads[s];
      D.bpos[i] |= 1u << (label - 1); bnig[b] |= 1u << (label - 1);
      D.d[i] += eps[label - 1]; D.d[b] -= eps[label - 1];
    }
  }
  D.bitd.assign(n + 1, 0);
  for (int v = 1; v <= n; v++) D.bitd[v] = D.bpos[v] + bnig[v];
  for (int j = 0; j < D.m; j++) {
    T f = T(1) / (texp<T>(beta * eps[j]) + T(1));
    D.fn.push_back(-f); D.fp.push_back(T(1) - f);
  }
  return D;
}

struct StepInfo { int pd[MAXM], diff[MAXM]; std::vector<int> cand; uint32_t cancel; };
static void step_info(uint32_t bS, uint32_t pS, uint32_t bv, int m, StepInfo &s) {
  s.cand.clear(); s.cancel = bS & bv;
  uint32_t nS = bS ^ pS;
  for (int j = 0; j < m; j++) {
    int pd = (pS >> j) & 1, nd = (nS >> j) & 1;
    s.pd[j] = pd; s.diff[j] = nd - pd;
    if ((pd + nd) * (int)((s.cancel >> j) & 1) == 1) s.cand.push_back(j);
  }
}

template <class T>
T leaf_value(const Diagram<T> &D, const Key &e) {
  T p = T(1);
  for (int j = 0; j < D.m; j++) { if (e[j] > 0) p *= D.fn[j]; else if (e[j] < 0) p *= D.fp[j]; }
  return p;
}

// ---- mode 's': merge paths reaching the same set of contracted vertices ----
template <class T> T run_subsets(const Diagram<T> &D, Stats &st, int start = 1) {
  struct State { uint32_t b, p; T d; std::unordered_map<Key, T, KeyHash> rows; };
  const int n = D.n, m = D.m;
  Key eth0{}; for (int j = 0; j < m; j++) eth0[j] = 1LL << j;
  std::unordered_map<uint32_t, State> layer, nxt;
  { State s0{D.bitd[start], D.bpos[start], D.d[start], {}}; s0.rows[eth0] = T(1); layer[1u << (start - 1)] = std::move(s0); }
  st.states = 1; st.rows_total = 1; st.max_rows = 1;
  StepInfo si;
  for (int step = 1; step < n; step++) {
    nxt.clear();
    for (auto &kv : layer) {
      uint32_t S = kv.first; State &s = kv.second; T inv = T(1) / s.d;
      for (int v = 1; v <= n; v++) {
        if (((S >> (v - 1)) & 1) || (s.b & D.bitd[v]) == 0) continue;
        step_info(s.b, s.p, D.bitd[v], m, si);
        uint32_t S2 = S | (1u << (v - 1));
        auto it = nxt.find(S2);
        if (it == nxt.end()) {
          State t{s.b ^ D.bitd[v], (s.p | D.bpos[v]) & ~si.cancel, s.d + D.d[v], {}};
          it = nxt.emplace(S2, std::move(t)).first;
        }
        auto &tgt = it->second.rows;
        for (auto &row : s.rows) for (int pos : si.cand) {
          st.gen++;                                   // one generated row = O(m) work
          int sg = 2 * si.pd[pos] - 1; int64_t ep = row.first[pos];
          Key ne = row.first;
          for (int j = 0; j < m; j++) ne[j] = row.first[j] + sg * si.diff[j] * ep;
          tgt[ne] += (sg > 0 ? row.second : -row.second) * inv;
        }
      }
    }
    layer.swap(nxt);
    st.states += layer.size();
    long long lr = 0;
    for (auto &kv : layer) { lr += kv.second.rows.size(); st.rows_total += kv.second.rows.size(); if ((long long)kv.second.rows.size() > st.max_rows) st.max_rows = kv.second.rows.size(); }
    if (lr > st.max_layer_rows) st.max_layer_rows = lr;
  }
  T val = T(0);
  for (auto &kv : layer) for (auto &row : kv.second.rows) val += row.second * leaf_value(D, row.first);
  return val;
}

// ---- mode 'r': literal numeric recursion over all paths ----
template <class T>
T rec(const Diagram<T> &D, Stats &st, int nvis, uint32_t visited, uint32_t bC, uint32_t pC, T dC,
      const std::vector<std::pair<Key, int>> &rows, T w) {
  const int n = D.n, m = D.m;
  if (nvis == n) {
    st.paths++;
    T s = T(0);
    for (auto &r : rows) s += T(r.second) * leaf_value(D, r.first);
    return w * s;
  }
  T total = T(0); StepInfo si;
  for (int v = 1; v <= n; v++) {
    if (((visited >> (v - 1)) & 1) || (bC & D.bitd[v]) == 0) continue;
    step_info(bC, pC, D.bitd[v], m, si);
    std::vector<std::pair<Key, int>> nr; nr.reserve(rows.size() * si.cand.size());
    for (auto &r : rows) for (int pos : si.cand) {
      int sg = 2 * si.pd[pos] - 1; int64_t ep = r.first[pos]; Key ne = r.first;
      for (int j = 0; j < m; j++) ne[j] = r.first[j] + sg * si.diff[j] * ep;
      nr.push_back({ne, sg * r.second});
    }
    total += rec(D, st, nvis + 1, visited | (1u << (v - 1)), bC ^ D.bitd[v],
                 (pC | D.bpos[v]) & ~si.cancel, dC + D.d[v], nr, w / dC);
  }
  return total;
}
template <class T> T run_recursive(const Diagram<T> &D, Stats &st, int start = 1) {
  Key eth0{}; for (int j = 0; j < D.m; j++) eth0[j] = 1LL << j;
  std::vector<std::pair<Key, int>> rows{{eth0, 1}};
  return rec(D, st, 1, 1u << (start - 1), D.bitd[start], D.bpos[start], D.d[start], rows, T(1));
}


// ---- mode 't': generate the analytic terms only (no numerical evaluation) ----
// A term is  sigma * prod_{j in pos} fn(x_j) * prod_{j in neg} fp(x_j) / prod_k d(S_k),
// with d(S) the linear form  sum_{v in S} d_v  (S = set of contracted vertices at step k).
struct Term { uint32_t pos, neg; int sigma; int path; };
struct PairHash { size_t operator()(const std::pair<uint32_t,uint32_t>& p) const { return ((size_t)p.first << 32) ^ p.second; } };

template <class T>
void rec_terms(const Diagram<T> &D, Stats &st, int nvis, uint32_t visited, uint32_t bC, uint32_t pC,
               const std::vector<std::pair<Key, int>> &rows, std::vector<uint32_t> &stack,
               std::vector<Term> &terms, std::vector<uint32_t> &pathSets) {
  const int n = D.n, m = D.m;
  if (nvis == n) {
    int path = st.paths++;
    for (uint32_t S : stack) pathSets.push_back(S);                 // denominators of this path
    std::unordered_map<std::pair<uint32_t,uint32_t>, int, PairHash> pat;
    for (auto &r : rows) {
      uint32_t pos = 0, neg = 0;
      for (int j = 0; j < m; j++) { if (r.first[j] > 0) pos |= 1u << j; else if (r.first[j] < 0) neg |= 1u << j; }
      pat[{pos, neg}] += r.second;
    }
    for (auto &kv : pat) if (kv.second != 0) terms.push_back({kv.first.first, kv.first.second, kv.second, path});
    return;
  }
  StepInfo si;
  for (int v = 1; v <= n; v++) {
    if (((visited >> (v - 1)) & 1) || (bC & D.bitd[v]) == 0) continue;
    step_info(bC, pC, D.bitd[v], m, si);
    std::vector<std::pair<Key, int>> nr; nr.reserve(rows.size() * si.cand.size());
    for (auto &r : rows) for (int pos : si.cand) {
      int sg = 2 * si.pd[pos] - 1; int64_t ep = r.first[pos]; Key ne = r.first;
      for (int j = 0; j < m; j++) ne[j] = r.first[j] + sg * si.diff[j] * ep;
      nr.push_back({ne, sg * r.second});
    }
    stack.push_back(visited);
    rec_terms(D, st, nvis + 1, visited | (1u << (v - 1)), bC ^ D.bitd[v], (pC | D.bpos[v]) & ~si.cancel, nr, stack, terms, pathSets);
    stack.pop_back();
  }
}


// ---- vanishing denominators: detect d(S)=0 over all contracted sets S and lift them by an infinitesimal shift ----
template <class T> T tabs(T x) { return x < T(0) ? -x : x; }
template <class T> T tmach();
template <> double tmach<double>() { return 2.220446049250313e-16; }
template <> long double tmach<long double>() { return 1.0842021724855044e-19L; }
template <> __float128 tmach<__float128>() { return strtoflt128("1.92592994438723585e-34", nullptr); }
template <class T> T default_shift();
template <> double default_shift<double>() { return 1e-6; }
template <> long double default_shift<long double>() { return 1e-8L; }
template <> __float128 default_shift<__float128>() { return strtoflt128("1e-14", nullptr); }

// scans the distinct denominators d(S) (S = contracted set, S != full set); returns the number below tol
template <class T> int scan_denominators(const Diagram<T> &D, T tol, T &min_abs) {
  const int n = D.n;
  std::vector<char> seen((size_t)1 << n, 0);
  struct Node { uint32_t S, b; T d; };
  std::vector<Node> stack{{1u, D.bitd[1], D.d[1]}};
  seen[1] = 1; int vanishing = 0; bool first = true; min_abs = T(0);
  const uint32_t full = (n >= 32) ? 0xFFFFFFFFu : ((1u << n) - 1);
  while (!stack.empty()) {
    Node x = stack.back(); stack.pop_back();
    if (x.S == full) continue;
    T a = tabs(x.d);
    if (first || a < min_abs) { min_abs = a; first = false; }
    if (a < tol) vanishing++;
    for (int v = 1; v <= n; v++) {
      if (((x.S >> (v - 1)) & 1) || (x.b & D.bitd[v]) == 0) continue;
      uint32_t S2 = x.S | (1u << (v - 1));
      if (seen[S2]) continue;
      seen[S2] = 1; stack.push_back({S2, x.b ^ D.bitd[v], x.d + D.d[v]});
    }
  }
  return vanishing;
}

template <class T> void solve(char mode, int n, const std::vector<int> &L, const std::vector<int> &R,
                              const std::vector<std::string> &es, const std::string &bs, bool autoshift) {
  std::vector<T> eps; for (auto &s : es) eps.push_back(tparse<T>(s.c_str()));
  T beta = tparse<T>(bs.c_str());
  auto t0 = std::chrono::high_resolution_clock::now();
  Diagram<T> D = setup<T>(n, L, R, eps, beta);
  Stats st;
  int vanishing = 0; T hused = T(0); int shifted = 0;
  if (autoshift && mode != 't') {
    T scale = T(0); for (auto &e : eps) scale += tabs(e);
    T tol = T(1000) * tmach<T>() * scale, mn;
    vanishing = scan_denominators<T>(D, tol, mn);
    if (vanishing > 0) {                       // lift the degeneracy: eps_e -> eps_e + h*w_e, w generic
      hused = default_shift<T>();
      for (int attempt = 0; attempt < 6; attempt++) {
        std::vector<T> e2 = eps;
        for (int j = 0; j < 2 * n; j++) e2[j] += hused * (T(1) + T(0.5) * T((j * 37 + attempt * 11) % 17) / T(17));
        D = setup<T>(n, L, R, e2, beta);
        T mn2; if (scan_denominators<T>(D, tol, mn2) == 0) { shifted = 1; break; }
      }
    }
  }
  if (mode == 't') {
    Key eth0{}; for (int j = 0; j < D.m; j++) eth0[j] = 1LL << j;
    std::vector<std::pair<Key, int>> rows{{eth0, 1}};
    std::vector<Term> terms; std::vector<uint32_t> pathSets, stack;
    rec_terms(D, st, 1, 1u, D.bitd[1], D.bpos[1], rows, stack, terms, pathSets);
    auto t1 = std::chrono::high_resolution_clock::now();
    printf("terms=%zu paths=%lld time_us=%.1f\n", terms.size(), st.paths,
           std::chrono::duration<double, std::micro>(t1 - t0).count());
    return;
  }
  T val = (mode == 'r') ? run_recursive<T>(D, st) : run_subsets<T>(D, st);
  auto t1 = std::chrono::high_resolution_clock::now();
  double us = std::chrono::duration<double, std::micro>(t1 - t0).count();
  printf("value=%s time_us=%.1f paths=%lld states=%lld rows_total=%lld max_rows=%lld gen=%lld max_layer_rows=%lld vanishing=%d shifted=%d h=%s\n",
         tstr<T>(val).c_str(), us, st.paths, st.states, st.rows_total, st.max_rows, st.gen, st.max_layer_rows,
         vanishing, shifted, tstr<T>(hused).c_str());
}

int main() {
  char mode, prec; std::string bs; int n;
  std::cin >> mode >> prec >> bs >> n;
  std::vector<int> L(n), R(n); std::vector<std::string> es(2 * n);
  for (auto &x : L) std::cin >> x; for (auto &x : R) std::cin >> x; for (auto &x : es) std::cin >> x;
  std::string opt; bool autoshift = (std::cin >> opt) && opt == "auto";   // optional: detect d(S)=0 and shift
  if (prec == 'd') solve<double>(mode, n, L, R, es, bs, autoshift);
  else if (prec == 'l') solve<long double>(mode, n, L, R, es, bs, autoshift);
  else solve<__float128>(mode, n, L, R, es, bs, autoshift);
  return 0;
}
