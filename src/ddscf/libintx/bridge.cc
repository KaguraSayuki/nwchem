#include "libintx/ao/md/engine.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <memory>
#include <set>
#include <vector>

namespace {
// This prototype is linked to the standard LINUX64 integer-8 NWChem ABI.
using Int = std::int64_t;
using Basis = libintx::Basis<libintx::Gaussian>;
using Engine = libintx::md::IntegralEngine<4>;
struct Shell {
  int index = -1;
  int L = 0;
  int primitives = 0;
  Int first = 0;
  int size() const { return 2*L + 1; }
  int component(int cart) const {
    // Real solid harmonics in m = -1, 0, 1 order are y, z, x.
    constexpr int xyz[] = {2, 0, 1};
    return L == 0 ? 0 : xyz[cart];
  }
};
std::shared_ptr<Basis> basis;
std::unique_ptr<Engine> engine;
std::vector<Shell> shells;
std::array<Int,2> quartets{};
std::set<std::array<int,4>> verified;
bool verify;

template<typename F> void checked(F function) {
  try {
    function();
  } catch (const std::exception& e) {
    std::fprintf(stderr, "NWChem LibintX: %s\n", e.what());
    std::abort();
  }
}
}
using Reference = void (*)(const Int*, const Int*, const Int*,
                              const Int*, const Int*, const Int*, double*);

extern "C" void lx_create_(const Int& count, const Int& check) {
  checked([&] {
    basis = std::make_shared<Basis>();
    shells.assign(count+1, Shell{});
    quartets = {};
    verify = check != 0;
    verified.clear();
  });
}
extern "C" void lx_shell_(const Int& id, const Int& first, const Int& L,
                          const Int& n, const double* r,
                          const double* exponents, const double* coefficients) {
  checked([&] {
    if (n > libintx::KMAX) return;
    std::vector<libintx::Gaussian::Primitive> primitives;
    for (int i = 0; i < n; ++i) primitives.push_back({exponents[i], coefficients[i]});
    shells.at(id) = {static_cast<int>(basis->size()), int(L), int(n), first};
    basis->push_back(libintx::Gaussian(int(L), {r[0], r[1], r[2]}, primitives));
  });
}
extern "C" void lx_ready_() {
  checked([] { if (!basis->empty()) engine = std::make_unique<Engine>(basis); });
}
extern "C" void lx_finish_(Int counts[2]) {
  std::copy(quartets.begin(), quartets.end(), counts);
  engine.reset();
  basis.reset();
  shells.clear();
}

// Move the quartets we can evaluate into a prefix, preserving each
// quartet's symmetry factor. The remaining suffix uses the original engine.
extern "C" void lx_partition_(const Int& n, Int* a, Int* b, Int* c, Int* d,
                              double* scale, const Int& capacity, Int& used) {
  used = 0;
  if (!basis) return;
  quartets[1] += n;
  Int left = capacity;
  for (Int q = 0; q < n; ++q) {
    int cells = 1;
    for (auto ids : {a,b,c,d}) {
      const auto& s = shells[ids[q]];
      if (s.index < 0) { cells = 0; break; }
      cells *= s.size();
    }
    if (!cells || cells > left) continue;
    left -= cells;
    for (auto ids : {a,b,c,d}) std::swap(ids[q], ids[used]);
    std::swap(scale[q], scale[used]);
    ++used;
  }
  quartets[0] += used;
}

extern "C" void lx_emit_(const Int& handle, const Int& n,
                         const Int* ia, const Int* ib, const Int* ic, const Int* id,
                         const double* scale, const double& tol, Int* la, Int* lb,
                         Int* lc, Int* ld, double* eri, Int& written, Reference reference) {
  checked([&] {
    written = 0;
    // A SIMD batch shares its ket and both bra angular momenta.
    using Key = std::array<Int,6>;
    std::map<Key,std::vector<Int>> groups;
    for (Int q = 0; q < n; ++q) {
      const auto &a = shells[ia[q]], &b = shells[ib[q]];
      groups[{ic[q], id[q], a.L, b.L, a.primitives, b.primitives}].push_back(q);
    }
    for (const auto& [key, indices] : groups) {
      const auto &c = shells[key[0]], &d = shells[key[1]];
      const auto lanes = indices.size();
      std::vector<libintx::Index2> bra;
      for (Int q : indices) bra.push_back({shells[ia[q]].index, shells[ib[q]].index});
      const auto& a0 = shells[ia[indices.front()]];
      const auto& b0 = shells[ib[indices.front()]];
      size_t rows = lanes*a0.size()*b0.size();
      size_t cols = c.size()*d.size();
      std::vector<double> block(rows*cols);
      engine->compute(libintx::Coulomb, bra, {{c.index,d.index}}, {},
                      block.data(), {rows,cols});
      for (size_t lane = 0; lane < lanes; ++lane) {
        Int q = indices[lane];
        const auto &a = shells[ia[q]], &b = shells[ib[q]];
        bool sample = verify && verified.insert({a.L,b.L,c.L,d.L}).second;
        std::array<double,81> ref;
        Int size = a.size()*b.size()*c.size()*d.size();
        if (sample) reference(&handle, ia+q, ib+q, ic+q, id+q, &size, ref.data());
        int native = 0;
        for (int i = 0; i < a.size(); ++i)
          for (int j = 0; j < b.size(); ++j)
            for (int k = 0; k < c.size(); ++k)
              for (int l = 0; l < d.size(); ++l, ++native) {
                int component = a.component(i) + a.size()*(b.component(j) +
                  b.size()*(c.component(k) + c.size()*d.component(l)));
                double value = block[lane + lanes*component];
                if (sample && !(std::abs(value-ref[native]) < 1e-9)) {
                  std::fprintf(stderr, "LibintX ERI check failed (%lld %lld %lld %lld) "
                               "component %d: %.14g vs %.14g\n",
                               (long long)ia[q], (long long)ib[q], (long long)ic[q],
                               (long long)id[q], native, value, ref[native]);
                  std::abort();
                }
                if (std::abs(value) < tol) continue;
                la[written] = a.first+i;
                lb[written] = b.first+j;
                lc[written] = c.first+k;
                ld[written] = d.first+l;
                eri[written++] = value*scale[q];
              }
      }
    }
  });
}
