// Independent W1 cumulant expansion for A4.8. It is loaded by
// freeze_a4_w1.py and has no dependencies on AMPS, RC, or the event engine.
#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <vector>

namespace {
constexpr unsigned Nodes = 17;
constexpr unsigned Omega = Nodes;
constexpr unsigned Dimension = Nodes + 1;
constexpr unsigned MaxRank = 4;
constexpr unsigned MaxOrder = 3;
using Indices = std::array<unsigned, MaxRank>;
using Slot = std::uint32_t;
constexpr Slot Missing = std::numeric_limits<Slot>::max();

// The jump is X -> X + eps v. X=(rho_0,...,rho_16,omega), eps=1/N,
// v=e_(j+direction)-e_j-direction*e_omega. Its physical rate is
// eps^-1 * rho_j omega a_tot h kappa_[j,direction] (s^-1).
// The caller has scaled the rate factors by the initial one-particle
// holding time; the solver integrates in those dimensionless time units.
struct Reaction {
  unsigned source, destination;
  int direction;
  double rate;

  int increment(unsigned coordinate) const {
    if (coordinate == source) return -1;
    if (coordinate == destination) return 1;
    return coordinate == Omega ? -direction : 0;
  }
};

struct Term {
  Slot a, b;
  double coefficient;
};

unsigned IndexKey(const Indices& coordinates, unsigned rank) {
  unsigned key = 0;
  for (unsigned i = 0; i < rank; ++i) key = key * Dimension + coordinates[i];
  return key;
}

Indices Sorted(Indices coordinates, unsigned rank) {
  for (unsigned i = 1; i < rank; ++i) {
    for (unsigned j = i; j > 0 && coordinates[j] < coordinates[j - 1]; --j)
      std::swap(coordinates[j], coordinates[j - 1]);
  }
  return coordinates;
}

// Each symmetric tensor K_r is indexed by a sorted tuple. Store the
// coefficient of eps^p for r-1 <= p <= 3, using K_r=O(eps^(r-1)).
// Thus all K_5 terms for these outputs and orders vanish by power counting.
// K_1 is the mean and K_2 is the population covariance, so the coefficients
// reported by the driver are m_0..m_3 and Sigma_1..Sigma_3 for the omega row.
class Hierarchy {
 public:
  Hierarchy(const double* plus, const double* minus) {
    for (unsigned node = 1; node + 1 < Nodes; ++node) {
      reactions_.push_back({node, node + 1, 1, plus[node]});
      reactions_.push_back({node, node - 1, -1, minus[node]});
    }
    unsigned size = 1;
    for (unsigned rank = 1; rank <= MaxRank; ++rank) {
      size *= Dimension;
      lookup_[rank].assign(size * (MaxOrder + 1), Missing);
      enumerate({}, rank, 0, 0, false);
    }
    for (unsigned rank = 1; rank <= MaxRank; ++rank)
      enumerate({}, rank, 0, 0, true);
  }

  Slot size() const { return static_cast<Slot>(terms_.size()); }

  Slot slot(unsigned rank, const Indices& indices, unsigned order) const {
    if (rank > MaxRank || order < rank - 1 || order > MaxOrder) return Missing;
    return lookup_[rank][IndexKey(Sorted(indices, rank), rank) * (MaxOrder + 1) + order];
  }

  void initial(double* y) const {
    std::fill(y, y + size(), 0.);
    y[slot(1, {{8}}, 0)] = 1.;
    y[slot(1, {{Omega}}, 0)] = 4.;
  }

  void derivative(const double* y, double* out) const {
    for (Slot i = 0; i < size(); ++i) {
      double sum = 0.;
      for (const auto& term : terms_[i]) {
        sum += term.coefficient * y[term.a] * (term.b == Missing ? 1. : y[term.b]);
      }
      out[i] = sum;
    }
  }

 private:
  std::array<std::vector<Slot>, MaxRank + 1> lookup_;
  std::vector<std::vector<Term>> terms_;
  std::vector<Reaction> reactions_;

  void enumerate(Indices indices, unsigned rank, unsigned next, unsigned first,
                 bool fillTerms) {
    if (next != rank) {
      for (unsigned i = first; i < Dimension; ++i) {
        indices[next] = i;
        enumerate(indices, rank, next + 1, i, fillTerms);
      }
      return;
    }
    for (unsigned order = rank - 1; order <= MaxOrder; ++order) {
      if (fillTerms) {
        terms_[slot(rank, indices, order)] = differentiate(indices, rank, order);
      } else {
        lookup_[rank][IndexKey(indices, rank) * (MaxOrder + 1) + order] = size();
        terms_.emplace_back();
      }
    }
  }

  std::vector<Term> differentiate(const Indices& indices, unsigned rank,
                                  unsigned order) const {
    // For G(p,t)=log E exp(p.X), applying the jump generator gives
    //
    // d_t G = sum_a k_a (exp(eps p.v_a)-1)/eps
    //            * [ d_(omega,j) G + (d_omega G)(d_j G) ].
    //
    // A nonempty set S of index positions differentiates the jump
    // exponential, contributing eps^(|S|-1) product_{i in S} v_i.
    // Remaining positions differentiate the joint cumulant or are split
    // between the two factors. Subsets are of positions (not distinct
    // coordinates), which supplies the multiplicity of repeated entries.
    std::vector<Term> terms;
    const unsigned all = (1u << rank) - 1;
    for (const auto& reaction : reactions_) {
      unsigned active = 0;
      for (unsigned i = 0; i < rank; ++i) {
        if (reaction.increment(indices[i])) active |= 1u << i;
      }
      for (unsigned S = active; S; S = (S - 1) & active) {
        unsigned jumpDegree = 0;
        double factor = reaction.rate;
        for (unsigned i = 0; i < rank; ++i) {
          if ((S >> i) & 1) {
            ++jumpDegree;
            factor *= reaction.increment(indices[i]);
          }
        }
        if (jumpDegree - 1 > order) continue;
        const unsigned coefficientOrder = order - (jumpDegree - 1);
        const unsigned rest = all ^ S;
        const unsigned jointRank = rank - jumpDegree + 2;
        if (jointRank <= MaxRank && coefficientOrder >= jointRank - 1) {
          Indices combined{{Omega, reaction.source}};
          unsigned count = 2;
          for (unsigned i = 0; i < rank; ++i)
            if ((rest >> i) & 1) combined[count++] = indices[i];
          const Slot joint = slot(jointRank, combined, coefficientOrder);
          terms.push_back({joint, Missing, factor});
        }
        for (unsigned T = rest;; T = (T - 1) & rest) {
          Indices first{{Omega}}, second{{reaction.source}};
          unsigned n1 = 1, n2 = 1;
          for (unsigned i = 0; i < rank; ++i) {
            if ((T >> i) & 1) first[n1++] = indices[i];
            else if ((rest >> i) & 1) second[n2++] = indices[i];
          }
          for (unsigned p1 = n1 - 1; p1 + n2 - 1 <= coefficientOrder; ++p1) {
            const Slot a = slot(n1, first, p1);
            const Slot b = slot(n2, second, coefficientOrder - p1);
            terms.push_back({std::min(a, b), std::max(a, b), factor});
          }
          if (!T) break;
        }
      }
    }
    // Coalesce identical monomials before integration. For example every
    // possible placement of one index on either side of a symmetric
    // product contributes to its unique coefficient.
    std::sort(terms.begin(), terms.end(), [](const Term& a, const Term& b) {
      return a.a == b.a ? a.b < b.b : a.a < b.a;
    });
    std::vector<Term> merged;
    for (const auto& term : terms) {
      if (!merged.empty() && term.a == merged.back().a && term.b == merged.back().b)
        merged.back().coefficient += term.coefficient;
      else
        merged.push_back(term);
    }
    return merged;
  }
};
} // namespace

// A thin ABI lets SciPy's independent high-order ODE integrator evaluate
// the exact polynomial hierarchy without interchanging full tensors.
extern "C" {
void* a4_w1_hierarchy_open(const double* plus, const double* minus) {
  return new Hierarchy(plus, minus);
}
void a4_w1_hierarchy_close(void* solver) { delete static_cast<Hierarchy*>(solver); }
std::uint32_t a4_w1_hierarchy_size(const void* solver) {
  return static_cast<const Hierarchy*>(solver)->size();
}
void a4_w1_hierarchy_initial(const void* solver, double* y) {
  static_cast<const Hierarchy*>(solver)->initial(y);
}
void a4_w1_hierarchy_derivative(const void* solver, const double* y, double* rhs) {
  static_cast<const Hierarchy*>(solver)->derivative(y, rhs);
}
std::uint32_t a4_w1_hierarchy_observable(const void* solver, unsigned rank, unsigned order) {
  return static_cast<const Hierarchy*>(solver)->slot(rank, {{Omega, Omega}}, order);
}
}
