#include "sep_finite_wave_jump.h"

#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstring>
#include <limits>
#include <utility>

namespace SEP {
namespace Validation {
namespace FiniteWaveEnergy {
namespace {

namespace RC = Transport::ResonantCollision;
using Transport::StatusCode;
constexpr long double SpeedOfLightMPerS = 299792458.0L;
constexpr long double Pi = 3.141592653589793238462643383279502884L;
constexpr long double Binary64Epsilon = std::numeric_limits<double>::epsilon();
constexpr long double WorkEpsilon = std::numeric_limits<long double>::epsilon();
constexpr long double NoDeadline = std::numeric_limits<long double>::infinity();

JumpStatus Result(JumpCode code, const std::string& message) {
  JumpStatus result;
  result.code = code;
  result.message = message;
  return result;
}

JumpStatus FromTransport(const Transport::Status& status) {
  return Result(status.code == StatusCode::UnresolvedCoefficient
                    ? JumpCode::Unresolved : JumpCode::InvalidInput,
                status.message);
}

bool Positive(long double value) {
  return value > 0 && std::isfinite(value);
}

bool Nonnegative(long double value) {
  return value >= 0 && std::isfinite(value);
}

bool PhysicalPitch(double pitch) {
  return pitch >= -1 && pitch <= 1 && std::isfinite(pitch);
}

// Error-free expansions used only by the shared-wave path. Grow keeps the
// exact value as increasing-magnitude components: at each addition
// x+y=sum+tail in real arithmetic. The highest nonzero term fixes the sign.
// These operations require round-to-nearest and gradual underflow.
struct Expansion {
  std::array<long double, 12> terms{};
  std::size_t size = 0;

  static void TwoSum(long double x, long double y, long double& sum, long double& tail) {
    sum = x + y;
    const long double yRound = sum - x;
    tail = (x - (sum - yRound)) + (y - yRound);
  }

  bool Grow(long double term) {
    if (!std::isfinite(term) || size == terms.size()) return false;
    std::size_t used = 0;
    for (std::size_t i = 0; i < size; ++i) {
      long double sum, tail;
      TwoSum(term, terms[i], sum, tail);
      if (!std::isfinite(sum) || !std::isfinite(tail)) return false;
      if (tail != 0) terms[used++] = tail;
      term = sum;
    }
    if (term != 0) terms[used++] = term;
    size = used;
    return true;
  }

  bool Product(long double x, long double y) {
    if (x == 0 || y == 0) return true;
    const long double rounded = x * y;
    // The fused residual is exact when the product and its last possible
    // nonzero bit are in range. Reject arithmetic outside that proof.
    const long double safeMinimum = std::ldexp(std::numeric_limits<long double>::min(),
                                               std::numeric_limits<long double>::digits);
    return std::fabs(rounded) >= safeMinimum && std::isfinite(rounded) &&
        Grow(std::fma(x, y, -rounded)) && Grow(rounded);
  }

  long double High() const { return size ? terms[size - 1] : 0; }
};

bool AddBudget(const SharedBinBudget& budget, Expansion& value) {
  return Nonnegative(budget.errorJ) && value.Grow(budget.loJ) && value.Grow(budget.hiJ);
}

long double UpwardSum(long double a, long double b) {
  long double sum, tail;
  Expansion::TwoSum(a, b, sum, tail);
  return tail > 0 ? std::nextafter(sum, NoDeadline) : sum;
}

bool CompressBudget(const Expansion& value, long double originalError, SharedBinBudget& budget) {
  if (!value.size) {
    budget = SharedBinBudget(0, 0, originalError);
    return true;
  }
  // Sweep large to small, then small to large to make the retained leading
  // two terms non-overlapping. An exactly representable pair retains e_B=0.
  std::array<long double, 12> parts{};
  std::size_t bottom = value.size;
  long double q = value.High();
  for (std::size_t i = value.size - 1; i-- > 0;) {
    long double sum, tail;
    Expansion::TwoSum(q, value.terms[i], sum, tail);
    if (tail != 0) parts[--bottom] = sum;
    q = tail != 0 ? tail : sum;
  }
  parts[--bottom] = q;
  std::size_t used = 0;
  for (std::size_t i = bottom + 1; i < value.size; ++i) {
    long double sum, tail;
    Expansion::TwoSum(parts[i], q, sum, tail);
    if (tail != 0) parts[used++] = tail;
    q = sum;
  }
  long double error = originalError;
  for (std::size_t i = 0; i + 1 < used; ++i) error = UpwardSum(error, std::fabs(parts[i]));
  budget = SharedBinBudget(q, used ? parts[used - 1] : 0, error);
  return std::isfinite(q) && Nonnegative(error);
}

bool EvenDouble(double value) {
  std::uint64_t bits = 0;
  static_assert(sizeof(bits) == sizeof(value), "binary64 required");
  std::memcpy(&bits, &value, sizeof(value));
  return (bits & 1) == 0;
}

std::uint64_t OrderedDouble(double value) {
  constexpr std::uint64_t sign = UINT64_C(1) << 63;
  std::uint64_t bits = 0;
  std::memcpy(&bits, &value, sizeof(value));
  return bits & sign ? ~bits : bits ^ sign;
}

double FromOrderedDouble(std::uint64_t ordered) {
  constexpr std::uint64_t sign = UINT64_C(1) << 63;
  const auto bits = ordered & sign ? ordered ^ sign : ~ordered;
  double value;
  std::memcpy(&value, &bits, sizeof(value));
  return value;
}

bool PrecisionSupported() {
#ifdef __FAST_MATH__
  // Reassociation can remove the TwoSum residual or change comparisons
  // against a midpoint. The opt-in shared budget cannot certify that build.
  return false;
#else
  return std::numeric_limits<double>::is_iec559 &&
      std::numeric_limits<double>::digits == 53 &&
      std::numeric_limits<long double>::radix == 2 &&
      std::numeric_limits<long double>::digits > 53 &&
      std::numeric_limits<long double>::min_exponent < -1075 &&
      std::fegetround() == FE_TONEAREST;
#endif
}

// Correct an intermediate long-double approximation by comparing to the
// exact neighboring midpoints. In the rare cancellation case, e.g. a
// signed pitch that is very close to zero, bisect representable binary64
// values using the same exact comparator. compare(x) returns sign(true-x).
template<class Compare>
bool RoundBinary64(long double approximation, double minimum, double maximum,
                   Compare compare, double& rounded) {
  const double candidate = static_cast<double>(approximation);
  if (!std::isfinite(candidate)) return false;
  constexpr double Inf = std::numeric_limits<double>::infinity();
  const auto midpoint = [](double left, double right) {
    return static_cast<long double>(left) / 2 + static_cast<long double>(right) / 2;
  };
  bool needsSearch = false;
  for (int direction : {-1, 1}) {
    const double adjacent = std::nextafter(candidate, direction < 0 ? -Inf : Inf);
    if (!std::isfinite(adjacent)) continue;
    long double sign = 0;
    if (!compare(midpoint(candidate, adjacent), sign)) return false;
    if (direction * sign > 0 || (sign == 0 && !EvenDouble(candidate))) {
      const auto outer = std::nextafter(adjacent, direction < 0 ? -Inf : Inf);
      if (sign != 0 && std::isfinite(outer)) {
        if (!compare(midpoint(adjacent, outer), sign)) return false;
        needsSearch = direction * sign > 0 || (sign == 0 && !EvenDouble(adjacent));
      }
      if (!needsSearch) {
        rounded = adjacent;
        return true;
      }
      break;
    }
  }
  if (!needsSearch) {
    rounded = candidate;
    return true;
  }
  long double lowerSide, upperSide;
  if (!compare(minimum, lowerSide) || !compare(maximum, upperSide) || lowerSide < 0 || upperSide > 0) {
    return false;
  }
  auto lower = OrderedDouble(minimum), upper = OrderedDouble(maximum);
  while (upper - lower > 1) {
    const auto middle = lower + (upper - lower) / 2;
    const auto value = FromOrderedDouble(middle);
    long double side;
    if (!compare(value, side)) return false;
    if (side == 0) {
      rounded = value;
      return true;
    }
    if (side > 0) lower = middle;
    else upper = middle;
  }
  const double left = FromOrderedDouble(lower), right = FromOrderedDouble(upper);
  long double side;
  if (!compare(midpoint(left, right), side)) return false;
  rounded = side > 0 || (side == 0 && !EvenDouble(left)) ? right : left;
  return true;
}

bool TransferExpansion(double after, double before, long double slope, Expansion& value) {
  long double distance, low;
  Expansion::TwoSum(after, -static_cast<long double>(before), distance, low);
  return value.Product(slope, low) && value.Product(slope, distance);
}

// A certified nearest-even pitch represents roots within its binary64
// rounding cell. Even at a binade boundary, the larger adjacent gap gives
// |B_true - |a| d_stored| <= |a| max(gap_left,gap_right)/2 [J].
// Check that inequality in expansion arithmetic before turning any
// discrepancy into an allowance for removing a bin's remaining energy.
bool SharedDepletionRoundoff(const Expansion& residual, double storedPitch,
                             long double slopeJ, long double budgetErrorJ,
                             long double& boundJ, long double& capJ) {
  const long double gapLeft = static_cast<long double>(storedPitch) -
      std::nextafter(storedPitch, -std::numeric_limits<double>::infinity());
  const long double gapRight = std::nextafter(storedPitch, std::numeric_limits<double>::infinity()) -
      static_cast<long double>(storedPitch);
  const long double halfGap = std::max(gapLeft, gapRight) / 2;
  const auto slope = std::fabs(slopeJ);
  Expansion cap;
  if (!cap.Product(slope, halfGap)) return false;
  const long double direction = residual.High() < 0 ? -1 : 1;
  Expansion excess;
  if (!excess.Grow(budgetErrorJ)) return false;
  boundJ = budgetErrorJ;
  for (std::size_t i = 0; i < residual.size; ++i) {
    const long double term = direction * residual.terms[i];
    if (!excess.Grow(term)) return false;
    boundJ = UpwardSum(boundJ, term);
  }
  capJ = 0;
  for (std::size_t i = 0; i < cap.size; ++i) {
    if (!excess.Grow(-cap.terms[i])) return false;
    capJ = UpwardSum(capJ, cap.terms[i]);
  }
  if (excess.High() > 0 || !Nonnegative(boundJ) || !Nonnegative(capJ)) return false;
  // Both directed sums bound the certified discrepancy. Intersect them
  // so representation of the bound itself cannot exceed the rounding cap.
  boundJ = std::min(boundJ, capJ);
  return true;
}

// This helper runs after the platform check at the A4 entry point. The
// intermediate hi+lo is only a guess, never the published energy if the
// expansion's exact sign relative to a binary64 midpoint disagrees.
JumpStatus ProjectBudget(const SharedBinBudget& budget, double& magneticJ) {
  Expansion value;
  if (!AddBudget(budget, value) || value.High() < 0) {
    return Result(JumpCode::InvalidInput, "invalid shared magnetic budget");
  }
  if (budget.loJ == 0) {
    if (budget.hiJ > std::numeric_limits<double>::max()) {
      return Result(JumpCode::Unresolved, "shared magnetic budget overflows binary64 storage");
    }
    magneticJ = static_cast<double>(budget.hiJ);
  } else {
    const auto compare = [&](long double test, long double& sign) {
      auto difference = value;
      if (!difference.Grow(-test)) return false;
      sign = difference.High();
      return true;
    };
    long double over = 0;
    if (!compare(std::numeric_limits<double>::max(), over) || over > 0 ||
        !RoundBinary64(budget.hiJ + budget.loJ, 0, std::numeric_limits<double>::max(), compare, magneticJ)) {
      return Result(JumpCode::Unresolved, "shared magnetic budget overflows binary64 storage");
    }
  }
  if (value.High() > 0 && magneticJ == 0) {
    return Result(JumpCode::Unresolved, "positive shared magnetic budget underflows binary64 storage");
  }
  magneticJ = magneticJ == 0 ? 0.0 : magneticJ;
  return JumpStatus();
}

bool Inside(const OneBinContext& context, double pitch) {
  return pitch >= context.lowerWavePitch && pitch <= context.upperWavePitch;
}

long double AnchoredMagneticEnergy(const OneBinContext& context,
                                   const OneBinState& state, double wavePitch) {
  // Frozen-orbit invariant W+a zeta=constant. Evaluate it from its original
  // anchor to avoid a sum of rounded binary64 wave increments. Only the
  // proposed storage value is cast to binary64.
  return std::fma(-context.constraintJ,
                  static_cast<long double>(wavePitch) - state.anchorWavePitch,
                  state.anchorMagneticJ);
}

JumpStatus CheckState(const OneBinContext& context, const OneBinState& state,
                      long double* exactMagneticJ) {
  if (!context.ready || !Positive(std::fabs(context.constraintJ)) ||
      !Positive(context.normalization) || !PhysicalPitch(state.wavePitch) ||
      !PhysicalPitch(state.anchorWavePitch) || !Inside(context, state.wavePitch) ||
      state.wavePitch == 0 || !Nonnegative(state.magneticEnergyJ) ||
      !Nonnegative(state.anchorMagneticJ)) {
    return Result(JumpCode::InvalidInput,
                  "one-bin state is outside its prepared support or energy domain");
  }
  *exactMagneticJ = AnchoredMagneticEnergy(context, state, state.wavePitch);
  if (!Nonnegative(*exactMagneticJ) ||
      *exactMagneticJ > std::numeric_limits<double>::max() ||
      static_cast<double>(*exactMagneticJ) != state.magneticEnergyJ) {
    return Result(JumpCode::InvalidInput,
                  "stored magnetic bin disagrees with the frozen affine orbit");
  }
  if (*exactMagneticJ > 0 && state.magneticEnergyJ == 0) {
    return Result(JumpCode::Unresolved,
                  "nonzero orbit magnetic energy underflows binary64 storage");
  }
  if (state.magneticEnergyJ == 0 ||
      (context.lowerStops && state.wavePitch == context.lowerWavePitch) ||
      (context.upperStops && state.wavePitch == context.upperWavePitch)) {
    return Result(JumpCode::Absorbing, "stopped or depleted one-bin state");
  }
  if (state.wavePitch == context.lowerWavePitch ||
      state.wavePitch == context.upperWavePitch) {
    return Result(JumpCode::Unresolved,
                  "transmission at this physical support edge requires the interface model");
  }
  return JumpStatus();
}

JumpStatus ComputeCoefficients(const OneBinContext& context,
                                const OneBinState& state,
                                OneBinCoefficients* output) {
  const auto& orbit = context.orbit;
  const long double pitch = state.wavePitch;
  const long double gamma = orbit.waveGamma;
  const long double p = orbit.momentumInWaveFrameKgMPerS;
  const long double up = static_cast<long double>(orbit.waveSpeedMPerS) * p;
  const long double c = SpeedOfLightMPerS;
  const long double jacobianFactor = gamma * gamma * p / (c * c);
  const long double pitchAbs = std::fabs(pitch);
  // J=Gamma E p'/c², E=Gamma(E'+u p' zeta). The adopted real-wave QLT
  // normalization yields J d=A0 f, f=(1-zeta²)/|zeta|. Use the exact
  // derivative f'=-sgn(zeta)(1+zeta²)/zeta² on either open pitch sign.
  const long double f = (1 - pitch) * (1 + pitch) / pitchAbs;
  const long double fPrime =
      -std::copysign(1.0L, pitch) * (1 + pitch * pitch) / (pitchAbs * pitchAbs);
  OneBinCoefficients result;
  result.jacobian = jacobianFactor * (orbit.energyInWaveFrameJ + up * pitch);
  result.jacobianPrime = jacobianFactor * up;
  if (!Positive(result.jacobian) || !std::isfinite(result.jacobianPrime)) {
    return Result(JumpCode::Unresolved, "wave-frame phase measure is not representable");
  }
  result.d = context.normalization * f / result.jacobian;
  result.dPrime = (context.normalization * fPrime -
                   result.d * result.jacobianPrime) / result.jacobian;
  result.diffusion = state.magneticEnergyJ * result.d;
  // b=(J^-1) partial_zeta|W(J W d). Cancelling the two J' terms gives
  // W A0 f'/J directly and avoids differentiating the finite-energy
  // constraint. Only the explicit FWE07 control adds the spurious -a d.
  result.drift = state.magneticEnergyJ * context.normalization *
      fPrime / result.jacobian;
  if (context.settings.wrongDriftControl) {
    result.drift -= context.constraintJ * result.d;
  }
  if (!Positive(result.d) || !Positive(result.diffusion) ||
      !std::isfinite(result.dPrime) || !std::isfinite(result.drift)) {
    return Result(JumpCode::Unresolved,
                  "nonzero one-bin diffusion or its analytic derivative is unresolved");
  }
  *output = result;
  return JumpStatus();
}

struct TargetGeometry {
  double pitch = 0;
  long double distance = 0;
  long double depletionPitch = 0;
  long double depletionRoundoffBoundJ = 0;
  double sharedMagneticJ = 0;
  SharedBinBudget sharedBudget;
  bool useSharedBudget = false;
  bool depletion = false;
};

JumpStatus ChooseTarget(const OneBinContext& context, const OneBinState& state,
                        long double exactMagneticJ, long double h, bool plus,
                        TargetGeometry* output) {
  const double end = plus ? context.upperWavePitch : context.lowerWavePitch;
  const long double current = state.wavePitch;
  const long double available = std::fabs(static_cast<long double>(end) - current);
  const long double distance = std::min(available, h);
  const long double nominal = plus ? current + distance : current - distance;
  TargetGeometry target;
  const bool drains = (context.constraintJ > 0) == plus;
  // Tighten a draining target to the exact affine depletion point,
  // zeta_dep=zeta+W/a. The verified affine value differs from binary64 W
  // by only its storage rounding, audited independently below. In the
  // special W_anchor=0 case its declared pitch is the exact root.
  const long double root = state.anchorMagneticJ == 0
      ? state.anchorWavePitch : current + exactMagneticJ / context.constraintJ;
  const long double toRoot = std::fabs(root - current);
  if (drains && std::isfinite(root) && toRoot <= distance) {
    target.depletion = true;
    target.depletionPitch = root;
    target.pitch = static_cast<double>(root);
  } else {
    target.pitch = distance == available ? end : static_cast<double>(nominal);
  }
  target.distance = plus ? target.pitch - current : current - target.pitch;
  if (!Inside(context, target.pitch) || !Positive(target.distance)) {
    return Result(JumpCode::Unresolved,
                  "prospective one-bin target is outside floating-point pitch resolution");
  }
  *output = target;
  return JumpStatus();
}

// Decide the unrounded depletion/event ordering in energy space:
// R = B - |a| d. (B,error) represents [(B-error),(B+error)] in magnetic J.
// For root placement, compare each interval endpoint to the energy of the
// neighboring binary64 pitch midpoints. These exact comparisons enclose
// the rounded root without needing a rounded division followed by a cast.
JumpStatus ChooseSharedTarget(const OneBinContext& context, const OneBinState& state,
                              const SharedBinBudget& budget, long double h, bool plus,
                              TargetGeometry& output) {
  // Positivity can reject this trial and retry with h/2. A depletion
  // decision and its receipts are valid for this trial geometry only.
  TargetGeometry target;
  target.useSharedBudget = true;
  const double end = plus ? context.upperWavePitch : context.lowerWavePitch;
  const long double current = state.wavePitch;
  const long double direction = plus ? 1 : -1;
  long double available, availableTail;
  Expansion::TwoSum(direction * end, -direction * current, available, availableTail);
  const bool reachesBoundary = h > available || (h == available && availableTail <= 0);
  const long double distance = reachesBoundary ? available : h;
  const long double slope = std::fabs(context.constraintJ);
  const bool drains = (context.constraintJ > 0) == plus;
  const auto unresolved = Result(JumpCode::Unresolved, "shared magnetic target is outside its precision domain");
  if (reachesBoundary) {
    target.pitch = end;
  } else {
    // The proposed physical step remains h up to root ordering. Round the
    // exact nominal pitch once, including the normally zero TwoSum tail.
    long double nominal, tail;
    Expansion::TwoSum(current, direction * distance, nominal, tail);
    if (tail == 0) {
      target.pitch = static_cast<double>(nominal);
    } else {
      const auto compare = [&](long double midpoint, long double& sign) {
        Expansion difference;
        if (!difference.Grow(tail) || !difference.Grow(nominal) || !difference.Grow(-midpoint)) return false;
        sign = difference.High();
        return true;
      };
      if (!RoundBinary64(nominal, -1, 1, compare, target.pitch)) return unresolved;
    }
  }
  if (drains) {
    Expansion residual;
    if (!AddBudget(budget, residual) ||
        !(reachesBoundary
              ? TransferExpansion(end, state.wavePitch, -direction * slope, residual)
              : residual.Product(-slope, distance))) return unresolved;
    auto low = residual;
    auto high = residual;
    if (!low.Grow(-budget.errorJ) || !high.Grow(budget.errorJ)) return unresolved;
    if (budget.errorJ == 0 && residual.High() == 0) {
      target.depletion = true;
    } else if (high.High() < 0) {
      target.depletion = true;
      double pitches[2]{};
      for (unsigned i = 0; i < 2; ++i) {
        const long double signedError = i == 0 ? -budget.errorJ : budget.errorJ;
        Expansion endpoint;
        if (!AddBudget(budget, endpoint) || !endpoint.Grow(signedError) || endpoint.High() <= 0) {
          return unresolved;
        }
        const long double approximatePitch = current + direction *
            ((budget.hiJ + budget.loJ) + signedError) / slope;
        const auto compare = [&](long double midpoint, long double& sign) {
          auto difference = endpoint;
          long double dHigh, dLow;
          Expansion::TwoSum(midpoint, -current, dHigh, dLow);
          if (!difference.Product(-direction * slope, dLow) ||
              !difference.Product(-direction * slope, dHigh)) return false;
          sign = direction * difference.High();
          return true;
        };
        if (!RoundBinary64(approximatePitch, -1, 1, compare, pitches[i])) return unresolved;
      }
      if (pitches[0] != pitches[1]) {
        return Result(JumpCode::Unresolved, "depletion root interval spans different stored pitches");
      }
      target.pitch = pitches[0];
    } else if (!(low.High() > 0)) {
      return Result(JumpCode::Unresolved, "shared magnetic root ordering is ambiguous");
    }
  }
  target.distance = direction * (static_cast<long double>(target.pitch) - current);
  if (!Inside(context, target.pitch) || !Positive(target.distance)) return unresolved;

  Expansion remainder;
  if (!AddBudget(budget, remainder) ||
      !TransferExpansion(target.pitch, state.wavePitch, -context.constraintJ, remainder)) {
    return unresolved;
  }
  if (target.depletion) {
    // For the rounded target z_s, max_{B_true}|B_true-a(z_s-z)| is the
    // center discrepancy plus e_B. This replaces (rather than duplicates)
    // A3's point-root term. Exact exhaustion resets the shared budget to 0.
    long double capJ = 0;
    if (!SharedDepletionRoundoff(remainder, target.pitch, slope, budget.errorJ,
                                 target.depletionRoundoffBoundJ, capJ)) {
      return Result(JumpCode::Unresolved, "shared depletion exceeds the binary64 pitch rounding cell");
    }
    output = target;
    return JumpStatus();
  }
  auto lower = remainder;
  if (!lower.Grow(-budget.errorJ) || lower.High() <= 0 ||
      !CompressBudget(remainder, budget.errorJ, target.sharedBudget)) return unresolved;
  const auto status = ProjectBudget(target.sharedBudget, target.sharedMagneticJ);
  if (status.ok()) output = target;
  return status;
}

bool SameNonzeroSign(long double actual, long double reference) {
  return std::isfinite(actual) && std::isfinite(reference) &&
      ((actual > 0 && reference > 0) || (actual < 0 && reference < 0));
}

JumpStatus StageTarget(const OneBinContext& context, const OneBinState& state,
                        const TargetGeometry& geometry, const RC::Particle& before,
                        OneBinTarget* output) {
  OneBinTarget target;
  target.before = before;
  target.depletion = geometry.depletion;
  target.state = state;
  target.state.wavePitch = geometry.pitch;
  // A depletion node is prospectively assigned exactly zero [J], with
  // its pitch rounded only once. An ordinary target retains the old affine
  // anchor. A positive state may not underflow to a depletion node.
  if (target.depletion) {
    target.state = MakeOneBinState(geometry.pitch, 0);
  } else if (geometry.useSharedBudget) {
    target.state = MakeOneBinState(geometry.pitch, geometry.sharedMagneticJ);
  } else {
    const long double exact = AnchoredMagneticEnergy(context, state, geometry.pitch);
    if (!Positive(exact) || exact > std::numeric_limits<double>::max()) {
      return Result(JumpCode::Unresolved,
                    "prospective bin energy is outside the positive representable domain");
    }
    target.state.magneticEnergyJ = static_cast<double>(exact);
    if (!Positive(target.state.magneticEnergyJ)) {
      return Result(JumpCode::Unresolved,
                    "prospective positive bin energy underflows binary64 storage");
    }
  }
  const auto encoded = RC::ToPlasmaFrame(context.orbit, geometry.pitch);
  if (!encoded.status.ok()) {
    return FromTransport(encoded.status);
  }
  target.after = encoded.particle;

  const long double c = SpeedOfLightMPerS;
  const long double weight = context.settings.particleWeight;
  const long double gamma = context.orbit.waveGamma;
  const long double p = context.orbit.momentumInWaveFrameKgMPerS;
  const long double u = context.orbit.waveSpeedMPerS;
  const long double deltaPitch = static_cast<long double>(geometry.pitch) -
      state.wavePitch;
  // An exact wave-frame elastic step has Delta K=u Delta p_parallel.
  // These ledgers are represented-particle quantities: weight enters once
  // and magnetic energy takes minus half the represented energy transfer.
  target.canonicalParallelMomentumChangeKgMPerS = weight * gamma * p * deltaPitch;
  target.canonicalEnergyChangeJ = u * target.canonicalParallelMomentumChangeKgMPerS;
  const long double canonicalMagnetic = -target.canonicalEnergyChangeJ / 2;
  target.exchange.branch = context.orbit.branch;
  target.exchange.helicity = context.settings.helicity;
  target.exchange.bin = context.settings.bin;
  if (std::fabs(target.canonicalEnergyChangeJ) > std::numeric_limits<double>::max()) {
    return Result(JumpCode::Unresolved, "canonical one-bin energy transfer overflows");
  }
  target.exchange.particleEnergyChangeJ =
      static_cast<double>(target.canonicalEnergyChangeJ);
  target.exchange.magneticEnergyChangeJ = static_cast<double>(canonicalMagnetic);

  // Recover particle kinetic-energy change from stored p_parallel and
  // p_perp via c Delta(p^2)/(sqrt(m²c²+p_after²)+sqrt(m²c²+p_before²)).
  // Factoring square differences avoids subtracting rest-energy-scale E.
  const long double beforeParallel = target.before.parallelMomentumKgMPerS;
  const long double afterParallel = target.after.parallelMomentumKgMPerS;
  const long double beforePerp = target.before.perpendicularMomentumKgMPerS;
  const long double afterPerp = target.after.perpendicularMomentumKgMPerS;
  const long double mc = target.before.massKg * c;
  const long double normBefore = std::hypot(mc, std::hypot(beforeParallel, beforePerp));
  const long double normAfter = std::hypot(mc, std::hypot(afterParallel, afterPerp));
  const long double denominator = normAfter + normBefore;
  const long double squares =
      (afterParallel - beforeParallel) * (afterParallel + beforeParallel) +
      (afterPerp - beforePerp) * (afterPerp + beforePerp);
  target.encodedEnergyChangeJ = (weight * c / denominator) * squares;
  target.encodedParallelMomentumChangeKgMPerS = weight * (afterParallel - beforeParallel);
  target.actualMagneticChangeJ =
      static_cast<long double>(target.state.magneticEnergyJ) - state.magneticEnergyJ;

  // A nonzero transfer must be independently visible, with its correct
  // sign, in stored particle momentum and on the particle exchange wire.
  // The magnetic energy audit below applies the same representability rule.
  if (!SameNonzeroSign(target.exchange.particleEnergyChangeJ,
                       target.canonicalEnergyChangeJ) ||
      !SameNonzeroSign(target.encodedEnergyChangeJ, target.canonicalEnergyChangeJ) ||
      !SameNonzeroSign(target.encodedParallelMomentumChangeKgMPerS,
                       target.canonicalParallelMomentumChangeKgMPerS)) {
    return Result(JumpCode::Unresolved,
                  "nonzero prospective transfer is erased or changes sign at storage precision");
  }

  // Bound encoded differences using the Lorentz-input operands. The parallel
  // boost adds two signed terms, so |p_parallel| alone misses cancellation.
  // 64 binary64 eps covers the two transforms, including the sqrt and
  // products, and the induced first-order square changes in both endpoints.
  // Long-double wire arithmetic has a separate allowance below.
  const long double boostedScale = gamma *
      (p + std::fabs(u) * context.orbit.energyInWaveFrameJ / (c * c));
  const long double parallelOperands =
      std::fabs(beforeParallel) + std::fabs(afterParallel) + boostedScale;
  const long double perpOperands =
      std::fabs(beforePerp) + std::fabs(afterPerp) + p;
  target.particleEnergyRoundoffBoundJ = 64 * Binary64Epsilon *
      (weight * c / denominator) *
      (parallelOperands * boostedScale + perpOperands * p);
  target.parallelMomentumRoundoffBoundKgMPerS =
      64 * Binary64Epsilon * weight * boostedScale;
  // Two binary64 magnetic stores, an affine evaluation and the subtraction
  // contribute in their own units. Depletion sets W=0 before selection; add
  // the measured allowed conversion of its exact root to the stored pitch.
  const long double exactDepletionError = target.depletion
      ? (geometry.useSharedBudget ? geometry.depletionRoundoffBoundJ :
          std::fabs((static_cast<long double>(geometry.pitch) -
                     geometry.depletionPitch) * context.constraintJ))
      : 0;
  target.sharedBudget = geometry.sharedBudget;
  target.depletionRoundoffBoundJ = exactDepletionError;
  target.magneticRoundoffBoundJ =
      2 * Binary64Epsilon * (state.magneticEnergyJ +
                             static_cast<long double>(target.state.magneticEnergyJ)) +
      8 * WorkEpsilon * (state.anchorMagneticJ +
                         std::fabs(context.constraintJ * deltaPitch) +
                         state.magneticEnergyJ) +
      exactDepletionError;
  const auto magneticAudit = AuditOneBinMagneticTransfer(
      state.magneticEnergyJ, target.state.magneticEnergyJ, target.canonicalEnergyChangeJ,
      target.exchange.magneticEnergyChangeJ, target.magneticRoundoffBoundJ);
  if (!magneticAudit.ok()) return magneticAudit;
  target.particleEnergyRoundoffJ =
      target.encodedEnergyChangeJ - target.canonicalEnergyChangeJ;
  target.particleMomentumRoundoffKgMPerS = target.encodedParallelMomentumChangeKgMPerS -
      target.canonicalParallelMomentumChangeKgMPerS;
  target.magneticRoundoffJ = target.actualMagneticChangeJ - canonicalMagnetic;
  target.totalEnergyResidualJ =
      target.encodedEnergyChangeJ + 2 * target.actualMagneticChangeJ;
  target.canonicalPseudomomentumResidualKgMPerS =
      target.encodedParallelMomentumChangeKgMPerS + 2 * target.actualMagneticChangeJ / u;
  target.totalEnergyRoundoffBoundJ = target.particleEnergyRoundoffBoundJ +
      2 * target.magneticRoundoffBoundJ +
      8 * WorkEpsilon * std::fabs(target.canonicalEnergyChangeJ);
  target.canonicalPseudomomentumRoundoffBoundKgMPerS =
      target.parallelMomentumRoundoffBoundKgMPerS +
      2 * target.magneticRoundoffBoundJ / std::fabs(u) +
      8 * WorkEpsilon * std::fabs(target.canonicalParallelMomentumChangeKgMPerS);
  if (!Positive(target.totalEnergyRoundoffBoundJ) ||
      !Positive(target.canonicalPseudomomentumRoundoffBoundKgMPerS) ||
      std::fabs(target.particleEnergyRoundoffJ) > target.particleEnergyRoundoffBoundJ ||
      std::fabs(target.particleMomentumRoundoffKgMPerS) > target.parallelMomentumRoundoffBoundKgMPerS ||
      std::fabs(target.totalEnergyResidualJ) > target.totalEnergyRoundoffBoundJ ||
      std::fabs(target.canonicalPseudomomentumResidualKgMPerS) >
          target.canonicalPseudomomentumRoundoffBoundKgMPerS) {
    return Result(JumpCode::Unresolved,
                  "stored one-bin transfer exceeds its operand-based precision bound");
  }
  *output = target;
  return JumpStatus();
}

bool ValidClock(const OneBinClock& clock) {
  if (!Nonnegative(clock.nowS) || !Nonnegative(clock.anchorTimeS) ||
      clock.anchorTimeS > clock.nowS || !Nonnegative(clock.ratePerS)) {
    return false;
  }
  if (!clock.armed) {
    return clock.anchorOpticalDepth == 0 && clock.ratePerS == 0 &&
        clock.deadlineS == NoDeadline;
  }
  if (!Positive(clock.anchorOpticalDepth)) {
    return false;
  }
  if (clock.ratePerS == 0) {
    return clock.deadlineS == NoDeadline;
  }
  // The stored deadline and anchor must describe the same piece of exact
  // integrated hazard. This also catches a corrupt restored checkpoint.
  return std::isfinite(clock.deadlineS) && clock.deadlineS > clock.nowS &&
      clock.deadlineS == clock.anchorTimeS + clock.anchorOpticalDepth / clock.ratePerS;
}

OneBinClock UnscheduledClock(long double nowS, long double opticalDepth) {
  OneBinClock clock;
  clock.nowS = nowS;
  clock.anchorTimeS = nowS;
  clock.anchorOpticalDepth = opticalDepth;
  clock.armed = opticalDepth > 0;
  return clock;
}

long double DrawDepth(Transport::KeyedRandomStream* random) {
  return -std::log(static_cast<long double>(random->UniformOpen01()));
}

// Integrate a piecewise constant hazard Q (s^-1) from its immutable
// time/depth anchor: t_event=t_anchor+tau_anchor/Q. Pause leaves the earned
// residual intact. Once a due event is selected, the caller classifies its
// prechecked destination so the new depth belongs only to a live state.
template <typename IsAbsorbing>
bool AdvanceClock(const JumpRates& rates, const OneBinClock& clock,
                  const Transport::KeyedRandomStream& random, long double cutoffS,
                  IsAbsorbing isAbsorbing, JumpStatus* status, OneBinClock* nextClock,
                  Transport::KeyedRandomStreamState* nextRandom, bool* plus) {
  if (status->code == JumpCode::Absorbing) {
    // Stimulation vanishes at W=0. An outer/snapshot cut may advance
    // time without drawing or consuming any remaining optical depth.
    const long double residual = ResidualOpticalDepth(clock);
    if (clock.armed && !Positive(residual)) {
      *status = Result(JumpCode::Unresolved,
                       "paused clock has an unrepresentable remaining optical depth");
    } else if (std::isfinite(cutoffS)) {
      *nextClock = UnscheduledClock(cutoffS, residual);
    }
    return false;
  }
  if (!status->ok() || cutoffS == clock.nowS) {
    return false;
  }
  const long double rate = rates.plusPerS + rates.minusPerS;
  if (!Positive(rate)) {
    *status = Result(JumpCode::Unresolved, "one-bin total event rate is unresolved");
    return false;
  }
  auto candidateRandom = random;
  OneBinClock candidateClock = clock;
  if (!clock.armed || clock.ratePerS != rate) {
    // At a real rate change, re-anchor exactly once from the old
    // integrated hazard. An unchanged rate keeps the existing deadline
    // so inserting cuts never changes the reported physical event time.
    const long double depth = clock.armed
        ? ResidualOpticalDepth(clock) : DrawDepth(&candidateRandom);
    const long double interval = depth / rate;
    const long double deadline = clock.nowS + interval;
    if (!Positive(depth) || !Positive(interval) || !std::isfinite(deadline) ||
        !(deadline > clock.nowS)) {
      *status = Result(JumpCode::Unresolved,
                       "one-bin collision deadline is outside time resolution");
      return false;
    }
    candidateClock = UnscheduledClock(clock.nowS, depth);
    candidateClock.ratePerS = rate;
    candidateClock.deadlineS = deadline;
  }
  if (cutoffS < candidateClock.deadlineS) {
    // Accept only elapsed plasma-frame time. The future event mark stays
    // unread and the original hazard integration anchor is preserved.
    candidateClock.nowS = cutoffS;
    *nextClock = candidateClock;
    *nextRandom = candidateRandom.SaveState();
    return false;
  }
  // Event mark is drawn only when the deadline has been reached. The
  // post-event optical depth belongs to the next constant-rate segment.
  *plus = candidateRandom.UniformOpen01() < rates.plusPerS / rate;
  *nextClock = UnscheduledClock(candidateClock.deadlineS,
      isAbsorbing(*plus) ? 0 : DrawDepth(&candidateRandom));
  *nextRandom = candidateRandom.SaveState();
  return true;
}

} // namespace

JumpStatus ProjectSharedBudget(const SharedBinBudget& budget, double* magneticJ) {
  if (!magneticJ || !PrecisionSupported()) {
    return Result(JumpCode::InvalidInput, "shared magnetic arithmetic requires nearest-even binary floating point");
  }
  double projected = 0;
  const auto status = ProjectBudget(budget, projected);
  if (status.ok()) *magneticJ = projected;
  return status;
}

JumpStatus ProjectSharedBudget(const SharedBinBudget& budget, double* magneticJ,
                               long double* discardJ) {
  if (!magneticJ || !discardJ) return Result(JumpCode::InvalidInput, "missing budget projection output");
  double projected = 0;
  const auto status = ProjectSharedBudget(budget, &projected);
  if (!status.ok()) return status;
  // Subtract the actual binary64 view from the exact expansion. Summing
  // hi+lo before subtracting would erase the tail that the ledger needs.
  Expansion residual;
  if (!AddBudget(budget, residual) || !residual.Grow(-static_cast<long double>(projected)))
    return Result(JumpCode::Unresolved, "budget projection discard is not representable");
  long double loss = 0;
  for (std::size_t i=0; i<residual.size; ++i) loss += residual.terms[i];
  *magneticJ = projected;
  *discardJ = loss;
  return status;
}

JumpStatus AuditSharedBudgetTransfer(const SharedBinBudget& before, const SharedBinBudget& after,
                                     double pitchBefore, double pitchAfter, long double slopeJ,
                                     bool depletion, long double depletionRoundoffJ,
                                     long double* magneticChangeJ) {
  if (!magneticChangeJ || !PhysicalPitch(pitchBefore) || !PhysicalPitch(pitchAfter) ||
      !Positive(std::fabs(slopeJ)) || !Nonnegative(depletionRoundoffJ)) {
    return Result(JumpCode::InvalidInput, "invalid authoritative magnetic transfer operands");
  }
  Expansion change;
  if (!AddBudget(after, change) || !AddBudget(SharedBinBudget(-before.hiJ, -before.loJ, before.errorJ), change)) {
    return Result(JumpCode::Unresolved, "authoritative magnetic difference is outside working precision");
  }
  // An ordinary update preserves inherited budget uncertainty and adds
  // only this storage tail. A depletion instead clears the budget exactly
  // and covers its admissible root interval through the one depletion term.
  long double allowed = depletionRoundoffJ;
  if (depletion) {
    if (after.hiJ != 0 || after.loJ != 0 || after.errorJ != 0) {
      return Result(JumpCode::InvalidInput, "depletion did not exactly reset the authoritative budget");
    }
  } else {
    if (after.errorJ < before.errorJ || depletionRoundoffJ != 0) {
      return Result(JumpCode::InvalidInput, "invalid error receipt for a non-depleting magnetic budget");
    }
    allowed = UpwardSum(after.errorJ, -before.errorJ);
  }
  auto discrepancy = change;
  if (!TransferExpansion(pitchAfter, pitchBefore, slopeJ, discrepancy)) {
    return Result(JumpCode::Unresolved, "authoritative magnetic discrepancy is outside working precision");
  }
  if (depletion) {
    long double requiredJ = 0, capJ = 0;
    if (!(slopeJ * (static_cast<long double>(pitchAfter) - pitchBefore) > 0) ||
        !SharedDepletionRoundoff(discrepancy, pitchAfter, slopeJ, before.errorJ, requiredJ, capJ) ||
        allowed > capJ) {
      return Result(JumpCode::Unresolved, "shared depletion exceeds the binary64 pitch rounding cell");
    }
  }
  const bool negative = discrepancy.High() < 0;
  const long double error = depletion ? before.errorJ : 0;
  if (!discrepancy.Grow(negative ? -error : error) ||
      !discrepancy.Grow(negative ? allowed : -allowed) ||
      (negative ? discrepancy.High() < 0 : discrepancy.High() > 0)) {
    return Result(JumpCode::Unresolved, "authoritative magnetic transfer exceeds its exact-expansion bound");
  }
  long double diagnostic = 0;
  for (std::size_t i = 0; i < change.size; ++i) diagnostic += change.terms[i];
  if (!std::isfinite(diagnostic)) {
    return Result(JumpCode::Unresolved, "authoritative magnetic diagnostic cannot be encoded");
  }
  *magneticChangeJ = diagnostic;
  return JumpStatus();
}

JumpStatus AuditOneBinMagneticTransfer(double beforeJ, double afterJ,
                                       long double representedEnergyChangeJ,
                                       double exchangeMagneticChangeJ,
                                       long double roundoffBoundJ) {
  // A shear Alfvén wave's total energy is 2 W. The canonical particle
  // increment already includes the statistical weight, so its one debit
  // is Delta W=-Delta K_rep/2. The exchange directly rounds that debit,
  // while actual storage uses the difference of two rounded bin energies.
  const long double expectedJ = -representedEnergyChangeJ / 2;
  const long double actualJ = static_cast<long double>(afterJ) - beforeJ;
  if (!Nonnegative(beforeJ) || !Nonnegative(afterJ) || !Nonnegative(roundoffBoundJ) ||
      !SameNonzeroSign(actualJ, expectedJ) || !SameNonzeroSign(exchangeMagneticChangeJ, expectedJ) ||
      std::fabs(expectedJ) > std::numeric_limits<double>::max() ||
      exchangeMagneticChangeJ != static_cast<double>(expectedJ) ||
      std::fabs(actualJ - expectedJ) > roundoffBoundJ) {
    return Result(JumpCode::Unresolved,
                  "prospective magnetic transfer does not store or encode the one-bin debit");
  }
  return JumpStatus();
}

PreparedOneBin PrepareOneBin(const RC::Spectrum& spectrum, RC::Branch branch,
                              const RC::Particle& orbitSource,
                              const OneBinOptions& options) {
  PreparedOneBin result;
  if (!Positive(options.particleWeight) || !Positive(options.maximumPitchStep) ||
      !PhysicalPitch(options.lowerWavePitch) || !PhysicalPitch(options.upperWavePitch) ||
      !(options.lowerWavePitch < options.upperWavePitch) ||
      (options.wrongDriftControl &&
       spectrum.domain.authority != RC::DomainAuthority::ValidationStudy)) {
    result.status = Result(JumpCode::InvalidInput,
                          "one-bin preparation requires explicit valid weight, mesh and bounds");
    return result;
  }
  const auto orbit = RC::PrepareOrbit(spectrum, branch, orbitSource);
  if (!orbit.status.ok()) {
    result.status = FromTransport(orbit.status);
    return result;
  }
  const auto support = RC::MapResonancePitchInterval(spectrum, orbit.orbit,
                                                     options.helicity, options.bin);
  if (!support.status.ok()) {
    result.status = FromTransport(support.status);
    return result;
  }
  const double lower = std::max(support.lowerWavePitch, options.lowerWavePitch);
  const double upper = std::min(support.upperWavePitch, options.upperWavePitch);
  if (!(lower < upper) ||
      (options.stopped && (lower != options.lowerWavePitch ||
                           upper != options.upperWavePitch))) {
    result.status = Result(JumpCode::InvalidInput,
                          "declared one-bin pitch interval has no matching connected support");
    return result;
  }
  const double midpoint = lower + (upper - lower) / 2;
  if (!(lower < midpoint && midpoint < upper)) {
    result.status = Result(JumpCode::Unresolved,
                          "connected resonance interval has no representable interior witness");
    return result;
  }
  // Use RC's authoritative bin/helicity mapper on an interior witness.
  // An empty reference bin is a disconnected interval; a valid occupied
  // bin can later be exactly depleted by a private jump or state.
  const auto witness = RC::EvaluateResonance(spectrum, orbit.orbit, midpoint);
  if (!witness.status.ok()) {
    result.status = FromTransport(witness.status);
    return result;
  }
  if (!witness.active || witness.helicity != options.helicity ||
      witness.bin != options.bin) {
    result.status = Result(JumpCode::InvalidInput,
                          "declared resonance bin/helicity has no occupied connected support");
    return result;
  }
  const long double q = orbit.orbit.chargeC;
  const long double width = static_cast<long double>(spectrum.kEdgesPerM[options.bin + 1]) -
      spectrum.kEdgesPerM[options.bin];
  const long double a = (static_cast<long double>(options.particleWeight) / 2) *
      orbit.orbit.waveGamma * orbit.orbit.waveSpeedMPerS *
      orbit.orbit.momentumInWaveFrameKgMPerS;
  const long double normalization = Pi * spectrum.vacuumPermeabilityHPerM * q * q /
      (spectrum.volumeM3 * width);
  if (!Positive(std::fabs(a)) || !Positive(normalization)) {
    result.status = Result(JumpCode::InvalidInput,
                          "one-bin orbit needs nonzero wave speed, weight and resolved normalization");
    return result;
  }
  result.context.orbit = orbit.orbit;
  result.context.settings = options;
  result.context.constraintJ = a;
  result.context.normalization = normalization;
  result.context.lowerWavePitch = lower;
  result.context.upperWavePitch = upper;
  result.context.lowerStops = options.stopped;
  result.context.upperStops = options.stopped;
  result.context.ready = true;
  return result;
}

OneBinState MakeOneBinState(double wavePitch, double magneticEnergyJ) {
  OneBinState state;
  state.wavePitch = wavePitch;
  state.magneticEnergyJ = magneticEnergyJ;
  state.anchorWavePitch = wavePitch;
  state.anchorMagneticJ = magneticEnergyJ;
  return state;
}

OneBinState MakeOneBinAnchoredState(const OneBinContext& context, double wavePitch,
                                   double anchorWavePitch, long double anchorMagneticJ) {
  OneBinState state;
  state.wavePitch = wavePitch;
  state.anchorWavePitch = anchorWavePitch;
  state.anchorMagneticJ = anchorMagneticJ;
  const long double exact = AnchoredMagneticEnergy(context, state, wavePitch);
  // Retain invalid arithmetic explicitly. CheckState rejects this candidate
  // before any clock or random stream can consume it.
  state.magneticEnergyJ = !std::isfinite(exact) ||
      std::fabs(exact) > std::numeric_limits<double>::max()
      ? std::numeric_limits<double>::quiet_NaN() : static_cast<double>(exact);
  return state;
}

PreparedFiniteWaveStep PrepareFiniteWaveStep(const OneBinContext& context,
                                             const OneBinState& state) {
  PreparedFiniteWaveStep result;
  long double exactMagneticJ = 0;
  result.status = CheckState(context, state, &exactMagneticJ);
  if (result.status.code != JumpCode::Ok) {
    return result;
  }
  result.status = ComputeCoefficients(context, state, &result.coefficients);
  if (!result.status.ok()) {
    return result;
  }
  const auto& coeff = result.coefficients;
  TargetGeometry minus;
  TargetGeometry plus;
  long double h = context.settings.maximumPitchStep;
  for (unsigned halvings = 0; ; ++halvings) {
    result.status = ChooseTarget(context, state, exactMagneticJ, h, false, &minus);
    if (!result.status.ok()) {
      return result;
    }
    result.status = ChooseTarget(context, state, exactMagneticJ, h, true, &plus);
    if (!result.status.ok()) {
      return result;
    }
    // Matching first and second local moments requires both numerators
    // 2D+b h_- and 2D-b h_+ to be nonnegative. Halve prospectively if
    // necessary. Rates use the actual represented neighbor distances.
    const long double plusNumerator = std::fma(coeff.drift, minus.distance,
                                              2 * coeff.diffusion);
    const long double minusNumerator = std::fma(-coeff.drift, plus.distance,
                                               2 * coeff.diffusion);
    if (plusNumerator >= 0 && minusNumerator >= 0) {
      const auto matched = MatchMoments(minus.distance, plus.distance,
          {coeff.diffusion, coeff.drift}, &result.rates);
      if (!matched.ok()) {
        result.status = FromTransport(matched);
      }
      break;
    }
    if (halvings == context.settings.maximumHalvings ||
        !std::isfinite(plusNumerator) || !std::isfinite(minusNumerator)) {
      result.status = Result(JumpCode::Unresolved,
                            "nonnegative prospective rates require more than the declared halvings");
      return result;
    }
    h /= 2;
  }
  if (!result.status.ok()) {
    return result;
  }
  // Check mark resolution before any prospective transfer or clock draw.
  if (!JumpMarkIsRepresentable(result.rates)) {
    PreparedFiniteWaveStep rejected;
    rejected.status = Result(JumpCode::Unresolved,
                             "positive one-bin mark is outside RNG resolution");
    return rejected;
  }
  const auto before = RC::ToPlasmaFrame(context.orbit, state.wavePitch);
  if (!before.status.ok()) {
    result.status = FromTransport(before.status);
    return result;
  }
  // Every selectable transfer is staged before the rate is usable. A
  // zero-rate target defines the moment-matched neighbor geometry and
  // cannot be selected, so it needs no stored transfer proposal.
  if (result.rates.minusPerS > 0) {
    result.status = StageTarget(context, state, minus, before.particle, &result.minus);
  }
  if (result.status.ok() && result.rates.plusPerS > 0) {
    result.status = StageTarget(context, state, plus, before.particle, &result.plus);
  }
  if (!result.status.ok()) {
    PreparedFiniteWaveStep rejected;
    rejected.status = std::move(result.status);
    return rejected;
  }
  return result;
}

long double ResidualOpticalDepth(const OneBinClock& clock) {
  if (!clock.armed) {
    return 0;
  }
  // Do not repeatedly subtract Q dt from the stored residual at cuts.
  // The anchor is retained while Q is unchanged; the residual only needs
  // reevaluation when Q changes or a caller inspects it.
  return std::fma(-clock.ratePerS, clock.nowS - clock.anchorTimeS,
                  clock.anchorOpticalDepth);
}

OneBinStep AdvanceOneBin(const OneBinContext& context, const OneBinState& state,
                        const OneBinClock& clock,
                        const Transport::KeyedRandomStream& random,
                        long double cutoffS) {
  OneBinStep result;
  result.state = state;
  result.clock = clock;
  result.random = random.SaveState();
  if (!ValidClock(clock) || !(cutoffS >= clock.nowS)) {
    result.status = Result(JumpCode::InvalidInput,
                          "invalid one-bin clock, restored anchor or absolute cutoff");
    return result;
  }
  const auto prepared = PrepareFiniteWaveStep(context, state);
  result.status = prepared.status;
  const auto isAbsorbing = [&](bool plus) {
    const auto& destination = plus ? prepared.plus.state : prepared.minus.state;
    return destination.magneticEnergyJ == 0 ||
        (context.lowerStops && destination.wavePitch == context.lowerWavePitch) ||
        (context.upperStops && destination.wavePitch == context.upperWavePitch);
  };
  bool plus = false;
  if (AdvanceClock(prepared.rates, clock, random, cutoffS, isAbsorbing,
                   &result.status, &result.clock, &result.random, &plus)) {
    result.event = plus ? prepared.plus : prepared.minus;
    result.state = result.event.state;
    result.jumped = true;
  }
  return result;
}

namespace {

constexpr std::size_t NoBin = std::numeric_limits<std::size_t>::max();

struct BinSides {
  std::size_t minus = NoBin;
  std::size_t plus = NoBin;
  bool atEdge = false;
};

// Use the canonical encoded boundaries, never a round trip through
// k_res=k_star/|zeta| at an edge. Spectral order reverses the pitch order
// on the positive-sign interval only.
BinSides LocateBins(const MultiBinContext& context, double pitch) {
  BinSides located;
  for (std::size_t bin = 0; bin < context.bins.size(); ++bin) {
    const auto& geometry = context.bins[bin];
    if (!geometry.component) continue;
    if (geometry.lowerWavePitch < pitch && pitch < geometry.upperWavePitch) {
      located.minus = located.plus = bin;
      return located;
    }
    if (pitch == geometry.lowerWavePitch) located.plus = bin;
    if (pitch == geometry.upperWavePitch) located.minus = bin;
  }
  located.atEdge = located.minus != NoBin || located.plus != NoBin;
  return located;
}

bool Adjacent(const MultiBinGeometry& first, const MultiBinGeometry& second) {
  return first.upperWavePitch == second.lowerWavePitch ||
      first.lowerWavePitch == second.upperWavePitch;
}

double ClampToBin(const MultiBinGeometry& geometry, double pitch) {
  return std::max(geometry.lowerWavePitch, std::min(geometry.upperWavePitch, pitch));
}

long double MultiBinEnergy(long double constraintJ, const MultiBinGeometry& geometry,
                           const BinAnchorState& anchor, double pitch) {
  // Eq. 2.2 gives each bin its own invariant
  // W_i+a c_i(zeta)=W_ai+a c_i(zeta_ai). The clamp keeps the wave
  // reservoir bitwise still when the particle moves outside that bin.
  return std::fma(-constraintJ, static_cast<long double>(ClampToBin(geometry, pitch)) -
                  ClampToBin(geometry, anchor.anchorWavePitch), anchor.anchorMagneticJ);
}

bool ValidAnchor(const BinAnchorState& anchor) {
  return PhysicalPitch(anchor.anchorWavePitch) && Nonnegative(anchor.anchorMagneticJ) &&
      Nonnegative(anchor.magneticEnergyJ);
}

bool SameStoredValue(long double lhs, long double rhs) {
  return lhs == rhs && std::signbit(lhs) == std::signbit(rhs);
}

bool SameAnchor(const BinAnchorState& lhs, const BinAnchorState& rhs) {
  // Numerical equality and the sign of zero describe the encoded result
  // without comparing the padding bytes on implementations of long double.
  return SameStoredValue(lhs.magneticEnergyJ, rhs.magneticEnergyJ) &&
      SameStoredValue(lhs.anchorWavePitch, rhs.anchorWavePitch) &&
      SameStoredValue(lhs.anchorMagneticJ, rhs.anchorMagneticJ);
}

bool KnownInterfaceControl(InterfaceControl control) {
  switch (control) {
    case InterfaceControl::None:
    case InterfaceControl::ArithmeticMean:
    case InterfaceControl::RCEdgeAssignment:
    case InterfaceControl::WaveFree:
    case InterfaceControl::Sticky:
    case InterfaceControl::DepartureBin:
      return true;
  }
  return false;
}

// Adapt one physical bin to the A2 helpers without changing their
// operation ordering. For an in-bin jump c_i(zeta)=zeta. Clamping
// the anchor alone therefore reproduces the exact Eq. 2.2 evaluation.
OneBinContext BinContext(const MultiBinContext& context, std::size_t bin) {
  const auto& geometry = context.bins[bin];
  OneBinContext view;
  view.orbit = context.orbit;
  view.settings.helicity = context.settings.helicity;
  view.settings.bin = bin;
  view.settings.particleWeight = context.settings.particleWeight;
  view.constraintJ = context.constraintJ;
  view.normalization = geometry.normalization;
  view.lowerWavePitch = std::max(geometry.lowerWavePitch, context.lowerWavePitch);
  view.upperWavePitch = std::min(geometry.upperWavePitch, context.upperWavePitch);
  view.ready = true;
  return view;
}

OneBinState BinState(const MultiBinContext& context, const MultiBinState& state,
                     std::size_t bin) {
  const auto& anchor = state.bins[bin];
  OneBinState view;
  view.wavePitch = state.wavePitch;
  view.magneticEnergyJ = anchor.magneticEnergyJ;
  view.anchorWavePitch = ClampToBin(context.bins[bin], anchor.anchorWavePitch);
  view.anchorMagneticJ = anchor.anchorMagneticJ;
  return view;
}

bool IsDeclaredStop(const MultiBinContext& context, double pitch) {
  return (context.settings.lowerStops && pitch == context.lowerWavePitch) ||
      (context.settings.upperStops && pitch == context.upperWavePitch);
}

bool AbsentOrEmpty(const MultiBinState& state, std::size_t bin, const OneBinTarget* target) {
  if (bin == NoBin) return true;
  return (target && target->exchange.bin == bin
      ? target->state.magneticEnergyJ : state.bins[bin].magneticEnergyJ) == 0;
}

bool IsAbsorbing(const MultiBinContext& context, const MultiBinState& state,
                  const BinSides& sides, const OneBinTarget* target = nullptr) {
  const double pitch = target ? target->state.wavePitch : state.wavePitch;
  // A depletion at a shared edge with a populated neighbor is a live
  // reflecting state. Its next waiting depth belongs to the neighbor's
  // one-sided generator, not to the bin that the event just depleted.
  return IsDeclaredStop(context, pitch) ||
      (AbsentOrEmpty(state, sides.minus, target) && AbsentOrEmpty(state, sides.plus, target));
}

JumpStatus CheckMultiBinState(const MultiBinContext& context, const MultiBinState& state,
                              BinSides* sides) {
  if (!context.ready || state.bins.size() != context.bins.size() ||
      context.initialBins.size() != state.bins.size() || !PhysicalPitch(state.wavePitch) ||
      state.wavePitch < context.lowerWavePitch || state.wavePitch > context.upperWavePitch) {
    return Result(JumpCode::InvalidInput, "state is outside its prepared connected bin component");
  }
  if (context.settings.sharedBudget && !PrecisionSupported()) {
    return Result(JumpCode::InvalidInput, "shared budget requires nearest-even precision during preparation");
  }
  if (!KnownInterfaceControl(context.settings.control) ||
      (!context.validationStudy && context.settings.control != InterfaceControl::None)) {
    return Result(JumpCode::InvalidInput, "interface controls require an explicit validation-study mode");
  }
  *sides = LocateBins(context, state.wavePitch);
  if (sides->minus == NoBin && sides->plus == NoBin) {
    return Result(JumpCode::InvalidInput, "state has no mapped bin in its prepared component");
  }
  for (std::size_t bin = 0; bin < state.bins.size(); ++bin) {
    const auto& stored = state.bins[bin];
    if (!ValidAnchor(stored)) return Result(JumpCode::InvalidInput, "invalid bin energy or affine anchor");
    if (context.settings.sharedBudget) {
      // A4 reanchors at the reader's current pitch before each preparation.
      // The budget is already shared and exact in this coordinate; a scalar
      // affine evaluation here would discard its low term at a midpoint.
      double projected = 0;
      const auto projection = ProjectBudget(stored.sharedBudget, projected);
      if (!projection.ok()) return projection;
      if (stored.anchorWavePitch != state.wavePitch || stored.magneticEnergyJ != projected) {
        return Result(JumpCode::InvalidInput, "shared bin disagrees with its rebased budget");
      }
      continue;
    }
    if (!context.bins[bin].component) {
      if (!SameAnchor(stored, context.initialBins[bin])) {
        return Result(JumpCode::InvalidInput, "a bin outside the component was changed");
      }
      continue;
    }
    const long double exact = MultiBinEnergy(context.constraintJ, context.bins[bin],
                                            stored, state.wavePitch);
    if (!Nonnegative(exact) || exact > std::numeric_limits<double>::max() ||
        static_cast<double>(exact) != stored.magneticEnergyJ) {
      return Result(JumpCode::InvalidInput, "stored magnetic bin disagrees with its clamped affine anchor");
    }
    if (exact > 0 && stored.magneticEnergyJ == 0) {
      return Result(JumpCode::Unresolved, "positive clamped bin energy underflows binary64 storage");
    }
  }
  // D4 defers treatment of the exactly field-aligned endpoint.
  if (std::fabs(state.wavePitch) == 1) {
    return Result(JumpCode::Unresolved, "field-aligned pitch requires a separate endpoint model");
  }
  if (IsAbsorbing(context, state, *sides)) {
    return Result(JumpCode::Absorbing, "stopped or depleted connected bin state");
  }
  return JumpStatus();
}

JumpStatus ChooseMultiBinTarget(const OneBinContext& view, const OneBinState& source,
                                long double h, bool plus, const SharedBinBudget* budget,
                                TargetGeometry* target) {
  const long double energyJ = AnchoredMagneticEnergy(view, source, source.wavePitch);
  const auto status = budget ? ChooseSharedTarget(view, source, *budget, h, plus, *target) :
      ChooseTarget(view, source, energyJ, h, plus, target);
  if (!status.ok()) return status;
  if (std::fabs(target->pitch) == 1) {
    return Result(JumpCode::Unresolved, "field-aligned target requires a separate endpoint model");
  }
  return JumpStatus();
}

JumpStatus StageMultiBinTarget(const OneBinContext& view, const OneBinState& source,
                               const TargetGeometry& target, const RC::Particle& before,
                               std::size_t debitBin, double originalAnchor, OneBinTarget* output) {
  // Eq. 2.2 partitions Delta W=-w Gamma u p' Delta zeta/2 into exactly
  // one bin. Validation may plant an incorrect debit even if the total
  // wave ledger would balance. It must fail before any clock/RNG draw.
  if (debitBin != view.settings.bin || !Inside(view, target.pitch)) {
    return Result(JumpCode::InvalidInput, "prospective wave debit leaves its traversed bin");
  }
  const auto status = StageTarget(view, source, target, before, output);
  if (!status.ok()) return status;
  // The view clamps the anchor for arithmetic, but the actual public
  // anchor belongs to the multi-bin state. Retain it on an ordinary
  // jump and reset only the depleted bin on exact exhaustion.
  if (!output->depletion && !target.useSharedBudget) output->state.anchorWavePitch = originalAnchor;
  return JumpStatus();
}

bool SetOneSidedRate(long double numerator, long double distance, long double width,
                     long double timeFactor, long double* ratePerS) {
  const long double denominator = distance * width;
  if (!Positive(denominator)) return false;
  *ratePerS = numerator / denominator / timeFactor;
  return numerator == 0 ? *ratePerS == 0 : Positive(*ratePerS);
}

void ApplyInterfaceControl(InterfaceControl control, const MultiBinState& state,
                           const BinSides& bins, OneBinCoefficients* minus,
                           OneBinCoefficients* plus) {
  // All these rate-only controls exhibit the same per-event conservation.
  // They change the relative conductances or the edge holding time only.
  const long double beta = minus->drift / minus->diffusion;
  switch (control) {
    case InterfaceControl::ArithmeticMean:
      minus->diffusion = plus->diffusion = (minus->diffusion + plus->diffusion) / 2;
      break;
    case InterfaceControl::RCEdgeAssignment:
      // At a mathematically exact edge, RC upper_bound uses the higher k
      // bin. With opposite pitch signs the higher-k bin is on a different
      // pitch side. This prescription is a deliberate control only.
      minus->diffusion = plus->diffusion = bins.minus > bins.plus
          ? minus->diffusion : plus->diffusion;
      break;
    case InterfaceControl::WaveFree: {
      const long double meanEnergyJ = (static_cast<long double>(state.bins[bins.minus].magneticEnergyJ) +
          state.bins[bins.plus].magneticEnergyJ) / 2;
      minus->diffusion = meanEnergyJ * minus->d;
      plus->diffusion = meanEnergyJ * plus->d;
      break;
    }
    default:
      return;
  }
  minus->drift = beta * minus->diffusion;
  plus->drift = beta * plus->diffusion;
}

} // namespace

MultiBinState MakeMultiBinState(double wavePitch, const std::vector<double>& magneticEnergyJ) {
  MultiBinState state;
  state.wavePitch = wavePitch;
  state.bins.reserve(magneticEnergyJ.size());
  for (double energyJ : magneticEnergyJ) {
    BinAnchorState bin;
    bin.anchorWavePitch = wavePitch;
    bin.anchorMagneticJ = bin.magneticEnergyJ = energyJ;
    state.bins.push_back(bin);
  }
  return state;
}

MultiBinState MakeMultiBinAnchoredState(const MultiBinContext& context,
                                       const MultiBinState& anchorState, double wavePitch) {
  MultiBinState state = anchorState;
  state.wavePitch = wavePitch;
  if (state.bins.size() != context.bins.size()) return state;
  // Useful for independent deterministic state probes. Keep original
  // anchors and evaluate the prefix-clamped orbit without stepping it.
  for (std::size_t bin = 0; bin < state.bins.size(); ++bin) {
    const auto& geometry = context.bins[bin];
    if (!geometry.component) continue;
    const long double exact = MultiBinEnergy(context.constraintJ, geometry, state.bins[bin], wavePitch);
    state.bins[bin].magneticEnergyJ = std::isfinite(exact) &&
        std::fabs(exact) <= std::numeric_limits<double>::max()
        ? static_cast<double>(exact) : std::numeric_limits<double>::quiet_NaN();
  }
  return state;
}

static PreparedMultiBin PrepareSupportImpl(const RC::Spectrum& spectrum, RC::Branch branch,
                                           const RC::Particle* orbitSource, const RC::Orbit* pinnedOrbit,
                                           const MultiBinOptions& options, const MultiBinState& start) {
  PreparedMultiBin prepared;
  const auto reject = [&](JumpCode code, const char* message) {
    prepared.status = Result(code, message);
    return prepared;
  };
  if (spectrum.kEdgesPerM.size() < 2 || start.bins.size() != spectrum.kEdgesPerM.size() - 1 ||
      !PhysicalPitch(start.wavePitch) || !PhysicalPitch(options.lowerWavePitch) ||
      !PhysicalPitch(options.upperWavePitch) || options.lowerWavePitch >= options.upperWavePitch ||
      !Positive(options.maximumPitchStep) || !Positive(options.particleWeight) ||
      !KnownInterfaceControl(options.control) ||
      (options.control != InterfaceControl::None &&
       spectrum.domain.authority != RC::DomainAuthority::ValidationStudy) ||
      (options.sharedBudget && (spectrum.domain.authority != RC::DomainAuthority::ValidationStudy ||
                               !PrecisionSupported())) ||
      (branch != RC::Branch::AlongB && branch != RC::Branch::AgainstB) ||
      (options.helicity != RC::Helicity::Left && options.helicity != RC::Helicity::Right)) {
    return reject(JumpCode::InvalidInput, "invalid connected-bin spectrum, declared state or options");
  }
  const std::size_t polarization = 2 * static_cast<std::size_t>(branch) +
      static_cast<std::size_t>(options.helicity);
  const auto spectrumStatus = RC::ValidateSpectrum(spectrum);
  if (!spectrumStatus.ok()) {
    prepared.status = FromTransport(spectrumStatus);
    return prepared;
  }
  if (!std::all_of(start.bins.begin(), start.bins.end(), ValidAnchor)) {
    return reject(JumpCode::InvalidInput, "declared bin stores or anchors are invalid");
  }

  // The spectrum supplies the frozen physical geometry and its other three
  // polarizations. Replace only the selected reservoir values in this
  // private witness copy so RC sees the actual declared start energies.
  auto currentSpectrum = spectrum;
  for (std::size_t bin = 0; bin < start.bins.size(); ++bin) {
    currentSpectrum.magneticEnergyJ[polarization][bin] = start.bins[bin].magneticEnergyJ;
  }
  RC::OrbitResult orbit;
  if (pinnedOrbit) {
    orbit.orbit = *pinnedOrbit;
  } else {
    orbit = RC::PrepareOrbit(currentSpectrum, branch, *orbitSource);
  }
  if (!orbit.status.ok()) {
    prepared.status = FromTransport(orbit.status);
    return prepared;
  }
  const long double a = (static_cast<long double>(options.particleWeight) / 2) *
      orbit.orbit.waveGamma * orbit.orbit.waveSpeedMPerS * orbit.orbit.momentumInWaveFrameKgMPerS;
  if (options.sharedBudget && orbit.orbit.stationaryInWaveFrame) {
    return reject(JumpCode::Inactive, "particle is stationary in this wave frame");
  }
  if (!Positive(std::fabs(a))) {
    return reject(JumpCode::InvalidInput, "connected-bin orbit requires nonzero magnetic work per pitch step");
  }
  const double scale = std::fabs(orbit.orbit.chargeC) * spectrum.meanMagneticFieldT *
      orbit.orbit.waveGamma / orbit.orbit.momentumInWaveFrameKgMPerS;

  MultiBinContext context;
  context.orbit = orbit.orbit;
  context.settings = options;
  context.constraintJ = a;
  context.validationStudy = spectrum.domain.authority == RC::DomainAuthority::ValidationStudy;
  context.bins.resize(start.bins.size());
  context.initialBins = start.bins;
  std::size_t previous = NoBin, first = NoBin, last = NoBin;
  std::size_t emptyFirst = NoBin, emptyLast = NoBin;
  for (std::size_t bin = 0; bin < start.bins.size(); ++bin) {
    const auto interval = RC::MapResonancePitchInterval(currentSpectrum, context.orbit, options.helicity, bin);
    if (!interval.status.ok()) {
      if (interval.status.code == StatusCode::OutOfDomain) {
        // Match RC's binary64 evaluation. A bin ending at k_star or
        // below is outside physical pitch support. A collapsed interval
        // with k_hi > k_star cannot be discarded as zero physical power.
        if (scale / spectrum.kEdgesPerM[bin + 1] >= 1) continue;
        return reject(JumpCode::Unresolved, "a supported bin collapsed at binary64 pitch resolution");
      }
      prepared.status = FromTransport(interval.status);
      return prepared;
    }
    auto& geometry = context.bins[bin];
    geometry.supported = true;
    geometry.lowerWavePitch = interval.lowerWavePitch;
    geometry.upperWavePitch = interval.upperWavePitch;
    if (previous != NoBin && !Adjacent(context.bins[previous], geometry)) {
      return reject(JumpCode::InvalidInput, "consecutive mapped bins disagree on their canonical edge");
    }
    previous = bin;
    if (start.wavePitch < geometry.lowerWavePitch || start.wavePitch > geometry.upperWavePitch) continue;
    if (start.bins[bin].magneticEnergyJ > 0) {
      if (first == NoBin) first = bin;
      last = bin;
    } else if (start.wavePitch == geometry.lowerWavePitch || start.wavePitch == geometry.upperWavePitch) {
      if (emptyFirst == NoBin) emptyFirst = bin;
      emptyLast = bin;
    }
  }
  if (first == NoBin) {
    if (emptyFirst == NoBin) {
      if (options.sharedBudget) {
        return reject(JumpCode::Inactive, "declared start has no populated resonant bin on this branch");
      }
      return reject(JumpCode::InvalidInput, "declared start is outside occupied bins or inside a zero-power interval");
    }
    // A declared edge with zero power on both sides still has a valid
    // clock state. Give it only the closed common edge as its component.
    first = emptyFirst;
    last = emptyLast;
    context.lowerWavePitch = context.upperWavePitch = start.wavePitch;
  } else {
    const auto populated = [&](std::size_t bin) {
      return context.bins[bin].supported && start.bins[bin].magneticEnergyJ > 0;
    };
    while (first > 0 && populated(first - 1)) --first;
    while (last + 1 < context.bins.size() && populated(last + 1)) ++last;
    context.lowerWavePitch = std::min(context.bins[first].lowerWavePitch, context.bins[last].lowerWavePitch);
    context.upperWavePitch = std::max(context.bins[first].upperWavePitch, context.bins[last].upperWavePitch);
  }
  const bool lowerOutside=options.lowerStops && options.lowerWavePitch<context.lowerWavePitch;
  const bool upperOutside=options.upperStops && options.upperWavePitch>context.upperWavePitch;
  if ((options.lowerStops && options.lowerWavePitch>start.wavePitch) ||
      (options.upperStops && options.upperWavePitch<start.wavePitch) ||
      (!options.sharedBudget && (lowerOutside || upperOutside))) {
    return reject(JumpCode::InvalidInput, "declared stop is outside the component or beyond the start");
  }
  // An A4 orbit rebuild can shift the connected resonant component away
  // from a declared stop while leaving the particle inside the stop. In
  // this context the component reflects before reaching that stop. The
  // A4 particle still holds the declaration and checks it on every rebuild.
  context.settings.lowerStops=options.lowerStops && !lowerOutside;
  context.settings.upperStops=options.upperStops && !upperOutside;
  if (context.settings.lowerStops) context.lowerWavePitch = options.lowerWavePitch;
  if (context.settings.upperStops) context.upperWavePitch = options.upperWavePitch;
  const long double chargeC = context.orbit.chargeC;
  for (std::size_t bin = first; bin <= last; ++bin) {
    auto& geometry = context.bins[bin];
    geometry.component = true;
    if (start.bins[bin].magneticEnergyJ == 0) continue;
    const double midpoint = geometry.lowerWavePitch +
        (geometry.upperWavePitch - geometry.lowerWavePitch) / 2;
    if (!(geometry.lowerWavePitch < midpoint && midpoint < geometry.upperWavePitch)) {
      return reject(JumpCode::Unresolved, "mapped bin has no representable interior resonance witness");
    }
    const auto witness = RC::EvaluateResonance(currentSpectrum, context.orbit, midpoint);
    if (!witness.status.ok()) {
      prepared.status = FromTransport(witness.status);
      return prepared;
    }
    if (!witness.active || witness.helicity != options.helicity || witness.bin != bin) {
      return reject(JumpCode::InvalidInput, "interior witness disagrees with mapped bin or helicity");
    }
    const long double width = static_cast<long double>(spectrum.kEdgesPerM[bin + 1]) -
        spectrum.kEdgesPerM[bin];
    geometry.normalization = Pi * spectrum.vacuumPermeabilityHPerM * chargeC * chargeC /
        (spectrum.volumeM3 * width);
    if (!Positive(geometry.normalization)) {
      return reject(JumpCode::Unresolved, "a populated bin normalization is unresolved");
    }
  }

  context.ready = true;
  BinSides sides;
  prepared.status = CheckMultiBinState(context, start, &sides);
  if (prepared.status.ok()) prepared.context = std::move(context);
  return prepared;
}

PreparedMultiBin PrepareSupport(const RC::Spectrum& spectrum, RC::Branch branch,
                                const RC::Particle& orbitSource,
                                const MultiBinOptions& options, const MultiBinState& start) {
  return PrepareSupportImpl(spectrum, branch, &orbitSource, nullptr, options, start);
}

PreparedMultiBin PrepareSupportOnOrbit(const RC::Spectrum& spectrum, const RC::Orbit& orbit,
                                       const MultiBinOptions& options, const MultiBinState& start) {
  if (!options.sharedBudget) {
    PreparedMultiBin result;
    result.status = Result(JumpCode::InvalidInput, "explicit pinned orbit requires a shared validation budget");
    return result;
  }
  return PrepareSupportImpl(spectrum, orbit.branch, nullptr, &orbit, options, start);
}

PreparedMultiBinStep PrepareMultiBinStep(const MultiBinContext& context,
                                         const MultiBinState& state) {
  PreparedMultiBinStep result;
  const auto rejected = [](const JumpStatus& status) {
    PreparedMultiBinStep failure;
    failure.status = status;
    return failure;
  };
  BinSides sides;
  result.status = CheckMultiBinState(context, state, &sides);
  if (result.status.code != JumpCode::Ok) return result;
  result.atEdge = sides.atEdge;

  const bool minusActive = !AbsentOrEmpty(state, sides.minus, nullptr);
  const bool plusActive = !AbsentOrEmpty(state, sides.plus, nullptr);
  result.minusReadBin = minusActive ? sides.minus : NoBin;
  result.plusReadBin = plusActive ? sides.plus : NoBin;
  OneBinContext minusView, plusView;
  OneBinState minusSource, plusSource;
  if (minusActive) {
    minusView = BinContext(context, sides.minus);
    minusSource = BinState(context, state, sides.minus);
    result.status = ComputeCoefficients(minusView, minusSource, &result.minusCoefficients);
    if (!result.status.ok()) return rejected(result.status);
  }
  if (plusActive) {
    plusView = BinContext(context, sides.plus);
    plusSource = BinState(context, state, sides.plus);
    if (sides.atEdge) {
      result.status = ComputeCoefficients(plusView, plusSource, &result.plusCoefficients);
      if (!result.status.ok()) return rejected(result.status);
    } else {
      // Both directions in the interior are generated by the same bin.
      result.plusCoefficients = result.minusCoefficients;
    }
  }
  if (sides.atEdge && minusActive && plusActive) {
    ApplyInterfaceControl(context.settings.control, state, sides,
                          &result.minusCoefficients, &result.plusCoefficients);
  }

  const auto& minus = result.minusCoefficients;
  const auto& plus = result.plusCoefficients;
  TargetGeometry minusGeometry, plusGeometry;
  long double h = context.settings.maximumPitchStep;
  for (unsigned halvings = 0; ; ++halvings) {
    if (minusActive) {
      const auto* budget = context.settings.sharedBudget ? &state.bins[sides.minus].sharedBudget : nullptr;
      result.status = ChooseMultiBinTarget(minusView, minusSource, h, false, budget, &minusGeometry);
      if (!result.status.ok()) return rejected(result.status);
    }
    if (plusActive) {
      const auto* budget = context.settings.sharedBudget ? &state.bins[sides.plus].sharedBudget : nullptr;
      result.status = ChooseMultiBinTarget(plusView, plusSource, h, true, budget, &plusGeometry);
      if (!result.status.ok()) return rejected(result.status);
    }

    // Both distances are measured to the actual binary64 node. Across
    // a sharp populated edge, Eq. 4.1 uses the diffusion and drift from
    // the destination side. At a reflecting edge the absent side has
    // exactly zero distance, so Eq. 4.3 gives q_in=2D_in/h_in² (s^-1).
    const long double hMinus = minusGeometry.distance;
    const long double hPlus = plusGeometry.distance;
    const long double minusNumerator = std::fma(-minus.drift, hPlus, 2 * minus.diffusion);
    const long double plusNumerator = std::fma(plus.drift, hMinus, 2 * plus.diffusion);
    if (minusNumerator >= 0 && plusNumerator >= 0) {
      if (!sides.atEdge) {
        const auto rates = MatchMoments(hMinus, hPlus, {minus.diffusion, minus.drift}, &result.rates);
        if (!rates.ok()) return rejected(FromTransport(rates));
      } else {
        const long double width = hMinus + hPlus;
        const bool sticky = minusActive && plusActive &&
            context.settings.control == InterfaceControl::Sticky;
        const long double timeFactor = sticky ? 2 : 1;
        if ((minusActive && !SetOneSidedRate(minusNumerator, hMinus, width, timeFactor,
                                             &result.rates.minusPerS)) ||
            (plusActive && !SetOneSidedRate(plusNumerator, hPlus, width, timeFactor,
                                            &result.rates.plusPerS))) {
          return rejected(Result(JumpCode::Unresolved, "one-sided jump rates are not representable"));
        }
      }
      break;
    }
    if (halvings == context.settings.maximumHalvings ||
        !std::isfinite(minusNumerator) || !std::isfinite(plusNumerator)) {
      return rejected(Result(JumpCode::Unresolved, "edge positivity requires more than the declared halvings"));
    }
    h /= 2;
  }

  // A real nonzero mark below the sampling grid cannot be suppressed
  // or re-drawn. The same test guards the interior and edge generators.
  if (!JumpMarkIsRepresentable(result.rates)) {
    return rejected(Result(JumpCode::Unresolved, "positive connected-bin mark is outside RNG resolution"));
  }
  const auto before = RC::ToPlasmaFrame(context.orbit, state.wavePitch);
  if (!before.status.ok()) return rejected(FromTransport(before.status));
  const bool wrongDebit = sides.atEdge && minusActive && plusActive &&
      context.settings.control == InterfaceControl::DepartureBin;
  if (result.rates.minusPerS > 0) {
    result.status = StageMultiBinTarget(minusView, minusSource, minusGeometry, before.particle,
                                        wrongDebit ? sides.plus : sides.minus,
                                        state.bins[sides.minus].anchorWavePitch, &result.minus);
    if (!result.status.ok()) return rejected(result.status);
  }
  if (result.rates.plusPerS > 0) {
    result.status = StageMultiBinTarget(plusView, plusSource, plusGeometry, before.particle,
                                        wrongDebit ? sides.minus : sides.plus,
                                        state.bins[sides.plus].anchorWavePitch, &result.plus);
    if (!result.status.ok()) return rejected(result.status);
  }
  return result;
}

MultiBinStep AdvanceMultiBin(const MultiBinContext& context, const MultiBinState& state,
                            const OneBinClock& clock, const Transport::KeyedRandomStream& random,
                            long double cutoffS) {
  MultiBinStep result;
  result.state = state;
  result.clock = clock;
  result.random = random.SaveState();
  if (!ValidClock(clock) || !(cutoffS >= clock.nowS)) {
    result.status = Result(JumpCode::InvalidInput, "invalid connected-bin clock, anchor or cutoff");
    return result;
  }
  const auto prepared = PrepareMultiBinStep(context, state);
  result.status = prepared.status;
  const auto isAbsorbing = [&](bool plus) {
    const auto& target = plus ? prepared.plus : prepared.minus;
    const auto destination = LocateBins(context, target.state.wavePitch);
    return IsAbsorbing(context, state, destination, &target);
  };
  bool plus = false;
  if (AdvanceClock(prepared.rates, clock, random, cutoffS, isAbsorbing,
                   &result.status, &result.clock, &result.random, &plus)) {
    result.event = plus ? prepared.plus : prepared.minus;
    const auto& encoded = result.event.state;
    result.state.wavePitch = encoded.wavePitch;
    auto& changed = result.state.bins[result.event.exchange.bin];
    changed.magneticEnergyJ = encoded.magneticEnergyJ;
    changed.anchorWavePitch = encoded.anchorWavePitch;
    changed.anchorMagneticJ = encoded.anchorMagneticJ;
    result.jumped = true;
  }
  return result;
}

} // namespace FiniteWaveEnergy
} // namespace Validation
} // namespace SEP
