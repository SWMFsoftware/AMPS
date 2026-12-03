// Native development certifier for the represented ECSIM system A x = b.
// The replay passes one canonical original-system matrix and the returned
// solver unknown, after right preconditioning. All components are in the
// units of b. This independent executable path has no AMPS or MPI dependency.
#include <algorithm>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#error "The compensated residual kernel requires strict floating-point arithmetic"
#endif
static_assert(FLT_EVAL_METHOD == 0, "Compensated transforms require binary64 intermediates");
static_assert(std::numeric_limits<double>::is_iec559 &&
              std::numeric_limits<double>::digits == 53 &&
              std::numeric_limits<double>::max_exponent == 1024,
              "This enclosure is for IEEE binary64");

namespace {
enum Status { Certified, DefiniteMiss, Overlap, UnsupportedArithmetic, InvalidInput };
constexpr double inf = std::numeric_limits<double>::infinity();
constexpr double u = 0x1p-53;

double up(double a) { return std::nextafter(a, inf); }
double down(double a) { return std::nextafter(a, -inf); }

// These operators enclose nonnegative quantities. Keep exact zero when
// possible, especially for an empty RHS and a pointwise zero residual.
double add_up(double a, double b) { return b == 0.0 ? a : up(a+b); }
double product_up(double a, double b) { return a == 0.0 || b == 0.0 ? 0.0 : up(a*b); }
double quotient_up(double a, double b) { return a == 0.0 ? 0.0 : up(a/b); }
double nonnegative_down(double a) { return std::max(0.0, down(a)); }

struct Interval { double lower, upper; };

// Use a conservative exponent range for the error-free row transforms.
// In this range each exact product is a multiple of 2^-904 and has
// magnitude <= 2^800. With the row length capped by the entry point, neither the
// transforms nor their accumulators can overflow or lose an exact nonzero
// low part to underflow. Wider ranges require scaling or a separate proof.
bool supported_operand(double a) {
    double magnitude = std::abs(a);
    return magnitude == 0.0 || (magnitude >= 0x1p-400 && magnitude <= 0x1p400);
}

Interval norm2(const std::vector<double>& lower, const std::vector<double>& upper) {
    // Normalize by the largest upper endpoint before squaring. Gradual
    // underflow is allowed in this pass. nextafter still encloses a result
    // rounded to a subnormal value or zero. Norm sums are nonnegative.
    double scale = *std::max_element(upper.begin(),upper.end());
    if (scale == 0.0) return {0.0,0.0};
    double lo = 0.0, hi = 0.0;
    for (std::size_t i=0; i<lower.size(); ++i) {
        double a = nonnegative_down(lower[i]/scale);
        double b = quotient_up(upper[i],scale);
        lo = nonnegative_down(lo + nonnegative_down(a*a));
        hi = add_up(hi,product_up(b,b));
    }
    return {nonnegative_down(nonnegative_down(std::sqrt(lo))*scale),
            product_up(up(std::sqrt(hi)),scale)};
}
}

// C ABI for the NumPy replay. Callers provide rows*width entries in the
// coefficient and column arrays, rows entries in rhs, solution and both row
// outputs, and space for two doubles in relative. Zero padding is allowed.
extern "C" int phase3_certify(std::size_t rows, std::size_t width,
                             const std::size_t* columns, const double* coefficients,
                             const double* rhs, const double* solution, double tolerance,
                             double* residual, double* absolute_error, double* relative) {
    volatile double min_normal = std::numeric_limits<double>::min();
    volatile double min_subnormal = std::numeric_limits<double>::denorm_min();
    if (std::fegetround() != FE_TONEAREST || min_normal*0.5 == 0.0 ||
        min_subnormal*2.0 == 0.0)
        return UnsupportedArithmetic;
    if (rows == 0 || width == 0 || rows > std::numeric_limits<std::size_t>::max()/width ||
        !(tolerance > 0.0 && tolerance < 1.0))
        return InvalidInput;
    if (width > 0x1000000) return UnsupportedArithmetic;

    std::vector<double> rhs_magnitude(rows), residual_lo(rows), residual_hi(rows);
    for (std::size_t i=0; i<rows; ++i) {
        if (!std::isfinite(rhs[i]) || !std::isfinite(solution[i])) return InvalidInput;
        if (!supported_operand(rhs[i]) || !supported_operand(solution[i])) return UnsupportedArithmetic;
        rhs_magnitude[i] = std::abs(rhs[i]);
    }

    // Dot2 on (b_i, -A_i1, ...)·(1, x_1, ...). Keeping b_i inside the
    // transform handles cancellation of b_i against the entire dot product.
    // See Ogita, Rump and Oishi, SIAM J. Sci. Comput. 26 (2005), Proposition
    // 5.5, https://doi.org/10.1137/030601818. The row definition of gamma
    // counts the RHS term and padding, a valid upper bound on the length.
    double nu = static_cast<double>(width+1)*u;
    double gamma = quotient_up(nu,down(1.0-nu));
    double gamma_squared = product_up(gamma,gamma);
    for (std::size_t i=0; i<rows; ++i) {
        double leading = rhs[i], tail = 0.0, scale = rhs_magnitude[i];
        for (std::size_t j=i*width; j<(i+1)*width; ++j) {
            if (columns[j] >= rows || !std::isfinite(coefficients[j])) return InvalidInput;
            double a = -coefficients[j], x = solution[columns[j]];
            if (!supported_operand(a)) return UnsupportedArithmetic;
            if (a == 0.0 || x == 0.0) continue;
            double product = a*x;
            double product_error = std::fma(a,x,-product);
            double sum = leading+product;
            double back = sum-leading;
            double sum_error = (leading-(sum-back))+(product-back);
            tail += sum_error+product_error;
            leading = sum;
            scale = add_up(scale,up(std::abs(product)));
        }

        // For d = Dot2 and g >= gamma^2 (|b_i| + sum_j |A_ij x_j|),
        // |d - r_i| <= u |r_i| + g. Rearrange to bound |r_i|, then use
        // its upper endpoint in the signed component error. 1+u rounds
        // to one, so explicitly round its denominator outward.
        double d = leading+tail;
        double g = product_up(gamma_squared,scale);
        residual[i] = d;
        residual_lo[i] = nonnegative_down(nonnegative_down(std::abs(d)-g)/up(1.0+u));
        residual_hi[i] = quotient_up(add_up(std::abs(d),g),1.0-u);
        absolute_error[i] = add_up(g,product_up(u,residual_hi[i]));
    }
    Interval r = norm2(residual_lo,residual_hi);
    Interval b = norm2(rhs_magnitude,rhs_magnitude);
    if (b.upper == 0.0) {
        relative[0] = r.lower == 0.0 ? 0.0 : inf;
        relative[1] = r.upper == 0.0 ? 0.0 : inf;
    } else {
        relative[0] = nonnegative_down(r.lower/b.upper);
        relative[1] = b.lower == 0.0 ? inf : quotient_up(r.upper,b.lower);
    }
    if (relative[1] <= tolerance) return Certified;
    if (relative[0] > tolerance) return DefiniteMiss;
    return Overlap;
}
