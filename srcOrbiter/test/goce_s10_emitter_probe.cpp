// Read-only diagnostics linked into private copies of two SPARTA files.
// No particle velocities or force calculations are modified here.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <initializer_list>

int emitter_mode = 0;  // native, swap tangent roles, pad, accept-first
bool emitter_only = false;

namespace {
constexpr double M = 2147483647.0;
double native_seed;
int effective_seed;
struct Row {
  double sum[3] = {}, square[3] = {}, cross_last[3] = {},
         first[3] = {}, last[3] = {};
  long long count = 0, proposals = 0, first_accepts = 0;
  void add(const double *v, int attempts) {
    if (attempts < 1) std::abort();
    proposals += attempts;
    first_accepts += attempts == 1;
    for (int i = 0; i < 3; ++i) {
      if (count == 0) first[i] = v[i];
      else cross_last[i] += last[i]*v[i];
      last[i] = v[i];
      sum[i] += v[i];
      square[i] += v[i]*v[i];
    }
    ++count;
  }
};
Row total, accepted_first, accepted_later;
void write_row(FILE *file, const Row &row) {
  std::fprintf(file, "%lld %lld %lld ", row.count, row.proposals, row.first_accepts);
  for (const double *field : {row.sum, row.square, row.cross_last, row.first, row.last})
    for (int i = 0; i < 3; ++i) std::fprintf(file, "%.17g ", field[i]);
  std::fprintf(file, "\n");
}
void finish() {
  auto file = std::fopen("inlet.txt", "w");
  if (!file) std::abort();
  std::fprintf(file, "# Native scalar %.17g effective integer %d mode %d inlet only %d\n",
               native_seed, effective_seed, emitter_mode, int(emitter_only));
  write_row(file, total);
  write_row(file, accepted_first);
  write_row(file, accepted_later);
  std::fclose(file);
}
}

// Preserve the usual master draw and warmup at the call site. Only the
// source of the scalar that initializes the emitter can be varied.
double emitter_initialization(double scalar, int rank) {
  if (rank != 0) std::abort();
  const char *mode = std::getenv("GOCE_PROBE_MODE");
  if (!mode || std::strlen(mode) != 1 || *mode < '0' || *mode > '3') std::abort();
  emitter_mode = *mode-'0';
  emitter_only = std::getenv("GOCE_PROBE_FAST") != nullptr;
  native_seed = scalar;
  const char *value = std::getenv("GOCE_PROBE_INITIAL_INTEGER");
  if (value) {
    char *end;
    long input = std::strtol(value, &end, 10);
    if (*end != '\0' || input <= 0 || input >= M) std::abort();
    // The midpoint within the driver's truncation interval yields
    // precisely the selected scalar-derived integer.
    scalar = (input+0.5)/M;
  }
  effective_seed = static_cast<int>(scalar*M);
  if (effective_seed == 0) effective_seed = 1;
  std::atexit(finish);
  return scalar;
}

void emitter_observe(const double *v, int proposals) {
  total.add(v, proposals);
  (proposals == 1 ? accepted_first : accepted_later).add(v, proposals);
}
