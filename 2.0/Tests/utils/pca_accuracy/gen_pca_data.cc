// Structured-population genotype generator for the --pca approx accuracy
// harness.  Writes a PLINK 1 .bed/.bim/.fam fileset.
//
// Model: npop populations.  Each variant has an ancestral frequency
// p ~ U(0.05, 0.95); population k's frequency is drawn from the
// Balding-Nichols distribution Beta(p(1-F_k)/F_k, (1-p)(1-F_k)/F_k), where
// F_k decreases geometrically from fst_max (population 0) to fst_min
// (population npop-1), so the population eigenvalues span the range from
// well-separated to inside the Marchenko-Pastur bulk.  With alpha == 0, each
// sample belongs to one population (round-robin); otherwise each sample's
// ancestry proportions are drawn from a symmetric Dirichlet(alpha), and the
// genotype frequency is the proportion-weighted average.
//
// Build: c++ -O2 -std=c++11 -o gen_pca_data gen_pca_data.cc
// Usage: gen_pca_data <out prefix> <sample ct> <variant ct> <npop> <fst_max>
//                     <fst_min> <alpha> <missing rate> <seed>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

int main(int argc, char** argv) {
  if (argc != 10) {
    fprintf(stderr, "Usage: gen_pca_data <out prefix> <sample ct> <variant ct> <npop> <fst_max> <fst_min> <alpha> <missing rate> <seed>\n");
    return 1;
  }
  const std::string prefix = argv[1];
  const int sample_ct = atoi(argv[2]);
  const int variant_ct = atoi(argv[3]);
  const int npop = atoi(argv[4]);
  const double fst_max = atof(argv[5]);
  const double fst_min = atof(argv[6]);
  const double alpha = atof(argv[7]);
  const double missing_rate = atof(argv[8]);
  const unsigned long long seed = strtoull(argv[9], nullptr, 10);
  if ((sample_ct < 1) || (variant_ct < 1) || (npop < 1) || (fst_max <= 0.0) || (fst_min <= 0.0) || (alpha < 0.0) || (missing_rate < 0.0) || (missing_rate >= 1.0)) {
    fprintf(stderr, "Invalid parameter.\n");
    return 1;
  }
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> unif(0.0, 1.0);

  std::vector<double> fsts(npop);
  for (int k = 0; k < npop; ++k) {
    const double frac = (npop == 1)? 0.0 : (static_cast<double>(k) / (npop - 1));
    fsts[k] = fst_max * pow(fst_min / fst_max, frac);
  }
  // sample-major ancestry proportions
  std::vector<double> props(static_cast<size_t>(sample_ct) * npop, 0.0);
  for (int i = 0; i < sample_ct; ++i) {
    double* row = &(props[static_cast<size_t>(i) * npop]);
    if (alpha == 0.0) {
      row[i % npop] = 1.0;
    } else {
      std::gamma_distribution<double> gam(alpha, 1.0);
      double tot = 0.0;
      for (int k = 0; k < npop; ++k) {
        row[k] = gam(rng);
        tot += row[k];
      }
      if (tot == 0.0) {
        row[0] = 1.0;
        tot = 1.0;
      }
      for (int k = 0; k < npop; ++k) {
        row[k] /= tot;
      }
    }
  }

  FILE* fam = fopen((prefix + ".fam").c_str(), "w");
  FILE* bim = fopen((prefix + ".bim").c_str(), "w");
  FILE* bed = fopen((prefix + ".bed").c_str(), "wb");
  if ((!fam) || (!bim) || (!bed)) {
    fprintf(stderr, "Failed to open output file.\n");
    return 1;
  }
  for (int i = 0; i < sample_ct; ++i) {
    fprintf(fam, "s%d s%d 0 0 0 -9\n", i, i);
  }
  const unsigned char magic[3] = {0x6c, 0x1b, 0x01};
  fwrite(magic, 1, 3, bed);
  const int row_byte_ct = (sample_ct + 3) / 4;
  std::vector<unsigned char> row_buf(row_byte_ct);
  std::vector<double> pop_freqs(npop);
  for (int j = 0; j < variant_ct; ++j) {
    // Put everything on chromosome 1 with 1 kb spacing.
    fprintf(bim, "1\tv%d\t0\t%d\tA\tC\n", j, 1000 * (j + 1));
    const double p = 0.05 + 0.9 * unif(rng);
    for (int k = 0; k < npop; ++k) {
      const double f = fsts[k];
      std::gamma_distribution<double> ga(p * (1 - f) / f, 1.0);
      std::gamma_distribution<double> gb((1 - p) * (1 - f) / f, 1.0);
      const double xa = ga(rng);
      const double xb = gb(rng);
      double q = xa / (xa + xb);
      if (!(q > 1e-6)) {
        q = 1e-6;
      } else if (q > 1 - 1e-6) {
        q = 1 - 1e-6;
      }
      pop_freqs[k] = q;
    }
    for (int b = 0; b < row_byte_ct; ++b) {
      row_buf[b] = 0;
    }
    for (int i = 0; i < sample_ct; ++i) {
      const double* row = &(props[static_cast<size_t>(i) * npop]);
      double q;
      if (alpha == 0.0) {
        q = pop_freqs[i % npop];
      } else {
        q = 0.0;
        for (int k = 0; k < npop; ++k) {
          q += row[k] * pop_freqs[k];
        }
      }
      // count of A1 ("A") alleles
      const int ct = (unif(rng) < q) + (unif(rng) < q);
      // PLINK 1 codes: 00 = hom A1, 01 = missing, 10 = het, 11 = hom A2
      unsigned int code;
      if ((missing_rate > 0.0) && (unif(rng) < missing_rate)) {
        code = 1;
      } else if (ct == 2) {
        code = 0;
      } else if (ct == 1) {
        code = 2;
      } else {
        code = 3;
      }
      row_buf[i / 4] |= code << (2 * (i % 4));
    }
    fwrite(row_buf.data(), 1, row_byte_ct, bed);
  }
  if (fclose(fam) || fclose(bim) || fclose(bed)) {
    fprintf(stderr, "Write failure.\n");
    return 1;
  }
  return 0;
}
