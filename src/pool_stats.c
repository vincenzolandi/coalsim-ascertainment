/* pool_stats: the 145 statistics of coalsim from the SNP pools of coalsim_pool, with different treatments applied to the same SNPs.
   Use: pool_stats seed n1..n5 treatments.txt output.bin pool1 [pool2 ...]    one row (treatments x 145 float32) per simulation; NaN = not possible
        pool_stats -obs n1..n5 file            statistics of all SNPs of a file in the same format (data under test)
        pool_stats -quotas mask n1..n5 file    ten MAF quotas, mean of the breeds in mask (1 CROSS, 2 LOCAL, 4 SRC1, 8 SRC2, 16 FIFTH)
   Treatments, one per line: "N nsnp" no correction; "Q nsnp mask q0..q9" MAF quotas; "P nsnp panel threshold" known discovery panel (0 or 1).
   Within a class SNPs are drawn without replacement and, if there are too few, with replacement. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef unsigned long long u64;
static u64 s[4];
static inline u64 rotl(u64 x, int k) {
  return (x << k) | (x >> (64 - k));
}
static inline u64 nx(void) {
  u64 r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
  s[2] ^= s[0];
  s[3] ^= s[1];
  s[1] ^= s[2];
  s[0] ^= s[3];
  s[2] ^= t;
  s[3] = rotl(s[3], 45);
  return r;
}
static inline int R(int n) {
  return (int)(((unsigned __int128)nx() * (u64)n) >> 64);
}

/* Random numbers: xoshiro256**, seeded with splitmix64. */
static void seed(u64 x) {
  for (int i = 0; i < 4; i++) {
    x += 0x9e3779b97f4a7c15ULL;
    u64 z = x;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    s[i] = z ^ (z >> 31);
  }
}
#define NS 5
#define MP 10
#define MF3 30
#define MF4 15
#define NST 145
typedef struct {
  double mono[NS], het[NS], h2[NS], mp[MP], hb[MP], hb2[MP], num[MP], f3[MF3], f4[MF4], f32[MF3], f42[MF4];
  int L;
} Acc;

/* Add one SNP to the sums of the 145 statistics. cnt: allele copies; het: heterozygotes; n: gene copies sampled in each breed. */
static void addlocus(Acc *A, const unsigned char *cnt, const unsigned char *het, const int *n) {
  double p[NS], h[NS];
  for (int i = 0; i < NS; i++) {
    p[i] = (double)cnt[i] / n[i];
    h[i] = 2 * p[i] * (1 - p[i]) * n[i] / (n[i] - 1);
    A->mono[i] += (cnt[i] == 0 || cnt[i] == n[i]);
    A->het[i] += 2.0 * het[i] / n[i];
    A->h2[i] += h[i] * h[i];
  }
  int q = 0;
  for (int a = 0; a < NS; a++) {
    for (int b = a + 1; b < NS; b++, q++) {
      double hb = p[a] * (1 - p[b]) + p[b] * (1 - p[a]);
      int s = cnt[a] + cnt[b];
      A->mp[q] += (s == 0 || s == n[a] + n[b]);
      A->hb[q] += hb;
      A->hb2[q] += hb * hb;
      A->num[q] += hb - (h[a] + h[b]) / 2;
    }
  }
  int z = 0;
  for (int c = 0; c < NS; c++) {
    for (int a = 0; a < NS; a++) {
      for (int b = a + 1; b < NS; b++) {
        if (a != c && b != c) {
          double f = (p[c] - p[a]) * (p[c] - p[b]) - h[c] / (2.0 * n[c]);
          A->f3[z] += f;
          A->f32[z] += f * f;
          z++;
        }
      }
    }
  }
  z = 0;
  for (int a = 0; a < NS; a++) {
    for (int b = a + 1; b < NS; b++) {
      for (int c = b + 1; c < NS; c++) {
        for (int d = c + 1; d < NS; d++) {
          double f[3] = {(p[a] - p[b]) * (p[c] - p[d]), (p[a] - p[c]) * (p[b] - p[d]),
                         (p[a] - p[d]) * (p[b] - p[c])};
          for (int i = 0; i < 3; i++) {
            A->f4[z] += f[i];
            A->f42[z] += f[i] * f[i];
            z++;
          }
        }
      }
    }
  }
  A->L++;
}

/* Averages over SNPs: monomorphic, heterozygosity, pairwise statistics, FST, f3, f4 and mean squares. Order as STAT in scripts/models.py. */
static void finish(Acc *A, double *o) {
  double L = A->L;
  int k = 0;
#define OUT(v, m)                                                                                            \
  for (int i = 0; i < m; i++)                                                                                \
    o[k++] = A->v[i] / L;
  OUT(mono, NS)
  OUT(het, NS) OUT(h2, NS) OUT(mp, MP) OUT(hb, MP) OUT(hb2, MP) for (int i = 0; i < MP; i++) o[k++] =
      A->hb[i] > 0 ? A->num[i] / A->hb[i] : 0.; /* 0 if the two breeds never differ */
  OUT(f3, MF3) OUT(f4, MF4) OUT(f32, MF3) OUT(f42, MF4)
}

/* MAF class (0 to 9) of a SNP, from the mean frequency of the breeds in the mask. */
static int maf_class(const unsigned char *c, const int *n, int ms) {
  double q = 0;
  int m = 0;
  for (int i = 0; i < NS; i++) {
    if (ms >> i & 1) {
      q += (double)c[i] / n[i];
      m++;
    }
  }
  q /= m;
  if (q > .5) {
    q = 1 - q;
  }
  int b = (int)(q * 20 + 1e-9);
  return b > 9 ? 9 : b;
}

/* Counts are stored in one byte: at most 127 animals per breed. */
static int bad_sizes(const int *n) {
  for (int i = 0; i < NS; i++) {
    if (n[i] < 2 || n[i] > 254) {
      fprintf(stderr, "each breed must have 1 to 127 animals\n");
      return 1;
    }
  }
  return 0;
}
static int bad_mask(int ms) {
  if (ms < 1 || ms >= 1 << NS) {
    fprintf(stderr, "the breeds of the quotas must be a mask from 1 to 31\n");
    return 1;
  }
  return 0;
}
static unsigned char *buf;
static int cap = 0, ns;

/* Read the SNPs of one simulation. */
static int read_set(FILE *f) {
  if (fread(&ns, 4, 1, f) != 1) {
    return 0;
  }
  if (ns < 0 || ns > 10000000) {
    exit(3);
  }
  if (ns > cap) {
    cap = ns;
    buf = realloc(buf, 12L * cap);
  }
  if ((int)fread(buf, 12, ns, f) != ns) {
    exit(4);
  }
  return 1;
}
typedef struct {
  char t;
  int nl, ms, q[10];
  double so;
} Sch;
int main(int ac, char **av) {
  int n[NS];
  double o[NST];
  if (ac == 8 && !strcmp(av[1], "-obs")) {
    for (int i = 0; i < NS; i++) {
      n[i] = 2 * atoi(av[2 + i]);
    }
    if (bad_sizes(n)) {
      return 1;
    }
    FILE *f = fopen(av[7], "rb");
    if (!f || !read_set(f)) {
      return 3;
    }
    Acc A;
    memset(&A, 0, sizeof A);
    for (int i = 0; i < ns; i++) {
      addlocus(&A, buf + 12L * i, buf + 12L * i + 5, n);
    }
    finish(&A, o);
    for (int i = 0; i < NST; i++) {
      printf("%.9g\n", o[i]);
    }
    return 0;
  }
  if (ac == 9 && !strcmp(av[1], "-quotas")) {
    int ms = atoi(av[2]);
    for (int i = 0; i < NS; i++) {
      n[i] = 2 * atoi(av[3 + i]);
    }
    if (bad_sizes(n) || bad_mask(ms)) {
      return 1;
    }
    FILE *f = fopen(av[8], "rb");
    if (!f || !read_set(f)) {
      return 3;
    }
    double q[10] = {0};
    for (int i = 0; i < ns; i++) {
      q[maf_class(buf + 12L * i, n, ms)] += 1.0 / ns;
    }
    for (int i = 0; i < 10; i++) {
      printf("%.8f\n", q[i]);
    }
    return 0;
  }
  if (ac < 10) {
    return 1;
  }
  seed(strtoull(av[1], 0, 10));
  for (int i = 0; i < NS; i++) {
    n[i] = 2 * atoi(av[2 + i]);
  }
  if (bad_sizes(n)) {
    return 1;
  }
  static Sch S[4096];
  int nS = 0;
  FILE *f = fopen(av[7], "r");
  if (!f) {
    return 2;
  }
  char t[4];
  while (fscanf(f, "%3s", t) == 1) {
    Sch *x = &S[nS++];
    if (nS >= 4096) {
      return 2;
    }
    x->t = t[0];
    if (fscanf(f, "%d", &x->nl) != 1) {
      return 2;
    }
    if (t[0] == 'Q') {
      if (fscanf(f, "%d", &x->ms) != 1 || bad_mask(x->ms)) {
        return 2;
      }
      int s0 = 0, b = 0;
      for (int i = 0; i < 10; i++) {
        double y;
        if (fscanf(f, "%lf", &y) != 1) {
          return 2;
        }
        x->q[i] = (int)(y * x->nl + .5);
        s0 += x->q[i];
        if (x->q[i] > x->q[b]) {
          b = i;
        }
      }
      x->q[b] += x->nl - s0;
    } else if (t[0] == 'P') {
      if (fscanf(f, "%d %lf", &x->ms, &x->so) != 2) {
        return 2;
      }
      if (x->ms < 0 || x->ms > 1) {
        fprintf(stderr, "the discovery panel must be 0 or 1\n");
        return 2;
      }
    } else if (t[0] != 'N') {
      return 2;
    }
  }
  fclose(f);
  FILE *u = fopen(av[8], "wb");
  if (!u) {
    return 2;
  }
  float *r = malloc(sizeof(float) * NST * nS);
  int *ix = NULL, ic = 0;
  long nsim = 0, reused = 0, tot = 0;
  for (int a = 9; a < ac; a++) {
    f = fopen(av[a], "rb");
    if (!f) {
      fprintf(stderr, "missing %s\n", av[a]);
      return 3;
    }
    while (read_set(f)) {
      nsim++;
      if (ns > ic) {
        ic = ns;
        ix = realloc(ix, sizeof(int) * 2 * ic);
      }
      for (int j = 0; j < nS; j++) {
        Sch *x = &S[j];
        Acc A;
        memset(&A, 0, sizeof A);
        int bad = 0;
        int nc = x->t == 'Q' ? 10 : 1;
        static int in[11];
        int *w = ix + ic;
        memset(in, 0, sizeof in); /* SNPs sorted by class */
        if (ns == 0) {
          bad = 1;
        } else {
          for (int i = 0; i < ns; i++) {
            int c;
            if (x->t == 'N') {
              c = 0;
            } else if (x->t == 'Q') {
              c = maf_class(buf + 12L * i, n, x->ms);
            } else {
              double q = buf[12L * i + 10 + x->ms] / 24.;
              if (q > .5) {
                q = 1 - q;
              }
              c = q >= x->so - 1e-9 ? 0 : -1;
            }
            w[i] = c;
            if (c >= 0) {
              in[c + 1]++;
            }
          }
          for (int c = 0; c < nc; c++) {
            in[c + 1] += in[c];
          }
          static int p[11];
          memcpy(p, in, sizeof p);
          for (int i = 0; i < ns; i++) {
            if (w[i] >= 0) {
              ix[p[w[i]]++] = i;
            }
          }
          for (int c = 0; c < nc && !bad; c++) {
            int m = in[c + 1] - in[c], q = x->t == 'Q' ? x->q[c] : x->nl;
            int *z = ix + in[c];
            if (!q) {
              continue;
            }
            if (!m) {
              bad = 1;
              break;
            }
            tot += q;
            if (q > m) {
              reused += q - m;
            }
            for (int i = 0; i < q; i++) {
              int g;
              if (i < m) {
                int y = i + R(m - i);
                g = z[y];
                z[y] = z[i];
                z[i] = g;
              } else {
                g = z[R(m)];
              }
              addlocus(&A, buf + 12L * g, buf + 12L * g + 5, n);
            }
          }
        }
        float *y = r + (size_t)NST * j;
        if (bad) {
          for (int i = 0; i < NST; i++) {
            y[i] = NAN;
          }
        } else {
          finish(&A, o);
          for (int i = 0; i < NST; i++) {
            y[i] = (float)o[i];
          }
        }
      }
      fwrite(r, sizeof(float), (size_t)NST * nS, u);
    }
    fclose(f);
  }
  if (fclose(u)) {
    return 5;
  }
  fprintf(stderr, "simulations %ld treatments %d SNPs reused %.3f%%\n", nsim, nS,
          tot ? 100. * reused / tot : 0.);
  return 0;
}
