/* coalsim_pool: same simulator as coalsim.c, but it stores up to K SNPs of each simulation (MAF >= maf in the samples) without any correction.
   pool_stats.c then applies the corrections to the same SNPs, so that treatments do not differ by chance. It also simulates discovery animals, which
   do not enter the statistics.
   Use: coalsim_pool K maf seed n1..n5 e1..e5 < parameters > binary file       (e = discovery animals of each breed)
   Output, for each simulation: int32 number of SNPs, then 12 bytes per SNP: allele copies in the five breeds, heterozygotes in the five breeds,
   copies in discovery panel 0 (12 SRC1), copies in discovery panel 1 (3 each of LOCAL, SRC1, SRC2 and FIFTH).
   Sampled breeds: 1 CROSS (crossbred), 2 LOCAL, 3 SRC1 (source 1), 4 SRC2 (source 2, a small closed flock), 5 FIFTH.
   Unsampled populations: S (local ancestor of the fifth breed), D (improved breeds used recently), I (source of the introgression into source 1).
   One line of parameters per simulation: history N1 N1a N2 N3 N4 N5 NL NS NX NFb NA tc t1 t2 tF dF tG tLA tSA tIL ra rb rg tx rx Nx tP NP ti tE ri NI te qx
   (sizes in individuals, times in generations before sampling, shares between 0 and 1; meaning and priors in scripts/models.py.
   NL, NX, tP and NP are read but not used: they belong to histories of an earlier version and keep the format unchanged.)
   Histories: 1 = A, males of source 1 in every generation from t1 to te, local ancestry ra at the end; 2 = B, A and then source 2 at t2 with share 1-rb;
   3 = C, as A but with source 2 instead of source 1. All: share rx from D at tx, and share ri from I into source 1 at ti. */
#define _GNU_SOURCE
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
static inline double U(void) {
  return ((nx() >> 11) + 0.5) * (1.0 / 9007199254740992.0);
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
#define NP 12
#define ML 1200
typedef struct {
  double t;
  int ty, a, b, c;
  double v;
} Ev; /* ty 0: size of a becomes v; 1: b merges into a; 2: each copy in a goes to b with probability v, else to c */
static int nn[NS], off[NS + 1], NL;
static int lin[NP][ML], k[NP];
static int c1[2 * ML], c2[2 * ML];
static double tm[2 * ML], Ne[NP];
static int nn_node;

/* Two lineages of population p meet at time t. */
static void coal(int p, int i, int j, double t) {
  int z = nn_node++;
  c1[z] = lin[p][i];
  c2[z] = lin[p][j];
  tm[z] = t;
  if (i > j) {
    int q = i;
    i = j;
    j = q;
  }
  lin[p][j] = lin[p][--k[p]];
  lin[p][i] = z;
}
static int slot[ML], stamp[1 << 17], own[1 << 17], st = 0;

/* Trace the lineages of population p from t0 to t1: coalescent, or Wright-Fisher generation by generation when copies are many relative to 2N. */
static void runpop(int p, double t0, double t1) {
  double t = t0;
  while (k[p] > 1 && t < t1) {
    double kk = k[p], r = kk * (kk - 1) / (4 * Ne[p]);
    if (r > 0.02 * kk && 2 * Ne[p] < (1 << 17)) { /* discrete Wright-Fisher: multiple coalescences allowed */
      t += 1;
      if (t > t1) {
        break;
      }
      int n = k[p], D = (int)(2 * Ne[p] + .5);
      st++;
      int m = 0;
      static int nw[ML];
      for (int i = 0; i < n; i++) {
        int g = R(D), l = lin[p][i];
        if (stamp[g] == st) {
          int q = own[g];
          int z = nn_node++;
          c1[z] = nw[q];
          c2[z] = l;
          tm[z] = t;
          nw[q] = z;
        } else {
          stamp[g] = st;
          own[g] = m;
          nw[m++] = l;
        }
      }
      memcpy(lin[p], nw, m * sizeof(int));
      k[p] = m;
    } else {
      double d = -log(U()) / r;
      if (t + d > t1) {
        break;
      }
      t += d;
      int i = R(k[p]), j = R(k[p] - 1);
      if (j >= i) {
        j++;
      }
      coal(p, i, j, t);
    }
  }
}
static int cmp(const void *a, const void *b) {
  double x = ((Ev *)a)->t, y = ((Ev *)b)->t;
  return x < y ? -1 : x > y;
}
static signed char al[ML];
#define MP 10
#define MF3 30
#define MF4 15
#define NPAR 34
int main(int ac, char **av) {
  if (ac != 4 + 2 * NS) {
    return 1;
  }
  int K = atoi(av[1]);
  double maf = atof(av[2]);
  seed(strtoull(av[3], 0, 10));
  static int ex[NS];
  int nca = 0;
  off[0] = 0;
  for (int i = 0; i < NS; i++) {
    nn[i] = atoi(av[4 + i]);
    ex[i] = atoi(av[4 + NS + i]);
    if (nn[i] < 1 || nn[i] > 127 || ex[i] < 0 || ex[i] > 127) { /* counts are stored in one byte */
      fprintf(stderr, "each breed must have 1 to 127 animals, and at most 127 more for discovery\n");
      return 1;
    }
    off[i + 1] = off[i] + 2 * (nn[i] + ex[i]);
    nca += 2 * nn[i];
  }
  NL = off[NS];
  if (NL >= ML) {
    return 1;
  }
  static const int four[NS] = {0, 3, 3, 3, 3};
  unsigned char *buf = malloc((size_t)K * 12);
  int sc;
  double v[NPAR];
  while (scanf("%d", &sc) == 1) {
    for (int i = 0; i < NPAR; i++) {
      if (scanf("%lf", v + i) != 1) {
        return 1;
      }
    }
    double N1 = v[0], N1a = v[1], N2 = v[2], N3 = v[3], N4 = v[4], N5 = v[5], nL = v[6], nS = v[7], nX = v[8],
           NFb = v[9], NA = v[10], tc = v[11], t1 = v[12], t2 = v[13], tF = v[14], dF = v[15], tG = v[16],
           tLA = v[17], tSA = v[18], tIL = v[19], ra = v[20], rb = v[21], rg = v[22], tx = v[23], rx = v[24],
           Nx = v[25], nP = v[27], ti = v[28], tE = v[29], ri = v[30], nI = v[31], te = v[32], qx = v[33];
    enum { CROSS, LOCAL, SRC1, SRC2, FIFTH, L, S, X, D, P, I, ZZ } /* L, X and P are not used */;
    Ev E[96];
    int n = 0;
    double N0[NP] = {N1, N2, N3, N4, N5, nL, nS, nX, Nx, nP, nI};
#define V(t, p, x)                                                                                           \
  E[n++] = (Ev) {                                                                                            \
    t, 0, p, 0, 0, x                                                                                         \
  }
#define MG(t, a, b)                                                                                          \
  E[n++] = (Ev) {                                                                                            \
    t, 1, a, b, 0, 0                                                                                         \
  }
#define SP(t, i, j, q, r)                                                                                    \
  E[n++] = (Ev) {                                                                                            \
    t, 2, i, j, q, r                                                                                         \
  }
    if (sc < 1 || sc > 3) {
      return 4;
    }
    if (t1 - te > 50) {
      return 6;
    }
    V(tc, CROSS, N1a);
    V(tF - dF, SRC2, NFb);
    MG(tF, SRC1, SRC2);
    SP(ti, SRC1, SRC1, I, 1 - ri);
    MG(tE, SRC1, I);
    SP(tG, FIFTH, S, SRC1, rg);
    MG(tSA, LOCAL, S);
    int donor = sc == 3 ? SRC2 : SRC1, np = (int)(t1 - te + 1.5);
    double kp = pow(ra, 1.0 / np); /* share kept in each of the np generations */
    for (int i = 0; i < np; i++) {
      SP(t1 - i, CROSS, CROSS, donor, kp);
    }
    if (sc == 2) {
      SP(t2, CROSS, CROSS, SRC2, rb);
    }
    SP(tx, CROSS, CROSS, D, 1 - rx);
    SP(tF, D, SRC1, I, 1 - qx);
    MG(tLA, LOCAL, CROSS);
    MG(tIL, SRC1, LOCAL);
    V(tIL + 1e-6, SRC1, NA);
    qsort(E, n, sizeof(Ev), cmp);
    long tries = 0;
    int ns = 0;
    while (ns < K && tries < 60L * K) {
      tries++;
      nn_node = NL;
      memcpy(Ne, N0, sizeof Ne);
      memset(k, 0, sizeof k);
      for (int p = 0; p < NS; p++) {
        for (int i = off[p]; i < off[p + 1]; i++) {
          lin[p][k[p]++] = i;
          tm[i] = 0;
        }
      }
      double t = 0;
      for (int e = 0; e < n; e++) {
        for (int p = 0; p < ZZ; p++) {
          runpop(p, t, E[e].t);
        }
        t = E[e].t;
        Ev *x = &E[e];
        if (x->ty == 0) {
          Ne[x->a] = x->v;
        } else if (x->ty == 1) {
          for (int i = 0; i < k[x->b]; i++) {
            lin[x->a][k[x->a]++] = lin[x->b][i];
          }
          k[x->b] = 0;
        } else {
          int a = x->a, m = k[a];
          static int tmp[ML];
          memcpy(tmp, lin[a], m * sizeof(int));
          k[a] = 0;
          for (int i = 0; i < m; i++) {
            int d = U() < x->v ? x->b : x->c;
            lin[d][k[d]++] = tmp[i];
          }
        }
      }
      runpop(SRC1, t, 1e300);
      if (nn_node != 2 * NL - 1) {
        fprintf(stderr, "incomplete genealogy: incompatible times in history %d\n", sc);
        return 5;
      }
      int root = nn_node - 1;
      double tot = 0;
      for (int z = NL; z <= root; z++) {
        tot += 2 * tm[z] - tm[c1[z]] - tm[c2[z]];
      }
      double u = U() * tot;
      int b = -1;
      for (int z = NL; z <= root && b < 0; z++) {
        double l = tm[z] - tm[c1[z]];
        if (u < l) {
          b = c1[z];
        } else {
          u -= l;
          l = tm[z] - tm[c2[z]];
          if (u < l) {
            b = c2[z];
          } else {
            u -= l;
          }
        }
      }
      if (b < 0) {
        continue;
      }
      memset(al, 0, NL);
      static int stk[2 * ML];
      int sp = 0, tt = 0;
      stk[sp++] = b;
      while (sp) {
        int z = stk[--sp];
        if (z < NL) {
          al[z] = 1;
          tt++;
        } else {
          stk[sp++] = c1[z];
          stk[sp++] = c2[z];
        }
      }
      int cnt[NS] = {0}, het[NS] = {0}, pu = 0, pp = 0, sc_ = 0;
      for (int p = 0; p < NS; p++) {
        int end = off[p] + 2 * nn[p];
        for (int i = off[p]; i < end; i += 2) {
          cnt[p] += al[i] + al[i + 1];
          het[p] += al[i] != al[i + 1];
        }
        sc_ += cnt[p];
        for (int i = end, j = 0; i < off[p + 1]; i += 2, j++) {
          int g = al[i] + al[i + 1];
          if (p == SRC1) {
            pu += g;
          }
          if (j < four[p]) {
            pp += g;
          }
        }
      }
      double q = (double)sc_ / nca;
      if (q > .5) {
        q = 1 - q;
      }
      if (q < maf) {
        continue;
      }
      unsigned char *w = buf + 12L * ns++;
      for (int p = 0; p < NS; p++) {
        w[p] = cnt[p];
        w[5 + p] = het[p];
      }
      w[10] = pu;
      w[11] = pp;
    }
    fwrite(&ns, 4, 1, stdout);
    fwrite(buf, 12, ns, stdout);
    fflush(stdout);
  }
  return 0;
}
