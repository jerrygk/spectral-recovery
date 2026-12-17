/* Independent exact verifier (C + GMP).
 * Checks (a) every listed array A+B ⊆ squares, and (b) every k-sample collision identity
 *   sum_j w_j * (sqrt(m_j + t^2) - t) == 0   for each sample t  (r = t^2/4),
 * and (c) the one-sample collisions on eleven and eight vertices, class by squarefree class,
 * all in arbitrary precision.
 * build: cc -O2 -I/opt/homebrew/include -L/opt/homebrew/lib -o verify_gmp verify_gmp.c -lgmp
 */
#include <stdio.h>
#include <gmp.h>

static int all_square(const char **A, int na, const char **B, int nb) {
    mpz_t a, b, s; mpz_inits(a, b, s, NULL); int ok = 1;
    for (int i = 0; i < na; i++) for (int j = 0; j < nb; j++) {
        mpz_set_str(a, A[i], 10); mpz_set_str(b, B[j], 10); mpz_add(s, a, b);
        if (!mpz_perfect_square_p(s)) ok = 0;
    }
    mpz_clears(a, b, s, NULL); return ok;
}

/* returns 1 iff identity holds at every t; prints the sums */
static int collision(const char **M, const char **W, int n, const char **T, int k) {
    mpz_t m, w, t, t2, y, acc, term; mpz_inits(m, w, t, t2, y, acc, term, NULL); int ok = 1;
    for (int l = 0; l < k; l++) {
        mpz_set_str(t, T[l], 10); mpz_mul(t2, t, t); mpz_set_ui(acc, 0);
        for (int j = 0; j < n; j++) {
            mpz_set_str(m, M[j], 10); mpz_set_str(w, W[j], 10);
            mpz_add(y, m, t2);
            if (!mpz_perfect_square_p(y)) { ok = 0; }
            mpz_sqrt(y, y); mpz_sub(term, y, t); mpz_mul(term, term, w); mpz_add(acc, acc, term);
        }
        gmp_printf("    t = %Zd (r = t^2/4):  sum = %Zd\n", t, acc);
        if (mpz_sgn(acc) != 0) ok = 0;
    }
    mpz_clears(m, w, t, t2, y, acc, term, NULL); return ok;
}

/* Equal pendant-decorated energies at one sample r: sum sqrt(a + 4r) over two squared spectra.
   Each a + 4r is written as s y^2 with s squarefree; by Besicovitch the two sums agree exactly
   when the integer coefficients of every sqrt(s) agree. Prints them and returns 1 if they do. */
static int one_sample(const long *G, const long *H, int n, long r) {
    long cls[64] = {0}, coefG[64] = {0}, coefH[64] = {0}; int nc = 0;
    for (int side = 0; side < 2; side++) for (int i = 0; i < n; i++) {
        long v = (side ? H[i] : G[i]) + 4 * r, s = 1, y = 1, x = v;
        for (long p = 2; p * p <= x; p++) { int e = 0; while (x % p == 0) { x /= p; e++; } for (int k = 0; k < e / 2; k++) y *= p; if (e % 2) s *= p; }
        s *= x;                         /* v = s * y^2 with s squarefree */
        int c = 0; while (c < nc && cls[c] != s) c++; if (c == nc) cls[nc++] = s;
        if (side) coefH[c] += y; else coefG[c] += y;
    }
    int ok = 1;
    for (int c = 0; c < nc; c++) { printf("    class sqrt(%ld): G %ld, H %ld\n", cls[c], coefG[c], coefH[c]); if (coefG[c] != coefH[c]) ok = 0; }
    return ok;
}

int main(void) {
    const char *A54[] = {"46656","321489","1272384","3415104","30206016"};
    const char *B54[] = {"0","1198800","2695680","22269520"};
    const char *A64[] = {"8928144","18974736","33489369","124634896","290566116","573506704"};
    const char *B64[] = {"0","16594560","137675520","1202947200"};
    const char *Aus[4][5] = {{"0","648000","5869125","17155125","109763424"},
                             {"0","274833","1225728","3368448","30159360"},
                             {"0","2254336","9945936","29904336","779175936"},
                             {"0","7441200","20254000","53406000","262652544"}};
    const char *Bus[4][4] = {{"108900","864900","16080100","45239076"},
                             {"46656","1245456","2742336","22316176"},
                             {"71289","2585664","16064064","24206400"},
                             {"176400","6734025","13571856","19184400"}};
    printf("(5,4) Levinstein #1 : %s\n", all_square(A54,5,B54,4) ? "all 20 sums square" : "FAIL");
    printf("(6,4) Levinstein    : %s\n", all_square(A64,6,B64,4) ? "all 24 sums square" : "FAIL");
    for (int i = 0; i < 4; i++)
        printf("(5,4) re-found #%d   : %s\n", i+1, all_square(Aus[i],5,Bus[i],4) ? "all 20 sums square" : "FAIL");


    /* three primitive (5,4) arrays beyond max X <= 40000, standard form A = X^2, B = {0} u D */
    const char *N1A[] = {"324","38340864","64770304","1284290569","2354966784"}, *N1B[] = {"0","35069760","151437312","374886720"};
    const char *N2A[] = {"518400","19713600","53582400","107744400","1795386384"}, *N2B[] = {"0","21760000","96602625","245846016"};
    const char *N3A[] = {"1742400","8433216","60140025","183873600","2385345600"}, *N3B[] = {"0","12911184","70848000","356224000"};
    printf("new (5,4) #1        : %s\n", all_square(N1A,5,N1B,4) ? "all 20 sums square" : "FAIL");
    printf("new (5,4) #2        : %s\n", all_square(N2A,5,N2B,4) ? "all 20 sums square" : "FAIL");
    printf("new (5,4) #3        : %s\n", all_square(N3A,5,N3B,4) ? "all 20 sums square" : "FAIL");

    /* three primitive (6,4) arrays from the GPU search with t <= 200000, standard form */
    const char *P1A[] = {"43388569","515971225","3208656025","17847624025","39682632025","74482597225"},
               *P1B[] = {"0","670142375","9814718375","35568830375"};
    const char *P2A[] = {"45158400","251381025","722534400","2064793600","4831640100","16715904100"},
               *P2B[] = {"0","1396410624","4138344000","19532448000"};
    const char *P3A[] = {"2294218404","3646952100","12881796004","38883896100","145467485604","258480728100"},
               *P3B[] = {"0","3642792300","18579385125","36981093996"};
    printf("new (6,4) #1        : %s\n", all_square(P1A,6,P1B,4) ? "all 24 sums square" : "FAIL");
    printf("new (6,4) #2        : %s\n", all_square(P2A,6,P2B,4) ? "all 24 sums square" : "FAIL");
    printf("new (6,4) #3        : %s\n", all_square(P3A,6,P3B,4) ? "all 24 sums square" : "FAIL");
    /* One-sample collisions at r = 1, checked class by squarefree class.
       11 vertices: G = K_{3,4} + 2K_2, squared spectrum {12,12,1,1,1,1,0^5};
                    H = K_{2,8} + K_1,  squared spectrum {16,16,0^9}.
       8 vertices:  G = two diamonds joined by two edges, squared spectrum {9,5,5,1^5};
                    H = K_{3,4} with a perfect matching on its four-vertex side, plus K_1,
                        squared spectrum {16,9,1,1,1,0,0,0}. */
    long G11[] = {12,12,1,1,1,1,0,0,0,0,0}, H11[] = {16,16,0,0,0,0,0,0,0,0,0};
    long G8[] = {9,5,5,1,1,1,1,1}, H8[] = {16,9,1,1,1,0,0,0};
    printf("11-vertex one-sample collision (r = 1):\n");
    int o11 = one_sample(G11, H11, 11, 1);
    printf("  identity %s\n", o11 ? "holds exactly" : "FAIL");
    printf("8-vertex one-sample collision (r = 1):\n");
    int o8 = one_sample(G8, H8, 8, 1);
    printf("  identity %s\n", o8 ? "holds exactly" : "FAIL");

    const char *M2[] = {"33","105","273"}, *W2[] = {"5","-4","1"}, *T2[] = {"4","16"};
    const char *M3[] = {"1845","9405","31680","131040"}, *W3[] = {"-1312","1848","-968","135"}, *T3[] = {"2","54","306"};
    const char *M4[] = {"10046592","24561225","115706752","281637972","564578560"};
    const char *W4[] = {"40998573","-38799264","15325992","-7643020","1653309"};
    const char *T4[] = {"2988","5052","12108","34812"};
    printf("2-sample collision:\n"); int c2 = collision(M2,W2,3,T2,2);
    printf("3-sample collision:\n"); int c3 = collision(M3,W3,4,T3,3);
    printf("4-sample collision:\n"); int c4 = collision(M4,W4,5,T4,4);
    printf("collision identities hold: k=2 %d, k=3 %d, k=4 %d\n", c2, c3, c4);
    return !(c2 && c3 && c4 && o11 && o8);
}
