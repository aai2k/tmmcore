/* SIMD equivalents of the complex arithmetic, Snell and phase helpers in
 * tmm_internal.h. Included by rta_complex.h for each lane width. */
typedef struct { V re, im; } FN(_cx);

static TARGET inline FN(_cx) FN(_cadd)(FN(_cx) a, FN(_cx) b) {
    FN(_cx) sum = { ADD(a.re, b.re), ADD(a.im, b.im) };
    return sum;
}

static TARGET inline FN(_cx) FN(_cmul)(FN(_cx) a, FN(_cx) b) {
    FN(_cx) z = { SUB(MUL(a.re, b.re), MUL(a.im, b.im)), ADD(MUL(a.re, b.im), MUL(a.im, b.re)) };
    return z;
}

static TARGET inline V FN(_norm2)(FN(_cx) a) {
    return ADD(MUL(a.re, a.re), MUL(a.im, a.im));
}

static TARGET inline FN(_cx) FN(_cdiv)(FN(_cx) a, FN(_cx) b) {
    V den = FN(_norm2)(b);
    FN(_cx) z = { DIV(ADD(MUL(a.re, b.re), MUL(a.im, b.im)), den),
                  DIV(SUB(MUL(a.im, b.re), MUL(a.re, b.im)), den) };
    return z;
}

/* The same polar square root as csqrt_, including the branch at negative
 * real arguments. Only the transcendental calls need scalar lanes. */
static TARGET inline FN(_cx) FN(_root)(FN(_cx) z) {
    V r = SQRT(SQRT(FN(_norm2)(z)));
    if (ALL_LE(SPLAT(DBL_MIN), z.re) && ALL_LE(ABS(z.im), SPLAT(0.0))) {
        FN(_cx) result = { r, z.im };
        return result;
    }
    double re[LANES], im[LANES];
    STORE(re, z.re); STORE(im, z.im);
    for (int j = 0; j < LANES; ++j) {
        double angle = atan2(im[j], re[j]) / 2.0;
        re[j] = cos(angle);
        im[j] = sin(angle);
    }
    FN(_cx) result = { MUL(r, LOAD(re)), MUL(r, LOAD(im)) };
    return result;
}

/* Macleod, 5th ed., pp. 379-380, Eqs. 10.4-10.7. Use the real incident
 * invariant and the positive-k convention of tmm_internal.h. Leave the
 * grazing correction and the exact critical-angle limit to the scalar code. */
static TARGET inline int FN(_snell)(const FN(_rays) *rays, FN(_cx) n, FN(_cx) *angle) {
    V norm = FN(_norm2)(n);
    if (!ALL_LE(SPLAT(DBL_MIN), norm) || !ALL_LE(norm, SPLAT(DBL_MAX))) return 0;
    FN(_cx) one = { SPLAT(1.0), SPLAT(0.0) };
    *angle = one;
    if (rays->normal) return 1;
    if (!ALL_LE(rays->room, ABS(SUB(norm, rays->nr2)))) return 0;
    FN(_cx) transverse = { rays->transverse, SPLAT(0.0) };
    FN(_cx) s = FN(_cdiv)(transverse, n);
    FN(_cx) square = FN(_cmul)(s, s);
    FN(_cx) q = { SUB(one.re, square.re), SUB(one.im, square.im) };
    *angle = FN(_root)(q);
    return ALL_LE(SPLAT(DBL_MIN), FN(_norm2)(*angle));
}

static TARGET inline int FN(_trig)(FN(_cx) delta, FN(_cx) *cosine, FN(_cx) *sine) {
    /* Resume at this film if layerPhase must carry a separate log scale. */
    if (!ALL_LE(ABS(delta.im), SPLAT(MAX_IM_DELTA)) || !ALL_LE(ABS(delta.re), SPLAT(DBL_MAX))) return 0;
    V cs, sn;
    FN(_sincos)(delta.re, &cs, &sn);
    V ch = SPLAT(1.0), sh = delta.im;
    if (!ALL_LE(ABS(delta.im), SPLAT(0.0))) {
        double loss[LANES], c[LANES], s[LANES];
        STORE(loss, delta.im);
        for (int j = 0; j < LANES; ++j) {
            c[j] = cosh(loss[j]);
            s[j] = sinh(loss[j]);
        }
        ch = LOAD(c); sh = LOAD(s);
    }
    cosine->re = MUL(cs, ch);
    cosine->im = MUL(MUL(SPLAT(-1.0), sn), sh);
    sine->re = MUL(sn, ch);
    sine->im = MUL(cs, sh);
    return 1;
}

typedef struct { FN(_cx) n, angle, cosine, sine; } FN(_complex_phase);

static TARGET inline int FN(_complex_propagation)(const FN(_rays) *rays, const double *nk,
                                                  double d, FN(_complex_phase) *phase) {
    double re[LANES], im[LANES];
    for (int j = 0; j < LANES; ++j) {
        re[j] = nk[2 * j];
        im[j] = nk[2 * j + 1];
    }
    phase->n.re = LOAD(re);
    phase->n.im = LOAD(im);
    if (!FN(_snell)(rays, phase->n, &phase->angle)) return 0;
    FN(_cx) scale = { MUL(rays->k0, SPLAT(d)), SPLAT(0.0) };
    FN(_cx) delta = FN(_cmul)(FN(_cmul)(phase->n, scale), phase->angle);
    return FN(_trig)(delta, &phase->cosine, &phase->sine);
}
