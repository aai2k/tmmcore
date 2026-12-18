/*
 * Coherent reflection ellipsometry. Included by derivatives.c to share its
 * scaled products and analytic complex reflection derivatives. Macleod,
 * Thin-Film Optical Filters, 5th ed., Eq. 14.17 (p. 554) and Eq. 16.2
 * (p. 609). Our p amplitude is tangential, so rho = -rp/rs.
 */

/* Output convention and caller-owned buffers at the current wavelength. */
typedef struct {
    int convention;
    double *base, *dPsiDd, *dDeltaDd;
} ellipsometry_output;

static void ellipsometry_nan(ellipsometry_output out, int samples, int count) {
    fill_nan(out.base, 2 * samples);
    if (out.dPsiDd) fill_nan(out.dPsiDd, count);
    if (out.dDeltaDd) fill_nan(out.dDeltaDd, count);
}

/* Project dr onto r/|r|. The real part is d|r| and the imaginary part is
 * |r| d(arg r). Store the s terms in the two output arrays until the p pass.
 * The scaled derivative of atan2(p, s) avoids squaring tiny magnitudes. */
static void ellipsometry_slopes(const deriv_stack *s, const stack_response *resp, int pol,
                                const double *mag, ellipsometry_output out) {
    double magnitude = mag[pol];
    cx unit = cmk(resp->r.re / magnitude, -resp->r.im / magnitude);
    double norm = pol ? hypot(mag[0], mag[1]) : 1.0;
    double sign = out.convention == 1 ? -1.0 : 1.0;
    for (int k = 0; k < s->N; k++) {
        cx dr = reflection_derivative(resp, layer_over_den(s, resp, k));
        cx projected = cmul(unit, dr);
        double dPhase = projected.im / magnitude;
        if (pol == 0) {
            out.dPsiDd[k] = projected.re;
            out.dDeltaDd[k] = dPhase;
        } else {
            out.dPsiDd[k] = ((mag[0] / norm) * projected.re - (mag[1] / norm) * out.dPsiDd[k])
                            / norm * (180.0 / PI);
            out.dDeltaDd[k] = sign * (dPhase - out.dDeltaDd[k]) * (180.0 / PI);
        }
    }
}

/* For a uniform medium Snell's law can leave round-off in the reflected
 * amplitudes at oblique incidence. Identify the exact zero by index equality,
 * preserving arbitrarily weak reflections from a genuine interface. */
static int ellipsometry_uniform(const deriv_request *q) {
    if (q->n0.re != q->ns.re || q->n0.im != q->ns.im) return 0;
    for (int k = 0; k < q->N; k++) {
        const double *layer = q->layers + 3 * k;
        if (!(layer[2] > 0.0)) continue;
        if (layer[0] != q->n0.re || layer[1] != q->n0.im) return 0;
    }
    return 1;
}

static void ellipsometry_at(deriv_request q, deriv_stack *scratch, ellipsometry_output out) {
    if (ellipsometry_uniform(&q)) {
        ellipsometry_nan(out, 1, q.N);
        return;
    }
    cx r[2];
    double mag[2];
    int regular = 1;
    for (int pol = 0; pol < 2; pol++) {
        stack_response resp;
        if (scratch) {
            q.pol = pol;
            deriv_stack_prepare(&q, scratch);
            resp = stack_response_of(scratch);
            r[pol] = resp.r;
        } else {
            optics_ray ray = optics_boundaries(q.lambda_nm, q.theta_deg, pol, q.n0, q.ns);
            r[pol] = optics_reflection(&ray, q.layers, q.N, NULL, NULL);
        }
        mag[pol] = hypot(r[pol].re, r[pol].im);
        regular = regular && mag[pol] > 0.0 && isfinite(mag[pol]);
        if (regular && scratch) {
            ellipsometry_slopes(scratch, &resp, pol, mag, out);
        }
    }
    if (!regular) {
        ellipsometry_nan(out, 1, q.N);
        if (mag[0] == 0.0 && mag[1] > 0.0 && isfinite(mag[1])) out.base[0] = 90.0;
        if (mag[1] == 0.0 && mag[0] > 0.0 && isfinite(mag[0])) out.base[0] = 0.0;
        return;
    }
    out.base[0] = atan2(mag[1], mag[0]) * (180.0 / PI);
    double phase = atan2(r[1].im, r[1].re) - atan2(r[0].im, r[0].re);
    double delta = phase * (180.0 / PI) + 180.0;
    if (out.convention == 1) delta = -delta;
    out.base[1] = fmod(fmod(delta, 360.0) + 360.0, 360.0);
}
