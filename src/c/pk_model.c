/*
 * pk_model.c — C port of the propofol induction PK/PD engine (Eleveld 2018).
 *
 * 1:1 port of:
 *   js/models.js            (EleveldModelConstants, Patient covariates, PKParameters)
 *   js/eleveld-pk-pd.js     (EleveldPKPDCalculator: FFM, calculatePKParameters, ke0)
 *   js/induction-engine.js  (updateSystemStateRK4)
 *
 * Reference: Eleveld DJ et al. Br J Anaesth 2018;121(5):942-959
 *            (incl. Corrigendum, Q2_ref theta[5] = 1.75).
 *
 * The algorithms and constants are preserved verbatim. Only language-level
 * adaptations are made (no classes; a libm-free exp() — see pexp).
 */
#include "pk_model.h"
#include <math.h>

/* ---- Eleveld 2018 PK model constants (theta, Table 2) ------------------- */
#define TH1   6.28      /* V1_ref [L] */
#define TH2   25.5      /* V2_ref [L] */
#define TH3   273.0     /* V3_ref [L] */
#define TH4   1.79      /* CL_ref (male) [L/min] */
#define TH5   1.75      /* Q2_ref [L/min] (Corrigendum) */
#define TH6   1.11      /* Q3_ref [L/min] */
#define TH8   42.3      /* CL maturation E50 [weeks] */
#define TH9   9.06      /* CL maturation slope */
#define TH10  (-0.0156) /* smaller V2 with age */
#define TH11  (-0.00286)/* lower CL with age (opioids) */
#define TH12  33.6      /* weight for 50% of maximal V1 [kg] */
#define TH13  (-0.0138) /* smaller V3 with age (opioids) */
#define TH14  68.3      /* maturation of Q3 [weeks] */
#define TH15  2.10      /* CL_ref (female) [L/min] */
#define TH16  1.30      /* higher Q2 for maturation of Q3 */

/* ---- Eleveld 2018 PD model constants (pd_theta, Table 3) ---------------- */
#define PD2   0.146     /* ke0 for arterial samples [1/min] */

#define WGT_REF  70.0   /* kg */
#define AGE_REF  35.0   /* years */

/* ======================================================================== *
 * exp() with NO libm call.
 *
 * On the Pebble Time 2, newlib's double-precision __ieee754_exp faults on this
 * loader (a constant-table `ldrd` load). pow() survives — its general path
 * computes exp/log inline rather than calling the standalone routine — so the
 * many pow() calls below are fine, but the direct exp() in the ageing/opioid
 * factors is not. This range-reduction + Taylor implementation uses only
 * + - * / and a float->int convert, all confirmed to work on-device, and
 * matches libm exp() to full double precision over the small arguments the
 * Eleveld covariate functions produce (|x| < ~1.5).
 * ======================================================================== */
static double pexp(double x) {
    const double LN2     = 0.69314718055994530942;
    const double INV_LN2 = 1.44269504088896340736;
    int k = (int)(x * INV_LN2 + (x >= 0.0 ? 0.5 : -0.5));   /* round to nearest */
    double r = x - (double)k * LN2;                          /* |r| <= ln2/2 */
    double term = 1.0, sum = 1.0;
    for (int i = 1; i <= 16; i++) {                          /* Taylor for exp(r) */
        term *= r / (double)i;
        sum += term;
    }
    double p = 1.0;                                          /* 2^k */
    if (k >= 0) for (int i = 0; i < k;  i++) p *= 2.0;
    else        for (int i = 0; i < -k; i++) p *= 0.5;
    return sum * p;
}

/* ======================================================================== *
 * Patient covariates (js/models.js Patient getters)
 * ======================================================================== */
static double calc_bmi(double weight, double height) {
    double hm = height / 100.0;
    return weight / (hm * hm);
}

/* pma: post-menstrual age in weeks = age*52 + 40 (adults). */
static double calc_pma(double age) {
    return age * 52.0 + 40.0;
}

/* Fat-free mass, Al-Sallami (eleveld-pk-pd.js calculateFFM).
   Note: term3 uses weight/height with height in cm, exactly as the source. */
static double calc_ffm(double age, double weight, double height, int sex) {
    double bmi = calc_bmi(weight, height);
    if (age < 2.0) {
        return weight * 0.82;
    }
    if (sex == PK_SEX_MALE) {
        double term1 = (0.88 * 9270.0 * weight) / (6680.0 + 216.0 * bmi);
        double term2 = (1.0 - 0.88) / (1.0 + pow(age / 13.4, -12.7));
        double term3 = 1.11 * weight - 128.0 * pow(weight / height, 2.0);
        return term1 + term2 * term3;
    } else {
        double term1 = (1.11 * 9270.0 * weight) / (8780.0 + 244.0 * bmi);
        double term2 = (1.0 - 1.11) / (1.0 + pow(age / 7.1, -1.1));
        double term3 = 1.07 * weight - 148.0 * pow(weight / height, 2.0);
        return term1 + term2 * term3;
    }
}

/* FFM for the reference individual (35 y, 70 kg, 170 cm, male) —
   js/models.js Patient.ffm_ref. */
static double calc_ffm_ref(void) {
    double bmi_ref = 70.0 / (1.7 * 1.7);
    double term1 = (0.88 * 9270.0 * 70.0) / (6680.0 + 216.0 * bmi_ref);
    double term2 = (1.0 - 0.88) / (1.0 + pow(35.0 / 13.4, -12.7));
    double term3 = 1.11 * 70.0 - 128.0 * pow(70.0 / 170.0, 2.0);
    return term1 + term2 * term3;
}

/* ======================================================================== *
 * Eleveld helper functions (eleveld-pk-pd.js)
 * ======================================================================== */
static double f_sigmoid(double x, double E50, double lambda) {
    double xl = pow(x, lambda);
    return xl / (xl + pow(E50, lambda));
}
static double f_ageing(double x, double age) {
    return pexp(x * (age - AGE_REF));
}
static double f_opiates(double x, double age, int opioid) {
    return opioid == PK_OPIOID_YES ? pexp(x * age) : 1.0;
}

/* ======================================================================== *
 * PK parameters (eleveld-pk-pd.js calculatePKParameters)
 * ======================================================================== */
static void calc_pk_params(double age, double weight, double height,
                           int sex, int opioid, PKParams *p) {
    double ffm = calc_ffm(age, weight, height, sex);
    double ffm_ref = calc_ffm_ref();
    double pma = calc_pma(age);

    p->FFM = ffm;

    /* Volumes */
    double f_central_wgt     = f_sigmoid(weight,  TH12, 1.0);
    double f_central_wgt_ref = f_sigmoid(WGT_REF, TH12, 1.0);
    p->V1 = TH1 * (f_central_wgt / f_central_wgt_ref);
    p->V2 = TH2 * (weight / WGT_REF) * f_ageing(TH10, age);
    p->V3 = TH3 * (ffm / ffm_ref) * f_opiates(TH13, age, opioid);

    /* Clearances */
    double f_CLmat     = f_sigmoid(pma, TH8, TH9);
    double f_CLmat_ref = f_sigmoid((AGE_REF * 52.0) + 40.0, TH8, TH9);
    double CL_base = (sex == PK_SEX_MALE) ? TH4 : TH15;
    p->CL = CL_base * pow(weight / WGT_REF, 0.75)
            * (f_CLmat / f_CLmat_ref) * f_opiates(TH11, age, opioid);

    double f_Q3mat     = f_sigmoid(pma, TH14, 1.0);
    double f_Q3mat_ref = f_sigmoid((AGE_REF * 52.0) + 40.0, TH14, 1.0);
    p->Q2 = TH5 * pow(p->V2 / TH2, 0.75) * (1.0 + TH16 * (1.0 - f_Q3mat));
    p->Q3 = TH6 * pow(p->V3 / TH3, 0.75) * (f_Q3mat / f_Q3mat_ref);
}

/* ======================================================================== *
 * Micro rate constants (js/models.js PKParameters getters)
 * ======================================================================== */
static void calc_rate_constants(PKParams *p) {
    p->k10 = p->CL / p->V1;
    p->k12 = p->Q2 / p->V1;
    p->k21 = p->Q2 / p->V2;
    p->k13 = p->Q3 / p->V1;
    p->k31 = p->Q3 / p->V3;
}

/* ke0 (eleveld-pk-pd.js calculatePDParameters): arterial ke0 scaled by weight.
   ke0 = pd_theta[2] * (weight/70)^(-0.25). */
static double calc_ke0(double weight) {
    return PD2 * pow(weight / WGT_REF, -0.25);
}

/* ======================================================================== *
 * Public API
 * ======================================================================== */
bool pk_inputs_valid(double age, double weight, double height,
                     int sex, int opioid) {
    if (age < 1 || age > 100) return false;
    if (weight < 3.0 || weight > 200.0) return false;
    if (height < 70.0 || height > 220.0) return false;
    if (sex != 0 && sex != 1) return false;
    if (opioid != 0 && opioid != 1) return false;
    return true;
}

bool pk_calculate(double age, double weight, double height,
                  int sex, int opioid, PKParams *out) {
    if (!pk_inputs_valid(age, weight, height, sex, opioid)) return false;

    calc_pk_params(age, weight, height, sex, opioid, out);
    calc_rate_constants(out);
    out->ke0 = calc_ke0(weight);
    return true;
}

void pk_rk4_step(SimState *s, const PKParams *p,
                 double continuous_rate, double dt) {
    double k10 = p->k10, k12 = p->k12, k13 = p->k13;
    double k21 = p->k21, k31 = p->k31, ke0 = p->ke0, V1 = p->V1;

    /* derivative closure expressed inline for each RK4 stage */
    #define DERIV(st, d) do {                                                  \
        double plasma = (st).a1 / V1;                                          \
        (d).a1 = continuous_rate - (k10 + k12 + k13) * (st).a1                 \
                 + k21 * (st).a2 + k31 * (st).a3;                              \
        (d).a2 = k12 * (st).a1 - k21 * (st).a2;                                \
        (d).a3 = k13 * (st).a1 - k31 * (st).a3;                                \
        (d).ce = ke0 * (plasma - (st).ce);                                     \
    } while (0)

    SimState k1, k2, k3, k4, tmp;

    DERIV(*s, k1);

    tmp.a1 = s->a1 + 0.5 * dt * k1.a1;
    tmp.a2 = s->a2 + 0.5 * dt * k1.a2;
    tmp.a3 = s->a3 + 0.5 * dt * k1.a3;
    tmp.ce = s->ce + 0.5 * dt * k1.ce;
    DERIV(tmp, k2);

    tmp.a1 = s->a1 + 0.5 * dt * k2.a1;
    tmp.a2 = s->a2 + 0.5 * dt * k2.a2;
    tmp.a3 = s->a3 + 0.5 * dt * k2.a3;
    tmp.ce = s->ce + 0.5 * dt * k2.ce;
    DERIV(tmp, k3);

    tmp.a1 = s->a1 + dt * k3.a1;
    tmp.a2 = s->a2 + dt * k3.a2;
    tmp.a3 = s->a3 + dt * k3.a3;
    tmp.ce = s->ce + dt * k3.ce;
    DERIV(tmp, k4);

    s->a1 += (dt / 6.0) * (k1.a1 + 2.0 * k2.a1 + 2.0 * k3.a1 + k4.a1);
    s->a2 += (dt / 6.0) * (k1.a2 + 2.0 * k2.a2 + 2.0 * k3.a2 + k4.a2);
    s->a3 += (dt / 6.0) * (k1.a3 + 2.0 * k2.a3 + 2.0 * k3.a3 + k4.a3);
    s->ce += (dt / 6.0) * (k1.ce + 2.0 * k2.ce + 2.0 * k3.ce + k4.ce);

    if (s->a1 < 0.0) s->a1 = 0.0;
    if (s->a2 < 0.0) s->a2 = 0.0;
    if (s->a3 < 0.0) s->a3 = 0.0;
    if (s->ce < 0.0) s->ce = 0.0;

    #undef DERIV
}

double pk_plasma_conc(const SimState *s, const PKParams *p) {
    return s->a1 / p->V1;
}
