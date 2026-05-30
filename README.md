# Propofol Induction — Propofol effect-site concentration predictor (Pebble Time 2)

A Pebble watchapp that predicts the **effect-site concentration (Ce)** of
propofol in real time during anaesthetic induction, and records the
concentration at loss of consciousness (LOC).

Ported from the induction module of the web app `propofol_TCI_TIVA`, mirroring
the [remimazolam Pebble port](https://github.com/ysuzuki1978/remimazolam-pebble-induction).
The pharmacokinetic/dynamic engine — the Eleveld 2018 model, ke0, and the RK4
effect-site integration — is reproduced **to machine precision on the host**
(see [Validation](#validation)), per the requirement that the concentration
calculation must not be altered.

> ## ⚠️ Disclaimer — research / educational use only
>
> **This software is provided for research and educational purposes only. It is
> NOT a medical device, is NOT approved by any regulatory authority, and must
> NOT be used for clinical decision-making, diagnosis, treatment, or patient
> care.** Effect-site concentrations are model predictions and may differ from
> real concentrations. The author accepts **no responsibility or liability**
> for any use of this software. It is distributed **WITHOUT ANY WARRANTY**. Use
> entirely at your own risk. See [LICENSE](LICENSE) and
> [DISCLAIMER.md](DISCLAIMER.md).

## What it does

1. **Patient form** — enter Age, Weight, Height, Sex, Opioid co-administration
   (yes/no) and the induction bolus (mg). Values persist across launches.
2. **Start** — initialises the central compartment with the bolus and advances
   the 3-compartment PK + effect-site ODE by RK4 every 0.6 s (one tick =
   exactly 0.6 s of simulated time, matching the original engine).
3. **Live display** — large effect-site Ce (µg/mL), the ke0 in use, elapsed
   time, and plasma Cp.
4. **LOC** — press SELECT at loss of consciousness to record Ce and the elapsed
   time.

Buttons in the run window: **SELECT** = record LOC · **UP** = pause/resume ·
**BACK** = return to the form.

## Screenshots

Captured on the Pebble Time 2 (`emery`) emulator.

| Patient form | Opioid & bolus | Live prediction | LOC recorded |
|:---:|:---:|:---:|:---:|
| <img src="screenshots/input_form.png" width="190"> | <img src="screenshots/input_opioid.png" width="190"> | <img src="screenshots/run_ke0.png" width="190"> | <img src="screenshots/run_loc.png" width="190"> |
| Age / Weight / Height / Sex | Opioid co-admin · Bolus (mg) | Ce, ke0 in use, time, Cp | Ce & time at loss of consciousness |

## Scientific basis

The pharmacokinetic/dynamic model, the effect-site rate constant ke0, and the
parameters are from the published Eleveld general-purpose propofol model:

> Eleveld DJ, Colin P, Absalom AR, Struys MMRF. Pharmacokinetic–pharmacodynamic
> model for propofol for broad application in anaesthesia and sedation.
> *Br J Anaesth.* 2018;121(5):942–959 (incl. Corrigendum, *Br J Anaesth.*
> 2018;121(2):519).

Published pharmacokinetic models (equations and parameters) are scientific
facts and are implemented here as such. Please cite the original paper. This
project is an independent implementation and is not affiliated with or endorsed
by the model's authors.

Notes on the implementation:

- Fat-free mass uses the **Al-Sallami** equation (with the paediatric
  simplification FFM ≈ 0.82·weight below 2 years).
- ke0 is the **arterial** value, weight-scaled: `ke0 = 0.146·(weight/70)^-0.25`
  (a closed form — no root finding is required, unlike the remimazolam port).
- Opioid co-administration adjusts CL and V3 via the model's opioid factors.
- Only Ce is displayed; the Eleveld BIS sub-model is not shown in this version.

## Build & run

Requires the Pebble SDK (`pebble-tool`). This project targets **emery**
(Pebble Time 2) and **basalt**.

```sh
pebble build
pebble install --emulator emery      # run in the emulator
pebble install --phone <ip>          # install to a paired watch/phone
pebble logs --phone <ip>             # view APP_LOG output
```

Active SDK during development: 4.9.169 (arm-none-eabi-gcc 14.2).

## Validation

`validation/` proves the C port reproduces the original JavaScript engine:

```sh
bash validation/run_validation.sh
```

- `reference_gen.js` drives the **original** Eleveld engine (frozen copies of
  `models.js`, `eleveld-pk-pd.js`, `induction-engine.js`) over 8
  representative/boundary patients × 21 timepoints and emits `reference_data.h`.
- `test_pk_model.c` compiles `src/c/pk_model.c` on the host and compares ke0,
  the PK parameters, and the Cp/Ce time series against those golden values.
  Result: **ke0 exact, Cp/Ce within ~4e-15 µg/mL** of the JS engine.

## ke0 and the libm constraint on Pebble Time 2 hardware

The Cortex-M33 has a single-precision FPU only; `double` is soft-float. newlib's
double-precision `__ieee754_exp` **faults on this loader** — it loads its
constant table with an `ldrd` instruction that faults (the same failure class
documented in the remimazolam port for `__ieee754_sqrt`). `pow()` survives
because its general path computes exp/log inline and never calls the standalone
routine.

The Eleveld covariate functions (ageing, opioid factors, Ce50) call `exp()`
directly. This port therefore provides a **libm-free `exp()`** (range reduction
+ Taylor series, `+ − × ÷` and a float→int convert only). The binary contains
**no** `__ieee754_exp/sqrt/log` calls; the many `pow()` calls are kept since
`pow` works on-device. Eleveld's closed-form ke0 needs no square root or root
finding, so this port avoids the cubic-solver gymnastics the remimazolam port
required. The algorithm is unchanged and matches the JS engine on the host to
machine precision.

## Project layout

```
src/c/pk_model.{c,h}   Eleveld PK/PD + ke0 + RK4 core — platform-independent, math.h only
src/c/fmt.{c,h}        float/time formatting (Pebble snprintf lacks %f)
src/c/ui_input.c       patient/bolus form (MenuLayer + NumberWindow)
src/c/ui_run.c         real-time Ce display + LOC recording (app_timer)
src/c/main.c           entry point, shared state, persistence
src/c/app.h            shared types and window navigation
validation/            host validation harness (see above)
```

## Version

Current: **v1.0.0**. See [CHANGELOG.md](CHANGELOG.md).

## License

[MIT](LICENSE) © 2026 Yasuyuki Suzuki. Provided WITHOUT WARRANTY; see the
disclaimer above and [DISCLAIMER.md](DISCLAIMER.md).
