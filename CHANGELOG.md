# Changelog

All notable changes to this project are documented here. The format is based on
[Keep a Changelog](https://keepachangelog.com/), and this project adheres to
[Semantic Versioning](https://semver.org/).

## [1.0.0] — 2026-05-30

First release.

### Added
- Real-time propofol effect-site concentration (Ce) predictor for Pebble Time 2
  (`emery`) and Pebble Time (`basalt`), ported from the propofol_TCI_TIVA web
  app and mirroring the remimazolam Pebble port.
- Patient/bolus input form (Age, Weight, Height, Sex, Opioid co-administration,
  bolus in mg) with persistence across launches. Eleveld input ranges
  (age 1–100 incl. paediatric, weight 3–200 kg).
- Run window: live Ce (µg/mL), ke0 in use, elapsed time, plasma Cp; SELECT
  records the concentration at loss of consciousness (LOC).
- Faithful C port of the Eleveld 2018 PK/PD model: Al-Sallami fat-free mass,
  covariate PK parameters (sigmoid maturation, ageing and opioid factors),
  weight-scaled arterial ke0 = 0.146·(weight/70)^-0.25, and RK4 effect-site
  integration (dt = 0.01 min).
- libm-free `exp()` (range reduction + Taylor) so the covariate functions run on
  Pebble Time 2 hardware, where newlib's double-precision `__ieee754_exp` faults
  on its constant-table `ldrd` load. `pow()` is retained (it works on-device).
  No `__ieee754_exp/sqrt/log` calls remain in the binary.
- Host validation harness driving the original Eleveld JS engine to golden
  values and comparing the C port: ke0 exact, Cp/Ce within ~4e-15 µg/mL.
- MIT license, medical disclaimer, and documentation.

[1.0.0]: https://github.com/ysuzuki1978/propofol-pebble-induction/releases/tag/v1.0.0
