# Saturation-scale table generator

`generate_qs_table` computes the table of the nuclear saturation scale $Q_s^2(T, y)$ that IP-Glasma reads (input `nucleusQsTableFileName`, default `qs2Adj_vs_Tp_vs_Y_240.in`). It uses the IP-Sat dipole model with a gluon distribution from leading-order DGLAP evolution. It has no dependencies beyond a C++17 compiler and CMake 3.16 or later, and is built separately from IP-Glasma.

With its default settings it reproduces the shipped table to a relative accuracy of 5.1×10⁻⁴ or better (median 4.0×10⁻⁵), see [Validation](#validation). The original IP-Glasma saturation-scale calculation was developed by Prithwish Tribedy during 2010-2012, using the LO DGLAP evolution library developed by François Gelis. The historical tables distributed with IP-Glasma were generated using that implementation. This utility is a modern reimplementation of the historical calculation, as described [below](#provenance-of-the-shipped-tables).

## Build, run and compare

```
cd utilities/qs_table
cmake -S . -B build && cmake --build build
build/generate_qs_table --output qs2.dat        # the 240 x 44 table, about 10 s, 15 MB of memory
./compare_with_shipped_table.sh                 # regenerate and compare with ../../qs2Adj_vs_Tp_vs_Y_240.in
./compare_with_shipped_table.sh --with-2019     # also the 200-point table of 2019, from the git history
(cd build && ctest -j4)                         # all tests (about 45 s), including the comparison of every entry
```

`--output FILE` also writes `FILE.params`, which records every parameter, the preset and any overrides; `--config FILE.params` reproduces the table. The output has the format IP-Glasma reads: lines `y T Q_s^2` with $T$ in the outer and $y$ in the inner loop.

IP-Glasma 2.0 reads the table with a fixed layout (IP-Glasma's `src/NuclearQsTable.h`): exactly 240 values of $T$, read from the file and assumed to be in ascending order, each with 44 values of $y$ that are not read from the file but assumed to be $y = 0, 0.25, \dots, 10.75$ with $x = 0.01\, e^{-y}$. A 240 × 44 table made with another `dy` or `x0` is therefore read without any error or warning and silently interpreted on this fixed rapidity grid. A table with fewer lines (for example the 200-point table) stops IP-Glasma with an error; one with more lines is read misaligned, also without a warning. Tables with other `n_thickness`, `n_rapidity`, `dy` or `x0` are valid outputs of this generator, but IP-Glasma needs matching changes in `NuclearQsTable` to read them. The $T$ values themselves (`thickness_min`, `thickness_per_decade`) may differ, as long as there are 240 in ascending order.

Other options (`generate_qs_table --help`):
- `--n-thickness 200`: the 2019 grid, for comparison with the 2019 file only.
- `--set KEY=VALUE`, `--config FILE`: change any parameter (`--print-params` lists them).
- `--preset rezaeian2013`: the coupling convention stated by Rezaeian et al. (see below).
- `--diagnostics FILE`: also write, for every entry, $Q_s^2$, $Q_{s,F}^2$, $r_s$, $\mu^2(r_s)$, the root iterations and residual, the inversion condition number and the contour diagnostics, with 17 significant digits (CSV). The table itself keeps the format IP-Glasma reads.

Two more tools:
- `qs_evaluate xg X Q2` and `qs_evaluate qs T Y` give single values of $xg(x, Q^2)$ and $Q_s^2(T, y)$ (17 digits); `--diagnostics` adds the numerical diagnostics.
- `compare_qs_tables A B [--csv FILE]` compares two tables entry by entry. It never writes over its inputs: a `--csv` path that is an input (also through a link) is refused, and an existing CSV file is replaced only with `--force-csv`.

## Physics and parameters

**Dipole and saturation scale.**
- IP-Sat: $S(r) = \exp[-\pi^2 r^2 \alpha_s(\mu^2)\, xg(x, \mu^2)\, T / (2 N_c)]$, with $\mu^2 = \mu_0^2 + C/r^2$, $C = 4$, $N_c = 3$ and $T$ the thickness in GeV².
- The fundamental saturation scale is defined by $S(r_s) = e^{-1/2}$ and $Q_{s,F}^2 = 2/r_s^2$.
- **The table stores $Q_s^2 = (9/4)\, Q_{s,F}^2$.** The factor $C_A/C_F = 9/4$ is applied to $Q_s^2$, so $Q_s = (3/2)\, Q_{s,F}$. This is a Casimir rescaling of the fundamental scale (the "Adj" in the file name), not a separately solved adjoint dipole. `QsMuRatio` ($g^2\mu = Q_s/c$) refers to this rescaled $Q_s$.

**IP-Sat fit.** The first parameter set of Table I of Rezaeian, Siddikov, Van de Klundert and Venugopalan, [Phys. Rev. D 87, 034002 (2013)](https://arxiv.org/abs/1212.2974):
- $xg(x, \mu_0^2) = A_g\, x^{-\lambda_g} (1-x)^{5.6}$;
- $A_g = 2.308$, $\lambda_g = 0.058$, $\mu_0^2 = 1.51$ GeV²;
- $B_G = 4$ GeV⁻² and $m_c = 1.27$ GeV belong to the same set but do not enter the table: $T$ is an input, and charm only enters the fit to DIS data.

**Evolution and coupling.**
- LO DGLAP for the gluon alone, with the full $P_{gg}$, including the $N_f$ term of its $\delta(1-z)$ part.
- One-loop $\alpha_s$ with **$N_f = 3$ and $\alpha_s(M_Z) = 0.113$**, $M_Z = 91.18$ GeV.

**These are the conventions of the historical IP-Glasma table, not those stated for the fit.** The legacy code uses fixed $N_f = 3$ everywhere (the $\delta(1-z)$ term of $P_{gg}$, the coupling in the evolution and in the dipole), $\alpha_s(M_Z) = 0.113$, and no flavour thresholds. Rezaeian et al. state $N_f = 4$, one-loop $\Lambda_{\rm QCD} = 0.156$ GeV and no bottom quarks; they do not state $N_f$ in $P_{gg}$ or a threshold treatment. Why the historical table kept $N_f = 3$ (a deliberate fixed-flavour choice or an oversight when the 2013 parameters were adopted) is not documented. The default reproduces the historical table; the sensitivities below show what the conventions do, without a refit:
- `--preset rezaeian2013` ($N_f = 4$ in $\beta$ and in $P_{gg}$, $\Lambda = 0.156$ GeV, i.e. $\alpha_s(M_Z) = 0.11835$; the same $A_g$, $\lambda_g$, $\mu_0^2$): $Q_s^2$ changes by −7.69% to +0.82% (median of the magnitude 2.13%), largest around $T \approx 0.02$ GeV² at large $y$. An independent audit reproduced these numbers.
- The two conventions give a similar coupling at low scales ($\alpha_s(\mu_0^2) = 0.373$ and 0.365). Changing one convention alone gives much larger shifts: $N_f = 4$ in $P_{gg}$ only, up to −10%; $N_f = 4$ in $\beta$ only, keeping $\alpha_s(M_Z) = 0.113$, up to −48%; $\alpha_s(M_Z) = 0.11835$ only, up to +119%.
- A public release of the authors' IP-Sat code (github.com/amirrezaeian/IP-Sat, 2017; QCDNUM-based, inspected but not run here) uses LO, fixed $N_f = 4$ including the $\delta(1-z)$ term of $P_{gg}$, no quark mixing, $\alpha_s(91.2\,{\rm GeV}) = 0.1184$ ($\Lambda = 0.156447$ GeV), and the parameters $A_g = 2.308059$, $\lambda_g = 0.057584$, $\mu_0^2 = 1.513333$ GeV². This is consistent with the `rezaeian2013` preset, but the release is not authenticated as the code of the 2013 fit. With its more precise parameters instead of the printed ones, $Q_s^2$ changes by up to 1.5% (median 0.4%); with $\Lambda = 0.156447$ instead of 0.156, by up to 0.7%. Neither the default nor the preset uses these values.

**Grid.**
- 240 values of $T$: $T_i = 10^{-4} \cdot 10^{i/40}$ GeV², $i = 0, \dots, 239$, from $10^{-4}$ to 94.4 GeV².
- 44 values of $y = 0, 0.25, \dots, 10.75$, with $x = 0.01\, e^{-y}$, i.e. $2.1 \times 10^{-7} \le x \le 0.01$.
- 10,560 entries. The first 200 values of $T$, up to 9.44 GeV², are the 2019 table.

## Method

For gluon-only LO evolution with one-loop running, the Mellin moments of $xg$ evolve in closed form,

$M(N, Q^2) = M(N, \mu_0^2) \exp[\gamma_{gg}(N+1)\, L]$, with $L = \ln[\alpha_s(\mu_0^2)/\alpha_s(Q^2)] / (2\pi b_0)$,

so no differential equation has to be solved and no intermediate table is needed. $xg(x, Q^2)$ is recovered by numerical inversion along a contour in the complex $N$ plane (Gauss–Legendre on segments). The dipole size $r_s$ is found by bisection in $\ln r$ to $10^{-14}$, on $[r_{\min}, r_{\max}]$ with $\mu^2(r_{\min}) = Q^2_{\max}$. The default table needs $\mu^2$ up to $1.2 \times 10^5$ GeV².

**Safeguards, not certificates.** The run stops with a message if a root is not bracketed, if $\mu^2$ leaves the evolution domain $[\mu_0^2, Q^2_{\max}]$, if the inversion loses too many digits to cancellation (`max_condition`), or if the inversion at $\mu_0^2$ does not reproduce the initial condition (checked for every contour). These checks catch gross numerical failures; they do not prove the accuracy everywhere in the evolution domain. The accuracy is established empirically, on the validated ranges of the numerical controls below, by the convergence tests and by comparison with independent calculations (see Validation). Values outside these ranges are refused:

| Control | Default | Validated range |
|---|---|---|
| `q2_max` | 10⁸ GeV² | ≤ 10¹⁰ GeV², above $\mu_0^2$; `r_max` must be above $r_{\min}$ |
| `quadrature_order` | 24 | 16, 24, 32, 48 or 64 |
| `segment_scale` | 1 | [0.25, 1] |
| `contour_angle_over_pi` | 0.75 | [0.6, 0.8] |
| `truncation` | 10⁻¹⁷ | [10⁻²⁵, 10⁻¹⁵] |
| `root_tolerance` (in $\ln r$) | 10⁻¹⁴ | [10⁻¹⁵, 10⁻¹⁰] |
| `max_condition` | 10⁶ | [1, 10⁶] |

**Numerical routines.** All are written from the mathematics, without third-party code:
- the special functions $\ln\Gamma$ and $\psi$: upward recurrence and the Stirling series (DLMF §5.5, §5.11);
- the root finder: plain bisection, specified in `numerics.h`;
- the Gauss–Legendre rules: tabulated in `gauss_legendre_tables.h` (exact double literals), generated by `tools/generate_gauss_legendre_tables.py` (mpmath, 60 digits; Golub–Welsch, Newton-refined, exactness-checked; `python3 tools/generate_gauss_legendre_tables.py > include/qs/gauss_legendre_tables.h`).

An earlier, unreleased version used a Brent root finder and a Newton-iteration routine for the Gauss–Legendre nodes; they were replaced because their textual provenance could not be established (independent audit, 2026).

Files: `include/qs/` holds the physics (`parameters.h`, `special.h`, `numerics.h`, `gauss_legendre_tables.h`, `gluon.h`, `saturation.h`), `src/` the three programs, `tools/` the table generator of the quadrature rules, and `tests/` the tests with the independent reference values in `tests/data/`.

## Validation

Four different questions, tested separately (CTest names in parentheses):

| Question | Check | Result |
|---|---|---|
| 1. Accuracy of the gluon evolution and the inverse Mellin transform | $xg$ vs an independent de Hoog inversion at 40 digits, 56 points, $x = 10^{-10} \ldots 0.5$, $Q^2 \le 10^8$ GeV² (`independent_xg_corpus`) | max 7.8×10⁻¹⁵ |
| | the same with one convention changed at a time, 10 points (`independent_xg_conventions`) | max 6.0×10⁻¹⁵ |
| | the same at all 32 corners of the validated numerical ranges (`numerical_corners`) | max 6.4×10⁻¹⁴ |
| | evolved $xg$ inserted into the DGLAP equation in $x$ space, three parameter sets (`unit`) | 10⁻⁷ (finite-difference limited) |
| 2. Accuracy of the saturation roots | stored $Q_s^2$ vs roots found independently (SciPy Brent on the explicit opacity), all 10,560 entries (`independent_roots_corpus`) | max 1.5×10⁻¹⁴ |
| 3. Agreement with the historical tables | all 10,560 entries vs `qs2Adj_vs_Tp_vs_Y_240.in` (`regression_compare`) | max 5.1×10⁻⁴, median 4.0×10⁻⁵, same $(y, T)$ grid |
| | all 8,800 entries vs the 2019 `qs2Adj_vs_Tp_vs_Y_200.in` (`compare_with_shipped_table.sh --with-2019`) | max 5.1×10⁻⁴, median 4.1×10⁻⁵ |
| 4. Sensitivity to the physics prescription (not an accuracy test) | `rezaeian2013` vs default (`sensitivity_rezaeian2013`) | −7.69% to +0.82% |

The independent values in `tests/data/` come from an independent audit (25 November 2026: a separate assistant account with no involvement in the development, which rebuilt the code, derived the mathematics and wrote its own reference calculations). The same audit decomposed the difference from the historical table (question 3): the historical root extraction contributes up to 5.4×10⁻⁴ (its stopping tolerance) and typically 4×10⁻⁵ (its cubic spline in $r$); the difference of the historical gluon distribution (Laguerre order 100, a tabulated coupling, bilinear interpolation) shifts $Q_s^2$ by at most 2.0×10⁻⁵.

**Reproducibility.** On one platform the output is deterministic: with GCC 13 on Linux x86_64 the default table is byte-identical to the first version of this generator (SHA256 `e49a24fe…`), and `-O0` and `-O2` builds agree byte for byte. Across compilers and platforms, the tests require numerical agreement within the stated limits (10⁻¹² for the independent values), not identical bytes; a printed 6-digit entry can then differ in its last digit where the value lies on a rounding boundary.

`ctest` registers 58 tests on Linux. On macOS, with its default case-insensitive file system, it also registers 58: the test of a failed write to standard output needs `/dev/full` and is left out, and a test of output names that differ only in case is added where the build directory is on a case-insensitive file system. Without a reference table the three regression tests are replaced by one that is reported as skipped (56). The tests pass with GCC 13 and Clang 18 on Linux, also under AddressSanitizer and UndefinedBehaviorSanitizer.

## Provenance of the shipped tables

Both shipped tables were made with the legacy code of Prithwish Tribedy:
- `create_pdftable.C` (F. Gelis 2002, P. Tribedy 2010) tabulates the DGLAP-evolved gluon distribution, using F. Gelis's LO DGLAP library `dglap.c` and `laguerre.c` (2002), which implements L. Schoeffel's Laguerre-expansion method.
- `create_qstable.C` (2012) and `gluonsat.c` (2010–2011) solve the IP-Sat condition on a grid of 50 dipole sizes with a cubic spline and Brent's method, and multiply by 9/4.

The tables:
- `qs2Adj_vs_Tp_vs_Y_200.in` was added in 2019 (commit `82c474e`).
- `qs2Adj_vs_Tp_vs_Y_240.in` (commit `9af06eb`, 2026) was made with the same code and settings, with the loop over $T$ extended from 200 to 240 points; its first 8,800 lines are identical to the 2019 table.

Rerunning the legacy code reproduces both files byte for byte. The legacy code is not included here, because F. Gelis's files carry no license; it can be added if he agrees to a GPL-compatible one.

## Authors

This reimplementation was developed by Prithwish Tribedy with AI assistance (Claude, Anthropic). During development it was reviewed with GPT (OpenAI) in three rounds; these development reviews had access to the development context and are not independent. It was then audited independently (25 November 2026, a separate assistant account without development involvement), which found no error in the default calculation and several defects of the interfaces and of the provenance of two numerical routines; all were corrected in this version.
