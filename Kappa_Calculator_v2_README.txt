SOOT THERMAL DEMOLDING — KAPPA CALCULATOR v2
Companion to the Research Technical Report, Sections 15, 16 and 18.
Python 3 standard library only. No network or FEA required.
The original calculator is retained unchanged. Run commands in the folder
containing the script and example CSV files. Replace python with python3 if needed.

1. Prescribed front (original functionality)
python soot_kappa_calculator_v2.py --diameter-in 2 10 --tau-kpa 0 10 50 --angle 90 --lk-um 10 --a-over-r 0.5

2. Maximum over the ideal critical front path (Section 15)
python soot_kappa_calculator_v2.py --mode max --diameter-in 2 10 --tau-kpa 0 10 50 --angle 90 --lk-um 1 10 100 --csv maxima.csv
The program compares endpoints and stationary points of the cubic in sqrt(Gamma_int). The baseline and full maxima are calculated separately per angle, kink length, bulk resistance, diameter, adhesion and shrinkage case. To compare trial angles, take the largest across those rows. A temperature or positive-pressure cutoff truncates the path. A branch-limit result is an approximate supremum from the admissible side, not an attained maximum. --a-min allows a nonzero initial front. At zero the steady-state onset formula is extrapolated. The output ideal_baseline_bound is the infinite-radius limit within the assumed positive-stress model, not a full-model or failure probability bound.

3. Analytic sensitivities at a prescribed critical front (Section 16)
python soot_kappa_calculator_v2.py --mode sensitivity --diameter-in 10 --tau-kpa 10 --angle 90 --lk-um 10 --shrinkage-ppm 1500 --csv sensitivity.csv
Both ordinary and normalized derivatives are reported; normalization is blank at zero inputs. R derivatives are available at fixed H and fixed H/R; H derivatives hold R fixed. COF difference sensitivity varies static COF with kinetic COF fixed. Do not add it to the two individual COF sensitivities. f coefficients and elastic constants are held fixed in these derivatives. Independent critical-state partial derivatives with respect to Gamma_int and sigma0 and the critical-path mismatch strain slope per ppm are included in CSV. CTE and drying shrinkage sensitivities at fixed front are conditional on that front remaining reachable; they are not derivatives at fixed temperature.

4. Sensitivities of maximum kappa (Section 15.4–15.7)
python soot_kappa_calculator_v2.py --mode max-sensitivity --diameter-in 10 --tau-kpa 10 --angle 90 --lk-um 10 --shrinkage-ppm 1500 --csv max_sensitivity.csv
Analytic envelope derivatives are checked against perturbed maxima. Moving geometric endpoints are differentiated; heating/branch cutoffs and competing maxima may require recomputed numerical or one-sided derivatives. Distinct side slopes are preserved rather than averaged if they disagree materially. For quick evaluation use a single case as in the example.

5. Direct evaluation using an independently measured or assumed critical-state energy
python soot_kappa_calculator_v2.py --mode direct --gamma-int 0.05 --gamma-soot 0.2 --diameter-in 10 --angle 90 --lk-um 10
Direct mode assumes the critical reference G_int=Gamma_int and does not infer a thermal path or a maximum from one energy measurement. --pressure-kpa instead of --gamma-int evaluates the weakening law at the supplied pressure.

6. Repeated ejection (Section 18)
python soot_kappa_calculator_v2.py --mode ejection --ejection-csv ejection_slip_example_v2.csv --diameter-in 2 --full-interface-area --csv ejection_results.csv
Input example is SYNTHETIC, not experimental data. Columns: cycle,slip_um,force_N,residual_N. Use only the weakening interval with strictly increasing corrected relative slip within each cycle. Supply the actual newly weakened area using --weakened-area-m2; full-interface-area explicitly assumes complete lateral area and requires a single diameter and H/D. Residual_N must be the matched residual baseline, not a second-cycle peak. Trapezoid integration uses signed excess force; negative results are retained for diagnostics. The difference cycle 1 minus cycle 2 is first-pass apparent excess, not total Gamma_int or uniquely adhesion. Cycle 2 estimates repeatable apparent weakening; cycle 3 checks repeatability. Ensure comparable pressure/area/history; do not subtract unmatched cycles and infer an intrinsic property.
Alternative: --mode ejection --energy-csv FILE accepts headers cycle,external_mJ,delta_U_mJ,residual_mJ,other_mJ,area_m2. External signed work minus recoverable energy change minus residual friction minus other non-target dissipation is divided by each cycle's weakened area. This option requires independent measurement/estimation of corrections. Do not combine global correction and corrected-slip methods or double-count work. The program does not infer local slip from machine displacement, debonded area, or pressure.

7. Model limitations and verification
Primary baseline uses sigma0=0. The optional full model defaults to sigma0=1*net sticking stress in front modes; --sigma-factor 0 sets it to zero. f coefficients, friction law, bulk fracture resistance and interface parameters are provisional assumptions. Modulus changes update elastic constants, not fracture coefficients. An absent critical root does not imply no cracking. Independent/subsurface cracking, coalescence, macroscopic propagation, true stability and crack probability are not calculated. The original Technical Report is unchanged; this README supplements its Appendix D.
Numerical checks: reference maxima and sensitivity coefficients reproduced; fixed-front analytic derivatives checked against finite differences; dense front scans used to cross-check exact stationary-point maximization; heating cutoff and no-root cases tested; original front and direct modes and synthetic three-cycle slip integration executed. These are code checks, not experimental or FEA validation.
