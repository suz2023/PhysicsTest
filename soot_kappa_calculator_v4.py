#!/usr/bin/env python3
"""Soot/graphite kappa calculator v4: one ejection test, one temperature,
one lambda. Python 3 standard library only. Edit the INPUT section and run.

Gamma_int is estimated from excess ejection work per weakened area and
held constant for the thermal calculation. The kappa model is conditional
on G_int = Gamma_int, not a prediction of the actual debonding path.
"""
import math

# =============================== INPUT ===============================
# Ejection test (illustrative values; replace with your measurements)
F_PEAK_N = 160.0
F_RES_N = 150.0
DELTA_C_MM = 0.5       # apparent peak-to-residual weakening displacement, mm
DIAMETER_IN = 2.0
HEIGHT_IN = 2.0
# None = assume entire cylindrical sidewall has weakened.
WEAKENED_AREA_M2 = None
# None = triangular approximation. If available, enter corrected excess
# work integrated over the weakening interval instead, in mJ.
CORRECTED_EXCESS_WORK_MJ = None

# Thermal state: one evaluation temperature, NOT a sweep
T_C = 60.0
T0_C = 20.0
T_DRY_FINAL_C = 200.0  # temperature at which final drying shrinkage is defined
CTE_MOLD_PPM_K = 4.812
CTE_SOOT_PPM_K = 0.0
DRYING_SHRINKAGE_FINAL_PPM = 1500.0  # positive contraction, linear proxy
P0_KPA = 60.0         # initial radial compressive pressure
Q0_KPA = 0.0          # initial axial compressive stress magnitude
LAMBDA = 1.0          # one background-stress factor

# Material and local fracture model
E_MOLD_GPA = 10.8
NU_MOLD = 0.31
E_SOOT_MPA = 36.0
NU_SOOT = 0.26
GAMMA_SOOT = 0.34     # J/m^2, assumed fracture resistance for selected kink
LK_UM = 10.0
KINK_ANGLE_DEG = 90    # 45 or 90; fixed effective parent phase angle = 90 deg
# Provisional coefficients inherited from v3; not automatically recalibrated
# when material properties or phase angle change.
COEFFICIENTS = {45: (1.845, -0.346, 2.364), 90: (2.132, 7.674, 7.086)}
# =====================================================================


def calculate():
    numbers = [F_PEAK_N, F_RES_N, DELTA_C_MM, DIAMETER_IN, HEIGHT_IN,
               T_C, T0_C, T_DRY_FINAL_C, CTE_MOLD_PPM_K, CTE_SOOT_PPM_K,
               DRYING_SHRINKAGE_FINAL_PPM, P0_KPA, Q0_KPA, LAMBDA,
               E_MOLD_GPA, E_SOOT_MPA, NU_MOLD, NU_SOOT, GAMMA_SOOT, LK_UM]
    numbers += [v for v in (WEAKENED_AREA_M2, CORRECTED_EXCESS_WORK_MJ) if v is not None]
    if not all(math.isfinite(v) for v in numbers):
        raise ValueError('All numerical inputs must be finite.')
    if not (F_PEAK_N >= F_RES_N >= 0 and DELTA_C_MM > 0):
        raise ValueError('Require Fpeak >= Fres >= 0 and delta_c > 0.')
    if min(DIAMETER_IN, HEIGHT_IN, E_MOLD_GPA, E_SOOT_MPA,
           GAMMA_SOOT, LK_UM, P0_KPA) <= 0:
        raise ValueError('Dimensions, moduli, Gamma_soot, lk and p0 must be positive.')
    if not (0 <= NU_MOLD < 0.5 and 0 <= NU_SOOT < 0.5):
        raise ValueError('Require 0 <= Poisson ratios < 0.5.')
    if not (T_DRY_FINAL_C > T0_C and T0_C <= T_C <= T_DRY_FINAL_C):
        raise ValueError('Temperature must lie within the assumed linear drying range.')
    if min(Q0_KPA, LAMBDA, DRYING_SHRINKAGE_FINAL_PPM) < 0:
        raise ValueError('Initial axial compression, lambda and drying shrinkage must be nonnegative.')
    if KINK_ANGLE_DEG not in COEFFICIENTS:
        raise ValueError('Select 45 or 90 degree kink.')

    # 1. Ejection-based apparent interfacial weakening energy
    D, H = DIAMETER_IN*0.0254, HEIGHT_IN*0.0254
    area_full = math.pi*D*H
    area = area_full if WEAKENED_AREA_M2 is None else WEAKENED_AREA_M2
    if not 0 < area <= area_full*(1+1e-12):
        raise ValueError('Weakened area must be positive and no larger than nominal sidewall area.')
    delta_F = F_PEAK_N-F_RES_N
    if CORRECTED_EXCESS_WORK_MJ is None:
        work = 0.5*delta_F*DELTA_C_MM*1e-3
        work_source = 'triangular excess force-displacement area'
    else:
        work = CORRECTED_EXCESS_WORK_MJ*1e-3
        work_source = 'user-supplied corrected excess work'
    if work < 0:
        raise ValueError('Excess weakening work cannot be negative for this model.')
    gamma_int = work/area

    # 2. Elastic mismatch, as in v3 (plane-strain local proxy)
    Em, Es = E_MOLD_GPA*1e9, E_SOOT_MPA*1e6
    nm, ns = NU_MOLD, NU_SOOT
    em, es = Em/(1-nm**2), Es/(1-ns**2)
    gm, gs = Em/(2*(1+nm)), Es/(2*(1+ns))
    alpha = (em-es)/(em+es)
    beta = 0.5*(gm*(1-2*ns)-gs*(1-2*nm))/(gm*(1-ns)+gs*(1-nm))
    estar = (1+alpha)/(1-beta**2)*es
    M = Es/(1-2*ns)

    # 3. Temperature -> mismatch stress; axial and radial stresses separate
    dT = T_C-T0_C
    eps_thermal = (CTE_MOLD_PPM_K-CTE_SOOT_PPM_K)*1e-6*dT
    eps_dry = DRYING_SHRINKAGE_FINAL_PPM*1e-6*dT/(T_DRY_FINAL_C-T0_C)
    s_thermal = M*eps_thermal
    s_dry = M*eps_dry
    s = s_thermal+s_dry
    net = s-Q0_KPA*1e3
    pressure_trial = P0_KPA*1e3-s
    sigma0 = LAMBDA*max(net, 0.0)  # no extra background-stress contribution in compression
    slope = M*((CTE_MOLD_PPM_K-CTE_SOOT_PPM_K)+DRYING_SHRINKAGE_FINAL_PPM/(T_DRY_FINAL_C-T0_C))*1e-6
    t_loss = T0_C+P0_KPA*1e3/slope if slope > 0 else None

    result = dict(delta_F_N=delta_F, aspect_ratio=H/D, weakened_area_m2=area,
                  work_source=work_source, excess_work_mJ=work*1e3,
                  Gamma_int_app_J_m2=gamma_int, Gamma_soot_J_m2=GAMMA_SOOT,
                  Gamma_int_over_Gamma_soot=gamma_int/GAMMA_SOOT,
                  Gamma_soot_over_Gamma_int=GAMMA_SOOT/gamma_int if gamma_int>0 else None,
                  T_C=T_C, lambda_factor=LAMBDA, kink_angle_deg=KINK_ANGLE_DEG,
                  alpha_D=alpha, beta_D=beta, E_star_MPa=estar/1e6, M_MPa=M/1e6,
                  thermal_mismatch_strain_ppm=eps_thermal*1e6, drying_strain_ppm=eps_dry*1e6,
                  thermal_stress_kPa=s_thermal/1e3, drying_stress_kPa=s_dry/1e3,
                  mismatch_stress_kPa=s/1e3, net_axial_stress_kPa=net/1e3,
                  trial_radial_pressure_kPa=pressure_trial/1e3,
                  contact_pressure_kPa=max(pressure_trial,0.0)/1e3,
                  sigma0_kPa=sigma0/1e3, T_contact_loss_C=t_loss)
    # Do not extend the compressed-interface model beyond contact loss.
    if pressure_trial <= max(1e-8,P0_KPA*1e3*1e-12):
        return dict(result, status='contact loss: kappa not evaluated')
    if gamma_int <= 0:
        return dict(result, status='zero apparent weakening energy: kappa ratio undefined')

    # 4. Conditional crack competition; same Gamma_int for this temperature
    f0, f1, f2 = COEFFICIENTS[KINK_ANGLE_DEG]
    eta = sigma0*math.sqrt(LK_UM*1e-6/(estar*gamma_int))
    F0, F1, F2 = f0, f1*eta, f2*eta**2
    k0, k1, k2 = (gamma_int*f/GAMMA_SOOT for f in (F0,F1,F2))
    kappa = k0+k1+k2
    return dict(result, status='conditional critical-state index', eta=eta,
                f0=f0,f1=f1,f2=f2,F0=F0,F1=F1,F2=F2,
                F1_over_F0_pct=100*F1/F0,F2_over_F0_pct=100*F2/F0,
                kappa_baseline=k0,kappa_1=k1,kappa_2=k2,kappa_full=kappa,
                kappa_full_over_baseline=kappa/k0,
                G_soot_if_Gint_eq_Gamma_J_m2=kappa*GAMMA_SOOT)


if __name__ == '__main__':
    print('Soot kappa calculator v4 | single input set\n')
    for key, value in calculate().items():
        print(f'{key:40s} : {value:.8g}' if isinstance(value,float) else f'{key:40s} : {value}')
    print('\nNOTES: Gamma_int is apparent ejection weakening energy, held constant at T.')
    print('Correct bulk/fixture work, residual friction and weakened area before interpreting it as intrinsic.')
    print('Kappa is conditional on G_int = Gamma_int; provisional f coefficients and full-constraint stress proxy.')
    print('Compression cutoff removes only F1/F2, not baseline G_soot. No fracture probability is predicted.')
