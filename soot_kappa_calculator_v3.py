#!/usr/bin/env python3
"""Soot/graphite kappa calculator v3; Python 3, standard library only.
NEW: prescribed temperature input and temperature sweeps (default mode).
All v2 modes remain selectable with their original defaults and equations.
Temperature mode uses a fully constrained, linear thermal/shrinkage proxy
and a positive-part cutoff of background stress. Reported kappa values
are conditional on G_int = Gamma_int, NOT a predicted debonding path.
All internal calculations use SI. Run --help for inputs.
"""
import argparse
import csv
import itertools
import math
import sys

# Inherited trial coefficients at a fixed effective phase angle of 90 degrees.
# f0 is an unverified extrapolation; f1 and f2 are rough trial values.
DEFAULT_F = {45: (1.845, -0.346, 2.364), 90: (2.132, 7.674, 7.086)}


def elastic_constants(Em, nm, Es, ns):
    em, es = Em/(1-nm*nm), Es/(1-ns*ns)
    gm, gs = Em/(2*(1+nm)), Es/(2*(1+ns))
    alpha = (em-es)/(em+es)
    beta = 0.5*(gm*(1-2*ns)-gs*(1-2*nm))/(gm*(1-ns)+gs*(1-nm))
    estar = (1+alpha)/(1-beta*beta)*es
    # Use rigid-mold coefficients consistently for the analytical front model.
    b1 = ns/(1-ns)
    b2 = 1-2*ns*b1
    return alpha, beta, estar, b1, b2, Es/(1-2*ns)


def weakening_energy(p, tau, chi, mus, muk, dc):
    """Excess weakening work, not total frictional work. Constant p."""
    return 0.5*dc*((1-chi)*tau+(mus-muk)*p)


def critical_front(R, a_over_R, p0, q0, tau, chi, mus, muk, dc, Es, b1, b2):
    """Solve positive tensile branch of G_int=Gamma_int at prescribed a/R.
    Return None if no positive-pressure solution exists; never extrapolate
    through radial separation. Quasistatic, uniform mismatch, rigid mold.
    """
    L = math.exp(-2*muk*b1*a_over_R)
    if muk*b1 == 0:
        w = 2*a_over_R  # limit of (1-L)/(muk*b1)
    else:
        w = -math.expm1(-2*muk*b1*a_over_R)/(muk*b1)
    D = L + muk*w
    P = p0-q0
    Q = L*P-chi*tau*w
    def gap(p):
        return Q-D*p
    def residual(p):
        return gap(p)-2*math.sqrt(Es*weakening_energy(p,tau,chi,mus,muk,dc)/(b2*R))
    if p0 <= 0 or residual(0) <= 0 or residual(p0) >= 0:
        return None
    lo, hi = 0.0, p0
    for _ in range(100):
        mid = (lo+hi)/2
        if residual(mid) > 0:
            lo = mid
        else:
            hi = mid
    p = (lo+hi)/2
    sig = P-p
    g = weakening_energy(p,tau,chi,mus,muk,dc)
    if g <= 0 or gap(p) <= 0 or p <= 0:
        return None
    slide = sig-gap(p)
    gint = b2*R/(4*Es)*gap(p)**2
    if not math.isclose(gint,g,rel_tol=1e-9,abs_tol=1e-12):
        raise ArithmeticError('Critical state residual is too large')
    return p,sig,slide,g,gap(p)


def kappa_terms(gamma, gamma_soot, sigma0, lk, estar, f):
    if gamma <= 0 or gamma_soot <= 0 or lk <= 0 or estar <= 0:
        raise ValueError('Positive Gamma_int, Gamma_soot, lk and E_star required')
    f0,f1,f2 = f
    eta = sigma0*math.sqrt(lk/(estar*gamma))
    F0,F1,F2 = f0,f1*eta,f2*eta*eta
    G0,G1,G2 = gamma*F0,gamma*F1,gamma*F2
    return dict(eta=eta,F0=F0,F1=F1,F2=F2,F1_over_F0_pct=100*F1/F0,
                F2_over_F0_pct=100*F2/F0,F_total=F0+F1+F2,
                G0_J_m2=G0,G1_J_m2=G1,G2_J_m2=G2,G_soot_J_m2=G0+G1+G2,
                kappa_baseline=G0/gamma_soot,kappa_first_order=(G0+G1)/gamma_soot,
                kappa_full=(G0+G1+G2)/gamma_soot,
                Gamma_soot_critical_J_m2=G0+G1+G2)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--mode',choices=['temperature','front','direct','max','sensitivity','max-sensitivity','ejection'],default='temperature',help='Forward temperature scan or one of the original v2 modes')
    p.add_argument('--mold-gpa',type=float,default=10.8)
    p.add_argument('--mold-nu',type=float,default=.31)
    p.add_argument('--soot-mpa',type=float,default=36)
    p.add_argument('--soot-nu',type=float,default=.26)
    p.add_argument('--p0-kpa',type=float,default=60)
    p.add_argument('--q0-kpa',type=float,default=0,help='Initial axial compression magnitude; assumed')
    p.add_argument('--mu-static',type=float,default=.5)
    p.add_argument('--mu-kinetic',type=float,default=.3)
    p.add_argument('--dc-um',type=float,default=10,help='Slip weakening distance')
    p.add_argument('--tau-kpa',nargs='+',type=float,default=[0,10,50],help='Peak anchoring intercept(s); hypothetical')
    p.add_argument('--chi',type=float,default=0,help='Fraction of anchoring retained after weakening')
    p.add_argument('--diameter-in',nargs='+',type=float,default=[2,10])
    p.add_argument('--height-over-diameter',type=float,default=1)
    p.add_argument('--fronts',type=int,choices=[1,2],default=2)
    p.add_argument('--a-over-r',nargs='+',type=float,default=[.5],help='Prescribed sliding length/radius')
    p.add_argument('--lk-um',nargs='+',type=float,default=[1,10,100])
    p.add_argument('--gamma-soot',nargs='+',type=float,default=[.2],help='Assumed bulk fracture resistance(s), J/m^2')
    p.add_argument('--angle',nargs='+',type=int,choices=[45,90],default=[45,90])
    p.add_argument('--f45',nargs=3,type=float,default=DEFAULT_F[45],metavar=('F0','F1','F2'))
    p.add_argument('--f90',nargs=3,type=float,default=DEFAULT_F[90],metavar=('F0','F1','F2'))
    p.add_argument('--sigma-factor',type=float,default=1,help='Lambda; temperature mode uses factor*max(net axial stress,0); legacy front mode uses signed stress')
    p.add_argument('--sigma0-kpa',type=float,help='Override sigma0; temperature mode requires nonnegative override; direct mode default is zero')
    p.add_argument('--pressure-kpa',type=float,help='Direct mode: critical contact pressure; used to compute Gamma_int')
    p.add_argument('--gamma-int',type=float,help='Direct or temperature mode: prescribed excess weakening energy, J/m^2; constant in temperature mode')
    p.add_argument('--cte-mold-ppm',type=float,default=4.812)
    p.add_argument('--cte-soot-ppm',type=float,default=0)
    p.add_argument('--shrinkage-ppm',nargs='+',type=float,default=[1500,250],help='Linear cumulative shrinkage at tfinal, ppm (positive contraction); thermal input in temperature mode, mapping in legacy modes')
    p.add_argument('--t0',type=float,default=20)
    p.add_argument('--tfinal',type=float,default=200)
    p.add_argument('--a-min',type=float,default=0,help='Minimum a/R for maximum calculation; zero is ideal onset extrapolation')
    p.add_argument('--ejection-csv',help='Corrected slip CSV: cycle,slip_um,force_N,residual_N; integrate only weakening interval')
    p.add_argument('--energy-csv',help='Global balance CSV: cycle,external_mJ,delta_U_mJ,residual_mJ,other_mJ,area_m2')
    p.add_argument('--weakened-area-m2',type=float,help='Actual weakened area for slip CSV')
    p.add_argument('--full-interface-area',action='store_true',help='Explicitly assume complete lateral interface weakened; use one diameter and H/D')
    p.add_argument('--csv',help='Optional output CSV path')
    p.add_argument('--temperature-c','--temperature',nargs='+',type=float,
                   help='Temperature mode: one or more prescribed temperatures (C), between t0 and tfinal')
    p.add_argument('--temperature-step-c',type=float,
                   help='Temperature mode: sweep step in C (default 1); mutually exclusive with explicit temperatures')
    p.add_argument('--lambda-values',nargs='+',type=float,
                   help='Temperature mode: sweep lambda values instead of scalar --sigma-factor')
    # Keep the original defaults of the six v2 modes. The new mode uses
    # the more recent 90-degree, anchoring-dominated contour case.
    probe=argparse.ArgumentParser(add_help=False)
    probe.add_argument('--mode',default='temperature')
    selected,_=probe.parse_known_args()
    if selected.mode=='temperature':
        p.set_defaults(mu_static=.2,mu_kinetic=.1,dc_um=.5,tau_kpa=[500.0],
                       lk_um=[10.0],gamma_soot=[.34],angle=[90],shrinkage_ppm=[1500.0])
    return p,p.parse_args()


def main():
    parser,u=parse_args()
    def require(ok,msg):
        if not ok: parser.error(msg)
    if u.mode!='temperature':
        require(u.temperature_c is None and u.temperature_step_c is None and u.lambda_values is None,
                'Temperature input and lambda sweeps require --mode temperature')
    if u.mode=='ejection':
        return ejection_mode(u,parser)
    require(u.mold_gpa>0 and u.soot_mpa>0 and 0<=u.soot_nu<.5 and 0<=u.mold_nu<.5,'Invalid elastic properties')
    require(u.p0_kpa>0 and u.q0_kpa>=0 and u.dc_um>0 and 0<=u.chi<=1,'Invalid pressure, q0, dc or chi')
    require(u.mu_static>=u.mu_kinetic>=0 and all(t>=0 for t in u.tau_kpa),'Require mu_static >= mu_kinetic >= 0 and tau >= 0')
    require(all(v>0 for v in u.diameter_in+u.lk_um+u.gamma_soot) and u.height_over_diameter>0,'Lengths and Gamma_soot must be positive')
    require(u.tfinal>u.t0 and u.sigma_factor>=0,'Invalid temperature range or sigma factor')
    if u.mode in ('front','sensitivity'):
        require(all(0<=a<=2*u.height_over_diameter/u.fronts for a in u.a_over_r),'a/R outside the prescribed front geometry')
    require(0<=u.a_min<=2*u.height_over_diameter/u.fronts,'a-min outside geometry')
    if u.mode=='direct':
        require((u.gamma_int is None)!=(u.pressure_kpa is None),'Direct mode requires exactly one of --gamma-int or --pressure-kpa')
        require(u.gamma_int is None or u.gamma_int>0,'Gamma_int must be positive')
        require(u.pressure_kpa is None or u.pressure_kpa>0,'Pressure must be positive; separated interface not modeled')
    elif u.mode=='temperature':
        require(u.pressure_kpa is None,'Temperature mode calculates pressure; use --p0-kpa for initial pressure')
        require(u.gamma_int is None or (math.isfinite(u.gamma_int) and u.gamma_int>0),'Gamma_int must be positive and finite')
    else:
        require(u.gamma_int is None and u.pressure_kpa is None,'Use --mode direct for prescribed Gamma_int or pressure')
    for f in (u.f45,u.f90):
        require(f[0]>0 and f[2]>=0 and f[1]**2<=4*f[0]*f[2]+1e-10,'f coefficients violate linear-elastic quadratic positivity')
    Es=u.soot_mpa*1e6
    alpha,beta,estar,b1,b2,M=elastic_constants(u.mold_gpa*1e9,u.mold_nu,Es,u.soot_nu)
    print(f'alpha_D={alpha:.8f}; beta_D={beta:.8f}; E_star={estar/1e6:.6f} MPa; M={M/1e6:.3f} MPa; rigid B1={b1:.6f}; B2={b2:.6f}')
    print('WARNING: illustrative critical-state model; provisional f coefficients, fixed effective phase, no independent/subsurface crack or contact-fracture calibration. No actual crack probability is predicted.',file=sys.stderr)
    if (u.mold_gpa,u.mold_nu,u.soot_mpa,u.soot_nu)!=(10.8,.31,36,.26):
        print('WARNING: elastic constants updated, but f coefficients are NOT recalibrated automatically.',file=sys.stderr)
    if u.mode=='temperature':
        return temperature_mode(u,parser,estar,M)
    if u.mode in ('max','sensitivity','max-sensitivity'):
        return analysis_modes(u,Es,b1,b2,M,estar)
    rows=[]
    for D,tau,ar in itertools.product(u.diameter_in,u.tau_kpa,u.a_over_r if u.mode=='front' else [None]):
        R=D*.0254/2
        if u.mode=='front':
            state=critical_front(R,ar,u.p0_kpa*1e3,u.q0_kpa*1e3,tau*1e3,u.chi,u.mu_static,u.mu_kinetic,u.dc_um*1e-6,Es,b1,b2)
            if state is None:
                print(f'SKIP D={D:g} in, tau={tau:g} kPa, a/R={ar:g}: no positive-pressure critical state on this branch.',file=sys.stderr)
                continue
            pressure,stick,slide,gamma,gap=state
            x=(u.p0_kpa*1e3-pressure)/M
            sigma=u.sigma_factor*stick if u.sigma0_kpa is None else u.sigma0_kpa*1e3
            for shrink in u.shrinkage_ppm:
                rate=(u.cte_mold_ppm-u.cte_soot_ppm+shrink/(u.tfinal-u.t0))*1e-6
                if rate<=0:
                    print('SKIP nonpositive mismatch rate',file=sys.stderr); continue
                T=u.t0+x/rate
                if T>u.tfinal+1e-8:
                    print(f'SKIP D={D:g}, tau={tau:g}, shrink={shrink:g}: critical temperature exceeds linear shrinkage range.',file=sys.stderr); continue
                base=dict(mode=u.mode,diameter_in=D,a_over_R=ar,tau_kPa=tau,shrinkage_ppm=shrink,
                    T_C=T,T_p0_threshold_C=u.t0+u.p0_kpa*1e3/(M*rate),p_kPa=pressure/1e3,
                    sigma_stick_kPa=stick/1e3,sigma_slide_kPa=slide/1e3,delta_sigma_kPa=gap/1e3,
                    Gamma_int_J_m2=gamma,sigma0_kPa=sigma/1e3)
                add_rows(rows,base,u,estar)
        else:
            pressure=None if u.pressure_kpa is None else u.pressure_kpa*1e3
            gamma=u.gamma_int if pressure is None else weakening_energy(pressure,tau*1e3,u.chi,u.mu_static,u.mu_kinetic,u.dc_um*1e-6)
            if gamma<=0:
                print('SKIP zero weakening energy; kappa ratio undefined.',file=sys.stderr); continue
            sigma=0 if u.sigma0_kpa is None else u.sigma0_kpa*1e3
            base=dict(mode=u.mode,diameter_in=D,a_over_R=None,tau_kPa=tau if pressure is not None else None,
                shrinkage_ppm=None,T_C=None,T_p0_threshold_C=None,p_kPa=None if pressure is None else pressure/1e3,
                sigma_stick_kPa=None,sigma_slide_kPa=None,delta_sigma_kPa=2*math.sqrt(Es*gamma/(b2*R))/1e3,
                Gamma_int_J_m2=gamma,sigma0_kPa=sigma/1e3)
            add_rows(rows,base,u,estar)
    # Fixed-Gamma direct mode duplicates rows across tau values; remove duplicates.
    if u.mode=='direct' and u.gamma_int is not None:
        rows=list({tuple(row.items()):row for row in rows}.values())
    if not rows:
        print('No admissible cases.'); return 1
    cols=['diameter_in','tau_kPa','shrinkage_ppm','a_over_R','angle_deg','lk_um','Gamma_int_J_m2','sigma0_kPa','Gamma_soot_J_m2','F1_over_F0_pct','F2_over_F0_pct','kappa_baseline','kappa_full']
    def fmt(v): return '-' if v is None else f'{v:.5g}' if isinstance(v,(int,float)) else str(v)
    print(' | '.join(cols))
    for row in rows: print(' | '.join(fmt(row[c]) for c in cols))
    if u.csv:
        with open(u.csv,'w',newline='',encoding='utf-8') as fp:
            writer=csv.DictWriter(fp,fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)
        print(f'CSV saved: {u.csv}')
    return 0


def add_rows(rows,base,u,estar):
    for angle,lk,gs in itertools.product(u.angle,u.lk_um,u.gamma_soot):
        f=u.f45 if angle==45 else u.f90
        result=kappa_terms(base['Gamma_int_J_m2'],gs,base['sigma0_kPa']*1e3,lk*1e-6,estar,f)
        rows.append(dict(base,angle_deg=angle,lk_um=lk,Gamma_soot_J_m2=gs,**result))




# --- v3: forward temperature scan ---
def thermal_state(T,t0,tfinal,cte_m,cte_s,shrink,M,p0,q0):
    """Prescribed fully constrained thermal proxy. All stresses in Pa.

    CTEs and cumulative drying shrinkage are in ppm. The initial pressure
    is independent of initial axial compression. No contact solver is implied.
    """
    dT=T-t0
    em=cte_m*dT
    es=cte_s*dT
    ed=shrink*dT/(tfinal-t0)
    x=(em-es+ed)*1e-6
    s=M*x
    return em,es,ed,x,s,p0-s,s-q0


def temperature_mode(u,parser,estar,M):
    """Evaluate conditional kappa, not actual G_soot or fracture initiation."""
    def require(ok,msg):
        if not ok: parser.error(msg)
    numbers=[u.t0,u.tfinal,u.cte_mold_ppm,u.cte_soot_ppm,u.p0_kpa,u.q0_kpa,
             u.mu_static,u.mu_kinetic,u.dc_um,u.chi,u.sigma_factor,estar,M]
    numbers+=u.tau_kpa+u.shrinkage_ppm+u.lk_um+u.gamma_soot+list(u.f45)+list(u.f90)
    require(all(math.isfinite(v) for v in numbers),'Temperature inputs must be finite')
    require(all(v>=0 for v in u.shrinkage_ppm),'Drying shrinkage must be nonnegative (positive contraction)')
    require(not (u.temperature_c is not None and u.temperature_step_c is not None),
            'Use explicit temperatures OR a temperature step, not both')
    require(not (u.lambda_values is not None and u.sigma0_kpa is not None),
            'Use lambda sweep OR sigma0 override, not both')
    require(u.sigma0_kpa is None or (math.isfinite(u.sigma0_kpa) and u.sigma0_kpa>=0),
            'Temperature mode requires nonnegative finite sigma0 override')
    lambdas=u.lambda_values if u.lambda_values is not None else [u.sigma_factor]
    require(all(math.isfinite(v) and v>=0 for v in lambdas),'Lambda values must be finite and nonnegative')
    if u.temperature_c is not None:
        temperatures=u.temperature_c
        require(all(math.isfinite(T) and u.t0<=T<=u.tfinal for T in temperatures),
                'All temperatures must be within [t0,tfinal], the assumed linear shrinkage range')
    else:
        step=1.0 if u.temperature_step_c is None else u.temperature_step_c
        require(math.isfinite(step) and step>0,'Temperature step must be positive and finite')
        n=(u.tfinal-u.t0)/step
        require(math.isfinite(n) and n<=100000,'Temperature sweep too large; use a larger step')
        temperatures=[u.t0+i*step for i in range(int(n)+1)]
        if math.isclose(temperatures[-1],u.tfinal,rel_tol=0,abs_tol=1e-9): temperatures[-1]=u.tfinal
        else: temperatures.append(u.tfinal)
    rows=[]
    p0=u.p0_kpa*1e3; q0=u.q0_kpa*1e3
    print('Temperature mode: no front or actual G_int calculated. Kappa is a conditional critical-state index.\n'
          'Geometry/diameter is not an input to this local fully constrained proxy. '          'At contact loss, kappa is intentionally blank.',file=sys.stderr)
    for tau,shrink,angle,lk,gs,lam in itertools.product(u.tau_kpa if u.gamma_int is None else [None],u.shrinkage_ppm,u.angle,u.lk_um,u.gamma_soot,lambdas):
        f=u.f45 if angle==45 else u.f90
        def gamma(p):
            return u.gamma_int if u.gamma_int is not None else weakening_energy(p,tau*1e3,u.chi,u.mu_static,u.mu_kinetic,u.dc_um*1e-6)
        g_ref=gamma(p0)
        sigma_ref=0 if u.sigma0_kpa is None else u.sigma0_kpa*1e3
        k_ref=kappa_terms(g_ref,gs,sigma_ref,lk*1e-6,estar,f)['kappa_full'] if g_ref>0 else None
        slope=M*(u.cte_mold_ppm-u.cte_soot_ppm+shrink/(u.tfinal-u.t0))*1e-6
        T_loss=u.t0+p0/slope if slope>0 else None
        for T in temperatures:
            em,es,ed,x,s,p,net=thermal_state(T,u.t0,u.tfinal,u.cte_mold_ppm,u.cte_soot_ppm,shrink,M,p0,q0)
            sigma=lam*max(net,0) if u.sigma0_kpa is None else u.sigma0_kpa*1e3
            row=dict(mode='temperature',T_C=T,T0_C=u.t0,Tfinal_C=u.tfinal,
                     cte_mold_ppm_K=u.cte_mold_ppm,cte_soot_ppm_K=u.cte_soot_ppm,
                     shrinkage_final_ppm=shrink,mold_thermal_strain_ppm=em,soot_thermal_strain_ppm=es,
                     drying_shrinkage_ppm=ed,mismatch_strain_ppm=x*1e6,
                     mismatch_thermal_stress_kPa=M*(em-es)*1e-9,
                     mismatch_drying_stress_kPa=M*ed*1e-9,
                     mismatch_stress_kPa=s/1e3,initial_axial_compression_kPa=u.q0_kpa,
                     net_axial_stress_kPa=net/1e3,p0_kPa=u.p0_kpa,
                     trial_radial_pressure_kPa=p/1e3,contact_pressure_kPa=max(p,0)/1e3,
                     T_contact_loss_C=T_loss,lambda_factor=lam if u.sigma0_kpa is None else None,
                     sigma0_kPa=sigma/1e3,angle_deg=angle,lk_um=lk,tau_kPa=tau,
                     dc_um=u.dc_um if tau is not None else None,mu_static=u.mu_static if tau is not None else None,
                     mu_kinetic=u.mu_kinetic if tau is not None else None,chi=u.chi if tau is not None else None,
                     Gamma_soot_J_m2=gs,E_star_MPa=estar/1e6,M_MPa=M/1e6,
                     f0=f[0],f1=f[1],f2=f[2],gamma_source='constant_input' if tau is None else 'weakening_law',
                     status='positive_pressure',Gamma_int_J_m2=None,eta=None,F0=None,F1=None,F2=None,
                     F1_over_F0_pct=None,F2_over_F0_pct=None,F_total=None,
                     kappa_baseline=None,kappa_first_order=None,kappa_full=None,
                     kappa_full_over_baseline=None,kappa_full_over_T0=None,
                     G_soot_if_Gint_eq_Gamma_J_m2=None)
            if p<=max(1e-8,p0*1e-12):
                row['status']='contact_loss_or_beyond'
            else:
                g=gamma(p); row['Gamma_int_J_m2']=g
                if g<=0:
                    row['status']='zero_weakening_energy'
                else:
                    k=kappa_terms(g,gs,sigma,lk*1e-6,estar,f)
                    for key in ('eta','F0','F1','F2','F1_over_F0_pct','F2_over_F0_pct','F_total','kappa_baseline','kappa_first_order','kappa_full'):
                        row[key]=k[key]
                    row['kappa_full_over_baseline']=k['kappa_full']/k['kappa_baseline']
                    row['kappa_full_over_T0']=k['kappa_full']/k_ref if k_ref is not None and k_ref>0 else None
                    row['G_soot_if_Gint_eq_Gamma_J_m2']=k['G_soot_J_m2']
            rows.append(row)
    return output_rows(rows,u.csv,['T_C','shrinkage_final_ppm','tau_kPa','angle_deg','lk_um','lambda_factor',
                                  'mismatch_stress_kPa','net_axial_stress_kPa','contact_pressure_kPa',
                                  'sigma0_kPa','Gamma_int_J_m2','kappa_baseline','kappa_full',
                                  'kappa_full_over_baseline','kappa_full_over_T0','status'])


# --- Sections 15-16: critical path, maxima and sensitivities ---
# Parameter coordinates below use SI. a/R and H/D are dimensionless.

def model_inputs(u,D,tau,shrink,angle,lk,gs,Es,b1,b2,M,estar):
    return dict(R=D*.0254/2,H=D*.0254*u.height_over_diameter,fronts=u.fronts,
                p0=u.p0_kpa*1e3,q0=u.q0_kpa*1e3,tau=tau*1e3,chi=u.chi,
                mus=u.mu_static,muk=u.mu_kinetic,dc=u.dc_um*1e-6,
                gs=gs,lk=lk*1e-6,lam=u.sigma_factor,
                override=None if u.sigma0_kpa is None else u.sigma0_kpa*1e3,
                cte_m=u.cte_mold_ppm,cte_s=u.cte_soot_ppm,shrink=shrink,
                t0=u.t0,tfinal=u.tfinal,Es=Es,b1=b1,b2=b2,M=M,estar=estar,
                f=tuple(u.f45 if angle==45 else u.f90),amin=u.a_min)


def rate(m):
    return (m['cte_m']-m['cte_s']+m['shrink']/(m['tfinal']-m['t0']))*1e-6


def front(m,u,thermal=True):
    st=critical_front(m['R'],u,m['p0'],m['q0'],m['tau'],m['chi'],m['mus'],m['muk'],m['dc'],m['Es'],m['b1'],m['b2'])
    if st is None or rate(m)<=0: return None
    p,s,slide,g,gap=st
    T=m['t0']+(m['p0']-p)/(m['M']*rate(m))
    if thermal and T>m['tfinal']+1e-9: return None
    sigma=m['lam']*s if m['override'] is None else m['override']
    return dict(u=u,p=p,s=s,slide=slide,g=g,gap=gap,T=T,sigma=sigma,
                **kappa_terms(g,m['gs'],sigma,m['lk'],m['estar'],m['f']))


def bisect_transition(pred,lo,hi):
    """Return last valid point; predicate true at lo and false at hi."""
    for _ in range(65):
        mid=(lo+hi)/2
        if pred(mid): lo=mid
        else: hi=mid
    return lo


def real_roots_interval(coeff,lo,hi):
    """Real polynomial roots in [lo,hi], degrees <=3, via derivative isolation.
    Scale the variable to a unit-sized domain for the caller. Includes tangencies.
    """
    scale=max(abs(c) for c in coeff)
    if scale==0: return []  # identically zero: endpoints suffice
    c=[v/scale for v in coeff]
    while len(c)>1 and c[0]==0: c.pop(0)
    if len(c)==1: return []
    if len(c)==2:
        r=-c[1]/c[0]
        return [r] if lo<=r<=hi else []
    def val(x):
        y=0
        for v in c: y=y*x+v
        return y
    n=len(c)-1
    cuts=[lo]+real_roots_interval([v*(n-i) for i,v in enumerate(c[:-1])],lo,hi)+[hi]
    roots=[]
    for x in cuts:
        if abs(val(x))<1e-12: roots.append(x)
    for a,b in zip(cuts,cuts[1:]):
        va,vb=val(a),val(b)
        if va*vb>=0: continue
        for _ in range(70):
            mid=(a+b)/2; vm=val(mid)
            if va*vm<=0: b=mid
            else: a=mid; va=vm
        roots.append((a+b)/2)
    return sorted(set(roots))


def maximum(m):
    """Maximize over the ideal monotone positive-pressure critical branch.
    Endpoints plus exact cubic stationary candidates (report 15.7).
    An inaccessible end is approached from the admissible side, not crossed.
    """
    start=m['amin']; end=m['H']/(m['fronts']*m['R'])
    first=front(m,start)
    if first is None or end<start: return None
    last=front(m,end); status='geometry'
    if last is None:
        end=bisect_transition(lambda u: front(m,u) is not None,start,end)
        last=front(m,end)
        status='heating_limit' if front(m,end,False) is not None and abs(last['T']-m['tfinal'])<1e-5 else 'branch_limit_approx_supremum'
    A=.5*m['dc']*(1-m['chi'])*m['tau']; B=.5*m['dc']*(m['mus']-m['muk'])
    gbar=A+B*(m['p0']-m['q0']); f0,f1,f2=m['f']
    candidates=[first,last]
    if B>0 and m['override'] is None and first['s']<last['s'] and m['lam']!=0:
        c1=f1*m['lam']*math.sqrt(m['lk']/m['estar']); c2=f2*m['lam']**2*m['lk']/m['estar']
        # y=sqrt(g), z=y/sqrt(g_first); scale cubic to improve conditioning.
        yscale=math.sqrt(first['g']); zlo=math.sqrt(last['g'])/yscale
        coeff=[-2*c2/B*yscale**3,1.5*c1*yscale**2,
               (2*c2*gbar/B-B*f0)*yscale,-.5*c1*gbar]
        for z in real_roots_interval(coeff,zlo,1):
            target=(gbar-(z*yscale)**2)/B
            if not first['s']<target<last['s']: continue
            a,b=start,end
            for _ in range(60):
                mid=(a+b)/2
                if front(m,mid)['s']<target: a=mid
                else: b=mid
            candidates.append(front(m,(a+b)/2))
    # Fixed sigma: a stationary point can exist for f1*sigma<0
    # (a minimum, included for completeness). B=0 gives a convex quadratic in s.
    if B>0 and m['override'] is not None:
        c=f1*m['override']*math.sqrt(m['lk']/m['estar'])
        if c<0:
            gt=(c/(2*f0))**2
            if last['g']<gt<first['g']:
                a,b=start,end
                for _ in range(60):
                    mid=(a+b)/2
                    if front(m,mid)['g']>gt: a=mid
                    else: b=mid
                candidates.append(front(m,(a+b)/2))
    base=max(candidates,key=lambda s:s['kappa_baseline'])
    full=max(candidates,key=lambda s:s['kappa_full'])
    return base,full,first,last,status,candidates


def analytic_sensitivity(m,st,key,baseline=False,du=0):
    """Section 16.4 implicit derivative. Fixed a/R unless du/dX supplied.
    Elastic constants/f fixed. R and H independent; delta_mu fixes mu_k.
    """
    u,p,g,s=st['u'],st['p'],st['g'],st['s']; b1=m['b1']; k=m['muk']
    L=math.exp(-2*k*b1*u); z=2*k*b1*u
    w=2*u if z==0 else -math.expm1(-z)/(k*b1)
    # analytic derivative of w wrt k, stable Taylor expansion near zero
    wk=2*u*(2*b1*u)*(-.5+z/3-z*z/8+z**3/30) if abs(z)<1e-4 else (z*L+math.expm1(-z))/(k*k*b1)
    D=L+k*w; h=2*math.sqrt(m['Es']/(m['b2']*m['R'])); Q=h/(2*math.sqrt(g))
    B=.5*m['dc']*(m['mus']-k); N=D+Q*B; P=m['p0']-m['q0']
    dP=(key=='p0')-(key=='q0'); dk=(key=='muk'); dtau=(key=='tau'); dchi=(key=='chi')
    du+=1 if key=='u' else 0
    dL=-2*b1*(u*dk+k*du)*L; dw=wk*dk+2*L*du
    dD=dL+dk*w+k*dw
    dr=(dchi*m['tau']+m['chi']*dtau)*w+m['chi']*m['tau']*dw
    dh=-h/(2*m['R']) if key in ('R','R_similar') else 0
    gx={'dc':g/m['dc'],'tau':.5*m['dc']*(1-m['chi']),
        'chi':-.5*m['dc']*m['tau'],'mus':.5*m['dc']*p,'muk':-.5*m['dc']*p,
        'delta_mu':.5*m['dc']*p}.get(key,0)
    dp=(L*dP+P*dL-p*dD-dr-dh*math.sqrt(g)-Q*gx)/N
    dg=gx+B*dp
    f0,f1,f2=m['f']; gs=m['gs']; l=m['lk']; e=m['estar']; sig=st['sigma']
    if baseline:
        return f0*dg/gs-(st['kappa_baseline']/gs if key=='gs' else 0)
    dsig=(m['lam']*(dP-dp)+(s if key=='lam' else 0)) if m['override'] is None else (1 if key=='override' else 0)
    kg=(f0+.5*f1*sig*math.sqrt(l/(e*g)))/gs
    ks=(f1*math.sqrt(l*g/e)+2*f2*l*sig/e)/gs
    kl=(.5*f1*sig*math.sqrt(g/(e*l))+f2*sig*sig/e)/gs
    return kg*dg+ks*dsig+(kl if key=='lk' else 0)-(st['kappa_full']/gs if key=='gs' else 0)


PARAMS={'gs':('Gamma_soot','J/m2',1),'dc':('delta_c','um',1e-6),
        'tau':('tau0','kPa',1e3),'mus':('mu_static','1',1),'muk':('mu_kinetic','1',1),
        'delta_mu':('Delta_mu (mu_k fixed)','1',1),'p0':('p0','kPa',1e3),'q0':('q0','kPa',1e3),
        'chi':('chi','1',1),'R':('radius (H fixed for max)','in',.0254),'H':('height (R fixed)','in',.0254),'R_similar':('radius (H/R fixed)','in',.0254),
        'lam':('sigma_factor','1',1),'override':('sigma0 override','kPa',1e3),'lk':('kink_length','um',1e-6),
        'u':('a/R','1',1),'cte_m':('mold_CTE','ppm/K',1),'cte_s':('soot_CTE','ppm/K',1),
        'shrink':('drying_shrinkage','ppm',1)}


def param_value(m,st,key):
    if key=='delta_mu': return m['mus']-m['muk']
    if key=='u': return st['u']
    if key=='R_similar': return m['R']
    return m[key]


def perturb(m,key,step):
    n=m.copy()
    if key=='delta_mu': n['mus']+=step
    elif key=='R_similar':
        n['R']+=step; n['H']*=n['R']/m['R']
    else: n[key]+=step
    if not (n['mus']>=n['muk']>=0 and n['tau']>=0 and n['p0']>0 and n['q0']>=0 and 0<=n['chi']<=1 and n['lam']>=0 and all(n[k]>0 for k in ('R','H','gs','dc','lk'))): return None
    return n


def max_derivative(m,result,key,baseline):
    """Analytic envelope where unique, smooth and not truncated; numerical
    one-sided/central recomputed maxima otherwise. Return both side slopes.
    """
    base,full,first,last,status,candidates=result; st=base if baseline else full
    field='kappa_baseline' if baseline else 'kappa_full'; K=st[field]
    x=param_value(m,st,key); unit=PARAMS[key][2]
    dx=max(abs(x)*1e-5,unit*1e-5)
    slopes=[]
    for sign in (-1,1):
        n=perturb(m,key,sign*dx)
        r=None if n is None else maximum(n)
        slopes.append(None if r is None else (r[0 if baseline else 1][field]-K)/(sign*dx))
    left,right=slopes
    distinct_tie=any(abs(t[field]-K)<1e-9*max(1,abs(K)) and abs(t['u']-st['u'])>1e-7 for t in candidates)
    at_end=abs(st['u']-last['u'])<1e-8 and abs(last['u']-first['u'])>1e-8
    if not distinct_tie and (not at_end or status=='geometry') and last['u']-first['u']>1e-8:
        du=0
        if at_end and key=='R': du=-last['u']/m['R']
        if at_end and key=='H': du=last['u']/m['H']
        d=analytic_sensitivity(m,st,key,baseline,du)
        # Do not report analytic derivative across an accessible-path change.
        if all(v is None or math.isclose(v,d,rel_tol=.005,abs_tol=1e-7/unit) for v in slopes) and any(v is not None for v in slopes):
            return d,('analytic_envelope_checked' if all(v is not None for v in slopes) else 'analytic_one_sided_checked'),left,right
    if left is None and right is None: return None,'unavailable',left,right
    if left is None or right is None: return right if left is None else left,'one_sided',left,right
    if not math.isclose(left,right,rel_tol=.005,abs_tol=1e-7/unit): return None,'different_one_sided_slopes',left,right
    return (left+right)/2,'recomputed_max_central',left,right


def output_rows(rows,path,columns):
    if not rows:
        print('No admissible cases.'); return 1
    def fmt(v): return '-' if v is None else f'{v:.7g}' if isinstance(v,(int,float)) else str(v)
    print(' | '.join(columns))
    for r in rows: print(' | '.join(fmt(r.get(c)) for c in columns))
    if path:
        fields=list(dict.fromkeys(k for r in rows for k in r))
        with open(path,'w',newline='',encoding='utf-8') as fp:
            writer=csv.DictWriter(fp,fieldnames=fields); writer.writeheader(); writer.writerows(rows)
        print(f'CSV saved: {path}')
    return 0


def stress_partials(m,st,baseline):
    """Independent critical-state partials and mismatch-path slope (15.6)."""
    f0,f1,f2=m['f']; g=st['g']; sig=st['sigma']; l=m['lk']; e=m['estar']; gs=m['gs']
    B=.5*m['dc']*(m['mus']-m['muk'])
    kg=f0/gs if baseline else (f0+.5*f1*sig*math.sqrt(l/(e*g)))/gs
    ks=0 if baseline else (f1*math.sqrt(l*g/e)+2*f2*l*sig/e)/gs
    lam=0 if baseline or m['override'] is not None else m['lam']
    return dict(partial_K_Gamma_int=kg,partial_K_sigma0_per_kPa=ks*1e3,
                dK_dx_per_ppm=m['M']*(-B*kg+lam*ks)*1e-6)


def analysis_modes(u,Es,b1,b2,M,estar):
    print('NOTE: CTE/shrinkage fixed-front derivatives are conditional on accessibility. Mismatch-path slope is separately in CSV (per ppm).',file=sys.stderr)
    rows=[]
    for D,tau,shrink,angle,lk,gs in itertools.product(u.diameter_in,u.tau_kpa,u.shrinkage_ppm,u.angle,u.lk_um,u.gamma_soot):
        m=model_inputs(u,D,tau,shrink,angle,lk,gs,Es,b1,b2,M,estar)
        prefix=dict(mode=u.mode,diameter_in=D,height_in=m['H']/.0254,tau_kPa=tau,shrinkage_ppm=shrink,angle_deg=angle,lk_um=lk,Gamma_soot_J_m2=gs)
        if u.mode in ('max','max-sensitivity'):
            result=maximum(m)
            if result is None:
                print(f'SKIP no admissible critical onset: {prefix}',file=sys.stderr); continue
            base,full,first,last,status,candidates=result
            if u.mode=='max':
                A=.5*m['dc']*(1-m['chi'])*m['tau']; B=.5*m['dc']*(m['mus']-m['muk'])
                rows.append(dict(prefix,K_baseline=base['kappa_baseline'],K_full=full['kappa_full'],
                    u_baseline=base['u'],u_full=full['u'],T_baseline_C=base['T'],T_full_C=full['T'],
                    p_baseline_kPa=base['p']/1000,p_full_kPa=full['p']/1000,
                    Gamma_int_baseline_J_m2=base['g'],Gamma_int_full_J_m2=full['g'],sigma0_full_kPa=full['sigma']/1000,
                    a_over_R_start=first['u'],a_over_R_end=last['u'],end_status=status,
                    ideal_baseline_bound=m['f'][0]*(A+B*(m['p0']-m['q0']))/gs,
                    candidate_count=len(candidates),
                    dK_baseline_dx_per_ppm=stress_partials(m,base,True)['dK_dx_per_ppm'],
                    dK_full_dx_per_ppm=stress_partials(m,full,False)['dK_dx_per_ppm']))
                continue
            states=[(True,base),(False,full)]
        else:
            states=[]
            for ar in u.a_over_r:
                st=front(m,ar)
                if st is not None: states.extend([(True,st),(False,st)])
                else: print(f'SKIP no critical state at a/R={ar:g}: {prefix}',file=sys.stderr)
        for baseline,st in states:
            K=st['kappa_baseline' if baseline else 'kappa_full']
            for key,(label,unit,scale) in PARAMS.items():
                if key=='u' and u.mode=='max-sensitivity': continue
                if key=='override' and m['override'] is None: continue
                if key=='lam' and m['override'] is not None: continue
                if u.mode=='max-sensitivity': d,method,left,right=max_derivative(m,result,key,baseline)
                else: d=analytic_sensitivity(m,st,key,baseline); method='analytic_fixed_front'; left=right=None
                x=param_value(m,st,key)
                rows.append(dict(prefix,model='baseline' if baseline else 'full',a_over_R=st['u'],T_C=st['T'],kappa=K,
                    parameter=label,input_value=x/scale,unit=unit,dK_dX=None if d is None else d*scale,
                    normalized_S=None if d is None or x==0 or K<=0 else d*x/K,
                    left_dK_dX=None if left is None else left*scale,right_dK_dX=None if right is None else right*scale,method=method,**stress_partials(m,st,baseline)))
    cols=['diameter_in','tau_kPa','shrinkage_ppm','angle_deg','lk_um','K_baseline','K_full','u_baseline','u_full','T_baseline_C','T_full_C','end_status'] if u.mode=='max' else ['diameter_in','tau_kPa','angle_deg','lk_um','model','a_over_R','parameter','input_value','unit','dK_dX','normalized_S','method']
    return output_rows(rows,u.csv,cols)


# --- Section 18: experimental apparent weakening energy ---
def ejection_mode(u,parser):
    if bool(u.ejection_csv)==bool(u.energy_csv): parser.error('Ejection mode requires exactly one of --ejection-csv or --energy-csv')
    if u.energy_csv and (u.weakened_area_m2 is not None or u.full_interface_area): parser.error('Global energy CSV supplies area per cycle; do not specify a separate area')
    if u.ejection_csv:
        if (u.weakened_area_m2 is not None)==u.full_interface_area: parser.error('Specify actual --weakened-area-m2 or explicitly --full-interface-area')
        if u.full_interface_area:
            if len(u.diameter_in)!=1 or u.diameter_in[0]<=0 or u.height_over_diameter<=0: parser.error('Full-area assumption requires one positive diameter and positive H/D')
            area=math.pi*(u.diameter_in[0]*.0254)**2*u.height_over_diameter
        else: area=u.weakened_area_m2
        if not math.isfinite(area) or area<=0: parser.error('Area must be positive and finite')
    rows=[]
    try:
        with open(u.ejection_csv or u.energy_csv,newline='',encoding='utf-8-sig') as fp:
            data=list(csv.DictReader(fp))
        def num(r,k):
            x=float(r[k])
            if not math.isfinite(x): raise ValueError(f'Nonfinite {k}')
            return x
        def cyc(r):
            n=int(r['cycle'])
            if n<1: raise ValueError('Cycle must be a positive integer')
            return n
        if u.ejection_csv:
            groups={}
            for r in data: groups.setdefault(cyc(r),[]).append((num(r,'slip_um'),num(r,'force_N'),num(r,'residual_N')))
            for n,points in sorted(groups.items()):
                if len(points)<2 or any(b[0]<=a[0] for a,b in zip(points,points[1:])): raise ValueError(f'Cycle {n}: slip must be strictly increasing, at least two samples; no unloading data in slip mode')
                work=sum((b[0]-a[0])*1e-6*((a[1]-a[2])+(b[1]-b[2]))/2 for a,b in zip(points,points[1:]))
                rows.append(dict(cycle=n,area_m2=area,excess_work_mJ=work*1000,Gamma_app_J_m2=work/area,method='corrected_slip_trapezoid',slip_span_um=points[-1][0]-points[0][0]))
        else:
            seen=set()
            for r in data:
                n=cyc(r); area=num(r,'area_m2')
                if n in seen or area<=0: raise ValueError('Require unique cycles and positive areas')
                seen.add(n)
                W,U,F,O=(num(r,k) for k in ('external_mJ','delta_U_mJ','residual_mJ','other_mJ'))
                if F<0 or O<0: raise ValueError('Residual and other dissipations must be nonnegative')
                work=W-U-F-O
                rows.append(dict(cycle=n,area_m2=area,excess_work_mJ=work,Gamma_app_J_m2=work/1000/area,method='global_energy_balance'))
        rows.sort(key=lambda r:r['cycle'])
        if not rows: raise ValueError('Empty CSV')
    except (OSError,ValueError,KeyError,TypeError) as exc: parser.error(str(exc))
    by={r['cycle']:r for r in rows}
    if 1 in by and 2 in by:
        g1,g2=by[1]['Gamma_app_J_m2'],by[2]['Gamma_app_J_m2']
        by[1]['first_pass_excess_J_m2']=g1-g2; by[1]['repeatable_J_m2']=g2
        if 3 in by: by[1]['cycle2_minus_cycle3_J_m2']=g2-by[3]['Gamma_app_J_m2']
        print('Cycle 1 minus cycle 2 is first-pass apparent excess, NOT necessarily anchoring alone or total Gamma_int.')
    print('WARNING: apparent energies only; comparable pressure, contact area, cycle history and correction of bulk/fixture work must be independently established.',file=sys.stderr)
    if any(r['Gamma_app_J_m2']<0 for r in rows): print('WARNING: negative apparent energy retained for diagnostics; do not use as intrinsic Gamma_int.',file=sys.stderr)
    return output_rows(rows,u.csv,['cycle','area_m2','excess_work_mJ','Gamma_app_J_m2','first_pass_excess_J_m2','repeatable_J_m2','cycle2_minus_cycle3_J_m2'])


if __name__=='__main__':
    sys.exit(main())
