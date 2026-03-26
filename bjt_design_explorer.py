"""
EECE 3200 Lab 03 - 3-Transistor Design Explorer
Topology:
  Stage1: Common-Emitter (CE) gain stage
  Stage2: Emitter-Follower (EF) buffer stage
  Stage3: Emitter-Follower (EF) output stage (driven by Stage2, biased by its own divider)

Goal:
  Search E12/E24 resistor values that satisfy (worst-case over beta range):
    |Av| >= AV_MIN
    Rin >= RIN_MIN
    Rout(after Cout at f_test) <= ROUT_MAX
    Isupply <= ISUP_MAX

Important modeling notes:
- Midband small-signal approximations (good for screening; still verify in Multisim).
- Rout is evaluated at the node AFTER Cout:
    Zout_total ≈ Rout_emitter + 1/(j*2*pi*f*Cout)
  We compare the magnitude |Zout_total| to ROUT_MAX (matches droop-method behavior better).
- Stage2 exists to provide a low Thevenin drive to Stage3 base without burning divider current.
"""

from dataclasses import dataclass
import math
from typing import List, Tuple

# -----------------------------
# USER SETTINGS (EDIT THESE)
# -----------------------------
VCC = 15.0
RL = 10_000.0            # nominal load for gain/Rout checks (lab spec)

BETA_MIN = 150.0
BETA_MAX = 250.0

VT = 0.02585
VBE = 0.70
VCE_GUARD = 0.30         # keep VCE comfortably out of saturation

SERIES = "E12"           # "E12" or "E24"

# Spec constraints
AV_MIN   = 100.0
RIN_MIN  = 600.0
ROUT_MAX = 8.0
ISUP_MAX = 20e-3

# Output coupling cap used in your build + freq where you "care" about Rout
COUT = 100e-6
F_TEST = 1000.0

# DC targets (starting points; the search can vary currents)
IC1_TARGET = 1.0e-3
VC1_TARGET = 7.5
VE1_TARGET = 1.2

# Stage2 buffer current candidates (mA)
IC2_CANDS = [0.8e-3, 1.0e-3, 1.5e-3, 2.0e-3]

# Stage3 output current candidates (mA)  (higher helps Rout but costs current)
IC3_CANDS = [6e-3, 8e-3, 10e-3, 12e-3, 15e-3]

# Mid-supply-ish emitter biases for followers
VE2_TARGET = 7.0
VE3_TARGET = 7.0

# Divider stiffness (Idiv = K * Ib)
KDIV1 = 8.0
KDIV2 = 8.0
KDIV3 = 8.0

# E-series clamp limits for divider resistors
R_DIV_MIN = 5e3
R_DIV_MAX = 500e3

# Search pools
RC1_CANDS = [3.3e3, 4.7e3, 5.6e3, 6.8e3, 8.2e3, 10e3, 12e3, 15e3]
RE1_UNBYP_CANDS = [0.0, 10.0, 15.0, 22.0, 33.0, 47.0, 68.0]

# Print top N
TOP_N = 10


# -----------------------------
# E-Series helpers
# -----------------------------
E12 = [1.0, 1.2, 1.5, 1.8, 2.2, 2.7, 3.3, 3.9, 4.7, 5.6, 6.8, 8.2]
E24 = [1.0, 1.1, 1.2, 1.3, 1.5, 1.6, 1.8, 2.0, 2.2, 2.4, 2.7, 3.0,
       3.3, 3.6, 3.9, 4.3, 4.7, 5.1, 5.6, 6.2, 6.8, 7.5, 8.2, 9.1]

def eseries_values():
    return E12 if SERIES.upper() == "E12" else E24

def clamp(x, lo, hi):
    return max(lo, min(hi, x))

def snap_to_eseries(R: float) -> float:
    if R <= 0:
        return R
    base = eseries_values()
    decade = 10 ** math.floor(math.log10(R))
    norm = R / decade
    closest = min(base, key=lambda x: abs(x - norm))
    return closest * decade

def parallel(*Rs: float) -> float:
    inv = 0.0
    for R in Rs:
        if R is None or R <= 0 or not math.isfinite(R):
            continue
        inv += 1.0 / R
    return (1.0 / inv) if inv > 0 else float("inf")

def fmt_ohm(R: float) -> str:
    if not math.isfinite(R):
        return "inf"
    if R >= 1e6:
        return f"{R/1e6:.3g} MΩ"
    if R >= 1e3:
        return f"{R/1e3:.3g} kΩ"
    return f"{R:.3g} Ω"

def fmt_v(x: float) -> str:
    return f"{x:.3f} V"

def fmt_a(I: float) -> str:
    if abs(I) < 1e-3:
        return f"{I*1e6:.3f} µA"
    if abs(I) < 1:
        return f"{I*1e3:.3f} mA"
    return f"{I:.3f} A"


# -----------------------------
# Small-signal BJT core
# -----------------------------
def small_signal_params(Ic: float, beta: float) -> Tuple[float, float, float]:
    gm = Ic / VT
    re = 1.0 / gm if gm > 0 else float("inf")
    rpi = beta / gm if gm > 0 else float("inf")
    return gm, re, rpi

def bias_divider(Vb_target: float, Ib: float, k_div: float) -> Tuple[float, float, float]:
    """
    Choose Rtop/Rbot so divider current Idiv ≈ k_div * Ib.
    Returns (Rtop, Rbot, achieved Vb from divider).
    """
    Idiv = max(k_div * Ib, 1e-6)
    Rbot = Vb_target / Idiv
    Rtop = (VCC - Vb_target) / Idiv
    Rtop = snap_to_eseries(clamp(Rtop, R_DIV_MIN, R_DIV_MAX))
    Rbot = snap_to_eseries(clamp(Rbot, R_DIV_MIN, R_DIV_MAX))
    Vb_ach = VCC * (Rbot / (Rtop + Rbot))
    return Rtop, Rbot, Vb_ach

def divider_current(Rtop: float, Rbot: float) -> float:
    return VCC / (Rtop + Rbot)


# -----------------------------
# Stage models
# -----------------------------
def rin_stage3_base(beta: float, Ic3: float, RE3: float, R3t: float, R3b: float, RL: float) -> float:
    _, _, rpi3 = small_signal_params(Ic3, beta)
    emload3 = parallel(RE3, RL)  # midband, Cout ~ short for gain/Rin of the follower itself
    rin_b3 = rpi3 + (beta + 1.0) * emload3
    return parallel(R3t, R3b, rin_b3)

def ef_gain(beta: float, Ic: float, RE: float, load_at_emitter: float) -> float:
    _, re, _ = small_signal_params(Ic, beta)
    emload = parallel(RE, load_at_emitter)
    return emload / (emload + re) if (emload + re) > 0 else 0.0

def ef_rout_emitter(beta: float, Ic: float, RE: float, R_drive_base: float, Rtop: float, Rbot: float) -> float:
    """
    Output resistance seen looking into the emitter node of an EF (before Cout).
    Approx: rout_int ≈ re + (Rbase_th / (beta+1)), then in parallel with RE.
    Here Rbase_th includes bias divider and the source driving the base.
    """
    _, re, rpi = small_signal_params(Ic, beta)
    Rbias = parallel(Rtop, Rbot, rpi)
    Rb_th = parallel(Rbias, R_drive_base)
    rout_int = re + (Rb_th / (beta + 1.0))
    return parallel(rout_int, RE)

def ce_gain(beta: float, Ic1: float, RC1: float, RE1_unbyp: float, load_at_collector: float) -> float:
    _, re1, _ = small_signal_params(Ic1, beta)
    denom = re1 + max(RE1_unbyp, 0.0)
    if denom <= 0:
        return 0.0
    return -(parallel(RC1, load_at_collector) / denom)

def rin_stage1_total(beta: float, Ic1: float, RE1_unbyp: float, R1t: float, R1b: float) -> float:
    _, _, rpi1 = small_signal_params(Ic1, beta)
    rin_b = rpi1 + (beta + 1.0) * max(RE1_unbyp, 0.0)
    return parallel(R1t, R1b, rin_b)


# -----------------------------
# Design container
# -----------------------------
@dataclass
class Design3:
    # Stage1
    RC1: float
    RE1_DC: float
    RE1_UNBYP: float
    RE1_BYP: float
    R1t: float
    R1b: float

    # Stage2
    RE2: float
    R2t: float
    R2b: float

    # Stage3
    RE3: float
    R3t: float
    R3b: float

    # worst-case metrics
    Av_min_abs: float
    Rin_min: float
    Rout_max_afterC: float
    Isupply_max: float

    # nominal achieved DC nodes (beta_nom)
    Vb1: float
    Ve1: float
    Vc1: float
    Vb2: float
    Ve2: float
    Vb3: float
    Ve3: float

def score(d: Design3) -> float:
    # Higher score = more margin
    return (
        2.0*(d.Av_min_abs/AV_MIN)
        + 0.5*(d.Rin_min/RIN_MIN)
        + 1.0*(ROUT_MAX/max(d.Rout_max_afterC, 1e-9))
        + 0.5*(ISUP_MAX/max(d.Isupply_max, 1e-9))
    )


# -----------------------------
# Explorer
# -----------------------------
def explore() -> List[Design3]:
    beta_nom = 0.5*(BETA_MIN + BETA_MAX)
    designs: List[Design3] = []

    # Precompute stage1 total emitter resistor from targets and conservative Ie
    IE1_cons = IC1_TARGET*(1.0 + 1.0/BETA_MIN)
    RE1_DC = snap_to_eseries(VE1_TARGET / IE1_cons)

    # Make sure RC1 includes a value that tries to hit VC1_TARGET at IC1_TARGET
    RC1_from_target = snap_to_eseries((VCC - VC1_TARGET)/IC1_TARGET)
    rc_pool = sorted(set([snap_to_eseries(x) for x in RC1_CANDS + [RC1_from_target]]))
    re1u_pool = [snap_to_eseries(x) for x in RE1_UNBYP_CANDS]

    # Search current combos (keep it bounded)
    for IC2 in IC2_CANDS:
        IE2_cons = IC2*(1.0 + 1.0/BETA_MIN)
        RE2 = snap_to_eseries(VE2_TARGET / IE2_cons)

        for IC3 in IC3_CANDS:
            IE3_cons = IC3*(1.0 + 1.0/BETA_MIN)
            RE3 = snap_to_eseries(VE3_TARGET / IE3_cons)

            for RC1 in rc_pool:
                for RE1_UNBYP in re1u_pool:
                    if RE1_UNBYP > RE1_DC:
                        continue
                    RE1_BYP = RE1_DC - RE1_UNBYP

                    # ---- Bias dividers (nominal) ----
                    # Stage1 CE
                    Vb1_t = VE1_TARGET + VBE
                    Ib1 = IC1_TARGET / beta_nom
                    R1t, R1b, Vb1 = bias_divider(Vb1_t, Ib1, KDIV1)
                    Ve1 = Vb1 - VBE
                    Ie1 = Ve1/RE1_DC if RE1_DC > 0 else 0.0
                    Ic1 = Ie1*(beta_nom/(beta_nom+1.0)) if Ie1 > 0 else 0.0
                    Vc1 = VCC - Ic1*RC1
                    if Ic1 <= 0:
                        continue
                    if Vc1 <= Ve1:
                        continue
                    if (Vc1 - Ve1) <= VCE_GUARD:
                        continue

                    # Stage2 EF buffer (its base gets AC via coupling cap, DC via divider)
                    Vb2_t = VE2_TARGET + VBE
                    Ib2 = IC2 / beta_nom
                    R2t, R2b, Vb2 = bias_divider(Vb2_t, Ib2, KDIV2)
                    Ve2 = Vb2 - VBE
                    if Ve2 <= 0.5 or Ve2 >= (VCC - VCE_GUARD):
                        continue

                    # Stage3 EF output (base gets AC via coupling cap from stage2 emitter, DC via divider)
                    Vb3_t = VE3_TARGET + VBE
                    Ib3 = IC3 / beta_nom
                    R3t, R3b, Vb3 = bias_divider(Vb3_t, Ib3, KDIV3)
                    Ve3 = Vb3 - VBE
                    if Ve3 <= 0.5 or Ve3 >= (VCC - VCE_GUARD):
                        continue

                    # ---- Worst-case eval across beta extremes ----
                    Av_min_abs = float("inf")
                    Rin_min = float("inf")
                    Rout_max_afterC = 0.0
                    Isup_max = 0.0

                    # Capacitor reactance magnitude at test frequency
                    Xc_out = 1.0 / (2.0*math.pi*F_TEST*COUT) if (COUT > 0 and F_TEST > 0) else 0.0

                    for beta in (BETA_MIN, BETA_MAX):
                        # Stage3 base input (loads stage2 emitter)
                        Rin3b = rin_stage3_base(beta, IC3, RE3, R3t, R3b, RL)

                        # Stage2 gain and output resistance (drives stage3 base)
                        Av2 = ef_gain(beta, IC2, RE2, Rin3b)

                        # Stage2 base small-signal input (loads stage1 collector)
                        _, _, rpi2 = small_signal_params(IC2, beta)
                        Rin2_base_intr = rpi2 + (beta + 1.0)*parallel(RE2, Rin3b)
                        Rin2b = parallel(R2t, R2b, Rin2_base_intr)

                        # Stage1 gain
                        Av1 = ce_gain(beta, Ic1, RC1, RE1_UNBYP, Rin2b)

                        # Stage3 gain (midband, Cout ~ short for gain)
                        Av3 = ef_gain(beta, IC3, RE3, RL)

                        Av_total = Av1 * Av2 * Av3

                        # Stage1 Rin
                        Rin1 = rin_stage1_total(beta, Ic1, RE1_UNBYP, R1t, R1b)

                        # Rout at stage3 emitter node (before Cout)
                        Rdrive2_base = parallel(RC1, Rin2b)
                        Rout2_em = ef_rout_emitter(beta, IC2, RE2, Rdrive2_base, R2t, R2b)

                        Rdrive3_base = Rout2_em
                        Rout3_em = ef_rout_emitter(beta, IC3, RE3, Rdrive3_base, R3t, R3b)

                        # Rout after Cout at F_TEST
                        Rout_afterC = math.hypot(Rout3_em, Xc_out)

                        # Supply current estimate
                        Is = (
                            Ic1 + IC2 + IC3
                            + divider_current(R1t, R1b)
                            + divider_current(R2t, R2b)
                            + divider_current(R3t, R3b)
                        )

                        Av_min_abs = min(Av_min_abs, abs(Av_total))
                        Rin_min = min(Rin_min, Rin1)
                        Rout_max_afterC = max(Rout_max_afterC, Rout_afterC)
                        Isup_max = max(Isup_max, Is)

                    # Hard constraints
                    if Av_min_abs < AV_MIN:
                        continue
                    if Rin_min < RIN_MIN:
                        continue
                    if Rout_max_afterC > ROUT_MAX:
                        continue
                    if Isup_max > ISUP_MAX:
                        continue

                    designs.append(
                        Design3(
                            RC1=RC1, RE1_DC=RE1_DC, RE1_UNBYP=RE1_UNBYP, RE1_BYP=RE1_BYP,
                            R1t=R1t, R1b=R1b,
                            RE2=RE2, R2t=R2t, R2b=R2b,
                            RE3=RE3, R3t=R3t, R3b=R3b,
                            Av_min_abs=Av_min_abs, Rin_min=Rin_min,
                            Rout_max_afterC=Rout_max_afterC, Isupply_max=Isup_max,
                            Vb1=Vb1, Ve1=Ve1, Vc1=Vc1,
                            Vb2=Vb2, Ve2=Ve2,
                            Vb3=Vb3, Ve3=Ve3
                        )
                    )

    return designs

def print_design(d: Design3, idx: int):
    print(f"\n=== Candidate #{idx} ===")
    print("Stage 1 (CE):")
    print(f"  RC1       = {fmt_ohm(d.RC1)}")
    print(f"  RE1_DC    = {fmt_ohm(d.RE1_DC)}  (total DC emitter)")
    print(f"  RE1_UNBYP = {fmt_ohm(d.RE1_UNBYP)} (sets gain)")
    print(f"  RE1_BYP   = {fmt_ohm(d.RE1_BYP)}  (put bypass cap across this)")
    print(f"  R1t/R1b   = {fmt_ohm(d.R1t)} / {fmt_ohm(d.R1b)}")
    print(f"  DC: Vb1={fmt_v(d.Vb1)}, Ve1={fmt_v(d.Ve1)}, Vc1={fmt_v(d.Vc1)}")

    print("\nStage 2 (EF buffer):")
    print(f"  RE2       = {fmt_ohm(d.RE2)}")
    print(f"  R2t/R2b   = {fmt_ohm(d.R2t)} / {fmt_ohm(d.R2b)}")
    print(f"  DC: Vb2={fmt_v(d.Vb2)}, Ve2={fmt_v(d.Ve2)}")

    print("\nStage 3 (EF output):")
    print(f"  RE3       = {fmt_ohm(d.RE3)}")
    print(f"  R3t/R3b   = {fmt_ohm(d.R3t)} / {fmt_ohm(d.R3b)}")
    print(f"  DC: Vb3={fmt_v(d.Vb3)}, Ve3={fmt_v(d.Ve3)}")

    print("\nWorst-case (beta extremes):")
    print(f"  min |Av|        = {d.Av_min_abs:.1f}")
    print(f"  min Rin         = {fmt_ohm(d.Rin_min)}")
    print(f"  max Rout(afterC)= {fmt_ohm(d.Rout_max_afterC)}  (includes |Xc| of Cout)")
    print(f"  max Isupply     = {fmt_a(d.Isupply_max)}")

def main():
    print("3-BJT Design Explorer — CE + EF buffer + EF output")
    print(f"VCC={VCC}V, RL={fmt_ohm(RL)}, beta=[{BETA_MIN:.0f}..{BETA_MAX:.0f}], series={SERIES}")
    print(f"Rout node: AFTER Cout. Cout={COUT*1e6:.0f} µF @ {F_TEST:.0f} Hz => |Xc|≈{1/(2*math.pi*F_TEST*COUT):.2f} Ω")
    print(f"Constraints: |Av|≥{AV_MIN}, Rin≥{fmt_ohm(RIN_MIN)}, Rout≤{fmt_ohm(ROUT_MAX)}, Isupply≤{fmt_a(ISUP_MAX)}\n")

    ds = explore()
    if not ds:
        print("No candidates found in this search space.")
        print("Try these knobs:")
        print("  - Expand IC3_CANDS upward (helps Rout) but watch Isupply.")
        print("  - Increase IC2_CANDS (buffer becomes stiffer drive for stage3 base).")
        print("  - Allow smaller divider resistors by lowering R_DIV_MIN.")
        print("  - Increase VE3_TARGET slightly (allows larger RE3 for same IC3).")
        print("  - Switch SERIES to E24 for more options.")
        return

    ds.sort(key=score, reverse=True)
    print(f"Found {len(ds)} candidates. Showing top {min(TOP_N, len(ds))}.\n")
    for i, d in enumerate(ds[:TOP_N], 1):
        print_design(d, i)

if __name__ == "__main__":
    main()
