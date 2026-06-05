# Week 3 – Fold-Change Detection  

**Course:** Physics of Molecular Diseases  
**Subunit:** Fold-change detection and cancer  
**Question 5:** Implement the 3 fold-change detecting networks from Shoval et al. and investigate under which conditions the output is no longer a fold change detector

---

## Overview

This script implements the **three fold-change detecting (FCD) networks**
from Fig. 4 of Shoval et al. (PNAS 2010) and investigates **when the output
is no longer a fold-change detector** (part a).

The FCD property: two step inputs with the **same fold-change** but
**different absolute levels** must produce **identical** output dynamics
y(t) — same amplitude, same timing, same full shape.

---

## The Three FCD Networks (Fig. 4)

| Network | Equations | Mechanism |
|---------|-----------|-----------|
| **A. IFFL** | `dx = u - x` ; `dy = u/x - y` | Incoherent feed-forward loop |
| **B. Nonlinear feedback** | `dx = x(y - y0)` ; `dy = u/x - y` | Nonlinear integral feedback |
| **C. Log input + linear fb** | `dx = y - y0` ; `dy = log(u) - x - y` | Log-transformed input + linear feedback |

All three satisfy the homogeneity conditions (Eqs. 5-6 of the paper):

```
f(p*x, y, p*u) = p * f(x, y, u)      (Eq. 5)
g(p*x, y, p*u) =     g(x, y, u)      (Eq. 6)
```

which (together with stability and exact adaptation) are sufficient for FCD.

---

## When Is FCD Lost? (Part a)

The script demonstrates **two distinct failure modes**, plus one corrected
misconception:

### 1. Topology violates the homogeneity condition (Eq. 6) → NO FCD

| Variant | Equations | Why FCD fails |
|---------|-----------|---------------|
| **Sniffer** | `dx = u - x` ; `dy = u - x*y` | x speeds y-degradation instead of repressing production; Eq. 6 violated |
| **Linear integral feedback** | `dx = y - y0` ; `dy = u - x - y` | Linear system → amplitude grows with absolute input (Fig. 1C) |

Both adapt exactly, but their response amplitude depends on absolute input
level → the curves for different backgrounds do not overlap.

### 2. FCD holds only over a FINITE input range → controller floor

Plain network B keeps FCD even at very low input, because at steady state
`x* = u` exactly, so the ratio `u/x` stays fold-invariant no matter how
small u is. FCD only breaks when the controller `x` has a **basal floor**
and can no longer track the input downward:

```
X_FLOOR = 0.5
dx = x*(y - y0)
if x <= X_FLOOR and dx < 0:   # x cannot drop below the floor
    dx = 0.0
```

When `u` falls below the floor, `x` is stuck, `u/x` is no longer
fold-invariant, and FCD collapses. This reproduces the paper's statement
that FCD is *"useful only in a finite range of input stimuli"* and holds
*"only when input u and controller x are far enough from 0"*.

### Corrected misconceptions (worth noting for the presentation)

- **Low input alone does NOT break plain B.** `x* = u` keeps the ratio
  fold-invariant. B's FCD is very robust.
- **Pure sensor saturation does NOT break FCD.** A saturating readout
  `g(u/x)` still depends only on the ratio `u/x`, so Eq. 6 still holds.
  FCD breaks only when the *dependence on the ratio itself* is destroyed
  (topology change) or when the *controller cannot track* (floor / range).

---

## Test Protocol

For each network:

1. Equilibrate at a background input `u_lo` (system adapted, y = y0).
2. Apply a step to `u_hi = fold * u_lo` (default fold = 2).
3. Record the output y(t).
4. Repeat for several `u_lo` with the **same fold**.
5. FCD holds if all curves overlap → measured by the relative spread of
   peak amplitudes: `spread = (max_peak - min_peak) / mean_peak`.

```
spread ~ 0      => FCD holds
spread >> 0     => FCD lost
```

---

## Script Structure

```
week3_fold_change_detection.py
│
├── RHS DEFINITIONS
│     rhs_IFFL, rhs_nonlin_fb, rhs_log_fb           (the 3 FCD networks)
│     rhs_sniffer, rhs_linear_fb                    (topology -> NO FCD)
│     rhs_nonlin_fb_floor                           (B + controller floor)
│
├── HELPERS
│     step_input()   — time-dependent input
│     init_state()   — pre-step adapted steady state
│     response()     — equilibrate, step, return y(t)
│
├── MAIN TEST (6 panels)
│     A, B, C        — overlapping curves (FCD)
│     Sniffer, Lin.fb — separated curves (no FCD)
│     B + floor      — FCD holds above floor, breaks below it
│
└── QUANTITATIVE FCD CHECK
      Prints peak-amplitude spread + verdict for each network
```

---

## Expected Output

| Network | Spread | Verdict |
|---------|--------|---------|
| A: IFFL | 0.000 | FCD ✓ |
| B: Nonlinear feedback | 0.000 | FCD ✓ |
| C: Log input + linear fb | 0.000 | FCD ✓ |
| Sniffer | ~0.19 | no FCD ✗ (Eq. 6 violated) |
| Linear integral feedback | ~0.89 | no FCD ✗ (Eq. 6 violated) |
| B + controller floor | ~0.53 | FCD lost at low input |

In the floored-B panel, curves for `u` above the floor (0.5→1, 2→4)
overlap, while the curve below the floor (0.2→0.4) loses both its pulse
shape and FCD entirely.

---

## Requirements

```
numpy
matplotlib
scipy
```

---

## Connection to the Broader Week 3 Analysis

| Concept | Link |
|---------|------|
| Fold-change detection (Goentoro 2009, WNT pathway) | The defining FCD property tested here |
| Weber's law | FCD entails Weber's law (amplitude ∝ relative change) |
| Exact adaptation | FCD entails exact adaptation, but neither (nor both) is sufficient for FCD |
| Incoherent feed-forward loop | Network A; the I1-FFL also appears in the Ma et al. adaptation analysis |
| Integral negative feedback | Networks B and C; relates to the feedback algebra of earlier questions |
| Bacterial chemotaxis | The Tu et al. model is an FCD network of the same class (Eqs. 15-16) |
| Cancer (WNT pathway) | Mutations that disrupt FCD in β-catenin signalling link to colon cancer / hepatocarcinoma |

The take-home: FCD lets a cell respond to *relative* input changes and
cancel out absolute variation (e.g. cell-to-cell protein-concentration
noise). This requires a specific homogeneity structure (Eq. 6); breaking
that structure, or pushing the controller outside its working range,
abolishes FCD — a possible route by which signalling mutations contribute
to disease.

---

## Context

- Prof. Ala Trusina, Lecture slides from the course *Physics of Molecular Diseases* (Niels Bohr Institute, 2020). The broader week covers:
- Receptor desensitization (GPCR, insulin signalling, WNT pathway)
- Adaptation and fold-change detection (Weber's law)
- Feedback algebra and conditions for perfect adaptation
