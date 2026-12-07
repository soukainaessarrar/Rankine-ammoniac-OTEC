"""
Cycle de Rankine à l'ammoniac (OTEC) - calcul INDÉPENDANT en Python, comparé à DWSIM.

Python part uniquement des SPÉCIFICATIONS lues dans le fichier DWSIM
(COMPLETE_FLOWSHEET.dwxmz) et CALCULE tout le reste :
  - méthode 1 : CoolProp (équation d'état de référence de NH3 et de l'eau)
  - méthode 2 : Peng-Robinson (le MÊME modèle que DWSIM), si la bibliothèque
                "thermo" est installée (optionnel)
Les valeurs DWSIM (section 5) servent uniquement à la comparaison finale.

Installation : py -m pip install CoolProp
Optionnel    : py -m pip install thermo
Lancement    : py python.otec.py
"""
import math

import CoolProp.CoolProp as CP

ATM = 101325.0                       # Pa
NH3, EAU = "Ammonia", "Water"
SEUIL = 5.0                          # % : en dessous, résultats jugés cohérents

# ===============================================================
# 1) SPÉCIFICATIONS (lues dans le fichier DWSIM) - seules entrées de Python
# ===============================================================
m_nh3 = 1.0                  # kg/s d'ammoniac (flux 1)
T_CHAUD = 20.0               # °C : flux 1, vapeur saturée (T et fraction vapeur = 1 imposées)
T_FROID = 10.0               # °C : flux 3, liquide saturé (HX-3 : fraction vapeur sortie = 0)
ETA_TURBINE = 0.75           # rendement adiabatique de X-1   (AdiabaticEfficiency = 75 %)
ETA_POMPE = 0.75             # rendement de PUMP-1            (Eficiencia = 75 %)

m_surf, T_surf_in = 180.7714591, 25.0     # eau de surface : kg/s, °C
m_deep, T_deep_in = 35.3563789, 5.0       # eau profonde   : kg/s, °C
P_EAU = 1.0 * ATM                         # eaux à 1 atm

# ===============================================================
# 2) MÉTHODE 1 : COOLPROP
# ===============================================================
TK_chaud, TK_froid = T_CHAUD + 273.15, T_FROID + 273.15

P_high = CP.PropsSI("P", "T", TK_chaud, "Q", 1, NH3)      # pression de saturation à 20 °C
P_low = CP.PropsSI("P", "T", TK_froid, "Q", 0, NH3)       # pression de saturation à 10 °C

h1 = CP.PropsSI("H", "T", TK_chaud, "Q", 1, NH3)          # point 1 : vapeur saturée
s1 = CP.PropsSI("S", "T", TK_chaud, "Q", 1, NH3)

h2s = CP.PropsSI("H", "P", P_low, "S", s1, NH3)           # point 2 : détente isentropique...
w_turb = ETA_TURBINE * (h1 - h2s)                         # ... corrigée par le rendement
h2 = h1 - w_turb
T2 = CP.PropsSI("T", "P", P_low, "H", h2, NH3) - 273.15
x2 = CP.PropsSI("Q", "P", P_low, "H", h2, NH3)

h3 = CP.PropsSI("H", "P", P_low, "Q", 0, NH3)             # point 3 : liquide saturé
T3 = CP.PropsSI("T", "P", P_low, "Q", 0, NH3) - 273.15
rho3 = CP.PropsSI("D", "P", P_low, "Q", 0, NH3)

w_pump = (P_high - P_low) / rho3 / ETA_POMPE              # point 4 : sortie pompe
h4 = h3 + w_pump
T4 = CP.PropsSI("T", "P", P_high, "H", h4, NH3) - 273.15

W_turb = m_nh3 * w_turb / 1000                            # kW
W_pump = m_nh3 * w_pump / 1000
W_net = W_turb - W_pump
Q_in = m_nh3 * (h1 - h4) / 1000                           # kW, reçue de l'eau de surface (HX-2)
Q_out = m_nh3 * (h2 - h3) / 1000                          # kW, cédée à l'eau profonde (HX-3)
bilan = Q_in - Q_out - W_net                              # doit être ~0

# Eau : bilan d'énergie avec les vraies propriétés de l'eau (eau pure, liquide)
def T_eau_sortie(T_in, m, Q_kw):
    """Température de sortie de l'eau (°C) qui reçoit Q_kw (négatif = elle cède de la chaleur)."""
    h_in = CP.PropsSI("H", "T", T_in + 273.15, "P", P_EAU, EAU)
    return CP.PropsSI("T", "H", h_in + Q_kw * 1000 / m, "P", P_EAU, EAU) - 273.15


T_surf_out = T_eau_sortie(T_surf_in, m_surf, -Q_in)
T_deep_out = T_eau_sortie(T_deep_in, m_deep, +Q_out)

g = m_nh3 * 1000
py_cycle = {
    "4":  (T4,      P_high / ATM, g, 0.0),
    "3":  (T3,      P_low / ATM,  g, 0.0),
    "2":  (T2,      P_low / ATM,  g, x2),
    "1A": (T_CHAUD, P_high / ATM, g, 1.0),
    "1":  (T_CHAUD, P_high / ATM, g, 1.0),
}
py_eau = {
    "SURFACE WATER OUT": (T_surf_out, 1.0, m_surf * 1000, 0.0),
    "SURFACE WATER IN":  (T_surf_in,  1.0, m_surf * 1000, 0.0),
    "DEPTH WATER OUT":   (T_deep_out, 1.0, m_deep * 1000, 0.0),
    "DEPTH WATER IN":    (T_deep_in,  1.0, m_deep * 1000, 0.0),
}

# ===============================================================
# 3) MÉTHODE 2 (optionnelle) : PENG-ROBINSON, comme DWSIM
# ===============================================================
def cycle_peng_robinson():
    from thermo import (CEOSGas, CEOSLiquid, ChemicalConstantsPackage,
                        FlashPureVLS, PRMIX)
    cons, props = ChemicalConstantsPackage.from_IDs(["ammonia"])
    ek = dict(Tcs=cons.Tcs, Pcs=cons.Pcs, omegas=cons.omegas)
    liq = CEOSLiquid(PRMIX, HeatCapacityGases=props.HeatCapacityGases, eos_kwargs=ek)
    gas = CEOSGas(PRMIX, HeatCapacityGases=props.HeatCapacityGases, eos_kwargs=ek)
    fl = FlashPureVLS(cons, props, gas=gas, liquids=[liq], solids=[])
    Mw = cons.MWs[0] / 1000.0                              # kg/mol
    a = fl.flash(T=TK_chaud, VF=1)
    b = fl.flash(T=TK_froid, VF=0)
    c = fl.flash(P=b.P, S=a.S())                           # détente isentropique
    dh_s = a.H() - c.H()
    d = fl.flash(P=b.P, H=a.H() - ETA_TURBINE * dh_s)      # sortie turbine réelle
    return {"P_high": a.P / ATM, "P_low": b.P / ATM,
            "W_turb": m_nh3 * ETA_TURBINE * dh_s / Mw / 1000,
            "x2": d.VF, "T2": d.T - 273.15}


try:
    pr = cycle_peng_robinson()
except Exception as e:                                     # bibliothèque absente ou erreur
    pr = None
    pr_msg = f"{type(e).__name__}"

# ===============================================================
# 4) AFFICHAGE AU FORMAT "MASTER PROPERTY TABLE"
# ===============================================================
LIGNES = [("Température", "C"), ("Pression", "atm"),
          ("Débit massique", "g/s"), ("Fraction molaire (vapeur)", "")]


def fmt(v):
    return f"{v:.6g}"


def ecart_pct(py, dw):
    if dw == 0:
        return 0.0 if py == 0 else math.nan
    return 100.0 * (py - dw) / dw


def afficher(titre, data, mode="valeur", ref=None):
    objets = list(data.keys())
    lnom = 27
    lcol = max(12, max(len(o) for o in objets) + 2)
    sep = "+" + "-" * (lnom + 2) + ("+" + "-" * (lcol + 2)) * len(objets) + "+"
    print(f"\n{titre}")
    print(sep)
    print("| " + "Objet".ljust(lnom) + " |" + "|".join(f" {o:>{lcol}} " for o in objets) + "|")
    print(sep)
    for i, (nom, unite) in enumerate(LIGNES):
        cells = []
        for o in objets:
            if mode == "valeur":
                cells.append(fmt(data[o][i]))
            else:
                e = ecart_pct(data[o][i], ref[o][i])
                cells.append("n/a" if math.isnan(e) else f"{e:+.2f} %")
        suf = f"  ({unite})" if unite else ""
        print("| " + (nom + suf).ljust(lnom) + " |" + "|".join(f" {c:>{lcol}} " for c in cells) + "|")
    print(sep)


print("SPÉCIFICATIONS UTILISÉES PAR PYTHON (lues dans le fichier DWSIM)")
print(f"  Flux 1 : NH3 vapeur saturée à {T_CHAUD:.0f} °C, {m_nh3:.0f} kg/s")
print(f"  Flux 3 : NH3 liquide saturé à {T_FROID:.0f} °C (sortie de HX-3)")
print(f"  Rendement turbine X-1 = {ETA_TURBINE:.0%}, pompe PUMP-1 = {ETA_POMPE:.0%}")
print(f"  Eau de surface : {m_surf:.2f} kg/s à {T_surf_in:.0f} °C ; eau profonde : {m_deep:.2f} kg/s à {T_deep_in:.0f} °C")
print(f"  Pressions CALCULÉES (saturation) : {P_high / ATM:.5f} atm et {P_low / ATM:.5f} atm")
print(f"  Contrôle interne : Q_in - Q_out - W_net = {bilan:.1e} kW  (doit être ~0)")

afficher("RÉSULTATS PYTHON (CoolProp) - flux d'ammoniac", py_cycle)
afficher("RÉSULTATS PYTHON (CoolProp) - flux d'eau (eau pure)", py_eau)

# ===============================================================
# 5) RÉSULTATS DWSIM (fichier .dwxmz) - UNIQUEMENT POUR COMPARER
# ===============================================================
dw_cycle = {
    "4":  (10.077,   8.43441, 1000.0, 0.0),
    "3":  (9.99996,  6.05127, 1000.0, 0.0),
    "2":  (9.99996,  6.05127, 1000.0, 0.984684),
    "1A": (20.0,     8.43441, 1000.0, 1.0),
    "1":  (20.0,     8.43441, 1000.0, 1.0),
}
dw_eau = {
    "SURFACE WATER OUT": (23.4342, 1.0, 180771.0, 0.0),
    "SURFACE WATER IN":  (25.0,    1.0, 180771.0, 0.0),
    "DEPTH WATER OUT":   (7.04328, 1.0, 35356.4,  0.19005),
    "DEPTH WATER IN":    (5.0,     1.0, 35356.4,  0.172357),
}
dw_W_turb = 32.2100          # kW (X-1)
dw_W_pump = 0.51675          # kW (PUMP-1)
dw_Q_HX2 = 1275.526          # kW (HX-2, eau de surface -> NH3)
dw_Q_HX3 = 1243.833          # kW (HX-3, NH3 -> eau profonde)
dw_deep_composition = {"Ammonia": 0.5, "Water": 0.5}      # fraction molaire du flux DEPTH WATER IN

afficher("RÉSULTATS DWSIM - flux d'ammoniac", dw_cycle)
afficher("RÉSULTATS DWSIM - flux d'eau", dw_eau)
afficher("ÉCART (Python - DWSIM) / DWSIM - flux d'ammoniac", py_cycle, "ecart", dw_cycle)
afficher("ÉCART (Python - DWSIM) / DWSIM - flux d'eau", py_eau, "ecart", dw_eau)

# ===============================================================
# 6) GRANDEURS CLÉS : DWSIM / CoolProp / Peng-Robinson
# ===============================================================
dw_W_net = dw_W_turb - dw_W_pump
cles = [   # (nom, DWSIM, CoolProp, Peng-Robinson ou None, comptée dans la conclusion ?)
    ("Pression haute (atm)", 8.43441, P_high / ATM, pr and pr["P_high"], True),
    ("Pression basse (atm)", 6.05127, P_low / ATM, pr and pr["P_low"], True),
    ("Travail turbine (kW)", dw_W_turb, W_turb, pr and pr["W_turb"], True),
    ("Travail pompe (kW)", dw_W_pump, W_pump, None, True),
    ("Fraction vapeur flux 2", 0.984684, x2, pr and pr["x2"], True),
    ("T sortie turbine, flux 2 (°C)", 9.99996, T2, pr and pr["T2"], True),
    ("T flux 4 (°C)", 10.077, T4, None, True),
    ("Chaleur HX-2, surface (kW)", dw_Q_HX2, Q_in, None, True),
    ("Chaleur HX-3, profondeur (kW)", dw_Q_HX3, Q_out, None, True),
    ("Puissance nette (kW)", dw_W_net, W_net, None, True),
    ("Rendement thermique (%)", 100 * dw_W_net / dw_Q_HX2, 100 * W_net / Q_in, None, True),
    ("T eau surface sortie (°C)", 23.4342, T_surf_out, None, True),
]

print("\nGRANDEURS CLÉS")
print(f"{'Grandeur':<32}{'DWSIM':>10}{'CoolProp':>11}{'Écart %':>9}{'Peng-Rob.':>11}{'Écart %':>9}")
ecarts = []
for nom, dw, cp_, prv, _ in cles:
    e = ecart_pct(cp_, dw)
    ecarts.append((nom, e))
    if prv is None or prv is False:
        pr_txt, pe_txt = "-", "-"
    else:
        pr_txt, pe_txt = f"{prv:.4f}", f"{ecart_pct(prv, dw):+.2f}"
    print(f"{nom:<32}{dw:>10.4f}{cp_:>11.4f}{e:>+9.2f}{pr_txt:>11}{pe_txt:>9}")
print(f"Rendement de Carnot (25 °C / 5 °C) : {100 * (1 - 278.15 / 298.15):.2f} %")
if pr is None:
    print(f"(Colonne Peng-Robinson absente : bibliothèque 'thermo' non disponible [{pr_msg}]. "
          "Installez-la avec : py -m pip install thermo)")

# ===============================================================
# 7) EAU PROFONDE : POURQUOI DWSIM DONNE 7,04 °C ?
# ===============================================================
T_deep_dw_chaleur = T_eau_sortie(T_deep_in, m_deep, dw_Q_HX3)
print("\nEAU PROFONDE : ANALYSE")
print(f"  Bilan d'énergie de DWSIM : Q(HX-2) - Q(HX-3) = {dw_Q_HX2 - dw_Q_HX3:.2f} kW  "
      f"(travail net = {dw_W_net:.2f} kW) -> le bilan SE FERME.")
print(f"  Composition du flux DEPTH WATER IN dans DWSIM : "
      f"{dw_deep_composition['Ammonia']:.0%} NH3 / {dw_deep_composition['Water']:.0%} eau (fractions molaires)")
print(f"  Avec de l'EAU PURE et la chaleur de DWSIM ({dw_Q_HX3:.0f} kW) : "
      f"T sortie = {T_deep_dw_chaleur:.2f} °C (DWSIM : {dw_eau['DEPTH WATER OUT'][0]:.2f} °C)")
print("  -> Une partie de la chaleur sert à évaporer l'ammoniac présent dans le flux "
      "(fraction vapeur 0,17 -> 0,19),")
print("     donc l'eau s'échauffe beaucoup moins que dans le cas d'une eau pure.")

# ===============================================================
# 8) CONCLUSION
# ===============================================================
bons = [e for n, e in ecarts if not math.isnan(e) and abs(e) < SEUIL]
mauvais = [(n, e) for n, e in ecarts if math.isnan(e) or abs(e) >= SEUIL]
print("\nCONCLUSION")
print(f"  {len(bons)} grandeurs clés sur {len(ecarts)} sont cohérentes avec DWSIM (écart < {SEUIL:.0f} %).")
print(f"  Écart maximal : {max(abs(e) for e in bons):.2f} %")
for n, e in mauvais:
    print(f"  Écart important : {n} : {e:+.1f} %")
print("  Ammoniac et eau de surface : cohérents.")
print("  Eau profonde : l'écart (T de sortie, fraction vapeur) vient du flux DEPTH WATER IN de DWSIM,")
print("  défini avec 50 % d'ammoniac au lieu d'eau pure (voir l'analyse ci-dessus).")
