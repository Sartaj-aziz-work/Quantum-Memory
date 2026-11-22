"""Physical constants and literature parameters, each with its source.

Units are SI unless the name says otherwise. Keep every number traceable:
add the paper next to any value you add here.
"""

MU0 = 1.25663706212e-6  # vacuum permeability, T m / A
H_PLANCK = 6.62607015e-34  # J s
E_CHARGE = 1.602176634e-19  # C

# --- Spin sensors -----------------------------------------------------------
# hBN boron vacancy (V_B-)
VB_D = 3.48e9  # zero-field splitting, Hz (Vaidya et al., Adv. Phys. X 2023)
VB_GAMMA = 28.0e9  # gyromagnetic ratio, Hz / T (28 kHz/uT; Vaidya 2023)
VB_DD_DT = -623e3  # dD/dT, Hz / K (Vaidya 2023)
VB_SENS_RANGE = (2.55e-6, 85.1e-6)  # reported magnetic sensitivities, T / sqrt(Hz) (Vaidya 2023)
VB_PIXEL_NOISE_HEALEY = 100e-6  # ~T per 220x220 nm^2 pixel after hours (Healey et al., Nat. Phys. 2023)
VB_PL_PEAK = 850e-9  # emission peak, m (Gottscholl et al., Nat. Mater. 2020)

# Diamond NV centre
NV_D = 2.87e9  # Hz
NV_GAMMA = 28.0e9  # Hz / T
NV_STANDOFF_WIDEFIELD = 50e-9  # typical minimum stand-off, m (Ku et al., Nature 2020)

# --- Cambridge hBN memristor (Song et al., Adv. Electron. Mater. 2024, Fig. 1) --
HBN_VTH_MEAN = 0.96  # V
HBN_VTH_STD = 0.16  # V
HBN_VHOLD_MEAN = 0.20  # V
HBN_VHOLD_STD = 0.12  # V
HBN_OU_THETA = 0.55  # Ornstein-Uhlenbeck mean reversion per cycle
HBN_OU_MU = 1.04  # V
HBN_OU_SIGMA = 0.22  # V

# --- Qubit-control requirements ---------------------------------------------
QD_BIAS_RANGE = 1.0  # V, +/- range needed per gate (Mouny et al., IEEE TED 2023)
QD_BIAS_RESOLUTION = 100e-6  # V (Mouny 2023)
CHARGE_NOISE_RANGE_EV = (0.1e-6, 10e-6)  # intrinsic charge noise at 1 Hz, eV/sqrt(Hz) (Burkard et al., RMP 2023)
