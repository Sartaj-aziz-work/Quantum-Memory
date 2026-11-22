"""qmem: filament and domain memories for qubit control.

Subpackages
-----------
devices   stochastic filament (memristor) and multi-grain domain (FeFET) models
fields    forward models: magnetic field from currents (Biot-Savart)
sensors   spin-sensor parameters and ODMR sensitivity / SNR
inverse   parametric localisation of a filament from a field map
qubit     random telegraph noise, dephasing and the charge-noise budget
"""

from . import constants

__version__ = "0.1.0"
__all__ = ["__version__", "constants"]
