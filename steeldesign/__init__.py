"""steeldesign: AISC 360-22 / ASCE 7-22 steel member and connection design.

Modules
    beam         continuous beams (FE analysis, flexure, shear, deflection, web local effects)
    column       columns and beam-columns (Chapters E, F, H; Appendix 8 B1)
    tension      tension members (Chapter D)
    members      member strength for every AISC shape family
    connections  bolts, welds, bolt/weld groups (IC method), shear tab, base plate, bearing plate
"""
from .version import __version__  # noqa: F401
from .common import DesignError  # noqa: F401
