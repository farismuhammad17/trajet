# Copyright (c) 2026 Faris Muhammad
# SPDX-License-Identifier: MIT

"""
The fastest LAMMPS dump reader: a C core with an MDAnalysis-style API, exact to the bit.

    import trajet

    u = trajet.Universe("run.lammpstrj")
    xyz = u.trajectory.timeseries()     # (frames, atoms, 3) float64, sorted by atom id

Documentation: https://trajet.farismuhd.dev
"""

from trajet._lib import TrajetError
from trajet.universe import AtomGroup, DataReader, DumpReader, Timestep, TopologyGroup, Universe

__all__ = ["Universe", "AtomGroup", "DumpReader", "DataReader", "Timestep", "TopologyGroup",
           "TrajetError"]

# The rest repeats pyproject.toml and CITATION.cff; only the version is read from here
__version__ = "1.4.0"
__title__ = "trajet"
__description__ = ("The fastest LAMMPS dump reader: a C core with an MDAnalysis-style API, "
                   "exact to the bit")
__author__ = "Faris Muhammad"
__license__ = "MIT"
__copyright__ = "Copyright (c) 2026 Faris Muhammad"
__url__ = "https://trajet.farismuhd.dev"
__source__ = "https://github.com/farismuhammad17/trajet"
__issues__ = "https://github.com/farismuhammad17/trajet/issues"
__doi__ = "10.5281/zenodo.25157403"
