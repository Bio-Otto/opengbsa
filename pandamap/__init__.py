"""
PandaMap: Protein AND ligAnd interaction MAPper

A Python package for visualizing protein-ligand interactions 
with 2D ligand structure representation and minimal external dependencies.
"""

# Copy bundled with OpenGBSA. The standalone package's update check against PyPI
# is removed: this copy is not the installed 'pandamap' distribution.

from .core import SimpleLigandStructure, HybridProtLigMapper

__all__ = ["SimpleLigandStructure", "HybridProtLigMapper"]
__version__ = "4.1.0"
