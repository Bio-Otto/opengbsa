"""
PandaMap: Protein AND ligAnd interaction MAPper

A Python package for visualizing protein-ligand interactions 
with 2D ligand structure representation and minimal external dependencies.
"""

# A modified copy of PandaMap by Pritam Kumar Panda, bundled with OpenGBSA under the
# MIT licence in LICENSE next to this file (https://github.com/pritampanda15/PandaMap;
# Panda PK, bioRxiv 2026, doi:10.64898/2026.08.06.743421). It lives inside the mmgbsa
# package so that it cannot clash with the standalone 'pandamap' distribution. The
# standalone package's update check against PyPI is removed.

from .core import SimpleLigandStructure, HybridProtLigMapper

__all__ = ["SimpleLigandStructure", "HybridProtLigMapper"]
__version__ = "4.1.0"
