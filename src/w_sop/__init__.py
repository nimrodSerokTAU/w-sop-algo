"""Weighted sum-of-pairs (wSoP) scores of multiple sequence alignments."""
from w_sop.evo_model import EvoModel
from w_sop.sop.efficient import SPScore
from w_sop.sop.intergroup import IntergroupSPScore
from w_sop.sop.naive import NaiveSPScore
from w_sop.sop.ranwez import OrigSPScore

__all__ = ['EvoModel', 'IntergroupSPScore', 'NaiveSPScore', 'OrigSPScore', 'SPScore']
