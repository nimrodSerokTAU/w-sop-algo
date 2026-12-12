"""Shared fixtures: one set of scorers per scoring model in helpers.MODELS."""
from typing import NamedTuple

import pytest

from helpers import MODELS
from src.w_sop.evo_model import EvoModel
from src.w_sop.sop.efficient import SPScore
from src.w_sop.sop.naive import NaiveSPScore
from src.w_sop.sop.ranwez import OrigSPScore


class Scorers(NamedTuple):
    orig: OrigSPScore
    efficient: SPScore
    go_cost: float
    ge_cost: float
    naive: NaiveSPScore


@pytest.fixture(params=MODELS, ids=[m[0] for m in MODELS])
def model(request) -> Scorers:
    matrix_file_name, go_cost, ge_cost = request.param
    evo_model = EvoModel(go_cost, ge_cost, matrix_file_name)
    return Scorers(OrigSPScore(evo_model), SPScore(evo_model), go_cost, ge_cost, NaiveSPScore(evo_model))
