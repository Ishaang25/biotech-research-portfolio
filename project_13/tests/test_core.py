"""
Tests for Project 13 core module.
"""

import pytest
import numpy as np
import sys
import os

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from core import tm_score, contact_precision, EvalConfig, FailureRecord


class TestTMScore:
    def test_identical_structures(self):
        coords = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], dtype=float)
        score = tm_score(coords, coords.copy())
        assert score > 0.99

    def test_short_protein_minimum_d0(self):
        coords = np.array([[0, 0, 0], [1, 0, 0]], dtype=float)
        score = tm_score(coords, coords.copy())
        assert 0 <= score <= 1

    def test_divergent_structures_low_score(self):
        a = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], dtype=float)
        b = np.array([[100, 100, 100], [101, 100, 100], [100, 101, 100]], dtype=float)
        score = tm_score(a, b)
        assert score < 0.1


class TestContactPrecision:
    def test_perfect_contacts(self):
        L = 20
        native = np.zeros((L, L))
        # Add contacts at positions (0, 10), (1, 11), (2, 12)
        native[0, 10] = 1
        native[10, 0] = 1
        native[1, 11] = 1
        native[11, 1] = 1
        native[2, 12] = 1
        native[12, 2] = 1
        pred = native.copy()
        prec = contact_precision(pred, native, top_l=3)
        assert prec > 0.9

    def test_empty_prediction(self):
        L = 10
        native = np.zeros((L, L))
        pred = np.zeros((L, L))
        prec = contact_precision(pred, native)
        assert prec == 0


class TestEvalConfig:
    def test_to_dict(self):
        cfg = EvalConfig("esm2", "function_prediction", "ProteinGym", 0.40)
        d = cfg.to_dict()
        assert d["model_name"] == "esm2"
        assert d["ood_identity_cutoff"] == 0.40
