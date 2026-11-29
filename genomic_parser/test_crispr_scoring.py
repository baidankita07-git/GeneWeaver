
"""Unit tests for GeneWeaver CRISPR scoring modules."""

import pytest

from crispr_scoring.sequence_matcher import match_guide_to_target
from crispr_scoring.mismatch_detector import detect_mismatches
from crispr_scoring.position_scorer import score_mismatches
from crispr_scoring.pam_scorer import calculate_pam_aware_score
from crispr_scoring.off_target_ranker import rank_off_target_sites


# --------------------------------------------------
# Guide and target matching tests
# --------------------------------------------------

def test_exact_guide_target_match():
    result = match_guide_to_target("AUGC", "ATGC")

    assert result["is_exact_match"] is True
    assert result["mismatch_count"] == 0 if "mismatch_count" in result else True
    assert result["match_count"] == 4


def test_guide_target_mismatch():
    result = match_guide_to_target("AUGC", "ATGT")

    assert result["is_exact_match"] is False
    assert result["mismatch_count"] == 1


def test_guide_target_invalid_input():
    with pytest.raises(ValueError):
        match_guide_to_target("AUGX", "ATGC")


# --------------------------------------------------
# Mismatch detection tests
# --------------------------------------------------

def test_detect_mismatches():
    result = detect_mismatches("AUGC", "ATGT")

    assert result["mismatch_count"] == 1
    assert result["matching_count"] == 3
    assert result["mismatch_positions"][0]["position"] == 3


def test_perfect_sequence_match():
    result = detect_mismatches("AUGC", "ATGC")

    assert result["is_perfect_match"] is True
    assert result["mismatch_count"] == 0


# --------------------------------------------------
# Position-based scoring tests
# --------------------------------------------------

def test_position_based_scoring():
    mismatches = [
        {"position": 2},
        {"position": 15},
    ]

    result = score_mismatches(mismatches, guide_length=20)

    assert result["mismatch_count"] == 2
    assert result["total_penalty"] == 3.0


def test_invalid_mismatch_position():
    with pytest.raises(ValueError):
        score_mismatches(
            [{"position": 20}],
            guide_length=20
        )


# --------------------------------------------------
# PAM-aware scoring tests
# --------------------------------------------------

def test_valid_pam_score():
    result = calculate_pam_aware_score(
        mismatch_score=4.0,
        pam_sequence="AGG"
    )

    assert result["pam_valid"] is True
    assert result["total_score"] == 4.0


def test_invalid_pam_penalty():
    result = calculate_pam_aware_score(
        mismatch_score=4.0,
        pam_sequence="ATA"
    )

    assert result["pam_valid"] is False
    assert result["total_score"] == 104.0


# --------------------------------------------------
# Off-target ranking tests
# --------------------------------------------------

def test_off_target_ranking():
    candidates = [
        {"site_id": "SITE_01", "total_score": 8.0},
        {"site_id": "SITE_02", "total_score": 2.0},
        {"site_id": "SITE_03", "total_score": 5.0},
    ]

    result = rank_off_target_sites(candidates)

    assert [item["site_id"] for item in result] == [
        "SITE_02",
        "SITE_03",
        "SITE_01",
    ]

    assert [item["rank"] for item in result] == [1, 2, 3]


def test_duplicate_off_target_ids():
    candidates = [
        {"site_id": "SITE_01", "total_score": 3.0},
        {"site_id": "SITE_01", "total_score": 5.0},
    ]

    with pytest.raises(ValueError):
        rank_off_target_sites(candidates)
