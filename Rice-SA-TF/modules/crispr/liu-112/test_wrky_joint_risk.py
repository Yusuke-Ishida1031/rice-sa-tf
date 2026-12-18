"""Check joint-risk selection independently of real scan inputs."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

from optimize_wrky_joint_risk import joint_metrics, rank  # noqa: E402


def test_shared_boundary_counts_distinct_guides():
    first = [("Chr4", 20, "geneA"), ("Chr4", 20, "geneA")]
    second = [("Chr4", 20, "geneA"), ("Chr4", 21, "geneA")]
    assert joint_metrics({"A": first})["shared_sites"] == 0
    assert joint_metrics({"A": first, "B": second}) == {
        "shared_sites": 1, "shared_genes": 1, "site_ids": "Chr4:20",
    }
    assert joint_metrics({"A": first, "B": second[1:]}) == {
        "shared_sites": 0, "shared_genes": 1, "site_ids": "",
    }


def test_selection_never_promotes_a_failed_joint_gate():
    base = dict(variant="old", shared_sites=1, shared_genes=1, matched_starts=4,
                residual_max_cfd=0.3, partner_hits=0, residual_cfd_sum=0.5,
                min_rs2=0.6, changes=0)
    assert rank([base]) is None
    valid = dict(base, variant="new", shared_sites=0, shared_genes=0, matched_starts=2)
    assert rank([base, valid]) is valid
