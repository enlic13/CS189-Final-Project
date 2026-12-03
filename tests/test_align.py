import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "src"))

import random
from align import needleman_wunsch, smith_waterman
from synth import CONDITIONS, make_pair
from metrics import evaluate, gap_stats
from metrics import pairs_from_gapped
import numpy as np


def test_nw_identical():
    s, p = needleman_wunsch("ACGTACGT", "ACGTACGT", 1, -1, -2)
    assert s == 8 and p == [(i, i) for i in range(8)]


def test_nw_textbook_example():
    # GATTACA vs GCATGCU, +1/-1/-1 -> optimal score 0
    s, _ = needleman_wunsch("GATTACA", "GCATGCU", 1, -1, -1)
    assert s == 0


def test_nw_single_deletion():
    s, p = needleman_wunsch("ACGT", "AGT", 1, -1, -2)
    assert s == 1 and p == [(0, 0), (2, 1), (3, 2)]


def test_sw_finds_shared_core():
    core = "ACGTACGTAC"
    a = "TTTTT" + core + "GGGGG"
    b = "CCCCC" + core + "AAAAA"
    s, p = smith_waterman(a, b, 1, -1, -2)
    assert s == 10 and p == [(5 + k, 5 + k) for k in range(10)]


def test_sw_no_similarity():
    assert smith_waterman("AAAA", "CCCC") == (0, [])


def test_synth_truth_is_valid():
    rng = np.random.default_rng(0)
    for cond in CONDITIONS:
        a, b, truth = make_pair(cond, rng, core_len=80, flank_len=20)
        assert all(0 <= i < len(a) and 0 <= j < len(b) for i, j in truth)
        t = sorted(truth)
        assert all(t[k][0] < t[k+1][0] and t[k][1] < t[k+1][1] for k in range(len(t)-1))


def test_control_is_perfect():
    rng = np.random.default_rng(1)
    a, b, truth = make_pair("control", rng, core_len=60)
    s, p = needleman_wunsch(a, b)
    assert evaluate(set(p), truth, len(a), len(b), s)["f1"] == 1.0


def test_gap_stats():
    n_gaps, mean_len = gap_stats([(0, 0), (3, 1), (4, 2)])
    assert n_gaps == 1 and mean_len == 2.0


def test_pairs_from_gapped():
    assert pairs_from_gapped("AC-GT", "ACAG-") == {(0, 0), (1, 1), (2, 3)}


def test_read_stockholm_interleaved(tmp_path):
    from prepare_rfam_pairs import read_stockholm, identity
    f = tmp_path / "x.sto"
    f.write_text("# STOCKHOLM 1.0\n#=GF ID test\ns1 AC.G\ns2 AC-N\ns3 ACGU\n\n"
                 "s1 TT\ns2 TT\ns3 TT\n#=GC SS_cons ....\n//\n")
    seqs = read_stockholm(f)
    assert seqs == {"s1": "AC-GTT", "s3": "ACGUTT"}
    assert "s2" not in seqs                      # ambiguous N dropped
    assert identity("AC-GTT", "ACGUTT") == (4 / 5, 5)