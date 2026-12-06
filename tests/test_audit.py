import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location("audit_score", Path(__file__).parent.parent / "scripts" / "audit_score.py")
score = importlib.util.module_from_spec(spec)
spec.loader.exec_module(score)


def test_verdicts_and_labels():
    assert score.verdict("Y") is True and score.verdict("no") is False and score.verdict("?") is None
    assert score.labels("AK; cSCC") == {"AK", "cSCC"} and score.labels("none") == set()


def test_stratified_estimate_weights_strata_by_size():
    # stratum A: 2 drawn standing for 100 trials, both right; stratum B: 3 drawn standing for 15, two wrong, one unreviewed
    rows = [{"stratum": "A", "weight": 50, "ok": "Y"}, {"stratum": "A", "weight": 50, "ok": "Y"},
            {"stratum": "B", "weight": 5, "ok": "N"}, {"stratum": "B", "weight": 5, "ok": "N"},
            {"stratum": "B", "weight": 5, "ok": ""}]
    est, lo, hi, n, per = score.stratified(rows, "ok")
    assert n == 4 and abs(est - 100 / 115) < 1e-9 and lo <= est <= hi     # B stands for 3 x 5 = 15
    assert per["A"][:2] == (2, 2) and per["B"][:2] == (0, 2)


def test_per_label_precision_recall():
    rows = [{"weight": 1, "our": "AK", "ok": "Y", "true": ""},
            {"weight": 1, "our": "AK; cSCC", "ok": "N", "true": "AK"},       # cSCC is a false positive
            {"weight": 1, "our": "none", "ok": "N", "true": "SD"}]           # SD missed
    pl = score.per_label(rows, "our", "ok", "true")
    assert pl["AK"] == (1.0, 1.0) and pl["cSCC"][0] == 0.0
    assert pl["SD"][1] == 0.0


def test_report_runs():
    t = [{"stratum": "AK", "weight": 3, "ok_on_topic": "Y", "ok_stages": "N", "our_stages": "AK", "true_stages": "SD"}]
    s = [{"stratum": "actinic_keratosis", "weight": 2, "ok_state": "N", "our_state": "actinic_keratosis",
          "true_state": "cscc_in_situ", "our_patient": "P1", "ok_patient": "Y"}]
    text = score.report(t, s)
    assert "actinic_keratosis → cscc_in_situ: 1" in text and "Patient pairing" in text


def test_spreadsheet_headers_map_to_columns():
    assert score.canon("Stages OK?") == "ok_stages" and score.canon("Correct state") == "true_state"
    assert score.canon("Trial") == "id" and score.canon("stratum") == "stratum"
    assert score.labels("Face, scalp or head and neck; HIV") == {"Face, scalp or head and neck", "HIV"}
    assert score.labels("AK, cSCC", ";,") == {"AK", "cSCC"}
