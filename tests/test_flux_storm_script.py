import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _mod():
    spec = importlib.util.spec_from_file_location("flux_storm", ROOT / "scripts" / "flux_storm.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_read_storm_cutoffs(tmp_path):
    p = tmp_path / "cutoffs.csv"
    p.write_text("point,epoch_year,R_C_GV,external,kp,iopt,utc,tilt_deg,zenith_deg\n"
                 "usfq_cumbaya_kp0_2027-03-21T0000,2027.0,12.30,T89c,0.0,1,2027-03-21T00:00:00,-1.5,0.0\n"
                 "usfq_cumbaya_kp6_2027-03-21T0000,2027.0,12.10,T89c,6.0,7,2027-03-21T00:00:00,-1.5,0.0\n"
                 "usfq_cumbaya_kp6_2027-03-21T0000_Z30_A0,2027.0,13.0,T89c,6.0,7,2027-03-21T00:00:00,-1.5,30.0\n")
    rows = _mod().read_storm_cutoffs(p)
    assert rows == [dict(site="usfq_cumbaya", epoch_year=2027.0, kp=0.0, utc="2027-03-21T00:00:00", tilt_deg=-1.5,
                         R_C_GV=12.30),
                    dict(site="usfq_cumbaya", epoch_year=2027.0, kp=6.0, utc="2027-03-21T00:00:00", tilt_deg=-1.5,
                         R_C_GV=12.10)]


def test_read_quiet_reference(tmp_path):
    p = tmp_path / "cutoffs.csv"
    p.write_text("point,epoch_year,R_C_GV\nusfq_cumbaya,2025.0,12.37\nusfq_cumbaya,2027.0,12.35\n")
    assert _mod().read_quiet_reference(p) == {("usfq_cumbaya", 2027.0): 12.35, ("usfq_cumbaya", 2025.0): 12.37}


def test_ratios_to_internal_only_and_to_kp0():
    m = _mod()
    rows = [dict(site="s", epoch_year=2027.0, kp=0.0, utc="u1", I_gt1=100.0),
            dict(site="s", epoch_year=2027.0, kp=6.0, utc="u1", I_gt1=102.0),
            dict(site="s", epoch_year=2027.0, kp=6.0, utc="u2", I_gt1=103.0)]
    m.add_kp0_ratio(rows)
    assert rows[0]["I_gt1_over_kp0_same_utc"] == 1.0 and rows[1]["I_gt1_over_kp0_same_utc"] == 1.02
    assert rows[2]["I_gt1_over_kp0_same_utc"] != rows[2]["I_gt1_over_kp0_same_utc"]   # nan: no Kp 0 at u2
