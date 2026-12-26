import pytest
from validobj import ValidationError

from nnpdf_data.theorydbutils import TheoryNotFoundInDatabase, fetch_all, fetch_theory
from validphys.api import API
from validphys.loader import Loader
from validphys.utils import yaml_safe

L = Loader()
DBPATH = L.theorydb_folder

# TODO: take it directly from conftest
THEORYID = 40_000_000
TEST_COMMENT = 'NNLO QCD theory. Equivalent to 4.0 baseline, DIS use nFONLL.'


def test_fetch_theory():
    with pytest.raises(TheoryNotFoundInDatabase):
        fetch_theory(DBPATH, 999999)
    th40 = fetch_theory(DBPATH, THEORYID)
    assert th40['ID'] == THEORYID


def test_fetch_all():
    res = fetch_all(DBPATH)
    assert res.loc[THEORYID, 'Comments'] == TEST_COMMENT


def test_vp_theoryinfo_tables():
    all_tables = API.all_theory_info_table()
    assert all_tables.loc[THEORYID, 'Comments'] == TEST_COMMENT
    tb40 = API.theory_info_table(theory_db_id=THEORYID)
    assert tb40.loc['Comments'].iloc[0] == TEST_COMMENT


def _dump_and_fetch(tdict, tmp, new_id=999):
    """Dump theory dict to a file and load it again"""
    with (tmp / f"{new_id}.yaml").open("w") as ofile:
        yaml_safe.dump({**tdict, "ID": new_id}, ofile)
    return fetch_theory(tmp, new_id)


def test_smallx(tmp):
    """The settings of the small-x resummation are optional and not lost"""
    th_good = fetch_theory(DBPATH, THEORYID)
    assert th_good["smallx_res"] == 0
    assert th_good["smallx_fixed_order_below"] is None
    _dump_and_check_error({**th_good, "smallx_res": 2}, tmp, "smallx_res")
    points = [[1.65, 4], [4.92, 5]]
    new = _dump_and_fetch({**th_good, "smallx_res": 1, "smallx_fixed_order_below": points}, tmp)
    assert new["smallx_res"] == 1
    assert new["smallx_fixed_order_below"] == points


def test_deprecated_keys(tmp):
    """Deprecated keys are accepted, but dropped"""
    old = {"MaxNfAs": 5, "SxRes": 0, "SxOrd": "LL", "EScaleVar": 1, "Qedref": 1.777, "global_nx": 0}
    new = _dump_and_fetch({**fetch_theory(DBPATH, THEORYID), **old}, tmp)
    assert all(new[key] is None for key in old)


def _dump_and_check_error(tdict, tmp, key):
    """Dump theory dict to a file and load expecting an error in the given key"""
    with pytest.raises(ValidationError, match=key):
        _dump_and_fetch(tdict, tmp)


def test_fetch_with_errors(tmp):
    """Test some of the errors that theories can raise"""
    # Get a good theory and copy it before doing evil to it
    th_good = fetch_theory(DBPATH, THEORYID)
    # Wrong PTO
    bad_pto = dict(th_good)
    bad_pto["PTO"] = 7
    _dump_and_check_error(bad_pto, tmp, "PTO")
    # Wrong ModEv
    bad_ev = dict(th_good)
    bad_ev["ModEv"] = "WRONG"
    _dump_and_check_error(bad_ev, tmp, "ModEv")
