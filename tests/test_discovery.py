"""Independent checks on Atlas 2 score components and inference."""

import ctypes
import ctypes.util
import shutil

import duckdb
import pytest

pytest.importorskip("numpy")
pytest.importorskip("pyarrow")
from junctionatlas.analysis.aggregate import macros, summarize
from junctionatlas.analysis.ingest import library
from junctionatlas.analysis.priority import POINTS, limits, score_macros


def test_bh_keeps_contrasts_separate_and_bounds_ties():
    with duckdb.connect() as c:
        macros(c)
        c.execute("""create table obs as select cid,pbin(p) bin,count(*) freq
            from (values (1,.01),(1,.01),(1,1.),(2,.01),(2,0.)) t(cid,p)
            group by all""")
        out = c.execute(summarize(c, "obs")).fetchall()
        assert out[0][-1] == pytest.approx(1.0)
        assert out[1][-1] == pytest.approx(0.015)
        assert out[2][-1] == pytest.approx(0.01)
        assert 0 < out[3][-1] < 1e-290
        assert c.execute("select pbin(null)").fetchone()[0] is None


def test_scores_preserve_weak_observations(tmp_path):
    cfg = tmp_path / "run.toml"
    cfg.write_text("[discovery_points]\nsupport=30\n")
    with pytest.raises(ValueError):
        limits(cfg)
    with duckdb.connect() as c:
        score_macros(c, POINTS)
        assert c.execute("""select grade(false,null,0),grade(false,null,3),
            grade(false,.2,1),grade(true,.4,100),effect_points(null,false,false),
            effect_points(1,true,true)""").fetchone() == (
            "Trace",
            "Supported",
            "Exploratory",
            "Adjusted",
            0.0,
            25.0,
        )


@pytest.mark.skipif(
    not shutil.which("g++") or not ctypes.util.find_library("gsl"),
    reason="needs GSL and C++17",
)
def test_student_tail_on_analytic_cauchy_and_reference_quantile(tmp_path):
    f = library("discovery", tmp_path).tail_t
    f.restype = ctypes.c_double
    f.argtypes = (ctypes.c_double, ctypes.c_double, ctypes.c_uint32)
    assert f(0, 0.1, 12) == 1.0
    assert f(-0.5, 0.5, 1) == pytest.approx(0.5)
    assert f(0.222813885, 0.1, 10) == pytest.approx(0.05, abs=1e-8)
