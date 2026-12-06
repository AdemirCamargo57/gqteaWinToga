"""The gqteashmd Input Builder's key table (gqteashmdKeywords), against itself."""
import subprocess
import sys
from pathlib import Path

import pytest

import gqteashmdKeywords as gk

SRC = Path(__file__).resolve().parents[1]
KINDS = {gk.INT, gk.FLOAT, gk.STR, gk.PATH, gk.BOOL, gk.CHOICE, gk.GEOMETRY, gk.STATES, gk.STAGES,
         gk.WINDOW}


def test_names_are_unique_and_tables_known():
    names = [k.name for k in gk.KEYS]
    assert len(names) == len(set(names)) == 84
    assert {k.table for k in gk.KEYS} == set(gk.TABLE_ORDER)
    assert set(gk.BY_NAME) == set(names)


def test_every_key_has_a_kind_and_a_comment():
    for k in gk.KEYS:
        assert k.kind in KINDS, k.name
        assert k.comment, k.name


def test_choices_hold_their_default():
    for k in gk.KEYS:
        if k.kind == gk.CHOICE:
            assert k.choices and k.default in k.choices, k.name
        else:
            assert not k.choices, k.name


def test_numeric_defaults_lie_in_their_bounds():
    for k in gk.KEYS:
        if k.kind not in (gk.INT, gk.FLOAT) or k.default is None:
            continue
        if k.low is not None:
            assert k.default > k.low if k.low_open else k.default >= k.low, k.name
        if k.high is not None:
            assert k.default < k.high if k.high_open else k.default <= k.high, k.name


def test_tabs_cover_every_table_but_the_overrides():
    tables = [t for _, group in gk.TABS for t in group]
    assert sorted(tables) == sorted(t for t in gk.TABLE_ORDER if t != "resources.stages")


def test_table_keys_keep_the_table_order():
    assert [k.key for k in gk.table_keys("resources.stages")] == [
        "max_parallel_tasks", "threads_per_task", "memory_mb_per_task"]


@pytest.mark.parametrize("ncas, nelecas, singlets, triplets", [
    (2, 2, 3, 1), (4, 4, 20, 15), (3, 4, 6, 3), (1, 0, 1, 0)])
def test_cas_state_counts(ncas, nelecas, singlets, triplets):
    """The Weyl counts gqteashmd uses (CAS(4,4): 15 triplets, its CLAUDE.md)."""
    assert gk.n_singlet_csfs(ncas, nelecas) == singlets
    assert gk.n_triplet_csfs(ncas, nelecas) == triplets


def test_the_table_imports_no_toga():
    code = "import sys, gqteashmdKeywords; print('toga' in sys.modules)"
    done = subprocess.run([sys.executable, "-c", code], cwd=SRC, capture_output=True, text=True)
    assert done.stdout.strip() == "False", done.stderr


def test_the_run_length_is_tmax_fs_or_n_steps():
    tmax, steps = gk.BY_NAME["dynamics.tmax_fs"], gk.BY_NAME["dynamics.n_steps"]
    assert (tmax.kind, tmax.default, tmax.required) == (gk.FLOAT, 100.0, False)
    assert (steps.kind, steps.default, steps.required) == (gk.INT, 200, False)
    assert (steps.low, steps.low_open) == (2, False)
    names = [k.name for k in gk.table_keys("dynamics")]
    assert names.index("dynamics.n_steps") == names.index("dynamics.tmax_fs") + 1
    assert "gqteashmd 0.4.0" in steps.comment
    assert gk.GQTEASHMD_VERSION == "0.5.0"
