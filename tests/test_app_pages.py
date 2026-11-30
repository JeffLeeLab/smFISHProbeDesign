"""Sidebar behaviour of the smFISH and HCR Streamlit pages (streamlit.testing AppTest).

AppTest can check widget values, disabled flags, the number of top-level sidebar
elements and the values the page sends to the backend. It cannot show whether
an expander stays open; a constant top-level element count is the proxy for that
(an expander has no key, so its identity is its position in the sidebar).
"""

import sys
import types
from pathlib import Path

import pytest

_repo_root = Path(__file__).resolve().parent.parent
for _p in (_repo_root / "src", _repo_root / "streamlit_app"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import utils  # noqa: E402
from streamlit.testing.v1 import AppTest  # noqa: E402

PAGES = _repo_root / "streamlit_app" / "pages"
MASK_STATES = [(True, True), (True, False), (False, True), (False, False)]


@pytest.fixture
def calls(monkeypatch):
    """Replace the backend wrappers the pages call with recorders."""
    recorded = []

    def recorder(name, ret):
        def f(*args, **kwargs):
            recorded.append((name, kwargs))
            return ret
        return f

    single = types.SimpleNamespace(error=None, result=None, stdout_log="")
    prereq = types.SimpleNamespace(bowtie_ok=True, repeatmasker_ok=True, missing_indexes=[])
    monkeypatch.setattr(utils, "run_design", recorder("run_design", single))
    monkeypatch.setattr(utils, "run_hcr_design", recorder("run_hcr_design", single))
    monkeypatch.setattr(utils, "run_batch", recorder("run_batch", []))
    monkeypatch.setattr(utils, "run_hcr_batch", recorder("run_hcr_batch", []))
    monkeypatch.setattr(utils, "check_prerequisites", recorder("check_prerequisites", prereq))
    return recorded


def _last(calls, name):
    return [kw for n, kw in calls if n == name][-1]


def _page(name):
    at = AppTest.from_file(str(PAGES / f"{name}.py"), default_timeout=60).run()
    assert not at.exception, at.exception
    return at


def _set_masks(at, page, pseudo, genome):
    at.checkbox(key=f"{page}_pseudogene_mask").set_value(pseudo)
    at.checkbox(key=f"{page}_genome_mask").set_value(genome)
    at.run()
    assert not at.exception, at.exception


@pytest.mark.parametrize("page", ["smfish", "hcr"])
def test_bowtie_widgets_persist_and_sidebar_is_stable(page):
    """Index dir (and HCR asymmetric bowtie) stay rendered, disabled with both masks off,
    keep their values, and toggling the masks never changes the sidebar's element count."""
    at = _page(page)
    n_top = len(at.sidebar.children)
    at.text_input(key=f"{page}_index_dir").set_value("/custom/dir")
    if page == "hcr":
        at.checkbox(key="hcr_asymmetric_bowtie").check()
    at.run()

    for pseudo, genome in MASK_STATES + [(True, False)]:
        _set_masks(at, page, pseudo, genome)
        off = not (pseudo or genome)
        index_dir = at.text_input(key=f"{page}_index_dir")
        assert index_dir.value == "/custom/dir"
        assert index_dir.disabled is off
        if page == "hcr":
            asym = at.checkbox(key="hcr_asymmetric_bowtie")
            assert asym.value is True
            assert asym.disabled is off
        assert len(at.sidebar.children) == n_top


def test_smfish_oligo_mode_keeps_sidebar_stable():
    at = _page("smfish")
    n_top = len(at.sidebar.children)
    at.radio(key="smfish_oligo_mode").set_value("Mixed range").run()
    assert len(at.sidebar.children) == n_top
    at.number_input(key="smfish_mixed_min").set_value(30).run()  # min > max: warning
    assert len(at.sidebar.warning) == 1
    assert len(at.sidebar.children) == n_top


def test_hcr_asymmetric_gibbs_keeps_sidebar_stable():
    at = _page("hcr")
    n_top = len(at.sidebar.children)
    at.checkbox(key="hcr_asymmetric_gibbs").check().run()
    assert at.number_input(key="hcr_lenient_gibbs_min").value == -42.0
    assert len(at.sidebar.children) == n_top


@pytest.mark.parametrize("pseudo,genome", MASK_STATES)
@pytest.mark.parametrize("page", ["smfish", "hcr"])
def test_backend_values(page, pseudo, genome, calls, tmp_path):
    """index_dir is None (and asymmetric_bowtie False) with both masks off, in the
    single and batch paths, whatever the disabled widgets show."""
    (tmp_path / "g.fa").write_text(">G\n" + "ACGT" * 20 + "\n")
    at = _page(page)
    at.text_input(key=f"{page}_index_dir").set_value("/custom/dir")
    if page == "hcr":
        at.checkbox(key="hcr_asymmetric_bowtie").check()
    at.run()
    _set_masks(at, page, pseudo, genome)
    on = pseudo or genome

    at.text_area(key=f"{page}_single_paste").set_value(">G\n" + "ACGT" * 10 + "\n")
    at.button(key=f"{page}_single_run_paste").click().run()
    assert not at.exception, at.exception
    single = _last(calls, "run_design" if page == "smfish" else "run_hcr_design")

    at.radio(key=f"{page}_mode_radio").set_value("Batch").run()
    at.radio(key=f"{page}_batch_input_method").set_value("Directory path").run()
    at.text_input(key=f"{page}_batch_input_dir").set_value(str(tmp_path)).run()
    at.button(key=f"{page}_batch_run_btn").click().run()
    assert not at.exception, at.exception
    batch = _last(calls, "run_batch" if page == "smfish" else "run_hcr_batch")["params"]

    expected_dir = "/custom/dir" if on else None
    assert single["index_dir"] == expected_dir
    assert batch["index_dir"] == expected_dir
    if page == "hcr":
        assert single["asymmetric_bowtie"] is on
        assert batch["asymmetric_bowtie"] is on
