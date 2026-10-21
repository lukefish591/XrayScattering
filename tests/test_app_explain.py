from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "src"))

from app.explain import ITEMS, REQUIRED_KEYS, deep_pane, explain_block


def test_catalog_complete_and_has_math():
    assert set(ITEMS) == set(REQUIRED_KEYS)
    assert len(ITEMS) >= 30
    for key, item in ITEMS.items():
        assert item.eq.strip().startswith("$$") and item.eq.strip().endswith("$$"), key
        assert r"\(" in item.inline and r"\)" in item.inline, key
        assert item.blurb and item.what and item.scattering and item.slider and item.limits


def test_explain_block_is_static_panel():
    import panel as pn

    block = explain_block("sigma")
    assert isinstance(block, pn.Column)
    # Accordion starts collapsed
    acc = [c for c in block.objects if isinstance(c, pn.Accordion)][0]
    assert list(acc.active) == []


def test_deep_pane_has_display_and_inline_latex():
    import panel as pn

    pane = deep_pane(ITEMS["sigma"])
    tex = [o for o in pane.objects if isinstance(o, pn.pane.LaTeX)]
    assert len(tex) == 2
    assert tex[0].object.strip().startswith("$$")
    assert r"\(" in tex[1].object


def test_make_app_still_builds():
    import panel as pn
    from app.main import make_app

    app = make_app()
    n_acc = sum(1 for obj in app.select(pn.Accordion))
    assert n_acc == len(ITEMS)
    n_tex_top = sum(1 for obj in app.select(pn.pane.LaTeX))
    assert n_tex_top >= 1  # header notation; accordion LaTeX is inside collapsed cards
