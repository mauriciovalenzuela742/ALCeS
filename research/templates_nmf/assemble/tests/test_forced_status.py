"""Tabla de estado de ZTF FPS (`forced_phot.parse_status`, 2026-12-05), sin red."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import forced_phot  # noqa: E402

HTML = """<table><tr><th>reqId</th><th>ra</th><th>dec</th><th>lightcurve</th></tr>
<tr><td>494530</td><td>317.274000</td><td>14.541000</td>
<td>/ztf/ops/forcedphot/lc/0/494/req494530/x/forcedphotometry_req00494530_lc.txt</td></tr>
<tr><td>494531</td><td>10.0</td><td>-5.0</td><td></td></tr></table>"""


def test_parse_status():
    t = forced_phot.parse_status(HTML)
    assert list(t.columns) == ["reqId", "ra", "dec", "lightcurve"]
    assert len(t) == 2 and t["reqId"].tolist() == ["494530", "494531"]
    assert t["lightcurve"].iloc[0].endswith("_lc.txt") and t["lightcurve"].iloc[1] == ""
