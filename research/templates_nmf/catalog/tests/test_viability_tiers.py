"""Tests de los niveles de viabilidad (`modelo` = fotometría O espectros, con distancia).

    python -m pytest research/templates_nmf/catalog/tests -q
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

import viability as V  # noqa: E402


def frame(rows):
    df = pd.DataFrame(rows)
    for c in V.REQUIRED + V.OPTIONAL:
        if c not in df:
            df[c] = ""
    return df.fillna("").astype(str)[V.REQUIRED + V.OPTIONAL]


def test_modelo_acepta_fotometria_o_espectros():
    df = frame([
        # solo fotometría, z de flujo de Hubble
        {"sn_name": "SN 2001a", "source_id": "s", "subclass": "II", "z": "0.03",
         "z_type": "spec", "bands": "B;V;r", "n_phot": "40"},
        # solo espectros
        {"sn_name": "SN 2002b", "source_id": "s", "subclass": "II", "z": "0.02",
         "z_type": "spec", "n_spec": "5"},
        # solo espectros pero cercana y sin distancia independiente
        {"sn_name": "SN 2003c", "source_id": "s", "subclass": "II", "z": "0.004",
         "z_type": "spec", "n_spec": "5"},
        # cercana con distancia independiente y fotometría
        {"sn_name": "SN 2004d", "source_id": "s", "subclass": "II", "z": "0.004",
         "z_type": "spec", "bands": "B;V;r", "n_phot": "40", "dist_mod": "30.1",
         "dist_method": "independent"},
    ])
    m = V.merge(df).set_index("name")
    assert m.loc["SN 2001a", "modelo"] and m.loc["SN 2001a", "foto"]
    assert m.loc["SN 2002b", "modelo"] and m.loc["SN 2002b", "espectro_solo"]
    assert not m.loc["SN 2003c", "modelo"]
    assert m.loc["SN 2004d", "modelo"]
    # `completo` sigue exigiendo metalicidad y espectros, pero ya no decide.
    assert not m["completo"].any()
