"""The art of showcase_fields.py without headlines and legends, cropped to the picture, as JPEGs for the report
(book-factory/books/metabolism-read-by-a-graph-network/images)."""

from __future__ import annotations

import io

import numpy as np

import showcase_fields as SF
import showcase_render as SR
from pah_fields_train import reference

NAMES = {"10_one_enzyme_closes_a_whole_body_answers": "storm.jpg", "11_less_enzyme_wider_storm": "ladder.jpg",
         "12_sixteen_enzymes_sixteen_bodies": "sixteen.jpg", "13_two_readings_of_the_same_body": "readings.jpg",
         "14_what_the_blood_carries": "blood.jpg", "15_the_trained_network_layer_by_layer": "wave-trained.jpg",
         "16_exact_fields_reaction_by_reaction": "fieldmatrix.jpg"}
MAX_W = {"storm.jpg": 2400, "blood.jpg": 2400}


def _save_cropped(fig, name: str, dpi: int = 300) -> None:
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_rgb
    from PIL import Image
    buf = io.BytesIO()
    fig.savefig(buf, dpi=min(dpi, 200), facecolor=SR.BG, format="png")
    plt.close(fig)
    buf.seek(0)
    Image.MAX_IMAGE_PIXELS = None
    im = np.asarray(Image.open(buf).convert("RGB"), float) / 255
    lit = (np.abs(im - np.array(to_rgb(SR.BG))).max(-1) > 0.035)
    ys, xs = np.flatnonzero(lit.any(1)), np.flatnonzero(lit.any(0))
    pad = 14
    im = im[max(ys[0] - pad, 0): ys[-1] + pad, max(xs[0] - pad, 0): xs[-1] + pad]
    out = NAMES[name]
    SR._jpg(im, out, max_w=MAX_W.get(out, 3000), quality=88)


def book_art() -> None:
    from matplotlib.colors import to_rgb
    SF.headline = lambda *a, **k: None
    SF.key_fire_ice = lambda *a, **k: None
    SF.legend_carriers = lambda *a, **k: None
    SF.legend_systems = lambda *a, **k: None
    SF.save = _save_cropped
    SF.pah_storm(px=3000)
    SF.dose_ladder(px=1100)
    SF.sixteen(px=760, cols=8)
    SF.solver_and_network(px=1900)
    SF.blood_traffic(px=2400)
    SF.wave_trained(px=900)
    SF.matrix()
    # the storm on a 5:3 canvas, wheel on the right, for the cover and the frontispiece
    v_ref, _, _ = reference()
    f = SF.fields()["PAH_r0"]
    big = SF.storm(f["delta"], v_ref, 2600)
    bg = np.array(to_rgb(SR.BG))
    wide = np.tile(bg, (1800, 3000, 1))
    y0, x0 = -400, 1050
    ys, xs = slice(max(0, y0), min(1800, y0 + 2600)), slice(x0, min(3000, x0 + 2600))
    wide[ys, xs] = big[ys.start - y0: ys.stop - y0, : xs.stop - x0]
    fade = np.clip((np.arange(3000) - 1050) / 500, 0, 1)[None, :, None]
    SR._jpg(wide * fade + bg * (1 - fade), "storm-wide.jpg")
