"""One stress field for the project: IDs with only cracks are used, a section whose run used another
field is warned about."""

import cv2
import numpy as np

from q_fitter.data import Crack, Sample, load_image
from q_fitter.fit import Fitter
from q_fitter.pool import Pool
from q_fitter.stability import _of_sections
from q_fitter.stress import StressField

from .conftest import BENDING, make_config, make_samples

PLOT = {"picture_margin": 0.04, "picture_scale": 1.0, "picture_min_px": 100}


def with_crack_only_id():
    samples = make_samples(seed=7, ids=3)
    extra = Sample("S999", BENDING, pore_results=False,
                   cracks=[Crack("C1", "fracture", 0.5, 0.99), Crack("C2", "fracture", 0.2, 0.02)])
    return samples + [extra]


def test_crack_only_id_is_used():
    samples = with_crack_only_id()
    pool = Pool(samples, "area", np.linspace(0.5, 1, 101))
    assert pool.ids[-1] == "S999" and not np.any(pool.section_id == 3)
    assert len(pool.cracks[-1]) == 2
    fitter = Fitter(samples, make_config("cracks"))
    assert len(fitter.crack_sigma) == sum(len(c) for c in pool.cracks)
    assert fitter.fit("area").ok
    without = pool.without_id(3)
    assert without.cracks[3] == 0 and without.sections.sum() == len(pool.sections)


def test_crack_only_id_stays_in_section_draws():
    pool = Pool(with_crack_only_id(), "area", np.linspace(0.5, 1, 101))
    nothing = _of_sections(pool, np.zeros(len(pool.sections)))
    assert nothing.cracks.tolist() == [0, 0, 0, 1]


def test_other_field_in_run_is_warned(tmp_path):
    labels = np.zeros((40, 100), np.uint16)
    labels[5:9, 10:14] = 1
    labels[30:33, 50:60] = 2
    _, data = cv2.imencode(".tif", labels)
    (tmp_path / "labels.tif").write_bytes(data.tobytes())
    row = {"image": "img", "frame_length_px": 100.0, "frame_thickness_px": 40.0, "frame_angle_deg": 0.0,
           "frame_origin_px": [40.0, 0.0], "sample_area_outer_px2": 2000.0, "sample_area_inner_px2": 2000.0,
           "pore_stress": "area", "stress_field": "pulsating"}
    image = load_image(tmp_path, row, BENDING, PLOT, pictures=False)
    assert image.ok and "pulsating" in image.warning and "bending" in image.warning
    row["stress_field"] = "bending"
    assert load_image(tmp_path, row, BENDING, PLOT, pictures=False).warning == ""
    # σ comes from the project field: bending is 1 at both surfaces
    _, _, sigma = image.parts["area"]
    assert np.allclose(sigma, StressField("b", "b", "-", formula="abs(2*zeta - 1)").evaluate(
        *_frame_positions(labels)))


def _frame_positions(labels):
    """xi, zeta of the pore pixels (in pixel order, as the 'area' parts) for the frame of the test:
    origin bottom left, x to the right, z upwards."""
    flat = np.flatnonzero(labels)
    rows, cols = np.divmod(flat, labels.shape[1])
    xi, zeta = np.clip(cols / 100, 0, 1), np.clip((40 - rows) / 40, 0, 1)
    return xi, zeta


def test_picture_from_pictures_dir(tmp_path):
    """input.pictures_dir: the original is found as <pictures_dir>/<ID>/<file name of images.json>
    (also in a subfolder of <ID>), even though the path in images.json is gone; else as before."""
    import cv2
    from q_fitter.data import _picture_source
    labels = np.zeros((40, 100), np.uint16)
    row = {"path": r"C:\moved\elsewhere\00001\pic_1.png", "draw_path": None}
    ids = tmp_path / "pictures" / "00001"
    (ids / "sub").mkdir(parents=True)
    cv2.imwrite(str(ids / "sub" / "pic_1.png"), np.full((40, 100, 3), 77, np.uint8))
    picture, source = _picture_source(tmp_path, row, labels, ids)
    assert picture[0, 0, 0] == 77 and "sub" in source
    cv2.imwrite(str(ids / "pic_1.png"), np.full((40, 100, 3), 99, np.uint8))     # directly in <ID>: first
    assert _picture_source(tmp_path, row, labels, ids)[0][0, 0, 0] == 99
    _, source = _picture_source(tmp_path, row, labels, tmp_path / "pictures" / "00002")    # no such ID
    assert source.startswith("from masks")
    elsewhere = tmp_path / "old" / "pic_1.png"                                   # images.json path still works
    elsewhere.parent.mkdir()
    cv2.imwrite(str(elsewhere), np.full((40, 100, 3), 11, np.uint8))
    picture, source = _picture_source(tmp_path, {"path": str(elsewhere)}, labels, tmp_path / "pictures" / "00002")
    assert picture[0, 0, 0] == 11 and source == "original"
