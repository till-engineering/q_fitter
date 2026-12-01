r"""Geometry check (standalone): puts the sample frames of all fracture surfaces (Fatigue_crack_labeler)
and all sections (Pore_Detection) on top of each other in µm (common origin), per ID and for all IDs,
with the error of the top and the right edge against the median and the error of the crack positions – the q fitter works in
relative coordinates, so the geometries of an ID must match. Explanation: GEOMETRIE.md.
All settings: config.yaml (input, geometry). Start: .venv\Scripts\python geometry_main.py
"""

import sys

from PySide6.QtWidgets import QApplication

from q_fitter.config import load_config
from q_fitter.geometry import load_geometry
from q_fitter.geometry_view import GeometryWindow


def main() -> int:
    config = load_config()
    geometries = load_geometry(config)
    app = QApplication(sys.argv)
    window = GeometryWindow(geometries, config)
    window.show()
    return app.exec()


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, FileNotFoundError) as error:    # a setting or an input file: the message is enough
        print(f"error: {error}")
        sys.exit(1)
