"""q fitter: shows the critical pores (Pareto of A·W(σ), Weibull W) of every section of every ID with
one control per parameter (k, λ) for all; the crack origins of the Fatigue_crack_labeler are drawn on
the samples, and k, λ are fitted to the measured crack curves.
All settings: config.yaml. Start: .venv\\Scripts\\python main.py
"""

import sys

from PySide6.QtWidgets import QApplication

from q_fitter.config import load_config
from q_fitter.data import load_all
from q_fitter.window import Window


def main() -> int:
    config = load_config()
    samples = load_all(config)
    app = QApplication(sys.argv)
    window = Window(samples, config)
    window.show()
    return app.exec()


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, FileNotFoundError) as error:    # a setting or an input file: the message is enough
        print(f"error: {error}")
        sys.exit(1)
