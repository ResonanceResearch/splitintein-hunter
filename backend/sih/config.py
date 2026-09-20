import os
from pathlib import Path

import yaml

ROOT = Path(os.environ.get("SIH_APP_ROOT", Path(__file__).resolve().parents[2])).resolve()
DATA = Path(os.environ.get("SIH_DATA_DIR", "data")).resolve()
DATABASE_URL = os.environ.get("SIH_DATABASE_URL", f"sqlite:///{DATA / 'sih.db'}")


def load_config(name: str) -> dict:
    root = Path(os.environ.get("SIH_CONFIG_DIR", ROOT / "config"))
    return yaml.safe_load((root / f"{name}.yaml").read_text())


def thresholds(dial: int) -> dict:
    if not 0 <= dial <= 100:
        raise ValueError("Sensitivity must be between 0 and 100")
    cfg = load_config("sensitivity")
    t = dial / 100
    result = {k: a + (cfg["high"][k] - a) * t for k, a in cfg["low"].items()}
    # E-values interpolate logarithmically.
    import math

    result["max_evalue"] = 10 ** (
        math.log10(cfg["low"]["max_evalue"]) * (1 - t) + math.log10(cfg["high"]["max_evalue"]) * t
    )
    return result
