import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
# experiments/datos_tesis.py: mediciones de la tesis (del repositorio, no del paquete)
sys.path.insert(0, str(ROOT / "experiments"))
