"""Pure-Python stdlib spectral file format parsers for EZFTIR."""

from .jcamp import parse_jcamp_bytes
from .spa import parse_spa_bytes

__all__ = ["parse_jcamp_bytes", "parse_spa_bytes"]
