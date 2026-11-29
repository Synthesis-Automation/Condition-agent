"""Source syntax shared by typed percentage-yield readers."""

import re


SOURCE_NUMBER = r"[+-]?(?:\d+(?:\.\d+)?|\.\d+)"
_BASIS = r"(?:isolated|q?NMR|HPLC|GC)"
YIELD_SEGMENT = re.compile(
    rf"(?:(?P<prefix>{_BASIS})(?:\s+yield)?\s*[:=]?\s*)?"
    rf"(?P<value>{SOURCE_NUMBER})\s*%(?:\s*\(?(?P<suffix>{_BASIS})(?:\s+yield)?\)?)?",
    re.I,
)
