"""Crossmapper position conversion library.

Definitions:

- Coordinates are zero based, non-negative integers.
- Locations are zero based right-open non-negative integer intervals,
  consistent with Python's range() and sequence slicing functions.
- Loci and exons are locations.
- An exon list is a list of locations that, when flattened, is an increasing
  sequence.
- A position is a 2-tuple of which the first element is a one based non-zero
  integer relative to an element in a location and the second element is an
  integer offset relative to the first element.
"""
from email.utils import parseaddr
from importlib.metadata import PackageNotFoundError, metadata
from re import split

from .crossmapper import Coding, Genomic, NonCoding
from .location import nearest_location
from .locus import Locus
from .multi_locus import MultiLocus


def _extract(key: str, delim: str = r'[^\s\S]', index: int = 0) -> str:
    try:
        value = metadata(__package__).get(key, '')
    except PackageNotFoundError:
        return '<NO DATA>'
    return split(delim, value)[index]


def doc_split(func):
    return func.__doc__.split("\n\n")[0]


_url = _extract('Project-URL', r', ', 1)
_year = '2009-2026'

project = _extract('Name')
release = _extract('Version')
author, _email = parseaddr(_extract('Author-email'))
description = _extract('Summary')
copyright = f'{_year} by {author} <{_email}>'
info = f'''{project} version {release}

Copyright (c) {copyright}
Homepage: {_url}'''
